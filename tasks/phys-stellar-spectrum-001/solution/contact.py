"""Identify paired thermal contacts, their memory and the local plate coefficients."""

import numpy as np


def heaters(n):
    y, x = np.indices((n, n))
    pilots = np.array(
        [
            [13, 24],
            [23, 8],
            [7, 28],
            [21, -14],
            [29, 26],
            [16, -7],
            [11, 29],
            [27, 19],
            [17, -21],
            [3, 14],
            [22, 7],
            [30, -23],
            [18, 13],
            [9, -5],
            [32, -4],
            [26, 33],
        ]
    )
    return np.array(
        [
            5.8
            + 5.6 * np.cos(2 * np.pi * (a * y + b * x + (11.3 * i + 6.21 * i**2)) / n)
            for i, (a, b) in enumerate(pilots)
        ]
    )


def memories(u, lag):
    z = np.zeros_like(u)
    for i, v in enumerate(u):
        z[i] = lag * z[i - 1] + (1 - lag) * v
    return z


def features(u):
    n = len(u[0])
    p = u.reshape(len(u), -1)
    pts = np.arange(n * n).reshape(n, n)
    y, x = np.indices((n, n))
    near = np.array(
        [
            pts[(y + i).clip(0, n - 1), (x + j).clip(0, n - 1)]
            for i, j in [(1, 0), (-1, 0), (0, 1), (0, -1)]
        ]
    )
    velocity = np.diff(p, axis=0, prepend=np.zeros_like(p[:1]))
    start = np.zeros_like(p)
    start[0] = 1
    return np.stack(
        [
            p,
            velocity,
            p * p,
            *[p - p[:, q.ravel()] for q in near],
            np.ones_like(p),
            start,
        ],
        axis=2,
    ).transpose(1, 0, 2)


def wiring(u, model, source):
    n = len(u[0])
    p = u.reshape(len(u), -1)
    # Project away local terms. At borders use a subset of the complement.
    sub = source.reshape(len(u), -1).T
    count = n * n - 1
    best = np.full(count, 1e9)
    alternative = np.full(count, 1e9)
    partner = np.full(count, -1)
    rate = np.zeros(count)
    for lag in [0.21, 0.37, 0.54, 0.68]:
        traces = memories(p[:, :count], lag)
        lag_term = lag ** (1 + np.arange(len(u)))
        columns = np.concatenate(
            [
                model[:count],
                traces.T[:, :, None],
                np.broadcast_to(lag_term[None, :, None], (count, len(u), 1)),
            ],
            axis=2,
        )
        basis = np.linalg.svd(columns, full_matrices=True)[0][:, :, 11:]
        residual = np.einsum("nr,nrk->nk", sub[:count], basis)
        magnitude = (residual**2).sum(1)
        for begin in range(0, count, 80):
            sl = slice(begin, min(begin + 80, count))
            span = basis[sl].transpose(0, 2, 1)
            piece = (span.reshape(-1, len(u)) @ traces).reshape(len(span), 5, -1)
            values = -piece
            num = np.einsum("ik,ikj->ij", residual[sl], values)
            denom = np.einsum("ikj,ikj->ij", values, values)
            h = np.clip(num / np.maximum(denom, 1e-14), 0.048, 0.120)
            cost = magnitude[sl, None] - 2 * h * num + h * h * denom
            idx = np.arange(len(span))
            cost[idx, begin + idx] = 100
            j = np.argmin(cost, axis=1)
            score = cost[idx, j]
            cost[idx, j] = 100
            take = score < best[sl]
            partner[sl] = np.where(take, j, partner[sl])
            rate[sl] = np.where(take, lag, rate[sl])
            alternative[sl] = np.minimum.reduce(
                [alternative[sl], cost.min(1), np.maximum(score, best[sl])]
            )
            best[sl] = np.minimum(best[sl], score)
    i = np.arange(count)
    print(
        "island residuals",
        np.sqrt(best.max()),
        np.sqrt(alternative.min()),
        "conflicts",
        np.sum(partner[partner] != i),
    )
    assert np.max(best) < np.min(alternative)
    assert (partner[partner] == i).all() and (rate[partner] == rate).all()
    take = i < partner
    return i[take], partner[take], rate[take]


def restore(u):
    t, n, _ = u.shape
    source = heaters(n).reshape(-1, n * n)
    m = len(source)
    model = features(u)
    a, b, rate = wiring(u[:m], model[:, :m], source)
    values = u.reshape(t, -1)
    import scipy.sparse as sp
    from scipy.sparse.linalg import lsmr

    # Multiply each site's equation by inverse responsivity. This makes
    # directed neighbor terms and cross-reservoir terms reciprocal again.
    count = n * n
    endpoints = np.arange(count)
    partner = endpoints.copy()
    partner[a], partner[b] = b, a
    memory = np.zeros(count)
    memory[a] = memory[b] = rate
    histories = memories(values, memory).T
    histories[-1] = 0
    cold = memory[:, None] ** (1 + np.arange(t))
    local = np.concatenate(
        [model[:, :, [0, 1, 2, 7, 8]], histories[:, :, None], cold[:, :, None]], axis=-1
    )
    shared = np.concatenate([model[:, :, 3:7], -histories[partner, :, None]], axis=-1)
    # Spatial columns in features are down, up, right and left.
    sites = endpoints.reshape(n, n)
    ids = np.zeros((count, 5), int)
    total = 0
    for i, (first, last) in enumerate(
        [(sites[:-1], sites[1:]), (sites[:, :-1], sites[:, 1:])]
    ):
        edges = np.arange(total, total + first.size).reshape(first.shape)
        ids[first, i * 2] = edges
        ids[last, i * 2 + 1] = edges
        total += first.size
    ids[a, 4] = ids[b, 4] = np.arange(total, total + len(a))
    total += len(a)
    # Project out the local terms including the unknown source scale.
    base = np.concatenate([local[:, :m], -source.T[:, :, None]], axis=-1)
    inv = np.linalg.pinv(base)
    projection = shared[:, :m] - base @ (inv @ shared[:, :m])
    rows = np.arange(m * count).reshape(count, m, 1)
    design = sp.coo_matrix(
        (
            projection.ravel(),
            (
                np.broadcast_to(rows, projection.shape).ravel(),
                np.broadcast_to(ids[:, None, :], projection.shape).ravel(),
            ),
        ),
        shape=(m * count, total),
    ).tocsr()
    design.eliminate_zeros()
    d = np.sqrt(np.asarray(design.multiply(design).sum(0)).ravel())
    mat = design @ sp.diags(1 / d)
    anchor = mat[:, 0].toarray().ravel()
    fit = lsmr(mat[:, 1:], -anchor, atol=1e-12, btol=1e-12, maxiter=1800)
    print("contact solve", fit[1:4])
    edges = np.r_[1, fit[0]] / d
    other = shared @ edges[ids][:, :, None]
    params = -(inv @ other[:, :m])
    scale = params[:, -1, :]
    result = (local @ params[:, :-1] + other)[:, :, 0] / scale
    print(
        "thermal scales",
        scale.min(),
        scale.max(),
        "maximum residual",
        abs(result[:, :m] - source.T).max(),
    )
    from balance import polish

    return polish(
        values,
        source,
        ids,
        partner,
        memory,
        edges,
        scale[:, 0],
        -params[:, 4, 0] / params[:, 1, 0],
    )
