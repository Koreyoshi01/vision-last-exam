"""Refine thermal parameters under the reciprocal physical model."""

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import lsmr


def polish(v, source, edge_ids, partner, memory, edges, scale, bias):
    from contact import memories

    t, count = v.shape
    n = round(count**0.5)
    m = len(source)
    sites = np.arange(count)
    y, x = np.indices((n, n)).reshape(2, -1)
    neighbors = np.column_stack([sites + n, sites - n, sites + 1, sites - 1, partner])
    mask = np.column_stack([y < n - 1, y > 0, x < n - 1, x > 0, partner != sites])
    neighbors = np.where(mask, neighbors, sites[:, None])
    norm = 1.13 / scale.mean()
    h = norm * scale
    offset = h * np.clip(bias, 0.025, 0.215)
    g = np.empty_like(edges)
    init = edges[edge_ids] * norm / (h[:, None] * h[neighbors])
    init[:, -1] *= 2
    g[edge_ids[mask]] = init[mask]
    V = v.T
    H = memories(v, memory).T
    cold = 1 - memory[:, None] ** np.arange(1, t + 1)
    ones = np.ones((count, m))
    eps = np.zeros(m)
    eps[0] = 1.0
    indices = np.column_stack(
        [
            sites[:, None],
            count + sites[:, None],
            neighbors,
            count + neighbors,
            2 * count + edge_ids,
        ]
    )
    rows = np.arange(count * m).reshape(count, m, 1)
    for iteration in range(4):
        u = h[:, None] * V - offset[:, None]
        previous = np.diff(u, axis=1, prepend=np.zeros((count, 1)))
        state = h[:, None] * H - offset[:, None] * cold
        history = 0.5 * (state + state[partner])
        features = np.stack([u, previous, u * u], axis=2)
        weight = g[edge_ids] * mask
        coupling = u[:, None, :] - u[neighbors]
        coupling[:, 4] = u - history
        coupling *= mask[:, :, None]
        flux = np.einsum("ijk,ij->ik", coupling, weight)
        X = features[:, :m]
        pinv = np.linalg.pinv(X)
        coeff = pinv @ (source.T - flux[:, :m])[:, :, None]
        result = (features @ coeff)[:, :, 0] + flux
        err = source.T - result[:, :m]
        print("balance residual", iteration, np.max(abs(err)), np.std(err))
        if iteration == 3:
            break
        # Jacobian for inverse responsivity and thermal offset. Other local
        # coefficients are eliminated by projection onto the residual space.
        a, b, c = coeff.transpose(1, 0, 2)
        factor = a + 2 * c * u[:, :m] + weight.sum(1)[:, None]
        change = (
            factor * V[:, :m]
            + b * np.diff(V[:, :m], axis=1, prepend=np.zeros((count, 1)))
            - 0.5 * weight[:, 4:] * H[:, :m]
        )
        dark = -factor - b * eps + 0.5 * weight[:, 4:] * cold[:, :m]
        near = -weight[:, :, None] * V[neighbors, :m]
        near[:, 4] = -0.5 * weight[:, 4:] * H[partner, :m]
        shifts = weight[:, :, None] * ones[:, None, :]
        shifts[:, 4] = 0.5 * weight[:, 4:] * cold[partner, :m]
        D = np.concatenate(
            [change[:, None], dark[:, None], near, shifts, coupling[:, :, :m]], axis=1
        ).transpose(0, 2, 1)
        D -= X @ (pinv @ D)
        jac = sp.coo_matrix(
            (
                D.ravel(),
                (
                    np.broadcast_to(rows, D.shape).ravel(),
                    np.broadcast_to(indices[:, None], D.shape).ravel(),
                ),
            ),
            shape=(m * count, 2 * count + len(edges)),
        ).tocsr()
        jac.eliminate_zeros()
        scale = np.sqrt(np.asarray(jac.multiply(jac).sum(0)).ravel())
        fit = lsmr(
            jac @ sp.diags(1 / scale), err.ravel(), atol=1e-9, btol=1e-9, maxiter=220
        )
        print("balance iterations", fit[1:4])
        step = fit[0] / scale
        h += step[:count]
        offset += step[count : 2 * count]
        g += step[2 * count :]
    return result[:, m:].T.reshape(t - m, n, n)
