"""Locate the reflected calibration spots and register the plate."""

from itertools import combinations, permutations
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.fft import fftn, ifftn, irfft, rfft
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree

H, W, P, T = 23, 67, 11, 180
box = np.array([W * P, H * P])
v, u = np.indices((H, W))
origin = np.c_[u.ravel(), v.ravel()] * P + 5


def fit_camera(images):
    # Estimate microlens locations, widths, gains and nonlinearities from
    # isolated spots, eliminating each local position and peak intensity.
    points = []
    tiles = []
    ry, rx = np.indices((5, 5)).reshape(2, -1) - 2
    coords = np.c_[rx, ry]
    for img in images:
        y, x = np.where(
            (img == maximum_filter(img, size=3, mode="wrap")) & (img > 3600)
        )
        pos = np.c_[x, y]
        keep = cKDTree(pos, boxsize=box).query(pos, k=2)[0][:, 1] >= 5.7
        points.append(pos[keep])
        tiles.append(img[(y[keep, None] + ry) % box[1], (x[keep, None] + rx) % box[0]])
    pos = np.vstack(points)
    samples = np.vstack(tiles) / 12000
    codes = (pos[:, 1] % P) * P + pos[:, 0] % P
    order = np.argsort(codes)
    starts = np.r_[0, np.bincount(codes, minlength=P * P).cumsum()]
    samples = samples[order]
    q = pos[order]
    ids = ((q[:, 1, None] + ry) % P) * P + (q[:, 0, None] + rx) % P
    local = np.column_stack(
        [
            (samples @ coords) / samples.sum(1)[:, None],
            np.log(samples.sum(1) / (2 * np.pi * 0.81**2)),
        ]
    )
    par = np.zeros((P * P, 5))
    par[:, 4] = 0.05
    idx = np.arange(par.size).reshape(par.shape)
    fixed = np.zeros((3,) + par.shape)
    for i in range(3):
        fixed[i, :, i] = 1
    gx = fixed.reshape(3, -1)
    for tol in [3000, 1900, 850, 340, 130, 45, 18, 7, 3, 1.7, 1.2, 1.2]:
        p = par[ids]
        delta = coords + p[:, :, :2] - local[:, None, :2]
        x, y = delta.transpose(2, 0, 1)
        scale = np.exp(-2 * p[:, :, 3]) / 0.81**2
        r2 = (x * x + y * y) * scale
        u = np.exp(local[:, 2, None] - 0.5 * r2)
        g = np.exp(p[:, :, 2])
        pred = g * u * (1 + p[:, :, 4] * u)
        e = samples - pred
        err = np.max(abs(e), axis=1) * 12000
        wt = 1 / np.sqrt(1 + (err / tol) ** 2)
        a = (pred + g * u * u * p[:, :, 4]) * wt[:, None]
        j = np.stack([a * x * scale, a * y * scale, a], axis=-1)
        b = np.stack(
            [
                -j[:, :, 0],
                -j[:, :, 1],
                pred * wt[:, None],
                r2 * a,
                g * u * u * wt[:, None],
            ],
            axis=-1,
        )
        e *= wt[:, None]
        jt = j.transpose(0, 2, 1)
        h = jt @ j
        hinv = np.linalg.inv(h + np.eye(3) * 1.0e-14)
        rhs = jt @ e[..., None]
        cross = (jt[:, :, :, None] * b[:, None]).reshape(len(q), 3, -1)
        rest = hinv @ cross
        # Schur complement with three gauge conditions. Group spots by
        # detector phase so updates share a small block of the normal matrix.
        m = gx.T @ gx + np.eye(par.size) * 1.0e-7
        r = -(gx.T @ (gx @ par.ravel()))
        for k in range(P * P):
            first, last = starts[k : k + 2]
            if first == last:
                continue
            sub = slice(first, last)
            basis = idx[ids[first]]
            vals = b[sub].transpose(1, 0, 2)
            m[basis[:, :, None], basis[:, None, :]] += vals.transpose(0, 2, 1) @ vals
            r[basis] += np.einsum("mpq,mp->pq", b[sub], e[sub])
            rule = basis.ravel()
            proj = rest[sub].reshape(-1, len(rule)).T
            m[np.ix_(rule, rule)] -= proj @ cross[sub].reshape(-1, len(rule))
            r[rule] -= proj @ rhs[sub].ravel()
        dp = np.linalg.solve(m, r).reshape(-1, 5)
        dloc = hinv @ (rhs - jt @ np.sum(dp[ids] * b, axis=2)[..., None])
        par += dp
        local += np.clip(dloc[:, :, 0], -0.4, 0.4)
    print("Calibration cores", len(samples), (err < 1.5).sum(), flush=True)
    return par.reshape(P, P, 5)


def spots(img, cam):
    tile = np.tile(cam, (H, W, 1))
    y = img / (12000 * np.exp(tile[:, :, 2]))
    img = 24000 * y / (1 + np.sqrt(1 + 4 * y * tile[:, :, 4]))
    # One seed per local extremum. Estimate subpixel centers and deblend.
    y, x = np.where((img == maximum_filter(img, size=3, mode="wrap")) & (img > 3200))
    q = np.c_[x, y]
    sigma = 0.81
    radius = 4
    ry, rx = np.indices((2 * radius + 1, 2 * radius + 1)).reshape(2, -1) - radius
    r = np.c_[rx, ry].astype(float)
    roi = np.flatnonzero(np.max(abs(r), axis=1) <= 1)
    ix = (x[:, None] + rx) % box[0]
    iy = (y[:, None] + ry) % box[1]
    delta = np.zeros((len(q), 2))
    level = img[y, x].copy()
    detector = tile[iy, ix]
    r = r[None, :, :] + detector[:, :, :2]
    core = r[:, roi]
    scale = np.exp(-2 * detector[:, :, 3]) / (2 * sigma * sigma)
    for it in range(10):
        d = r - delta[:, None, :]
        g = np.exp(-scale * (d[:, :, 0] ** 2 + d[:, :, 1] ** 2))
        sim = np.zeros_like(img)
        np.add.at(sim, (iy, ix), level[:, None] * g)
        residual = (img - sim)[iy[:, roi], ix[:, roi]]
        jac = np.dstack(
            [
                g[:, roi],
                g[:, roi, None] * (core - delta[:, None]) * (2 * scale[:, roi, None]),
            ]
        )
        deriv = jac.transpose(0, 2, 1)
        update = np.linalg.solve(deriv @ jac, deriv @ residual[:, :, None])[..., 0]
        delta += np.clip(update[:, 1:] / level[:, None], -0.4, 0.4)
        delta = np.clip(delta, -0.88, 0.88)
        level = np.clip(level + update[:, 0], 1000, 22500)
    valid = (np.max(abs(residual), axis=1) < 4) & (level > 7596) & (level < 11204)
    return (q[valid] + delta[valid]) % box


def dewarp(x, coefficients, derivative=False):
    p = x.copy()
    if derivative:
        jac = np.zeros((len(p), 2, 16))
    for k in range(3, -1, -1):
        axis = k % 2
        w = 2 * np.pi / P * (np.arange(2) + 1 + 2 * (k // 2))
        a = p[:, 1 - axis, None] * w
        cs = np.stack((np.cos(a), np.sin(a)), axis=2)
        v = coefficients[4 * k : 4 * k + 4].reshape(2, 2)
        p[:, axis] -= (v * cs).sum(axis=(1, 2))
        if derivative:
            d = ((v[:, 1] * cs[:, :, 0] - v[:, 0] * cs[:, :, 1]) * w).sum(1)
            jac[:, axis] -= jac[:, 1 - axis] * d[:, None]
            jac[:, axis, 4 * k : 4 * k + 4] = -cs.reshape(len(p), 4)
    return (p, jac) if derivative else p


def fit_glass(c):
    # The unlabelled triplets give three signed translation peaks and their opposites.
    i, j = np.triu_indices(len(c), 1)
    delta = (c[j] - c[i] + box / 2) % box - box / 2
    delta *= np.where(delta[:, 0] > 0, 1, -1)[:, None]
    signed = np.r_[delta, -delta]
    hist = np.histogram2d(
        *(signed + box / 2).T, bins=2 * box, range=[[0, box[0]], [0, box[1]]]
    )[0]
    from scipy.ndimage import gaussian_filter

    sm = gaussian_filter(hist, 0.95)
    coeff = np.zeros(20)
    for k, (lo, hi) in enumerate([([98, 30], [162, 90]), ([243, -82], [312, -23])]):
        a, b = 2 * np.array(lo) + box
        e, f = 2 * np.array(hi) + box
        sub = sm[a:e, b:f]
        ix = np.array(np.unravel_index(np.argmax(sub), sub.shape))
        coeff[16 + 2 * k : 18 + 2 * k] = (ix + 0.5) / 2 + lo
    for radius in (
        [1.8] * 4 + [0.8] * 4 + [0.15] * 4 + [0.03] * 3 + [0.004] * 2 + [0.0004] * 3
    ):
        p, jac = dewarp(c, coeff, True)
        tree = cKDTree(p % box, boxsize=box)
        lhs = []
        rhs = []
        sizes = []
        for k in range(2):
            base = 16 + 2 * k
            y = p + coeff[base : base + 2]
            err, pair = tree.query(y % box)
            ix = np.flatnonzero(err < radius)
            jt = pair[ix]
            res = (p[jt] - y[ix] + box / 2) % box - box / 2
            a = np.zeros((len(jt), 2, 20))
            a[:, :, :16] = jac[jt] - jac[ix]
            a[:, 0, base] = -1.0
            a[:, 1, base + 1] = -1.0
            weights = 1 / np.sqrt(1 + np.square(2 * err[ix] / radius))
            lhs.append((a * weights[:, None, None]).reshape(-1, 20))
            rhs.append((-res * weights[:, None]).ravel())
            sizes.append(len(ix))
        step = np.linalg.lstsq(np.vstack(lhs), np.concatenate(rhs), rcond=None)[0]
        coeff += step
    print("Recovered translation supports", sizes)
    return coeff


def clusters(centers):
    count = 32768
    hor = [-2, -1, 1, 2]
    groups = {}
    for a in [None] + hor:
        arrays = [
            (p[:, 1] if a is None else p[:, 0] - a * p[:, 1]) % P for p in centers
        ]
        f = rfft(
            [
                np.bincount(np.rint(y * count / P).astype(int) % count, minlength=count)
                for y in arrays
            ]
        )
        peaks = np.zeros((12, 12))
        lag = np.zeros((12, 12))
        for i in range(12):
            corr = irfft(f * f[i].conj())
            corr += np.roll(corr, 1, axis=1) + np.roll(corr, -1, axis=1)
            peaks[i] = corr.max(axis=1)
            lag[i] = (
                ((corr.argmax(axis=1) + count // 2) % count - count // 2) * P / count
            )
        clique_size = 4 if a is None else 6
        target = 36 if a is None else 15
        cut = np.sort(peaks[np.triu_indices(12, 1)])[-target - 1 : -target + 1].mean()
        cliques = [
            list(c)
            for c in combinations(range(12), clique_size)
            if all(peaks[i, j] > cut for i, j in combinations(c, 2))
        ]
        assert len(cliques) == (6 if a is None else 1)
        for k, ids in enumerate(cliques):
            offset = lag[np.ix_(ids, ids)].mean(axis=0)
            offset -= offset.mean()
            y = [arrays[i] for i in ids]
            for tol in [0.00043, 0.00035, 0.0003, 0.0003, 0.00026]:
                tree = [
                    cKDTree(((t - b) % P)[:, None], boxsize=P)
                    for t, b in zip(y, offset)
                ]
                move = np.zeros((clique_size, clique_size))
                for i, j in combinations(range(clique_size), 2):
                    diff, neighbor = tree[j].query(tree[i].data)
                    dz = tree[j].data[neighbor, 0] - tree[i].data[:, 0]
                    val = np.median(dz[diff < tol])
                    move[i, j] = val
                    move[j, i] = -val
                offset += move.mean(0)
            values = {}
            for i, idx in enumerate(ids):
                hits = [
                    tree[j].query(tree[i].data)[0] < 0.00035
                    for j in range(clique_size)
                    if i != j
                ]
                values[idx] = (offset[i], np.sum(hits, axis=0))
            groups[("b", k) if a is None else ("a", a)] = values
    stations = []
    for i in range(12):
        x = [(a, g[i]) for (kind, a), g in groups.items() if kind == "a" and i in g]
        y = [(b, g[i]) for (kind, b), g in groups.items() if kind == "b" and i in g]
        assert len(x) == len(y) == 2
        same = np.dot(x[0][1][1] - x[1][1][1], y[0][1][1] - y[1][1][1])
        for (a, (dx, _)), (b, (dy, _)) in zip(x, y if same > 0 else y[::-1]):
            stations.append((i, a, b, np.array([dx + a * dy, dy])))
    assert len(set((a, b) for i, a, b, e in stations)) == 24
    return stations


def intercepts(planes, tol):
    # Two magnifications with equal b give the same y. Their x separation
    # determines a signed slope and hence the zero-angle intercept.
    tracks = []
    trees = [cKDTree(p[:, 1, None], boxsize=box[1]) for p, a, b in planes]
    for i, j in combinations(range(len(planes)), 2):
        x, a, b = planes[i]
        y, c, d = planes[j]
        if b != d:
            continue
        hits = trees[i].sparse_distance_matrix(trees[j], tol, output_type="ndarray")
        p = x[hits["i"]]
        q = y[hits["j"]]
        g = ((p[:, 0] - q[:, 0] + box[0] / 2) % box[0] - box[0] / 2) / (a - c)
        intercept = (p - g[:, None] * np.array([a, 1])) % box
        tracks.append(
            np.c_[intercept, g, np.full(len(g), b), np.full(len(g), abs(a - c))]
        )
    return np.vstack(tracks)


def links(tracks, tol):
    keys = cKDTree(tracks[:, :2], boxsize=box)
    i, j = keys.query_pairs(tol, p=np.inf, output_type="ndarray").T
    valid = tracks[i, 3] != tracks[j, 3]
    return tracks[i[valid]], tracks[j[valid]]


def vertical_labels(p, q):
    i, j = p[:, 3].astype(int), q[:, 3].astype(int)
    z = p[:, 2] - q[:, 2]
    groups = np.array(list(combinations(range(6), 2)))
    distances = []
    for k, l in groups:
        ok = ((i == k) & (j == l)) | ((i == l) & (j == k))
        distances.append(np.median(abs(z[ok])))
    perms = np.array(list(permutations([-3, -2, -1, 1, 2, 3])))
    spans = abs(perms[:, groups[:, 0]] - perms[:, groups[:, 1]])
    v = perms[(spans @ distances).argmax()]
    # Resolve the remaining reflection by the bounds on the zero-tilt origins.
    dx = z / (v[i] - v[j])
    sx = p[:, 0] - 5
    if np.mean(abs((sx - dx + P / 2) % P - P / 2)) > np.mean(
        abs((sx + dx + P / 2) % P - P / 2)
    ):
        v = -v
    return v


def hypothesize(p, q):
    d = (p[:, 2] - q[:, 2]) / (p[:, 3] - q[:, 3])
    slope = np.c_[d, p[:, 2] - d * p[:, 3]]
    offset = p[:, :2] - 5 - np.c_[d, np.zeros(len(d))]
    rx, ry = np.rint(offset / P).astype(int).T
    site = rx % W + W * (ry % H)
    dev = (offset + P / 2) % P - P / 2
    return site, np.c_[slope, dev]


def sort_planes(centers):
    stations = clusters(centers)
    aligned = [
        ((centers[i] - e - np.sign(a) * np.array([121, 66])) % box, a, g)
        for i, a, g, e in stations
    ]
    p, q = links(intercepts(aligned, 0.0006), 0.0025)
    vertical = vertical_labels(p, q)
    print("Recovered angular labels", vertical)
    return [(x, a, vertical[g]) for x, a, g in aligned]


def angular(a, b):
    return np.array([[1 + a * b, a, 1, 0], [b, 1, 0, 1]])


def triples(planes, tol):
    tr = intercepts(planes, 2 * tol)
    out = []
    for points, a, b in planes:
        # The common intercept determines the invariant line for every
        # other viewing angle. Seek third observations along that line.
        p = tr[tr[:, 3] != b]
        line = np.array([1, -a])
        z = cKDTree(((p[:, :2] @ line) % P)[:, None], boxsize=P)
        w = cKDTree(((points @ line) % P)[:, None], boxsize=P)
        hit = z.sparse_distance_matrix(w, 15 * tol, output_type="ndarray")
        u = p[hit["i"]]
        v = points[hit["j"]]
        g = (v[:, 1] - u[:, 1] + box[1] / 2) % box[1] - box[1] / 2
        dx = (v[:, 0] - u[:, 0] - a * g + box[0] / 2) % box[0] - box[0] / 2
        keep = (abs(dx) <= 15 * tol) & (abs(g) <= 88 + 4 * tol)
        out.append(np.c_[u[keep], g[keep], np.full(sum(keep), b)])
    z = np.vstack(out)
    return z[:, :5], np.c_[z[:, :2], z[:, 5:]]


def fit(planes):
    p, q = triples(planes, 0.00017)
    r, s = hypothesize(p, q)
    good = (abs(s[:, :2]) <= 26.01).all(1) & (abs(s[:, 2:]) <= 2.21).all(1)
    r = r[good]
    s = s[good]
    key = np.column_stack([r, np.rint(s[:, :2] / 0.012)])
    keep = np.unique(key, axis=0, return_index=True)[1]
    r, s = r[keep], s[keep]
    trees = [cKDTree(x, boxsize=box) for x, a, b in planes]
    matrices = np.stack([angular(a, b) for x, a, b in planes])
    gram = (matrices.swapaxes(1, 2) @ matrices).reshape(len(planes), 16)
    for radius in [0.03, 0.002, 0.00035]:
        residual = []
        for tree, m in zip(trees, matrices):
            pred = origin[r] + s @ m.T
            _, ix = tree.query(pred % box)
            residual.append((tree.data[ix] - pred + box / 2) % box - box / 2)
        err = np.stack(residual, axis=1)
        valid = np.max(abs(err), axis=2) < radius
        lhs = (valid @ gram).reshape(-1, 4, 4)
        rhs = np.einsum("qti,tij->qj", err * valid[:, :, None], matrices)
        s += np.linalg.solve(lhs + np.eye(4) * 1e-8, rhs[..., None])[..., 0]
    score = valid.sum(1)
    support = np.zeros(H * W, int)
    np.maximum.at(support, r, score)
    print("Stations per mirror", np.bincount(support))
    ans = np.full((H * W, 4), np.nan)
    choose = score == support[r]
    ans[r[choose]] = s[choose]
    return ans


def discrete_scale(y, x):
    from scipy.linalg import qr

    # Search over eight commands with small uncertainty and independent
    # responses. Every proposed integer set predicts a whole output panel.
    center = np.tile([0.185, 0.0], 4)
    half = np.tile([0.10, 0.07], 4)
    mid = y + x @ center
    width = abs(x) @ half + 0.005
    lo = np.maximum(-66, np.ceil(mid - width).astype(int))
    hi = np.minimum(66, np.floor(mid + width).astype(int))
    size = hi - lo + 1
    assert size.min() > 0
    # Pivot the normalized displacement fields in favor of narrow intervals.
    ix = qr((x / (size[:, None] ** 1.45)).T, pivoting=True, mode="economic")[2][:8]
    mat = x[ix]
    sep = np.linalg.inv(mat)
    full = size[ix]
    count = np.prod(full)
    print("Possible anchor commands", count)
    steps = np.r_[1, np.cumprod(full)[:-1]]
    bound = 0.005 * (1 + abs(x @ sep).sum(1))
    tests = np.argsort(bound)
    proposals = []
    for start in range(0, count, 20000):
        vals = (
            lo[ix]
            + np.arange(start, min(count, start + 20000))[:, None] // steps % full
        )
        theta = (vals - y[ix]) @ sep.T
        theta = theta[(abs(theta - center) <= half + 0.005 * abs(sep).sum(1)).all(1)]
        for j in tests[:55]:
            if not len(theta):
                break
            p = theta @ x[j] + y[j]
            theta = theta[abs(p - p.round()) <= bound[j]]
        if len(theta):
            proposals.extend(theta)
    assert len(proposals) == 1
    param = proposals[0]
    for _ in range(2):
        c = y + x @ param
        param = np.linalg.lstsq(x, c.round() - y, rcond=None)[0]
    result = y + x @ param
    print("Fitted plate stiffness", param, abs(result - result.round()).max())
    return result


def recover(s):
    panel = s.reshape(H, W, 2)

    def diff(direction):
        return panel - 0.5 * (
            np.roll(panel, direction, axis=(0, 1))
            + np.roll(panel, -np.array(direction), axis=(0, 1))
        )

    features = np.stack([diff(v) for v in [(0, 1), (1, 0), (1, 1), (-1, 1)]], axis=2)
    c = np.column_stack(
        [
            discrete_scale(s[:, k], features[..., :: 1 - 2 * k].reshape(-1, 8))
            for k in [0, 1]
        ]
    )
    assert np.abs(c - c.round()).max() < 0.005
    return (c.round().astype(int).reshape(H, W, 2) + 33) % 67 - 33


def rephase(s, stiff):
    f = np.fft.fft2(s.reshape(H, W, 2), axes=(0, 1))
    return np.fft.ifft2((stiff @ f[..., None])[..., 0], axes=(0, 1)).real.reshape(-1, 2)


def register_vibration(raw):
    # Most correlated translated frames are two samples apart. Trace
    # each resulting path with its accumulated spatial shifts.
    from scipy.fft import irfft2, rfft2

    fields = raw.transpose(2, 3, 0, 1)
    h = (fields - fields.mean((2, 3), keepdims=True)) / fields.std(
        (2, 3), keepdims=True
    )
    f = rfft2(h.astype("f"))
    score = np.empty((T, T))
    peak = np.empty((T, T), int)
    for i in range(T):
        dots = irfft2((f * f[i].conj()).sum(axis=1), s=(H, W)).reshape(T, -1)
        score[i] = dots.max(1) / (2 * H * W)
        peak[i] = dots.argmax(1)
    edges = np.sort(score[np.triu_indices(T, 1)])
    links = score > np.mean(edges[-(T - 1) : -(T - 3)])
    np.fill_diagonal(links, False)
    ends = np.where(links.sum(1) == 1)[0]
    assert len(ends) == 4 and 0 in ends
    paths = []
    done = set()
    for first in [0, *ends]:
        if first in done:
            continue
        at = first
        shift = np.array([0, 0])
        frames = []
        while True:
            frames.append(np.roll(fields[at], -shift, axis=(1, 2)))
            done.add(at)
            nxt = set(np.flatnonzero(links[at])) - done
            if not nxt:
                break
            assert len(nxt) == 1
            neighbor = nxt.pop()
            shift += divmod(peak[at, neighbor], W)
            at = neighbor
        assert len(frames) == T // 2
        paths.append(np.stack(frames))
    # For an odd time lag, compare even→odd and odd→even correlations.
    # At fixed lag their spatial peaks differ by twice the residual drift.
    a, b = paths
    fa = fftn(a, axes=(0, 2, 3))
    labels = []
    for z in [b, b[::-1]]:
        fb = fftn(z, axes=(0, 2, 3))
        cross = ifftn(fa.conj() * fb[:, 0:1], axes=(0, 2, 3)).real
        back = np.roll(ifftn(fb.conj() * fa[:, 0:1], axes=(0, 2, 3)).real, -1, axis=0)
        weights = cross.max((2, 3)) + back.max((2, 3))
        idx = np.unravel_index(weights.argmax(), weights.shape)
        delta = np.array(divmod(cross[idx].argmax(), W)) - np.array(
            divmod(back[idx].argmax(), W)
        )
        shift = delta * ((np.array([H, W]) + 1) // 2) % [H, W]
        labels.append((weights[idx], np.roll(z, -shift, axis=(2, 3))))
    other = max(labels, key=lambda x: x[0])[1]
    return np.stack([a, other], axis=1).reshape(T, 2, H, W).transpose(2, 3, 0, 1)


def load_bonds(folder):
    data = np.asarray(Image.open(Path(folder) / "modes.png"), float)
    return np.sinh(
        data.reshape(2, 12, H, 15, W).transpose(2, 4, 1, 3, 0).reshape(H, W, T, 2)
        / 19800
    )


def steps(amplitude):
    # Compare spectra at two outputs to estimate shear by common inputs.
    arr = fftn(amplitude**2, axes=(0, 1, 2))
    shifted = []
    for i in range(2):
        s = ifftn(np.conj(arr[:, :, :, i]) * arr[:, :, :, 0]).real
        index = np.unravel_index(s[:, 1:34].argmax(), (H, 33, T))
        shifted.append(np.array(index) + [0, 1, 0])
    return np.stack(shifted)


signs = np.stack([np.ones(32), *(1 - 2 * np.indices((2,) * 5).reshape(5, 32))], axis=1)


def system(amplitude, shift):
    p = np.arange(H * W * T).reshape(H, W, T)
    pts = np.stack([p] + [np.roll(p, -s, (0, 1, 2)) for s in shift], axis=3).reshape(
        -1, 3
    )
    ix = (pts[..., None] * 2 + np.arange(2)).reshape(-1, 6)
    return ix, amplitude.ravel()[ix]


def curls(z):
    return np.column_stack([z[:, 4:] - z[:, :2], z[:, :2] - z[:, 2:4]])


def fit_B(data):
    # Three arbitrary closure equations determine the unknown mixer up to
    # channel reflections fixed by its bounds. Vote on disjoint sets.
    pick = data[np.linspace(0, len(data) - 1, 3400, dtype=int)]
    options = np.indices((32,) * 3).reshape(3, -1).T
    z = pick[:3][None] * signs[options]
    mat = curls(z.reshape(-1, 6)).reshape(-1, 3, 4)
    stable = abs(np.linalg.det(mat[:, :, 1:])) > 0.0001
    v = np.linalg.solve(mat[stable, :, 1:], -mat[stable, :, :1])[..., 0]
    v = v[
        np.all(
            (v >= np.array([-0.49, 0.25, 0.8])) & (v <= np.array([-0.19, 0.57, 1.16])),
            axis=1,
        )
    ]
    z = pick[3:128, None] * signs[None]
    test = curls(z.reshape(-1, 6)).reshape(-1, 32, 4)
    trial = np.c_[np.ones(len(v)), v]
    er = abs(test @ trial.T).min(axis=1)
    best = trial[np.median(er, axis=0).argmin()]
    for _ in range(5):
        b = best.reshape(2, 2)
        coeff = np.r_[b[1] - b[0], -b[1], b[0]]
        err = abs((pick * coeff) @ signs.T)
        sel = err.argmin(1)
        z = curls(pick * signs[sel])
        residual = z @ best
        lim = np.median(abs(residual)) * 5
        good = abs(residual) < lim
        best[1:] = np.linalg.lstsq(z[good, 1:], -z[good, 0], rcond=None)[0]
    return best.reshape(2, 2)


def recover_signs(ix, data, b):
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import breadth_first_order

    coeff = np.r_[b[1] - b[0], -b[1], b[0]]
    probs = data * coeff
    e = abs(probs @ signs.T)
    sel = e.argmin(1)
    alt = np.partition(e, 1, axis=1)[:, 1]
    idx = ix[alt > 0.00075]
    rel = signs[sel[alt > 0.00075], 1:].ravel().astype(np.int8)
    a = idx[:, 0].repeat(5)
    b = idx[:, 1:].ravel()
    nc = 2 * len(data)
    adj = csr_matrix((rel, (a, b)), shape=(nc, nc))
    adj = adj + adj.T
    nodes, par = breadth_first_order(adj, idx[0, 0], directed=True)
    root = nodes[0]
    par[root] = root
    node = nodes[1:]
    s = np.zeros(nc, np.int32)
    s[root] = 1
    s[node] = np.asarray(adj[node, par[node]]).ravel()
    while np.any(par[node] != root):
        s[node] *= s[par[node]]
        par[node] = par[par[node]]
    print("graph", len(node), nc, np.unique(abs(s), return_counts=True))
    # Complete disconnected weak triangles with their neighbors.
    for _ in range(5):
        edge = np.any(s[ix] == 0, axis=1)
        known = s[ix[edge]]
        options = known @ signs.T
        valid = abs(options) == np.sum(abs(known), axis=1, keepdims=True)
        err = np.where(valid, e[edge], np.inf)
        ix0 = err.argmin(1)
        k = np.arange(len(ix0))
        orientation = np.sign(options[k, ix0])
        h = signs[ix0] * orientation[:, None]
        s[ix[edge]] = h
        if np.all(s):
            break
    assert np.all(abs(s) == 1)
    return s


def phase(folder):
    e = register_vibration(load_bonds(folder))
    shifts = steps(e)
    ix, data = system(e, shifts)
    b = fit_B(data)
    s = recover_signs(ix, data, b)
    signed = data * s[ix]
    c = curls(signed)
    b.ravel()[1:] = np.linalg.lstsq(c[:, 1:], -c[:, 0], rcond=None)[0]
    print("Vibration shifts", shifts, "mixer", b, "max curl", abs(c @ b.ravel()).max())
    rhs = fftn((signed[:, :2] @ b.T).reshape(H, W, T, 2), axes=(0, 1, 2))
    f = np.indices((H, W, T)).transpose(1, 2, 3, 0) / [H, W, T]
    h = np.exp(2j * np.pi * (f @ shifts.T)) - 1
    denom = (abs(h) ** 2).sum(3)
    denom[0, 0, 0] = 1
    out = ifftn((h.conj() * rhs).sum(3) / denom).real
    return out


def bands(obs):
    from scipy.fft import fft, fft2, ifft2

    n = 1024
    f = 2 * np.pi * np.arange(1, n // 2) / n
    # Complex spatial coefficients contain both travelling senses.
    y = fft(obs * np.hanning(obs.shape[-1]), n, axis=-1)
    power = np.abs(y[..., 1 : n // 2]) ** 2 + np.abs(y[..., -1 : n // 2 : -1]) ** 2
    p = power.reshape(-1, len(f))
    z = fft2(power, axes=(0, 1))
    shift = ifft2(np.sum(abs(z) ** 2, axis=2)).real
    shift[0, 0] = 0
    d = np.array(np.unravel_index(shift.argmax(), shift.shape))
    bound = np.array([H, W])
    q = (d * ((bound + 1) // 2)) % bound
    if q[1] > W // 2:
        q = bound - q
    peaks = []
    for lo, hi in [(1.01, 1.5), (1.61, 2.1)]:
        valid = (f >= lo) & (f <= hi)
        first = f[(p * valid).argmax(1)]
        second = f[(p * (valid & (abs(f - first[:, None]) > 0.084))).argmax(1)]
        peaks.extend([first, second])
    w = np.stack(peaks, axis=1)
    w[0, 1] = w[0, 0]
    w[0, 3] = w[0, 2]
    return q, w


def harmonic(y, w, niter):
    # For given trial resonances, eliminate the complex amplitudes analytically.
    t = np.arange(y.shape[1]) - (y.shape[1] - 1) * 0.5
    for it in range(niter + 1):
        phi = w[:, None, :] * t[None, :, None]
        c, s = np.cos(phi), np.sin(phi)
        m = np.concatenate([c, s], axis=2)
        p = m.transpose(0, 2, 1)
        mm = p @ m
        a = np.linalg.solve(mm, p @ y[..., None])[..., 0]
        if it == niter:
            break
        u, v = np.split(a, 2, axis=1)
        der = t[None, :, None] * (c * v[:, None, :] - s * u[:, None, :])
        # Project derivative columns away from amplitude subspace.
        r = der - m @ np.linalg.solve(mm, p @ der)
        g = r.conj().transpose(0, 2, 1)
        err = y - (m @ a[..., None])[..., 0]
        dw = np.linalg.solve((g @ r).real, (g @ err[..., None]).real)[..., 0]
        w += dw
    return w, a.reshape(len(y), 2, -1).transpose(0, 2, 1)


def demodulate(obs, w, q, niter):
    y = obs.reshape(H * W, -1)
    a = np.zeros((H * W, 4, 2), complex)
    w[1:], a[1:] = harmonic(y[1:], w[1:], niter)
    w0, a0 = harmonic(y[:1], w[0:1, ::2], niter)
    w[:1] = w0.repeat(2, axis=1)
    a[:1] = a0.repeat(2, axis=1)
    ix = np.arange(W * H).reshape(H, W)
    plus = np.roll(ix, -q, axis=(0, 1)).ravel()
    minus = np.roll(ix, q, axis=(0, 1)).ravel()
    freq = []
    dirs = []
    coeff = []
    for i in [0, 2]:
        z = w[:, i : i + 2]
        diff = abs(z[plus, :, None] - z[minus, None, :])
        best = diff.reshape(ix.size, 4).argmin(1)
        k = best // 2 + i
        j = best % 2 + i
        # The pair at zero shares both tones by conjugacy. Exclude those
        # already identified at the two neighboring physical frequencies.
        k[0] = i + 1 - (j[plus[plus[0]]] - i)
        j[0] = i + 1 - (k[minus[minus[0]]] - i)
        v = (w[plus, k] + w[minus, j]) * 0.5
        x = a[plus, k]
        y = a[minus, j]
        rot = (x.conj() * y).sum(1)
        # At physical frequency q the two copies of one sideband merge
        # into the real DC observation. The two quadratures recover its phase.
        for center in np.flatnonzero(minus == 0):
            t = np.linalg.solve(
                2 * np.stack([x[center].real, -x[center].imag], axis=1), y[center].real
            )
            z = t[0] + 1j * t[1]
            rot[center] = z
            rot[np.flatnonzero(plus == 0)] = z
            y[center] = x[center] * z
            x[plus == 0] = y[center].conj()
        rot /= abs(rot)
        if i == 2:
            rot *= -1
        freq.append(v)
        dirs.append(rot)
        coeff.append((x, y))
    ang = 0.5 * np.angle(dirs[0] + dirs[1])
    return np.stack(freq, axis=1), ang, coeff


def synthesize(w, ang, coeff):
    from scipy.fft import ifft2

    t = np.arange(T) - (T - 1) / 2
    parts = 0
    for i, (x, y) in enumerate(coeff):
        e = np.exp(1j * (ang + i * np.pi / 2))
        a = x * e[:, None] + y * e.conj()[:, None]
        phi = t[None, :] * w[:, i, None]
        parts += (np.cos(phi) * a[:, 0, None] + np.sin(phi) * a[:, 1, None])[
            ..., None
        ] * np.stack([e.real, e.imag], axis=1)[:, None]
    # Real free motion.
    return ifft2(parts.reshape(H, W, -1, 2), axes=(0, 1), norm="ortho").real


def analyze(folder):
    from scipy.fft import fft2

    raw = phase(folder)
    signal = raw.copy()
    aux = signal.copy()
    for it in range(17):
        obs = fft2(aux, axes=(0, 1), norm="ortho")
        if it == 0:
            q, w = bands(obs)
            print("Carrier", q)
            i, j = np.indices((H, W))
            base = 2 * np.pi * (i * q[0] / H + j * q[1] / W)
            coeff = np.zeros((H, W, 4))
            coeff[..., 1] = 1
        omega, ang, vals = demodulate(obs, w, q, 3 if it == 0 else 1)
        fields = synthesize(omega, ang, vals)
        x, y = fields[..., 0], fields[..., 1]
        # Alternate modal reconstruction with an independent four-parameter
        # least squares correction of each analyzer.
        for _ in range(3):
            d, a, b, c = coeff[..., None].transpose(2, 0, 1, 3)
            ca = np.cos(base[..., None] + d)
            sa = np.sin(base[..., None] + d)
            u = x * ca + y * sa
            dv = (y * ca - x * sa) * (a + 2 * b * u + 3 * c * u * u)
            h = np.stack([dv, u, u**2, u**3], axis=-1)
            r = signal - u * (a + u * (b + u * c))
            ht = h.swapaxes(-2, -1)
            change = np.linalg.solve(ht @ h, ht @ r[..., None])[..., 0]
            coeff += change
            coeff[..., 0] -= coeff[..., 0].mean()
            coeff[..., 1:] /= coeff[..., 1].mean() ** np.arange(1, 4)
            signal -= r.mean()
        # Remove estimated detector imperfections from the measured wave.
        d, a, b, c = coeff[..., None].transpose(2, 0, 1, 3)
        ca = np.cos(base[..., None] + d)
        sa = np.sin(base[..., None] + d)
        v = signal.copy()
        for _ in range(6):
            v -= (v * (a + v * (b + v * c)) - signal) / (a + 2 * b * v + 3 * c * v * v)
        aux = (
            v + x * (np.cos(base[..., None]) - ca) + y * (np.sin(base[..., None]) - sa)
        )
    print("Vibration readout RMS error after inverse asinh", np.sqrt(np.mean(r**2)))
    e = np.stack([np.cos(ang), np.sin(ang)], axis=1)
    mat = e[:, :, None] * e[:, None, :]
    k = 2 - 2 * np.cos(omega)
    return (
        np.eye(2) * k[:, 1, None, None] + (k[:, 0] - k[:, 1])[:, None, None] * mat
    ).reshape(H, W, 2, 2)


def rectify(folder, counts):
    from pathlib import Path

    from PIL import Image

    images = [
        np.asarray(Image.open(Path(folder) / f"rack_{i:02d}.png"), float)
        for i in range(12)
    ]
    glass = np.asarray(Image.open(Path(folder) / "glass.png"), float)
    camera = fit_camera(images + [glass])
    labels = [spots(im, camera) for im in images]
    coeff = fit_glass(spots(glass, camera))
    s = fit(sort_planes([dewarp(x, coeff) % box for x in labels]))
    mirror = recover(rephase(s[:, :2], analyze(folder)))
    rr, cc = np.indices((W, W))
    p = np.asarray(counts)
    for layer in mirror[::-1]:
        p = p[:, (rr + layer[None, :, 1]) % W, cc]
        p = p[:, rr, (cc + layer[:, 0, None]) % W]
    return p
