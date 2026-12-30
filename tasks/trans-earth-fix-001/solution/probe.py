"""Calibrate overlapping polarimeter rosettes and recover the two relay stacks."""

import ctypes
import subprocess
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import cv2
import numpy as np
from scipy.sparse import bsr_matrix
from scipy.sparse.linalg import spsolve
from strobe import cycle, integral, options

D, H, W = 26, 15, 16
R = H * W
STEPS = [(i, j) for i in range(-2, 3) for j in range(-2, 3) if i or j]


@lru_cache(maxsize=1)
def cpp():
    tmp = TemporaryDirectory()
    obj = Path(tmp.name) / "roses.so"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-shared",
            "-fPIC",
            str(Path(__file__).with_name("roses.cpp")),
            "-o",
            str(obj),
        ],
        check=True,
    )
    normal = ctypes.CDLL(str(obj)).normal
    normal.argtypes = [
        np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    ] * 4
    normal.restype = ctypes.c_double
    return tmp, normal


def read_spots(data):
    # Fit the two center offsets, the complex radius, brightness and
    # three differences on all lenslets simultaneously.
    assert data.shape == (234, 248) and data.dtype == np.uint16
    pixel = data.astype(float) / 13000.0
    _, normal = cpp()
    state = np.tile([0.0, 0.0, 7.2, 0.0, 1.0, 0.0, 0.0, 0.0], (R, 1))
    for _ in range(14):
        blocks = np.zeros((R, 15, 8, 8))
        rhs = np.zeros_like(state)
        err = normal(state, pixel, rhs, blocks)
        i, offset = np.where(blocks[:, :, 4, 4] > 0)
        j = i - offset // 5 * W - (offset % 5 - 2)
        a = blocks[i, offset]
        pick = i != j
        y, x = np.r_[i, j[pick]], np.r_[j, i[pick]]
        values = np.concatenate([a, a[pick].transpose(0, 2, 1)])
        index = y.argsort()
        ptr = np.r_[0, np.cumsum(np.bincount(y, minlength=R))]
        gram = bsr_matrix((values[index], x[index], ptr), shape=(8 * R, 8 * R)).tocsc()
        dx = spsolve(gram, rhs.ravel(), permc_spec="NATURAL").reshape(R, 8)
        state += dx
        if abs(dx).max() < 1e-7:
            break
    v = 4095.5 * (1 + state[:, 5:] / state[:, 4:5] / 0.985)
    # Hexagonal symmetry allows a least-squares fit rotated by multiples
    # of 60 degrees. Register the first spot to the stated angle interval.
    angle = np.arctan2(state[:, 3], state[:, 2])
    steps = np.rint(angle * 3 / np.pi).astype(int)
    assert np.max(abs(angle - steps * np.pi / 3)) < 0.191
    v = np.concatenate([v, 8191 - v], axis=1)[
        np.arange(R)[:, None], (np.arange(3) - steps[:, None]) % 6
    ]
    residual = abs(3 * v - (3 * v).round()).max()
    if err * 13000 > 2:
        raise ValueError((err * 13000, residual))
    assert np.all(np.isfinite(v)) and v.round().min() >= 0 and v.round().max() <= 8191
    return v, err * 13000, residual


def observations(root, arm):
    out = [
        read_spots(cv2.imread(str(x), cv2.IMREAD_UNCHANGED))
        for x in sorted(root.glob(f"probe_{arm}_*.png"))
    ]
    assert len(out) == len(STEPS)
    print(
        "max intensity residual",
        max(x[1] for x in out),
        "max distance to nearest integer sum",
        max(x[2] for x in out),
        flush=True,
    )
    return np.array([x[0] for x in out])


def rotations(start):
    from scipy.spatial.transform import Rotation

    value = np.eye(3)[None]
    for t in range(start, start + 13):
        a = 0.31 + 1.73 * t + 0.141 * t * t
        u = np.array([np.cos(a), np.sin(a), 0.0])
        beta = 1.13 + 0.64 * np.cos(0.76 * t + 0.4)
        q = Rotation.from_rotvec(u * beta).as_matrix()
        value = np.concatenate([q.T @ value, q @ value])
    return value


def choices(histories):
    ids = np.repeat(np.arange(R), [len(v) for v in histories])
    angles = np.concatenate(histories, axis=0).transpose(1, 0, 2)
    order = np.array(
        [[(j + s * k) % 6 for k in range(3)] for s in [1, -1] for j in range(6)]
    )
    levels = np.concatenate([angles, 8191 - angles], axis=2)
    values = levels[:, :, order] @ np.array([8192**2, 8192, 1])
    keys, which = np.unique(values, return_inverse=True)
    with TemporaryDirectory() as tmp:
        obj = Path(tmp) / "stokes.so"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-shared",
                "-fPIC",
                str(Path(__file__).with_name("stokes.cpp")),
                "-o",
                str(obj),
            ],
            check=True,
        )
        scan = ctypes.CDLL(str(obj)).scan
        scan.argtypes = (
            [ctypes.c_int]
            + [
                np.ctypeslib.ndpointer(dtype=d, flags="C_CONTIGUOUS")
                for d in [np.int64, np.float64, np.float64, np.int32]
            ]
            + [ctypes.c_int]
        )
        pairs = np.empty((500000, 2), np.int32)
        n = scan(
            len(keys),
            keys.astype(np.int64),
            rotations(0)[:, :, 2].copy(),
            rotations(13),
            pairs,
            len(pairs),
        )
        assert n > 0
        pairs = pairs[:n]
    positions = pairs[:, 0].argsort()
    indices = pairs[positions, 1]
    counts = np.bincount(pairs[:, 0], minlength=len(keys))
    begin = (counts.cumsum() - counts)[which]
    end = begin + counts[which]
    allowed = ((end - begin) > 0).all(axis=0)
    unique = allowed.any(1)
    sizes = np.bincount(ids[unique], minlength=R)
    print("ports by number of admissible histories", np.bincount(sizes))
    assert np.all(sizes == 1)
    allowed = allowed[unique]
    begin, end = begin[:, unique], end[:, unique]
    mask = (end > begin) & allowed
    t, r, mode = np.nonzero(mask)
    num = (end - begin)[mask]
    start = np.repeat(begin[mask], num)
    ranks = np.arange(num.sum()) - np.repeat(np.cumsum(num) - num, num)
    words = indices[start + ranks]
    row = np.repeat(t * R + r, num)
    mode = np.repeat(mode, num)
    bits = (words[:, None] >> np.arange(D)) & 1
    return row, mode, bits


def grid(masks):
    from scipy.cluster.hierarchy import cut_tree, linkage

    i, j = np.triu_indices(24, 1)
    x = np.concatenate([np.einsum("ird,jrd->ijd", f, f) for f in masks], axis=-1)[i, j]
    z = cut_tree(linkage(x, method="ward"), n_clusters=40).ravel()
    largest = np.bincount(z).argsort()[::-1][:2]
    print("counts", np.bincount(z)[largest])
    graph = np.zeros((24, 24))
    graph[i, j] = np.isin(z, largest)
    graph += graph.T
    print("degrees", np.bincount(graph.sum(0).astype(int)))
    from scipy.sparse.csgraph import shortest_path

    dist = shortest_path(graph)
    corners = np.flatnonzero(graph.sum(0) == 2)
    a = corners[0]
    b = next(v for v in corners if dist[a, v] == 4)
    x = (dist[a] - dist[b] + 4) / 2
    y = dist[a] - x
    g = np.stack([y - 2, x - 2], axis=1).astype(int)
    assert set(map(tuple, g)) == set(STEPS)
    return g


def links(f, steps):
    result = []
    for axis in [[1, 0], [0, 1]]:
        i, j = np.where(np.all(steps[:, None] - steps[None, :] == axis, axis=-1))
        a = f[i].transpose(2, 1, 0)
        b = f[j].transpose(2, 0, 1)
        error = abs(a) @ abs(b) - a @ b
        # Find the unique permutation at any one depth by propagating
        # singleton choices. Some layers have several admissible matchings.
        allowed = error < 0.5
        for a in allowed:
            np.fill_diagonal(a, False)
        for a in allowed.copy():
            match = np.full(R, -1)
            while True:
                rows = np.flatnonzero(a.sum(1) == 1)
                if not len(rows):
                    break
                col = a[rows].argmax(1)
                assert len(set(col)) == len(rows)
                match[rows] = col
                a[:, col] = False
            if np.all(match >= 0):
                break
        assert np.all(match >= 0)
        # Every layer depth generates the full cyclic translation group.
        perms = [np.arange(R)]
        while True:
            nxt = match[perms[-1]]
            if np.array_equal(nxt, perms[0]):
                break
            assert len(perms) < 16
            perms.append(nxt)
        n = len(perms)
        assert n in (H, W)
        perms = np.array(perms)
        ok = allowed[:, np.arange(R), perms].all(2)
        assert (ok.sum(1) == 1).all()
        result.append((n, perms, ok.argmax(1)))
    return result


def orientation(steps, f):
    (l, perms, a), (k, other, b) = links(f, steps)
    if l == W:
        l, k = k, l
        perms, other = other, perms
        a, b = b, a
        steps = steps[:, ::-1]
    assert (l, k) == (H, W)
    assert np.all(perms[1, other[1]] == other[1, perms[1]])
    # The two aligned fibers specify the origin and the unit of each axis.
    flat = perms[:, other[:, 0]]
    assert len(np.unique(flat)) == R
    dy, dx = np.argwhere(flat == 1)[0]
    assert np.gcd(dy, H) == 1 and np.gcd(dx, W) == 1
    grid = flat[(np.arange(H) * dy % H)[:, None], np.arange(W) * dx % W]
    feed = grid.ravel().argsort()
    choices = []
    for sv in (1, -1):
        for su in (1, -1):
            depths = np.arange(120)
            ok = ((depths * dy - sv * a[:, None]) % H == 0) & (
                (depths * dx - su * b[:, None]) % W == 0
            )
            if np.all(ok.sum(1) == 1):
                t = ok.argmax(1)
                if np.all(np.diff(t) > 0) and np.all(np.gcd(t, R) == 1):
                    choices.append((steps * [sv, su], feed, t))
    (answer,) = choices
    print("inferred depths", answer[2])
    return answer


@lru_cache(2)
def scan_both(root):
    frames = cycle([observations(root, arm) for arm in (0, 1)])
    data = [choices(options(integral(v))) for v in frames]
    masks = []
    for row, mode, bits in data:
        spec = np.zeros((24 * R, D, 2), bool)
        spec[row[:, None], np.arange(D), bits] = True
        f = (spec[:, :, 1].astype(float) - spec[:, :, 0]).reshape(24, R, D)
        masks.append(f)
    steps = grid(masks)
    maps = [orientation(steps, f) for f in masks]
    assert np.array_equal(maps[0][0], maps[1][0])
    return data, maps


def route(steps, depths):
    u = np.arange(R)
    idx = []
    for dy, dx in steps:
        h = (u[:, None] // W + depths * dy) % H
        w = (u[:, None] % W + depths * dx) % W
        idx.append((np.arange(D) * H + h) * W + w)
    return np.vstack(idx)


def recover(root, arm):
    data, maps = scan_both(root)
    row, mode, bits = data[arm]
    steps, feed, depths = maps[arm]
    row = row // R * R + feed[row % R]
    path = route(steps, depths)
    num = len(path)
    step = 0
    while True:
        step += 1
        mask = np.bincount(row, minlength=num)
        assert mask.min() > 0
        edges = path[row] * 2 + bits
        count = np.bincount(edges.ravel(), minlength=D * R * 2)
        found = np.zeros((num, D, 2), bool)
        found[row[:, None], np.arange(D), bits] = True
        votes = np.bincount(
            (path[:, :, None] * 2 + np.arange(2))[found], minlength=D * R * 2
        )
        valid = (votes[edges] == len(STEPS)).all(axis=1)
        det = np.zeros((num, 12), bool)
        det[row, mode] = True
        valid &= det.reshape(-1, R, 12).all(0)[row % R, mode]
        print("support", step, len(row), valid.sum(), np.sum(votes == 0))
        if valid.all():
            assert len(row) == num and np.all(mask == 1)
            assert np.all(det.reshape(-1, R, 12).all(0).sum(axis=1) == 1)
            assert np.all((count.reshape(-1, 2) > 0).sum(1) == 1)
            return (2 * (count.reshape(-1, 2)[:, 1] > 0) - 1).reshape(D, H, W)
        row, mode, bits = row[valid], mode[valid], bits[valid]


def wave(root, arm):
    b = recover(root, arm)
    a = np.eye(R).reshape(H, W, R)
    for t, layer in enumerate(b):
        a = np.fft.fft2(
            a * np.exp(1j * (0.9 + 0.025 * t) * layer)[:, :, None],
            axes=(0, 1),
            norm="ortho",
        )
    return a.reshape(R, R)
