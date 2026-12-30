"""Infer the two photonic transfer matrices from normalized coherence plates."""

import itertools
import json
from collections import deque
from functools import lru_cache

import numpy as np
from analyzer import plate
from probe import wave
from screen import unscreen

N = 240


def normalize(scans):
    n = len(scans)
    gram = scans.reshape(n, -1)
    gram = (gram @ gram.conj().T).real
    distance = np.diag(gram)[:, None] + np.diag(gram) - 2 * gram
    other = distance.argmax(1)
    assert np.all(other[other] == np.arange(n))
    pair = np.array([[i, j] for i, j in enumerate(other) if i < j])
    print(
        "complement",
        pair.flatten(),
        "distance gap",
        np.sort(distance, axis=1)[:, -1].min(),
        np.sort(distance, axis=1)[:, -2].max(),
    )
    c = scans[pair]
    m = len(c)
    theta = np.full((m, N), np.pi / 4)
    for _ in range(8):
        u, v = np.cos(theta), np.sin(theta)
        estimate = (
            c[:, 0] * u[:, :, None] * u[:, None, :]
            + c[:, 1] * v[:, :, None] * v[:, None, :]
        )
        resid = estimate - estimate.mean(0)
        x = (
            -c[:, 0] * v[:, :, None] * u[:, None, :]
            + c[:, 1] * u[:, :, None] * v[:, None, :]
        )
        gradient = (x.conj() * resid).real.sum(2)
        hess = np.empty((m, N, m, N))
        for p in range(m):
            for q in range(m):
                h = (x[p] * x[q].T).real
                h[np.diag_indices(N)] += (x[p].conj() * x[q]).real.sum(1)
                hess[p, :, q, :] = ((p == q) - 1 / m) * h
        step = np.linalg.solve(hess.reshape(m * N, -1), gradient.ravel()).reshape(m, N)
        theta -= step
        if np.max(abs(step)) < 1.0e-10:
            break
    print("power residual", np.linalg.norm(resid))
    assert np.linalg.norm(resid) < 0.02 and theta.min() > 0 and theta.max() < np.pi / 2
    h = np.linalg.cholesky(estimate.mean(0))
    w = np.linalg.inv(h)
    diff = (
        c[:, 0] * u[:, :, None] * u[:, None, :]
        - c[:, 1] * v[:, :, None] * v[:, None, :]
    )
    vals, vectors = np.linalg.eigh(w @ diff @ w.conj().T)
    assert abs(abs(vals) - 1).max() < 0.005
    return (
        h,
        (vectors * np.sign(vals)[:, None, :]) @ vectors.conj().transpose(0, 2, 1),
        pair,
    )


def reflections(root, arm):
    return normalize(
        unscreen(np.stack([plate(root / f"lamp_{arm}_{k}.png") for k in range(8)]))
    )


def identify(js, links):
    # Every two matchings form a Hamiltonian cycle. Alternating pairs
    # give no short returns. Instead compare longer walks across colors.
    m = len(links)

    def canonical(t):
        return min(q[i:] + q[:i] for q in (t, t[::-1]) for i in range(len(q)))

    def cycles():
        for l in range(3, 7):
            for x in itertools.product(range(m), repeat=l):
                if any(a == b for a, b in zip(x, x[1:] + x[:1])):
                    continue
                if canonical(x) == x:
                    yield x

    words = list(cycles())

    @lru_cache(None)
    def prod(word):
        if len(word) == 1:
            return js[word[0]]
        return prod(word[:-1]) @ js[word[-1]]

    zero = []
    traces = {}
    for word in words:
        first = np.arange(N)
        p = first
        for k in word:
            p = links[k][p]
        if not np.any(p == first):
            zero.append(word)
        cut = len(word) // 2
        traces[word] = (
            abs(np.einsum("ij,ji->", prod(word[:cut]), prod(word[cut:]))) ** 2
        )
    fits = []
    for perm in itertools.permutations(range(m)):
        error = sum(traces[canonical(tuple(perm[k] for k in x))] for x in zero)
        fits.append((error, perm))
    fits.sort()
    print("word counts", len(words), len(zero), "order residuals", fits[:2], flush=True)
    assert fits[0][0] < 0.05 and fits[1][0] > 0.1
    return np.array(fits[0][1])


def loops(links, start):
    # Build a spanning tree and collect non-tree returns.
    paths = {start: ()}
    todo = deque([start])
    while todo:
        i = todo.popleft()
        for k, j in enumerate(links[:, i]):
            if j not in paths:
                paths[j] = paths[i] + (k,)
                todo.append(j)
    assert len(paths) == N
    cycles = []
    for i, p in paths.items():
        for k, j in enumerate(links[:, i]):
            if i >= j or paths[j] == p + (k,) or p == paths[j] + (k,):
                continue
            cycles.append(p + (k,) + paths[j][::-1])
    return paths, sorted(cycles, key=lambda word: (len(word), word))


def multiply(word, operators):
    a = operators[word[0]]
    for k in word[1:]:
        a = operators[k] @ a
    return a


def columns(links, operators):
    paths, cycles = loops(links, 0)
    ops = [multiply(w, operators) for w in cycles[:12]]
    gram = np.zeros((N, N), complex)
    for u, v in zip(ops, ops[1:]):
        e = u @ v - v @ u
        gram += e.conj().T @ e
    vals, z = np.linalg.eigh(gram)
    print("return spectrum", vals[:3], flush=True)
    assert vals[0] < 0.001 and vals[1] > 0.1
    q = np.empty_like(gram)
    q[:, 0] = z[:, 0]
    for j, path in paths.items():
        if path:
            k = path[-1]
            q[:, j] = operators[k] @ q[:, links[k, j]]
    # Synchronize lines. Individual vector phases are receiver gauges.
    for _ in range(9):
        pred = operators @ q
        prev = q.T[links].transpose(0, 2, 1)
        phase = (prev.conj() * pred).sum(1)
        phase /= np.abs(phase)
        update = np.zeros_like(q)
        for k, p in enumerate(links):
            update += pred[k][:, p] * phase[k, p].conj()
        q = update / len(links) + 0.5 * q
        q /= np.linalg.norm(q, axis=0)
    u, _, v = np.linalg.svd(q, full_matrices=False)
    return u @ v


def recover(root, arm, links):
    h, js, pairs = reflections(root, arm)
    order = identify(js, links)
    q = columns(links, js[order])
    z = q.conj().T @ js[order] @ q
    assert np.min(abs(z[np.arange(len(links))[:, None], links, np.arange(N)])) > 0.9999
    return h @ q, pairs[order]


@lru_cache(maxsize=1)
def inverses(root):
    panels = np.array(json.loads((root / "panel.json").read_text()))
    return tuple(
        np.linalg.inv(recover(root, i, p)[0]) @ wave(root, i).conj().T
        for i, p in enumerate(panels)
    )


def unmix(root, m, verbose=False):
    x, y = inverses(root)
    tmp = x @ m.reshape(N, -1)
    tmp = tmp.reshape(N, N, 4).transpose(1, 0, 2).reshape(N, -1)
    raw = (y.conj() @ tmp).reshape(N, N, 2, 2).transpose(1, 0, 2, 3)
    power = np.linalg.norm(raw, axis=(2, 3))
    # Unmeasured station pairs are zero before the relay.
    if verbose:
        print(
            "Blank maximum and active minimum",
            power[power < 0.04].max(),
            power[power >= 0.04].min(),
        )
    raw[power < 0.04] = 0
    return raw
