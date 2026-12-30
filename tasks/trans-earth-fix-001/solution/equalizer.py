"""Undo the circular sweep, including crossings of adjacent events."""

from itertools import product

import numpy as np

N = 1080.0
W = 2 * np.pi / N


def paths(v):
    n = len(v)
    yes = np.cos(W * (v[:, None] - v)) > 0
    # r_i marks a swap of ranks i and i+1. The output index of input
    # i is i+r_i-r_{i-1}. Both trigger tests for r_i need only five bits.
    rules = {}
    for word in product(range(2), repeat=5):
        if any(a and b for a, b in zip(word, word[1:])):
            continue
        a, b, c, d, e = word
        offsets = b - a - 1, d - c + 1, c - b, e - d + 2
        rules.setdefault(word[:4], []).append((e, offsets, c))

    # Extend four-bit states, retaining each valid history for closure.
    states = [(prefix, prefix, ()) for prefix in rules]
    for i in range(n):
        out = []
        for initial, key, seq in states:
            for bit, (a, b, c, d), swap in rules[key]:
                left = yes[(i + a) % n, (i + b) % n]
                right = yes[(i + c) % n, (i + d) % n]
                if (left and not right) == swap:
                    out.append((initial, key[1:] + (bit,), seq + (swap,)))
        states = out
    for initial, key, seq in states:
        if initial == key:
            yield np.arange(n) + seq - np.roll(seq, 1)


def transverse(y, k):
    # Solve in a lift of the measured transverse coordinates. The RHS
    # has infinity-norm Lipschitz constant at most 2 * 0.31.
    j = (np.arange(len(y)) + k) % len(y)
    x = y.copy()
    for _ in range(90):
        diff = W * (x[j] - x)
        next_x = y - (0.31 / W) * np.sin(diff)
        if np.max(abs(next_x - x)) < 1e-11:
            return x, diff
        x = next_x
    raise ValueError("Transverse phase iteration failed to converge")


def candidates(field):
    n = len(field)
    i = np.arange(n)
    for horizontal, sign in product((-1, 1), repeat=2):
        t, v = field[:, ::horizontal].T
        t = (t + sign * v) % N
        perm = np.argsort(t)
        t = t[perm]
        v = v[perm] % N
        for p in paths(v):
            y = v[p % n]
            forward = np.cos(W * (np.roll(y, -1) - np.roll(y, 1))) > 0
            neighbor = i + 2 * forward - 1
            meeting = forward & ~np.roll(forward, -1)
            base = np.where(meeting | np.roll(meeting, 1), 0.709, 0.303)
            # Correct a crossing of the seam in both the permutation
            # and the interpolation stencil. All remaining lifts agree.
            coords = t[p % n] + (p // n) * N
            for k in range(-5, 6):
                if k == 0:
                    continue
                x, diff = transverse(y, k)
                for lag in range(1, 9):
                    alpha = base + 0.158 * np.cos(diff + np.roll(diff, -lag))
                    mat = np.diag(1 - alpha)
                    mat[i, neighbor % n] += alpha
                    old = np.linalg.solve(mat, coords - alpha * (neighbor // n) * N)
                    gaps = np.diff(np.r_[old, old[0] + N])
                    if gaps.min() < -0.0001:
                        continue
                    out = np.empty_like(field)
                    out[perm[p % n]] = np.column_stack([old - sign * x, x])[
                        :, ::horizontal
                    ]
                    yield (horizontal, sign, k, lag), out


def unlock(cals, skies):
    maps = [list(candidates(g)) for g in [*cals, *skies]]
    keys = set.intersection(*[{key for key, _ in table} for table in maps])
    (main,) = keys
    one = []
    for table in maps:
        (points,) = [p for key, p in table if key == main]
        one.append(points)
    return one[:2], one[2:]
