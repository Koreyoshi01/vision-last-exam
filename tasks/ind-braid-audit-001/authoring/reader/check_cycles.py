"""Finite optical checks for the 344 polarity modules.

Work in third-cycle ticks after removing the measured launch compensation.
An independent enumeration constructs the switch signatures. Each local
measurement compares two words. The rank tests cover each eight-mode
comparison separately and the five pairs sharing two comparisons.

The evaluation matrix on admissible assignments contains 0/1 entries.
Full column rank over GF(2) gives a square minor with odd determinant and
therefore full column rank over the reals too. This excludes any nonzero
multilinear quadratic identity on those bits alone. It makes no claim about
auxiliary variables, inequalities, higher degrees or global inference.
"""

from random import Random

import numpy as np


def signatures():
    rng = Random(602917)
    # State in the columns is the mode *before* a pass through one switch.
    mode = np.broadcast_to(np.arange(24, dtype=np.uint8), (65536, 24)).copy()
    words = np.arange(65536, dtype=np.uint16)
    delay = np.zeros_like(mode)
    for step in range(32):
        perm = np.asarray(rng.sample(range(32), 32), dtype=np.uint8)
        # Extract a two-bit port pair shared by four scans of this module.
        pair = ((words >> (2 * (step % 8))) & 3).astype(np.uint8)
        hit = np.where(mode < 16, pair[:, None] & 1, pair[:, None] >> 1)
        mode ^= hit
        delay += mode % 3
        mode = perm[mode]
    return (delay % 3).reshape(65536, 3, 8).astype(np.int8)


def packed(values):
    return values @ (3 ** np.arange(values.shape[-1], dtype=np.int64))


def lot():
    rng = Random(3417129)
    return np.array([rng.randrange(65536) for _ in range(344)])


def layout():
    n = np.arange(344)
    a, b = n % 14, (n // 14) % 14
    c = (a + b + 5 * (n // 196)) % 14
    return np.column_stack([a, b, c])


def degrees(first, second):
    """Ranks over GF(2) on constant/linear, then all square-free quadratic columns."""
    bits = ((first | (second << 16))[:, None] >> np.arange(32)) & 1
    columns = [
        int.from_bytes(z.tobytes(), "little")
        for z in np.packbits(bits.T, axis=1, bitorder="little")
    ]
    pivots = [0] * len(bits)

    def insert(w):
        while w:
            j = w.bit_length() - 1
            if not pivots[j]:
                pivots[j] = w
                return 1
            w ^= pivots[j]
        return 0

    linear = insert((1 << len(bits)) - 1) + sum(map(insert, columns))
    quadratic = linear + sum(
        insert(a & b) for i, a in enumerate(columns) for b in columns[:i]
    )
    return linear, quadratic


def single_edges(sig, words, labels):
    """Each mode family is audited independently on each of its cycle edges."""
    rng = np.random.default_rng(432606)
    digits = np.arange(3**8)[:, None] // (3 ** np.arange(8)) % 3
    edges = {}
    total = []
    for g in range(3):
        codes = sig[:, g]
        tags = packed(codes)
        hist = np.bincount(tags, minlength=len(digits))
        order = np.argsort(tags)
        begin = np.cumsum(hist) - hist
        print(
            "family",
            g,
            "eight-mode signature multiplicity min/max",
            hist.min(),
            hist.max(),
            "absent bins",
            np.flatnonzero(hist == 0).tolist(),
        )
        # Adding the same offset to all signatures in a cycle preserves
        # every difference. The middle family has one absent signature,
        # so discard offsets requiring it anywhere along the cycle.
        sizes = []
        supported = []
        for group in range(14):
            js = np.flatnonzero(labels[:, g] == group)
            nxt = np.roll(js, -1)
            states = codes[words[js]]
            obs = (states - np.roll(states, -1, axis=0)) % 3
            assert not (obs.sum(axis=0) % 3).any()
            sizes.append(len(js))
            if not hist.min():
                multiplicity = hist[packed((digits + states[:, None]) % 3)]
                good = (multiplicity > 0).all(0)
                supported.extend(multiplicity[:, good].sum(1))
            for a, b, d in zip(js.tolist(), nxt.tolist(), obs, strict=True):
                edges.setdefault((a, b), []).append(g)
                # For each possible source tag, its destination is fixed.
                target = packed((digits - d) % 3)
                total.append(int(hist @ hist[target]))
                # A subset of feasible assignments suffices for a rank lower bound.
                x = rng.integers(65536, size=672)
                wanted = target[tags[x]]
                usable = hist[wanted] > 0
                x, wanted = x[usable], wanted[usable]
                y = order[begin[wanted] + rng.integers(hist[wanted])]
                assert np.all((codes[x] - codes[y]) % 3 == d)
                assert degrees(x, y) == (33, 529)
        print("cycle lengths", sizes)
        if supported:
            print(
                "States per module supported by its isolated cycle",
                min(supported),
                max(supported),
            )
    assert len(total) == 1032 and len(edges) == 1027
    print("42 cycles closed, 1032 comparisons on 1027 ordered module pairs")
    print(
        "Assignments per eight-mode comparison min/median/max",
        min(total),
        np.median(total),
        max(total),
    )
    print("All 1032 separate comparisons have rank 529 through degree two.")
    return edges


def repeated(sig, words, edges):
    """Enumerate all solutions when two comparisons use the same ordered pair."""
    for (a, b), families in edges.items():
        if len(families) < 2:
            continue
        codes = sig[:, families].reshape(len(sig), -1)
        diff = (codes[words[a]] - codes[words[b]]) % 3
        tags = packed(codes)
        order = np.argsort(tags)
        target = packed((codes - diff) % 3)
        lo = np.searchsorted(tags[order], target)
        hi = np.searchsorted(tags[order], target, side="right")
        x = np.repeat(np.arange(len(tags)), hi - lo)
        y = np.concatenate([order[lo[k] : hi[k]] for k in np.flatnonzero(hi > lo)])
        assert np.all((codes[x] - codes[y]) % 3 == diff)
        assert np.any((x == words[a]) & (y == words[b]))
        rank = degrees(x, y)
        assert rank == (33, len(x))
        print(
            "Joint pair",
            a,
            b,
            "families",
            families,
            "assignments",
            len(x),
            "linear/quadratic ranks",
            rank,
        )


def main():
    sig = signatures()
    words = lot()
    codes = sig.reshape(65536, 24)
    tags = packed(codes)
    assert len(np.unique(tags)) == 65536
    print("24-mode signatures distinguish all 65536 words")
    for families in ((0, 1), (0, 2), (1, 2)):
        partial = packed(sig[:, families].reshape(len(sig), 16))
        keys, count = np.unique(partial, return_counts=True)
        used = count[np.searchsorted(keys, partial[words])]
        assert count.max() == 2
        print(
            "Families",
            families,
            "16-mode doubletons",
            np.sum(count == 2),
            "ambiguous lot positions",
            np.flatnonzero(used > 1).tolist(),
        )
    edges = single_edges(sig, words, layout())
    repeated(sig, words, edges)


if __name__ == "__main__":
    main()
