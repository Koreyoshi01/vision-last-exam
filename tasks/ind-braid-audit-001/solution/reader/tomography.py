"""Invert state-dependent ray paths through intersecting cycles of polarity modules."""

import cv2
import numpy as np
from labels import calibrations, cycle, line, order


def relay_map(path):
    im = cv2.imread(str(path))
    n, _, _, pos = cv2.connectedComponentsWithStats(
        cv2.inRange(im, (190, 190, 190), (255, 255, 255))
    )
    assert n == 1025
    ij = np.rint((pos[1:] - 53) / 50).astype(int)
    u, v = (pos[1:] - (50 * ij + 53)).T
    labels = np.rint(np.arctan2(v, u) * 16 / np.pi).astype(int) % 32
    err = np.hypot(
        u - 16 * np.cos(labels * np.pi / 16), v - 16 * np.sin(labels * np.pi / 16)
    )
    print("Relay chart max spot error", err.max())
    assert err.max() < 0.5
    perm = np.full((32, 32), -1)
    perm[ij[:, 1], ij[:, 0]] = labels
    assert np.all(np.sort(perm) == np.arange(32))
    return perm.astype(np.uint8)


def signatures(guide):
    # A row represents all possible incident modes at one polarity module.
    words = np.arange(65536, dtype=np.uint16)[:, None]
    modes = np.broadcast_to(np.arange(32, dtype=np.uint8), (65536, 32)).copy()
    phase = np.zeros_like(modes)
    for t, perm in enumerate(guide):
        hit = ((words >> (2 * (t % 8) + (modes >> 4))) & 1).astype(np.uint8)
        modes ^= hit
        phase += modes % 3
        modes = perm[modes]
    return (phase % 3).reshape(65536, 4, 8)


def trits(a):
    return np.asarray(a, dtype=np.int64) @ (3 ** np.arange(a.shape[-1], dtype=np.int64))


def forward(sig):
    seq = np.empty((344, 24), int)
    for k in range(24):
        for n in range(14):
            modules = np.asarray(cycle(n, k)) // 24
            a = sig[modules, k].astype(int)
            seq[modules, k] = a - np.roll(a, -1)
    seq = seq.ravel()
    q = np.arange(140)
    checks = seq[(103 * q + 19) % 8256] + seq[(221 * q + 817) % 8256] + q
    return np.concatenate((seq, checks)) % 3


def integrate(obs):
    phases = np.zeros((344, 24), int)
    for k in range(24):
        for n in range(14):
            value = 0
            for a in cycle(n, k):
                phases[a // 24, k] = value
                value = (value - obs[a]) % 3
            assert value == 0
    return phases


def recover(sig, obs, taps):
    base = integrate((obs - forward(taps)) % 3)
    codes = sig[:, :16].astype(int)
    tags = trits(codes)
    sorted_tags = np.sort(tags)
    origins = {}
    # j and j+196 share 16 unknown origin digits. A feasible word at j
    # must permit another legal word at j+196 with the measured difference.
    for j in range(148):
        labels = [(g, line(j, g)) for g in (0, 1)]
        if all(len(origins.get(a, [0, 1])) == 1 for a in labels):
            continue
        need = trits((codes + base[j + 196, :16] - base[j, :16]) % 3)
        idx = np.searchsorted(sorted_tags, need)
        good = (idx < len(tags)) & (sorted_tags[idx.clip(max=len(tags) - 1)] == need)
        for g, n in labels:
            sl = slice(8 * g, 8 * g + 8)
            allowed = set(trits((codes[good, sl] - base[j, sl]) % 3))
            origins.setdefault((g, n), allowed).intersection_update(allowed)
    print("Candidate origins", {k: len(v) for k, v in origins.items()})
    # Every first-family line has paired modules. Some second-family
    # lines do not. Use the remaining legal words on those lines.
    for n in range(14):
        (v,) = origins[0, n]
        rows = np.asarray(cycle(n, 0)) // 24
        base[rows, :8] = (base[rows, :8] + v // 3 ** np.arange(8) % 3) % 3
    first = trits(codes[:, :8])
    groups = [np.flatnonzero(first == tag) for tag in trits(base[:, :8])]
    for n in range(14):
        rows = np.asarray(cycle(n, 8)) // 24
        opts = [trits((codes[groups[j], 8:] - base[j, 8:16]) % 3) for j in rows]
        keep = set.intersection(*(set(x) for x in opts))
        assert len(keep) == 1
        for j, x in zip(rows, opts):
            groups[j] = groups[j][np.isin(x, list(keep))]
    print(
        "Domain sizes after matching first two families",
        min(map(len, groups)),
        max(map(len, groups)),
    )
    # A common third-family origin must work for every module on its line.
    for n in range(14):
        rows = np.asarray(cycle(n, 16)) // 24
        opts = [trits((sig[groups[j], 16:] - base[j, 16:]) % 3) for j in rows]
        keep = set.intersection(*(set(x) for x in opts))
        for j, x in zip(rows, opts):
            groups[j] = groups[j][np.isin(x, list(keep))]
    assert all(len(x) == 1 for x in groups)
    words = np.concatenate(groups)
    assert np.array_equal(forward(sig[words] + taps), obs)
    return words


def tomography(channels, orders, guide, taps):
    (ports, idx, labels), plate = order(channels, orders)
    bank = 4 * ports + np.arange(len(ports)) % 4
    (x,) = calibrations(bank, labels)
    obs = (x[bank] + x[256 + bank] * labels) % 3
    sig = signatures(guide).reshape(65536, 32)[:, :24]
    words = recover(sig, obs, taps)
    phase = forward(sig[words] + taps)
    pred = (x[bank + 256] * (phase - x[bank])) % 3
    for p, k, r, j in zip(ports, idx, pred, bank):
        u, v, _, _ = channels[p][k]
        c, levels = plate[p]
        d = (c @ [u, v, u * v] + levels[j % 4][r]) % 16
        assert orders[p][k] == d
        orders[p][k] = d
    return words
