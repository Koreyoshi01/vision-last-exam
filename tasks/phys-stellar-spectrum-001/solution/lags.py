"""Find the local saturating delay law by differentiating a projected rank condition."""

import numpy as np


def detect(b):
    q = np.linalg.qr(b, mode="complete")[0][:, :, 80:].transpose(0, 2, 1).copy()
    past = np.roll(b[:, :, :16], 2, axis=1)
    v = np.tanh(past)
    left = np.roll(v, 1, axis=1)
    right = np.roll(v, 2, axis=1)
    p = np.zeros((len(b), 1, 1))
    r = p.copy()
    p, r, cost = iterate(q, past, left, right, p, r)
    bad = cost > 0.002
    if bad.any():
        print("reinitializing delay sites", bad.sum(), len(b))
        for a in np.linspace(-0.55, 0.55, 3):
            for h in np.linspace(-0.55, 0.55, 3):
                z = q[bad] @ np.tanh(past[bad] + left[bad] * a + right[bad] * h)
                val = np.linalg.eigvalsh(z.swapaxes(1, 2) @ z)[:, :7].sum(1)
                take = val < cost[bad]
                ids = np.flatnonzero(bad)[take]
                p[ids] = a
                r[ids] = h
                cost[ids] = val[take]
        p[bad], r[bad], c = iterate(
            q[bad], past[bad], left[bad], right[bad], p[bad], r[bad]
        )
        print("refined cost", c.max())
    return np.tanh(past + p * left + r * right)


def iterate(q, past, left, right, p, r):
    def row(A):
        return A.reshape(len(q), -1)

    for _ in range(6):
        w = np.tanh(past + p * left + r * right)
        z = q @ w
        val, vec = np.linalg.eigh(z.swapaxes(1, 2) @ z)
        null = vec[:, :, :7]
        other = z @ vec[:, :, 7:] / np.sqrt(val[:, None, 7:])
        err = row(z @ null)

        def projected(term):
            partial = (q @ ((1 - w * w) * term)) @ null
            return row(partial - other @ (other.swapaxes(1, 2) @ partial))

        J = np.stack([projected(left), projected(right)], axis=-1)
        delta = np.linalg.solve(
            J.swapaxes(1, 2) @ J, J.swapaxes(1, 2) @ err[:, :, None]
        )
        p = np.clip(p - delta[:, :1], -0.68, 0.68)
        r = np.clip(r - delta[:, 1:], -0.68, 0.68)
    return p, r, val[:, :7].sum(1)
