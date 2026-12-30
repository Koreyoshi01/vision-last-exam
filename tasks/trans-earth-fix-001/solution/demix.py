"""Separate two independent groups of events after six-port mixing."""

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh


def maps(left, right, count):
    """Find block maps G with left T = G right, allowing unknown event basis T."""
    n, k, r = left.shape
    # Change to orthonormal coordinates both globally and locally.
    p, R = np.linalg.qr(left.reshape(-1, r))
    q = np.linalg.qr(right.transpose(0, 2, 1))[0].transpose(0, 2, 1)
    h = q.conj().transpose(0, 2, 1)

    # The squared length projected into col(p) is a Hermitian form on the
    # block entries of G. Perfect matches are the top eigenspace at one.
    def action(v):
        d = v.reshape(n, k, k)
        c = (d @ q).reshape(-1, r)
        e = p @ (p.conj().T @ c)
        return (e.reshape(n, k, r) @ h).ravel()

    m = n * k * k
    op = LinearOperator((m, m), matvec=action, dtype=complex)
    rng = np.random.default_rng(480)
    values, bases = eigsh(
        op,
        k=count + 1,
        which="LA",
        tol=1e-9,
        v0=rng.normal(size=m) + 1j * rng.normal(size=m),
    )
    ids = values.argsort()[::-1]
    if 1 - values[ids[count - 1]] > 1.0e-3 * (1 - values[ids[count]]):
        raise ValueError(("Separation of the block intertwiner failed", values))
    lifted = (bases[:, ids[:count]].T.reshape(-1, n, k, k) @ q).reshape(count, -1, r)
    return np.linalg.solve(R, p.conj().T @ lifted)


def split(x, y):
    # Each triplet contains three readouts from each head. Self-maps
    # include an independent scalar on each of these two signal spaces.
    r = x.shape[1]
    a = x.reshape(-1, 6, r)
    choices = maps(a, a, 2)
    z = max(choices, key=lambda q: np.linalg.norm(q - np.trace(q) / r * np.eye(r)))
    val, base = np.linalg.eig(z)
    other = np.linalg.inv(base).T
    side = abs(val - val[0]) < 0.5 * max(abs(val - val[0]))
    assert min(side.sum(), (~side).sum()) >= 12

    def shorten(matrix):
        _u, s, v = np.linalg.svd(
            matrix.reshape(-1, 6, matrix.shape[1]), full_matrices=False
        )
        assert (s[:, 3] / s[:, 2]).max() < 0.02
        return s[:, :3, None] * v[:, :3, :]

    for sel in [side, ~side]:
        a = x @ base[:, sel]
        b = y @ other[:, sel]
        # Restore balanced SVD factors before shortening the two ports.
        p, t = np.linalg.qr(a)
        q, h = np.linalg.qr(b)
        u, s, v = np.linalg.svd(t @ h.T)
        yield shorten((p @ u) * np.sqrt(s)), shorten((q @ v.T) * np.sqrt(s))
