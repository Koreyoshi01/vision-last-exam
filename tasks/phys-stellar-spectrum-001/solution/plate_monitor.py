"""Infer the mode-dependent transfer and undo it in the bus basis."""

import numpy as np
from axis_modes import axes
from PIL import Image
from scipy.linalg import det
from scipy.spatial.distance import cdist

N = 35
S = 67


def tr(a):
    return np.swapaxes(a, -1, -2)


def sym(a):
    return 0.5 * (a + tr(a))


def read(root):
    imgs = np.array(
        [np.asarray(Image.open(root / f"monitor_{k}.png"), float) for k in range(2)]
    )
    Y = np.zeros((2, 393, N, N))
    i, j = np.triu_indices(N)
    Y[:, :, i, j] = (imgs - 32768.0) / 60000.0
    Y[:, :, j, i] = Y[:, :, i, j]
    return Y


def polar(A):
    L, s, R = np.linalg.svd(A, full_matrices=False)
    return L @ R


def sqrt(A, inv=False):
    vals, V = np.linalg.eigh(A)
    return (V * (vals ** (-0.5 if inv else 0.5))[..., None, :]) @ tr(V)


def balance_gain(S):
    # Use the second moment to initialize an inverse square root of M M^T.
    c = S.reshape(-1, N, N)
    g = np.mean(c @ c, axis=0)
    lam, U = np.linalg.eigh(g)
    T = np.sqrt(lam.sum() * N * 2)
    for k in range(10):
        l = 0.5 * (np.sqrt(T * T + 8 * N * lam) - T)
        T = (T + l.sum()) * 0.5
    F = sqrt((U * l) @ U.T, True)
    tri = np.triu_indices(N)
    off = np.triu_indices(N, 1)
    scale = np.ones((N, N))
    leak = np.zeros((N, N))
    for it in range(18):
        # Cycle through thirds of the data to limit the working set.
        raw = c[it % 3 :: 3]
        z = raw.diagonal(axis1=1, axis2=2)
        zdiag = z
        layer = raw * scale + z[:, :, None] * leak + leak.T * z[:, None, :]
        H = F @ layer @ F.T
        lam, V = np.linalg.eigh(H)
        z = lam[:, -1]
        # One eigenvalue is +1, the others occur as adjacent equal pairs.
        vb = V[:, :, -1:]
        v = tr(V)[:, :-1:2, :].reshape(-1, N, 1)
        w = tr(V)[:, 1:-1:2, :].reshape(-1, N, 1)
        m = (lam[:, :-1:2] + lam[:, 1:-1:2]).ravel() / 2
        d = (lam[:, :-1:2] - lam[:, 1:-1:2]).ravel()
        A = np.concatenate([vb @ tr(vb), v @ tr(v) - w @ tr(w), v @ tr(w) + w @ tr(v)])
        # Coupler derivatives in the original analyzer basis.
        P = F.T @ A @ F
        pts = P[:, off[0], off[1]]
        r = np.arange(len(raw))
        frames = np.r_[r, r.repeat(N // 2), r.repeat(N // 2)]
        # Metric corrections in the current whitened basis.
        A *= np.r_[z, m, m][:, None, None]
        B = A[:, tri[0], tri[1]] * np.where(tri[0] == tri[1], 1, 2)
        J = np.concatenate(
            [
                B,
                -2 * pts * raw[:, off[0], off[1]][frames],
                -2 * pts * zdiag[:, off[0]][frames],
                -2 * pts * zdiag[:, off[1]][frames],
            ],
            axis=1,
        )
        b = np.r_[z - 1, d, np.zeros_like(d)]
        del B, pts, P, A
        x = np.linalg.solve(J.T @ J + 1e-8 * np.eye(J.shape[1]), J.T @ b)
        del J
        e = np.zeros((N, N))
        k = len(tri[0])
        e[tri] = x[:k]
        e[tri[::-1]] = x[:k]
        F = sqrt(np.eye(N) + e, True) @ F
        dg, dl, dr = x[k:].reshape(3, -1)
        scale[off] += dg
        leak[off] += dl
        leak[off[::-1]] += dr
        scale[off[::-1]] = scale[off]
        if np.std(b) < 0.00007:
            break
    print("monitor fit steps and residual std", it + 1, np.std(b))
    assert np.std(b) < 0.00012
    d = S.diagonal(axis1=-2, axis2=-1)
    return F, S * scale + leak * d[..., None] + leak.T * d[..., None, :]


def bases(S):
    """Return a symmetric base and the 17 signed plane generators."""
    lam, V = np.linalg.eigh(S)
    w = 0.5 * (lam[:, :-1:2] + lam[:, 1:-1:2])
    base = (V * np.c_[w.repeat(2, axis=1), np.ones(len(S))][:, None, :]) @ tr(V)
    a = tr(V)[:, :-1:2, :, None]
    b = tr(V)[:, 1:-1:2, :, None]
    return base, np.sqrt(np.maximum(0, 1 - w * w))[:, :, None, None] * (
        a @ tr(b) - b @ tr(a)
    )


def balance(S, T, P=None, steps=3):
    L, B = bases(S)
    R, D = bases(T)
    if P is None:
        P = polar(np.mean(S @ T, axis=0))
    for step in range(steps):
        design = np.concatenate([B @ P, -D], axis=1).reshape(len(L), N - 1, -1)
        rhs = (R - L @ P).reshape(len(L), -1)
        # In paired measurements U P = V, only plane signs are unknown.
        A = design @ tr(design)
        z = np.linalg.solve(A + 1e-14 * np.eye(N - 1), design @ rhs[:, :, None])[..., 0]
        s = np.sign(z)
        U = L + (s[:, : N // 2, None, None] * B).sum(1)
        V = R + (s[:, N // 2 :, None, None] * D).sum(1)
        P = polar(np.mean(tr(U) @ V, axis=0))

    sol = polar(U + V @ P.T)
    return sol, P


def partition(S, T):
    # The mean of sym(U) sym(U H) is concentrated near H/4.
    z = (S @ T).reshape(len(S), -1)
    z /= np.linalg.norm(z, axis=1, keepdims=True)
    # Hierarchical clustering of directional similarities.
    from scipy.cluster.hierarchy import cut_tree, linkage

    tree = linkage(z, metric="cosine", method="average")
    ids = cut_tree(tree, n_clusters=16)[:, 0]
    print("clusters", np.bincount(ids))
    assert np.all(np.isin(np.bincount(ids), (8, 9)))
    return ids


def share_reference(P):
    # Separate common left and right factors by quotient multiplicities.
    def base(A):
        Q = (A[:, None] @ tr(A)).reshape(16, 16, -1)
        d = cdist(Q[:, 0], Q.reshape(256, -1))
        candidates = np.sum(d < 0.2, axis=1)
        assert np.sum(candidates >= 4) == 4
        return np.flatnonzero(candidates >= 4)

    left = base(P)
    right = base(tr(P))
    L = P[left] @ P[0].T
    R = P[right]
    d = cdist(P.reshape(16, -1), (L[:, None] @ R).reshape(16, -1))
    ids = d.argmin(1)
    assert len(np.unique(ids)) == 16 and np.max(d.min(1)) < 0.2
    i, j = ids // 4, ids % 4
    grid = P[ids.argsort()].reshape(4, 4, N, N)
    for _ in range(4):
        R = polar((tr(L)[:, None] @ grid).sum(0))
        L = polar((grid @ tr(R)).sum(1))
    return L[i], R[j]


def pair_all(S, T, H):
    # Match records by the best simultaneous fitted reference.
    scores = (S[None] @ H[:, None]).reshape(len(H), len(S), -1) @ T.reshape(
        len(T), -1
    ).T
    d = scores.transpose(1, 0, 2).reshape(len(S), -1)
    idx = d.argmax(1)
    k, j = idx // len(S), idx % len(S)
    top = np.partition(d, -2, axis=-1)[:, -2:]
    print("pair scores", top[:, -1].min(), top[:, -2].max())
    assert len(np.unique(j)) == len(j) and top[:, -1].min() > top[:, -2].max()
    assert np.all(np.isin(np.bincount(k, minlength=16), (16, 17)))
    return k, j


def combine(Y):
    F, Y = balance_gain(Y)
    S, T = F @ Y @ F.T
    k = partition(S[:133], T[:133])
    P = np.array(
        [balance(S[:133][k == i], T[:133][k == i], steps=5)[1] for i in range(16)]
    )
    L, R = share_reference(P)
    h, j = pair_all(S[133:], T[133:], L @ R)
    T[133:] = T[133:][j]
    v = np.r_[k, h]
    P = np.array([balance(S[v == i], T[v == i], L[i] @ R[i])[1] for i in range(16)])
    L, R = share_reference(P)
    P = L @ R
    U = np.zeros_like(S)
    for i in range(16):
        U[v == i] = balance(S[v == i], T[v == i], P[i], steps=1)[0]
    # Refine each rotation under both symmetric observations.
    H = P[v]
    for _ in range(13):
        U = polar(U - 0.9 * (sym(U) - S + (sym(U @ H) - T) @ tr(H)))
    K = U @ L[v]
    return K @ K[0].T, F


def identify(B, C, B2, C2):
    # Need X B X.T = B2, X C X.T = C2
    def eigenbasis(H):
        l, V = np.linalg.eig(H)
        j = np.angle(l).argsort(axis=-1)
        return np.take_along_axis(V, j[..., None, :], axis=-1)

    U = eigenbasis(B)
    V = eigenbasis(B2)
    x = tr(U.conj()) @ C @ U
    y = tr(V.conj()) @ C2 @ V
    # In noise, average the two estimates for each relative phase.
    phase = y * x.conj()
    Q = np.linalg.eigh(0.5 * (phase + tr(phase.conj())))[1][..., -1]
    h = (V * (Q / Q[..., :1])[..., None, :]) @ tr(U.conj())
    k = np.exp(-1j * 0.5 * np.angle((h * h).sum(axis=(-2, -1))))
    H = polar((h * k[..., None, None]).real)
    signs = np.sign(np.array([det(h) for h in H]))
    assert np.all(abs(signs) == 1)
    H = H * signs[:, None, None]
    for j in range(40):
        H = polar(H + B2 @ H @ tr(B) + tr(B2) @ H @ B + C2 @ H @ tr(C) + tr(C2) @ H @ C)
    return H


def ranges(left, target, data):
    # Match a power trace profile in a common conjugacy class.
    answer = []
    for ref in target:
        work = np.einsum("ijl,klj->ik", left, data)
        work = abs(work - np.trace(ref))
        a, b = np.nonzero(work < 0.1)
        cost = np.full_like(work, np.inf)
        z = left[a] @ data[b]
        q = z.copy()
        r = ref.copy()
        errors = []
        for k in range(1, 9):
            errors.append(abs(np.trace(q, axis1=-1, axis2=-2) - np.trace(r)) / k)
            q = q @ z
            r = r @ ref
        cost[a, b] = np.max(errors, axis=0)
        d = np.partition(cost, 1, axis=1)
        print("traces", d[:, 0].max(), d[:, 1].min())
        assert d[:, 0].max() < d[:, 1].min()
        answer.append(np.argmin(cost, axis=1))
    ids = np.array(answer)
    assert len(np.unique(ids)) == ids.size
    return ids


def complete(Y):
    """Return all four banks in one common orthogonal basis."""
    I = np.eye(N)
    F = Y[:S]
    G = np.concatenate([I[None], Y[67:133]])
    free = Y[133:]
    ia = ranges(tr(F[1:]), G[1:3], free)
    # F_i^T K(i,j) = W_i^T V_j W_i for j in {1,2}.
    C2t = tr(F[1:]) @ free[ia]
    C = tr(identify(G[1], G[2], C2t[0], C2t[1]))
    C = np.concatenate([I[None], C])
    A = F @ tr(C)
    free = np.delete(free, ia.ravel(), axis=0)
    used = []
    cols = []
    # L_i^T K(i,j) G_j^T = V_j W_i V_j^T.
    for i in [1, 2]:
        ib = ranges(tr(G[3:]) @ A[i].T, C[i : i + 1], free)[0]
        used.extend(ib)
        cols.append(A[i].T @ free[ib] @ tr(G[3:]))
    assert len(set(used)) == len(free)
    B = identify(C[1], C[2], *cols)
    B = np.concatenate([G[:3], B])
    return A, B, C, tr(B) @ G


def unscramble(folder, bus):
    Y = read(folder)
    U, F = combine(Y)
    a, b, c, d = complete(U)
    q = (F @ bus.reshape(N, -1)).reshape(N, S, S)
    r, t = axes(folder)
    z = (r.T @ q @ t).transpose(1, 2, 0)[..., None]
    y = tr(d) @ (tr(c[:, None]) @ (tr(b) @ (tr(a[:, None]) @ z)))
    return r @ y[..., 0].transpose(2, 0, 1) @ t.T
