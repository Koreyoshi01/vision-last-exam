"""Calibrate both spatial mode banks from intensity projections."""

from itertools import combinations, product

import numpy as np
from PIL import Image
from scipy.optimize import minimize

N = 67
M = 27
EDGES = [(i, (i + d) % M) for d in (1, 2) for i in range(M)] + [
    (i, i + 13) for i in range(13)
]
GROUPS = [[k for k, e in enumerate(EDGES) if i in e] for i in range(M)]
INCIDENCE = np.zeros((M, N))
for i, g in enumerate(GROUPS):
    INCIDENCE[i, g] = 1


def tr(a):
    return a.swapaxes(-2, -1)


def identify(Y):
    lam, V = np.linalg.eigh(Y)
    mask = lam > 1e-5
    inv = (V * np.where(mask, 1 / lam, 0)[:, None, :]) @ tr(V)
    T = (V * mask[:, None, :]) @ tr(V)
    assert np.all(mask.sum(1) == np.where(mask.sum(1) >= 42, 45, 40))
    K = np.zeros((M, M))
    matches = []
    rest = []
    for rows in combinations(range(M), 3):
        A = T[rows[0]] + T[rows[1]] + T[rows[2]]
        s = np.linalg.eigvalsh(A)
        k = np.sum(s > 2.9999)
        if k < 10:
            rest.append(s[-10])
            continue
        assert k in (10, 15)
        B = np.linalg.eigh(A)[1][:, -k:]
        # A common projector has inverse weights in each restriction.
        v = np.trace(B.T @ inv[list(rows)] @ B, axis1=1, axis2=2)
        j = rows[np.argmin(v)]
        K[list(rows), j] = np.min(v) / v
        matches.append(s[-k])
    print("intersections", len(matches), min(matches), max(rest))
    assert len(matches) == M and np.all(np.diag(K) == 1)
    return K


def unghost(Y, K):
    # Refine coefficients by low-rank tangent projection.
    rows, cols = np.nonzero((K > 0) & (K < 1))
    assert len(rows) == 54
    for _ in range(3):
        A = np.linalg.inv(K)
        D = (A @ Y.reshape(M, -1)).reshape(M, N, N)
        # dD_i/dK_uv = -A_iu D_v.
        JtJ = np.zeros((len(rows), len(rows)))
        Jtr = np.zeros(len(rows))
        err = []
        for i, g in enumerate(GROUPS):
            rank = len(g) * (1 + len(g)) // 2
            B = np.linalg.eigh(D[i])[1][:, :-rank]
            Z = (B.T @ D @ B).reshape(M, -1)
            res = Z[i]
            err.append(np.linalg.norm(res))
            J = A[i, rows, None] * Z[cols]
            JtJ += J @ J.T
            Jtr += J @ res
        K[rows, cols] += np.linalg.solve(JtJ, Jtr)
    print("mask residual", max(err))
    return (np.linalg.inv(K) @ Y.reshape(M, -1)).reshape(M, N, N)


def detect(D):
    spaces = []
    for Y, g in zip(D, GROUPS):
        rank = len(g) * (1 + len(g)) // 2
        A = np.linalg.eigh(Y)[1][:, -rank:]
        spaces.append(A @ A.T)
    w = []
    for i, j in EDGES:
        l, V = np.linalg.eigh(spaces[i] + spaces[j])
        assert l[-1] > 1.999 and l[-2] < 1.99
        d = V[:, -1]
        w.append(d / d.sum())
    w = np.array(w).T
    return np.sqrt(np.maximum(0, w))


def correct(Y):
    # A squared rank-5 mask has rank at most 15 and any triplet rank at
    # most 45. Fit inverse common gains up to diagonal congruence.
    coords = np.triu_indices(N, 1)
    var = np.sqrt(np.mean(Y**2, axis=0))
    I = np.eye(N)

    def f(x):
        H = I.copy()
        H[coords] = H[coords[::-1]] = x / var[coords]
        D = Y * H
        l, V = np.linalg.eigh(D)
        V = V[:, :, :22]
        R = (V * l[:, None, :22]) @ V.swapaxes(-1, -2)
        return 0.5 * np.sum(l[:, :22] ** 2), 2 * np.sum(R * Y, axis=0)[coords] / var[
            coords
        ]

    sol = minimize(
        f,
        var[coords].copy(),
        jac=True,
        method="L-BFGS-B",
        options={"gtol": 1e-11, "ftol": 1e-18, "maxiter": 180},
    )
    print("gain fit", sol.nit, sol.fun)
    assert sol.fun < 1e-8
    H = I.copy()
    H[coords] = H[coords[::-1]] = sol.x / var[coords]
    return Y * H


def sync(F, D):
    # Read out the relative row polarities of every pair of modes in a mask.
    adj = np.zeros((N, N, N))
    for Y, g in zip(D, GROUPS):
        X = F[:, g]
        signs = np.array([(1,) + s for s in product([-1, 1], repeat=len(g) - 1)])
        proposals = (X * signs[:, None, :]) @ X.T
        choice = np.argmin(abs(proposals**2 - Y), axis=0)
        votes = signs[choice]
        for i, j in combinations(range(len(g)), 2):
            a, b = g[i], g[j]
            pair = X[:, i] * X[:, j]
            W = (votes[:, :, i] * votes[:, :, j]) * np.sqrt(np.outer(pair, pair))
            p = np.linalg.eigh(W)[1][:, -1]
            adj[:, a, b] = adj[:, b, a] = np.sign(p) * np.sqrt(pair)
    # Each edge is now known up to a constant sign.
    return adj


def align(F, D):
    adj = sync(F, D)
    # Reweight the gauge by a reliable reference row.
    anchor = np.argmax(abs(adj).sum((1, 2)))
    ref = np.sign(adj[anchor]) * np.sqrt(abs(adj[anchor]))
    A = adj * ref
    for k in range(4):
        p = np.linalg.eigh(A)[1][:, :, -1]
        S = np.sign(p * np.sign(p[:, :1]))
        ref = np.sign(np.sum(adj * S[:, :, None] * S[:, None, :], axis=0))
        A = adj * ref
    return F * S


def improve(V, K, Y):
    I, J = np.nonzero((K > 0) & (K < 1))
    V[:, 0] = 1 / np.sqrt(N)
    U = V.copy()
    target = np.sqrt(Y.reshape(M, -1))

    def cost(x):
        K[I, J] = x[: len(I)]
        U[:, 1:] = x[len(I) :].reshape(N, -1)
        left = INCIDENCE[:, None, :] * U
        P = left @ U.T
        W = P.reshape(M, -1) ** 2
        scale = np.sqrt(K @ W)
        err = scale - target
        # Half the squared norm of the root-intensity error.
        g = err / scale
        dK = 0.5 * g @ W.T
        T = (K.T @ g).reshape(M, N, N)
        dU = 2 * ((T * P) @ left).sum(0)
        return 0.5 * np.sum(err**2), np.r_[dK[I, J], dU[:, 1:].ravel()]

    res = minimize(
        cost,
        np.r_[K[I, J], U[:, 1:].ravel()],
        method="L-BFGS-B",
        jac=True,
        options={"gtol": 1e-9, "ftol": 1e-17, "maxiter": 90},
    )
    cost(res.x)
    print("bench fit", res.nit, res.fun)
    assert res.fun < 1e-6
    A = U[:, 1:] - U[:, 1:].mean(0)
    v, _, w = np.linalg.svd(A, full_matrices=False)
    U[:, 1:] = v @ w
    return U


def axes(folder):
    raw = np.concatenate(
        [
            np.asarray(Image.open(folder / f"axis_{h}.png"), float).reshape(M, N, N)
            for h in range(2)
        ]
    )
    spectra = correct((raw / 120000) ** 2)
    out = []
    for Y in np.split(spectra, 2):
        K = identify(Y)
        D = unghost(Y, K)
        # Every mode occurs twice. Sum diagonals of the 27 projectors to
        # recover the remaining diagonal congruence.
        t = np.sqrt(np.maximum(D.diagonal(axis1=1, axis2=2), 0)).sum(0) / 2
        D /= np.outer(t, t)
        Y /= np.outer(t, t)
        F = detect(D)
        out.append(improve(align(F, D), K, Y))
    return np.array(out)
