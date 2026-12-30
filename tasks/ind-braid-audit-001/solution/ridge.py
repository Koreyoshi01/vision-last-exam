"""Fit all tow peaks and unknown residual phase screens jointly."""

import cv2
import numpy as np
from piston import blur


def normal(y, pred, deriv, code, mask, support=34, sigma=1.0):
    if sigma > 0:
        y, pred, deriv = [blur(z, sigma) for z in (y, pred, deriv)]
    # Keep pixels uninfluenced by the coating of other fibers.
    op = np.ones((5, 5), np.uint8)
    near = cv2.dilate(code.astype("f"), op)
    far = cv2.erode(np.where(code, code, 100).astype("f"), op)
    k = mask & (code > 0) & (near == far) & (abs(pred) > support)
    iy, ix = np.where(k)
    ids = code[k] - 1
    x = ix / pred.shape[1] - 0.5
    yy = iy / pred.shape[0] - 0.5
    src = pred[k].astype(complex)
    tangent = deriv[k].astype(complex)
    residual = y[k] - src
    # Each valid pixel has exactly one material derivative and a
    # shared bilinear phase correction. Also fit gain and a first-order
    # correction to the effective blur variance via the discrete Laplacian.
    nuisance = np.array([np.ones_like(x), x, yy, x * yy])
    weight = np.minimum(1.0, 8 / (abs(residual) + 1.0e-5))
    laplace = (
        np.roll(pred, 1, 0)
        + np.roll(pred, -1, 0)
        + np.roll(pred, 1, 1)
        + np.roll(pred, -1, 1)
        - 4 * pred
    )[k]
    columns = [1j * src * p for p in nuisance]
    columns.extend([src, laplace])
    G = np.array(
        [[np.sum((a.conj() * b).real * weight) for b in columns] for a in columns]
    )
    b = np.array([np.sum((a.conj() * residual).real * weight) for a in columns])

    def groups(r):
        return np.bincount(ids, r * weight, minlength=32)

    K = np.stack([groups((v.conj() * tangent).real) for v in columns])
    A = np.diag(groups(abs(tangent) ** 2))
    v = groups((tangent.conj() * residual).real)
    op = np.linalg.solve(G.T, K).T
    return A - op @ K, v - op @ b


def runout(field, pred, code, mask, phase, start, flipped):
    """Use the horizontal image gradient to refine each phase locally."""
    # The optical displacement is in the camera's horizontal direction.
    # Approximate course time suffices in this slowly varying derivative.
    t = (np.arange(field.shape[0])[:, None] - 72) / 60
    if flipped:
        t = 16 - t
    speed = 0.37 * np.cos(2 * (t + start) + phase[code - 1]) * (-1 if flipped else 1)
    ref = blur(pred, 0.85)
    residual = blur(field, 0.85) - ref
    delta = -np.gradient(ref, axis=1) * speed
    k = mask & (code > 0) & (abs(ref) > 18)
    return np.stack(
        [
            np.bincount(code[k] - 1, v[k], minlength=32)
            for v in (abs(delta) ** 2, (delta.conj() * residual).real)
        ]
    )
