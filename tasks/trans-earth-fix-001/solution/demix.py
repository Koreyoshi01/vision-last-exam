"""Recover the two independent receiver channels of a crossed interferometer."""

import numpy as np


def _adj(z):
    """Adjugates act as inverses up to scale even near a visibility null."""
    out = z[..., ::-1, ::-1].swapaxes(-1, -2).copy()
    out[..., 0, 1] *= -1
    out[..., 1, 0] *= -1
    return out


def _first_basis(data):
    # T_ij = M_ij adj(M_kj) eliminates the right receiver at j.
    # Its product with adj(T_il) eliminates the left receiver at k.
    # Each product is diagonal in the common basis of receiver i.
    pair = data @ _adj(np.roll(data, 1, axis=0))
    loops = pair @ _adj(np.roll(pair, 1, axis=1))
    # Subtract the isotropic part. Each remaining matrix must lie on
    # the same complex line. Fit it jointly over the other arm.
    isotropic = (loops[..., 0, 0] + loops[..., 1, 1]) * 0.5
    loops[..., 0, 0] -= isotropic
    loops[..., 1, 1] -= isotropic
    samples = loops.reshape(*loops.shape[:2], 4)
    gram = samples.swapaxes(1, 2) @ samples.conj()
    lines = np.linalg.eigh(gram)[1][:, :, -1]
    basis = np.linalg.eig(lines.reshape(-1, 2, 2))[1]
    # Match the order to receiver zero. Its first unmixed row and a
    # corresponding row of i must be parallel at every shared j.
    reg = np.linalg.inv(basis)[:, None] @ data
    ref = reg[0, :, 0, :]
    cross = reg[..., 0] * ref[None, :, None, 1] - reg[..., 1] * ref[None, :, None, 0]
    loss = np.linalg.norm(cross, axis=1)
    flip = loss[:, 0] > loss[:, 1]
    basis[flip] = basis[flip, :, ::-1]
    return basis


def _fit(applied):
    # After inverting one arm, the vectors for each receiver of the
    # opposite arm are scalar multiples of a single column, per head.
    z = applied.transpose(1, 2, 3, 0)
    vectors = np.linalg.eigh(z @ z.conj().swapaxes(-1, -2))[1][..., -1]
    return vectors.swapaxes(-1, -2).conj()


def separate(data, maps=False):
    """Return unmixed complex blocks with a common ordering of the heads."""
    left = _first_basis(data)
    dual = data.conj().transpose(1, 0, 3, 2)
    for _ in range(2):
        right = _fit(np.linalg.inv(left)[:, None] @ data)
        left = _fit(np.linalg.inv(right)[:, None] @ dual)
    blocks = (
        np.linalg.inv(left)[:, None]
        @ data
        @ np.linalg.inv(right).conj().swapaxes(-1, -2)[None]
    )
    return (blocks, left, right) if maps else blocks


def demix(data, maps=False):
    """Extract two visibilities up to per-station gains and a global swap.

    With maps=True, also return the two station maps, normalized to
    unit column norms. A measured block is approximately the left map
    times the diagonal visibility block times the right map's adjoint.
    """
    blocks, left, right = separate(data, maps=True)
    fields = [blocks[..., 0, 0], blocks[..., 1, 1]]
    if maps:
        return fields, left, right
    return tuple(fields)
