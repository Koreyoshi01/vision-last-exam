"""Unlabeled slitless projection tomography and unique source reconstruction."""

import ctypes
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from registration import XY, P, poly_coeff


def support(data, disp):
    ok = np.ones((7, P, P * P), dtype=bool)
    for i, d in enumerate(disp.transpose(1, 2, 0)):
        x, y = (
            XY[:, None, None, :]
            + np.arange(P)[None, None, :, None] * d[:, :, None, None]
        ) % P
        ok &= data[np.arange(7)[:, None, None], i, x + P * y] > 0
    print("Occupied spectral voxels per epoch", ok.sum(axis=(1, 2)), flush=True)
    return ok


def candidates(masks, ticks):
    basis = poly_coeff(ticks, 2)
    coeff = (ticks[3:, None] ** np.arange(3) @ basis) % P
    with TemporaryDirectory() as temp:
        src = Path(__file__).with_name("trace.cpp")
        lib = Path(temp) / "trace.so"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", "-shared", "-fPIC", str(src), "-o", str(lib)],
            check=True,
        )
        func = ctypes.CDLL(str(lib)).tracks
        array = np.ctypeslib.ndpointer
        arr = array(dtype=np.int32, flags="C_CONTIGUOUS")
        func.argtypes = [
            array(dtype=np.uint8, flags="C_CONTIGUOUS"),
            arr,
            arr,
            arr,
            ctypes.c_int,
        ]
        func.restype = ctypes.c_int
        out = np.empty((500000, 8), np.int32)
        n = func(
            masks.astype(np.uint8),
            (ticks % P).astype(np.int32),
            coeff.astype(np.int32),
            out,
            len(out),
        )
    assert n >= 2500
    a = out[:n].astype(np.int64)
    a[:, :6] = (basis @ a[:, :6].reshape(n, 3, 2) % P).reshape(-1, 6)
    print("Admissible trajectories", n, flush=True)
    return a


def incidence(rows, disp, ticks):
    base = ticks[:, None] ** np.arange(3)
    center = base @ rows[:, :6].reshape(-1, 3, 2)
    wave = rows[:, 6, None] + rows[:, 7, None] * ticks
    landing = (center[:, :, None, :] + wave[:, :, None, None] * disp) % P
    return (
        landing[:, :, :, 0]
        + P * landing[:, :, :, 1]
        + P * P * np.arange(35).reshape(7, 5)
    ).reshape(len(rows), 35)


def reconstruct(aligned):
    data, disp, ticks = aligned
    rows = candidates(support(data, disp), ticks)
    paths = incidence(rows, disp, ticks)
    demand = data.ravel().copy()
    assert np.all(demand[paths] > 0)
    kept = []
    while len(rows):
        cover = np.bincount(paths.ravel(), minlength=demand.size)
        assert (cover >= demand).all()
        force = (cover[paths] == demand[paths]).any(1)
        assert force.any()
        kept.append(rows[force])
        np.subtract.at(demand, paths[force].ravel(), 1)
        assert demand.min() >= 0
        allow = (~force) & (demand[paths] > 0).all(axis=1)
        print(
            "Forced",
            force.sum(),
            "excluded",
            (1 - force - allow).sum(),
            "remaining",
            allow.sum(),
            flush=True,
        )
        paths, rows = paths[allow], rows[allow]
    assert not demand.any()
    catalog = np.vstack(kept)
    assert len(np.unique(catalog, axis=0)) == len(catalog)
    assert len(catalog) == 2500 and np.all(catalog.sum(0) % P == 0)
    assert np.array_equal(
        np.bincount(incidence(catalog, disp, ticks).ravel(), minlength=data.size),
        data.ravel(),
    )
    return sorted(catalog.tolist())
