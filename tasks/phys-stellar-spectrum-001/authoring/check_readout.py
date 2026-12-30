"""Run independent end-to-end readout tests on two instruments."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from diffuser import expose

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "solution"))
from readout import recover


def check(lo, hi):
    print("Drive range", lo, hi, flush=True)
    source = np.random.default_rng(3011).uniform(lo, hi, (56, 67, 67))
    for seed in (1464280, 1464291):
        with TemporaryDirectory() as scratch:
            folder = Path(scratch)
            expose(folder, source, seed)
            proposed = recover(folder)
            err = abs(proposed - source)
            print(
                "Readout",
                seed,
                "maximum and RMS errors",
                err.max(),
                np.sqrt((err * err).mean()),
            )
            assert np.isfinite(err).all() and err.max() < 0.0001


if __name__ == "__main__":
    check(0.85, 5.94)
    check(0.4, 6.7)
