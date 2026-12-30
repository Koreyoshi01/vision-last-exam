"""Independent scans through the four-port detector."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from deflectors import maps, scan

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "solution"))
from surface_scan import surface

if __name__ == "__main__":
    for seed in (568114, 681940721, 711592825, 397481, 291154):
        with TemporaryDirectory() as folder:
            scan(folder, seed)
            predicted = surface(folder)
            assert np.array_equal(predicted, maps(seed))
            print("Deflector controls", seed, predicted.size, "of 4690 exact")
