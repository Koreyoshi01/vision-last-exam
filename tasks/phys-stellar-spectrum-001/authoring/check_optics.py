"""Check the measurements after inversion on the public scene and two contrasts."""

import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import deflectors
import numpy as np
import project
from build import ROOT, SEEDS, render
from check_mix import certify

sys.path.insert(0, str(ROOT / "solution"))
from hartmann import rectify
from invert_mix import unmix
from motion import reconstruct
from readout import recover
from registration import register
from surface_scan import surface


def bag(data):
    return Counter(x.astype(np.int64).tobytes() for x in data)


def test(folder, scene, ruling, bench, public=False):
    truth = project.sky(scene)
    counts, routed, display = render(folder, truth, ruling, bench)
    inputs = ROOT / "environment" / "assets" if public else folder
    if public:
        # The author and solver may have different BLAS or PNG libraries.
        diffs = [
            p.name
            for p in folder.glob("*.png")
            if p.read_bytes() != (inputs / p.name).read_bytes()
        ]
        print("Byte differences on regeneration", diffs, flush=True)
    # Each reconstruction step has access only to its observation.
    values = recover(inputs)
    restored = unmix(inputs, values)
    maps = rectify(inputs, restored)
    grid = surface(inputs)
    found = reconstruct(register(maps, grid))
    assert np.array_equal(grid, deflectors.maps(ruling))
    print("Deflector settings recovered", grid.size)
    certify(restored)
    print("Peak display error", float(np.max(np.abs(display - values))))
    print("Routed count images", (bag(routed) & bag(restored)).total(), "of 35")
    print("Rectified images", (bag(counts) & bag(maps)).total(), "of 35")
    exact = len(set(map(tuple, found)) & set(map(tuple, truth)))
    print("Exact star records", exact, "of 2500", flush=True)
    assert bag(restored) == bag(routed) and bag(maps) == bag(counts)
    assert found == sorted(truth.tolist())


if __name__ == "__main__":
    for name, scene, ruling, bench in [
        ("public", project.SEED, project.MOUNT, SEEDS),
        ("new sky", 349281630, 681940721, SEEDS),
        ("new optics", project.SEED, 711592825, (512647, 533914, 962001)),
    ]:
        print("Experiment", name, flush=True)
        with TemporaryDirectory() as folder:
            test(Path(folder), scene, ruling, bench, name == "public")
