"""Verify line mapping, every rounded rotation and exact transfer to another readout."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import cv2
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "environment/assets"
sys.path.insert(0, str(ROOT / "solution"))
from sensor_decode import align, decode, infer, undo_lines


def check_network(root, seed):
    clocks, lines, stages = infer(root)
    from sensor import DIMS, setup

    modules, order, cables, (j, k) = setup(seed)
    assert np.array_equal([t[0] for t in stages], order[::-1])
    # Check each recovered pairing and angle in physical port order.
    at = [len(m) for m in modules]
    count = 0
    for axis, gate in stages:
        at[axis] -= 1
        reference = modules[axis][at[axis]]
        assert sorted(zip(*gate)) == sorted(zip(*reference))
        count += len(gate[0])
    # Individual gauges (two simultaneous polarity flips, or a common
    # clock shift absorbed by a bus permutation) have no effect here.
    labels = np.arange(1, 1 + np.prod(DIMS)).reshape(DIMS)
    routed = labels.copy()
    for t, (pos, polarity) in enumerate(cables):
        y = np.moveaxis(routed, t, 0)
        y[:] = y[pos] * polarity[:, None, None]
    routed = routed[np.arange(60)[:, None, None], j[:, :, None], k[:, None, :]]
    np.testing.assert_array_equal(undo_lines(align(routed, clocks), lines), labels)
    print("Matched", count, "gates and", labels.size, "signed output addresses")


def check():
    scans = {
        p.name: cv2.imread(str(p), cv2.IMREAD_UNCHANGED)
        for p in sorted(ASSETS.glob("*.png"))
        if p.name.startswith(("cal_", "sky_"))
    }
    assert len(scans) == 16
    raw = {name: decode(ASSETS, picture) for name, picture in scans.items()}
    check_network(ASSETS, 192587)
    from sensor import calibrate, encode

    for name, frame in raw.items():
        np.testing.assert_array_equal(encode(frame), scans[name])
    # Draw a second reader independently and decode the same frames again.
    with TemporaryDirectory() as temp:
        other = Path(temp)
        seed = 192594
        calibrate(other, seed)
        check_network(other, seed)
        for frame in raw.values():
            np.testing.assert_array_equal(decode(other, encode(frame, seed)), frame)
    print(
        "Checked",
        sum(f.size for f in raw.values()),
        "integer counts in each experiment",
    )


if __name__ == "__main__":
    check()
