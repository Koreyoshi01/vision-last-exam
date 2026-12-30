"""Check the common image guide, including a separate draw of all its electronics."""

import hashlib
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "solution"))
from earth_decode import (
    M,
    N,
    balance_read,
    calibration,
    image,
    linearize,
    sense,
    sequence,
)

# SHA-256 of the decoded row-major BGR bytes of the eight original 4:4:4
# source JPEGs using the workspace version of OpenCV.
ORIGINAL = [
    "64cd8ca9a556a330191f638a37e2d3ffbcfb81271c72ccfe013a6da3ee3ab6cb",
    "2fe813396c4233f3704b0cbe17129dcf62de3816b58a017ca7e7ee3baa8ff0bd",
    "a38cfbedf066fa327c93e81123e425a07d5beac269daeecfffbb0ba74dbaa178",
    "ef0670a2f1019bbe1ec19d0b98a1cf482f1328fce5efebd86d2e685962c9467d",
    "d3e16a0e765568b3644e854c76e10bbfcea3ecc153fb8c8fe39ec67aa2f0427b",
    "393c154e8cccfb95d47584b746f71cbc25c7aa676ca1de16d1a353f715f86ea1",
    "febc9832dab47ce25be81d4219586a81fa0d15101ed78d07e38997421353b8b9",
    "7fb688622862ca94f4b6bad3a3dc2df2944c1a50019a82199b0074ce4492bf55",
]


def independent(root):
    settings = []
    for arm in range(2):
        trace, rank = sequence(sense(root / f"earth_{arm}.png"))
        data, response = linearize(trace)
        projector, _ = balance_read(data)
        settings.append((rank, response[:, 1:], np.sort(projector, axis=1)))
    a, b = [z[2] for z in settings]
    dist = np.linalg.norm(a[:, None] - b[None], axis=-1)
    return settings, dist.argmin(1), calibration(root)


def check(root, seed):
    from earth_readout import guides, permutation

    with TemporaryDirectory() as temp:
        folder = Path(temp)
        if root is None:
            root = folder
            guides(folder, permutation(seed), seed)
        settings, flashes, order = independent(root)
        target = permutation(seed)
        truth = guides(folder, target, seed)
        np.testing.assert_array_equal(order, target.argsort())
        np.testing.assert_array_equal(truth[1][0][1:][flashes], truth[0][0][1:])
        for (rank, response, _), (_, _, f, g, k, schedule) in zip(
            settings, truth, strict=True
        ):
            np.testing.assert_array_equal(rank, schedule.reshape(-1, M).argsort(1))
            np.testing.assert_array_equal(response, np.column_stack([f, g, k]))
        print(
            "Recovered 162 bank orders, 36450 responses, 41 flash matches and",
            N * N,
            "tile positions.",
        )
        return order


def main():
    root = ROOT / "environment/assets"
    order = check(root, 914052)
    files = sorted(root.glob("view_*.jpg"))
    digests = [hashlib.sha256(image(p).tobytes()).hexdigest() for p in files]
    assert digests == ORIGINAL
    print(
        "All eight recovered images agree byte for byte with the original decoded samples."
    )
    variant = check(None, 825170)
    print("Changed input positions in the second instrument", np.sum(variant != order))


if __name__ == "__main__":
    main()
