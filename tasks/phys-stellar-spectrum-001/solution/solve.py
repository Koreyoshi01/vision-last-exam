"""Solve using only the optical images in the specified directory."""

import json
import sys
from pathlib import Path

from hartmann import rectify
from invert_mix import unmix
from motion import reconstruct
from readout import recover
from registration import register
from surface_scan import surface


def solve(folder):
    display = recover(folder)
    mixed = unmix(folder, display)
    orders = rectify(folder, mixed)
    registered = register(orders, surface(folder))
    return {"stars": reconstruct(registered)}


if __name__ == "__main__":
    workspace = Path(sys.argv[1])
    result = solve(workspace)
    (workspace / "answer.json").write_text(
        json.dumps(result, separators=(",", ":")) + "\n"
    )
