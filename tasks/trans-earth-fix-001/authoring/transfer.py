"""Counterfactual roll and independent-hardware tests with the same Earth records."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from bench import capture, sky

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "environment/assets"
sys.path.insert(0, str(ROOT / "tests"))
from evaluate import grade, read


def variant(offset, relay, fixture):
    observations = json.loads((ROOT / "authoring/position.json").read_text())
    old = json.loads((ROOT / "tests/gt.json").read_text())
    target = {}
    with TemporaryDirectory() as temp:
        root = Path(temp)
        setup = sky(root, relay, fixture)
        for p in [
            ASSETS / "coast.json",
            *ASSETS.glob("view_*.jpg"),
            *ASSETS.glob("earth_*.png"),
        ]:
            shutil.copyfile(p, root / p.name)
        rng = np.random.default_rng(5912378)
        for i, v in enumerate(observations, 1):
            name = f"view_{i:02d}"
            angle = capture(
                setup, v, root / f"sky_{i:02d}.png", rng, roll_change=offset
            )
            assert (
                abs((angle - old[name]["phase_deg"] + offset + 180) % 360 - 180) < 1e-9
            )
            target[name] = dict(old[name], phase_deg=angle)
        changed = [
            p.name
            for p in sorted(ASSETS.iterdir())
            if p.read_bytes() != (root / p.name).read_bytes()
        ]
        if offset:
            assert len(changed) == 8 and all(p.startswith("sky_") for p in changed)
        else:
            assert all(
                p.startswith(("sky_", "cal_", "lamp_", "panel.", "array."))
                for p in changed
            )
        print(
            "Changed",
            len(changed),
            "workspace files. Relative twist change",
            -offset,
            flush=True,
        )
        subprocess.run(
            ["bash", str(ROOT / "solution/solve.sh")],
            check=True,
            env=dict(
                os.environ, VLE_WORKSPACE_DIR=str(root), VLE_PYTHON=sys.executable
            ),
        )
        answer = root / "answer.json"
        model = json.loads(answer.read_text())
        errors = [
            abs((model[k]["phase_deg"] - target[k]["phase_deg"] + 180) % 360 - 180)
            for k in model
        ]
        print("Peak twist error", max(errors))
        # The targets are made available for grading only after the solve.
        (root / "target.json").write_text(json.dumps(target))
        truth = read(root / "target.json")
        assert grade(answer, truth)
        assert grade(answer, read(ROOT / "tests/gt.json")) == (offset == 0)
        print("All eight fixes passed", flush=True)


if __name__ == "__main__":
    variant(37.5, 251094, 7416847)
    variant(0.0, 306982, 258801)
