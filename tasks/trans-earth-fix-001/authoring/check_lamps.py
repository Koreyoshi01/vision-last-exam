"""Cross-check the digitizer, amplifier settings and interferogram inversion."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "solution"))
import analyzer
import banks


def inverse(root):
    raw = banks.read(root)
    route = banks.findslots(raw)
    grouped = banks.shuffle(raw, route)
    ticks = banks.estimate_readout(grouped)
    mixed = banks.cycle(grouped, ticks)
    network = banks.estimate(mixed)
    clock = analyzer.reclock(root)
    ports = analyzer.registration(root)
    order = ports.argsort(axis=1)
    paths = sorted(root.glob("lamp_*.png"))
    fields = np.array([analyzer.raw(path, order) for path in paths])
    carrier = analyzer.get_speeds(fields, order)
    result = {
        p: analyzer.correct(f, order, carrier, p)
        for p, f in zip(paths, fields, strict=True)
    }
    return route, ticks, network, clock, ports, carrier, result


def inputs(seed):
    from relay_optics import relay_setup, screen

    for arm in range(2):
        h, _, masks, schedule = relay_setup(arm, seed)
        for k, m in enumerate(masks[schedule]):
            covariance = h @ (np.eye(len(h)) + m) @ h.conj().T
            power = np.sqrt(covariance.diagonal().real)
            yield arm, k, screen(covariance / power[:, None] / power, seed, arm, k)


def check(root, seed):
    route, ticks, network, clock, ports, carrier, result = inverse(root)
    import lamps

    np.testing.assert_array_equal(route, lamps.slots(seed).argsort(axis=0))
    np.testing.assert_array_equal(ticks, lamps.late(seed).argsort(axis=-1))
    np.testing.assert_allclose(network, lamps.bank(seed), atol=1e-12, rtol=0)
    np.testing.assert_array_equal(clock, lamps.clocks(seed))
    np.testing.assert_array_equal(ports, lamps.scanner(seed))
    speed = np.random.default_rng([37630, seed]).integers(-95, 96, 240)
    np.testing.assert_array_equal(carrier, speed)
    peak = max(
        np.max(abs(result[root / f"lamp_{arm}_{k}.png"] - c))
        for arm, k, c in inputs(seed)
    )
    assert peak < 0.00005
    print("All discrete settings match. Peak coherence discrepancy", peak)


if __name__ == "__main__":
    check(ROOT / "environment/assets", 251094)
    from lamps import render

    with TemporaryDirectory() as tmp:
        other = Path(tmp)
        for arm, k, c in inputs(306982):
            Image.fromarray(render(c, 306982, arm, k)).save(
                other / f"lamp_{arm}_{k}.png"
            )
        check(other, 306982)
