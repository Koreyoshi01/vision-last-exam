"""Generate an independent source record and pass its images through the bench."""

import json
from pathlib import Path

import deflectors
import project
from diffuser import expose
from exposure_mix import mix
from rack import calibrate

ROOT = Path(__file__).resolve().parents[1]
SEEDS = (492853, 778132, 1464280)


def render(folder, sources, mount=project.MOUNT, seeds=SEEDS):
    source_images = project.project(sources, mount)
    deflectors.scan(folder, mount)
    slices = calibrate(folder, source_images, seeds[0])
    display = mix(folder, slices, seeds[1])
    expose(folder, display, seeds[2])
    return source_images, slices, display


def build():
    sources = project.sky()
    record = {"stars": sorted(sources.tolist())}
    gt = ROOT / "tests" / "gt.json"
    gt.parent.mkdir(exist_ok=True)
    gt.write_text(json.dumps(record, separators=(",", ":")) + "\n")
    folder = ROOT / "environment" / "assets"
    folder.mkdir(parents=True, exist_ok=True)
    render(folder, sources)
    print("Emitter records", len(sources))
    print("Optical images", len(list(folder.glob("*.png"))))


if __name__ == "__main__":
    build()
