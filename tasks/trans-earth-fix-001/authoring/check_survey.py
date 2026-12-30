"""Compare reconstructed directions with the catalog under three instruments."""

import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.spatial import cKDTree
from survey_optics import survey

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "solution"))
from survey import catalog


def verify(measured, source):
    distance, match = cKDTree(source).query(measured)
    assert np.array_equal(np.sort(match), np.arange(len(source)))
    print("Matched", len(match), "sources with maximum chord error", distance.max())
    assert distance.max() < 2e-12


measured = catalog(ROOT / "environment/assets/sky.json", verbose=True)
source = np.random.default_rng(4706281).normal(size=(5000, 3))
source /= np.linalg.norm(source, axis=1, keepdims=True)
verify(measured, source)
with TemporaryDirectory() as folder:
    path = Path(folder) / "sky.json"
    for seed in (790303, 790305):
        path.write_text(json.dumps(survey(source, seed).round(14).tolist()))
        print("Alternate instrument", seed)
        verify(catalog(path), source)
