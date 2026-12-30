# Optical navigation with sparse interferometric observations

D06 Transportation & Aerospace · III. Super-Decoding · version 0.10.0

## Solvability Reason

Register each globe against the sparse coast catalog and measure the specified bright arc using a scale fitted on separate photographs. Separate the channels via receiver loops and recover the wiring and point sets using repeated spacings across all 16 detector pictures. The calibration rays and catalog geometry resolve the curved projection and the two boresights, whose cross product has its sign fixed by the measured latitude. The image-only solution passes all eight observations, with maximum errors below 0.416° in direction, 0.160% in range and 0.328° in rotation offset.

## Response to the range calibration review

Earlier solver errors were available when version 0.6 set its 0.25% threshold. Its three blind trials each passed direction and phase on all eight views but missed every range. The old description permitted a faint outer edge several pixels from the reference arc. Version 0.10 specifies the complete bright-arc measurement, replaces the single-photo scale with a twelve-exposure estimate, calculates an allowance on 24 other photographs, and checks it on a further 22 photographs. Two empty date windows remain in the record. [The calibration protocol and uncertainty budget](RANGE_STUDY.md) give the independent result of 0.25% and disclose the earlier development. The eight evaluation photographs, telemetry and all three numerical scoring thresholds are unchanged.

Three earlier designs tested this bright-arc convention. Version 0.7 included three known alignment sources and a common optical matrix in a pair-displacement camera. GPT-6.3 Astra High passed three of three blind trials (8/8 directions, 8/8 ranges and 8/8 phases in each, in 216, 278 and 338 seconds). Version 0.8 removed the alignment sources and recorded the sum of two Fourier powers with independent stereographic calibrations. The model again passed all three trials (8/8 of each component in 411, 360 and 321 seconds). Version 0.9 used the sparse crossed-arm tracker with known receiver order. The three runs again each recovered 8/8 directions, 8/8 ranges and 8/8 phases, in 376, 398 and 416 seconds. These were fresh contexts with local code execution and network access prohibited by instruction. All three development studies are distinct from the final self-evaluation.

These trials showed that an explicit distance convention removed the original failure mode. The current tracker uses sparse two-channel cross-correlations and a curved optical trace. Version 0.10 keeps the images from 0.9 and provides the physical positions sorted by coordinate. The missing wiring tables require joint evidence across exposures. The grade remains strictly on the same eight navigation records. All eight Earth images, terrestrial calibration and numerical thresholds remain fixed. The current 1,500-second agent ceiling matches all three revised local studies. The original version 0.6 specified 7,200 seconds.

## Source records and selection

All eight color images are from the [NASA EPIC Team](https://epic.gsfc.nasa.gov/about). See the [metadata definitions](https://epic.gsfc.nasa.gov/about/api), `NOTICE` and `build.py`. The source identifier list and SHA-256 checksums are in that script. The label for direction is EPIC's reported `centroid_coordinates`. Range is the Euclidean norm of the spacecraft's `dscovr_j2000_position` in km. These labels are independent of the image solver. The archive API and the original JPEG comments are checked against one another. The comments are excised without changing any decoded pixel. No dates, image IDs or telemetry are copied to the answerer's workspace.

The sampling schedule was the 15th day of every third month from September 2023 to June 2025 inclusive. Before fitting, candidate longitudes were restricted to the Americas (−100°, −40°) and Africa through east Asia (0°, 143°) to favor continental coastlines. A seeded draw from each day's archive was shuffled. No image was removed or replaced after solving. A completely separate observation, [2015-10-31, 00:36:33 identifier](https://epic.gsfc.nasa.gov/archive/natural/2015/10/31/jpg/epic_1b_20151031003633.jpg), is retained only to reproduce the old scale diagnostic. Its vector norm is 1,453,260.73 km and the area-equivalent radius at mean RGB above 10 is 434.997 px.

The same global catalog is used for all shots. It samples the exterior rings of [Natural Earth's 1:50m land](https://www.naturalearthdata.com/downloads/50m-physical-vectors/50m-land/). At most one randomly selected vertex is kept per 1.5° cell. The resulting 3,997 points are shuffled independently of all observations. No selection depends on a feature's visibility or on solver output.

## Simulated attitude instrument

The Earth images and ephemerides are real. The dual-head correlator is simulated. The spacecraft vector from the same archived observation sets the normal to the two axes, and the reference phase equals the vector's right ascension minus EPIC east longitude, wrapped to one turn. The program `bench.py` builds an independent isotropic star catalog and a shuffled calibration pattern. Each tracker exposure measures a sampled set of complex cross-correlations between two arms with unknown receiver responses. [The instrument and inverse](TRACKER.md) describe how the two fields are recovered and calibrated, including ambiguity checks and full-frame residuals. The attitude solver uses the images and shared catalogs without access to telemetry, camera parameters or generator seeds.

## Additional review checks

* **Array registration** — the image-only reconstruction recovers all 480 station locations. Repeating the analysis with a fresh permutation applied to each arm of all 16 images gives the corresponding reordered positions without changing the geometry. The check loads the installation record only after inferring the positions. See [the wiring derivation](TRACKER.md#fixed-receiver-order).

* **No images** — the coast, pilot, receiver and star arrays are shared across all views. Those four files and the indexed names are unchanged under any of the 8! permutations of the exposure triplets. Even the closest two labeled directions are 15.13° apart or more. An order-based control verifies the common array dimensions, then splits the three object catalogs into eighths and estimates directions and orientation from the corresponding centroids. It recovers 0/8 directions and scores 0. A constant answer and ranking by compressed size also score 0. These tests do not rule out every possible shortcut.
* **Range convention** — changing only the radial cutoff from 60 to 10 with the same 0.85 weight increases the fitted radius by 2.429 pixels on the 2015 diagnostic, 2.497 on view 01, 2.380 on view 04 and 2.378 on view 08. This is larger than the roughly one-pixel range allowance. The fainter fit can be useful for locating shorelines. Range uses the bright fit with its own scale. The twelve settings in `precision.py` are a secondary sensitivity check, excluded from the budget calculation.
* **Clouds and geography** — the global search samples 65 latitudes and 720 longitudes. The smallest gap from a competitor farther than 10° is 0.0088 in the coarse score, on view 03. For view 04 the best score is 0.2118 against 0.0756 farther than 10°. Sampling the final shoreline objective at 0.05° intervals within ±2° of that grid winner gives a maximum of 0.017334 at a direction error of 0.199°. The best sampled value outside 0.45° is 0.016440. Continuous refinement gives an error of 0.185°. This is local evidence on a cloudy scene. The coarse grid alone and unfiltered coast matching both score 0.
* **Sign and wrap** — view 08 has the smallest absolute EPIC latitude, 1.757812°. This exceeds the sum of the 0.45° direction limit and the 0.30° declination offset bound. The opposite normal shifts phase by 180° and fails. The maximum EPIC latitude versus geocentric declination difference on the original records is under 0.175°. Reprojection of the 16 interferometric images agrees with all sampled detector components within 0.67 count before rounding, including real and imaginary parts. Both heads fit all 18 calibration rays in each pair.

## Reproduction

Run the following from the task directory with Python 3.12, NumPy, SciPy, OpenCV, Pillow and a C++17 compiler named `c++`. The checks are offline. The solver reads the workspace inputs. The audit compares its predictions against the archived labels and tests the verifier boundaries.

```sh
python -B authoring/range_study.py
python -B authoring/controls.py
python -B authoring/check_arrays.py
python -B authoring/precision.py
python -B authoring/audit.py
```

For a full data rebuild, use `python -B authoring/build.py /path/to/empty-cache` in a scratch copy with network access. See [the separate range study](RANGE_STUDY.md) for replay of the 58 calibration and verification photographs. No network access is needed for solving or grading. The latest trials and component errors are in [SELF_EVAL.md](SELF_EVAL.md).
