# Optical navigation with a folded star detector

D06 Transportation & Aerospace · III. Super-Decoding · version 0.6.0

## Solvability Reason

Recover the angular scale from the calibration exposure and the visible limb, and estimate the terrestrial direction by aligning local shoreline evidence with a spherical projection of the sparse coast catalog. Each attitude plate is the sum of two fields with an unknown common distortion. Unlabeled calibration rays fix that distortion. Each resulting spot gives a finite set of possible rays. The two consistent catalog rotations define an axis up to sign. The latitude inferred from the Earth image resolves that sign. The maximum errors over eight observations were below 0.416° in direction, 0.147% in range and 0.328° in rotation offset. These are numerical results on the released material.

## Source records and selection

All eight color images are from the [NASA EPIC Team](https://epic.gsfc.nasa.gov/about). See the [metadata definitions](https://epic.gsfc.nasa.gov/about/api), `NOTICE` and `build.py`. The source identifier list and SHA-256 checksums are in that script. The label for direction is EPIC's reported `centroid_coordinates`. Range is the Euclidean norm of the spacecraft's `dscovr_j2000_position` in km. These labels are independent of the image solver. The archive API and the original JPEG comments are checked against one another. The comments are excised without changing any decoded pixel. No dates, image IDs or telemetry are copied to the answerer's workspace.

The sampling schedule was the 15th day of every third month from September 2023 to June 2025 inclusive. Before fitting, candidate longitudes were restricted to the Americas (−100°, −40°) and Africa through east Asia (0°, 143°) to favor continental coastlines. A seeded draw from each day's archive was shuffled. No image was removed or replaced after solving. A completely separate observation, [2015-10-31, 00:36:33 identifier](https://epic.gsfc.nasa.gov/archive/natural/2015/10/31/jpg/epic_1b_20151031003633.jpg), gives the calibration. Its vector norm is 1,453,260.73 km and the area-equivalent radius at mean RGB above 10 is 434.997 px.

The same global catalog is used for all shots. It samples the exterior rings of [Natural Earth's 1:50m land](https://www.naturalearthdata.com/downloads/50m-physical-vectors/50m-land/). At most one randomly selected vertex is kept per 1.5° cell. The resulting 3,997 points are shuffled independently of all observations. No selection depends on a feature's visibility or on solver output.

## Simulated attitude instrument

The Earth photographs and ephemerides are real. The additional tracker in `bench.py` is simulated. The two axes are mutually perpendicular and both normal to the actual geocentric direction. Each head has an independent roll and a circular 7° half-angle stop. The simulation starts with a catalog of 5,000 isotropic unit directions, drops stars independently with probability 0.15 and adds eleven unrelated spots per plate. The two fields share an affine and radial distortion, drawn independently for each pair. Summing identically addressed pixels of adjacent tiles folds the projection onto a 1080 × 1080 torus. A single source produces 19 translated Gaussian lobes of width 1.45 pixels. Measurements include Poisson noise, read noise and quantization. The calibration frames contain the same 54 known tangent-plane directions in all eight exposures with the optical parameters of the associated star plate.

The offset is defined by the difference between the archived J2000 position's right ascension and the archived east-positive geographic longitude, modulo 360°. The labels use no fitted optical parameters or predictions.

## Independent solution

1. Correlate each plate with the supplied response using circular FFTs. Align the 19 lobes locally, trim overlapping contributions and refine the common offset by fitting the Gaussian profiles.
2. Fit three-point affine hypotheses to the inner calibration rays and gradually extend the trusted radius while fitting the distortion. All 54 pilots map to distinct observations on each plate. Across the eight plates the largest calibration residual was below 0.0081 pixels.
3. Enumerate all possible readout tiles inside the field stop and invert the distortion. The first star plate yields 63 spots and 2,825 candidate unit rays. The search does not use the simulation seed. The C++17 program indexes catalog triangles by their shortest and longest chords with boundary-aware binning. It enumerates triples of different sources with chords between 0.012 and 0.090 and checks all three lengths to within 0.0000009.
4. Fit proper rotations by singular value decomposition, count distinct source and star matches after refinement, and take the two supported orientations. The first exposure has 697 seed triangles and final supports of 28 and 24 stars. Every retained orientation has at least eleven supporting matches. No alternative found by the search has more than three. The largest departure from orthogonality is below 0.0000024°. The smallest absolute geographic latitude is above 1.75°. Even allowing a 0.45° positional tolerance and 0.30° of declination difference, the sign of the cross product can be determined. The opposite sign changes the requested offset by 180° and fails.
5. The catalog ranking and the surface registration are empirical checks across all supplied observations. There is no general proof that every possible image with clouds and detector noise must yield a unique estimate.

## Calibration and diagnostics

Disk radii are approximately 409–447 pixels. A pixel near the center spans about 0.14° and a one-pixel radius change affects range by roughly 0.24%. The range tolerance corresponds to a little more than one pixel in radius. A varying unilluminated crescent can shift a full-area estimate by more than this. The reported camera centroid, center of the lit region and center of the fitted silhouette need not coincide. A blind uniform guess of one direction in the allowed latitude band has probability no greater than (1 − cos 0.45°) / (2 sin 32°), about 0.0029%, even before requiring range or the other seven views.

Run `python -B authoring/audit.py` in the task root with Python 3.12, NumPy, SciPy, OpenCV, Pillow and a C++17 compiler named `c++`. It reads only the supplied assets to form estimates, then checks agreement with the archived telemetry. The local test for a prompt-only constant answer and the test ranking shots by compressed byte size both score 0. A coarse coast detector without local background subtraction also scores 0. With background subtraction the coarse grid still scores 0 under the tighter limits. Continuous refinement scores 1. The narrowest difference between the best and best distant scores in this particular grid is about 0.0088. This is evidence for the released observations, not a formal uniqueness guarantee for arbitrary cloud cover.

For a reproducibility check use a **scratch copy** of this task. Run `python -B authoring/build.py /path/to/empty-cache` to download the public inputs with curl and rebuild the assets and labels. This author-side step uses the network. Solving, grading and the audit are offline. The tested versions were Python 3.12.16, NumPy 2.6.0, SciPy 1.18.1, Pillow 13.0.0 and OpenCV 5.1.0.

## Precision revision

The workspace is byte-identical in versions 0.4, 0.5 and 0.6. All changes to the solver-facing text are numerical tolerances. The eight Earth views, sky and calibration plates, catalogs and reference telemetry were fixed before this sensitivity study. No observation was replaced or dropped. Version 0.4 accepted 0.90° great-circle separation, 0.80% relative range error and 1.10° circular error. Version 0.5 reduced these to 0.45°, 0.40% and 0.40°. Version 0.6 changes only range, to 0.25%.

### Why this tolerance is measurable

The geographic and phase limits correspond to roughly three central pixels. A 0.25% range error corresponds to approximately 1.02 to 1.12 pixels of radius over these images. The calibration uncertainty is about a pixel. This is demanding. A potential source of range bias is interpreting a crescent shadow as a smaller planetary disk. The goal is the telemetry range. A fixed threshold applied to the total illuminated area does not always estimate that range accurately enough.

The reference starts with the area-equivalent radius of the visible haze. It samples the outer contour at 1,440 equally spaced bearings. It then fits a center shift and radius by smoothed 85th-percentile regression. This reduces the effect of inward errors on the dim side. The center estimate uses mean RGB above 10. The shoreline projection uses a one-pixel inward offset from the initial radius. The same method estimates the radius for distance from a brighter arc at mean RGB above 60. This arc measurement is less sensitive to dark edge haze. It gives 435.003 pixels on the separate 2015 calibration exposure, which rounds to the 435.0 pixels supplied in the question. The old area measurement gives 434.997 there. The two radius estimators agree on the independent calibration while reacting differently to the dark crescent in the test views. Maximum range error across the eight real photographs is 0.1469% rounded to four decimals. The stricter observer's formula is applied identically to all images. Its solver reads only the public workspace.

The calibration exposure from the NASA EPIC Team is included in `authoring/calibration.jpg`. It is distinct from all eight evaluated views and only used in the audit. The original JPEG SHA-256 is 071c122b9194d2465f30932dc34e274bdd4260300d11ef7a281d1c87d90e9fa8. Its telemetry comment is stripped without re-encoding, leaving SHA-256 6a6c1a9221400337c5c3d143100279d2b876f77d5b17ae71d5583ae6b22cbb7a. The audit checks the stripped digest and both radius readings. The original image is available from the NASA EPIC archive linked above. During development multiple edge estimators and thresholds were inspected with the previous solver and model errors available. These are results for the eight fixed photographs, without a claim of generalization to other atmospheric conditions.

### Stability of the range measurement

Run `python -B authoring/precision.py` to change only the radius estimator, leaving the catalog registration and the stated calibration unchanged. The script evaluates mean RGB cutoffs 45, 51, 55 and 60 at all three quantiles 0.80, 0.85 and 0.90. The 12 calibration radii are between 434.628 and 435.860 pixels, within one pixel of the stated scale. All twelve variations meet the 0.25% limit on all eight test photographs, with a worst individual range error below 0.238%. This sensitivity check uses the same data. It is neither a separate blind trial nor evidence about unobserved conditions. In particular, the question leaves the limb estimator unspecified, so the boundary between cloud, haze and dark space is the main source of systematic uncertainty.

### Retrospective scoring

Both 0.4 answers score **0** under the 0.5 rule. Each misses range on views 02, 04 and 07. Both pass the revised direction and rotation limits. The original test takers saw the looser limits. Rescoring them provides a sensitivity analysis only. Fresh models receive the revised limits at the start of their own runs.

## Earlier trials

The first version exposed a full land polygon catalog, which enabled a land-mask solution. The second used isolated coastal vertices. Both versions were solved in development. Version 0.3 added two fields superimposed on a conventional detector. GPT-6.3 Astra High scored 1 on that version in a local blind trial with code execution. Its solution used angular star-pair matching, rotation fitting, coastal projection and multiple limb thresholds. Version 0.4 changes how a bearing is observed, while keeping all eight Earth photographs, the independent measurements, sampling schedule and scoring tolerances of version 0.3. No case was removed on the basis of solver performance.

## Local blind trial of version 0.4

GPT-6.3 Astra High scored **1**. It recovered the projections from the calibration exposures, enumerated the folded rays, used catalog pairs to propose rotations and found all 16 tracker orientations. It combined image-derived limb measurements and coastline matching. The largest direction, range and phase errors were below 0.211°, 0.497% and 0.149°. Unlike a single heading or speed estimate such as `trans-fpv-heading-001`, the task recovers two reference frames and an absolute scale.

A second independent GPT-6.3 Astra High session also scored **1**. It calibrated the optics, identified catalog matches and checked overlays of projected coastlines. Its worst direction, range and phase errors were below 0.178°, 0.513% and 0.167° respectively.

Both fresh sessions had the instruction and the workspace files with local code execution. They reported no web or network use (`web_search = 0`). Restrictions were given by instruction and the session was outside Harbor. A separate process ran the released verifier on the submitted JSON. Human performance was not measured. AI assistance covered design, implementation, self-testing and documentation.

## Fresh trials at 0.40% distance error

Two new code-enabled GPT-6.3 Astra High sessions received the version 0.5 tolerances before starting. Their final answers scored **1** and **0**. The first fitted the lit arc and cross-checked the scale against shoreline projections. Its peak distance error was 0.349745%. The second solved both camera orientations and every geographical direction but missed the range criterion on six of eight fixes. Its largest range error was 0.463375%. Neither received correctness feedback. The ranges are compared with independent geocentric telemetry.

## Fresh trials of the published 0.25% distance rule

**GPT-6.3 Astra High passed 0 of 3 independent blind sessions.** All runs received only the English instructions and workspace files. The three sessions could use Python and C++ and reported no network use. Access was constrained by instruction outside Harbor. These runs are separate from the retrospective tests. A separate process scored only the final answers against the archived telemetry.

| Run | Worst great-circle error | Worst relative range error | Worst rotation error | Ranges outside limit | Reward |
|---|---:|---:|---:|---:|---:|
| 1 | 0.32505° | 0.59138% | 0.10337° | 8 / 8 | 0 |
| 2 | 0.23846° | 0.44317% | 0.13289° | 8 / 8 | 0 |
| 3 | 0.21136° | 0.49845% | 0.13586° | 8 / 8 | 0 |
| Image-only reference | 0.41578° | 0.14686% | 0.32780° | 0 / 8 | 1 |

The first solver combined the illuminated limb and coastlines, the second included an oblateness correction, and the third normalized the bright arc to a median apparent limb. Every direction and phase met its threshold. All 24 reported ranges were underestimated, with errors from 0.40958% to 0.59138% after rounding. That systematic bias is consistent with placing the physical edge a few pixels too far out, although the measurements alone do not identify a unique cause. This is a small local test on these eight photographs. It does not estimate a population pass rate.
