# Optical navigation with sparse interferometric observations

D06 Transportation & Aerospace · III. Super-Decoding · version 0.15.0

## Solvability Reason

Use the two image-guide calibrations to reconstruct the eight Earth images, align the coast catalog and measure the specified bright arc. Infer the laboratory relays, beam shapers and detector readout from their separate observations, and recover both stellar fields using the pilot pattern and the survey fringes. Identify both camera frames from the catalog and use the Earth hemisphere to order them for relative twist. The reference passes all eight fixes with maximum errors below 0.416° in direction, 0.160% in range and 0.000001° in twist.

## Response to the range calibration review

Earlier solver errors were available when version 0.6 set its 0.25% threshold. Its three blind trials each passed direction and phase on all eight views but missed every range. The old description permitted a faint outer edge several pixels from the reference arc. Version 0.10 introduced the following changes retained here. The task specifies the complete bright-arc measurement, replaces the single-photo scale with a twelve-exposure estimate, calculates an allowance on 24 other photographs, and checks it on a further 22 photographs. Two empty date windows remain in the record. [The calibration protocol and uncertainty budget](RANGE_STUDY.md) give the independent result of 0.25% and disclose the earlier development. The eight evaluation photographs, telemetry and all three numerical scoring thresholds are unchanged.

Three earlier designs tested this bright-arc convention. Version 0.7 included three known alignment sources and a common optical matrix in a pair-displacement camera. GPT-6.3 Astra High passed three of three blind trials (8/8 directions, 8/8 ranges and 8/8 phases in each, in 216, 278 and 338 seconds). Version 0.8 removed the alignment sources and recorded the sum of two Fourier powers with independent stereographic calibrations. The model again passed all three trials (8/8 of each component in 411, 360 and 321 seconds). Version 0.9 used the sparse crossed-arm tracker with known receiver order. The three runs again each recovered 8/8 directions, 8/8 ranges and 8/8 phases, in 376, 398 and 416 seconds. These were fresh contexts with local code execution and network access prohibited by instruction. All three development studies are distinct from the final self-evaluation.

Version 0.10 required identification of two unknown wiring tables. The same model again recovered all 8/8 directions, ranges and rotation offsets on all three attempts, with final answer times of 404, 459 and 463 seconds. The PR disclosed that result. The direct block readout, repeated subarray shifts and simple optical model let solvers recover the boresights. The four pilot studies were separate from the trials below.

## Development since the wiring study

The previous rotation offset could be computed from the spacecraft vector and longitude alone. Versions 0.11 through 0.13 measured the first camera's roll, which also depends on its orientation about its own boresight. Neither an earlier answer nor identification of the Earth photograph determines this angle. The angles are drawn before imaging, independently of solver errors. We retain the original eight photographs, position vectors, coast sample and range calibration. The same four numbers per view are submitted using the existing field names, with the new definition of `phase_deg`. All numerical limits and the verifier code are unchanged.

The unpublished version 0.11 mixed spatial modes before detection, introduced lamp calibration and added periodic optical distortion. All three blind attempts still succeeded, including every roll, in 448, 553 and 499 seconds. The independent agents used reciprocal lamp readings and spectral searches on the two linear apertures. A common horizontal coordinate also survived the optical warp.

The unpublished version 0.12 added a calibrated phase carrier, a 20-layer beam shaper per arm, two-dimensional apertures and a second curved scan with an image slicer. All three new attempts passed again, including all 24 roll estimates. Their final answers were recorded at 807, 786 and 785 seconds. Their solutions used the direct lenslet correspondence, identified the relay from normalized lamp exposures, separated the sky fields and matched stars to a list of inertial directions. Some also used stellar declination to refine the Earth fit.

### Development version 0.13

* **Laboratory calibration.** The scanner has an eight-channel amplifier network and separately clocked digitizer lanes. There is no white-light reference picture. Four complementary pairs supply a common reference indirectly. Any two source matchings form a Hamiltonian cycle, so the short alternating traces used in the previous design cannot distinguish the settings.
* **Beam propagation.** Each of the two beam shapers has 28 active layers. An unknown fiber bundle separates each oblique survey from the microscope grid. Two aligned fibers fix the origin and signs of the reconstructed axes.
* **Spatial sampling.** Each six-mode coupler mixes both heads across three input positions. A different pair of polarization bases acts within each correlator tile. This removes the earlier direct two-channel separation and constant-amplitude factorization of the recorded blocks.
* **Sky geometry.** Six unsorted fringe lists replace the explicit star directions. Diffracted copies of a star now constrain two extra scan deflections in each sky field. The pilots do not pass through this final stage. A new roll draw was fixed before solving.

All three attempts on this unpublished version passed again. The last answers were recorded at 1,272, 1,320 and 1,491 seconds. The third agent reported recovering only one head for view 04. Its estimate using the remaining head and the Earth latitude had a circular error of 0.3155°, within the 0.40° limit.

### Development version 0.14

* **Relative attitude.** The requested angle now depends on two independent camera rotations about their boresights. Holding the Earth observation and first head fixed while rotating the other head changes the answer. The sky readout also includes an oblique fringe relay with a doubled vertical frequency. A new draw of camera rolls was fixed before solving. None of the twelve previously passing submissions from versions 0.10 through 0.13 recovers any of the eight new angles.
* **Earth measurements.** An image guide carries the original 8 × 8 color patches. Its two calibration mosaics determine where each patch came from. The Earth geometry and range protocol apply after the guide is inverted.
* **Phase and intensity measurements.** The laboratory tap has a direction-dependent reference phase at each output. The two beam shapers have 26 planes at unknown depths, and the two arms observe the same oblique direction in each survey picture. No layer collapses an axis of the survey grid. The detector reads the signed quadratures through three banks of balanced channels, calibrated by a common pulse measurement.

Two out of three blind trials passed version 0.14. The successful attempts submitted at 1,453 and 1,410 seconds. Both recovered the two camera orientations. The third recovered the Earth observations and found the folded spots but did not match the fields to the star catalog in time. Its submitted angles were all zero.

### Current design

The passing attempts used individual microscope frames to extract instantaneous probe values, the known baseline frame to reconstruct the catalog, and the simple tile response and independent event locations to undo the sky optics. Version 0.15 changes these measurements while retaining the same requested quantities.

* A three-tick integration and a rotating display replace the instantaneous microscope readings. Two modes disappear under integration. Unit polarization, integer quantization and a common layer stack constrain their recovery.
* The survey loses baseline labels, wavelength calibration and path biases. The six rows share the same mechanical strain. A common fit to the observed directions is required to distinguish the aliases.
* Each tile mixes four channels and their conjugates. A remaining station phase now affects the fit. The sum of each triplet of spatial frequencies measures a single coordinate with nineteen aliases.
* The circular phase scanner couples the timing of neighboring events. Reversals in scan order can occur. The electronics keep one setting for the two pilot and two sky groups of each observation pair.

The new roll draw was fixed before solving. Replaying all 15 answers from versions 0.10 through 0.14 gives zero rewards, with no angle within tolerance on any view. Versions 0.7 through 0.14 and the [current self-evaluation](SELF_EVAL.md) all used a 1,500-second budget. Because the design responds to past successes, the latest trials measure performance on a selected instance. They cannot establish the model's overall success rate.

The source photographs, telemetry, coast catalog, range convention, verifier and score limits are unchanged. The answer still requires only the four navigation quantities in each view. No intermediate instrument settings are graded.

## Source records and selection

All eight color images are from the [NASA EPIC Team](https://epic.gsfc.nasa.gov/about). See the [metadata definitions](https://epic.gsfc.nasa.gov/about/api), `NOTICE` and `build.py`. The source identifier list and SHA-256 checksums are in that script. The label for direction is EPIC's reported `centroid_coordinates`. Range is the Euclidean norm of the spacecraft's `dscovr_j2000_position` in km. These labels are independent of the image solver. The archive API and the original JPEG comments are checked against one another. The comments are excised. The simulated image guide moves whole blocks without requantization. Applying its inferred inverse restores every decoded pixel. No dates, image IDs or telemetry are copied to the answerer's workspace.

The sampling schedule was the 15th day of every third month from September 2023 to June 2025 inclusive. Before fitting, candidate longitudes were restricted to the Americas (−100°, −40°) and Africa through east Asia (0°, 143°) to favor continental coastlines. A seeded draw from each day's archive was shuffled. No image was removed or replaced after solving. A completely separate observation, [2015-10-31, 00:36:33 identifier](https://epic.gsfc.nasa.gov/archive/natural/2015/10/31/jpg/epic_1b_20151031003633.jpg), is retained only to reproduce the old scale diagnostic. Its vector norm is 1,453,260.73 km and the area-equivalent radius at mean RGB above 10 is 434.997 px.

The same global catalog is used for all shots. It samples the exterior rings of [Natural Earth's 1:50m land](https://www.naturalearthdata.com/downloads/50m-physical-vectors/50m-land/). At most one randomly selected vertex is kept per 1.5° cell. The resulting 3,997 points are shuffled independently of all observations. No selection depends on a feature's visibility or on solver output.

## Simulated attitude instrument

The Earth photographs and ephemerides are real. [The synthetic instrument](bench.py) constructs two orthogonal boresights in the plane perpendicular to the archived spacecraft position, then independently rotates the local X and Y axes around each boresight. Before rendering, the two local frames and normalized position n give β_h = atan2(n · Y_h, n · X_h) for each head. The target is β_A − β_B in degrees modulo 360. [The build script](build.py) records this value directly next to the independent EPIC labels. [The eight position vectors](position.json), in km, support offline author checks. Neither these vectors nor the installation record, seeds or answers are mounted in the solver workspace.

[The Earth image guide](GUIDE.md), [detector electronics](SENSOR.md), [lamp processing](ANALYZER.md), [polarimetry and stack recovery](SHAPER.md), [the relay and receiver derivation](TRACKER.md), [aperture inversion](APERTURE.md) and [optical calibration and sky search](OPTICS.md) give the reconstruction, relevant ambiguities and checks. Unknown phases, common translations of an event cloud and most hardware parameters have no bearing on the required answer once the frames are recovered. The calibration association and harmonic orders have a finite uniqueness check conditional on coordinate accuracy. The complete continuous inverse is supported by numerical reconstruction and independent tests. We do not claim a global uniqueness theorem for all continuous camera, atmosphere or detector models.

## Additional review checks

* **Lossless readout** — [the image guide check](check_guide.py) verifies the original decoded samples of all eight EPIC photographs and tests a different instrument with 18,220 changed tile positions. [The electronics check](check_sensor.py) tests the integer readout on two networks, comparing all 7,372,800 counts from the 16 sky and pilot frames in each experiment.
* **Calibration records** — [the lamp check](check_lamps.py) compares the inferred analyzer settings with two instruments. [The survey check](check_survey.py) compares the inferred inertial vectors with all 5,000 simulated catalog sources under three different instrument settings.
* **Oblique measurements** — [the microscope check](check_shapers.py) recovers all 12,480 settings from the 48 micrographs. Repeating the check with new lenslet positions, readout orientations, picture order and 6,323 changed cells also recovers all 12,480 settings.
* **From lamp pictures to locations** — [the author check](check_arrays.py) first estimates the relays and the 32 event sets using only public inputs. Both arms match all four complementary lamp pairs. The recovered point sets agree with all 634 simulated events to within 0.000000139 px per coordinate, allowing a separate translation, permutation and periodic wrapping in each field. Of these events, 288 are pilot detections, 258 catalog stars and 88 diffracted copies.
* **Sweep timing** — [the scanner check](check_sweep.py) repeats the recovery for the eight original observations, all eight observations with head A rotated and view 04 with only head B rotated. It tests clean and perturbed coordinates in all 17 cases. After accounting for the arbitrary translation of each group, the worst perturbed errors in pilot and sky positions are below 0.00000684 and 0.00000793 pixel, respectively.
* **Perturbed coordinates** — [the frame check](check_frames.py) translates and wraps all 32 recovered groups independently, shuffles the points and varies the group order. It adds uniform coordinate errors of up to 0.000001 pixel before calibrating and fitting the sky again. All eight normal directions and twists agree with the original simulated geometry to within 0.000005°. This is one seeded sensitivity experiment.
* **Second camera only** — [the view 04 check](check_second_head.py) rotates camera B by 23° and holds Earth, both boresights and all camera A points fixed. Only the fourth sky exposure changes. The twist increases by 23°. The reference recovers it within 0.000001°. This tests the single-head estimate that succeeded in version 0.13.
* **Changed hardware and roll** — [two reruns](transfer.py) check whether the software follows the images. Rotating the first camera's axes by 37.5° changes exactly eight sky pictures, shifting all eight target angles by −37.5°. The reference recovers all eight changed angles and fails against the original twist labels, as expected. Replacing both spatial relays, the lamp pairings and the two array fixtures while leaving the target frames fixed also gives eight complete fixes. The extra runs have maximum twist errors below 0.0001°. Their observations are excluded from the evaluation.

* **No images** — the coast, pilot, array, pairing, survey and pulse files are shared across all views. Those six files and the indexed names are unchanged under any of the 8! permutations of the exposure triplets. Even the closest two labeled directions are 15.13° apart or more. An order-based control verifies the common array dimensions, then decodes the common survey, splits the three object catalogs into eighths and estimates directions and orientation from the corresponding centroids. It recovers 0/8 directions and scores 0. A constant answer and ranking by compressed size also score 0. These tests do not rule out every possible shortcut.
* **Range convention** — changing only the radial cutoff from 60 to 10 with the same 0.85 weight increases the fitted radius by 2.429 pixels on the 2015 diagnostic, 2.497 on view 01, 2.380 on view 04 and 2.378 on view 08. This is larger than the roughly one-pixel range allowance. The fainter fit can be useful for locating shorelines. Range uses the bright fit with its own scale. The twelve settings in `precision.py` are a secondary sensitivity check, excluded from the budget calculation.
* **Clouds and geography** — the global search samples 65 latitudes and 720 longitudes. The smallest gap from a competitor farther than 10° is 0.0088 in the coarse score, on view 03. For view 04 the best score is 0.2118 against 0.0756 farther than 10°. Sampling the final shoreline objective at 0.05° intervals within ±2° of that grid winner gives a maximum of 0.017334 at a direction error of 0.199°. The best sampled value outside 0.45° is 0.016440. Continuous refinement gives an error of 0.185°. This is local evidence on a cloudy scene. The coarse grid alone and unfiltered coast matching both score 0.
* **Sign and wrap** — view 08 has the smallest absolute EPIC latitude, 1.757812°. This exceeds the sum of the 0.45° direction limit and the 0.30° declination offset bound. Selecting the other normal would switch the roles of the two heads. The largest difference between EPIC latitude and the declination of the original spacecraft vector is below 0.175°. The verifier tests cyclic wrapping, the 180° failure control, inclusive tolerance boundaries and invalid numeric values.

## Reproduction

Run the following from the task directory with Python 3.12, NumPy, SciPy, OpenCV, Pillow and a C++17 compiler named `c++`. The checks are offline. The solver reads the workspace inputs. The audit compares its predictions against the archived labels and tests the verifier boundaries.

```sh
python -B authoring/range_study.py
python -B authoring/controls.py
python -B authoring/array_mount.py
python -B authoring/check_guide.py
python -B authoring/check_sensor.py
python -B authoring/check_lamps.py
python -B authoring/check_survey.py
python -B authoring/check_shapers.py
python -B authoring/check_arrays.py
python -B authoring/check_sweep.py
python -B authoring/check_frames.py
python -B authoring/transfer.py
python -B authoring/check_second_head.py
python -B authoring/precision.py
python -B authoring/audit.py
```

The camera generator uses the NumPy random generator and numerical linear algebra. On the development host with the pinned packages, regeneration reproduced all 97 public assets, the eight position vectors and the label file byte for byte. Different LAPACK or compression implementations can change rendered bytes. For a full data rebuild, use `python -B authoring/build.py /path/to/empty-cache` in a scratch copy with network access. See [the separate range study](RANGE_STUDY.md) for replay of the 58 calibration and verification photographs. No network access is needed for solving or grading. The latest trials and component errors are in [SELF_EVAL.md](SELF_EVAL.md).
