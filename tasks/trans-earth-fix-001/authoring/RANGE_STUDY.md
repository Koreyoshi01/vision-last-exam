# Independent calibration of the range measurement

The original study used one scale exposure and examined errors on the eight benchmark photographs. The earlier solver errors were already known when the original distance tolerance was chosen. Also, a one-pixel uncertainty on an apparent radius of 435 pixels corresponds to about 0.23% even before measuring the target. That study alone did not settle how accurately two independent limb measurements could be combined.

This revision fixes a specific bright-arc convention and measures the resulting combined error on a separate collection of NASA EPIC photographs. It yields a scale of **632,246,036 km·px** and an inclusive range tolerance of **0.25%**. The percentage happens to coincide with the previous one. The scale and the uncertainty calculation have changed.

## Separation of data

The original solver's bright-arc estimator predates this study. The [sampling and budget plan](range_protocol.json) was written after the earlier benchmark trials and before extracting any new radii. It retains that estimator unchanged. No trial answers, benchmark-view errors, benchmark images or 2015 scale photograph enter the new scale or tolerance calculation. This is a new temporal validation of a previously developed method. It does not imply the original development was blind.

| Dates | Planned windows | Images measured | Purpose | Maximum absolute range error |
| --- | ---: | ---: | --- | ---: |
| 2021 | 12 | 12 | Fit the scale only | 0.14066% |
| 2022–2023 | 24 | 24 | Set the error allowance | 0.17854% |
| 2024–2025 | 24 | 22 | Verify the locked result | 0.15184% |

Maxima are rounded upwards for display. All **22/22** available verification observations pass. The [calibration record](range_calibration.json) was written before measuring the held-out images. Its SHA-256 is bound into the [validation record](range_validation.json). The digests detect file changes and are not an external timestamp service.

Each month, start with the fifth day. Use the first nonempty NASA natural-color listing through the fourteenth, taking the exposure closest to noon UTC by the API's `date` field. Break ties by ascending image name. Every benchmark Earth photograph in the original task was taken on the fifteenth. No image was replaced on the basis of its fit, clouds, shorelines or angle of illumination. Every date in the August and September 2025 windows had an empty listing, recorded as missing with no substitute. In October 2025 the first available day was the ninth. The downloaded images span 58 different dates. The two missing windows and the concentration around noon limit generalization to other dates and longitudes.

Each JPEG was matched to the [NASA EPIC Team archive API](https://epic.gsfc.nasa.gov/about/api). The daily record and embedded JPEG comment had to agree on both the J2000 position and disk-center coordinates. Distance D is the Euclidean norm in km of the three spacecraft coordinates. The JPEG comments are used solely for author-side verification. Raw images with telemetry are never loaded into the agent workspace by the study.

## What is measured

Use mean RGB on the decoded 0–255 scale. Initialize at the centroid of the N pixel centers above 10 with radius sqrt(N/π). At 1,440 equally spaced angles, bilinearly sample offsets −20 to +13.75 pixels in quarter-pixel steps from that radius. Take the largest offset strictly above mean RGB 60, using −50 if none. Add 0.125 pixels and the initial radius. Fit the resulting values against cosine, sine and an intercept. Use 20 weighted least squares fits starting with unit weights. At each update, weight each squared residual by 0.85 / hypot(0.05, e) for positive e and 0.15 / hypot(0.05, e) otherwise, with e equal to observed minus fitted. The final intercept is R in pixels. See `limb_fit` in [the reference implementation](../solution/navigate.py).

The radius from fitting the fainter outer haze at level 10 is also recorded as a diagnostic. On the held-out set it exceeds the level-60 result by 2.048 to 2.543 pixels, median 2.300 pixels. This change is larger than the range tolerance at a typical radius. The bright-arc measurement and its own scale must be used together. Level 10 provides an initial location. It is not the range convention.

## Error budget

For a distant spherical target with a fixed plate scale, projected radius varies approximately as 1/D. The effective scale absorbs the chosen limb convention. The absolute scale is fixed by the rounded median of D times R over the twelve scale images. The estimate for a new observation is K/R.

On the next 24 observations the largest absolute relative error was

```
M = max |K / (R D) − 1| = 0.00178532335472692.
```

These residuals include both the effects of using a fixed scale inferred from other photographs and the error of measuring a new limb. They also include model mismatch across the observed distances. Treating the obsolete single calibration photograph as an extra independent one-pixel error would measure a different procedure.

The plan adds a repeatability reserve of one full radial sampling step at the smallest fitted radius in the budget cohort. That radius was 397.979778 px. The reserve is a conservative design margin for discretization, not a measured standard deviation.

```
S = 0.25 / min R = 0.00062817262030891.
M + S = 0.00241349597503583.
ceil(2000 × (M + S)) / 2000 = 0.0025.
```

The last step rounds the design allowance upwards in increments of 0.05 percentage points. The verifier directly compares against the inclusive limit without rounding submitted measurements.

As an additional sensitivity check, omit each scale photograph in turn. The maximum fractional shift U in the median relative to K is 0.00002119866. Perturbing scale and radius together in the adverse direction, the nonlinear upper envelope (1 + M)(1 + U)/(1 − S) − 1 is 0.24363%. This check did not set the limit. Neither the empirical envelope nor the leave-one-out calculation guarantees a future population error rate. The temporal holdout provides a direct test on later observations over approximately 1.39 to 1.58 million km.

## Reproduction

Run these commands from the task root with the solution dependencies installed. The first command recalculates the error budget and partition checks entirely offline from the attached records. The second optionally retrieves the original [NASA EPIC](https://epic.gsfc.nasa.gov/about) images into a private author cache outside the workspace, verifies image hashes and telemetry, and repeats the complete image measurements. It requires curl and network access for uncached data. No network is required to solve or score the task.

```sh
python3 -B authoring/range_study.py
python3 -B authoring/range_study.py /path/to/private-epic-cache
```

The daily endpoint is `https://epic.gsfc.nasa.gov/api/natural/date/YYYY-MM-DD`. The original file for each record is under `https://epic.gsfc.nasa.gov/archive/natural/YYYY/MM/DD/jpg/<image>.jpg`. Original photographs and telemetry are courtesy of the NASA EPIC Team. See [NOTICE](../NOTICE).
