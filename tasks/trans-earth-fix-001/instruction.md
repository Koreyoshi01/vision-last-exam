# Optical navigation with a folded star detector

A spacecraft's telemetry has been detached from its images. Each of the eight real Earth images `/workspace/view_01.jpg` through `/workspace/view_08.jpg` is paired by index with a simulated dual-head star observation `/workspace/sky_01.png` through `/workspace/sky_08.png`. For each pair, recover the Earth latitude and longitude at disk center, the geocentric range and the rotation offset between the inertial and geographic frames. The eight views are in random order. The tracker has one fixed wiring arrangement across all observations.

## Calibration data

* The camera looks approximately through Earth's center. North is up and east is right at disk center. Use the globe's apparent center, which may differ by several pixels from the center of the frame. The north or south latitude of the view is at most 32°. There is no constraint on longitude.
* Use an Earth radius of 6,371 km if needed. For range, use the calibrated **bright arc** defined below. The diffuse fringe is useful for locating the disk but gives a different radius.
* The onboard navigation catalog `/workspace/coast.json` is a shuffled array of [longitude, latitude] pairs in degrees. It contains a sparse worldwide sample of shoreline points, at most one per 1.5° × 1.5° cell. There is no connectivity or indication of which side is land. Neighboring entries in the file are unrelated. The same catalog applies to every shot. Some points belong to small islands or lie behind the limb, in shadow or under clouds. Ice, inland water and scattering can mimic a coast.

## Range calibration

The effective plate scale for the following radius convention is K = **632,246,036 km·px**. Estimate range in km as K/r. An independent set of calibration photographs gave a maximum relative residual of 0.179% (rounded up). Allowing one additional radial sampling step and rounding the resulting limit upward to the next 0.05 percentage point gives the 0.25% range tolerance.

Use the arithmetic mean of decoded RGB on a 0–255 scale. Pixel centers have integer coordinates starting at the upper left, x right and y down. Let c be the centroid of the N pixels above 10, and set r₀ = sqrt(N/π). At each angle θ = 2πj/1440, j = 0..1439, sample at c + (r₀ + s)(cos θ, sin θ), for s = −20, −19.75, …, +13.75 pixels. Use bilinear interpolation (reference convention: OpenCV remap with float32 maps and INTER_LINEAR). Set y(θ) = r₀ + 0.125 + the largest s whose sample strictly exceeds 60, using −50 for that offset if no sample qualifies.

Fit y(θ) ≈ a cos θ + b sin θ + r by weighted least squares. Start with all weights equal to one and fit 20 times. With e = observed minus fitted, the next weight on each **squared** residual is (0.85 if e > 0 else 0.15) / sqrt(0.05² + e²). Use the intercept r from the last fit for range. This convention does not require using the same fit for geographic registration.

## The angular observations

The simulated tracker uses a crossed interferometer to measure two independent star fields simultaneously.

* The two heads point in mutually perpendicular directions, both perpendicular to the outward Earth-center-to-spacecraft vector. Each has its own unknown roll. In either right-handed head frame a unit ray (X,Y,Z) has X right, Y up and Z forward. The stop admits rays within 7° of +Z.
* Starting from orthographic coordinates (X,Y), a curved focal trace gives the centroid p = A (X, Y + k X² + m X³)ᵀ in pixels, right and up. Each entry of the real 2 × 2 matrix A differs from the corresponding entry of 34,000 times the identity by at most 4,400. The scalar coefficients satisfy 1.05 ≤ k ≤ 1.95 and −8 ≤ m ≤ 8. The two heads have independent A, k and m. Each head retains its optics across one sky/calibration pair. The optics may change between pairs.
* In each `/workspace/sky_NN.png`, both heads observe the catalog through their respective stops. Some catalog stars are missing. Each head detects at least seven distinct catalog stars. One head also has five uncatalogued events, the other six, all within their respective stops. There are no alignment sources. In `/workspace/cal_NN.png`, **each** head receives all 18 calibration rays from `/workspace/pilot.json`, given as unordered (X,Y) pairs. There are no other events in the calibration exposure.

## Interferometer readout

The two arrays in `/workspace/array.json` list the physical spatial frequency coordinates for the first and second arms, respectively, in **increasing numerical order**. Each arm has 240 receivers at these distinct integer coordinates. The two wiring tables were lost. Let u[i] be the coordinate assigned to receiver i of the first arm, and v[j] that assigned to receiver j of the second. These are independent unknown permutations of the two lists. **The same two permutations apply to all 16 detector pictures.** No permutation or other intermediate calibration is requested in the answer. Use zero-based indices throughout. For receiver pair (i,j) and head h, the complex visibility of its event list P_h is

```
F_h(i,j) = sum over p in P_h of exp(2πi (u[i] p_x + v[j] p_y) / 1080).
```

Each event has unit weight. The two channels mix in the receivers. Receiver i of the first arm has a complex 2 × 2 response L_i, and receiver j of the second has a complex 2 × 2 response R_j. Every singular value lies between 0.65 and 1.30. The matrices are unknown, constant for the entire exposure and independently set for every image, including the calibration frames. The measured block is

```
M(i,j) = L_i diag(F_1(i,j), F_2(i,j)) R_jᴴ
```

where ᴴ means conjugate transpose. There is no external phase reference for either head.

* Each of the 16 detector pictures is a single-channel unsigned 16-bit PNG with 960 columns and 480 rows. The left half stores real parts and the right half imaginary parts. For a,b in {0,1}, the entry M(i,j)[a,b] is at row 2i+a and columns 2j+b and 480+2j+b. The top left is (0,0).
* For each recorded component z, the pixel value is 32768 + round(800 z), using rounding to the nearest integer. There is no clipping or additional noise. The correlator can sample only a subset of receiver pairs. For every omitted pair all eight component pixels are zero. A recorded component never has pixel value zero. The sampling mask is shared within a sky/calibration pair.

## Reference frame

* `/workspace/sky.json` contains the synthetic catalog of 5,000 unit vectors [x, y, z] in a common inertial frame with +z north. Right ascension increases from +x toward +y. The declination of the outward spacecraft direction agrees with the geographic disk-center latitude to within 0.3° in the original telemetry. The two are not interchangeable as exact measurements.
* Define the requested rotation offset as the right ascension of the outward Earth-center-to-spacecraft vector **minus** the east-positive disk-center longitude, wrapped into [0°, 360°). Do not apply a time or precession correction.

## Deliverable

Write a single UTF-8 JSON object to `/workspace/answer.json`. Use each Earth-image stem as a key, exactly once. Each value must have exactly the four fields shown in this fragment, with finite numbers in place of the placeholders.

```text
"view_01": {"lat_deg": <number>, "lon_deg": <number>, "range_km": <number>, "phase_deg": <number>}
```

Latitude is positive north, in [−90, 90]. Longitude is positive east, in [−180, 180]. Range must be positive and is measured in kilometers from Earth's center, not its surface.

Reward is 1 only if **all eight** fixes have a great-circle angular error of at most **0.45°** on a sphere, an absolute range error of at most **0.25%** of the true range and a circular rotation-offset error of at most **0.40°**. Longitude wraps at the date line. Error limits are inclusive. All other cases score 0. Use a regular file of at most 65,536 bytes. Duplicate or extra keys, missing values, strings in numeric fields, booleans and nonstandard JSON constants fail.
