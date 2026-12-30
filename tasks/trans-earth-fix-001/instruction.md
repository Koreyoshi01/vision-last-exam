# Optical navigation with a folded star detector

A spacecraft's telemetry has been detached from its images. Each of the eight real Earth images `/workspace/view_01.jpg` through `/workspace/view_08.jpg` is paired by index with a simulated dual-head star observation `/workspace/sky_01.png` through `/workspace/sky_08.png`. For each pair, recover the Earth latitude and longitude at disk center, the geocentric range and the rotation offset between the inertial and geographic frames. The pairs are independent and in random order.

## Calibration data

* The camera looks approximately through Earth's center. North is up and east is right at disk center. Use the globe's apparent center, which may differ by several pixels from the center of the frame. The north or south latitude of the view is at most 32°. There is no constraint on longitude.
* The plate scale is fixed. An independent calibration exposure with the same processing gave an apparent Earth radius of 435.0 pixels at a range of 1,453,261 km. This calibration uses the outer visible limb against black space, including atmospheric haze. Its uncertainty is about one pixel. Use an Earth radius of 6,371 km if needed.
* The onboard navigation catalog `/workspace/coast.json` is a shuffled array of [longitude, latitude] pairs in degrees. It contains a sparse worldwide sample of shoreline points, at most one per 1.5° × 1.5° cell. There is no connectivity or indication of which side is land. Neighboring entries in the file are unrelated. The same catalog applies to every shot. Some points belong to small islands or lie behind the limb, in shadow or under clouds. Ice, inland water and scattering can mimic a coast.

## The multiplexed star tracker

* The two tracker heads look in mutually perpendicular directions, both perpendicular to the Earth-center-to-spacecraft vector. Each has its own unknown roll. Their signals are summed on the same array without labeling the head. A single spot does not indicate which field it belongs to. Both heads use the same projection and there are no reflections.
* Both heads use one shared optical train after the beam combiner. For a unit ray (X,Y,Z) in a head's right-handed frame, define q = (X/Z,Y/Z), with X right, Y up and Z forward. Its circular stop has a 7° half-angle. Some stars are missing and transient uncatalogued spots occur. Intensities are unreliable.
* The optical mapping is p = b + A q (1 + k |q|²) in pixels. Here p has axes right and **up**, b is a 2-vector with each component within ±40 pixels, and A is a 2 × 2 matrix whose entries differ from 34,000 times the identity by at most 650 pixels each. The scalar k lies in [−1.8,1.8]. These parameters are constant within a pair of tracker and calibration exposures but can change between pairs.
* The readout sums identically addressed pixels of adjacent 1080 × 1080 tiles, losing the tile indices. Each source thus produces a circular translation of the same point response by (p_x, −p_y) **modulo 1080** in (column, row) coordinates. Parts of a response wrap around the edges. The reference image `/workspace/kernel.png` shows the response for p = (0,0). Its separate lobes have integer centers and Gaussian widths of 1.45 pixels (standard deviation). Exposures record their sum, with source-dependent positive gain, photon and read noise, a background pedestal of 2 counts and 8-bit quantization. This folding is performed after projection.
* `/workspace/cal_01.png` through `/workspace/cal_08.png` are independent collimator exposures associated by index with the sky frames. Each simultaneously illuminates all the tangent points q in `/workspace/pilot.json` and no other sources. The points are unlabeled and have no meaningful order. These frames use the same readout, response and optical parameters as the corresponding star exposure.
* `/workspace/sky.json` contains the synthetic catalog of 5,000 unit vectors [x, y, z] in a common inertial frame with +z north. Right ascension increases from +x toward +y. The declination of the outward spacecraft direction agrees with the geographic disk-center latitude to within 0.3° in the original telemetry. The two are not interchangeable as exact measurements.
* Define the requested rotation offset as the right ascension of the outward Earth-center-to-spacecraft vector **minus** the east-positive disk-center longitude, wrapped into [0°, 360°). Do not apply a time or precession correction.

## Deliverable

Write a single UTF-8 JSON object to `/workspace/answer.json`. Use each Earth-image stem as a key, exactly once. Each value must have exactly the four fields shown in this fragment, with finite numbers in place of the placeholders.

```text
"view_01": {"lat_deg": <number>, "lon_deg": <number>, "range_km": <number>, "phase_deg": <number>}
```

Latitude is positive north, in [−90, 90]. Longitude is positive east, in [−180, 180]. Range must be positive and is measured in kilometers from Earth's center, not its surface.

Reward is 1 only if **all eight** fixes have a great-circle angular error of at most **0.45°** on a sphere, an absolute range error of at most **0.25%** of the true range and a circular rotation-offset error of at most **0.40°**. Longitude wraps at the date line. Error limits are inclusive. All other cases score 0. Use a regular file of at most 65,536 bytes. Duplicate or extra keys, missing values, strings in numeric fields, booleans and nonstandard JSON constants fail.
