# Calibrating the image slicers

## Physical model

The [forward model](rack.py) uses discrete steering stops to move strips of the count images. A separate rack senses the unwrapped loads L, whose residues give the settings modulo 67. The same steering position can be approached from two directions on the rotary mechanism. The two coordinates of each mirror describe its tilt. The panel and its drive have independent mechanical responses.

For a frequency vector u in cycles per panel sample, the drive matrix is

    I + Σ_v (1 − cos(2π u·v)) A_v.

Each symmetric A_v is positive definite by strict diagonal dominance, so the drive matrix is positive definite. The backing stiffness K is positive definite because its modal frequencies stay strictly between zero and π. For each unwrapped load solve first for F and then for d at each spatial frequency. This gives a unique equilibrium at fixed parameters. The free vibration test uses separate initial conditions on the same backing with the drive disconnected.

The angular relay at each station applies a vertical shear b followed by a horizontal shear a. The entrance optics add periodic cylindrical deviations, and the microlenses have different centers, widths and nonlinear responses. These are idealized optical and mechanical models with periodic replication, deterministic sampling and detector quantization. The simulation omits photon noise and diffraction at strip boundaries.

## Calibrate the microlenses

[The inverse](../solution/hartmann.py) uses the 12 rack images and the glass test jointly. Select local maxima at least 5.7 pixels from their closest detected neighbor. Each 5 × 5 window has three unknown local parameters, two coordinates and a log peak. Each of the 121 microlens positions has five shared parameters. Initialize coordinates by the window centroids and estimate peak strengths from the integrated brightness. Start with a nominal camera.

Normalize brightness by 12000. For an isolated spot let u be its contribution before the detector response. The predicted value is exp(g) u (1 + α u). Linearize the complete expression in the local and shared parameters. If J and B are the local and shared Jacobians for one spot, eliminate the local correction by projecting off the column space of J. With residual r, the contributions to the reduced normal equations are

    Q = I − J (JᵀJ)⁻¹ Jᵀ
    Bᵀ Q B    and    Bᵀ Q r.

Group windows by the position of their peak within a microlens array. This lets each group update a single block of the global system. Add the three zero-mean constraints on offsets and log gain, solve for the 605 shared corrections, then back-substitute for the local corrections. Suppress blended spots by downweighting windows with large maximum residual, gradually reducing the scale from 3000 to 1.2 detector units. In the public data, 6,771 of 9,109 selected windows finish below 1.5 units. The largest absolute parameter error against the simulator is below 0.00021.

Undo gain and the quadratic detector response at every pixel. Re-detect maxima in these corrected images. Synthesize a wrapped image from all current centers and strengths, using the recovered microlens locations and Gaussian widths. Linearize with respect to horizontal position, vertical position and peak strength on the nine pixels around each maximum, using residuals against the whole simulated image. After ten passes retain small-residual candidates with plausible strengths. Heavily blended spots can be lost.

## Fit the glass

For any proposed glass coefficients, invert the four shears by subtracting their waveforms in reverse order. Two translations should then explain repeated copies of the same source pattern. Histogram the signed pair displacements on the image torus, smooth at a scale of about half a pixel and use the strongest peaks near the two prescribed translation ranges to start the fit. At each iteration, associate a corrected spot translated by the current shift with the nearest corrected neighbor. Linearize these displacements jointly in 16 glass coefficients and four translation components. The chain rule through each inverse shear supplies the Jacobian. Use weighted least squares, reducing the search radius from 1.8 pixels to 0.0004 pixel. On the public image the two translations retain 528 and 531 matches.

## Identify the crossed stations

Correct the rack centers for the glass. The initial calibration uses projections modulo the pitch P = 11. This removes frame wrapping and the known stagger between the two beams. For a single mirror write U,V for its nominal center plus mounting error and g_b = b d_x + d_y. Its coordinates then satisfy

    y = V + g_b + e_y
    x − a y = U + d_x − a V + e_x − a e_y.

The first projection agrees up to translation across stations at fixed b. For each proposed a the second projection agrees at that common a. Histogram each projection with 32,768 bins and take circular cross-correlations between images. Sum three neighboring bins to allow for centroid uncertainty.

The 36 strongest pairs in the first projection form six groups of four images. The images sharing a b setting form a clique. No two images share both b settings, and a family of four pairwise intersecting distinct pairs must have a common element. For each a, the strongest 15 pairs form a group of six. Within each group estimate the projected offsets from correlation peaks. The ±1.75 bounds resolve wraps in pairwise differences, and the zero-mean conditions determine absolute offsets. Refine by median residuals against nearest projected neighbors in the same group. For each image, count matches per spot for its two possible a groups and its two possible b groups. Pair the groups according to the sign of the inner product of the two support differences. Each station can now subtract its own stagger and fitted two-component offset.

## Match mirrors with unknown mounting errors

Two spots from the same mirror at equal b have the same corrected y. The wrapped x difference divided by the difference in a gives g_b, since 4 × 88 is below half the frame width. Their common intercept (x − a g_b, y − g_b) is (U + d_x,V). Match these intercepts between groups with different b. For each group pair the median of |g_b − g_c| estimates |b − c| times a common scale. Rank the 720 label permutations by the inner product of the observed and predicted distances. Every permutation has the same norm. Resolve the reflection b ↦ −b by choosing the sign of d_x that best places U near the nominal mirror grid.

For each candidate pair seek a third spot with different vertical setting c. Its projection x − a y must agree with the line through the pair's intercept at that third angular setting. Recover g_c from y − V. Then

    d_x = (g_b − g_c)/(b − c)
    d_y = g_b − b d_x.

Round (U − 5,V − 5) to the nearest pitch indices to locate the mirror. With the mirror site fixed, jointly estimate its tilt and mounting error by least squares against nearby spots, iterating with a decreasing radius. Select the hypothesis with the largest station support.

## Register the vibration movie

The unsigned amplitudes are obtained by applying sinh to the scaled counts. Frequencies close to π/2 reverse the sign of a mode over two steps, leaving a strong correlation of magnitudes. For each pair of frame tiles, maximize their summed normalized channel correlations over circular translations. The strongest 178 pairs give two paths of length 90 in frames. The anchored first tile fixes the even path. Accumulate spatial shifts along both paths.

Try both orders for the odd path. For each odd time lag compare translated even-to-odd and odd-to-even correlations, allowing both input channels against channel zero. At a shared physical shift, residual drift of the odd path moves the two spatial peaks in opposite directions. Choose the order and lag with the largest combined peak and halve the peak displacement difference modulo each odd spatial dimension to remove the drift. After registration, correlate the squared amplitudes over all three coordinates. The strongest peaks in the allowed column range from output zero against itself and output one against zero recover u and v. The public shifts are (18,3,79) and (14,14,43).

## Recover signed differences

Call the unknown mixer B. The two difference operators commute, imposing a local zero-curl condition on six signed measurements. With B₀ and B₁ denoting its rows,

    (B₁ − B₀) E(p) − B₁ E(p+u) + B₀ E(p+v) = 0.

Flipping all six signs preserves this equation. Try the 32 relative sign patterns at each of three sites. Each joint choice yields three linear equations for the three unknown entries of B. Filter by the public bounds with numerical margin. Score the remaining candidates by the median minimum absolute curl at held-out sites. Refine by alternating sign selection and robust linear fitting.

Use triangles with second-best residual above 0.00075 to link relative signs in a graph. A breadth-first traversal and propagation of edge signs fix 554,514 of the 554,760 signs on the public image up to a common reflection. Complete the weak triangles by minimizing residual subject to their already fixed neighboring signs. Refit B on all sites. The maximum absolute curl is below 0.00042.

Integrate the signed differences by Fourier least squares. Each shift contributes a multiplier exp(2πi f·u) − 1 or its counterpart for v. Only the constant term is unconstrained since the two shifts generate the full grid. Start with zero mean and correct the mean in the subsequent analyzer fit. A common reflection of S can be absorbed by negating the motion and the quadratic coefficient b. It leaves the stiffness unchanged.

## Recover the elastic modes

Initially ignore departures from a unit linear sensor and an ideal analyzer. The analyzer projects onto a sinusoidally varying direction, so the measured Fourier coefficient at p combines motions at p−q and p+q. For a mode at k with real unit polarization (cos φ, sin φ) and complex amplitude A, the two copies are

    X at k+q = A exp(−iφ)/2
    Y at k−q = A exp( iφ)/2.

This relation applies separately to both coefficients of a temporal sinusoid, using centered time. It holds exactly for the ideal analyzer.

1. **Carrier.** Window the complex temporal signal at each spatial frequency with a Hann window, then take a zero-padded temporal FFT. Add powers for both temporal senses. Spatially autocorrelate these power spectra and sum across time frequencies. The largest nonzero peaks are at ±2q, where shared resonances align. Both dimensions are odd, so divide by two modulo the panel dimensions and choose the sign with the prescribed column component. This yields (6,1) in row-column order.
2. **Resonances.** Each observed spatial frequency normally has two tones in each band. Start with the strongest peak and the strongest peak outside its neighborhood. DC has a single tone per band since its contributing frequencies are conjugates. Fit sine and cosine coefficients by complex least squares, then refine the angular frequencies with a real Gauss–Newton step after projecting away the amplitude derivatives. The disjoint bands and minimum spacings allow the fit to start from resolved peaks.
3. **Pairing.** For each physical k, the spectra at k+q and k−q share the component from k. The other two components come from k+2q and k−2q and are separated by at least 0.04 in each band unless k = 0. Match the closest frequencies and average them. At k = 0, exclude components already assigned to ±2q. Take the phase of Σ conj(X) Y over the two temporal coefficients to recover 2φ. The second mode has a perpendicular polarization, so its doubled phase is shifted by π. Average the two corrected unit phasors. The remaining sign is immaterial to K.
4. **Merged copies.** At k = q the second copy is recorded at DC together with its conjugate. The two real coefficients observed there equal 2 Re(X exp(2iφ)). The two quadratures give a real 2 × 2 system for cos(2φ) and sin(2φ). Recover the missing copy and use conjugacy for k = −q.
5. **Analyzer.** Reconstruct both components of motion from the paired modes. For each detector independently, fit its angular error and three polynomial coefficients to the 180 samples. Fix the mean angle error and mean linear coefficient to remove global rotation and scale freedom. Invert the estimated cubic by Newton iteration. Its derivative is bounded below by a − b²/(3c), positive throughout the specified ranges. Add the difference between the ideal and fitted projections of the current motion. This updates the ideal-analyzer estimate used by the frequency fit.

Repeat the reconstruction and analyzer correction for seventeen passes. The root mean square error in the recovered cubic signal is about 0.000028. Form K by summing the two polarization projectors weighted by 2 − 2 cos ω. Applying K to the recovered mirror tilts in the Fourier basis now yields F.

## Determine the actuator settings

At a single output component the unwrapped load has the form y + x θ. Here y is one component of F, x contains the eight directional differences and θ contains the appropriate rows of the four A matrices. The public box for θ gives an interval of possible load integers at each site. Use pivoted QR on the displacement vectors normalized by a power of the number of choices to find eight independent sites with few integer possibilities. For each assignment on those sites, solve the eight equations for θ, reject values too far outside the box and check integrality at other sites. The inverse uses a 0.005 working tolerance. One assignment remains for each component. Refit by least squares against the rounded values at all sites. The largest final deviation from an integer is below 0.00025 on the public data.

Reduce the loads to their centered residues modulo 67. Undo the recovered shifts in reverse order, vertical before horizontal. This recovers the unsliced count maps without requiring any properties of the source trajectories.

## Conditional uniqueness and checks

Run `python -B authoring/check_rack.py` from the task directory. The optical and vibration fits are numerical. [The check](check_rack.py) establishes uniqueness of the discrete settings conditional on those fits under the following allowances.

* Fix the fitted camera, assigned stations, offsets and detected centers. Require at least eight distinct stations within t = 0.00008 pixel per coordinate of the physical model of each mirror. Require one triple consisting of settings (a,b), (a′,b), (a″,c) with b ≠ c and 2/|a−a′| + 2|b|/|b−c| ≤ 1.8. The generated data satisfy these conditions with at least three such triples per mirror. The largest estimated tilt error is below 0.000061.
* Allow a combined Frobenius error of 0.00014 across all modal stiffness matrices, taking the square root of the sum of squared entry errors over the whole array. The measured discrepancy against the simulator is below 0.000090.

The check propagates these allowances without fixing the drive stiffnesses.

1. Enumerate all qualifying triples from the calibrated detections. The first pair must match in y within 2t. Their x separation gives g_b within 2t/|a−a′|. The two intercept errors are bounded by 5t and 3t. The third observation gives g_c within 4t and satisfies the line constraint within 5t + 2 × 3t + 3t = 14t. Search within 15t including wraps.
2. The errors on g_b and g_c share a term. In their difference only the measured y difference remains, so d_x has error at most 2t/|b−c|. The error in d_y is bounded by t (2/|a−a′| + 2|b|/|b−c|). The two inferred mounting errors have allowances of 7t and 3t, far inside the margin for locating the mirror on the nominal grid.
3. Propagate each triple's four allowances through the station matrices and count possible detections. Discard triples with fewer than eight possible stations. Additional coincidences can only loosen these bounds. Of 106,927 triples tested, 106,164 remain. At each mirror take the largest deviation from the fitted tilt plus the corresponding uncertainty among all retained triples. The maximum site bound is below 0.00087.
4. Denote these site bounds by the array b. Convolving b with the elementwise absolute value of the fitted stiffness impulse response and summing over input components bounds the propagated tilt error by 0.00768. By Parseval and Cauchy–Schwarz, a modal perturbation of Frobenius norm η contributes at most η (‖d_fit‖₂ + √2 ‖b‖₂) / √1541 per force component. This contribution is below 0.00157. For force allowance L, each directional difference changes by at most 2L. Each command therefore has error at most ε = L (1 + 8(0.285 + 0.07)), plus numerical padding.
5. Select eight independent anchor rows for each component, now using the propagated tolerance. If their matrix is T, enumerate all candidate integer vectors n on those rows. For θ₀ = T⁻¹(n − y_anchor), the possible discrepancy between an admissible integer and y + x θ₀ is at most ε (1 + ‖x T⁻¹‖₁) at each site. Reject assignments violating the stiffness bounds or giving any interval with no integer. The largest half-width is below 0.417. On the development host, 3,483,648 and 2,857,680 initial assignments reduce to one each. Every output interval then contains a unique integer. Treating the two output components independently relaxes the shared symmetry constraint.

All 3,082 settings agree with the generator. Three further simulated instruments independently calibrate and restore all 157,115 entries of a fresh count array per experiment.
