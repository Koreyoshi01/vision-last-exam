# Two-axis scan calibration and relative focal-plane twist

## Instrument and observable

[optics.py](optics.py) models a curved transverse scan with a repeatable periodic disturbance, an off-axis relay and a two-path image slicer. It is a synthetic model of centroid locations with negligible integration time. The first pass adds the scan error g(X) to Y. The second adds a quadratic shift λV² along the other axis and routes alternate strips through a displaced path. The plate matrix in the task equals 0.27 times the internal matrix drawn in [bench.py](bench.py). This sets the effective nominal scale to 9,180 pixels per direction cosine. The same parameters act on the calibration and astronomical fields of a given head.

Each recovered event group has an unknown translation and event order, with locations known modulo 1,080 pixels in each coordinate. Calibration and sky groups can reach the solver in different head orders. Their point sets contain no path labels. Even if an observer knew both the ordering and the unfolded detector coordinates of all 18 pilots, a linear combination of detector differences would leave a term in V² as well as the differentiated path shift. As a check, regress the true pilot X on the two unfolded pre-scanner coordinates and a constant, separately for each calibration group in the generated record. The smallest RMS residual across the 16 least-squares fits exceeds 0.0116 in direction-cosine units.

## Invert the circular sweep

The last scanner couples events around an oblique phase coordinate in each head. This is a synthetic electronic timing model. The same delay and trigger settings control both heads and persist from calibration to sky. The comparator uses the deflected transverse phase. Its decisions can reverse the order of adjacent events, so sorting the measured phases does not directly give the order in the delay line.

[The scanner inverse](../solution/equalizer.py) tries both coordinate orders and both signs. The output gives T = (u_out + σ v_out) mod 1080 and V = v_out. Independent unknown offsets of T and V are harmless. A change of sweep origin rotates the index cycle, and an offset of V leaves every beat and trigger test invariant.

### Enumerate the possible input cycles

Each Tᵢ lies inside the open interval between tᵢ and its chosen neighbor. Nonadjacent events cannot overtake one another. When two neighbors point toward one another, their fractions are both at least 0.551, so they always exchange order. In every other case the two move into different intervals and retain their order. Write rᵢ = 1 for an exchange of ranks i and i + 1 and zero otherwise. Consecutive ones are impossible.

With output values sorted by T, the output index of input i is

    pᵢ = i + rᵢ − rᵢ₋₁.

The input and output cycles can be rotated together. Choose the input index origin so that the formula uses the observed output origin. Read the transverse output for input i at index pᵢ modulo n. The trigger for input i uses pᵢ₋₁ and pᵢ₊₁. The next trigger uses pᵢ and pᵢ₊₂. Thus a five-bit word from rᵢ₋₂ through rᵢ₊₂ suffices to check that rᵢ equals the indicator of a positive trigger followed by a negative trigger. Extend all legal four-bit prefixes one bit at a time, rejecting failed tests and requiring the initial and final four-bit states to coincide. This also checks a possible exchange across the cut of the circle.

### Invert both deflections and check the common setting

For each closed path and each allowed delay k, put the measured V in input order. Choose arbitrary real lifts of these values. Solve for the corresponding lifts of v by iteration,

    vᵢ ← Vᵢ − (0.31/w) sin(w (vᵢ₊ₖ − vᵢ)).

The infinity-norm Lipschitz constant is at most 0.62. The iteration has a unique fixed point and changing individual lifts by integer periods changes their solutions by those same periods. For each possible lag, evaluate the delay fractions aᵢ. Let z be the sorted measured sweep phases. Solve the linear system

    (1 − aᵢ) tᵢ + aᵢ t[(i + dᵢ) mod n]
        = z[pᵢ mod n] + 1080 (floor(pᵢ / n) − floor((i + dᵢ) / n)).

The two floor terms correct the two distinct crossings of the indexing cut. After exchanging the rows in each meeting pair, the matrix is strictly diagonally dominant. The diagonal is at least 0.551 on a meeting row and at least 0.539 elsewhere. Every solution must have positive successive gaps including t₀ + 1080 − tₙ₋₁. Allow 0.0001 pixel numerical slack for this test. Return (t − σv, v) in the original coordinate order.

Individual groups can have many feasible settings. For example, for the noiseless eighth calibration observation the two heads separately admit 39 and 14 settings. Intersect all four sets of feasible settings for the frame pair, without assuming any head order. Each of the eight observations gives exactly one shared setting and a single admissible path for each group under that setting. All subsequent calculations use the reconstructed pre-scanner coordinates.

## Calibration from the pilot groups

Let F = 9,180 and let f and d denote the first and second rows of (A/F)⁻¹. Write r = Δp/F for an unfolded displacement from a chosen anchor. Let T = X + 0.028 s(V) include the path shift, and write V₀ for the transverse coordinate of the anchor. The two-stage shear gives

    ΔV = d · r
    ΔT = (f − 2 λ V₀ d) · r − λ (d · r)².

The second equation is linear in five **coefficients**, once a correspondence, a relative lift and two path labels are specified. Use a row of the form

    h(r) = (r₁, r₂, −r₁², −2 r₁ r₂, −r₂²).

The corresponding coefficient vector w contains the two components of f − 2 λ V₀ d followed by a = λd₁², b = λd₁d₂ and c = λd₂². Since d₂ is positive,

    √λ ΔV = (b / √c) r₁ + √c r₂.

This yields an independent test of the scan waveform without knowing the camera translation.

### Discrete associations and period counts

[tracker.py](../solution/tracker.py) chooses six calibration rays using the public pilot geometry. The score favors a well-conditioned quadratic interpolation matrix and a small number of possible lifts. It then chooses an anchor among those six. These choices depend only on the pilot file and the public parameter intervals.

For a pilot (X,Y), set v = Y + 1.5 X² and u = X + 1.525 v². Before adding the discrete shift, the errors of the nominal coordinates have upper bounds

    Dv = 0.45 X² + 8 |X|³ + 4 × 0.00138
    Du = 0.425 v² + 1.95 Dv (2 |v| + Dv).

For an edge, add the two endpoint bounds componentwise to form D. Include the proposed path difference in the nominal edge e. Its measured displacement must lie in a box centered at F e with half-widths F D + 1,188 (‖e‖₁ + ‖D‖₁) plus a numerical margin. These half-widths are checked to be below half a period for the chosen anchor. Thus each observation and proposed route gives at most one lift for an individual pilot.

The solver tries all observed anchors, both anchor routes and all feasible distinct observed partners and routes for the remaining five interpolation rays. For each tuple it solves M w = t, where M has the five h rows and t the proposed differences in T. All other pilot rays must also have matches, with each measured spot used exactly once. The finite check retains a single association, lift and route assignment for each of the 16 groups.

### Error bounds for this finite check

Assume that, after undoing the scanner and up to a common translation and wrapping, the recovered pilot coordinates are within 0.00001 pixel per component of their model. The independent author-side [array check](check_arrays.py) compares the recovered scanner outputs with all generated points after fitting translations and permutations. The assumption is specific to this stage. It is checked separately from the residual on detector counts.

* The normalized inverse plate has operator norm at most 9,180 / (9,180 − 2 × 1,188). Its diagonal entries are between 0.87 and 1.18 and its off-diagonal entries have absolute value below 0.175, by the two-dimensional inverse formula. On the admitted disk |V| < 0.168. For example, if R = sin 7°, the bound |Y| ≤ R − X²/(2R) absorbs the polynomial terms because 1.95 + 8 R < 1/(2R). The harmonics add at most 0.00552. These intervals give the conservative component bounds on w used in the code.
* The normalized error in an edge has Euclidean norm at most 2√2 × 0.00001 / F. The gradient of the ΔT equation with respect to the displacement is f − 2 λ V d. The resulting scalar error including the quadratic remainder is below η = 10⁻⁸. The solver enlarges each fitted coefficient by η times the absolute row sum of M⁻¹. Each extra pilot row h must fit within η (1 + ‖h M⁻¹‖₁). These tests allow different levels of amplification for different tuples. They are evaluated in floating point.
* Fit all lifted rows with a free intercept, using the same absolute row-sum rule on the pseudoinverse to obtain uncertainties db and dc. The first-order derivatives of b r₁/√c + √c r₂ throughout the resulting interval are bounded by 1.13 |r₁| and 0.32 |r₁| + 0.57 |r₂|, respectively. Add 10⁻⁸ for coordinate error. The Euclidean norm of these component bounds limits the residual norm of the correct least-squares waveform fit.

### Scan spectrum

For each of the 1,001 four-order subsets, fit the recovered scaled displacements using columns Y, X², X³, 1 and four pairs of sine and cosine columns at the proposed frequencies. The column for Y has coefficient √λ. Divide the other nonconstant coefficients by it to get k, m and both quadratures of each harmonic. Exactly one subset meets the propagated bound in each of the 16 groups. The largest computed bound is below 1.4 × 10⁻⁶ and the smallest competing maximum-coordinate residual exceeds 2.28 × 10⁻⁴ in these scaled transverse units.

Initialize A and a translation by least squares, then jointly refit all optical parameters and the translation with the stated forward model. The maximum absolute calibration coordinate residual is below 0.000001 pixel.

## Reconstruct the direction catalog

[The sky survey](survey_optics.py) models a source-resolving interferometer selecting one narrow spectral line. The common optical frequency changes all effective baselines. Small linear strain changes their lengths and directions in the inertial frame. The model omits rotation of the frame, quantum noise and finite bandwidth. It uses much finer contrast resolution than ordinary detectors. Neither the six measurement delays nor the order of the scans is given.

### Identify closures and associate the readings

[The solver](../solution/survey.py) applies inverse cosine in cycles to each record and keeps both signs. A pair of base scans i,j has an associated long baseline k with Bₖ = Bᵢ + Bⱼ. The common linear map T preserves this relation, so one choice of signs for each star obeys

    qₖ − qᵢ − qⱼ ≡ dₖ − dᵢ − dⱼ   (mod 1).

The right side is unknown but common to all 5,000 stars. Form six even circular histograms of length 2²³. For each of the 20 unordered scan triples, the inverse Fourier transform of the product of the three real spectra estimates the histogram of all signed triple differences. Rank the positive-half peaks by standard deviations above their respective means. On these data the top three exceed 8.86, while the fourth is below 5.58. These empirical scores use correlated bins. The three scans appearing twice in the winning triples are candidate base scans. Each pair determines a distinct remaining scan.

[The finer search](../solution/survey.cpp) rescans all pairs of signed base readings and looks up neighboring bins of the long baseline within 3 × 10⁻⁷ cycle of the peak. Refine the bias using the median near the densest 10⁻¹¹-cycle bin. Keep triples within 5 × 10⁻¹¹ of that estimate. The smallest sine magnitude across the readings exceeds 0.000263. A contrast error of ±5 × 10⁻¹⁵ at this point contributes less than 3.1 × 10⁻¹² cycle through the inverse cosine.

The three lists have 5,107, 5,111 and 5,086 triples. Each also admits the simultaneous negation of its readings and closure bias. Join by requiring the identical signed reading for every shared scan. Of eight sign choices, two give loops, each with 5,000 stars. One set is the global sign reversal of the other.

### Register a wrapped ellipsoid

Let B have rows B₀, B₁, B₂, and let u be a triple of signed base phases. For a valid assignment,

    u + m = d + B T s,   m ∈ ℤ³,   ‖s‖ = 1,

with unknown three-vector d and symmetric positive-definite T. There are six possible orders of the base scans. For each order histogram the signed triples on a periodic 72³ grid. Correlate that histogram with the image of unit sphere area under s ↦ f B s modulo one. At integer frequency k, the normalized area transform is

    ∫ exp(−2πi f kᵀB s) dΩ/(4π) = sinc(2 f ‖Bᵀk‖),

where sinc(x) = sin(πx)/(πx). To see this, rotate the integration axis to Bᵀk and average over the cosine of polar angle, uniform on [−1,1]. Thus one inverse transform evaluates all candidate translations d for a trial f. This initial test neglects the small strain. Zero the constant Fourier term and weight by f to compensate the envelope. Use 115 trial frequencies from 0.96 to 1.04. The best order scores 0.000589 against 0.000398 for the runner-up. Choose the sign with d₀ positive. These are numerical proposals, tested against the individual readings below.

### Fit the common strain and delays

Denote the winning coarse values by d′ and f′. Enumerate the points y = B⁻¹(u+m−d′) satisfying |‖y‖²−f′²| ≤ 0.008 by intersecting each integer column with the region between the two quadratic surfaces. The initial set contains 1,071,469 candidates. For a valid lift y lies on a common ellipsoid, with equation

    r(y) = yᵀ H y − vᵀ y − f′² = 0.

Fixing the constant term removes the unknown overall scale. The remaining nine coefficients enter linearly. Start at H = I, v = 0. Maximize the sum of exp(−r²/(2σ²)), reducing σ from 0.002 to 10⁻¹⁰. At each scale remove points beyond 4.5σ and take up to four damped Newton steps. The derivatives of the negative kernel with respect to r are proportional to w r and w (1 − r²/σ²), where w is the kernel. Shift the Hessian spectrum as needed to keep the system positive definite. The final 5,000 points support a rank-nine ordinary least squares fit. Complete the square with c = H⁻¹v/2 to obtain

    d = d′ + B c,   T = √(f′² + cᵀ H c) H⁻¹ᐟ².

The positive square root fixes the orientation because T is symmetric positive definite. Check the frequency and eigenvalue limits. Enumerate the integer lifts afresh using the fitted metric and a squared-norm tolerance of 10⁻¹¹, solving the quadratic in the third coordinate for each pair of the first two integers. Exactly 5,000 triples have a unique lift, and all other triples have none. Every reading of each scan is used once. The maximum phase residual across all six lists after fitting a constant delay per scan is below 1.2 × 10⁻¹² cycle.

These checks establish discrete consistency conditional on calibration. The continuous search is numerical. [The independent comparison](check_survey.py) reconstructs the catalog before loading the generator realization. It matches every direction bijectively, with maximum chord error below 8.5 × 10⁻¹⁴. Two additional sets of delays, scan orders, frequencies and strains give maximum errors below 2.9 × 10⁻¹³.

## Remove the final sky scan

In the simulation, a field pickoff diffracts light from a single detected star into a small line of equal-weight orders. The physical motivation is the approximately linear displacement of low orders at a focal plane for a uniform grating in the paraxial regime. The idealized hardware sets the order powers equal and uses a pair of periodic deflectors after the pickoff. No copy has a label or a different intensity. The 88 additional events across all 16 fields come from this instrument stage. It is bypassed on the calibration exposures.

[The readout solver](../solution/diffract.py) uses the train as an internal calibration. Write Xⱼ,Yⱼ for deflected coordinates before the oblique relay along its consecutive orders, starting with the primary j = 0. An arbitrary detector translation affects the phases and intercepts but preserves the following functional form with L = 2π/1080.

    Xⱼ = x₀ + aj + c sin(ωj + θ),    ω = L h b
    Yⱼ = y₀ + bj + e sin(L r Xⱼ + ψ) + f sin(L t Xⱼ + χ).

### Recover the oblique fringe basis

The last relay models two periodic phase readouts. An integer linear combination of phases is well-defined even when the detector supplies no absolute fringe number. The factor of two in the vertical component models a second-order response. It makes the two-dimensional observation genuinely many-to-one.

Write the observed pixel coordinates as (u,v), each modulo 1,080. For any candidate inverse basis,

    X = P u + Q v     (mod 1080)
    Y = (R u + S v)/2 (mod 540).

These equations follow by expanding the relay law with PS − QR = 1. Conversely the two lifts of Y modulo 1,080 give exactly the same detector reading. Unknown translations contribute only constant offsets to X and Y. These are absorbed into the free intercepts and scan phases.

1. Try each primitive integer pair (P,Q) within the stated bounds on the smaller of the two groups. A nonprimitive row cannot belong to a determinant-one matrix. Since the adjacent horizontal increments are between 51 − 250 and 112 + 250, the proposed order fixes their lifts by nearest wrapping. Set Dⱼ = Xⱼ₊₁ − Xⱼ and Cⱼ = Dⱼ₊₁ − Dⱼ. The sinusoidal sequence gives Cⱼ₊₂ + Cⱼ = ρ Cⱼ₊₁, where ρ = 2 cos ω. [The proposal search](../solution/diffract.cpp) tries ordered quintuples and uses the first three second differences to estimate ρ. The formula a = (D₀ + D₂ − ρ D₁)/(2 − ρ) screens direction and spacing. The centered first differences are themselves sinusoidal with amplitude √(2 − ρ) c. Their first two values constrain c. The next recurrence predicts the sixth spot in the horizontal coordinate.
2. Try all R in range. The determinant determines S = (1 + QR)/P, which must be integral and in range. Impose the measured vertical increments modulo 540 with their physical bounds 55 − 4 × 74 = −241 and 111 + 4 × 74 = 407. There are at most two candidates for each of the five increments. Enumerate every combination. The corresponding five-step net increment must lie in [−21,851].
3. Given six lifted points, enumerate all 120 unordered pairs r,t. The vertical equation is linear in the intercept, b and four sine and cosine coefficients. Test the fitted amplitudes and b. Check ρ against 2 cos(L h b) for each permitted odd h. Fit the horizontal sinusoid with that h, then refine all ten continuous parameters by joint least squares in both coordinates.
4. Undo the vertical deflection by subtracting its fitted waveform at each observed X. The result is a transverse coordinate y modulo 540. Keep both y and y + 540. As h is odd, these two choices lead to **opposite** horizontal corrections, so each event now has two candidate positions on the 1,080 by 1,080 torus. Look for a preceding and a following diffraction order, testing both positions. If the train admits a predecessor, the six-point match starts too late. Keep the primary and remove only its copies.
5. A candidate (P,Q) must solve both groups, with one train containing five copies and the other six. The individual second rows are allowed to differ. Each of the eight frame pairs has one accepted joint fit.

The simulated instrument selects well-conditioned settings for the six-point scan. The first six orders have horizontal second differences of magnitude above 25 pixels, 0.21 < |ρ| < 1.57, and smallest singular value of the vertical design matrix above 0.22 (columns 1, j and the four quadratures). The search uses a 0.006 pixel horizontal proposal threshold and tests the final joint fit on the lifted points. The initial screens accelerate reconstruction on this instance. They give numerical evidence for the readout fit without proving uniqueness over all continuous parameters.

## Recovering the sky frame

After applying A⁻¹ to the detector differences and the period vectors, the two unknowns for an anchor are its absolute X₀ and V₀. A candidate edge has measured components (ΔU, ΔV) and one of three possible path differences Δs. Then

    ΔX = ΔU − 0.028 Δs − λ (ΔV)² − 2 λ V₀ ΔV
    ΔY = ΔV − g(X₀ + ΔX) + g(X₀).

Neither difference can be computed directly from the relative positions. The first is affine in V₀. The determinant of two edges expressed in (ΔX, ΔV) is independent of V₀, since subtracting a multiple of the second coordinate from the first leaves it unchanged.

[match.cpp](../solution/match.cpp) uses that structure to search the sky catalog.

1. Generate local, well-conditioned catalog triples. In an orthonormal basis of the triangle plane and its normal, the two edges have coordinates (l, 0, 0) and (t, h, 0). Give the normal the sign that places the anchor star at (u, v, w) with w positive. The three chord lengths determine l, t, h, u, v and w. The scalar triple product of the catalog stars supplies the orientation sign.
2. For each observed triple, choose one alias per event. The two choices for a single event may never occupy different vertices. Form lifted differences of these points and propose path differences in {−1, 0, 1}. Within a two-strip period the route pattern can change only at a crossing by one of the three points. Test the intervening intervals and retain the compatible ones. Screen by projected area using the determinant above. Allow for tilt, polynomial curvature and the four harmonics.
3. For the two lifted edges, let the first-coordinate increments be d₁(V₀) and d₂(V₀). The camera X axis in the triangle basis has components α = d₁/l, β = (d₂ − αt)/h and γ with α² + β² + γ² = 1. Thus (α, β) follows a line as V₀ varies. The possible three-dimensional axes form a circle where the corresponding vertical plane intersects the unit sphere. On that circle, X₀ = uα + vβ + wγ. The field stop bounds |γ| by (sin 7° + hypot(u, v))/w.
4. Split the circle into arcs using the signs of the normal component and of the in-plane displacement from the nearest point on the line. Prune by the strip intervals, field stop and the near-perpendicularity of the two projected camera axes. Sample by arc length to avoid the singular derivative of γ as a function of V₀ at turning points. The initial screen uses a table for g. Refine X₀ and V₀ using the exact harmonic derivatives and the three spherical chord equations. Recheck both path differences at the refined coordinates.
5. Fit a proper rotation to each candidate and project all nearby catalog stars through the calibrated model. For each possible pairing of an event and a catalog source, minimize the squared reprojection distance over both aliases. Use this cost for minimum-cost one-to-one assignment between all remaining events and a subset of visible stars. Refine the rotation on the associated stars while centering the residuals to remove the free translation. Check the aperture and the perpendicularity of the two head axes. Both optical assignments are tried, testing the larger group first. The second head must observe stars near the great circle normal to the first recovered boresight.

The star search uses numerical proposals with increasing chord cutoffs and stops at the first successful search scale. The solver requires a single fitted rotation per head at that stage. It matched 258 catalog detections in the 16 public fields. In a separate experiment, translated, permuted event groups with independent uniform coordinate perturbations up to 0.000001 pixel were reconstructed for the published poses and a 37.5° attitude change. All 16 relative twist errors were below 0.0001°. The discrete pilot check above is conditional on coordinate accuracy. The sky search supplies a reproducible numerical solution and independent consistency checks. It does not prove global uniqueness over all continuous camera poses.

## Read out the angle

Order the heads so the cross product of the boresights lies in the hemisphere of the measured Earth latitude. Normalize that cross product to obtain n. This fixes the direction in which the focal frames are compared. The two X axes lie in different planes. Transport X_B to the first focal plane along the short great-circle arc between the perpendicular boresights. This is the rotation by −π/2 about n. It takes Z_B to Z_A, preserves handedness and leaves n fixed.

For each head let β_h be the angle of n from X_h toward Y_h. In the transported frame n is still β_B from the transported X_B. In the A frame n is β_A from X_A. Thus the requested rotation from X_A to the transported X_B is β_A − β_B modulo 360°. This subtraction requires both independent rolls. Even perfect knowledge of n, both boresights and the entire first frame would leave the second head free to turn through any angle about its boresight. [The transfer check](transfer.py) rotates the first head through 37.5°, which reduces every twist by 37.5°, and separately changes relay hardware while leaving the twist fixed.
