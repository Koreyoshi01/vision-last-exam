# From speckle images to the 56 drive maps

The [forward model](diffuser.py) treats the input irradiance maps as the drive for a thermal array followed by a phase modulator. Coherent probe light reads the temperature pattern. Coherence is required of the probe only. A static diffuser spreads power across the optical array, a Fourier lens transports the field, and a second phase screen represents fixed aberrations. Beam displacements and tilts give a lateral shearing measurement without a separate phase reference.

All terms use dimensionless instrument units. The heat equation is an implicit time step with heat loss, storage, weak quadratic loss and reciprocal conduction. In the forward calculation each pixel update solves its positive quadratic root with neighboring values held fixed. For nonnegative drive and previous temperature the equation is strictly monotone in the local temperature. The update is a contraction in maximum norm since the sum of the neighbor conductances plus ℓ(1−ρ), divided by the diagonal coefficient a+b+Σg+ℓ, is below 0.35. This accounts for the simultaneous update of the buried reservoirs. The code checks the final energy residual. The paired phase orders model two electronic gains on the same stored temperature map. The Fourier sampling is periodic. Detector counts have quantization error only. These are controlled simulation assumptions.

The [feedback equation](bridge.py) is a contraction in the maximum over sites and times of the Euclidean norm of a 16-vector. Both tanh stages have Lipschitz constant at most one. The first four taps have bound one each and the fifth has bound 2.36. Concatenation and the two isometries give an overall Lipschitz bound of 0.19√(4 + 2.36²) < 0.59. The periodic solution is therefore unique. The forward model checks it before rounding.

## Identify the detector feedback

Start with the 19 PNGs. Invert the count compression at bin centers to estimate Y. Before feedback the 16 channels of V have rank at most nine. Each is a linear function of the final three-beam coherency matrix with its temporal mean removed, even during deflections. If X is a 16 × 7 basis of the right nullspace of V, stacking X over the five blocks M_j X gives seven null vectors of the 152 × 96 matrix formed by concatenating Y and the five L blocks at one site.

The fifth block depends on two unknown delay weights. First use [lags.py](../solution/lags.py) to project that block away from the span of Y and the four known tap blocks. Those 80 columns are independent in these data. In the 72 remaining coordinates the projected fifth block Z must have rank at most nine. Start from zero weights and seek a zero of the seven trailing singular components. For V₀ the seven right null directions and U₁ the nine leading left directions, the normal component of a perturbation of the rank-nine matrix is

    (I − U₁ U₁ᵀ) dZ V₀.

The two dZ matrices follow by differentiating tanh and projecting. Solve the two-variable linearized residual problem against −Z V₀ and repeat. Retry high-residual sites from a small two-dimensional grid. Check the separation of the seventh and eighth smallest singular values of the full concatenation across the whole sensor.

The measured null vectors in [taps.py](../solution/taps.py) now supply X as their top block. Divide their lower stack by 0.19 conceptually. At site z it has the form

    B_z = D_{a(z)} E_{b(z)} X_z.

Only seven directions of each unknown product are observed. In [bank.py](../solution/bank.py), associate each site with the column space of B_z. Sites sharing a feed have seven-dimensional subspaces inside the same sixteen-dimensional space in 80 coordinates. Between sites i,j score the squared Frobenius norm of Q_iᵀ Q_j for their orthonormal bases. Group 71 sites with high scores, remove and repeat. This screening is instance-dependent. Check each grouped stack of 71 blocks for rank sixteen. Find the bus direction by testing one representative of each of the 72 linear directions on the grid. Exactly one is bijective on every feed group. A scalar multiple would merely rename the buses.

Let U_a be a basis of the recovered feed span. We know Z_ab = U_aᵀ B_ab, up to the common factor 0.19. There is an unknown orthogonal map R_a so that R_a Z_ab = E_b X_ab, absorbing this common factor into the right side if retained. To find the relative maps, select eight feeds. At every bus concatenate their eight X blocks and compute the right nullspace. The concatenation of R_a Z_ab must annihilate the same nullspace. These are linear equations for the entries of each row of all R_a simultaneously. There are sixteen small singular directions for one such row equation, the common output basis. Use an orthonormal basis for those directions, then solve for each E_b by pseudoinverse. Enforce orthogonality with the polar factor. Alternate orthogonal least squares for all D_a and E_b. The common orthogonal freedom cancels in the products. Verify the block residuals and the predicted per-site rank after applying the estimated feedback.

## Use the time axis to register all amplifiers

The [inverse](../solution/readout.py) uses the 152 corrected observations at each optical site. Write h for the column of three complex beam amplitudes at one site. Every ideal detector power is a real linear form on the Hermitian matrix h hᴴ. There are **nine real coordinates**. Mean subtraction removes a different constant at each site. Each site's 152 × 16 data matrix therefore has rank at most nine. The splitter in this simulation is built with a well-conditioned power response before use. Its design does not depend on the scene.

Let U be an orthonormal basis of the local row space and V the orthogonal complement of a reference row space. An invertible block-diagonal right transformation H into the reference space exists because the detector pairs are independently amplified. Its eight real 2 × 2 blocks obey

    Uᵀ H V = 0.

Find the least singular vector in the 32 allowed entries. In the simulated data one singular value separates from the others at every site. Select the positive-trace sign. The gain bounds guarantee positive trace for the relative transforms, since every diagonal product in the trace numerator exceeds every off-diagonal product in magnitude. Project the aligned data to nine coordinates and whiten over all sites. The remaining spatial uncertainty is one positive scale per site.

## Find the stable subset and the line-transfer geometry

The deflector changes the statistics of the unbalanced output couplers. For a nearly isotropic incoherent ensemble of three beam amplitudes, the expected coherency immediately after the gains is proportional to diag(1.13²,1,0.76²). A deflection rotates that unequal diagonal and generates a spatial harmonic. The [generator](steering.py) selects deflectors with appreciable modulation and a mean distinguishable from the bypass state. Rank the 152 whitened frames by distance of the spatial average to its componentwise median. The nearest 104 frames form the stationary set. Check the gap at the boundary. Subsequent agreement of the shared traces across the array is a separate test.

Subtract the mean of those frames at each site. In [raster.py](../solution/raster.py), associate each site with its nine-dimensional temporal span, represented by the thin Q from a QR decomposition. Sites seeing a common copy of the Fourier field have one centered intensity trace in common. Thus the largest singular value of Q_iᵀ Q_j is one in the ideal model. For speed, screen pairs by squared Frobenius overlap first, inspect leading candidates with an SVD and retest pairs whose endpoints still have fewer than six neighbors. Require six matches per site.

The two independent copy displacements and their difference, with both signs, form a triangular lattice on a periodic 71 × 71 array. This lets us recover positions without estimating the three line delays. Pick a vertex as origin. Choose a neighbor and a common neighbor of the two as the first basis steps. Continue straight through each vertex by taking the opposite neighbor on the surrounding six-cycle. Check closure after 71 steps. To complete a parallelogram from three known vertices, take the second common neighbor of the two sides adjacent to the origin of that cell. Repeating this must visit every site once. Translation and the choice of lattice basis are resolved later.

## Find the displacements and scales

The [carrier recovery](../solution/carriers.py) uses shared power traces. A difference between two copy displacements gives one temporal power trace in common between the two sites. Subtracting the temporal mean preserves this fact. Although the coefficients recovering such a trace vary spatially, the stationary part of the instrument preserves the sum of the three powers after accounting for the fixed gains. This produces spatial correlation peaks. Evaluate the nine-by-nine correlation matrix at every displacement by FFT and take the six largest nonzero lags by leading singular value.

For each candidate, factor the 104 × 9 traces of each site by QR and compare them with the proposed neighbor. The largest singular value of the cross product of the two Q factors must be near one. Its singular vector identifies the shared trace in the orthogonal basis at this site. Across the six lags these directions coincide in pairs up to sign. This labels three power coordinates and identifies the shifts relative to one chosen origin. Check that they span the periodic grid. Undo the QR change of basis to get three local nine-component power forms, each determined only up to scale.

The trace of the three-beam coherency matrix lies in the span of the three power forms at every site. Average the orthogonal projectors onto these spans and find the unique eigenvector with eigenvalue one. Normalize the three forms at each site so that they sum to this fixed vector. This fixes the relative scales locally. The log ratio of norms of two matching temporal traces now gives a difference of the remaining site log scales. Solve the two finite differences jointly by Fourier-domain least squares with the constant mode set to zero. Divide out the recovered scales.

## Restore the removed means

Use all 45 real quadratic monomials in the nine coordinates x of one centered observation. At each site regress these monomials on a constant and the nine linear coordinates. Stack the residuals. A symmetric matrix Q giving a true homogeneous relation on the uncentered data must be a null direction of this regression, since for an unknown offset c at this site

    (x + c)ᵀ Q (x + c) = 0
    xᵀ Q x = −2 (Q c)ᵀ x − cᵀ Q c.

There are nine independent quadrics for a rank-one 3 × 3 Hermitian matrix. Indeed the quadratic monomials on h hᴴ span the products of six degree-two monomials in h with their conjugates, a space of real dimension 36. The difference 45 − 36 is nine. The measured regression has this nullity to numerical accuracy. For each site use the nine linear coefficients from each of the nine relations to solve jointly for c. Restore the means. Use all 152 frames for this operation in their original centering, after dividing out the scales. The changing deflector acts on the three complex amplitudes before the splitter, so every frame still lies on the same rank-one cone after the offsets are restored.

## Invert the active deflections

In [stabilize.py](../solution/stabilize.py), estimate the individual spatial frequencies on the restored lattice by the strongest nonzero Fourier peaks of the 48 active frames. The sign is immaterial. Let x(z) be one restored nine-vector in such a frame. In these coordinates the inverse deflector is a linear B(z) on coherency matrices. Its spatial dependence has only constant, sine and cosine parts. This follows because the phase ramp on one of three amplitudes enters any pairwise product with exponent 0 or ±1. Thus there are at most 243 real coefficients in B.

Use the three power forms found on the stationary subset, written as rows d_j(z). For each measured copy difference between sites z and z′, impose

    d_0(z) B(z) x(z) = d_j(z′) B(z′) x(z′).

There are 10,082 constraints on the coefficients in this frame. The observed design has one isolated small singular direction. Unitary conjugation on Hermitian matrices has real determinant one. In a basis diagonalizing the unitary the action fixes the diagonals and rotates each complex off-diagonal pair. Any fixed coordinate change preserves that determinant. Normalize the estimated map at phase zero with its signed real ninth root to fix the remaining scale and sign. This recovers the stationary basis for all inputs without estimating the two deflector unitaries separately.

## Remove both rotating beam bases

Each mixer acts on a nine-dimensional space of Hermitian coordinates. In the beam basis a ramp acts diagonally on the complexified space, with a stationary three-dimensional diagonal part and six one-dimensional off-diagonal parts. Their frequencies are the six directed differences of the three ramp vectors. Changing basis conjugates this action by a constant matrix.

Take a 2-D Fourier transform of the 9 × 3 array of local power forms. The two successive ramps produce 49 sums. At a sum frequency the coefficient has the form of an outer spectral projector times an inner one, acting on constant power forms. For each nonzero outer frequency the outer projector has rank one. Its seven peaks therefore share a single left direction. Cluster by collinearity of leading left singular vectors to obtain six groups of seven. The remaining seven peaks span the three-dimensional stationary space. Their frequencies give the inner set. Translating this set to each of the other groups identifies all six outer frequencies.

Make a basis B from the stationary space and the six common directions. Form G(z) = B diag(exp(i ω f · z)) B⁻¹, using frequency zero for the first three entries. The conjugate pairs give a real action up to rounding. Apply G to the right of each row observation and G⁻¹ to the left of its power forms to remove the outer variation. Repeat on the seven remaining peaks, now with a single stationary frequency and six individual peaks. The three power forms become independent of position.

Normalize each of the three recovered power coordinates to unit average. They have equal average since they describe translated copies. The remaining common scale is immaterial because the relay calibration determines output gains from known input energy.

## Separate the three complex products

With the means restored, refit the homogeneous relations. Call the recovered power forms D₀,D₁,D₂. The key symmetry is an arbitrary independent phase rotation of each beam. It preserves rank one and all three diagonal powers. Common phase has no effect. The infinitesimal actions L of these rotations obey the **linear** equations

    Dᵢ L = 0,
    xᵀ Q L x = 0    for every homogeneous relation Q and all restored samples.

The second equation follows by differentiation. To solve it, contract each Q against a basis of the 36-dimensional span of x xᵀ. The numerical nullspace in L has dimension two, exhausting the two independent relative phase rotations. Pick a linear combination with separated nonzero imaginary eigenvalues. In the physical coordinates its action on hᵢ conj(hⱼ) is multiplication by the imaginary unit times the difference of two angular rates. The three conjugate pairs of left eigenvectors therefore recover exactly these products up to complex scale and choice of conjugation in the ideal model.

Match each product to the appropriate pair of powers using its squared magnitude, then set its modulus scale by the same equation. Denote the products by U = h₁ conj(h₀), V = h₂ conj(h₀), W = h₂ conj(h₁). Pick their conjugations and relative phase by enforcing U W = V |h₁|². The remaining freedom is joint conjugation and two constant branch phases.

## Integrate the phases on the periodic grid

Index a site by (r,c) in the two recovered displacement directions. In the following equations e₁ and e₂ are unit coordinate steps. The phase of

    U(z) V(z+e₁) conj(U(z+e₂)) conj(V(z))

cancels the field phases. It is a constant 2π k/71 due to the tilts. Estimate k from the mean product and remove exp(2π i k r/71) from both V and W, using i for the imaginary unit. Estimate the remaining constant phases from products of normalized U and V around complete 71-step cycles. The unknown integer tilts sum to multiples of 2π on these odd-length cycles. Remove one 71st root of each cycle phase and correct W accordingly.

The tilt factors left on the horizontal and vertical edges now multiply to unity around each elementary square and both fundamental cycles. They integrate to a single, fixed phase screen. Absorb this into the unknown pupil. Different root choices add a linear phase ramp. For each frame solve for unit site phases p using the U, V and diagonal W edges. For an edge from a to b with measured product z, the equation is p_b = (z / |z|) p_a. Minimize the sum of squared complex residuals weighted by |z| with one site pinned, then normalize. This is a sparse connection Laplacian solve. Average the three aligned power estimates for the field magnitude.

## Register the probe frames

A change of the chosen beam origin translates the Fourier-plane field and hence adds a common linear phase in the input plane. This is absorbed by the unknown diffuser. The two linear calibration gratings shift the Fourier transform of that diffuser by one row or one column. On the recovered lattice, locate the shifts of their squared magnitudes relative to the flat observation by circular correlation. These two steps give a basis change from the lattice to physical row and column coordinates. Multiply the correspondingly shifted grating observations by the conjugate of the flat observation. The phases of these products measure neighboring differences of the pupil phase, up to a constant per direction. Integrate again using cycle products and the same pinned linear solve.

Remove the pupil, inverse-transform and divide out the phase of the flat probe. This leaves a common shift, the possibility of conjugate reflection, and an arbitrary constant phase in each frame. Correlate the quadratic calibration with the known chirp and its conjugate reflection. The quadratic's Hessian has determinant 299, nonzero modulo 71. Distinct shifts differ by nonconstant plane waves and give orthogonal arrays. The reflected conjugate has opposite curvature. The two hypotheses give widely separated peaks. Apply the winning correction to every frame. For each relay frame the two-pixel border of known ones fixes its constant phase.

## Calibrate the coherent fiber relay

In [fibres.py](../solution/fibres.py), group the first 4,488 outputs into 187 bays of 24. Within each bay form a 148 × 24 matrix of powers and subtract the column means. The unknown gains hide four conserved sums of six powers. The four right null directions span the corresponding disjoint inverse-squared gain vectors. In any basis for this space, rows belonging to the same sum are positively proportional. Group the rows, check each cluster size and rescale each sextet to total power six.

The next step must account for intensity-dependent phase shifts. Start by temporarily ignoring them. Without these shifts, for a group with output vector z, a form zᴴ A z is constant whenever A is diagonal in the source basis. Form the 36 complex products conj(z_i) z_j, subtract column means and take the six trailing singular directions as a first approximation to this space. Project trial matrices into this span and take their Hermitian parts. Diagonalize a member with separated eigenvalues to get an initial source basis. Iterate projection of the six basis projectors into the approximate span, recovery of their leading eigenvectors and polar orthogonalization.

In [unwind.py](../solution/unwind.py), the instantaneous powers p are known because both phase changes preserve them. For candidate τ the thermal state is a cyclic filter on p. With f the Fourier multiplier of a one-step delay, the state and its derivative have multipliers

    f (1−τ)/(1−τ f)         and         f (f−1)/(1−τ f)².

Each symmetric matrix with zero row sums has 15 parameters. A basis is (e_i−e_j)(e_i−e_j)ᵀ for i<j. Use these for both J and K. Undo the trial phase shifts, apply the current unitary demixer and demand that every resulting amplitude y have |y|² = 1. The unitary has thirty relevant real perturbations, the off-diagonal skew-Hermitian generators. Its six column phases are unobservable in this fit. This yields a 61-variable Gauss–Newton problem including τ for each sextet. The derivative of |y|²/2 is the real part of conj(y) dy. Use the phase derivatives for J,K,τ and right multiplication for the unitary tangent. Apply the latter update with a Cayley transform to stay unitary. Start at zero phase matrices and τ = 0.43, bound changes in τ and check the residual over all groups. Finish with two unconstrained updates on the unit-modulus residual to reduce gain errors. The first probe gives an initial phase reference for every fiber including the direct output.

Raise the two chirp probes to the 67th power. The integer parts vanish, so the pair of phases identifies each of the 67 lines of constant q. Cluster into lines of 67 sites, estimate the fractional offsets from their mean phases and round the original fringe orders after subtracting those offsets. Search all 67 linear combinations of the first rounded order minus a multiple of the second. Exactly one gives every residue on each line. It cancels the quadratic term and leaves a nonconstant affine function of p. Every other combination is quadratic and repeats values by reflection around its extremum.

Sort each line by this affine coordinate. The fourth probe phase has magnitude below π, so it can be read directly. Its four harmonics along a line have distinct nonzero frequencies up to sign in this instance. The two strongest recover the slopes of r and c and their phases give line intercepts after rounding. Test all four slope sign choices against the full probe including the two mixed harmonics. Verify that one matches and all 4,489 positions occur once.

With positions known, reconstruct both rounded chirps including the fractional offsets, and the predicted fourth probe. Average the four probe phase residuals for a more accurate phase reference per fiber.

## Pair the optical orders and identify the delayed pattern

In [phase_lift.py](../solution/phase_lift.py), for each primary compare every secondary by cyclic correlation. For the 16 heater frames, use a rough prediction of the beat phase from a plate with mean coefficients. The other drives here give enough coherence directly. Select the strongest peak across secondary frames and translations. Verify the pairing is a bijection and compare the smallest winning peak with the largest runner-up. After correcting the shifts let δ_t = arg(Q_t conj(P_t)), the beat w_t modulo 2π.

For the first eight patterns the delayed phase is absent. The quarter order vanishes in

    Z_t = P_t⁴ exp(−i δ_t) = exp(4i [m_t δ_t + Φ(δ_t)]).

Accumulate Z in 16,384 circular bins of δ per frame. Multiply each histogram by the conjugate of the first one. The common ripple cancels in sufficiently narrow bins. An FFT at four times each candidate order difference gives the relative orders. Demodulate by these shifts and the central order 195. Pool the eight frames, sort by δ, unwrap phase, divide by four and regress on a constant, a linear slope and the eighteen harmonics. The slope gives the remaining integer correction.

For the later frames, after removal of the trial ripple and an integer primary order m, the residual Z should be a displaced exp(4i d δ_{t−1}). Search all 114 primary orders and 15 delayed orders by FFT cross-correlation for t = 8,9. The two displacement peaks determine the constant velocity, hence every subsequent displacement. At known displacement use a matrix product of the two banks of complex exponentials and maximize the real coherent sum. Check the margins over competing order pairs. Refine the common ripple by regression on the wrapped phase residuals.

For w = δ + 2π k, the phase of P differs from its prediction at δ by k π/2 modulo 2π. The delayed term has integer order so previous wrap counts do not affect this test. The nearest quarter turn determines k modulo four. The range 0 ≤ w ≤ 1.98(1.02 · 12 + 0.21) < 8π selects one lift. Correct the full phase residual iteratively by dividing by the primary order plus 0.25, updating the delayed terms too. The sum of the ripple derivative bound 1.15√2 · 45 and the largest delayed order 27 is below the smallest primary slope, giving a local contraction. Divide w by 1.98 to obtain v = λ u + η.

## Recover the thermal contacts despite unknown site sensitivities

For a proposed reservoir rate ρ let R denote the corresponding recurrence on a single trace, starting at zero. Set h_q = 1/λ_q. Substituting u_q = h_q(v_q−η_q) into the heat equation gives ordinary local columns v_q, its first difference with zero predecessor, v_q², the neighbor differences, a constant and a first-step indicator. There are at most nine such columns. The additional reservoir terms are combinations of R(v_q), R(v_partner) and ρ^(t+1), because R(1) = 1−ρ^(t+1).

In [contact.py](../solution/contact.py), for each candidate rate project away the nine local columns, the self history and the decaying exponential. Use five orthogonal directions in that complement. For a proposed partner p the remaining term is −ℓ h_p R(v_p)/2. Compare all 4,487 possibilities with the scalar coefficient constrained by the physical bounds, slightly expanded for measurement error. Check separation from all alternatives and exact agreement on reciprocal contacts and rates.

To calibrate the remaining terms, multiply each site's drive equation by h_q. The coefficient on the neighbor difference v_q−v_p can then be written as g_pq h_p h_q, absorbing a term in v_q into its local coefficient. The negative cross-reservoir history has coefficient ℓ h_q h_p/2. Both coefficients are now reciprocal. Eliminate the seven local columns and the drive column by projection. The 8,844 ordinary conductances and 2,244 reservoir coefficients in these scaled units solve a sparse homogeneous system. Fix one scaled edge amplitude and solve for all others by column-scaled least squares. Back-substitute to recover the drive scale and nuisance coefficients at every site. The first-step correction divided by the negative temporal coefficient gives η.

A common scale of temperature is free. Rescaling u and W by a positive factor while dividing a,b,g,ℓ by that factor, c by its square and λ by the same factor leaves the drives and phase measurements invariant. The [final refinement](../solution/balance.py) selects a convenient normalization for h. It fits the original reciprocal heat equation by varying h, hη and the shared conductances. At each iteration solve for a,b,c independently at each site by linear least squares. Project the Jacobian away from these three columns, use a sparse least-squares update and recompute the residual. With the calibrated parameters evaluate the equation through the remaining 56 states without resetting the memory.

## Verification and limits

The [independent readout test](check_readout.py) synthesizes 56 fresh drive maps of independent brightness values distributed uniformly over [0.85,5.94]. It repeats the full camera inversion on two instruments. The inverse receives only the 19 PNGs. The test compares all 251,384 recovered drive values against the inputs. Maximum absolute errors were below 0.000020 and 0.000029 respectively. On the structured science inputs and two alternative simulated fields the same instrument (seed 1464280) gave maximum absolute errors below 0.000022, 0.000026 and 0.000020. Replacing the instrument on the first field (seed 1464291) gave a maximum error below 0.000021.

For the first structured input with instrument 1464280, the nearest 104 spatial averages had distances below 0.194 and the other 48 had distances above 0.427. The lattice search found exactly 15,123 undirected edges with largest canonical correlations above 0.9999999. For each active deflection the smallest eigenvalue of the design Gram matrix was below one thousandth of the second. After the nonlinear fiber fit the maximum unit-amplitude discrepancy was below 0.00070. The minimum accepted shifted-pair correlation exceeded 0.634 while the largest alternative was below 0.062. The corresponding carrier fit bounds were 0.970 and 0.045. The largest absolute order residual was below 0.301 radians against a quarter-turn rounding boundary of π/4. The largest projected contact residual was below 0.000020, with all alternatives above 0.00099. The maximum heater residual after refinement was below 0.000016.

The same test also covers a wider interval [0.4,6.7]. For such inputs the simple spatial mean of the beat field can approach zero and the largest peaks can select one secondary more than once. When this happens, use the calibrated heater pairs. Unwrap their differences around the rough heater prediction and regress the resulting angles against the known heater drives, separately at each site. For phase slope k and predicted phase p at nominal input 3.25, use exp(i p) sinc(3.25 k / π) as the local template multiplier. This is the mean phasor of that linear response under uniform illumination from 0 to twice nominal, with normalized sinc. Repeat the shift search and check one-to-one matching. The wider test now recovers the two display sets with worst errors below 0.000014 and 0.000021. This fallback was developed in response to that stress test. The public field and the two replacement scenes use the initial alignment.

These are numerical checks on this instance and on the stated controls. The shift search still requires measurable coherence in the ordinary or heater-weighted beat field. The thermal scale and several optical coordinate conventions remain free. Their effects cancel before use of the drive maps.
