# Optical navigation with a folded star detector

A spacecraft's telemetry has been detached from its images. Each of the eight Earth image readouts `/workspace/view_01.jpg` through `/workspace/view_08.jpg` is paired by index with a simulated dual-head star observation `/workspace/sky_01.png` through `/workspace/sky_08.png`. For each pair, recover the Earth latitude and longitude at disk center, the geocentric range and the relative twist of the two star camera frames. The eight views are in random order. The same two photonic relays serve the full mission. Lamp and polarimeter pictures document the responses of the relays and two beam shapers.

## Earth image guide

The eight 1080 × 1080 Earth pictures are real observations passed through the same simulated image guide. Each of 135 × 135 square input tiles carries one 8 × 8 pixel patch, with row and column indices starting at zero. Output tile p receives input tile s(p) through an unknown bijection. The orientation within every tile is preserved. The three alignment tiles (0,0), (1,0) and (0,1) stay in place. The guide rearranges complete patches with no change to decoded RGB samples. The Earth geometry and range convention below refer to the **input** pictures.

Two calibration readouts in `/workspace/earth_0.png` and `/workspace/earth_1.png` measure light delivered by the same guides. A field of five coherent plane waves illuminates the input face. For flash j the power at output p is

    I_j(p) = |Σ_{a=1}^5 w_{ja} exp(2πⅈ q_a · s(p) / 135)|².

Here ⅈ is the imaginary unit. The five unknown integer frequency pairs q_a stay fixed and have 20 distinct nonzero ordered differences modulo 135. There are 41 different flashes with unknown complex amplitudes w_{ja}, each of modulus in [0.7,1.15]. Flash 0 is dark, I₀ = 0.

Each readout uses 42 ticks t = 0,…,41. Tick 0 is dark and ticks 1 through 41 use all the nonzero flashes once each, in an unknown order j(t) for that readout. Pulse energy can vary by an unknown factor G_t in [0.7,1.25], common to the face for that tick. Readout 0 mixes disjoint horizontal triplets of output tiles starting at columns 0,3,…,132 in every row. Readout 1 mixes vertical triplets starting at rows 0,3,…,132 in every column. For each triplet, in order of increasing coordinate, the signal vector is

    V_t = B + 650 A (G_t I_{j(t)} − 5 𝟙).

A is a real 3 × 3 amplifier matrix with singular values in [0.8,1.1], B an offset vector with entries in [−7000,7000] and 𝟙 the three-vector of ones. Each triplet has its own fixed unknown A and B. For each output tile separately the periodic charge response z satisfies

    V_t = z_t + f (z_t − z_{t−1}) + g (z_t − z_{t−4}) + k z_t² / 65536.

Indices wrap modulo 42. Charge lies in [−32768,32767]. Each tile has fixed unknown f ∈ {0.095,0.345}, g ∈ {0.065,0.225} and k ∈ {−0.35,0,0.35} for that readout.

Each PNG is a 7-row by 6-column mosaic of 135 × 135 panels in row-major order, single-channel 16-bit. Panel values are round(32768 + z_t) with no clipping. Within each panel each pixel corresponds to the same output tile. Every aligned 15 × 15 bank of tiles uses its own unknown permutation of all 42 ticks across the panels. The upper-left bank in each PNG uses chronological order. These storage permutations act after charge transfer.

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
* A curved scan, a second off-axis relay and an interleaved image slicer form the intermediate centroid p = A (U, V)ᵀ in pixels, right and up. Their order matters. For each admitted direction, in dimensionless direction-cosine coordinates, use

  g(X) = k X² + m X³ + Σ_{n in H} b_n sin(2πn X / 0.118 + φ_n)

  V = Y + g(X)

  U = X + λ V² + 0.028 s(V), where s(V) is the remainder in {0, 1} of floor(V / 0.0105) on division by 2.

  The strip number is signed before taking the remainder. The slicer diverts alternating strips into two optical paths with a fixed separation. The detector sums their events without recording the path labels. Each entry of the real 2 × 2 matrix A differs from the corresponding entry of 9,180 times the identity by at most 1,188. The scalar coefficients satisfy 1.05 ≤ k ≤ 1.95, −8 ≤ m ≤ 8 and 1.10 ≤ λ ≤ 1.95. H is an unknown four-element subset of the integers from 7 through 20 inclusive. Each b_n is in [0.00078, 0.00138] and each φ_n is an unknown phase in radians. All these parameters are fixed across a single sky/calibration pair for one head. They can differ across heads and between pairs.

### Sky survey

The fixed catalog contains 5,000 distinct unit vectors s in one inertial frame with +z north. The six rows of `/workspace/sky.json` are normalized fringe contrasts from a separate, monochromatic survey. Each row comes from a different baseline. Both the order of the six rows and the order of the stars within each row are unknown. Each star occurs once in every row, independently shuffled.

Nominal baseline vectors in units of a reference wavelength are

    B₀ = (8.81, 2.27, −3.10)
    B₁ = (−2.24, 9.21, 2.57)
    B₂ = (2.63, −2.76, 10.93)
    B₃ = B₀ + B₁,   B₄ = B₁ + B₂,   B₅ = B₂ + B₀.

During the survey, optical frequency and a uniform mechanical strain change the effective baselines. The contrast for baseline i and star s is

    cos(2π ((T Bᵢ) · s + dᵢ)),   T = f I + E,

rounded to 14 places after the decimal point. The same unknown f ∈ [0.96, 1.04] and unknown real symmetric 3 × 3 matrix E apply throughout the survey. E has trace zero and every eigenvalue is in [−0.001, 0.001]. The six path biases dᵢ are unknown constants in cycles, one per baseline. The bias of B₀ satisfies 0 < d₀ < 0.5. The other biases are unrestricted modulo one.

### Sky readout

Each head detects at least seven distinct catalog stars in each sky observation. Other stars can be missing. In each head a pickoff in the intermediate image plane sends one of the detected stars through a grating. In addition to its primary centroid p, this gives copies at p + j (a,b)ᵀ for integer orders j = 1 through J. One head has J = 5 and the other has J = 6. These orders are added after the field stop and slicer. All detections have equal weight and none have order labels. There are no other sky events.

Every primary and copy at (x,y) in that plane goes through two scan deflections. With w = 2π/1080, the deflected point (x′,y′) is

    x′ = x + c sin(w h y + α)
    y′ = y + e sin(w r x′ + β) + f sin(w t x′ + γ).

Here a ∈ [51,112], b ∈ [55,111], c ∈ [65,125] and e,f ∈ [31,74], in pixels. The three distinct orders h,r,t are integers in [3,18] with h odd. Phases are unrestricted. The grating and both scan settings are unknown, constant across a head's sky exposure, and can vary between heads and exposures.

### Oblique fringe relay

The relay combines the fundamental horizontal fringe with the second order of the vertical fringe. Its two outputs have integer spatial frequencies on a common grid. For each sky exposure, let P,Q,R,S be integer coefficients satisfying

    1 ≤ P ≤ 12,   |Q| ≤ 12,   |R|, |S| ≤ 18,   P S − Q R = 1.

P and Q are common to both heads in this frame. R and S can differ between heads. All four are unknown and may change between frames. The position sent to the circular phase scanner is

    (S x′ − 2Q y′, −R x′ + 2P y′).

In `/workspace/cal_NN.png` each head receives all 18 calibration rays from `/workspace/pilot.json`, given as unordered (X,Y) pairs. There are no other calibration events. The grating, final two scan deflections and oblique fringe relay are disabled for calibration, so p itself enters the circular phase scanner. The curved scan, off-axis relay and slicer act on both sky and calibration rays.

### Circular phase scanner

Both calibration and sky events pass through one further scanner before entering the interferometer. The scanner acts separately on the events in each head. The four groups in a paired calibration and sky observation share one unknown setting. It can change between pairs.

The setting selects an order for the two input coordinates, either (x,y) or (y,x), a sign σ ∈ {−1,+1}, a nonzero integer delay k in [−5,5], and an integer lag l in [1,8]. Write (u,v) for the coordinates in the selected order. The sweep phase in pixels is t = (u + σv) mod 1080. Number the events in increasing t, starting at 0. There are no ties. All event indices in the scanner equations are cyclic within this group. For a group of size n, extend t by tᵢ₊ₙ = tᵢ + 1080 so that each interval between consecutive events is positive.

A delayed transverse beat controls two deflections. With w = 2π/1080, set

    Dᵢ = w (vᵢ₊ₖ − vᵢ)
    Vᵢ = vᵢ + (0.31 / w) sin Dᵢ.

The sweep deflection points toward one of the two neighboring events. Set dᵢ to +1 if cos(w (Vᵢ₊₁ − Vᵢ₋₁)) > 0 and to −1 otherwise. An event and the neighbor it points toward use the high gain when they point toward each other. In formulas,

    bᵢ = 0.709 if d[i + dᵢ] = −dᵢ, and 0.303 otherwise
    aᵢ = bᵢ + 0.158 cos(Dᵢ + Dᵢ₊ₗ)
    Tᵢ = tᵢ + aᵢ (t[i + dᵢ] − tᵢ).

All quantities on the right use the same input ordering throughout the sweep. In the selected coordinate order the final position is (Tᵢ − σVᵢ, Vᵢ). Undo the coordinate exchange, if any, before applying the interferometer model. The scanner retains no timing or order labels.

## Interferometer readout

The two arrays in `/workspace/array.json` give the spatial frequency vectors u and v of the two arms. Each lists 240 distinct integer pairs in tap order. Use zero-based indices throughout. The symbol ⅈ denotes the imaginary unit.

Each arm feeds 80 six-mode couplers, one for each consecutive triplet of taps. In a given exposure concatenate the events from the two heads in a common order for both arms. For arm w (u or v), coupler g and event p from head h ∈ {0,1}, the six-component input column has entries

    e[3h + t] = exp(2πⅈ w[3g + t] · p / 1080),    t = 0,1,2.

Its other three entries are zero. Multiply each column by the same unknown complex 6 × 6 matrix for that arm and coupler. Its singular values lie in [0.77, 1.17]. Stack the 80 output matrices vertically in coupler order to form X for u and Y for v, each with 480 rows. The crossed-arm correlation is

    C = X Yᵀ.

Here ᵀ is ordinary transpose and ᴴ denotes conjugate transpose. The second arm's phase convention already includes the reversal in the correlator. This models incoherent addition of unit-weight events. There is no external phase reference for either head.

Each receiver pair (i,j), 0 ≤ i,j < 240, contributes the 2 × 2 block C(i,j) on rows 2i, 2i+1 and columns 2j, 2j+1. Each correlator tile processes 12 × 12 receiver pairs with tile indices r = floor(i/12), s = floor(j/12). The tile electronics mix the four complex correlations with in-phase and quadrature imbalance. Let vec write a 2 × 2 block as a four-entry column in row-major order. The output is

    vec(M(i,j)) = L[r,s] vec(C(i,j)) + 0.125 R[r,s] conj(vec(C(i,j))).

Here conj acts entrywise. L and R are unknown complex 4 × 4 matrices shared within that tile only. L has all singular values in [0.68, 1.12], and R is unitary. The coupler and tile matrices are constant during one exposure and reset independently for every image, including the calibration frames.

## Detector relay

The component planes M_ab use a,b in {0,1} as local indices within each 2 × 2 block, with i and j indexing the two spatial axes. About 63% of the blocks are sampled. The other M(i,j) are zero. This unknown mask is shared within each sky/calibration pair.

Two unknown nonsingular complex 240 × 240 matrices H₀ and H₁ mix spatial modes in arms 0 and 1 respectively. Each has unit row norms and is constant across all sky, calibration and lamp pictures. After the relays, two unknown beam shapers W₀, W₁ act on the respective arms, as specified below. The detector receives four planes

```
T_ab = (W₀ H₀) M_ab (W₁ H₁)ᴴ.
```

Each sky or pilot detector first quantizes a 480-row by 960-column array of signed counts Q. Row 2r+a gives round(1050 Re T_ab[r,s]) in column 2s+b and round(1050 Im T_ab[r,s]) in column 480+2s+b. A masked receiver pair is zeroed **before** spatial mixing.

### Balanced readout

The detector uses correlated subtraction followed by a three-axis bank of balanced channels. A finite-precision rotation is implemented with three successive rounded transfers. All settings below are unknown, fixed across the sixteen sky and pilot images and their single electronics calibration image. The lamp and microscope images use separate digitizers.

For each row of Q take the first count unchanged, then each count minus its immediate predecessor in Q, continuing across the real/imaginary boundary. Reshape the result in row-major order into 60 × 80 × 96, with the last index fastest. The calibration file `/workspace/sensor.json` gives a 60 × 80 signed pulse chart. For an entry z at (i,j), set element (i,j,|z|−1) to 30000 sign(z) and the other elements on that line to zero. This calibration array enters the same bank directly, bypassing correlated subtraction.

* The bank has 23 stages. Seven act on axis 0, eight on axis 1 and eight on axis 2, in an unknown interleaving. Each stage partitions the indices of its axis into disjoint pairs. A pair uses angle θ in {±0.39, ±0.53, ±0.69} radians. The pairing and angles can differ between stages. Apply them identically along every line parallel to that axis. For each pair let x be the count at the lower index and y the other count. Write back after these updates in order, each using the latest values.

      x ← x − round(y tan(θ/2))
      y ← y + round(x sin θ)
      x ← x − round(y tan(θ/2))

* The three output buses have their own channel permutations and differential polarities. If the resulting bank array is U, the bus data are V[i,j,k] = aᵢ bⱼ cₖ U[p(i),q(j),r(k)], where a,b,c take values ±1 and p,q,r are permutations of the respective axes.
* In each slab i, the two cyclic scan counters have independent offsets hᵢ,lᵢ and directions dᵢ,eᵢ in {−1,+1}. The stored value at (i,j,k) is

      32768 + V[i, (dᵢ j + hᵢ) mod 80, (eᵢ k + lᵢ) mod 96].

All counts use nearest-integer rounding with no clipping or overflow. Reshape in row-major order to a 480-row by 960-column single-channel unsigned 16-bit PNG. The pulse response is `/workspace/sensor.png`.

## Lamp interferograms

Each arm has eight lab measurements `/workspace/lamp_d_k.png`, d = 0 or 1 for the arm, k = 0 through 7. These use the same H_d as above. They bypass the sky optics, receiver responses and sampling mask. For input covariance S, the lab measures normalized output coherence. With H = H_d, set

```
G = H S Hᴴ
C[r,s] = G[r,s] / sqrt(G[r,r] G[s,s]).
```

* For each arm, the four entries of `/workspace/panel.json` give physical source pairings. Entry [d][m][i] is the input paired with i in pairing m of arm d. Each pairing consists of 120 disjoint pairs. Each was used twice, once with each of two complementary phase settings. The eight pictures of one arm are in an unknown order independent of the other arm.
* Each pair shares one source with unit power in each branch. For a pair (i,j) with i < j, S[i,i] = S[j,j] = 1, S[i,j] = exp(ⅈ φ) and S[j,i] = exp(−ⅈ φ). For the complementary setting add π to every pair's phase. Phases φ are unknown and can differ across pairs and pairings. Different pairs are mutually incoherent, so all remaining entries are zero.

There is a path offset at the lamp tap that is absent in the sky and pilot beams. Lamp readout k uses a plane-wave reference with known spatial frequency B_k. Each output r in an arm has a fixed unknown real three-component displacement p_r in [−0.5,0.5]³ in instrument units, p₀ = 0. Displacements are independent between arms. The reference multiplies the complex amplitude by d_k[r] = exp(2πⅈ B_k · p_r). The eight B_k in file order, in cycles per instrument unit, are

    (17.34,−11.05,8.17), (32.19,−12.83,8.49), (16.96,5.83,7.04), (17.19,−9.93,26.13),
    (1.98,4.11,−6.11), (9.05,−7.52,−23.86), (−14.54,2.21,17.31), (−18.65,−19.84,−7.72).

For lamp k use Z[r,s] = d_k[r] C[r,s] conj(d_k[s]), replacing its diagonal by 1/8. The analyzer measures this array in three phase steps t = −1, 0, +1. Each lamp PNG has 240 rows and three adjacent 240-column panels in that order, with unsigned 16-bit pixels. All angles below are in radians.

**Scan clock.** In row r the physical column s visited at scan tick j = 5h + g, 0 ≤ h < 48, 0 ≤ g < 5, is

    s = 5 ((d[r,g] h + b[r,g]) mod 48) + p[r,g].

Each row p[r,:] permutes 0 through 4. The lane starts b are integers modulo 48 and each integer stride d is coprime to 48. Set x = 2πj/240. The intensity before detector memory is

    L = δ[r] + m[r] x + u[r] cos x + v[r] sin x
    I_t[r,j] = B[r,j] + A[r] Re(Z[r,s] exp(ⅈ (L + t η[r]))).

The scan carrier m[r] is an integer in [−95,95]. The per-pixel background B is uniform on [23600,41936], the row gain A lies in [72000,94000], η in [1.15,1.65], and u and v in [−0.325,0.325]. The row phase δ is unrestricted. These quantities are common to all three steps of one lamp picture.

**Readout.** Each row of each step has its own periodic detector response. With j taken modulo 240 and row and step subscripts suppressed, the unrounded charge reading Q is the solution in [0,65535] of

    I[j] = Q[j] + a (Q[j] − Q[j−1]) + e (Q[j] − Q[j−5]) + c (Q[j] − 32768)² / 65536.

Here a lies in [0.06,0.25], e in [0.04,0.17] and c in [−0.35,0.35]. Each is constant for that row and step. Subtract 32768 from Q before routing, without rounding. For t = 0 write the result to X_t[r,j]. For either outer step write it to row r of X_t at column

    5 ((D[t,r,g] h + F[t,r,g]) mod 48) + P[t,r,g],

with another lane permutation P[t,r,:], integer starts F modulo 48 and directions D ∈ {−1,+1}. Charge memory acts in scan order before these readout maps.

**Balanced amplifiers.** For each panel t and each group of eight consecutive rows, apply one eight-channel amplifier network to every column of X_t. Its stages visit spacings d = 1, 2, 4 in order. In each stage simultaneously update every pair of local rows i and i+d with floor(i/d) even and 0 ≤ i < 8. With x and y their current values, the new pair is

    (x cos α − y sin α, x sin α + y cos α).

The angle is +0.67 or −0.67 independently per pair, stage, group and panel, constant across columns. Call the resulting arrays Y_t.

**Digitizer.** Each panel has eight output buses i = 0,…,7. At stored row 8q+i and local column 5h+g, the output is

    round(32768 + Y_t[8b+i, 5 ((σ h + τ) mod 48) + l] / 0.92).

For each panel and bus, b is a permutation of the 30 group numbers as q varies. For each panel and stored row, l permutes the five lanes as g varies. For each output lane of each such row, σ ∈ {−1,+1} and τ is an integer modulo 48. Bus 0 is synchronous on all three panels, with b = q, l = g, σ = +1 and τ = 0.

The scan and readout maps, carrier m, amplifier angles and digitizer assignments are unknown and fixed across all 16 lamp images of both arms, subject to the constraints above. Other settings of the analyzer vary independently between images. All simulated images use rounding to nearest with no clipping and no additional noise.

## Beam shaping and polarimetry

The sky and pilot beams pass through the shaping stack on their arm after the spatial relay. The laboratory lamp measurements tap the signal **before** this stack. Each stack has 26 active layers of 15 rows × 16 columns. At each cell one bistable actuator controls the science phase and the retardance seen by a separate diagnostic probe. Write b[l,y,x] ∈ {−1,+1} for its setting on the arm in question. All settings stay fixed for the mission. Each arm has its own stack.

For an incoming complex vector of 240 entries, reshape it row by row into a 15 × 16 field f (entry 16y+x at [y,x]). For l = 0,…,25 apply

    f ← FFT2(f · exp(ⅈ(0.9 + 0.025 l) b[l])).

The product inside is pointwise. The 2D Fourier transform has negative exponent, unitary normalization and unshifted order. Flatten the final field in the same order. This defines the 240 × 240 linear operator W_d for arm d.

### Survey rays

Files `/workspace/probe_d_00.png` through `probe_d_23.png` are microscope pictures of the polarimeter on arm d. The survey uses every integer slope (v,u) with −2 ≤ v,u ≤ 2 except (0,0), once per arm. The order of these slopes is unknown. The two arms use the same slope at a given scan tick. Each arm has its own unknown layer depths t₀ < … < t₂₅ in survey units. The depths are positive integers below 120, each coprime to 240. The survey illumination bypasses the Fourier relays and follows straight lines through periodic copies of the same array. For a ray with reference-plane indices (r,c), 0 ≤ r < 15 and 0 ≤ c < 16, initialize the normalized Stokes vector s = (0,0,1). At layer l the ray encounters

    y = (r + t_l v) mod 15
    x = (c + t_l u) mod 16
    α = 0.31 + 1.73 l + 0.141 l²
    e = (cos α, sin α, 0)
    β = (1.13 + 0.64 cos(0.76 l + 0.4)) b[l,y,x].

Replace s by s cos β + (e × s) sin β + e (e · s)(1 − cos β). Apply all layers in increasing order, using radians throughout. The polarimeter quantizes the final three components to q = round(4095.5 (s+1)) elementwise. Its six display levels before routing are

    h = (q₀, q₁, q₂, 8191−q₀, 8191−q₁, 8191−q₂).

### Scanning polarimeter

Each sweep is periodic with 24 ticks, one slope per tick. Use the same unknown scan order on every sweep. For each lenslet let h_t be the six levels from its assigned ray at tick t. Before display the instrument forms the componentwise mean

    m_t = (h_t + h_{t−1} + h_{t−2}) / 3.

Tick indices wrap modulo 24. There is no rounding here. Each arm displays every mean exactly once. The pictures have been filed in an unknown permutation of tick order, the same on both arms. A carousel on the display rotates or reflects the six channels **after** the individual lenslets' fixed routing. Its setting (A_t,E_t) is common to both arms and all lenslets at tick t. It can vary from tick to tick. Define

    J_t(j) = (A_t + E_t j) mod 6,
    A_t ∈ {0,…,5},  E_t ∈ {−1,+1}.

### Microscope

Every probe picture is a 248-column by 234-row single-channel 16-bit image. Pixel centers have integer coordinates with (0,0) at upper left, x right, y down. A fiber bundle connects the 240 survey rays to the 240 lenslets by an unknown bijection, fixed across all pictures of an arm and independent between arms. Two alignment fibers are known. Lenslet (0,0) receives ray (0,0), and lenslet (0,1) receives ray (1,1). Lenslet (r,c), now indexed by its location on the microscope grid, displays the six averaged levels for the corresponding tick t as six overlapping spots at angles θ_j = θ + jπ/3, j = 0,…,5.

    center = (14c+18.5+Δx, 14r+18.5+Δy)
    position_j = center + ρ (cos θ_j, sin θ_j)
    peak_j = G (1 + 0.985 (m_t[(a + ε J_t(j)) mod 6] − 4095.5) / 4095.5).

The routing offset a ∈ {0,…,5} and handedness ε ∈ {−1,+1} are fixed for each lenslet across the 24 pictures of its arm. The offsets Δx and Δy in [−1.05,1.05], radius ρ in [6.75,7.65] pixels, angle θ in [−0.19,0.19] radians and gain G in [12950,15700] vary independently by lenslet and picture. These parameters are unknown.

A spot contributes peak_j exp(−d²/(2 × 1.42²)) at distance d pixels from its position inside the lenslet window, zero outside. This window spans columns 14c+3 through 14c+34 and rows 14r+3 through 14r+34 inclusive. Add all contributions and round once to the nearest integer. No individual spot is labeled.

## Attitude convention

* The declination of the outward Earth-center-to-spacecraft unit vector n agrees with the geographic disk-center latitude to within 0.3°. The two have the same nonzero sign on this mission.
* Let X_h, Y_h, Z_h be head h's three local unit axes in the inertial frame. In each exposure order the heads A and B so that Z_A × Z_B = n. The detector channels have no order label.
* Report `phase_deg` as the **relative twist** of the two focal planes before optical distortion. Rotate X_B through −90° about n to transport it into head A's plane. Measure its angle from X_A toward Y_A. Equivalently, define β_h = atan2(n · Y_h, n · X_h) in degrees for h = A,B and return β_A − β_B wrapped into [0°, 360°).

## Deliverable

Write a single UTF-8 JSON object to `/workspace/answer.json`. Use each Earth-image stem as a key, exactly once. Each value must have exactly the four fields shown in this fragment, with finite numbers in place of the placeholders.

```text
"view_01": {"lat_deg": <number>, "lon_deg": <number>, "range_km": <number>, "phase_deg": <number>}
```

Latitude is positive north, in [−90, 90]. Longitude is positive east, in [−180, 180]. Range must be positive and is measured in kilometers from Earth's center, not its surface.

Reward is 1 only if **all eight** fixes have a great-circle angular error of at most **0.45°** on a sphere, an absolute range error of at most **0.25%** of the true range and a circular error in relative twist of at most **0.40°**. Longitude wraps at the date line. Error limits are inclusive. All other cases score 0. Use a regular file of at most 65,536 bytes. Duplicate or extra keys, missing values, strings in numeric fields, booleans and nonstandard JSON constants fail.
