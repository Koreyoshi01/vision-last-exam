# Reconstruct a moving star field from multiplexed slitless spectra

A laboratory star projector is replaying a crowded field through a slitless spectrometer. The source program is missing. Recover the **single catalog of moving, drifting emission lines** that produced the observations. The stars are unresolved, equally bright monochromatic emitters. Light from stars falling in the same bin adds. There is no reference star list, direct image of the field or separate exposure for any one star.

All data in `/workspace` are synthetic 16-bit grayscale PNGs. The optics below describe the simulator, including its idealizations. Use the stored samples without gamma correction. All file names below are relative to /workspace unless given as absolute paths. Unless stated otherwise, coordinates are zero based, x is column, y is row, both increasing with array index. Vectors in equations are columns unless specified otherwise. A remainder modulo n lies in [0,n). Round to nearest with half ties to even.

Symbols are local to each stage. In order, the field produces 35 dispersed count maps. A shared bank of strip relays routes their pixels. The multiplexer turns these into 56 brightness maps, which drive a thermal plate read out by a coherent camera. A scanned control panel calibrates the deflectors. The rack, glass and vibration images calibrate the strip relays. Four images measure the spatial modes and part of the channel response of the multiplexer.

## Moving field and dispersion

Each of 2,500 distinct sources is specified by an ordered eight-tuple

    (x, y, u, v, a, b, L, R).

No two sources have the same eight-tuple. All eight values are integer settings from 0 through 66. At integer time t the position in pitch units and the line coordinate in spectral bins are

    p(t) = (x,y)ᵀ + t (u,v)ᵀ + t² (a,b)ᵀ
    z(t) = L + t R.

Thus a,b are quadratic coefficients. The simulator repeats its spatial and spectral orders with period 67. These settings describe the field within one period. The sum over sources of **each** of the eight settings is zero modulo 67. This fixes the origin and common shifts of the motion and spectral laws. No source enters, leaves or changes its brightness. All images in one epoch are instantaneous. Crossings and coincident projections are allowed.

The projector was observed at seven distinct integer times. Three are known to be −1, 0 and 14. The other four shutter times are missing. Two are in [−15,−2] and two in [1,13], endpoints included. Each time is sampled in all five disperser settings, with displacements per spectral bin

    d₀ = (1,−3)ᵀ,  d₁ = (−2,−4)ᵀ,  d₂ = (3,1)ᵀ,
    d₃ = (−3,2)ᵀ,  d₄ = (2,5)ᵀ.

The following part of the simulator operates on integer indices modulo 67. Division by a nonzero residue means multiplication by its inverse modulo 67. A zoom relay with drifting pitch and a common chromatic shift gives the grating input

    F(t) = 1 + f₁ t + f₂ t²
    P(t) = [ p(t) + w(t) z(t) ] / F(t).

The fixed coefficients f₁, f₂ are unknown and F(t) is nonzero at every observed time. The unknown two-component shift w(t) is common to all five settings at the same time and may change between times. Its two reference values w(−1) and w(0) are both the zero vector.

A pair of periodic rulings reads the dispersed image. Two crossed deflectors then apply quadratic shifts in sequence, the second using the updated column index.

    (U,V)ᵀ = G [ P(t) + dⱼ z(t) ] + h
    c = U + α V² + A[k,V]
    r = V + B[k,c]

Each row of G is the spatial frequency vector of one ruling in cycles per field width. Entries are integers from −33 through 33. The determinant is nonzero modulo 67. The two components of h, the pitch coefficients and the chromatic shifts use integer residues from 0 through 66. The curvature α is an integer from 1 through 66. The two programmable deflectors store tables A and B of integer residues from 0 through 66 on the same 35 × 67 panel. Each exposure selects a different row k, in unknown order. G, h and α are unknown and can differ for **every** combination of time and disperser. A scale reference fixes the upper-left entry of G to +1 for t=0, j=0. A source contributes exactly one count at row r, column c. There is no spatial blur at this plane.

The result is 35 count images of size 67 × 67. They reach the instrument below in an unknown permutation, with no time, orientation or disperser labels. All 35 use the same star catalog.

## Deflector calibration

An independent interferometric scan images the panel. Every detector site has an unknown fixed panel coordinate (i,j). There is a one-to-one correspondence between all 2,345 sites and all panel coordinates. At scan t = 0,…,126 a site reads a pair of step indices

    (a,b) = (A[i+u_t,j+v_t], B[i+u_t,j+v_t]).

The 127 translations are distinct and common to all sites, with indices wrapping modulo 35 for rows and 67 for columns. The first translation is (0,0). The others are unknown. At t = 127 a reference replaces the panel, giving (a,b) = (i²+j+2ij, i+j²+3ij) modulo 67 at the same site.

Set p = 2πa/67, q = 2πb/67 and define two quadrature signals and their cross terms

    X = (cos p, cos q, sin p, sin q)ᵀ
    Z = (cos p cos q, cos p sin q, sin p cos q, sin p sin q)ᵀ.

The simultaneous four-port response at a site satisfies

    Y_t = h + M X + N Z + L (Y_{t−1} − 32768).

The response is cyclic with period 128, with the scalar subtracted from each entry. Each site has its own fixed unknown offset vector h with entries in [26000,39000] and three real 4 × 4 matrices M,N,L. Their singular values are in [7100,13600], [650,1400] and [0.023,0.072] respectively. The observed samples are the rounded entries of Y without clipping.

`/workspace/scan.png` is a gapless 16-row by 8-column mosaic of exposures, left to right then top to bottom. Each exposure consists of four 35-row by 67-column images placed side by side in port order. A detector site has the same position within every such image.

## Image slicers

All 67 × 67 count maps traverse the same 23 pairs of strip relays. Indices start at zero. Pair r = 0,…,22 first moves each input cell (x,y) horizontally to x′ = x + C[r,y,0], then vertically to y′ = y + C[r,x′,1]. Reduce coordinates modulo 67 at each step. Each step moves the whole count without changing it. The unknown integer setpoints C are between −33 and 33 inclusive.

### Mirror rack

The relay detents also load a separate 23 × 67 calibration panel. The two tilt components d = (d_x,d_y) at each site (r,j) satisfy |d_x|, |d_y| < 26 and 3|d_x| + |d_y| < 88. The panel has translationally invariant elastic response. In the spatial Fourier basis at index k = (k_r,k_j), the restoring force F satisfies

    F̂(k) = K(k) d̂(k).

Hats denote unshifted unitary 2D DFTs with negative exponent. Each unknown 2 × 2 stiffness matrix is real symmetric and K(−k) = K(k). All panel indices and spatial frequencies wrap with periods (23,67). With s = (r,j) and directions v in {(0,1),(1,0),(1,1),(−1,1)}, the unwrapped detent loads L obey

    L[s] = F[s] + Σ_v A_v (F[s] − (F[s+v] + F[s−v])/2).

Each L component is an integer in [−66,66] congruent to the corresponding C component modulo 67. The four unknown real symmetric 2 × 2 matrices A_v have diagonal entries in [0.085,0.285] and off-diagonal entries in [−0.07,0.07].

### Free oscillations

A separate vibration test releases the unloaded panel from unknown initial conditions. Its real two-component motion z_t at the same sites satisfies

    ẑ_{t+1}(k) − 2 ẑ_t(k) + ẑ_{t−1}(k) = −K(k) ẑ_t(k).

The eigenvalues of K(k) are 2 − 2 cos ω, with one angular frequency ω in each of [1.04,1.47] and [1.64,2.07] radians per step. Both modes are excited at every k. In either band, frequencies at k and k+2q differ by at least 0.10, and those at k and k+4q by at least 0.04. Both conditions exclude pairs related by k ↦ −k.

The unknown integer carrier q = (q_r,q_j) has q_r in 1,…,22 and q_j in 1,…,33. At each site a fixed analyzer reads the scalar

    h_t = z_{t,0} cos θ + z_{t,1} sin θ,
    θ = 2π (q_r r / 23 + q_j j / 67) + δ.

Write S(p) = a h_t + b h_t² + c h_t³ at p = (r,j,t). At each site the fixed unknowns satisfy |δ| ≤ 0.25, 0.76 ≤ a ≤ 1.24, |b| ≤ 0.033 and 0.006 ≤ c ≤ 0.018. The spatial means of δ and a are 0 and 1 respectively.

A differential interferometer reads two unsigned amplitudes from the stored sequence. For this operation only, t wraps modulo 180. The signed outputs E satisfy

    [[1,β],[γ,λ]] E(p) = [S(p+u)−S(p), S(p+v)−S(p)]ᵀ.

The unknown constants obey −0.47 ≤ β ≤ −0.21, 0.27 ≤ γ ≤ 0.55 and 0.83 ≤ λ ≤ 1.13. The two fixed unknown integer shifts u,v have components in [1,22] × [1,33] × [1,179] and generate the whole periodic grid by addition.

The top and bottom halves of `/workspace/modes.png` record round(19800 asinh(|E_i|)) for i = 0 and 1 respectively. Each half is a gapless 12 × 15 mosaic of 23-row by 67-column frames. The two channels share an unknown permutation of frames and an unknown circular spatial translation per frame. The upper left tile in each half shows t = 0 without translation.

### Station exposures

Each mirror gives one reflected point at each station, before camera distortion, at

    (11j+5,11r+5)ᵀ + η[r,j] + [[1+ab,a],[b,1]] d[r,j] + sign(a)(121,66)ᵀ + e.

The unknown mounting errors η are fixed per mirror, each component in [−2.2,2.2] pixels. Stations use all 24 pairs of angular settings a ∈ {−2,−1,1,2}, b ∈ {−3,−2,−1,1,2,3}. For the offset e of each station, e_y and e_x − a e_y both lie in [−1.75,1.75] pixels. The first averages to zero at fixed b, the second at fixed a.

`/workspace/rack_00.png` through `rack_11.png` each superpose two unlabelled stations with different a and different b. Each station appears once. No unordered pair of b settings repeats.

### Calibration camera

All rack images and `/workspace/glass.png` use the same 737-column by 253-row camera. Coordinates have origin at the nominal center of the upper left pixel, x right, y down. Points wrap in both directions with the image periods. The entrance optics shift each point in four steps k = 0,…,3. Shift x by h_k(y) for even k and y by h_k(x) for odd k. Each step uses the updated coordinates. With m = 1 + 2 floor(k/2),

    h_k(s) = Σ_{n=m,m+1} [u_kn cos(2π n s / 11) + v_kn sin(2π n s / 11)].

All sixteen coefficients are fixed and unknown, each of magnitude at most 0.35 pixel. The detector has a repeating 11 × 11 array of microlenses. Pixel (x,y) uses the unknown parameters (Δ_x,Δ_y,g,l,α) at (x mod 11,y mod 11), shared by every exposure of this camera. The bounds are |Δ_x|, |Δ_y| ≤ 0.22, |g| ≤ 0.18, |l| ≤ 0.06 and 0.01 ≤ α ≤ 0.09. Each of Δ_x, Δ_y and g averages to zero over the array.

Each resulting point (X,Y) contributes

    G exp(−((x+Δ_x−X)² + (y+Δ_y−Y)²) / (2 × (0.81 exp(l))²))

at integer pixels from floor(X)−6 through floor(X)+6 and likewise in y. Compute in unwrapped coordinates, fold into the image and sum contributions as I. The peak G in [7600,11200] can vary independently from point to point. Record round(exp(g) I (1 + α I / 12000)). Here and in the vibration test, round once to the nearest unsigned 16-bit integer without clipping.

The glass test bypasses the rack. Its input consists of 850 unknown points superposed with two translated copies of the entire pattern. The translations occur before the four shifts. The first translation lies in [100,160] × [32,88] pixels and the second in [245,310] × [−80,−25] pixels.

## Exposure multiplexer

The 35 count images enter an analog image memory. Its output is a stack of 56 luminous displays. The recording uses fixed hardware. Calibration switches are described below.

The arrays use a 67 × 67 periodic grid indexed by (row, column) from (0,0) to (66,66). R shifts the signal down one row and C right one column. Thus (RC X)[r,c] = X[r−1,c−1] with both indices reduced modulo 67. Matrices act on a column vector of channels at each site. Scalar functions on arrays act elementwise.

### Differential readout

Stack the 35 count images in any fixed order. Subtract the common mean 2500/4489 from every entry to form X. The circuit operates on signed deviations. Six banks of lossless mode converters each send some modes straight through and delay the others by one scan step. For l = 0,…,5 in that order, replace X by

    X ← P_l X + (I − P_l) R C^(l mod 2) X.

Each P_l is an unknown real symmetric projector (P_l² = P_l) of rank 17 + (l mod 2).

### Spatial modes and raster transfer

The relay maps each delayed channel Xₖ to U₀ᵀ Xₖ U₁. Each Uₕ is an unknown real orthogonal 67 × 67 matrix whose first column is constant +1/√67. At mode (i,j), multiply the 35 channel coefficients by

    K(i,j) = L_i V_j W_i Z_j,    0 ≤ i,j < 67.

These are four alternating banks of 35 × 35 real orthogonal matrices of determinant +1. The settings are unknown except for L₀ = V₀ = W₀ = Z₀ = Z₁ = Z₂ = I. Return each resulting plane Q to spatial coordinates by U₀ Q U₁ᵀ, giving the 35-channel array Y.

Let J shift the row-major serialized signal by one sample. Output t reads input (t−1) mod 4489, so the first site of a row receives the last site of the preceding row. The 56-channel drive is

    D = H₀ Y + H₁ J Y + H₂ J² Y,

where H₀,H₁,H₂ are unknown real 56 × 35 gain matrices. Define M as the first 35 rows of H₀ + H₁ + H₂. All singular values of M lie in [0.33,0.89].

### Spatial calibration

Each 16-bit monochrome image `axis_0.png` or `axis_1.png` (index h) contains 27 vertically stacked 67 × 67 intensity measurements of Uₕ, indexed 0 to 26 from the top. Each calibration mask a passes the modes assigned to it. Mode k is assigned to two masks,

    k = 0,…,26      k and (k+1) mod 27
    k = 27,…,53     k−27 and (k−27+2) mod 27
    k = 54,…,66     k−54 and k−54+13.

The amplitude transfer Fₐ is the sum of u uᵀ over columns u of Uₕ passed by mask a. Each exposure includes two incoherent echoes. Block b at pixel (r,c) stores

    round(120000 √(d_rc Σₐ E_ba Fₐ[r,c]²)).

The symmetric pixel gains d_rc ∈ [0.60,1.40] are unknown and common to both files. Each file has its own unknown 27 × 27 matrix E with diagonal 1 and two other nonzeros per row and per column in [0.32,0.59]. The three masks in one block pass disjoint sets of modes. Any two blocks share at most one mask.

### Swept calibration

Two separate 16-bit monochrome monitor images `monitor_0.png` and `monitor_1.png` show a calibration sweep of this relay before the feedback stage. Their detector columns measure pairwise correlations. The sweep covers only modes (i,j) with min(i,j) ≤ 2. Each monitor uses every such mode pair once. The first 67 rows correspond to (i,0) in increasing i. The next 66 rows correspond to (0,j) in increasing j starting with j = 1. The remaining 260 rows are in an unknown order, independent between monitors.

Each monitor has its own bank of four unknown reference matrices, each real orthogonal 35 × 35 with determinant +1. Each reading selects a reference T with an unrecorded index. Of the 16 ordered reference pairs, each occurs eight or nine times in the first 133 modes and sixteen or seventeen times among the remaining modes. At (i,j) the monitor measures the symmetric correlation

    S = M (K(i,j) Tᵀ + T K(i,j)ᵀ) Mᵀ / 2.

The 630 detector columns correspond to pairs 0 ≤ a ≤ b < 35, in increasing a and then increasing b. A single-port detector reads s_aa = S_aa. A two-port detector has gain and leakage from the individual ports,

    s_ab = g_ab S_ab + f_ab S_aa + f_ba S_bb,    a < b.

Each off-diagonal pair has its own unknown g_ab in [0.72,1.28] and f_ab,f_ba in [−0.131,0.131], common to both images. Pixel values are round(32768 + 60000 s_ab), without clipping.

### Feedback and light output

Let u be the 56 signed display signals. The periodic memory of channel j satisfies

    w_j = (1 − p_j − q_j) u_j + p_j R w_j + q_j RC w_j.

The p_j and q_j are unknown nonnegative constants with p_j + q_j ≤ 0.82. The drive and display signals are related by

    D = u + A (0.4 tanh(w/0.4))
          + B (sqrt(0.12² + (R w)²) − 0.12)
          + G (sqrt(0.10² + ((w − R w)/2)²) − 0.10).

A, B and G are unknown real 56 × 56 orthogonal matrices scaled by 0.21, 0.39 and 0.29 respectively. Both memory and feedback equations refer to the same steady recording. The display intensities passed on to the camera are 3.25 + u, without rounding or clipping.

## Thermal image plate

The 56 nonnegative 67 × 67 brightness maps in increasing output-channel order (j = 0,…,55) drive a common light-addressed phase plate. Before the science inputs, sixteen heater patterns illuminate the same plate. Index the sequence by t = 0,…,71, with science input j at t = j + 16. For 0 ≤ t < 16 the drive at site q = (row r, column c), indexed from 0, is

    S_t(q) = 5.8 + 5.6 cos(2π (h_t r + k_t c + 11.3 t + 6.21 t²) / 67).

The (h_t,k_t) are (13,24), (23,8), (7,28), (21,−14), (29,26), (16,−7), (11,29), (27,19), (17,−21), (3,14), (22,7), (30,−23), (18,13), (9,−5), (32,−4), (26,33) in order. For science inputs, S_t is the display intensity at the same site. At every step the normalized temperature u_t is in [0,12] and obeys

    S_t(q) = a_q u_t(q) + b_q (u_t(q) − u_{t−1}(q)) + c_q u_t(q)²
             + Σ_{p adjacent to q} g_{pq} (u_t(q) − u_t(p))
             + ℓ_e (u_t(q) − W_{e,t}).

Initially u_{−1} = 0. Adjacency means horizontal or vertical with no wrap. Each site has its own a_q in [1,1.25], b_q in [0.12,0.30] and c_q in [0.004,0.018]. Each undirected edge has one conductance g_{pq} = g_{qp} in [0.035,0.115].

The last term represents a shared thermal reservoir on the backplane. All sites except (66,66) are partitioned into unknown pairs, with no distance constraint. For each such pair e = {q,q′} there is a separate ℓ_e in [0.10,0.18] and ρ_e in {0.21,0.37,0.54,0.68}. Both endpoints use the same reservoir

    W_{e,t} = ρ_e W_{e,t−1} + (1−ρ_e)(u_t(q)+u_t(q′))/2,   W_{e,−1}=0.

Omit the reservoir term at (66,66). The thermal coefficients and wiring are unknown and fixed.

## Phase modulation and fiber relay

The phase plate has unknown fixed sensitivity λ_q in [0.76,1.02] and offset η_q in [0.03,0.21] at each site. For each stored temperature pattern let w_t(q) = 1.98 (λ_q u_t(q) + η_q). The two coherent readouts are

    Φ(w) = Σ_{j=1}^9 [A_j sin(j w) + B_j cos(j w)]
    P_t(q) = exp(i [(m_t + 0.25) w_t(q) + Φ(w_t(q)) + G_t(q)])
    Q_t(q + σ_t) = P_t(q) exp(i w_t(q)).

Here i² = −1. Each m_t is an unknown integer in [138,251]. The coefficients A_j, B_j are each in [−1.15,1.15], unknown and common to all times and sites. Each σ_t is an unknown integer pair. The phase controller starts feeding back a delayed pattern at t = 8,

    G_t(q) = 0                                                for t < 8
    G_t(q) = d_t w_{t−1}(q − a − (t−8)b)                      for t ≥ 8.

Each d_t is an unknown integer in [13,27]. The two integer vectors a,b are unknown and fixed. Shifts in these readout equations wrap modulo 67. There are 148 relay inputs, first the four probes below, then P_0,…,P_71, then all 72 Q fields in unknown order. With v = 2π/67, the 67 × 67 probe fields are

    1
    exp(i v (μ p² + α_q))
    exp(i v (ν (p−δ)² + β_q))
    exp(i [0.86 sin(v r) + 0.50 cos(v c) + 0.29 sin(v(r+c)) + 0.14 sin(v(2r−c))]).

Here (p,q) are obtained from (r,c) by one unknown invertible 2 × 2 linear transformation modulo 67, using residues 0,…,66. The integers μ, ν, δ are in [1,66]. The offsets α_q, β_q are real. These probe parameters are unknown.

The 4,489 input fibers are in an unknown order. The last fiber in this unknown ordering passes straight to the last output. Divide the others into 748 consecutive groups of six. Each group applies its own unknown complex 6 × 6 unitary to the column of six amplitudes. Let z_k be this intermediate column at relay input k, and p_k = |z_k|² componentwise. The output column of each group has power-dependent phase shifts and a thermal memory,

    T_{k+1} = τ T_k + (1−τ) p_k
    output_k = g ⊙ z_k ⊙ exp(i [J p_k + K T_k]).

Here ⊙ is componentwise multiplication. The relay cycles independently of the heaters, reading the stored inputs repeatedly in the stated order. Use the periodic solution T_148 = T_0. Each group has its own unknown fixed τ in [0.18,0.68], six real gains g in [0.73,1.14], and two real symmetric matrices J,K. For the projector F = I − e eᵀ/6, with e the column of six ones, J = F J₀ F and K = F K₀ F. Here J₀ and K₀ are unknown real symmetric matrices with entries bounded in absolute value by 0.20 and 0.26 respectively.

For every four consecutive groups, starting at group zero in steps of four, the 24 outputs are interleaved by their own unknown fixed permutation. Reshape the outputs in row-major order into 67 × 67. Pad each with two rows or columns of complex ones on all four sides. In relay sequence order these form X_4 through X_151.

## Fourier camera

The optical array has 71 rows and 71 columns. Use row-column coordinates z = (r,c) and let ω = 2π/71. The following inputs bypass the relay

    X_0 = 1
    X_1(r,c) = exp(i ω r)
    X_2(r,c) = exp(i ω c)
    X_3(r,c) = exp(i ω (7r² + 3rc + 11c²)).

Two fixed unknown phase screens D and H have unit modulus at each site. A lens gives

    E_s = H · FFT2(D · X_s),

with pointwise products, negative Fourier exponent, unitary normalization and unshifted output. The camera combines three tilted copies. Form the column h with entries

    h_m(z) = exp(i ω f_m · z) E_s(z + d_m),   m = 0,1,2.

All spatial additions on this array wrap. All shifts and spatial frequency vectors below are integer pairs modulo 71. Here d_0 = f_0 = (0,0). The other d_m and f_m are unknown and the two nonzero shifts have nonzero determinant modulo 71.

Pass h through two successive mixers. Each has its own unknown complex 3 × 3 unitary U and unknown ramp frequencies a,b and updates the column by

    h ← diag(1, exp(i ω a · z), exp(i ω b · z)) U h.

For each mixer let F = {0, ±a, ±b, ±(a−b)}. The 49 sums of one member from each mixer's F are distinct modulo 71. After both mixers, apply three amplitude gains by h ← diag(1.13,1,0.76) h. On an unknown subset of exactly 48 of the 152 inputs, an active deflector then applies

    h ← B_s diag(exp(i ω k_s · z), 1, 1) A_s h.

Each active input has its own unknown nonzero frequency vector k_s and its own unknown complex 3 × 3 unitary matrices A_s, B_s. The other 104 inputs bypass this deflector. The 16 measured powers are I_{sj}(z) = |(C h)_j|², where C is an unknown complex 16 × 3 matrix with unit-norm rows. Apart from the active deflector these optical settings are fixed across inputs.

## Detector electronics and files

Three successive line transfers have unknown cyclic start offsets. For each electronic site z = (r,c), compute its source location, reducing after each step modulo 71,

    r′ = r + u[c]
    c′ = c + v[r′]
    r″ = r′ + w[c′].

Here u,v,w are three fixed unknown length-71 tables of integer delays, independent of the temperature patterns. Site z receives all 16 powers at optical site (r″,c′).

At each site and splitter setting subtract its mean power across all 152 inputs. For each consecutive pair of settings (0,1), (2,3), …, (14,15), form a column of the two mean-subtracted values in that order. Multiply by a real 2 × 2 amplifier matrix. Each pair at each site has a separate unknown matrix, fixed across inputs, with diagonal entries in [0.74,1.26] and off-diagonal entries in [−0.24,0.24].

Collect the resulting 16 entries in order as a row V(s,z). A cyclic scan has settled to a periodic response Y(s,z), a row of 16 signed voltages satisfying

    V(s,z) = Y(s,z) + Σ_{j=1}^5 L_j(s,z) M_j(z).

The first four L_j in order are Y(s,z+(1,0)), Y(s,z+(0,1)), Y(s,z−(1,1)), Y(s−1,z). The last tap is

    L_5(s,z) = tanh(Y(s−2,z) + p_z tanh(Y(s−3,z)) + q_z tanh(Y(s−4,z))).

Here tanh acts componentwise, p_z and q_z are fixed unknown real numbers in [−0.68,0.68] at each site, s wraps modulo 152 and sites wrap modulo 71.

The electronics have 71 feed lines and 71 buses. The bus index at z is b(z) = k · z modulo 71, for one fixed unknown nonzero integer frequency vector k. The feed index a(z) is unknown, with each bus connected to each feed at exactly one site. Stack the real 16 × 16 matrices M_1(z) through M_5(z) vertically in that order. The resulting matrix equals

    0.19 D_{a(z)} E_{b(z)}.

Each feed has its own real 80 × 16 matrix D_a with orthonormal columns. Each bus has its own real orthogonal 16 × 16 matrix E_b. All matrices and connections are unknown and fixed.

For each entry y of Y the recorded count is round(32768 + 7120 asinh(1.45 y)), with inverse hyperbolic sine, nearest rounding and no clipping. Each 16-bit grayscale file `/workspace/camera_00.png` through `camera_18.png` contains an 8-row by 16-column mosaic of 71 × 71 panels with no gaps. In file n, panel row l and panel column j record input s = 8n + l and setting j.

## Answer

Write a regular UTF-8 JSON file `/workspace/answer.json` of at most 1,048,576 bytes. Its sole key must be `"stars"`. The value is an array of exactly 2,500 distinct rows. Each row is a JSON array of eight integers in [0,66] in the order

    [<x>, <y>, <u>, <v>, <a>, <b>, <L>, <R>]

Use integer literals, with no decimal point or exponent. Booleans, nonstandard JSON constants, duplicate keys, extra fields and missing or repeated rows are invalid. Row order is irrelevant. Reward is 1 exactly when the set of rows equals the complete source program, and 0 otherwise. No instrument settings or intermediate images are required.
