# Recovering the 35 count images from 56 displays and four calibration images

## Model and stability

[The simulator](exposure_mix.py) models a differential analog recorder. Removing the common DC level allows both signs. Each bank rotates channel coordinates, delays a subgroup and returns to the input coordinates. The relay sorts each channel into spatial modes, couples the 35 channels differently in each mode, and then restores the original coordinates. Two intensity calibration images characterize the spatial bases. Two more calibration images record the symmetric response at a sparse set of coupled modes with switchable references. The drive bus sums the outputs at three consecutive raster samples with signed gains. The feedback terms represent a saturating amplifier, a smooth full-wave rectifier on a previous sample and a rectifier on the difference between samples. The final positive intensity includes a common pedestal. This is an idealized instrument. The recorder has exact periodic boundary conditions, deterministic gains and no internal quantization.

For memory coefficients p and q, let z and t be the unit complex responses of R and C at a spatial frequency. The memory filter has multiplier

    (1 − p − q) / (1 − p z − q z t).

Its magnitude is at most one because p and q are nonnegative and p + q < 1. In the Euclidean norm the memory, the shift R and the difference operator (I − R)/2 therefore all have norm at most one. The scalar amplifier and rectifier functions have derivatives of magnitude at most one. The full nonlinear feedback has Lipschitz constant at most 0.21 + 0.39 + 0.29 = 0.89. Repeatedly subtracting the feedback on the current display from the given drive converges to the unique steady state. The simulator checks the final iteration change and ensures a positive, unclipped output.

## Identify the feedback from the science displays

[The inverse](../solution/invert_mix.py) starts with the estimated 56 display intensities and subtracts 3.25. Write n = 4,489. For trial memory coefficients, compute the three nonlinear response vectors using the periodic frequency response. Form a 224 × n matrix from the observed u and the three responses. Stack six copies at offsets 0 through 5 on the complete row-major cyclic raster, centering each row. Write Ω for this 1,344 × n matrix. A shift by one raster position crosses the boundary between rows.

The same construction with the 56 drive planes alone gives a 336 × n matrix. Because the bus spans three consecutive raster samples, this depends on only eight consecutive samples of 35 mode images. Its rank is at most 280. There must be at least 56 independent row relations. At the correct decay coefficients each relation on the drives lifts to a relation on Ω. At one tap the corresponding row has the form [v, vA, vB, vG].

Initialize p and q to 0.17. Minimize the sum of the 56 smallest squared singular values of Ω. At each iteration take the associated left singular vectors as rows of V and fit the residual VΩ while holding V fixed for that step. Differentiate the features by a forward step of 0.00001. All p coefficients can be perturbed in one evaluation since the memory operates channel by channel. Repeat for q. Solve the resulting 112-variable least-squares problem, multiply the step by 1.65 and limit the iterates to nonnegative coefficients with sum at most 0.87. This search region extends slightly outside the physical range to accommodate noisy intermediate fits. Check separation from the next singular value before proceeding. Stack all 336 rows of the form [v, vA, vB, vG] and estimate the three coupling matrices by simultaneous least squares.

The initialization and step length are numerical choices. If Ω has exactly 56 relations, every possible drive relation must be among them, since the first component of its lift retains v. Full column rank of the stacked v then determines every coupling entry at fixed memory coefficients. The recovered drive is checked again for a separated 56-dimensional relation space.

## Find the raster impulse responses

Let V₀ through V₅ be the six 56 × 56 blocks of drive relations. For any valid three-tap impulse column h₀,h₁,h₂, independent shifted mode rows imply

    Σ_j V_(k−j) h_j = 0,   k = 0,…,7,

where a tap outside the support contributes zero. Construct the 448 × 168 coefficient matrix of these equations. Check the gap after its 35 smallest singular values. Its corresponding right singular vectors define a choice of response basis. At each of the 4,489 frequencies of this serialized signal, invert the resulting 56 × 35 transfer by least squares. The result is the signal just before the raster bus up to one constant invertible 35 × 35 matrix.

## Reconstruct the transfer at the unswept modes

A constant latent basis change in the three estimated bus taps cancels against the inverse change in the reconstructed modes. Applying the sum of the estimated taps to the estimated modes and keeping the first 35 outputs therefore gives M Y. The same matrix M acts on both sides of a monitor correlation. It links a measurement of the instrument to the science exposure, even though the bus filters themselves have an unresolved choice of basis.

[The monitor solver](../solution/plate_monitor.py) estimates the response at all 4,489 modes from the 393 swept modes. The inverse must identify both reference selections, pair the unlabelled exposures and recover their mode indices.

### Calibrate the two-port detectors and common metric

For a broadband probe with identity covariance, the two arms deliver M K and M T applied to the same mode vector. Balanced detection measures their symmetric cross-correlation. Specifically the difference of the covariance matrices of the sum and the difference, divided by four, gives S. A two-port readout can additionally leak two individual correlations into a cross term. Because the diagonal readings have unit scale, all inverse detector corrections are linear in the measured entries with three unknown coefficients per off-diagonal pair.

Write P = M Mᵀ. Seek F such that O = F M is orthogonal. Correcting the pairs and applying F S Fᵀ should give the symmetric part of O K Tᵀ Oᵀ. This is the symmetric part of a proper rotation in dimension 35. In a real orthonormal basis the rotation has 17 plane rotations and one fixed direction. Thus the sorted eigenvalues of its symmetric part consist of 17 adjacent equal pairs and a final +1. This constraint requires neither the mode labels nor the reference settings.

For initialization, ignore leakage and use the empirical mean of S² pooled over both scans. For an isotropic proper rotation the corresponding expectation is

    (P² + tr(P) P) / (2 × 35).

This follows by expanding the square and using the second moment of the rotation entries. Estimate the eigenvalues of P from the resulting scalar quadratics, solving for the trace by damped iteration. Use the inverse square root as an initial F. The samples are dependent and the detectors uncalibrated at initialization. This moment argument is a starting estimate only.

Jointly refine the 630 independent metric entries and 1,785 inverse detector coefficients. For each observation let a be the top eigenvector and v,w the two unit eigenvectors of one of the candidate repeated eigenvalues. Use the 35 symmetric test matrices

    aaᵀ,   vvᵀ − wwᵀ,   vwᵀ + wvᵀ

with residuals equal to the top eigenvalue minus one, the 17 eigenvalue differences and 17 zeros. The off-diagonal equations enforce isotropy throughout each plane. This avoids relying on an arbitrary basis within an exactly repeated eigenspace. If F is left-multiplied by (I + E)^(−1/2), the first-order change to the top equation is the negative inner product of E and aaᵀ times the top eigenvalue. The pair equations use the mean eigenvalue of each pair in the same way. For any test matrix Q the derivative with respect to an inverse detector coefficient is twice the corresponding off-diagonal entry of Fᵀ Q F times the appropriate raw detector reading.

Update the parameters by damped linear least squares, cycling through thirds of the sweep to limit working memory. Check convergence of the paired spectra. On the synthesized public monitor pair the standard deviation of the last residual vector is below 0.000049. The detector and reference-switch calibrations are numerical fits.

### Untangle the two reference switches

For a record compared to references A and B, let

    U = O K Aᵀ Oᵀ,     H = O A Bᵀ Oᵀ.

The two metric-corrected records are sym(U) and sym(U H), with sym(D) = (D + Dᵀ)/2. Their product has useful directional information. For an isotropic U in the special orthogonal group, direct expansion and the second moment of its entries give

    E[sym(U) sym(U H)] = ((1 + 2/35) H + tr(H) I / 35) / 4.

The first 133 records are paired. Cluster their products by average linkage on cosine distance, cutting the tree at 16 components. This heuristic accounts for the unobserved switches without knowing either set of reference matrices. Check the sizes against the specified occupancies.

In an eigenplane v,w of a symmetric record with a repeated eigenvalue λ, the missing skew part of the rotation can take either sign,

    ±√(1−λ²) (vwᵀ − wvᵀ).

In each cluster initialize H by the polar factor of the average product. The two full rotations U and U₁ have to satisfy U H = U₁. With H fixed this is linear in the 34 missing plane signs. Solve by least squares, take signs and then update H by the orthogonal polar factor of the mean Uᵀ U₁. Nearly coincident eigenvalues or very small sines can compromise individual signs. Refine the rotations later against both observations.

Each of the 16 estimates of H corresponds to a pair (a,b) of switch settings. To place them on a 4 × 4 grid observe that

    H_ab H_cbᵀ = O A_a A_cᵀ Oᵀ

recurs four times as b varies. With different second settings there is generically no repetition. Pick an arbitrary cell 0 and find the cells in its column by counting occurrences of H H₀ᵀ among all 256 quotients. Use Frobenius distance 0.2 as the matching radius. Applying this trick to the transposes gives its row. The four left factors L = H H₀ᵀ from its column and the four right factors R = H from its row now reproduce all 16 cells as L R. Verify one-to-one placement, then fit both sets by alternating polar projections. A common orthogonal change between L and R is immaterial.

For each unpaired first-monitor record S, select the other record T and reference pair H maximizing the Frobenius inner product of S H and T. Among the public records the minimum winning score exceeds 7.5 and the highest second choice is below 2.81. Verify that every record is used once and that pair occupancies agree. Refit H in each cluster with all records and repeat the grid assignment. Refine every U by projected gradient steps on the joint residuals sym(U) − S and sym(U H) − T. Then U L is O K times a constant orthogonal matrix. Multiplication by the transpose of U L for the origin (where K = I) leaves O K Oᵀ.


### Assign modes and recover the four banks

All matrices here can be expressed in the common O basis. Suppress that conjugation. The labelled axes give F_i = K(i,0) = L_i W_i and G_j = K(0,j) = V_j Z_j. In particular G₁ and G₂ are V₁ and V₂. For j = 1 or 2,

    F_iᵀ K(i,j) = W_iᵀ V_j W_i.

A conjugate has the same power traces as the original. For each i > 0 match a remaining sample to each of these two identities. Require the first trace error to be under 0.1, then score the largest difference in traces of powers 1 through 8, dividing each by its exponent. The assignments must be distinct. The pair of simultaneous conjugacies determines W_i as explained below. Then L_i = F_i W_iᵀ.

For j ≥ 3 the remaining samples use i = 1 or 2. Now

    L_iᵀ K(i,j) G_jᵀ = V_j W_i V_jᵀ.

Use cyclic invariance of trace to match the matrices by powers as before. Across both rounds the maximum winning score is below 0.0012. All competing scores that passed the first trace screen exceed 0.26. Rejected candidates already failed at 0.1. Each sample is used once. Conditional on small enough errors in the preceding matrix estimates, these comparisons separate the labels. Recover V_j by the second set of simultaneous conjugacies and set Z_j = V_jᵀ G_j.

To solve Q B Qᵀ = B′ and Q C Qᵀ = C′, order the complex eigenbases of B and B′ by phase. For simple eigenvalues, Q is diagonal in those matched bases, with a unit complex multiplier per eigenvector. In the same bases the entries of C and C′ differ by corresponding ratios of those multipliers. Where the entries are nonzero they therefore constrain relative phases. A connected support graph fixes them up to a common phase. Reality reduces this to a sign, and the positive determinant resolves the sign in odd dimension. Form the entrywise product of the transformed C′ with the conjugate of the transformed C. Use the leading eigenvector of its Hermitian part to estimate the phases. In exact data, assuming the support is connected, this Hermitian matrix is a diagonal unitary conjugation of a symmetric doubly stochastic matrix with nonnegative entries, so its leading eigenvector is exactly proportional to the unknown phases. Refine by repeated polar projection using both conjugation relations and their transposes.

These four banks give the transfer even at the 4,096 unswept modes.

## Recover the spatial mode bases from the calibration images

The [calibration exposures](axis_bench.py) send light through a mode sorter and its inverse with a pass mask between them. Illuminating input port c and detecting at r measures the squared amplitude of that projector entry. Three incoherent contributions add in intensity. The detector multiplies by a spatial gain before a square-root readout. The [inverse](../solution/axis_modes.py) uses only the two recorded images for this step.

### Infer the common pixel gains

Divide the recorded values by 120000 and square them. Write Dₐ for the entrywise square of the amplitude projector Fₐ. A mask passing p modes satisfies

    Dₐ = Σ_k (u_k ⊙ u_k)(u_k ⊙ u_k)ᵀ
         + 2 Σ_{k<l} (u_k ⊙ u_l)(u_k ⊙ u_l)ᵀ,

where k,l range over the passed modes and ⊙ is entrywise multiplication. Thus Dₐ is positive semidefinite of rank at most p(p+1)/2. A block combines three such matrices with positive weights. Since p is 4 or 5, the resulting matrix before the gain has at least 22 zero eigenvalues. This also holds after any invertible diagonal congruence.

Estimate a symmetric inverse gain with fixed unit diagonal. Minimize half the sum of squares of the lowest 22 eigenvalues over all 54 corrected blocks by L-BFGS. Start at all ones and scale each free parameter by the root mean square of the corresponding observed entries. The matrix gradient for a block is V diag(λ) Vᵀ for its 22 lowest eigenpairs. Multiply entrywise by the raw observation, sum over blocks and account for the two symmetric entries per variable. The public fit attains an objective below 4 × 10⁻¹⁰. The diagonal convention intentionally leaves a common scaling on both sides of every matrix. In exact data the correction H_rc = √(d_rr d_cc) / d_rc leaves diagonal factors t_r = √d_rr.

The independent check also tests the local rank of this fit. For each corrected block Y and a numerical null basis V, a perturbation tangent to the fixed-rank manifold satisfies Vᵀ δY V = 0. Stack the upper triangles of those matrices with δY equal to Y multiplied entrywise by a common symmetric relative gain perturbation of zero diagonal. Scale each input coordinate by the reciprocal norm of its 54 measured coefficients. This gives 14,412 equations for 2,211 entries. Both instrument trials had smallest singular value above 0.11 and largest below 0.52. This tests local conditioning of the estimated gain constraints. It gives no guarantee that a distant solution is excluded.

### Resolve the echoes

For each axis, recover block ranges using eigenvalues above 0.00001. Observed ranks are 40 or 45, the maxima allowed by their three masks. The ranges of the individual corrected intensity matrices within each such block therefore form a direct sum. Two blocks of rank 45 must intersect in at least 23 dimensions even without a shared mask, so comparing pairs alone can be misleading.

Instead check all triples of blocks. A vector common to three ranges is an eigenvector of the sum of their orthogonal projectors with eigenvalue 3. Each mask occurs in exactly three blocks, yielding a common subspace of dimension at least 10 or 15. The public files give exactly 27 triples with eigenvalues above 2.9999 of these multiplicities. For every other triple the tenth largest eigenvalue is below 2.984. This identifies the 27 occurrences in the assumed model.

Each triple gives the range of an individual matrix and its relative exposure weights. For an orthonormal basis B of the intersection, restrict the pseudoinverse of each corrected block Y_b to this range. The matrices Bᵀ Y_b⁺ B are proportional to 1/E_ba. Indeed factor Y_b as C Cᵀ with C the concatenation of the three full-rank thin factors scaled by square roots of their weights. The direct sum implies C has independent columns. Thus C⁺ B uses only the columns of mask a, scaled inversely by √E_ba. Its Gram matrix gives the stated restriction. The smallest trace identifies the unit coefficient and therefore the mask label. Trace ratios give the two smaller weights.

Undo this mixing by inverting E. Refine the 54 echo coefficients against the rank constraints of the recovered matrices. In the unmixing D = E⁻¹ Y, suppressing the diagonal scaling for now, the derivative of D_i with respect to E_uv is −(E⁻¹)_iu D_v. Project these derivatives and D_i onto its estimated nullspace on both sides and solve the joint linearized least-squares problem three times. The remaining pixel scale is recovered by

    t_r = ½ Σₐ √Dₐ[r,r].

In this formula the scaled Dₐ has diagonal t_r² Fₐ[r,r]². Every mode occurs twice and the bases are orthogonal, so the sum of the projectors is 2 I. Remove the diagonal factors from the estimated matrices.

### Restore the spatial polarities

Each mode k is common to exactly two masks. Their intensity ranges intersect along u_k ⊙ u_k by the expansion above. Check that each intersection has one dimension by the gap at 2 in the sum of its two range projectors. Normalize the shared vector to sum to one to obtain the squared magnitudes. Small negative estimates are set to zero before taking square roots.

For a pixel pair (r,c) in mask a the ideal intensity is

    (Σ_k ε_k |U[r,k] U[c,k]|)²,

where ε_k is the sign of U[r,k] U[c,k]. Joint reversal has no effect, leaving at most 16 choices. For generic nonzero entries the remaining sums are distinct. Select the closest prediction. For any two co-occurring modes k,l the resulting products ε_k ε_l across all pixel pairs ideally form a rank-one sign matrix. Its leading eigenvector, weighted by the square root of the product of contributing magnitudes, estimates sign(U[r,k] U[r,l]) for every row r up to a common sign per mode pair.

Compare each pair against a single well-observed row. This removes the unknown pair sign at the cost of a fixed sign convention on each column. The graph joining modes that share a mask is connected. Synchronize the pair estimates in each row by the leading eigenvector of the weighted adjacency matrix, fixing column zero positive. In exact data this is a diagonal sign conjugation of a connected nonnegative symmetric matrix. Its leading eigenvector therefore has the desired relative signs. Alternate with a weighted vote for the common sign of each mode pair. Column signs cancel between the forward and reverse spatial transforms.

Finally refine the mode entries and the echo weights jointly against root-intensity errors. Fix column zero, then orthogonally project the remaining columns into the mean-free subspace and take the thin polar factor. Applying the recovered spatial bases to F M Y, inverting the channel transfer at each spatial mode and synthesizing the spatial images now recovers the delayed 35-channel field up to a single orthogonal basis O. Whiten the channel covariance for conditioning. This is another constant change of basis.


## Separate the delayed modes

The vertical and diagonal delay banks are orthogonal on the full spatial grid. Their inverses use the same projectors and reverse the respective shifts. Three straight and three diagonal delays allow only 16 inverse offsets. For a target pixel (r,c), collect the recovered modes at (r+i+j,c+j), where i and j independently range from 0 to 3. These 560 rows form the matrix W. Each centered source image is a linear combination of rows of W.

The counts are sparse and asymmetric. Use this to propose directions in the row space. Whiten that space to F with F Fᵀ = n I. For a unit vector a, write y = aᵀ F. Iterate the following fixed-point update and normalize after every step.

    a ← mean(y < 0) a − F min(y,0)ᵀ / n.

This update uses the negative half-wave contrast. Its Gaussian contribution cancels in expectation. To favor the more numerous central paths at the beginning of the search, weight each offset by the 0.46 power of its relative path multiplicity. The multiplicity is binomial(3,i) times binomial(3,j). Remove the weighting after 25 of 38 steps. Propose integer images by scaling the projections by √(2500/n), restoring the DC level and rounding to nonnegative integers. This scale is motivated by an approximate Poisson marginal. The actual sources may have dependencies. Alternate projection onto the count grid and the affine signal subspace. Keep distinct rows with total 2500 whose maximum distance from their reconstruction in the full window space is less than 0.025 count. This is an internal fit check. Every count in a retained candidate is unambiguous under nearest-integer rounding at that fit.

### Use recovered rows to constrain all remaining channels

A window method alone can produce repeated copies of easy sources. Exploit the orthogonality of the physical transforms to reduce the search space. Let hᵢ(a) be the 35-entry row giving the coefficients of a recovered image i at window offset a. A single change of mode basis relates all hᵢ to the filters of an orthogonal convolution. Consequently one positive-definite metric E gives

    Σ_(a−b=d) hᵢ(a) E hⱼ(b)ᵀ = 1 if i = j and d = 0, and 0 otherwise.

These are exactly the coefficients of the product of the inverse transfer with its spatial adjoint. Estimate E from up to 15 known images, using every pair and every relative offset. This is linear in E. For each missing row the same relations against every known row now form a **homogeneous linear system in the missing coefficients**. Search its numerical nullspace with the same count and subspace tests. Require 35 independent solutions. The algorithm uses a deterministic stream of starting directions. No scene data, hardware matrices or simulation seeds are available to the inverse.


## Why integer recovery can identify a unique set

The following is a **conditional noiseless result**. Suppose the exact 560-dimensional window space has been determined. The hypotheses on the count images can be checked with [check_mix.py](check_mix.py). Under these hypotheses, for almost every choice of the continuous projector orientations, the only nonnegative integer images with total 2500 in the recovered affine space are the original 35 images. This identifies the set. The order of its members is resolved by the rest of the experiment.

### 1. Rational images in the exact window space

Use the straight and diagonal unit delays as a coordinate basis on the periodic grid. Write X for the 35 original centered images. Assume the 1,715 rows consisting of these images shifted by every element of {−3,…,3}² are linearly independent. Every row of W is a combination of these shifts. The 560 rows of W are independent for every projector setting. Indeed the 35-channel delay transfer is orthogonal at each spatial frequency. A combination of the 16 shifted copies which vanished would, by the 1,715-row condition, annihilate this transfer as a polynomial. Multiplying by the inverse transfer leaves only the zero coefficient polynomial. The unknown constant basis change has no effect on the row space.

Consider a fixed rational vector z outside the span of X. If it is outside the span of the 1,715 rows it cannot be a row combination of W. Otherwise its representation has a nonzero coefficient on some **nonzero shift** of a particular input channel. To see that some settings exclude this coefficient, take all six projectors diagonal. Assign that channel either to the straight-through path in every bank or to the delayed path in every bank, respecting each rank by assigning the other channels arbitrarily. The accessible shifts of this channel then lie either in {−3,…,0}² or in {0,…,3}². Their intersection contains only zero. At least one of those two settings excludes z.

Membership of z in the row space requires all 561-row minors of W augmented by z to vanish. We may use the modes in their physical basis in this argument. These minors are polynomials in the projector entries, and the example above makes at least one of them nonzero. On the connected product of the fixed-rank real projector manifolds this is a nontrivial real analytic equation. Its zero set has measure zero for continuously drawn orientations. The countable union over rational z still has measure zero. Thus generically **every rational vector in the window space lies in the span of the original unshifted centered images**. The converse inclusion of that span follows from the inverse filter.

### 2. An integer image in this span must be one of the original images

Let U be the 35 × n uncentered count matrix and X = U − μ with μ = 2500/n. Consider an uncentered nonnegative integer image y with sum 2500 and y − μ = a X. Differences of columns give integer vectors a D for every 35 × 35 matrix D formed from differences of columns of U. Multiplication by the adjugate shows that det(D) a is integral. The code computes exact determinants of such matrices until their greatest common divisor is one. This proves every entry of a is an integer.

Since X has zero row means,

    aᵀ = L yᵀ,    L = (X Xᵀ)⁻¹ X.

The same identity holds with any L′ satisfying L′ Xᵀ = I and L′ 𝟙 = 0. Every entry of a therefore lies between 2500 times the smallest and largest entries of L′. The interval checks below give a strict lower bound greater than −1 and a strict upper bound below 12. Hence every entry of a is in {0,…,11}. Finally y = a U + μ (1 − Σ aᵢ) must be integral. The integers 2500 and 4489 are coprime, so Σ aᵢ is congruent to 1 modulo 4489. Its maximum is 385. Exactly one entry must be 1 and all others must be 0.

### 3. Finite checks

For an uncentered count matrix U (including the larger matrix of shifts when testing independence), form the integer Gram matrix

    G = n U Uᵀ − 2500² 𝟙 𝟙ᵀ.

Choose any integer approximate inverse P scaled by s = 2⁴⁰. The script uses a floating inverse only to propose P. Check e = ‖P G − s I‖∞ < s using the maximum absolute row sum. This proves invertibility. For the smaller matrix let Z = P (n U − 2500). Then L = (P G)⁻¹ Z and each entry differs from Z/s by at most

    e max|Z| / (s (s − e)).

This follows from the geometric series in the residual divided by s. In particular max|L| ≤ max|Z| / (s − e). Some entries of the minimum-norm L are too negative to exclude a coefficient of −1 directly. For a tighter bound, clip Z/s from below at −0.75/2500 and round to multiples of 1/h with h = 2²⁴. Subtract the exact row means to give R and put

    A = I − R Xᵀ,    L′ = R + A L.

This restores the two identities for L′ exactly. Each entry of L′ lies within ‖A‖∞ max|Z| / (s − e) of its corresponding entry of R. All comparisons use the integer numerators of R and A at scale n h. For the public field the certified coefficient bounds are stricter than −0.786 and 5.679.

The script bounds all dot products by sums of absolute magnitudes before computing them with exactly representable double-precision integers. Final interval comparisons use Python integers. It checks these conditions from the count images without requiring knowledge of their channel order.

### Scope of the guarantee

The general-position statement uses a continuous instrument model. It does not certify that every finite-precision orientation is generic, that every nonlinear fit is globally unique, or that every nearby perturbed subspace preserves all rational intersections. For the actual rounded observations, the end-to-end reconstruction and independent installation comparisons provide numerical evidence. The device's setting and latent mode coordinates need not themselves be uniquely observable.

## Independent experiment

Run `python -B authoring/check_mix.py` from the task directory. The script builds a separate set of 35 random count images with 2,500 events each, checks the discrete hypotheses and generates two independent instrument settings. For each it adds uniformly sampled errors up to 0.0002 intensity unit at every display pixel and calls the inverse without the true images or hardware settings. Only after recovery does it compare the sets. All 35 images matched in each run. The largest discrepancy between a fitted count image and its integer values was below 0.0023 count on the development host. The same script estimates both spatial bases and the four banks from calibration images. Only then does it read the generating settings to compare the bases and all 4,489 channel transfers. The largest spatial basis element error was below 0.000009 after allowing independent signs of the columns. After a single joint change of channel basis, the worst Frobenius error divided by √35 was below 0.0005 over both runs. To run only the finite checks on other count stacks, pass the corresponding NumPy array files as command-line arguments.
