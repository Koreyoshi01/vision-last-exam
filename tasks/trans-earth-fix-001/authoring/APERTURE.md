# Recovering point clouds from the crossed apertures

The simulator in [bench.py](bench.py) uses two independently routed apertures. Each six-mode coupler combines both fields at a triplet of physical taps. The correlation product of a receiver pair has four complex components. A digital unit shared by 144 such pairs mixes those components and their conjugates. The only detector noise in this part of the simulation is rounding. The response matrices and missing blocks are unknown.

## Register complex gains and quadrature errors

After the [spatial inverse](TRACKER.md), each receiver pair supplies a 2 × 2 matrix or a blank. Blanks are recognized by their small Frobenius norms. Stack the blocks to make a zero-filled 480 × 480 matrix F. Before sampling and tile electronics, the correlation matrix C is a sum of one outer product per event.

A station phase uncertainty after spatial calibration multiplies the measured vector of four complex components by λᵢⱼ = uᵢ vⱼ, with both factors of unit magnitude. Write s for this measured vector as a row, and z for the corresponding row of C multiplied by the same λᵢⱼ. In a tile, the direct and conjugate responses satisfy

    s = z Lᵀ + 0.125 λᵢⱼ² bar(z) Rᵀ.

Here bar denotes entrywise conjugation. The direct term has minimum singular value at least 0.68 and the conjugate term has norm 0.125, so the map is invertible as a real linear map. Its inverse therefore has the form

    z = s A + qᵢⱼ bar(s) B,    qᵢⱼ = λᵢⱼ² = rᵢ cⱼ,

with complex matrices A and B shared inside the tile. The matrix of z blocks still has low rank. The unknown phase of each station in this matrix can be absorbed into a row of its six-mode coupler, but the phase on the conjugate term needs to be fitted.

[The inverse](../solution/tiles.py) starts with a unitary approximation to A on each tile and omits B. It concentrates the singular spectrum while preserving total energy. The fourth moment of the singular values is ‖F Fᴴ‖²_F, whose gradient under the real Frobenius product is 4 F Fᴴ F. Use the target

    D = S F − 1.85 diag(S) F,     S = F Fᴴ,

where diag(S) retains the diagonal only. The subtraction reduces the bias caused by each row correlating with itself. Its coefficient and iteration limits are empirical. Given tile values and targets as 144 × 4 matrices V and W, the best unitary right update is the polar factor of Vᴴ W.

For pilots use rank 36. For a sky exposure use the largest adjacent singular-value ratio among ranks 25 through 74. The lower endpoint follows from the event counts. The upper endpoint is a search setting for this instance. Alternate a low-rank projection, a tile fit to that prediction and an update on the sampled blocks. Initially fit only A by complex least squares.

The remaining residual e = z − s A is approximately proportional to qᵢⱼ bar(s) B. The 16 products formed from e and s without conjugation then have a phase-coherent component proportional to qᵢⱼ in each tile. To estimate r, form one feature vector per receiver row by concatenating these products across all columns. Compare the 12 rows sharing each tile band by a Gram matrix, remove the diagonal and take phases of the leading eigenvector. The column factors cancel when comparing products at the same column. Repeat transposed to estimate c. An unknown scalar phase for each tile band is absorbed by B.

Fit A and B together by complex least squares on the eight predictors [s, qᵢⱼ bar(s)]. Holding the fit fixed, correlate z − s A with bar(s) B. Given c, the updated rᵢ is the phase of the sum over j of these correlations times bar(cⱼ). Likewise update c given r. Continue alternating the low-rank projection, inverse fit and phase estimates and require a small residual. For forward checks use the inverse of the doubled complex matrix that maps [s, qᵢⱼ bar(s)] to [z, qᵢⱼ bar(z)].

## Separate the two heads

Write the completed matrix as X Yᵀ with r columns in the factors. A change of event basis X → X V and Y → Y V⁻ᵀ leaves this product unchanged. Each six-row group of the true X is an unknown invertible mixture of three steering rows from one field and three from the other. Multiplying the first field by one scalar and the second by another can be expressed as a six-row linear transformation within **every** group.

[demix.py](../solution/demix.py) solves for common maps T of the form

    P T = blockdiag(G₁, …, Gₙ) Q.

Use P = Q = X initially. For the calculation, orthonormalize the columns of P and independently orthonormalize the rows of each small block of Q. Call these normalized matrices U and Z. Because ‖G Z‖_F = ‖G‖_F for block-diagonal G, projection into the desired column space gives the contraction

    G → blockdiag_part(U Uᴴ G Z Zᴴ).

The eigenspace at one consists of the desired maps in local block coordinates. Compute leading eigenvectors without forming the dense operator. Undo the column normalization of P by triangular solution to obtain T. Require that the two best eigenvalues have deficits from one much smaller than the next deficit.

Of these two maps, take the one furthest from a scalar matrix. Its two eigenvalue clusters identify the two head subspaces. Transform Y with the inverse transpose of that same eigenvector matrix. Within a single head, rebalance the two factors by singular value decomposition and compress each six-row group to three rows. The fourth singular value of each group is checked against the third.

## Resolve the events within a head

For one field define E(u) by E(u)ᵢₖ = exp(2πⅈ uᵢ · pₖ / 1080) and D(d) by the diagonal of event phases at tap d. After compression the factors take the form

    A = G E(u) V,      B = H E(v) V⁻ᵀ,

where G and H now have one invertible 3 × 3 block per triplet. A single recovered row can mix three unrelated phases.

[The aperture layout](array_mount.py) has two useful symmetries. Within each arm a reflection matches 108 taps. Between arms a translation matches another 108 taps. Find these by counting the most frequent sums or differences of individual tap vectors. The matches split every participating triplet across two destination triplets. A fit between individual three-row groups would mix phases absent in their counterparts.

Construct a bipartite graph with one vertex per triplet on each side and one edge per matching tap. The 18 connected components each cover two triplets on either side. Joining the two groups gives six rows spanning the same six physical inputs, up to an unknown invertible change of basis and the common event transformation. Use six-row blocks for these fits only.

Let s_A and s_B be the two sums of reflected individual taps, and t the translation from arm A to B. Apply the block-map calculation with P and Q restricted to paired components. Use A and the complex conjugate of reflected A, then B and the conjugate of reflected B, and finally A and translated B. Each fit now gives a single map up to scale. With a bar denoting complex conjugation, these maps are

    R_A = V⁻¹ D(−s_A) bar(V)
    R_B = Vᵀ D(−s_B) V⁻ᴴ
    T   = V⁻¹ D(t) V⁻ᵀ.

The two products

    C_A = R_A bar(T) = V⁻¹ D(−s_A − t) V⁻ᴴ
    C_B = T R_B      = V⁻¹ D(t − s_B) V⁻ᴴ

are diagonal in a common congruence basis. Thus C_A C_A⁻ᴴ, C_B C_B⁻ᴴ and C_A C_B⁻¹ have common eigenvectors V⁻¹. [aperture.py](../solution/aperture.py) tries eight linear combinations and selects the largest minimum eigenvalue separation. A simple joint spectrum determines the event columns up to individual scaling and a common permutation. This argument is conditional on the recovered subspaces.

## Remove unknown triplet mixing

In one recovered triplet, column k now has the form zₖ = dₖ G eₖ. The scalar dₖ is unknown, and eₖ consists of three unit phasors. For every traceless diagonal 3 × 3 matrix Λ the matrix Q = G⁻ᴴ Λ G⁻¹ satisfies zₖᴴ Q zₖ = 0 for every event. Solve these linear homogeneous equations for the nine complex entries. The code checks separation between singular values seven and eight.

If the nullspace is two-dimensional, any basis Q₀, Q₁ spans precisely this family. For a well-conditioned combination Q of the pair, Q⁻¹ Q₁ has eigenvectors G. Invert this eigenbasis to obtain three phasors per event up to row gains, the common event scale and an unknown local permutation. Multiply the three rows elementwise. This removes the permutation and gives the phase of the **sum of the three tap vectors**, with a gain per triplet and a scale per event.

## Unwrap positions and check the observations

[The fixture](array_mount.py) balances the transverse coordinate of every triplet and constrains the longitudinal sum to multiples of 19. The products only measure one direction. Normalize each tap row by its value for the first event and reduce to unit magnitude. Ratios between triplet products on the same arm cancel the remaining per-event phase. Put (x,y) = (pₖ − p₀) / 1080 and let d be the difference of longitudinal sums divided by 19. Each ratio has phase d · (19x) modulo one cycle.

[The reconstruction](../solution/aperture.py) takes one moderate positive d and tries all d possible values of 19x modulo one, checks them against other baselines and refines the best fit with wrapped residuals. This leaves 19 possibilities for x and a continuous freedom in y.

Inside a triplet, a directed difference (a,b) between two physical tap vectors gives the observed relative phase ax + by, but there are six possible assignments to the demixed rows. For a moderate positive b and each candidate x and assignment, enumerate the b possible values of y modulo one. Test each pair (x,y) against both independent phase differences in several other triplets, permitting a separate permutation for each triplet. Retain a single survivor and refine over all triplets by alternating row assignment and robust linear fitting. Require small residuals. The full same-arm tap differences span the integer plane, verified by the gcd of the two-row minors. Thus after tap identification there is no extra period from the complete layout.

[events.py](../solution/events.py) builds steering vectors for both fields at the estimated coordinates and recovers initial couplers by the block-map calculation. It alternates least-squares updates of the two arms with analytic gradient steps on point coordinates at the full tap resolution. The displacement of a whole field from the chosen origin contributes only a diagonal unitary factor at the coupler inputs. Finally apply the tile responses, sampling mask and spatial relays and compare against the measured components. [The author check](check_arrays.py) also compares the recovered coordinates against the installation record after independent estimation.

The tile registration and missing-data recovery are numerical. The rank, eigenspace, phase, reprojection and independent geometry checks give evidence for this instance. They do not establish unique recovery for every possible continuous instrument or sampling mask.
