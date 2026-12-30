# Recovering the two sky fields from optical measurements

This controlled simulation represents a two-head navigation instrument. A point contributes a complex phase ramp on each arm. For mutually incoherent sources the visibilities add. Each coupler mixes three taps from each of the two independent fields. Each correlator tile mixes the four complex correlations and their conjugates. The correlator samples about 63% of the baselines. A spatial relay followed by a beam shaper mixes the station outputs on each arm. The resulting detector pictures have no visible mask of missing baselines. Calibration uses laboratory exposures of correlated light on the same relays and a separate pilot pattern through the camera optics. The model is idealized. It includes sampling, foldover, unknown gain and phase, and integer readout, but no atmospheric effects, shot noise or finite integration time.

## Two calibration planes

For each of the four complex component planes the measurement is T = (W₀ H₀) M (W₁ H₁)ᴴ. The lamp tap precedes W. [The analyzer derivation](ANALYZER.md) explains how to identify the amplifier networks and register the clocks, estimate the nonlinear charge memory, recover the spatial scan and remove its phase carrier. This gives eight normalized coherence matrices per arm, each with an additional phase from the local oscillator at the laboratory tap. The independent [polarimeter survey](SHAPER.md) determines W in each arm.

## Remove the optical path offsets

[The registration routine](../solution/screen.py) starts from the eight complex matrices after restoring their unit diagonals. Write Fₖ = Dₖ Cₖ Dₖᴴ with Dₖ diagonal and unitary. The magnitudes are independent of Dₖ. Center them across the eight shots and use their inner products to propose four mutual nearest-neighbor pairs. Complementary exposures share the same coherent modulation with opposite signs. The modulation has appreciably more energy than the common background in this optical setup, so the magnitudes tend to agree.

For a proposed pair i,j, estimate the relative phase of each port by taking the phases of the principal eigenvector of the matrix with entries −Fⱼ[r,s] conj(Fᵢ[r,s]). Apply the correction to j and form the sum. This approximates a common reference in i's coordinates. Align the four sums to the first sum by another round of principal eigenvector estimates, this time with a positive sign.

Jointly refine seven sets of relative phases and four sets of power angles by minimizing the four-pair residual described below. Multiplication by a row phase has a derivative equal to the signed imaginary unit times the row. Combine those derivatives with the power derivatives and solve a real 11 × 11 normal system per port, damping each update by a factor of 0.81. This simultaneous update uses the current values at all other ports. Recover phase differences relative to port 0 and shot 0. The displacement at port 0 is known.

For each other port the measured phases in cycles are (Bₖ − B₀) · p modulo one, k = 1,…,7. Use the first three such differences to enumerate integer lifts whose implied displacement lies in the allowed box, expanded by 0.001. For each lift compute the maximum distance to an integer for the remaining four equations. On the public images the winning errors are below 0.000026 cycle and every other error exceeds 0.051 cycle. Fit all eight phases after centering and apply the absolute phase correction. These numerical checks establish a well-separated choice conditional on the recovered relative phases. The resulting matrices are passed to the independent power fit.

## Recover a reference from complementary exposures

There is no independent-source exposure. A paired exposure has input covariance I + J, where J is a phase-weighted permutation interchanging the endpoints of each pair. Hence J is Hermitian and J² = I. The complement has covariance I − J. Before the lab normalizes each coherence measurement, these two outputs add to 2HHᴴ.

Form squared Frobenius distances between the eight measured coherence matrices on one arm. The opposite phase makes the two members of each complementary pair especially different. Select the farthest neighbor of each exposure. Check that the resulting assignment is mutual. In the public data every selected distance exceeds 959 and all other distances are below 485. This is an empirical proposal. The ensuing power and graph checks test it independently.

Label the two normalized measurements C₊ and C₋ in each proposed pair arbitrarily. As H has unit row norms, the two missing powers at each port are positive and sum to two. Parameterize the output standard deviations by √2 cos θ and √2 sin θ with θ in the first quadrant. For each pair p let Uₚ and Vₚ be the diagonal cosine and sine matrices. The matrices

    Bₚ = Uₚ C₊ Uₚ + Vₚ C₋ Vₚ

must all equal HHᴴ. Initialize every θ at π/4 and minimize the sum of squared deviations from the four-pair mean. The derivative with respect to one angle is supported on one row and its conjugate column. Centering the four residual matrices contributes the factor δₚᵩ − 1/4 to each block of the Gauss–Newton system. [The solver](../solution/relay.py) uses this structure to fit 960 real parameters per arm.

Write the resulting mean as LLᴴ by Cholesky decomposition. With Q = L⁻¹H, the whitened difference L⁻¹(Uₚ C₊ Uₚ − Vₚ C₋ Vₚ)L⁻ᴴ estimates QJQᴴ up to an overall sign for the pair. Q is unitary. The eigenvalues must be near ±1, so project them to those values. Exchanging the two pictures is immaterial to the following identification and phase recovery.

## Identify the source pairings

Each pair of physical matchings forms a single alternating cycle through all 240 ports. The product of two different matchings therefore has two cycles of length 120. Short alternating traces vanish for every pair and do not distinguish the order.

Instead consider products of three through six matrices, allowing repeated factors but omitting adjacent equal factors, including across the cyclic boundary. Rotation preserves trace, and reversing a product of Hermitian factors conjugates its trace. This leaves 141 products to test. If the corresponding permutation has no fixed inputs, the trace must vanish even with unknown phases. For each of the 24 assignments of the physical matchings, sum the squared trace magnitudes for products with no fixed input. Cancellations in other products do not enter this sum. Reversing the complementary pair order changes only a sign.

| Arm | Products with no fixed input | Lowest residual | Next lowest |
| --- | ---: | ---: | ---: |
| 0 | 79 | 0.00000191 | 42.72 |
| 1 | 84 | 0.00000119 | 30.39 |

## Recover individual spatial modes

Make a graph on the 240 inputs, with one edge color per pairing. The graph is connected in each arm. Traverse from vertex 0 and form closed walks from the tree paths and the remaining edges. A walk returning to 0 maps its coordinate vector to a phase times itself. In the measured basis the line through Q[:,0] is therefore invariant under every such product.

For twelve short returns form successive pairs of products A and B. The commutators AB − BA vanish on that common line, even though the two unknown phases need not coincide. Stack the commutators and use the least singular vector. For both arms the smallest eigenvalue of the resulting normal matrix is below 0.00000069 and the second exceeds 13. Following tree paths gives the other columns up to independent phases. Refine by averaging predictions from neighboring vertices after aligning each phase, enforce unitarity by polar decomposition and verify the four transformed pairings. This discrete and linear-algebraic check is conditional on the recovered normalized data and shot order.

The remaining column phases multiply the measured blocks by separable station gains. The conjugate part of the tile response transforms differently from its direct part. The aperture inversion estimates their relative phase before absorbing the residual station gains into the six-mode couplers. The recovered inverse times the known forward relay differs from a diagonal phase matrix by less than 0.000040 in Frobenius norm divided by √240 in both arms. This comparison is performed in [check_arrays.py](check_arrays.py) after estimation.

## From receiver blocks to points

First [invert the detector electronics](SENSOR.md) using the pulse readout. On each side of each detector plane, remove W by its adjoint and then invert H, using conjugate transposes on the right. Treat a block of Frobenius norm below 0.04 as unsampled. Across all 16 pictures the largest blank norm is below 0.0023 and the smallest retained norm exceeds 0.722. Each 2 × 2 block still contains the direct and conjugate contributions of the corresponding tile.

[The aperture derivation](APERTURE.md) describes how to align the tiles, recover the partially observed low-rank signal, separate the two heads and infer each group of point coordinates despite unknown six-mode couplers. Reapplying the fitted optical response, including both spatial transfers, gives a maximum discrepancy below 2.250 counts and a per-picture RMS below 0.496 counts.

The two event sets arrive without a channel label, without a known origin and with the same fold period on both axes. [The optical reconstruction](OPTICS.md) explains how pilot measurements identify the scan law, how a catalog search anchors the sky and how the ordered camera frames give relative twist.
