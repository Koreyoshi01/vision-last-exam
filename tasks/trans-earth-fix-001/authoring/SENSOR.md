# Calibrating the balanced readout

The instrument is an idealized fixed-point differential readout. The detector stores the real and imaginary samples in a common line buffer. Correlated subtraction gives differences between neighboring counters, with the initial value retained at each row reset. The three banks act on the resulting data cube. Each two-port stage uses a lifting implementation of a rotation. Without rounding the three updates multiply to a rotation with determinant one, so the network does not systematically amplify signal power. Each individual update translates one integer by a function of the other, and has an exact inverse. The network is used here to model the problem of recovering calibration from the output of a balanced, multiplexed instrument. The electronics are simulated and do not describe the actual NASA camera.

[The generator](sensor.py) injects a bipolar impulse pattern with a uniform duty cycle on each axis. It chooses connections that leave a number of independent input taps on both sides of each coupler. [The inverse](../solution/sensor_decode.py) reads only the specified pulse chart and the measured response to calibrate the electronics. Neither the star catalog nor the true sky data are used at this stage.

## Register the two scan counters

Write E for the input pulse tensor divided by 30,000. For each axis take its slices as row vectors. The three row Gram matrices are exactly 80 I, 60 I and 50 I respectively. This follows by checking the line occupancies of the supplied chart. In particular, the ordinary covariances provide no preferred orientation of the input axes.

If rounding is neglected, the network multiplies each axis by an orthogonal matrix. The bus permutations and polarities are also orthogonal and can be absorbed into these matrices. Therefore the output slabs would still be orthogonal if the two counters were aligned.

Choose the first stored slab as a reference. A common change of counter origins or directions can later be absorbed into the permutations. For each other slab try four direction choices. Compute its circular cross-correlation with the reference by a 2D FFT. Keep all shifts whose absolute inner product after dividing both arrays by 30,000 and the sum by 80 is below 0.0001. The true alignment on this instrument gives maximum off-diagonal magnitude below 0.000028. There are 12,727 alternatives across the 59 slabs after this first test.

Consider slabs in order of increasing number of alternatives and require the pairwise inner-product test against every previously placed slab. The first two yield 234 joint assignments. Adding a third leaves three. Adding a fourth leaves one, and this remains the unique assignment satisfying all tests. This is an exhaustive check at the stated numerical cutoff.

## Use a fourth-order statistic to recover the axis maps

For a given axis write Aᵢ for its matrix slices. Form the symmetric matrix

    Gᵢⱼ = Σₗ tr(Aᵢ Aₗᵀ Aⱼ Aₗᵀ).

A common left or right orthogonal transformation of the slices leaves the traces unchanged. If the slice axis is mixed by R, orthogonality in the repeated index l cancels that part of the transformation and the uncontracted indices transform G to R G Rᵀ. Compute this statistic for each axis of E and of the registered response scaled by 1/30,000. The minimum successive eigenvalue gaps for E on the three axes exceed 0.407, 0.143 and 0.316 respectively. The ordered eigenvectors thus give the three rotations up to signs in the ideal model.

Transform the two tensors to their respective ordered eigenbases. Without rounding, their elementwise product has the sign pattern of the three unknown sign vectors multiplied together, with nonnegative weights equal to squared coefficients. In any one unfolding, the row Gram matrix of this product is a nonnegative matrix conjugated by the corresponding diagonal sign matrix. Its dominant eigenvector gives the signs up to one overall factor, provided the positive weights connect the rows. Choose the product of the three overall factors to give positive agreement. Flipping two whole axes has no effect on the tensor. Refine each orthogonal transformation in turn with the other two fixed, using the polar factor of the measured versus predicted cross matrix. Three passes lower the scaled tensor residual norm from 0.784 to 0.034, rounded.

## Separate the physical stages

For each axis, work backwards through its rotations. A possible output pair and angle predicts two rows of the preceding transformation. Independent upstream connections reappear as zeros after the correct rotation is undone. For every pair and all six angles, count the increase in entries of magnitude below 0.0004. Require a strict best choice for each line and mutual partners. On this fixture each winner beats its runner-up by at least two entries. Undo the winning rotations in floating point and repeat. The remainder is within 0.000031 per coefficient of a signed permutation.

The inferred gates are still expressed in the output labeling. Conjugate them through the recovered signed permutation. A sign reversal at one endpoint negates the angle, as does reversing the two endpoints. Sorting by physical index is essential for exact integer reconstruction because the first and last lifting updates apply to the physical lower index.

## Determine the interleaving and undo every count

The ideal rotations on different axes commute. Their rounded implementations need not commute. To test each possible last axis, undo its last gate layer exactly on the integer measurement and continuously on the unrounded model. Select the candidate with smallest mean squared discrepancy. Repeat with the selected data and model. Whenever multiple axes remain, the best and next-best discrepancies differ by more than 0.013 squared count on the released response. Verify that all 460,800 pulse entries are recovered exactly. Apply the same inverse schedule to each sky and pilot image, then sum differences along rows.

[The author check](check_sensor.py) compares the inferred electronics to the installation after fitting. It verifies the order and all 914 individual paired rotations, the mapping and polarity of all 460,800 output addresses, and exact reproduction of the 7,372,800 saved counts across the sixteen images. A second independently wired reader passes the same checks, including recovery of all original input counts. The stage and schedule searches are numerical identification methods. Exact inversion for a given network and these instance checks do not establish global uniqueness of every possible network.
