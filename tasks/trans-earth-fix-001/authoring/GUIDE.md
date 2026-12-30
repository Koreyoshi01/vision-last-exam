# Restoring the Earth images

## Input photographs and simulated instrument

The [renderer](earth_readout.py) models a bundle of small image guides. Each guide preserves its own patch but the bundle ends can have different layouts. The calibration procedure probes the input face with five interfering plane waves, taking one power sample at each tile center. Horizontal and vertical triplets of these samples enter separate balanced amplifier networks. Their responses include charge at two earlier ticks, a quadratic correction and independent frame-buffer locations in different banks. This is a controlled simulation. Only the original Earth pictures and their telemetry are NASA EPIC data.

All eight source JPEGs have three components with 1 × 1 sampling factors, i.e. 4:4:4. One minimum coded unit comprises one 8 × 8 block for each color component. The renderer reads the baseline entropy stream, reorders whole units, writes the DC differences for the new order and retains the original AC codes. It supplies DC code tables allowing every required difference size. Quantization tables and the quantized coefficients of every block are unchanged. No chroma upsampling crosses a block boundary. The build compares all decoded samples of the new files with their corresponding source patches. This particular operation preserves exactly the input pixels used for the bright-arc convention. The range study uses ordinary input photographs.

## Recover the two calibration sequences

The [decoder](../solution/earth_decode.py) uses a common temporal subspace. Expanding the power of five waves produces a spatial constant and ten pairs of cosine and sine components at the difference frequencies. Thus the ideal calibration matrix has rank at most 21. Mixing triples by invertible matrices preserves its row space. Temporal centering removes the static amplifier offsets.

1. **Order the banks.** For each bank, temporarily ignore charge distortion. Center each trace in time, form the leading 21-dimensional temporal projector and sort each row of that projector independently. A permutation of ticks conjugates the projector by a permutation matrix. Sorting removes the column permutation, leaving one feature vector per tick. Match each bank to the first by minimum-cost assignment. Update the reference features by the median over aligned banks and repeat. Verify each recovered row assignment by comparing the full projector rows once columns have also been registered. This first step uses empirical separation in the presence of distortion.
2. **Estimate charge responses.** Center four terms in time at each tile. These are the recorded charge relative to its midpoint, the two charge differences and the scaled squared charge. A linear combination with coefficients (1,f,g,k) gives the centered ideal signal up to rounding. Start at the mean response and alternate estimates of the common temporal subspace with discrete least squares over the twelve coefficient choices at every tile. Require a fixed point. For each trace subtract its recovered dark reading and keep the 41 illuminated ticks.
3. **Match the two sets of flashes.** Both sequences now span the same ideal temporal row space up to a permutation of flashes and positive diagonal column scalings. Take a 41 × 21 matrix of orthonormal columns spanning each measured row space. Determine a positive row scaling so the orthogonal projector has constant diagonal. The code alternates QR decomposition and row normalization, retaining the scale applied to each row. In the exact case, when this balancing is unique up to a common scale, the two balanced projectors agree up to simultaneous row and column permutation. Match their sorted rows and require a bijection. Scale the original signals by the inferred factors and permute into a common flash order.
4. **Undo the two amplifier networks.** At an output tile take the three temporal traces from its horizontal triplet and the three from its vertical triplet. The two spans have the tile's own light curve in common. Use the first pair of principal vectors, aligned in sign, to estimate this common direction. Across the public readout and the second instrument below, the largest singular value of the cross-product of the two orthonormal bases exceeds 0.9999997 at every tile, and the second stays below 0.996. The resulting signal is known up to one scalar per tile and a common rescaling of each flash.

## Determine the input grid

Keep the 21-dimensional signal subspace and alternate column orthogonalization with normalization of each tile vector. In the ideal model the Fourier columns on the complete grid are orthogonal and have equal row leverage. The true row scaling is therefore a balancing solution. The remaining signs of the tile vectors disappear on taking absolute inner products. For a displacement d the ideal balanced inner product in absolute value is

    |K(d)| = | |Σₐ exp(2πⅈ qₐ · d / 135)|² − 4 | / 21.

The five diagonal terms in the squared modulus all give the same constant. Subtracting four leaves one constant and twenty distinct nonzero frequencies. The solver uses the measured inner products directly. It needs neither the unknown q values nor the pulse amplitudes.

For a check after construction, the input frequency pairs in this simulation are (−9,−27), (−60,−2), (2,−49), (26,−9) and (−57,−45). They were selected for separated peaks. Evaluating the formula on the 135 × 135 grid gives the following largest off-origin values, one representative per opposite pair.

| Displacement | Absolute correlation |
| --- | ---: |
| (103,70) | 0.967933 |
| (93,22) | 0.949832 |
| (61,92) | 0.932863 |

In an author-side comparison of all tile pairs with the ideal kernel, the largest absolute discrepancy was below 0.00061 on the public calibration and below 0.00047 on an independent draw of the electronics and guide map. Both are smaller than half of either gap. Conditional on this error bound, the strongest four neighbors recover the first two undirected displacement pairs. Their determinant is −4244, relatively prime to 135. They form a basis of the periodic grid.

Use the two edge colors to walk two 135-cycles from the first marked tile. Choose either direction on each. Complete a new square by intersecting the two candidate neighbors of the tile above with the two candidate neighbors of the tile to the left, taking the respective edge colors. The code requires a singleton at every step, verifies both wraparounds and checks all 18,225 positions and every edge. In the resulting coordinates the other two alignment marks give the increments for one physical row and one physical column. These pins remove the arbitrary choice of axis directions. This finite grid argument is conditional on the recovered neighbors. The preceding subspace fits and balancing steps are numerical.

## Cross-checks

Run `python -B authoring/check_guide.py` from the task directory. [The check](check_guide.py) recovers the public map using only the two mosaics. It compares the arrangement and detector settings with the forward model, then checks the decoded BGR byte digests against the eight original pictures. It also repeats the calibration using another bundle and electronics, including 18,220 changed tile positions. In each experiment all 162 bank orders, 36,450 response triples, 41 flash associations and 18,225 tile positions agree with the simulation. The two wavefront geometries are the same in these tests. Neither the installation record nor the original image digests enter the solution.
