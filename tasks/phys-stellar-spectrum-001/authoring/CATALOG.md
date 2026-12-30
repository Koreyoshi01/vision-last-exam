# From 35 unlabeled projections to one catalog

This part uses the unordered set of integer count maps at the entrance to the image slicers and the two [calibrated steering tables](DEFLECTORS.md). The following argument is conditional on these integer inputs. It uses exact arithmetic in the 67-period grid. In particular, every nonzero scalar has an inverse modulo 67. Integer counts and profile heights retain their full values unless a formula explicitly reduces them.

## Find simultaneous projections in the presence of curvature

For a measured cell (c,r), a hypothesized table row k and curvature α give V = r − B[k,c] and U = c − A[k,V] − αV². Both steps are permutations of the pixel grid. The sum of (U,V) weighted by pixel multiplicity is 2,500 h, since every component of the source program sums to zero and the dispersion is linear at a fixed epoch. Division by 2,500 fixes both offsets for each hypothesis. Write w for the centered two-vector of indices.

Let P be the position at the input to the grating and Z be the spectral coordinate. For simultaneous settings j,k choose a nonzero row n perpendicular to dⱼ − dₖ. For every source,

    n Gⱼ⁻¹ wⱼ = n P + n dⱼ Z = n Gₖ⁻¹ wₖ.

Thus two one-dimensional profiles, each containing 67 integer totals, must be identical up to a nonzero rescaling of the bin coordinate. [Curvature search](../solution/curvature.py) examines every direction (1,m) at every table row and curvature, and the direction (0,1) at every row. The last direction is independent of α. Across 35 images there are 35 × 35 × (66 × 67 + 1) = 5,418,175 profiles.

For efficiency, form raw moments through degree eight of s − αV² + mV for s = c − A[k,V]. Expanding twice with the binomial theorem only needs the mixed sums of sⁱ Vʲ with 2i + j ≤ 16. The integer sums in the floating matrix products are bounded by 2500 × 66². Center the moments by subtracting the profile mean from the coordinate, working modulo 67. Under dilation by s, the centered moment Mₖ scales by sᵏ. Find the first consecutive nonzero pair among degrees 2 through 8 and take f = Mₖ / Mₖ₊₁. All Mⱼ fʲ are invariant. Profiles without a pair share one bucket. Sorting by this index discards no compatible pair. For each cross-image collision test all 66 multipliers against the **entire integer histograms**, retaining only exact equality.

Exactly 70 pairs match. Each has one pair of directions and one scale ratio. The graph consists of seven disjoint complete graphs on five vertices. Every epoch must realize all ten of its edges, so these groups are forced. All incident edges of each image agree on the selected row and curvature. Each of the 35 rows occurs exactly once. Four images have one incident edge with direction (0,1), in which case the remaining three edges pin α. Each edge supplies measured rows wᵢⱼ and wⱼᵢ scaled to give the same profile on the two centered maps.

## Identify each grating and recover the relative scales

Try every permutation of the five disperser labels in one group. For each pair use the same perpendicular nᵢⱼ at both ends, fixing its sign by the smaller label. For image i we seek a matrix Hᵢ that rectifies its measured indices. It must satisfy

    nᵢⱼ Hᵢ = cᵢⱼ wᵢⱼ     for all j ≠ i.

Three of the four directions fix Hᵢ up to scale. To see this, stack the first two perpendiculars as the rows of V and the corresponding measured rows as W. The solution has form V⁻¹ diag(c₁,c₂) W. The third direction can be normalized to c₃ = 1. Its equation says that multiplying n₃ V⁻¹ entrywise by (c₁,c₂) must give w₃ W⁻¹. Both entries of n₃ V⁻¹ are nonzero because no three of the prescribed displacements are collinear. The measured directions satisfy the same independence tests. Check the fourth row and record its multiplier.

The common profiles require cᵢⱼ = cⱼᵢ after adjusting the overall scale of each Hᵢ. Fix the first H, scale each of the other four using its edge to that vertex, then test all edges. Exactly one of the 120 assignments survives in each group. One nonzero scalar g remains for each epoch, multiplying both coordinates in all five maps of that epoch.

## Recover the missing shutter times and the seven scale factors

For one axis of P let d be that component of a grating displacement. The observed degree-k moment after the preliminary rectification is

    Σ (P + d Z)ᵏ / gᵏ.

The five d values are distinct on both axes, so interpolate in d up to degree 4. The leading coefficient is mₖ = Σ Zᵏ / gᵏ. The next coefficient divided by k is bₖ₋₁ = Σ P Zᵏ⁻¹ / gᵏ. The two axes give the same mₖ. The true spectral moment Qₖ = mₖ gᵏ has degree at most k in time, because each Z is linear. The unknown pitch and chromatic shifts cancel from this test.

[The shutter search](../solution/shutter.cpp) exhausts assignments of three different groups to times −1, 0, 14. At 0 the first entry of the first grating matrix is 1. As G = (g H)⁻¹, this gives g = (H⁻¹)₀₀. Enumerate the nonzero factors at −1 and 14. At each of the three anchors Q₂, Q₃, Q₄ are now fixed. Interpolate the quadratic through each set of three values and denote the results by B₂, B₃, B₄. With T(t) = (t + 1)t(t − 14), every continuation has the form

    Q₂ = B₂
    Q₃ = B₃ + a T
    Q₄ = B₄ + (b + c t) T.

For each remaining image group and eligible tick t, solve g² = B₂(t)/m₂. In this instance all m₂ are nonzero. Try both roots whenever nonzero roots exist. Each root yields the required a and b + c t by subtracting B₃ or B₄ and dividing by T. Group entries by a. Keep selections with one entry per remaining image group, four different times with two in each specified interval, and the four quartic residuals on a common line. This leaves 135 assignments of groups, ticks and scale factors on the public data.

## Resolve chromatic motion and pitch

For each assignment, write X for either axis of the true quadratic trajectory. Let F = 1 + f₁ t + f₂ t² and let w be the corresponding component of the chromatic shift. Then

    Σ X Zᵏ = F bₖ gᵏ⁺¹ − w Qₖ₊₁.

The left side is a polynomial in time of degree at most k + 2. Evaluating on seven ticks, this gives 3, 2 and 1 independent polynomial tests for k = 1, 2 and 3 respectively. Interpolate through the first k + 3 samples and check all remaining samples. As w vanishes at −1 and 0, the unknowns are the two pitch coefficients and five shift values for each axis. [Registration](../solution/registration.py) solves the resulting twelve linear equations. It skips inconsistent systems, checks that every consistent system has rank twelve and rejects zeros in F.

After rescaling coordinates by gF the grating reads p + (w + F dⱼ) Z. Using the spectral and mixed moments above, subtract the terms involving Z from the second moments of the first grating. The true sums of X², XY and Y² must be polynomials of degree at most four. Exactly one calibration survives. The recovered clock is (−13, −8, −1, 0, 3, 7, 14) and the pitch factors are (9, 32, 45, 1, 6, 42, 7). [A separate test](check_sky.py) changes the shutter times and compares a sample of the accelerated moment calculations to direct histogram sums.

## Enumerate physical trajectories

Each map now has calibrated coordinates and a known time and disperser. For every epoch t and spectral index z, test all 4,489 possible undispersed positions. Keep a position only when all five displaced positions have positive count. This gives, over all z, respectively 6,568, 6,622, 6,357, 6,511, 6,523, 6,408 and 6,694 possible spatial and spectral triples. There are only 2,500 sources. Matching peaks within any one epoch leaves extensive ambiguity.

Enumerate all 4,489 pairs (L,R), hence all spectral paths. Choose any surviving position at the implied line coordinate for each of the first three epochs. Three different epochs determine a unique quadratic per axis by interpolation. The [compiled loop](../solution/trace.cpp) rejects that path unless its extrapolations also belong to all four remaining sets. A doubled lookup grid at the fourth epoch avoids a remainder operation in the innermost loop. It stores copies of the same occupancy at translations of 67 along either axis. No candidate outside the tested sets can represent a real source, and every remaining candidate gives one tuple. The allocated output buffer raises a failure on overflow.

## Use multiplicities to prove uniqueness

[The reconstruction](../solution/motion.py) has 3,378 candidates. For each detector cell of each calibrated count map, let b be its measured count and k the number of remaining trajectories that hit it. Every trajectory can be used at most once, by the distinct-source condition. If k = b, every candidate hitting this cell must belong to the solution. Apply this simultaneously to all cells.

Exactly 2,500 trajectories are forced in one pass. Subtracting their contributions brings every count to zero and excludes the other 878 candidates. Check distinctness, the eight centering sums and all 157,115 counts by projection of the final catalog. This proves existence and uniqueness for the calibrated integer images. The independent comparison with the original source record takes place after the reconstruction.
