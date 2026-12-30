# Calibrating the two crossed deflectors

The deflectors share one two-axis control surface. Each of the 35 exposures uses a different row. A periodic beam scan measures both commands at each cell using their two quadrature responses and the beat terms between them. A scrambled imaging bundle preserves a site's time series across the 128 measurements but loses its position. The scan contains 127 shifted images and one reference. [The inverse](../solution/surface_scan.py) uses only the recorded mosaic. It estimates local phase increments numerically, then solves the discrete registration exactly given those increments.

## Estimate the phase increments

Consider a single site. Its 128 measurements are four-component real vectors. Temporarily neglect the beat terms and electronic memory. The readings then lie on an affine image of the product of two unit circles. Fit the two near-null quadratic equations in the vector components by taking the bottom eigenvectors of the Gram matrix of all fifteen monomials through degree two. For each fitted equation zᵀQz + 2bᵀz + c = 0, the center solves Qz = −b. Use both equations in the same least squares fit.

The two quadratic parts span combinations of two rank-two forms, one for each circle. Write the fitted forms as Q₀ and Q₁. For C = Q₀ + iQ₁, the noise-free matrix C⁻¹ conjugate(C) has two doubled eigenvalues. If one coefficient pair of the forms is proportional to (cos θ, sin θ), its eigenvalue is exp(−2iθ). This follows by changing basis to the two unit circles, where the two forms are scalar on each two-dimensional block. Group the eigenvalues into pairs and average the angles on the circle. For each value θ, the combination Q₁ cos θ − Q₀ sin θ cancels one block. Project onto its stronger two axes with scaling by square roots of absolute eigenvalues. Their polar angle approximates one phase, up to origin, handedness and swapping the two circles.

Refine both phases at all 128 samples using the full response including the four products and the four lagged readings. For fixed phases this is a linear fit with 13 regressors per port. For a joint Gauss–Newton step eliminate each sample's two unknown angular corrections by projecting out their local derivative directions. The remaining linear system has 52 response coefficients shared across time. Apply a small diagonal regularization for the arbitrary angle origins, recover the per-sample angular corrections and refit the linear coefficients. Restart difficult sites with perturbed phases, scoring by voltage residual alone. Using the rounded previous sample can introduce at most 0.072 additional count per component in the true equations, by the spectral norm bound on L and the unit bound on the norm of four half-count errors.

Subtract the phases of scan zero and express the results in units of 2π/67. This removes the origins. Round to the nearest integer and refit all four outputs with these increments fixed. On the public scene the largest distance from an integer step was below 0.013 and the largest voltage residual in the second fit was below 0.83 count. The refit also checks the three singular value ranges with small allowances for measurement error. The continuous fitting stage is a numerical reconstruction. It does not establish global uniqueness of a nonlinear least squares optimum.

## Recover detector positions and scan translations

All remaining arithmetic on the two commands is modulo 67. Spatial translations act modulo (35,67). At detector site x the pair of recovered increments for scan t has the form

    R_t(x) = [F(x + d_t) − F(x)] O_x,

where F is the pair of command maps, d₀ = 0, and O_x is one of the eight signed permutation matrices. Here x denotes the unknown physical address, and F and R are row vectors. For any pair of scans, form the difference of their increments. Replace each component by its unsigned circular distance from zero, then sort the two distances. This tag is independent of the local frame O_x.

The histogram of tags over all sites depends only on d_t − d_s up to sign. A common translation merely permutes sites. All nonzero translations fall into (2345 − 1)/2 = 1,172 such classes because both periods are odd. The histogram calculation produces exactly 1,172 distinct keys. Thus all classes are present and **equal histograms are equivalent to equal translations up to sign**. This is a check on the data. The generator chooses scan positions for full relative coverage before measuring any responses.

Choose a scan k with many pairs (a,b) equivalent to (0,k). Exclude the endpoints 0 and k. To choose the sign, require that (0,a) and (k,b) also have the same histogram. This forces d_b = d_a + d_k. Indeed the other possibility would require either 2d_k = 0 or 2(d_a − d_k) = 0, both excluded.

For each site x, concatenate the tags for (k,b) over these repeated steps. This vector must equal the vector for (0,a) at x + d_k. All 2,345 tag vectors on the latter side are different, so the lookup determines the neighbor permutation. The full signed increments on these same pairs then determine the relative signed permutation of the two sites. Exactly one of eight choices works at each site. Try steps in decreasing redundancy until the induced permutation visits the whole panel in a single orbit. For the public data the successful step uses twelve repeated pairs.

## Resolve the reference orientation

Start from an arbitrary site with a provisional zero pair and an identity local frame. Follow that orbit, accumulating signed increments and frame changes. Both must close exactly at the starting site. This recovers the whole surface and the reference image in orbit order, up to a common signed permutation, an additive pair and the physical location and step of the orbit.

For each of the eight common orientations, compare the difference of the first two reference values to every ordered pair of grid positions in the known reference. These positions set the origin and stride. The first value fixes the additive pair. Require the stride to traverse all 2,345 sites and check the entire predicted reference. One choice survives. Finally match each of the 127 transformed measurements against all possible translations of the recovered surface, requiring distinct translations, a zero first shift and exact equality at every site.

[The component check](check_deflectors.py) includes the public and replacement instruments and two additional independently generated scans. The [end-to-end check](check_optics.py) also compares all 4,690 inferred commands to the independently generated settings after solving for the star catalog.
