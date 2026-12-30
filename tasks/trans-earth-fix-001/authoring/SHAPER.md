# From microscope pictures to the two optical stacks

The lamp measurements describe the optical transfer up to an intermediate plane. To apply those measurements to a star or pilot exposure we also need the fields propagated by both beam shapers. The 24 oblique micrographs in each arm interrogate the same cells as the on-axis science beam. The two modes of operation are idealized. In survey mode refraction between cells is neglected and the polarization rotates. In science mode scalar fields propagate through successive Fourier relays. A cell's physical setting controls both responses.

## Fit the lenslet images

A single ring has eight continuous fit parameters. Two specify its center offset, two give radius times cosine and sine of its angle, and one is the overall brightness. Each of three signed contrasts is added to a spot and subtracted from its opposite. This enforces the complementary readout of each analyzer pair. Use the nominal centers, radius 7.2, angle zero, gain 13,000 and zero contrasts to initialize a simultaneous fit of all 240 lenslets.

[The kernel](../solution/roses.cpp) accumulates the simulated pixel values and their derivatives. Up to nine 32 × 32 windows cover one pixel. With pitch 14, only lenslets within two rows and two columns of one another can share pixels. Store just the lower triangle of the normal matrix in blocks of size 8 × 8. [The Python driver](../solution/probe.py) solves each sparse Gauss–Newton step for all 1,920 parameters. This avoids having to assign overlapping spots to the nearest center.

Divide each fitted contrast by 0.985 times its gain to estimate the three displayed components. A local fit can rotate a hexagon through a multiple of 60°. Undo that change of origin using the small allowed interval of θ, rotating the six readings along with the spots. The largest final pixel discrepancy in the 48 public pictures is below 0.785 detector count.

## Identify the carousel and the integration windows

[The strobe inversion](../solution/strobe.py) concatenates all 480 three-component readings at each picture index after centering on 4095.5. The possible display rotations and reflections act on each triple as twelve signed permutations. For each pair of pictures maximize the normalized inner product over these actions. Consecutive pictures in scan order share two of their three terms, pictures two apart share one, and more distant pictures have disjoint windows. This suggests peaks near 2/3, 1/3 and 0 for weakly correlated illuminations. The observed scores above 0.50 give a single cycle of degree two. Its weakest edge scores 0.6218 and the strongest excluded pair scores below 0.371. The best relative port actions around the cycle compose to identity. Either direction of traversal works, as reversing a three-tick window changes which end is labeled. The arbitrary global port convention is absorbed into the fixed lenslet routing.

Let z_i be the **sum** of three consecutive triples, before averaging. Every third window partitions the cycle. Consequently each of the three residue classes of i modulo three must have exactly the same total. Round the estimated sums to integers and, when the totals disagree, try the possible common totals between the smallest and the largest rounded total. Each unit correction costs least at the entry nearest the corresponding rounding boundary. Select the least squared error. This changes two readings in arm 0 and nine in arm 1. The maximum discrepancy between the resulting integers and the measurements is under 0.640 in sum units. The fit, cycle inference and integer selection are numerical steps.

## Enumerate the missing components

Writing q_i for an instantaneous triple in registered port order gives z_i − z_(i−1) = q_i − q_(i−3). Hence we know every difference within each class. The linear integration operator has rank 22. For each of the three classes write the eight triples as x + d_i with d_0 = 0. The unknown integer triple x can be bounded by the sphere constraint. With h = 4095.5, each point x + d_i − h lies within √3/2 of a point on the sphere of radius h, so

    d_i · (x − h) = constant − |d_i|² / 2 + e_i,
    |e_i| ≤ h √3 / 2 + 3/8.

Subtract means and apply the pseudoinverse of the centered eight-by-three displacement matrix. Each coordinate error is bounded by the corresponding absolute row sum of the pseudoinverse times the bound on |e_i|. Enumerate every integer triple in this box and keep only those whose eight half-unit rounding cubes meet the sphere. Join the three lists using x₀ + x₁ + x₂ = z₂ and verify all 24 sums. This leaves 217, 17 and 6 lenslets with one, two and three histories respectively on arm 0. Arm 1 has 211, 27, 1 and 1 with one through four histories. Retain all possibilities through the next test.

## Enumerate paths without a large table

1. Generate the twelve possible analyzer conventions for every candidate history at each lenslet by trying the six starting ports in the two cyclic directions. Form a list of all distinct candidate triples in the observations, using the complementary readings for the three opposite spots.
2. There are 2²⁶ possible sign sequences for a single ray. For the first thirteen layers, tabulate the output polarization for each sequence starting at (0,0,1). For the last thirteen, tabulate the rotation matrices for each sequence. [The enumeration](../solution/stokes.cpp) applies each second-half matrix to every first-half vector, quantizes the three components and keeps just those triples that are in the list from step 1. Each matching path is stored as a 26-bit index. Quantization is performed in double precision.
3. A given orientation and handedness must work for **all** observations at a lenslet. Eliminate a convention if any shot has no compatible path. There is just one surviving history and convention at each lenslet. The finite checks are conditional on the integrated sums and later on the slope adjacency graph. If all available paths for a particular ray agree at a particular layer, its sign there is forced, even though the fiber endpoint and picture slope are still unknown.

## Find the grid of viewing directions

Let z be a ray's launch position and s its slope. At an unknown depth t the sampled cell is z + t s, reducing each coordinate by its grid period. Now every depth is coprime to 240. Different slopes cannot be identified by looking for layers at which one axis collapses. The microscope order is the same in the two arms. Depths, fibers, signs and analyzer settings are separate.

For two pictures A and B, the inner product of their ideal binary sign vectors over the 240 launch positions is the circular autocorrelation of the layer at t(s_A − s_B). Relabeling the 240 launch positions by the same fiber map does not change this sum. Each unoriented slope difference therefore has the same 52-component signature for all pairs with that difference, using both arms and all layers.

Use the forced signs with zero for ambiguous entries. This creates a noisy signature. Group the 276 picture pairs by Ward clustering into the 40 nonzero slope differences up to sign. The two unit axial differences are the most frequent, each with 18 pairs. The graph with those 36 edges has the degree distribution of a five-by-five grid missing its center. Pick a degree-two corner and a second corner at distance four. The graph distances to these corners give integer coordinates for each picture up to rotations and reflections. The code checks that the inferred coordinates cover precisely the 24 allowed slopes. This clustering is a numerical proposal. The following tests are conditional on its adjacency graph.

## Recover the hidden depths and fiber connections

For a unit slope difference along one axis and a layer l, consider all 18 pairs of pictures with that directed difference. If the ray at z in the first picture meets a particular cell, the second picture meets it at launch position z + t_l along that axis. Exclude every possible fiber-to-fiber shift with a forced sign conflict in any pair. A shift must be bijective. When a fiber has only one possible partner, that partner is forced. Remove its column and continue. Some layers alone remain ambiguous. For each axis at least one layer gives a completely determined permutation.

A step by a depth coprime to 240 generates all translations along that axis. Take powers of the determined permutation until it returns to the identity. The two orders are 15 and 16, so the axes can be identified. Test all powers against each layer's exclusions. Exactly one power remains at every layer on each axis. Check that the two generating permutations commute and generate the whole grid from lenslet (0,0). Lenslet (0,1) is the aligned endpoint for launch location (1,1), fixing the unit translation on each axis.

The resulting powers give two residues of each unknown depth, with one common direction sign still to choose per axis. Try all four sign choices and all permitted depths. Only one choice gives strictly increasing coprime depths below 120 in each arm. Both arms yield the same slope order.

## Recover the cells

With slopes assigned, each cell receives one ray per picture. A path proposing a sign must have support for that sign in all 24 incident rays. Its analyzer convention must also remain possible in all pictures at that lenslet. Remove unsupported paths, then recalculate support. Neither step can delete a solution consistent with the fitted readings.

| Arm | Initially forced signs on rays | Initial paths with analyzer choices | After one pass | Fixed point |
| --- | ---: | ---: | ---: | ---: |
| 0 | 129,602 | 7,435 | 5,760 | 5,760 |
| 1 | 129,074 | 7,480 | 5,760 | 5,760 |

A further pass makes no changes. The remaining 24 × 240 paths in each arm give exactly one path for each ray, one consistent analyzer orientation for each lenslet and one sign for each of the 6,240 cells. These checks also give a witness for the finite problem. Starting with the columns of the identity, apply the phase of each recovered layer followed by the unitary 2D Fourier transform. This gives W, whose conjugate transpose removes that stack.

[The independent check](check_shapers.py) compares the decoded settings against the forward model after the public images have been processed. It repeats the experiment with a second draw of cells and lenslet parameters. The camera reconstruction reads neither the seed nor the installation record.
