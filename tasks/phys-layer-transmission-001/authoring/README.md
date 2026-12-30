# Fiber-coupled polarization stack inspection

## Physical assumptions and provenance

This is an original idealized simulation. The English instructions with 162 JPEGs and 19 PNGs supply the entire observation. No people, external recordings, pretrained models or third-party data are included. The proposed media license is CC BY 4.0.

A patch acts as a half-wave plate with its fast axis at 45 degrees to the linear polarization basis. The coating swaps the basis states. We assume matched common phases, ideal polarizing splitters and a stepped delay plate. A mode-preserving fiber harness at each stage routes the resolved modes to new spatial positions and polarizations. Four forward traversals use the same eight film patterns and different harnesses. Measurements are sequential, with a single excited mode in each arm and ideal phase-preserving coupling at the end. Thus combining different paths into a common output mode does not require lossless simultaneous combination of all the orthogonal inputs. Series acquisitions inject the outgoing amplitude of one traversal into the specified mode of the next. No attenuation, finite aperture envelopes, inter-sheet diffraction, photon noise or polarization leakage is modeled.

Two equal amplitudes with phase difference 2π(A+1/12) give the normalized bright-port power in the question. A three-level camera drives a separate phase modulator, read with coherent point apertures within each port and incoherent sums between ports. The specified quadratic corrector, port tilts and cross terms are static. The detector measures Fraunhofer power at two wavenumbers. Native subpixel bias and spectral sampling are explicit. No information is stored in metadata.

The assembler draws 512 words using seed 8102395. There are 4,069 coated cells. The fixed relay loom uses 85271. Hardware, geometry guard, panel labels, plate order and detector pose use 55840, 7816, 51797, 1874 and 245015 respectively. The four-bank drivers use 29782. The calibration loom uses 8147623, with 781234 for the tension cycle, 92640517 for the absolute peak values and 20261231 for the mirror program. The preceding candidate mirror program 20261230 did not meet the public commissioning conditions. We tested the readout on an earlier calibration fixture before building a separate lot for this task. The stack is new. One pair of local patterns was indistinguishable under the main probes, so we designed the cross-mode sweep to include a discriminating observation. This is a designed instance.

The task uses methods and hardware from our earlier synthetic multipass optics and braid pilots, including the dial and pupil layout. It uses a different programmed loom from the separate two-stage fiber guide task. The final JPEGs reflect the separate lot. No production records, calibration answers or scripts are in the blind directory.

## Recovering the film stack

### 0. Reconstruct the harness from the 162 JPEGs

[Harness recovery and its checks](HARNESS.md) describes assembly, polarization inversion and calibration. With those estimates fixed the eleven taps give a known delay at every site and mode. The primary probes read every actuator address 14 to 18 times. All 41,472 fine mirror contacts contribute to the additive phase index J. The remaining analysis conditions on these discrete settings. The two stages refer to the same calibration cycle.

### 1. Measure the apertures and relays

The dial centers are fixed. Nearest-angle decoding is unique because permitted tip positions are more than 3.13 pixels apart and the localization error is below half a pixel. Check all 32 permutations. The measured maximum tip residual is under 0.190 pixel.

Use the colored centers to undo radial distortion and fit each planar homography. The cyan position gives the readout plate identifier. Round each white spot to its cell and use the direction of its residual for the local socket. The closest two permitted locations in a cell are 0.6 sin(π/8) apart, over 0.229 pitches. Distinct cells are separated by at least 0.40 pitches. The stated 0.04-pitch readout tolerance makes the assignments disjoint. The measured maximum residual is 0.015742. There are 8,396 usable holes out of 13,057 possible ray coordinates. Keep channels of different relays separate, even when their port numbers match.

### 2. Reconstruct the quantized powers and their correlations

One tile gives the nearest integer to 7776 P by summing all 1,296 native subpixels. Divide by 7776. The error in P is at most δ = 1/15552. The normalized inverse DFT preserves this worst-case absolute bound at each lag. The implementation adds 10⁻⁸ for numerical evaluation.

By expanding the squared magnitudes, the inverse DFT at a lag is a sum of complex phase differences over ordered pairs of holes at that lag, within each open port. The 46-sample grid folds positions modulo 46. Retain one representative of each opposite lag pair and exclude the four self-opposite lags. This leaves (46² − 4)/2 = 1,056 representatives. Each physically possible port consists of three local sockets (i,j,k) on panels L, M and R. The keyed L-R groups allow 8(6²+2²) = 320 triples per relay. For every triple, compute the exact counts of contributing hole pairs at each lag by circular autocorrelation of the aperture occupancy, counting multiplicities. Before the wiring is known, an upper bound must hold for every admissible connection.

For each lag and each allowed L-M combination, maximize its count over compatible R sockets. Maximize the resulting sum over 31 disjoint L-M matches across the relays. This relaxes the R uniqueness condition. Any exposure with fewer than 31 open ports can be extended by opening more of its own physical ports. The implemented assignment adds 33 dummy rows and columns to the 64 by 64 table, disallows dummy-dummy edges and prohibits links between different relays. The largest resulting bound is M = 643.

### 3. Jointly decode two spectral measurements

Write c = cos(π/8) and s = sin(π/8). For a correctly registered red and UV pair, their real correlation components take the form

```
R = A + B/√2 + cD + sE
U = A − B/√2 + sD − cE
```

Each summand has a phase index r modulo 16. Indices 0 and 8 contribute to A with opposite signs. Even indices outside the multiples of four contribute to B. Odd indices contribute to D or E. The two remaining indices, 4 and 12, have zero real part. Thus the coefficients are integers with total absolute value at most the hole-pair bound. The same equations hold for the red imaginary part and the **negative** UV imaginary part by substituting 4 − r for r.

The two errors are small enough to prove uniqueness. Twice the exact red value is an integer polynomial of degree at most three in t = 2cos(π/8), using basis 2, t²−2, t and t³−3t. The polynomial of t is t⁴−4t²+2, irreducible by Eisenstein at 2. A nonzero difference between such coefficient vectors gives a nonzero algebraic integer. Its four real conjugates correspond to harmonics 1, 3, 5 and 7. If the first two measurements allowed both vectors, those conjugate differences would be bounded by 4ε each, where ε = δ + 10⁻⁸. The other two are bounded by 4M each. The absolute norm would be at most (16 M ε)², strictly below one since 16 M ε < 0.662. A nonzero algebraic integer has nonzero integer norm. This rules out two different vectors.

The decoder implements a finite search. Map the two values to ((R+U)/2, (R−U)/√2). For a candidate D,E this leaves an unknown integer translation (A,B). Index the possible odd contributions on a unit torus. The query radius √3 ε plus a small guard includes every feasible candidate. After retrieving them, recheck the individual channel errors and the coefficient bound.

### 4. Recover pairing, registration and the shutters

For the inverse transform B of a recorded scan, the true correlation at lag (x,y) is

```
B[(y+γx) mod 46, x] · exp(2πi(αx+βy)/46).
```

This follows by substituting the recorded scan coordinates in the inverse DFT. For x = 0, the drift and column start drop out. Try every ordered pair of files and both row offsets. The same half-period shift applied to both offsets only changes signs on some lags, preserving the decoding tests and the pair-count parities. Search the first offset modulo 23 and the other modulo 46. The axis filter uses necessary conditions only. Exactly five disjoint ordered pairs survive. Along y = 0 try both drifts and both column offsets, again modulo the shared half-period. Combining both axes gives 32 joint hypotheses. Check all retained lags, including the imaginary components.

Let A′ be the constant coefficient from the imaginary pair. The parity of the number of contributing hole pairs is (A+B+D+E+A′) mod 2 because A′ counts the missing phases 4 and 12 with signs. The unknown three-panel wiring still has to be inferred. For each of 2,560 candidate triples, attach two vectors.

* The visible vector contains 1,056 hole-pair count parities.
* The other vector has 1,536 positions, one for each possible socket pair in each of the three panel pairs and eight relays. A triple marks exactly its three links L-M, L-R and M-R.

Eliminate the visible vectors over the binary field and carry the link vectors through the same operations. The rank of the observed columns is 1,056, and the rank of all latent link vectors is 1,104. The image of the visible dependencies on the link side has dimension 48. Therefore each observable has a 48-dimensional family of possible link vectors before enforcing physical socket constraints.

Project the 48-dimensional ambiguity onto the two-socket groups of the first two relays in sorted direction order. The projection still has rank 48. In one such group, no active port gives one configuration. One active port gives 2 × 8 × 2 = 32 configurations. Two give 8 × 7 × 2 = 112 configurations, since M and R sockets cannot repeat. Enumerating the 145² joint possibilities is exhaustive. The decoder lifts each candidate and tests its actual projected value. A cached necessary test on the third relay speeds this up.

In each setting, each socket can have at most one active partner per other panel. L-M and L-R must use the same L sockets and must reproduce the observed M-R links. Respect the R key and the cap of 31 open ports. Exactly one registration class per spectral pair survives. The union over the five settings consists of consistent permutations covering all sockets. The remaining common half-period shifts require explicit treatment in the next step.

### 5. Reconstruct relative phases

Let H[r] count contributing phase differences of index r, modulo 16, at one oriented lag. Define V[r] = H[r] − H[r+8] for r = 0 through 7. The real coefficients and the primed imaginary coefficients give these eight signed counts in order.

```
A, (D+E′)/2, (B+B′)/2, (E+D′)/2,
A′, (D′−E)/2, (B′−B)/2, (E′−D)/2
```

A common half-period shift of the two scans can negate V at individual lags. The sign is (−1) raised to the dot product of the two unknown shift bits with the lag coordinates modulo two.

Adding a constant phase to an entire port is invisible. Fix the unknown correction at its first aperture to zero (leaving the known quadratic term and J intact). Pair measurements only depend on differences. With five exposure pairs there are only 5,280 ordinary lag rows for 8,332 unknown per-aperture delays relative to these references. Instead use the drive-bank spacing.

1. Each F value is divisible by four. To recover the first two bits of B,C,G, start with no corrections. For each bit weight 1 then 2, form predicted signed histograms from the known lower bits and the quadratic plate term. Sum measured minus predicted over bins containing this bit, modulo two. A contribution from an ordered hole pair toggles the bit according to the new bit of its two endpoint corrections, with higher bits and signs irrelevant. Its coefficients are the differences of u, v, uv for the two endpoints modulo two. These 5,280 equations have rank 192 on the three coefficients per port, certifying both successive lifts. Subtract the new correction at the port reference from every new correction in that port.
2. The low two bits of each phase difference are now fixed. Split the 1,056 lags of each setting into four rows according to this known residue, preserving the order of the two holes. For residue r, compare measured and predicted signed counts in bin r+4 modulo two. Changing one endpoint by four moves the contribution across the two bins r and r+4. Changing it by eight only negates it. Toggle both endpoint columns in the appropriate row and omit reference columns. This produces 21,120 equations of rank 8,332 for the next bit of every relative correction.
3. Recompute the predicted signed counts with the known low three bits. A remaining change by eight reverses a sign. Subtract measured and predicted counts, divide by two, sum over r and r+4, then reduce modulo two. Use the same endpoint matrix, augmented by two half-period shift columns per scan pair. A shift flips a sign if its coordinate is odd in the lag. Therefore its column equals that coordinate modulo two times the parity of the number of contributions in the residue class. The augmented rank is 8,340 on 8,342 variables. Enumerate all four solutions. On each port they differ by a tilt of eight units in one or both axes, or by zero, relative to the reference aperture. The solver checks this and chooses one gauge. All choices admit the same film patterns.

### 6. Recover labels and calibrate the 256 drive banks

For each port test all 16³ possible B,C,G. Subtract the hypothesized polynomial. Every residual must be identical modulo four within that port, and there can be at most three distinct residuals in each bank. The acquisition ordering determines the bank. Each port admits exactly one triple in the chosen gauge, and 255 banks show three residual levels. One bank shows only two. Number the observed levels in increasing order. On the two-level bank assign labels 0 and 1 to its two observed values and reserve label 2 for any legal unseen value. Each injective map on the two observed labels determines a unique permutation of the three labels. The actual phase index of the unobserved level is immaterial. The phase reference can always be restored by subtracting the common residue, producing legal multiples of four. It has no bearing on the label permutation.

Write h = 3A modulo 3. For h = 0,1,2 the observed intensities before the drive stage are (2+√3)/4, (2−√3)/4 and 1/2. The corresponding commands are 2,0,1. Every permutation between observed labels l and h has the form h = b + a l modulo three, with a nonzero. There are 512 slope and offset variables. The 124 serial acquisitions impose h[8192+q] − h[i] − h[j] = q modulo three. In addition every set of phase differences around a line must sum to zero. There are 6 × 32 horizontal lines, 5 × 16 vertical lines and 5 × 16 diagonal lines. Altogether this yields 476 equations of rank 476. Ordering offsets first leaves 36 free slopes and no free offsets.

All free slopes must take values 1 or 2. Split them into two groups of 18. Each pivot slope is a known constant minus the contributions of the two halves. For each such slope and each of the three possible forbidden values, precompute the set of right-half choices whose contribution differs from the forbidden value. For a fixed left half, intersect the sets enforcing every pivot slope to be nonzero. This checks all 2³⁶ possibilities in batches with exact bit operations. Only one full calibration survives. Its h values agree with the independent forward simulation.

### 7. Restore the missing origins of the three shears

Each site contains 16 coating bits. Tabulate the 32 output delays in units of one third of a cycle, modulo three, by following all 32 passages for all 65,536 possible local states and every incident mode. This lookup obeys the state-dependent routing at every stage. Only the first 16 modes enter the 8,192 main measurements.

Subtract the known differences in the eleven-tap delay. Integrate the remaining phase differences around each closed line with arbitrary zero at its initial site. At a given site the first six unknown constants are shared along its row, the next five along its column, and the last five along the line with label f(y)c−y modulo 16.

An upper site (c,y) and a lower site (c,z) share the last ten constants precisely when z = 16 + ((y+2c) mod 16). There are eight possible lower rows for each upper row. A fixed pair of rows shares just **two** such columns, separated by eight. Enumerate all upper words and use the known ten differences to look up every possible lower word. Each pair implies two six-digit row offsets. Intersect over the two columns to obtain a 729 × 729 Boolean relation M[y,z]. Each relation retains 8,414 to 9,018 possible pairs.

The even and odd rows can be treated separately. For each parity choose one upper reference row u. Another upper row y must admit a common lower-row offset with u in every lower row z of the same parity. Nonzero entries of M[u,z] M[y,z]ᵀ over the Boolean semiring express this necessary condition. Intersect over all eight z. Keep only reference offsets supported for every y, then propagate the surviving possibilities to y and z. Every row has exactly one offset left. This calculation may overestimate the feasible set in general. It never eliminates a valid solution.

Horizontal offsets leave 67 to 126 candidates per site. Intersect attainable five-digit offsets down each column. One to four states remain. Repeat along the rewired diagonals. Exactly one site, j = 402, still admits two states with the same first 16 modes. For q = 43 the second arm of acquisition 8359 probes site 402 in mode 17. The two candidates give different delays. The solver enumerates all remaining combinations and checks all 8,396 readings including this one. Exactly one stack agrees. Its calibrated phase screen reproduces all 27,423,360 detector samples. The answer does not require a unique unobserved driver-table entry, absolute phase, or scanner gauge.

### 8. What is ruled out by the local tests

Give an auxiliary solver all the correct phase differences. The serial sums are then redundant. Every state at either endpoint of an edge has at least one compatible state at the other endpoint, because each of the three local signature projections covers its entire possible range. The same holds for the 80 extra single comparisons. Pairwise domain pruning makes no progress at all. Even knowing the phase differences exactly does not supply a single determined coating bit this way.

For each of the 1,536 neighboring pairs take its full block of five or six observations. Between 5,884,844 and 17,748,060 assignments of the two 16-bit sites agree with each block. For each such relation generate a subset of legal pairs and evaluate the constant, 32 bits and all 496 distinct cross-products. The resulting 529 columns have full rank over the binary field in every case. The same holds for each of the 80 extra comparisons. Full rank on even a subset precludes any nontrivial degree-at-most-two identity of those bits holding on the full relation. Squared bits reduce to themselves. The random seed fixes the witness selection, and all sampled rows are checked against their relation before exact rank evaluation. Full rank over the binary field also supplies a nonzero integer minor over the reals.

This excludes direct local equations in the original bits. It does not rule out combining measurements from several edges, nonlinear representations or new auxiliary variables. The instrument calibration itself still uses linear algebra.

## Reproduce

Use Python 3.12 and the versions in the task Dockerfile. From this task directory run

```bash
out=$(mktemp -d)
python3 -B authoring/generate.py --out "$out"
diff -qr environment/assets "$out/environment/assets"
cmp tests/gt.json "$out/tests/gt.json"
python3 -B authoring/check_harness.py --photos
python3 -B authoring/audit.py
work=$(mktemp -d)
cp -R environment/assets/. "$work/"
VLE_WORKSPACE_DIR="$work" bash solution/solve.sh
VLE_WORKSPACE_DIR="$work" VLE_LOG_DIR="$out/logs" bash tests/test.sh
cat "$out/logs/reward.txt"
```

The oracle reads only the JPEGs and PNGs from the workspace. It never imports generator code, stored camera poses, stored port assignments, hardware seeds or truth. The verifier accepts only an exact match to the assembly record. All input PNGs use native lossless pixel values. A platform change in floating-point, JPEG or PNG libraries can change compressed bytes, so use the specified versions for byte-level comparisons.
