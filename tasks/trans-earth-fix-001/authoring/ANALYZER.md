# Reading the lamp interferograms

The laboratory exposure uses the same scanner for both arms. The instrument reads five detector lanes in parallel. Within a row, the cyclic scan determines which port is visited at a given tick, while the two outer phase panels use their own readout clocks. A rotating phase reference contributes an integer number of turns and a once-per-revolution pointing error. Charge persistence acts over one tick and one lane cycle. After a quadratic detector response, a balanced amplifier network mixes the signals of each group of eight physical rows. A digitizer distributes each group across eight buses, with independent timing for each output lane. The rotations are signed linear combinations of electronic signals measured relative to the midpoint voltage. Optical power is measured before these combinations. This is an idealized instrument model designed for an inverse problem.

[The renderer](lamps.py) solves the periodic charge equations before rounding. At any permitted charge, the derivative in the current tick is at least 0.65 + a + e. The sum of the magnitudes of the neighbor derivatives is only a + e. Two valid solutions cannot differ at the tick of their largest absolute discrepancy. The renderer iterates the increasing quadratic branch for 35 passes. For the supplied plates and the alternate instrument in [the transfer check](transfer.py), the largest unrounded equation residual on the development host was below 0.000000001 detector counts.

[The analyzer](../solution/analyzer.py) estimates the coherence matrices jointly from the 16 images. None of the scan settings, gains, random seeds or panel pairing labels enter this part of the inverse.

## Identify the amplifier groups

[The readout inverse](../solution/banks.py) first has to identify which stored rows carry signals from the same eight physical rows. There are 30 groups. Only the synchronous bus is known. Every stored value, including those on that bus, is a mixture of eight charges. The background in each picture is shared between the three phase steps, which induces correlations even when the coherence varies from one exposure to the next.

For one stored row let F[p,g,k] be the Fourier transform along the 48 samples of lane g in picture p, at frequency k. For every distinct pair of pictures p and q form

    v[p,q,k] = Re Σ_g conj(F[p,g,k]) F[q,g,k].

A common circular shift cancels in each product, a reversal conjugates the product up to a phase that also cancels, and summation removes lane order. Retain positive frequencies below Nyquist. The resulting 120 × 23 real features are invariant under every allowed digitizer clock and lane permutation of the row. Across different phase panels rows from a common group tend to have similar feature vectors because they contain different linear combinations of the same background signals. Use cosine similarity between the central panel and each of its neighbors. Initialize the group order of each bus by maximum-weight assignment to the opposite panel's synchronous bus. Alternate the assignments, scoring against all eight buses of the opposite panel at their current positions.

## Identify the digitizer clocks

Each panel now has 40 visible lane traces per group. For a trace x on one panel and a partner y on the other, compute the signed circular correlation profile

    R(d,h) = Σ_p Σ_j x[p,j] y[p,d(j+h)],    d ∈ {−1,+1}.

Subtract each trace's mean first and use FFTs to evaluate all lags. If the two amplifier outputs draw on some of the same original lanes then a few lags have elevated correlation. The signs depend on amplifier polarities. Square the profiles and remove their means over h.

To compare two outputs i and k of the **same** panel, use their profiles against every common partner on the other panel. Suppose the underlying amplifier lane agrees. The stored sample index j in output i refers to index σᵢ j + τᵢ on that lane. Thus the same alignment of input clocks that contributes to Rᵢ(d,h) contributes to Rₖ at

    d′ = e d,    h′ = e h + vₖ − e vᵢ,    e = σₖ σᵢ,    vᵢ = σᵢ τᵢ.

The partner clock cancels. Accumulate products of the centered squared profiles over all partners for both senses and all 48 relative shifts. These scores compare support patterns. The heights of corresponding peaks can differ.

Start with the synchronous bus, selecting the best orientation and lag for every proposed lane correspondence and solving a five-by-five assignment to choose lanes. Update each bus by scoring its proposed clocks against all other buses at their current settings. Keep the synchronous bus fixed. Reversing the recovered routing gives a common column clock for each group of eight outputs.

## Identify the amplifier network

For any two lanes on different phase panels, one orientation and one lag, form the 8 × 8 matrix T of signed correlations over the buses. Before the amplifier networks, a strong covariance is generally restricted to corresponding physical rows whose clocks agree at that lag. If B and D are the true orthogonal networks, T is approximately B Λ Dᵀ for a diagonal Λ with few large entries. Consequently TᵀT should be nearly diagonal in the basis D for every measurement. The analogous statement for TTᵀ identifies B.

Enumerate all 4,096 possible networks for each group and panel. For each network with columns u, maximize the sum over matrices and columns of (uᵀ Tᵀ T u)². The total squared Frobenius norm is constant, so this minimizes the total squared off-diagonal energy. Accumulate the second moment of vectorized TᵀT once, then apply the 64 × 64 moment matrix to the vectorized projectors uuᵀ. Across both instruments every selected network beats its runner-up by more than 1% of the winning score. Apply the transposed network and undo the digitizer gain to estimate the stored charges.

## Register the scans

The background changes from one lamp picture to another but is shared across the three phase steps of a picture. For each row, subtract the mean of each length-48 lane trace and normalize its norm. Compare a central trace with all five lanes of each outer panel at all circular shifts and in both directions. A real FFT gives all shifts together. Accumulate signed correlations over the 16 pictures to locate the shared background. Require distinct winners and a permutation of all 240 ticks.

The aligned charges still contain memory effects. For registration only, form a rough two-component contrast vector from the middle minus the average of its neighbors and half the early-minus-late difference. Normalize the vectors in each row using their empirical two-by-two second moment. Their lengths approximate the visibility amplitudes. Stack the lengths across all 16 pictures. A cell in row r associated with port s should resemble a cell in row s because opposite coherences have equal modulus.

For each cell and prospective partner row, take the smallest squared distance from its vector of 16 lengths to any vector in that row. Each scan lane admits 240 initial port choices and 16 strides coprime to 48. Score each of the 3,840 candidates by the sum over its 48 ticks. Require that the five selected sequences form a permutation. The minimum ratio of the next lowest score to the selected score was above 1.61 for both sets of exposures. The registration estimates are proposals. They are checked downstream by reciprocity and, separately, against the installation record.

## Recover amplitudes without assuming a fixed reference phase

Write the three ideal intensities as I₋, I₀ and I₊, and let W = Z exp(ⅈL). Before readout,

    I₀ − (I₋ + I₊)/2 = A (1 − cos η) Re W
    (I₋ − I₊)/2      = A sin η Im W.

The background disappears. Both scale factors are positive for the stated range of η. The charge law implies that W can be written as a complex linear combination of eleven real images, with coefficients constant over a row. Use the two contrasts above applied to measured charges, three differences at lag one, three at lag five and the three squared deviations from the charge midpoint. Compute lags in tick order, then restore the physical port indexing. Common numerical scaling of the features is harmless.

Let x denote this eleven-vector and write W = xᵀ(p + ⅈq) in a row. Squared amplitude is the real quadratic form

    |W|² = xᵀ K x,     K = p pᵀ + q qᵀ.

The middle contrast has only a real coefficient and the other contrast only an imaginary coefficient. Thus K[0,1] is zero. Use the remaining 65 quadratic monomials, doubling off-diagonal products. Their unknown coefficient vectors differ by row. The resulting squared-amplitude image must be symmetric even though L varies with tick.

Omit the diagonal cells and orthonormalize each row's 65 feature columns by QR. Let U map the stack of row coefficients in those bases to the image and T transpose the image. U preserves norm and T is a self-adjoint isometry. The squared discrepancy from symmetry on a unit coefficient vector v is

    ‖Uv − T Uv‖² = 2 − 2 vᵀ Uᵀ T U v.

The highest eigenvector of this symmetric operator therefore gives the most reciprocal field. Matrix products are evaluated without forming a 15,600-square array. Undo the row changes of basis and set the overall scale using the mean of the omitted self-pair predictions, whose true squared amplitude is 1/64. Recover p and q from columns 0 and 1 of K divided by the positive square roots of their respective diagonal entries.

The spectral gap is a numerical check on this stage conditional on registration. On both the original and alternate instruments the leading eigenvalue exceeded 0.99999999 and the second stayed below 0.99631. Quantization makes the leading value slightly less than one.

## Recover the moving phase

Divide each W by its modulus and remove the phase of the corresponding row's self-pair. Multiply the resulting phasors at cells (r,s) and (s,r). The coherence phases cancel by conjugate symmetry. Let Δjᵣₛ be the difference between the ticks of port s and the self-pair in row r. The product phase contains

    2π (m[r] Δjᵣₛ + m[s] Δjₛᵣ) / 240

plus wobble terms and measurement error. Average the products over the 16 pictures. To initialize a row's carrier, score each allowed integer by summing log likelihoods over partners. For each partner, sum a circular kernel over all its possible carriers. The reference uses a width of 0.144 radians and a table of 3,840 angular bins. Then update each row by maximizing the total real part of the corrected phasors with the partner carriers fixed. Four simultaneous updates suffice on both tested instruments. The final code checks the gap between the two best conditional scores.

After removing these turns, the difference of one row's wobble between any two ticks has magnitude at most 2√2 × 0.325 radians. The sum for both rows is therefore below π. The remaining product can be read in principal angles. Fit a constant and centered cosine and sine features for each row by weighted least squares on all the reciprocal pairs, weighting by squared amplitude. The constant accommodates small errors in the self-pair phase.

Finally, project small reciprocal disagreements onto the derivatives of the fitted complex row model and the three phase parameters. Six damped updates reduce the effect of integer rounding. Use the attenuated diagonal as a reference throughout. Average the result with its conjugate transpose and restore the unit diagonal of the coherence matrix.

## Checks and limitations

Run `python -B authoring/check_lamps.py` from the task directory. [This check](check_lamps.py) compares inferred settings with forward records after solving. On both instruments the analyzer recovered all 720 bus assignments, 3,600 digitizer lane schedules, 90 amplifier matrices, every tick in the two outer readout panels, 57,600 physical scan assignments and 240 carrier frequencies. The largest complex coherence error was below 0.000029 on the released observations and 0.000028 on the other instrument.

The scan and carrier estimates use empirical scores. The checks establish recovery on these observations and the second installation, without claiming a general identifiability theorem for every possible scanner. The reference uses neither estimated intermediate error nor any installation parameter as an answer tolerance.
