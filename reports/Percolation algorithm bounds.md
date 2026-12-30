# Compress Frontiers, Certify the Crossover

The literature and the repository code point to a layered solution rather than one replacement algorithm. The most effective exact finite-width method is reachable-state compilation with planar noncrossing connectivity, layer-dependent frontier bases, and a translation-orbit quotient; the most credible proof-oriented upgrade is interval Perron–Frobenius certification combined with finite-box first-exit bounds. These steps can make the transfer calculation substantially larger without changing its finite-width meaning. They do not, by themselves, prove the corridor constants p* or a*: a proof must control the W → ∞ cylinder-to-plane error and must produce rigorous bounds on both inverse-correlation lengths. Site percolation requires the matching graph Gᵐ rather than the ordinary planar dual, and that graph can be non-planar, so noncrossing compression is not automatically valid for it. Foundational transfer, critical-polynomial, duality, sharpness, and Monte Carlo methods are useful background; recent post-article work mainly strengthens reachability or qualitative theory and does not provide a certified triangular–honeycomb crossover. This review reports no new numerical result; any new rate or crossover computation should be a post-article follow-up.

## The target is an infinite-volume rate, not a finite matrix root

For a periodic finite-range graph L, write φₗ,p(u,v) for the connection probability and ξₗ,p(z) for its directional inverse correlation length. The corridor quantity is the least rate for one unit of normal displacement, τₗ(p) = min{ξₗ,p(z): y(z) = 1}; in the project’s A, B coordinates, symmetry gives τₗ(p) = ξₗ,p(D) / 2 with D = 2B − A. The article’s bond crossover is the unique root of

g(p) = τᴴ(p) − τᵀ* (1 − p) = 0,

and a* = 1 / τᴴ(p*). The site analogue is

gˢ(p) = τᴴˢ(p) − τᵀˢ(1 − p) = 0,

with the complementary site construction implemented through the matching graph Hᵐ. These are infinite-volume quantities; they are not defined by a particular finite torus or cylinder.

The current general transfer code already captures the correct finite-width idea. A marked component is retained while it remains on the frontier, and the positive transfer operator M_W(p) has rate τₗ⁽ᵂ⁾(p) = −log ρ(M_W(p)) per transfer period, with the project-specific longitudinal scale conversion. The cylinder convergence lemma in the project paper proves τₗ⁽ᵂ⁾(p) → τₗ(p) qualitatively, but the proof uses a seam-excursion estimate. A finite-W eigenvalue, an `eigs` residual, a finite-size root, or a plot that appears converged is therefore evidence about τₗ⁽ᵂ⁾, not a proof of τₗ, p*, or a*. ([project cylinder lemma](../paper/rare_corridors_journal.md#8-why-the-pure-cylinder-calculation-converges); [article baseline, arXiv:2610.31190](https://arxiv.org/abs/2610.31190))

The proof obligation is especially clear at the crossover. At rational endpoints p₋ < p₊, one needs rate intervals satisfying

τ̲ᴴ(p₋) > τ̄ᵀ*(1 − p₋)

and

τ̄ᴴ(p₊) < τ̲ᵀ*(1 − p₊).

Strict monotonicity then gives p* ∈ [p₋, p₊]. The rate bounds propagate to

1 / τ̄ᴴ(p₋) ≤ a* ≤ 1 / τ̲ᴴ(p₊).

The site formula is identical after replacing the dual construction by the correct matching-graph rate. Thus the requested algorithm should be designed around a verifiable sign bracket for the limiting rates, not around a high-precision point estimate.

The publication boundary matters. Older transfer and percolation methods below are cited as foundational background. The article’s existing computations remain the baseline. A new implementation should put newly generated rates, widths, and crossover intervals in a post-article follow-up or supplement, with the exact transition data and certificate verifier preserved separately from exploratory output.

## Compress the frontier before optimizing the eigensolver

The foundational state reduction is planar connectivity. When active terminals lie in boundary order and the processed region is planar, connected components on the frontier form noncrossing set partitions. The bond basis is Catalan-sized; for site states a useful upper count is dᵂˢⁱᵗᵉ = Σₙ₌₀ᵂ binom(W,n) Cₙ, where Cₙ is the Catalan number. Ding, Fu, Guo, and Wu used this connectivity representation with sparse rectangular and square transfer factors, while Scullard and Jacobsen developed sparse connectivity transfer for critical polynomials and exploited lattice symmetries. Their work establishes the right representation, but marked sectors can still be very large because ancestry to the marked component must be retained. ([Ding, Fu, Guo, and Wu, 2010](https://arxiv.org/abs/1001.1488); [Scullard and Jacobsen, 2012](https://doi.org/10.1088/1751-8113/45/49/494004))

The repository’s `analysis/band_tm.py` currently generates every canonical set-partition state and then builds local matrices. `analysis/band_tm_nc.py` filters that complete list by a noncrossing predicate, so it removes spurious states but does not yet obtain the full reachability reduction. In contrast, `analysis/bond_cylinder.py` already compiles reachable marked states and has a streaming mode that retains compact transition arrays; `analysis/site_cylinder.py` has the corresponding site branch logic. The general compiler is therefore the best starting point for a unified implementation, while `band_tm.py` and `band_tm_nc.py` are valuable small-width regression oracles. ([bond row transfer](../analysis/band_tm.py); [noncrossing prototype](../analysis/band_tm_nc.py); [marked cylinder compiler](../analysis/bond_cylinder.py); [site cylinder compiler](../analysis/site_cylinder.py))

The first improvement should be reachability-first compilation. Start from the empty or marked initial state, apply one local operation at a time, canonicalize labels immediately, reject only states that violate a proved topological invariant, and retain the successor in the next operation layer. This is stronger than “enumerate then filter”: unreachable partitions never consume a basis slot or a transition. Huamaní’s post-article frontier-automaton work gives a useful model: a bipartite block-adjacency rule enumerates exactly the reachable states for its related binary-coloured frontier problem and yields a finite recurrence. Its reported state count belongs to that automaton, not to this repository’s percolation operator; the transferable result is the reachability-compilation pattern, not a claim that the same count applies here. ([Huamaní, 2026](https://doi.org/10.30538/oms2026.0343))

The compiler should use layer-dependent bases. A local cell may add terminals, merge them, close them, and delete terminals that can no longer connect to the target. The transfer between two successive layers is therefore naturally rectangular; padding every layer to one global Bell-type basis wastes both memory and time. Store immutable canonical tuples, branch destinations, and branch tags for p and 1 − p. This allows one graph-dependent transition compilation to be reused at every parameter value and makes exact rational or interval evaluation possible later.

Translation quotienting should occur after physical reachability, not before it. Compute transverse translation orbits, choose canonical representatives, retain stabilizer data, and induce the transfer on orbit sums or momentum sectors only when the observable and transition weights are equivariant. This is an exact symmetry reduction when done correctly, and periodic percolation transfer calculations use it as a standard device. It must not be confused with the article’s momentum-π diagnostic: the positive survival operator is nonnegative, whereas a nonzero-momentum projection can contain signed or complex phase factors and cannot be certified directly by a Perron inequality. ([Akhunzhanov, Eserkepov, and Tarasevich, 2022](https://arxiv.org/abs/2204.01517); [Scullard and Jacobsen, 2012](https://doi.org/10.1088/1751-8113/45/49/494004))

Two other compression families are worth benchmarking but should not replace the reachable-state baseline without evidence. Frontier ZDDs can represent exact constrained-subgraph families compactly, with size controlled by edge order and frontier width; they are especially attractive for coefficient-generating finite-box enumerations. A direct p-dependent weighted connectivity vector is a harder object than a ZDD for an unweighted family. Tensor-network contraction is exact only when no truncation is made, and its cost remains exponential in contraction width or treewidth; MPS, CTMRG, and truncated boundary tensors are useful large-width diagnostics but are not proof-preserving replacements. ([Kawahara, Inoue, Iwashita, and Minato, 2017](https://doi.org/10.1587/transfun.E100.A.1773); [frontier ZDD implementation](https://github.com/junkawahara/frontier); [Markov and Shi, 2008](https://doi.org/10.1137/050644756))

## Bound rates with complementary certificates

The rate bounds have different directions and should be implemented as independent checks. FKG gives supermultiplicativity of two-point probabilities, so a finite local bridge of probability q across displacement r gives τₗ(p) ≤ −log(q) / r, up to the fixed endpoint convention. For rational p and a finite witness event, q can be represented exactly; comparing candidate exponential rates can be done by rational powers rather than floating-point logarithms. This is an upper bound on τ, meaning a lower bound on the connection probability.

A lower bound on τ requires controlling every possible long connection. The most directly reusable construction is a weighted first-exit frontier dynamic program. Let Eᵤ,ᵥ be the event that an exploration from boundary type u first exits a finite neighbourhood at v. If, for some q > 1, every boundary type satisfies

Σᵥ P(Eᵤ,ᵥ) q^|Y(v−u)| < 1,

then BK applied to successive disjoint first-exit pieces yields τₗ(p) ≥ 3 log q in the project’s Y = 3y normalization. Outward-rounded probabilities and an explicit discarded-state contribution turn this into a deterministic certificate. The neighbourhood radius is a real truncation parameter: increasing it should eventually certify every rate below the true τ, but a single finite radius is not an asymptotic proof by itself. ([project finite-box certificate specification](../paper/rare_corridors.md#проверяемые-численные-границы); [van den Berg–Kesten inequality](https://doi.org/10.2307/3213860); [Antunović and Veselić on sharpness](https://doi.org/10.1007/s10955-007-9459-x))

Sharpness results supply the decay mechanism needed for these arguments. Aizenman–Barsky, Menshikov, and later work on quasi-transitive graphs establish exponential subcritical decay; Campanino–Ioffe’s Ornstein–Zernike theory gives sharper directional asymptotics in suitable cones. Duminil-Copin and Tassion’s finite-set quantity φₚ(S) gives another computer-friendly subcriticality test: φₚ(S) < 1 proves exponential decay from a finite set, although it is generally not a sharp numerical estimate of τ. These theorems justify the architecture and tail limits; they do not substitute for explicit constants in a machine-checkable corridor certificate. ([Aizenman and Barsky](https://doi.org/10.1007/BF01212322); [Campanino and Ioffe](https://doi.org/10.1214/aop/1023481005); [Duminil-Copin and Tassion](https://arxiv.org/abs/1502.03050))

For a fixed cylinder, interval Perron–Frobenius is the natural upgrade to the current floating-point `eigs` calls. Given a positive test vector f and interval bounds M⁻ ≤ M ≤ M⁺, outward-rounded arithmetic gives

minᵢ (M⁻f)ᵢ / fᵢ ≤ ρ(M) ≤ maxᵢ (M⁺f)ᵢ / fᵢ.

Equivalent rational witnesses are Mᵀf ≥ r f for a lower spectral bound and Mf ≤ Rf for an upper bound. If the operator is reducible, decompose it into strongly connected components and select the largest component radius. A floating-point Arnoldi or power iteration is still useful for finding f, but the final result should verify only rational or interval inequalities. ([Rump, 2022](https://doi.org/10.1016/j.laa.2022.08.011); [Miyajima, 2021](https://doi.org/10.13001/ela.2021.5181); [verified interval Perron documentation](https://juliaintervals.github.io/IntervalLinearAlgebra.jl/stable/api/eigenvalues))

The missing step is a numerical cylinder-to-plane correction. Cutting a width-W cylinder along a transverse seam decomposes a path into excursions that leave the chosen lift strip and return. Each excursion contains a planar connection spanning transverse distance W − O(1), hence has probability at most C exp(−cW) in a subcritical regime. The possible locations contribute a renewal entropy, so one needs an explicit majorant such as Cᵐ for m excursions and a verified W with C exp(−cW) below the convergence threshold. Only then can one enclose τₗ(p) between τₗ⁽ᵂ⁾(p) ± ε. The project paper proves this qualitatively, but a numerical claim requires the actual C, c, renewal count, boundary constants, and width-dependent error. ([project cylinder convergence proof](../paper/rare_corridors_journal.md#8-why-the-pure-cylinder-calculation-converges))

The first-exit route can avoid the seam altogether, at the cost of a larger finite box. The hybrid route is likely faster in practice: use transfer matrices to locate a candidate interval, then apply interval Perron bounds, finite local bridges, weighted first exits, and seam corrections only at the two root endpoints. Neither route permits a claim that an algorithm proves a* until both background rates have rigorous W → ∞ or direct finite-box controls and the sign bracket for g has been checked.

## Site duality changes the graph, not just the parameter

For site percolation, the complementary open clusters live on the matching graph Gᵐ. It has the same vertices as G and joins vertices that lie on a common face, retaining the original edges. For an amenable, one-ended periodic plane graph, the matching-pair theorem gives p꜀ˢⁱᵗᵉ(G) + p꜀ˢⁱᵗᵉ(Gᵐ) = 1. The triangular lattice is self-matching, while the honeycomb matching graph is generally non-planar even though it remains periodic, finite-range, and bounded-degree. Those latter properties suffice for product-measure sharpness and corridor arguments, but they do not preserve planar noncrossing states. ([Grimmett and Li, 2024](https://doi.org/10.1002/rsa.21226); [Smirnov’s triangular threshold result](https://doi.org/10.1016/S0764-4442(01)01991-7); [project site extension](../paper/rare_corridors_journal.md#9-site-percolation-extension))

Mertens and Ziff’s finite-torus matching identity is exact for the finite system and is a strong validation tool. It relates cluster counts, a matching polynomial, and wrapping probabilities, and it explains why finite-size matching roots can converge rapidly. It does not give a rigorous infinite-volume threshold error bound, and it says nothing by itself about the off-critical rates τᴴˢ(p) and τᵀˢ(1 − p). The same distinction applies to critical-polynomial transfer and Newman–Ziff sampling: exact finite graph algebra or efficient sampling can produce excellent estimates while leaving finite-size, seam, and extrapolation errors uncontrolled. ([Mertens and Ziff, 2016](https://doi.org/10.1103/PhysRevE.94.062152); [Newman and Ziff, 2001](https://doi.org/10.1103/PhysRevE.64.016706); [Scullard and Jacobsen, 2012](https://arxiv.org/abs/1209.1451))

The matching graph therefore creates a deliberate topology branch in the implementation. For a planar primal or dual cell, use cyclic noncrossing partitions only after proving that the chosen sweep has boundary-ordered terminals and that seam winding is represented. For Hᵐ, either retain general set partitions on the actual finite-range graph or introduce a planar gadget only after proving that it preserves every relevant connectivity and winding event. A face clique cannot be silently replaced by a planar hub with ordinary Bernoulli site weights; the gadget’s state space and probability measure must be shown equivalent. The safest proof path is a direct finite-range frontier compiler for Hᵐ, with noncrossing compression enabled only for graph families where it is a theorem.

The broader literature separates numerical location from deterministic certification. Critical polynomials, periodic Temperley–Lieb transfer, finite-torus winding formulas, and Newman–Ziff are efficient estimators. Riordan–Walters provide rigorous confidence intervals with an explicit failure probability, which is a statistical guarantee rather than a deterministic interval. Wierman-style substitutions and finite boundary-partition comparisons give deterministic pure-threshold bounds, but they do not directly bound a directional exponential rate. Recent theory on analyticity, arm separation, essential enhancements, and planar end structure strengthens continuity, monotonicity, or qualitative phase arguments. Huamaní and the 2611.* sources are the post-article implementation context; D’Alimonte–Gassmann and Li are included as recent analytic context only. None of these sources computes a certified p* or a* for this triangular–honeycomb rate equation. ([Riordan and Walters](https://doi.org/10.1103/PhysRevE.76.011110); [Wierman](https://doi.org/10.1088/1751-8121/ac6916); [D’Alimonte and Gassmann](https://arxiv.org/abs/2610.23843); [Gassmann, Manolescu, and Mohanarangan](https://arxiv.org/abs/2611.26458); [Tomar](https://hexagonmath.org/2611.00465v2); [Li](https://arxiv.org/abs/2601.09958))

| Method | Exact finite object | What is rigorously certified | Recommended repository role |
|---|---|---|---|
| Full canonical set partitions | Yes, at fixed W | No W → ∞ control by itself | Small-width regression oracle |
| Reachable noncrossing frontier | Yes, for a proved planar state space | No infinite-volume rate by itself | First production optimization |
| Translation orbits and stabilizers | Yes when equivariance is proved | No seam or W → ∞ control | Second optimization; validate against unreduced transfer |
| Interval Perron–Frobenius | Yes, for a fixed nonnegative transfer operator | Rigorous finite-W spectral interval | First certification layer for positive survival operators |
| Weighted first exits and finite bridges | Exact finite-box probabilities with outward rounding | Direct lower and upper bounds on τ | Proof layer and independent check |
| Critical polynomials, matching identities, Newman–Ziff | Exact or statistical finite-size data | Usually no deterministic infinite-size error | Candidate location and validation only |
| ZDD/frontier automata | Exact represented families or reachable automata | Only the represented finite object; weighted equivalence needs proof | Benchmark after the baseline |
| Tensor networks or truncated particles | Exact only without truncation; statistical when sampled | No general proof-level τ or a* bound | Large-width diagnostic, not certification |

## Recommended repository path

**Preserve the article baseline and create a post-article implementation layer.** Keep `band_tm.py` as the complete-basis oracle and `band_tm_nc.py` as the noncrossing spectral check. Treat `bond_cylinder.py` and `site_cylinder.py` as the general frontier foundation, but separate exploratory floating-point rate/root routines from a new certificate path. Future numerical outputs should be written and cited as post-article results rather than changing the article’s reported values in place.

**Compile a physical, layer-dependent state graph.** Refactor the local cell description into operations that add a vertex, open or close a site, add a bond, merge components, and delete a safe frontier position. Run a BFS from the initial marked state, canonicalizing labels immediately. For site states retain closed-site markers and the marked component; for toroidal observables retain seam displacement or homology tags. Reject crossings only where a planar frontier theorem applies. Store compact destination arrays plus branch tags, so the same compiled graph evaluates every rational p.

**Add the orbit quotient after reachability.** Build transverse translation orbits from the reachable states, record stabilizers, and construct the quotient operator with the correct orbit weights or phase factors. Compare the quotient and unreduced operators at the smallest existing widths before extending the calculation. Use the positive marked-survival operator for rigorous Perron bounds; keep the momentum-π operator as a diagnostic because its signed projection is not automatically nonnegative.

**Implement a certificate verifier, not just a better eigensolver.** Add an interval or exact-rational Perron module that accepts transition tables, a rational test vector, and outward-rounded p intervals, then checks the componentwise inequalities for lower and upper spectral radii. Add a finite-box weighted-exit module that returns the maximum exit sum over boundary-state orbits, including discarded mass. Add finite local bridge witnesses for the opposite rate direction. The verifier should emit the graph definition, operation order, state hash, rational parameter, transition table, witness vector, and checked inequalities so another small program can reproduce the final claim.

**Make W → ∞ explicit.** First use the finite-box exit route to obtain direct plane-rate intervals at modest parameters. In parallel, turn the project’s seam argument into a numerical renewal certificate: derive C and c from checked finite-box decay bounds, count excursion placements, and report an explicit ε(W,p). Do not infer this error from monotone-looking widths. For the bond comparison include the project’s scale conversion for the dual step, 3e₂ = A + B, before comparing rates.

**Implement site matching as a separate graph family.** Generate Hᵐ from face incidence, retain its periodic displacement data, and test small finite cells against direct enumeration. Use the triangular self-matching identity to reduce duplicate work, but compute the Hᵐ rate on the actual matching graph. Apply orbit reduction and noncrossing compression only after topology-specific closure tests. Validate finite-torus matching identities and translation-orbit divisibility independently; these are checks, not replacements for the rate certificate.

**Bracket the root adaptively and stop at a proof-quality statement.** Use rational p₋, p₊ and interval rates to test the two strict signs of g or gˢ. Bisect only when the intervals separate; otherwise enlarge the finite box or W certificate. Propagate the resulting root bracket to a* with the reciprocal interval formula. If the seam or exit bounds do not separate, report an unresolved enclosure rather than a point estimate. Benchmark ZDDs, automaton minimization, and tensor methods only after this reachable-orbit baseline passes all small-width comparisons.

## Conclusion

The recommended algorithm is a stack: reachable frontier states, noncrossing compression where topology proves it, layer-specific transitions, translation-orbit reduction, and interval Perron bounds, supplemented by weighted first-exit certificates and explicit seam corrections. This stack directly addresses the repository’s state explosion while preserving an auditable finite-width object. The matching-graph branch is essential for site percolation and prevents a careless reuse of ordinary planar duality.

The decisive standard is simple: no method in this review proves p* or a* from a finite-cylinder root alone. A publishable crossover certificate needs rigorous intervals for both infinite-volume rates, a controlled W → ∞ or direct finite-box error, the correct bond scale conversion or site matching graph, and a strict sign bracket. That is the appropriate post-article implementation target.

## Bibliography and source links

### Foundational and article-era methods

- Elisov, “Site and bond percolation thresholds of all k-uniform tilings with k ≤ 10,” [arXiv:2610.31190](https://arxiv.org/abs/2610.31190), with [code and data](https://doi.org/10.5281/zenodo.23533708).
- Ding, Fu, Guo, and Wu, “Transfer-matrix method for site percolation,” [arXiv:1001.1488](https://arxiv.org/abs/1001.1488).
- Scullard and Jacobsen, “Transfer matrix computation of generalised critical polynomials,” [arXiv:1209.1451](https://arxiv.org/abs/1209.1451) and [J. Phys. A DOI](https://doi.org/10.1088/1751-8113/45/49/494004).
- Akhunzhanov, Eserkepov, and Tarasevich, exact periodic-lattice percolation calculations, [arXiv:2204.01517](https://arxiv.org/abs/2204.01517).
- Mertens and Ziff, “Percolation in finite matching lattices,” [arXiv:1603.07289](https://arxiv.org/abs/1603.07289) and [DOI](https://doi.org/10.1103/PhysRevE.94.062152).
- Newman and Ziff, “A fast Monte Carlo algorithm for site or bond percolation,” [DOI](https://doi.org/10.1103/PhysRevE.64.016706).
- Pinson, “Critical percolation on the torus,” [DOI](https://doi.org/10.1007/BF02186762).
- Kawahara, Inoue, Iwashita, and Minato, frontier-based ZDD enumeration, [DOI](https://doi.org/10.1587/transfun.E100.A.1773).
- Markov and Shi, tensor-network contraction complexity, [DOI](https://doi.org/10.1137/050644756).

### Rigorous percolation and certification methods

- Aizenman and Barsky, sharpness and exponential decay, [DOI](https://doi.org/10.1007/BF01212322).
- Antunović and Veselić, sharpness on quasi-transitive graphs, [DOI](https://doi.org/10.1007/s10955-007-9459-x).
- Campanino and Ioffe, Ornstein–Zernike theory, [DOI](https://doi.org/10.1214/aop/1023481005).
- Duminil-Copin and Tassion, sharpness via finite-set inequalities, [arXiv:1502.03050](https://arxiv.org/abs/1502.03050).
- Rump, verified Perron-vector and spectral-radius bounds, [DOI](https://doi.org/10.1016/j.laa.2022.08.011).
- Miyajima, verified Perron-pair algorithms, [DOI](https://doi.org/10.13001/ela.2021.5181).
- Riordan and Walters, rigorous confidence intervals for critical probabilities, [arXiv:math/0702232](https://arxiv.org/abs/math/0702232) and [DOI](https://doi.org/10.1103/PhysRevE.76.011110).
- Wierman, honeycomb site-threshold bounds, [DOI](https://doi.org/10.1088/1751-8121/ac6916).
- Grimmett and Li, matching-lattice critical probabilities, [arXiv:2205.02734](https://arxiv.org/abs/2205.02734) and [DOI](https://doi.org/10.1002/rsa.21226).
- Smirnov, triangular site percolation, [DOI](https://doi.org/10.1016/S0764-4442(01)01991-7).

### Post-article developments and recent contextual work

- Huamaní, “Bipartite noncrossing frontier states for cluster enumeration on rectangular grids,” [DOI](https://doi.org/10.30538/oms2026.0343) and [open PDF](https://pisrt.org/psrpress/j/oms/2026/bipartite-noncrossing-frontier-states-for-cluster-enumeration-on-rectangular-grids.pdf).
- D’Alimonte and Gassmann, analyticity of subcritical FK mass, [arXiv:2610.23843](https://arxiv.org/abs/2610.23843).
- Gassmann, Manolescu, and Mohanarangan, planar arm separation, [arXiv:2611.26458](https://arxiv.org/abs/2611.26458).
- Tomar, essential enhancements on periodic lattices, [Hexagon 2611.00465v2](https://hexagonmath.org/2611.00465v2).
- Li, planar site percolation and end structure, [arXiv:2601.09958](https://arxiv.org/abs/2601.09958).
