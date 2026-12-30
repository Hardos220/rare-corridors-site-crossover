# Matching-graph and corridor-threshold algorithms

## 1. What is exact for site matching pairs, and what is known for the triangular–honeycomb corridor?

### Takeaway

For site percolation, the complementary colour is connected through the **matching graph**, not through the ordinary planar dual.  For an amenable, one-ended periodic plane graph \(G\), the rigorous matching-pair identity is
\[
p_c^{\mathrm{site}}(G)+p_c^{\mathrm{site}}(G^m)=1,
\]
where \(G^m\) is obtained by adding all diagonals of every face; this identity is separate from the finite-torus numerical criteria used to estimate thresholds.  ([Grimmett–Li, 2024](https://doi.org/10.1002/rsa.21226); [Grimmett–Li, 2024, hyperbolic/amenable formulation](https://doi.org/10.1002/rsa.21262); [project corridor formulation](../../paper/rare_corridors_journal.md))

### Cited Findings

- The matching graph \(G^m\) has the same vertices as \(G\), with two vertices adjacent whenever they lie on one face of \(G\); this is the site analogue of the complementary connectivity construction. ([Mertens–Ziff, 2016](https://arxiv.org/html/1603.07289v2); [Grimmett–Li, 2024](https://doi.org/10.1002/rsa.21226))
- The exact amenable matching-pair theorem gives \(p_c^{\mathrm{site}}(G_1)+p_c^{\mathrm{site}}(G_2)=1\) for the relevant matching pair, and in particular \(p_c^{\mathrm{site}}(G)+p_c^{\mathrm{site}}(G^m)=1\).  The more general hyperbolic theorem uses the uniqueness threshold \(p_u\); the replacement of \(p_u\) by \(p_c\) is justified in the amenable case. ([Grimmett–Li, 2024](https://doi.org/10.1002/rsa.21262))
- The triangular lattice is self-matching, so its site threshold is exactly \(p_c^{\mathrm{site}}(T)=1/2\). ([Smirnov, 2001](https://doi.org/10.1016/S0764-4442(01)01991-7); [Grimmett–Li, 2024](https://doi.org/10.1002/rsa.21262))
- The honeycomb site threshold is not known in closed form; the high-precision critical-polynomial estimate is \(p_c^{\mathrm{site}}(H)\approx0.697040230(5)\).  Jacobsen’s calculation used exact finite graph polynomials and extrapolation over bases up to eight unit cells, so the quoted digits are a numerical estimate rather than a rigorous interval. ([Jacobsen, 2014](https://arxiv.org/abs/1401.7847); [Jacobsen, 2014, DOI](https://doi.org/10.1088/1751-8113/47/13/135001))
- Consequently, the matching identity gives the numerical implication \(p_c^{\mathrm{site}}(H^m)\approx0.302959770(5)\), subject to the uncertainty and non-rigorous status of the honeycomb estimate. ([Jacobsen, 2014](https://arxiv.org/abs/1401.7847); [Grimmett–Li, 2024](https://doi.org/10.1002/rsa.21226))
- The matching graph of the honeycomb lattice is generally non-planar as an abstract graph, but it remains periodic, finite-range, and bounded-degree; these are the properties used by the project’s site corridor argument. ([project corridor formulation](../../paper/rare_corridors_journal.md))
- The project defines the site inverse-correlation lengths \(\tau_H^{\mathrm s}(q)\) and \(\tau_T^{\mathrm s}(q)\), and states that the site crossover is the unique \(p_*^{\mathrm s}\in(1/2,p_c^{\mathrm{site}}(H))\) satisfying
  \[
  \tau_H^{\mathrm s}(p_*^{\mathrm s})=\tau_T^{\mathrm s}(1-p_*^{\mathrm s}),
  \qquad
  a_*^{\mathrm s}=\frac1{\tau_H^{\mathrm s}(p_*^{\mathrm s})}.
  \]
  ([project corridor formulation](../../paper/rare_corridors_journal.md))
- The project’s site extension uses \(H^m\) for the complementary phase of the second mosaic: at \(q=1-p\), the matching-graph background is triangular and the islands are \(H^m\).  The resulting finite-mosaic thresholds converge to the functions determined by the two inverse-correlation lengths. ([project corridor formulation](../../paper/rare_corridors_journal.md))
- The endpoint signs used for uniqueness are
  \[
  \tau_H^{\mathrm s}(1/2)>0=\tau_T^{\mathrm s}(1/2),
  \qquad
  \tau_H^{\mathrm s}(p_c^{\mathrm{site}}(H))=0<
  \tau_T^{\mathrm s}(1-p_c^{\mathrm{site}}(H)).
  \]
  ([project corridor formulation](../../paper/rare_corridors_journal.md))
- The project’s proof identifies the relevant finite-width transfer rate with a Perron–Frobenius eigenvalue,
  \[
  \tau_L^{(W)}(p)=-\log\rho(M_W(p))
  \]
  up to the fixed longitudinal-coordinate conversion, and proves qualitative convergence \(\tau_L^{(W)}(p)\to\tau_L(p)\) as \(W\to\infty\) in the subcritical range. ([project corridor formulation](../../paper/rare_corridors_journal.md))

### Inferences

- Ordinary planar bond duality cannot be substituted into the site corridor calculation: the second site phase must use \(H^m\), while the exact threshold complementarity is supplied by the matching theorem. ([Grimmett–Li, 2024](https://doi.org/10.1002/rsa.21226); [project corridor formulation](../../paper/rare_corridors_journal.md))
- The exact value \(1/2\) for \(T\) helps certify the endpoint of the rate interval, but it does not determine either \(\tau_H^{\mathrm s}(p)\) or \(\tau_T^{\mathrm s}(1-p)\) away from criticality. ([Smirnov, 2001](https://doi.org/10.1016/S0764-4442(01)01991-7); [project corridor formulation](../../paper/rare_corridors_journal.md))
- A high-precision estimate for \(p_c(H)\), or an exact matching identity for \(p_c(H^m)\), is insufficient by itself to produce \(p_*^{\mathrm s}\) or \(a_*^{\mathrm s}\), because those constants depend on the full off-critical exponential rates. ([Jacobsen, 2014](https://arxiv.org/abs/1401.7847); [project corridor formulation](../../paper/rare_corridors_journal.md))

### Gaps

- I found no published or post-2026-10-22 result that gives a certified numerical interval for the site-corridor constants \(p_*^{\mathrm s}\) or \(a_*^{\mathrm s}\) for the triangular–honeycomb pair. The located literature proves matching identities or estimates pure-lattice thresholds, but does not provide validated numerical enclosures for the two inverse-correlation-length functions. ([Grimmett–Li, 2024](https://doi.org/10.1002/rsa.21226); [Jacobsen, 2014](https://doi.org/10.1088/1751-8113/47/13/135001); [project corridor formulation](../../paper/rare_corridors_journal.md))

## 2. Which algorithms estimate thresholds or rates, and which ones are rigorous?

### Takeaway

Finite-torus matching identities, Newman–Ziff sampling, critical polynomials, transfer matrices, and wrapping-probability formulas are effective numerical tools.  Rigorous pure-threshold bounds instead come from stochastic domination, substitution, exploration-tree comparison, exact rational arithmetic, and finite-volume certificates; these methods have not yet been turned into a certified computation of the corridor rates. ([Mertens–Ziff, 2016](https://doi.org/10.1103/PhysRevE.94.062152); [Newman–Ziff, 2001](https://doi.org/10.1103/PhysRevE.64.016706); [Riordan–Walters, 2007](https://doi.org/10.1103/PhysRevE.76.011110); [Hexagon 2611.00065v1](https://hexagonmath.org/2611.00065v1))

### Cited Findings

- **Exact finite-torus matching relation.**  For a periodic \(L\times L\) site system and its matching lattice, Mertens and Ziff derive an exact identity relating cluster counts, the Sykes–Essam matching polynomial, and wrapping probabilities:
  \[
  N_L(p)-\widehat N_L(1-p)-L^2\chi(p)
  =R_L^x(p)-\widehat R_L^x(1-p),
  \]
  for several wrapping choices \(x\). ([Mertens–Ziff, 2016](https://arxiv.org/html/1603.07289v2); [Sykes–Essam, 1964](https://doi.org/10.1063/1.1704215))
- Mertens and Ziff explain that the finite-size root of the matching function converges rapidly to the critical density, with empirically observed power-law convergence; the convergence observations are not, by themselves, a rigorous finite-size error bound. ([Mertens–Ziff, 2016](https://arxiv.org/html/1603.07289v2))
- For self-matching lattices, the finite-torus matching expression vanishes at \(p=1/2\) for every system size, but this exact finite-size fact does not make the non-self-matching honeycomb site threshold exact. ([Mertens–Ziff, 2016](https://arxiv.org/html/1603.07289v2))
- **Monte Carlo / Newman–Ziff.**  The Newman–Ziff algorithm samples site or bond configurations efficiently by adding occupied elements in random order and reusing union-find connectivity information. ([Newman–Ziff, 2001](https://doi.org/10.1103/PhysRevE.64.016706))
- The project paper applies a torus criterion equating no-wrapping and cross-wrapping probabilities, described as the Monte Carlo form of the critical-polynomial criterion, to estimate many site and bond thresholds. ([Elisov, 2026](https://arxiv.org/abs/2610.31190))
- **Wrapping-probability theory.**  Pinson gives exact critical scaling-limit winding probabilities on a torus; these formulas are useful for validating finite-size simulations and aspect-ratio conventions, but they do not supply a finite-size bias bound for a particular lattice calculation. ([Pinson, 1994](https://doi.org/10.1007/BF02186762))
- **Critical polynomials.**  Scullard and Jacobsen define a polynomial from a finite repeating basis whose relevant root is exact in special cases and otherwise becomes a high-accuracy approximation as the basis grows. ([Scullard–Jacobsen, 2012](https://arxiv.org/abs/1209.1451); [Scullard–Jacobsen, 2012, DOI](https://doi.org/10.1088/1751-8113/45/49/494004))
- Jacobsen’s periodic Temperley–Lieb transfer-matrix formulation computes large critical polynomials; the paper reports site-threshold estimates typically at roughly \(10^{-8}\)–\(10^{-9}\) numerical precision, including \(0.697040230(5)\) for honeycomb site percolation. ([Jacobsen, 2014](https://arxiv.org/abs/1401.7847); [Jacobsen, 2014, DOI](https://doi.org/10.1088/1751-8113/47/13/135001))
- The graph-polynomial and transfer-matrix literature explicitly treats these values as extrapolated numerical estimates; exact arithmetic for each finite polynomial does not certify the infinite-lattice root without a rigorous extrapolation bound. ([Jacobsen, 2014](https://arxiv.org/abs/1401.7847); [Scullard–Jacobsen, 2020](https://doi.org/10.1103/PhysRevResearch.2.012050))
- **Finite-width transfer operators for rates.**  The project’s finite-cylinder matrix \(M_W(p)\) has finitely many connectivity states and gives a rate through \(-\log\rho(M_W(p))\); the project proves convergence in \(W\), but explicitly states that the resulting cylinder values are approximations rather than proofs of the numerical constants. ([project corridor formulation](../../paper/rare_corridors_journal.md))
- **General planar near-critical tools.**  Gassmann, Manolescu, and Mohanarangan prove a generic arm-separation statement applicable to arbitrary planar percolation models, including site models on bi-periodic planar lattices; combined with RSW it supports quasi-multiplicativity and derivative comparisons. ([Gassmann–Manolescu–Mohanarangan, 2026](https://arxiv.org/abs/2611.26458)) This is theoretical input for planar \(H\) and \(T\), not a direct numerical certificate for \(\tau_H^{\mathrm s}\), \(\tau_T^{\mathrm s}\), or the non-planar \(H^m\).
- **Essential enhancements.**  Tomar’s November 2026 Hexagon preprint proves the essential-enhancement conjecture for site percolation in every dimension and extends the method to fourteen further periodic lattices, including all Archimedean lattices other than the square lattice; some lattice cases use finite computer checks and several main theorems are reported as Lean-checked.  This supports strict-monotonicity and enhancement arguments, but it does not compute the corridor inverse-correlation lengths. ([Tomar, 2026, Hexagon 2611.00465v2](https://hexagonmath.org/2611.00465v2))
- **Planar end structure.**  Li’s 2026 work studies critical and uniqueness thresholds for general planar graphs using end-adapted cutsets and alternating-arm exploration.  It is relevant background for matching-pair phase structure, but its hypotheses and conclusions do not give numerical \(\tau\)-bounds for the periodic triangular, honeycomb, or matching graphs in this corridor. ([Li, 2026](https://arxiv.org/abs/2601.09958))
- **Rigorous confidence intervals.**  Riordan and Walters use the Balister–Bollobás–Walters method to give rigorous \(99.9999\%\)-confidence intervals for site and bond thresholds on the 11 Archimedean lattices, with widths at most \(0.0005\). ([Riordan–Walters, 2007](https://arxiv.org/abs/math/0702232); [Riordan–Walters, 2007, DOI](https://doi.org/10.1103/PhysRevE.76.011110)) These are confidence statements with a specified failure probability, not deterministic interval enclosures of the kind needed for a proof of \(p_*^{\mathrm s}\).
- **Substitution and stochastic domination.**  Wierman’s substitution method gives a rigorous square-site upper bound, and Wierman–Oberly later improved the published square-site upper bound to \(p_c\le0.666894\) using two-stage substitutions and finite boundary-partition comparisons. ([Wierman, 1995](https://doi.org/10.1017/S0963548300001565); [Wierman–Oberly, 2024](https://doi.org/10.1007/978-3-031-62166-6_9))
- Wierman’s hexagonal-site substitution calculation gives the rigorous interval \(0.656246<p_c^{\mathrm{site}}(H)<0.739695\), demonstrating that finite network comparisons can produce deterministic bounds for a honeycomb site threshold, although the interval is much wider than the critical-polynomial estimate. ([Wierman, 2022](https://doi.org/10.1088/1751-8121/ac6916))
- **Recent computer-assisted bounds.**  The Hexagon record 2611.00065v1 reports \(0.556921\le p_c^{\mathrm{site}}(\mathbb Z^2)\le0.6463\), using an exploration-tree lower-bound recursion and a two-stage substitution upper bound, with exact rational and integer arithmetic. ([Hexagon 2611.00065v1](https://hexagonmath.org/2611.00065v1))
- Hexagon 2611.01212v1 reports the improved square-site interval \(0.55855\le p_c\le0.63345\), using a two-layer exploration for the lower bound and coupled boundary partitions with integer transports for the upper bound. ([Hexagon 2611.01212v1](https://hexagonmath.org/2611.01212v1))
- The two 2026 Hexagon records label the submissions primarily AI-generated and state that there is no human understanding or professional mathematician review recorded for the first item; they should therefore be treated as promising computer-assisted templates rather than independently established literature. ([Hexagon 2611.00065v1](https://hexagonmath.org/2611.00065v1); [Hexagon 2611.01212v1](https://hexagonmath.org/2611.01212v1))

### Method-to-certification assessment

| Method | Pure \(p_c\) estimate | Rigorous pure-\(p_c\) bound | Direct certified bound for \(\tau_L^{\mathrm s}(p)\) | Direct certification of \(p_*^{\mathrm s}\), \(a_*^{\mathrm s}\) |
|---|---|---|---|---|
| Newman–Ziff plus Monte Carlo wrapping | Yes, efficiently. ([Newman–Ziff, 2001](https://doi.org/10.1103/PhysRevE.64.016706)) | Not by itself; sampling error and finite-size bias need separate validated control. ([Elisov, 2026](https://arxiv.org/abs/2610.31190)) | No direct rate certificate. | No. |
| Finite-torus matching identity | Exact finite-size identity and exact finite-system probabilities. ([Mertens–Ziff, 2016](https://arxiv.org/html/1603.07289v2)) | Not by itself for the infinite threshold; finite-size convergence needs a certified error estimate. ([Mertens–Ziff, 2016](https://arxiv.org/html/1603.07289v2)) | No. | No. |
| Critical polynomial / periodic transfer matrix | High-precision numerical roots. ([Jacobsen, 2014](https://arxiv.org/abs/1401.7847)) | Only in exactly solvable cases or with an additional rigorous finite-size/extrapolation proof. ([Scullard–Jacobsen, 2012](https://arxiv.org/abs/1209.1451)) | A finite-width eigenvalue can be computed, but the planar-limit error is not automatically certified. ([project corridor formulation](../../paper/rare_corridors_journal.md)) | No existing direct certificate located. |
| Substitution, coupling, max-flow, exact rational arithmetic | Yes where the model comparison is constructed. ([Wierman, 2022](https://doi.org/10.1088/1751-8121/ac6916); [Hexagon 2611.01212v1](https://hexagonmath.org/2611.01212v1)) | Yes, as deterministic stochastic-domination certificates. ([Wierman, 1995](https://doi.org/10.1017/S0963548300001565)) | Not directly; the certificate concerns percolation or boundary-connectivity domination, not an asymptotic exponential rate. | Adaptable in principle, but no direct construction for this corridor was located. |
| Rigorous confidence intervals | Yes, with explicit statistical confidence. ([Riordan–Walters, 2007](https://arxiv.org/abs/math/0702232)) | Probabilistic confidence rather than a deterministic enclosure. ([Riordan–Walters, 2007](https://doi.org/10.1103/PhysRevE.76.011110)) | No. | No. |
| RSW, sharpness, arm separation, BK/FKG | Qualitative phase-transition and scaling control. ([Gassmann–Manolescu–Mohanarangan, 2026](https://arxiv.org/abs/2611.26458); [project corridor formulation](../../paper/rare_corridors_journal.md)) | Not a numerical bound without explicit constants and finite-volume bookkeeping. | Potential theoretical ingredients, but no numerical enclosure located. | No direct certificate. |

### Inferences

- The most promising rigorous architecture is a hybrid: use exact finite-state transfer operators with interval arithmetic for finite-width rates, then prove explicit finite-width and boundary corrections using finite-volume exponential-decay estimates. The project already supplies the qualitative transfer-operator limit and the required finite-range site setting. ([project corridor formulation](../../paper/rare_corridors_journal.md))
- Matching identities can reduce the number of independent pure-lattice threshold computations, but they do not remove the need to bound two off-critical rate functions. ([Grimmett–Li, 2024](https://doi.org/10.1002/rsa.21226); [project corridor formulation](../../paper/rare_corridors_journal.md))
- Substitution-method machinery is relevant mainly as a source of certified finite-volume connectivity inequalities; it must be redesigned to compare exponential connection rates, not merely the existence of an infinite cluster. ([Wierman, 2022](https://doi.org/10.1088/1751-8121/ac6916); [Hexagon 2611.01212v1](https://hexagonmath.org/2611.01212v1))

### Gaps

- No located source gives an explicit, computable finite-width error bound for the project’s \(\tau_L^{(W)}\to\tau_L\) limit at the precision needed to certify \(p_*^{\mathrm s}\) or \(a_*^{\mathrm s}\). ([project corridor formulation](../../paper/rare_corridors_journal.md))
- No located source provides a validated rate computation for the non-planar matching graph \(H^m\), even though finite-range product-measure methods apply to it. ([project corridor formulation](../../paper/rare_corridors_journal.md))

## 3. What would certify \(p_*^{\mathrm s}\) and \(a_*^{\mathrm s}\)?

### Takeaway

The crossover can be certified once one has interval enclosures for both rate functions on a parameter bracket and explicit control of finite-width and finite-volume errors.  Pure-lattice threshold bounds alone cannot do this; the required certificate is a sign-changing enclosure for \(g(p)=\tau_H^{\mathrm s}(p)-\tau_T^{\mathrm s}(1-p)\), followed by monotonicity-based propagation to \(a_*^{\mathrm s}\). ([project corridor formulation](../../paper/rare_corridors_journal.md))

### Cited Findings

- The project defines
  \[
  g^{\mathrm s}(p)=\tau_H^{\mathrm s}(p)-\tau_T^{\mathrm s}(1-p)
  \]
  and states that it is continuous and strictly decreasing on the relevant interval, with a unique zero \(p_*^{\mathrm s}\). ([project corridor formulation](../../paper/rare_corridors_journal.md))
- The project defines
  \[
  a_*^{\mathrm s}=\frac1{\tau_H^{\mathrm s}(p_*^{\mathrm s})},
  \]
  and proves that the logarithmic corridor-width coefficient is selected by this rate equality. ([project corridor formulation](../../paper/rare_corridors_journal.md))
- The pure site corridor lemma requires a subcritical background and a supercritical island:
  \[
  p_c^{\mathrm{site}}(S)<q<p_c^{\mathrm{site}}(L).
  \]
  It uses independent site states, FKG/BK, subadditivity, sharpness, and finite-range exponential estimates; planarity is not required for the finite-range matching-graph island. ([project corridor formulation](../../paper/rare_corridors_journal.md))
- The project’s finite-cylinder calculation establishes convergence of the cylinder rates and of the associated finite-cylinder roots, but explicitly characterizes the cylinder values as approximations rather than proofs of the numerical constants. ([project corridor formulation](../../paper/rare_corridors_journal.md))
- The matching theorem certifies threshold complementarity for the infinite periodic graphs, but it does not state a complementarity identity for the inverse-correlation-length functions. ([Grimmett–Li, 2024](https://doi.org/10.1002/rsa.21226); [project corridor formulation](../../paper/rare_corridors_journal.md))

### Proposed certificate structure

1. **Certified parameter bracket.**  Obtain rational \(p_-<p_+\) inside \((1/2,p_c^{\mathrm{site}}(H))\), with \(p_c^{\mathrm{site}}(H)\) itself enclosed by a rigorous pure-threshold bound.  Wierman’s honeycomb substitution bound demonstrates the type of input available, although its interval is broad. ([Wierman, 2022](https://doi.org/10.1088/1751-8121/ac6916))
2. **Certified finite-width rate intervals.**  Construct the exact finite-state matrices \(M_{H,W}(p)\) and \(M_{T,W}(q)\) with rational polynomial entries in \(p\) and \(q\), and enclose their Perron roots using outward-rounded interval arithmetic or exact algebraic-root isolation.  The transfer-matrix rate formula is the one used in the project. ([project corridor formulation](../../paper/rare_corridors_journal.md))
3. **Certified planar-limit error.**  Prove explicit upper and lower errors between \(\tau_L^{(W)}\) and \(\tau_L\), including seam excursions and boundary conventions.  A qualitative \(W\to\infty\) statement is already present in the project, but a numerical certificate requires explicit constants in the exponential-decay and renewal estimates. ([project corridor formulation](../../paper/rare_corridors_journal.md))
4. **Certified sign test.**  At a candidate \(p\), combine the interval for \(\tau_H^{\mathrm s}(p)\) with the interval for \(\tau_T^{\mathrm s}(1-p)\).  If the resulting interval for \(g^{\mathrm s}(p)\) lies strictly above zero at \(p_-\) and strictly below zero at \(p_+\), strict monotonicity certifies \(p_*^{\mathrm s}\in(p_-,p_+)\). ([project corridor formulation](../../paper/rare_corridors_journal.md))
5. **Certified \(a_*^{\mathrm s}\) interval.**  Use monotonicity of \(\tau_H^{\mathrm s}\) together with the certified \(p_*^{\mathrm s}\)-bracket and the rate enclosures.  In the ideal exact-rate case, \(p_-<p_*^{\mathrm s}<p_+\) gives
   \[
   \tau_H^{\mathrm s}(p_-)> \tau_H^{\mathrm s}(p_*^{\mathrm s})>
   \tau_H^{\mathrm s}(p_+)>0,
   \]
   hence
   \[
   \frac1{\tau_H^{\mathrm s}(p_-)}
   <a_*^{\mathrm s}<
   \frac1{\tau_H^{\mathrm s}(p_+)}.
   \]
   In an implementation, each endpoint must be widened by the certified rate-enclosure error. ([project corridor formulation](../../paper/rare_corridors_journal.md))

### Inferences

- A proof of \(p_*^{\mathrm s}\) need not first determine \(p_c^{\mathrm{site}}(H)\) to high precision: a coarse rigorous interval sufficient to contain the crossover, together with certified rate signs, is enough. ([Wierman, 2022](https://doi.org/10.1088/1751-8121/ac6916); [project corridor formulation](../../paper/rare_corridors_journal.md))
- A deterministic \(a_*^{\mathrm s}\) bound is harder than a deterministic pure-threshold bound because it requires quantitative information about the exponential decay rate, not only whether an infinite cluster exists. ([project corridor formulation](../../paper/rare_corridors_journal.md))
- The non-planarity of \(H^m\) blocks a direct extension of planar crossing technology, but not a finite-state or finite-volume algorithm: \(H^m\) is still periodic, finite-range, bounded-degree, and governed by an independent site product measure. ([project corridor formulation](../../paper/rare_corridors_journal.md))
- The finite-torus matching criterion is well suited for producing a high-quality conjectural value for the crossover computation, while interval transfer operators plus explicit truncation bounds are the natural route to a proof-quality bracket. ([Mertens–Ziff, 2016](https://arxiv.org/html/1603.07289v2); [project corridor formulation](../../paper/rare_corridors_journal.md))

### Gaps

- No numerical value or certified interval for \(p_*^{\mathrm s}\) or \(a_*^{\mathrm s}\) was found in the literature reviewed here. ([project corridor formulation](../../paper/rare_corridors_journal.md))
- No source was found that combines a matching-pair identity, a critical-polynomial computation, and a rigorous finite-width error analysis for inverse-correlation lengths. ([Mertens–Ziff, 2016](https://doi.org/10.1103/PhysRevE.94.062152); [Jacobsen, 2014](https://doi.org/10.1088/1751-8113/47/13/135001); [project corridor formulation](../../paper/rare_corridors_journal.md))
- The 2026 computer-assisted square-site records provide useful exact-arithmetic design patterns, but they do not address honeycomb/triangular inverse-correlation lengths and their provenance statements call for independent human verification before treating them as settled results. ([Hexagon 2611.00065v1](https://hexagonmath.org/2611.00065v1); [Hexagon 2611.01212v1](https://hexagonmath.org/2611.01212v1))
- The 2026 enhancement and end-structure papers improve the theoretical toolkit for site percolation, but I found no construction in them that converts their conclusions into numerical interval bounds for \(g^{\mathrm s}(p)\). ([Tomar, 2026, Hexagon 2611.00465v2](https://hexagonmath.org/2611.00465v2); [Li, 2026](https://arxiv.org/abs/2601.09958))

### Bibliographic metadata for the main algorithmic sources

- Stephan Mertens and Robert M. Ziff, “Percolation in Finite Matching Lattices,” *Physical Review E* **94**, 062152 (2016), DOI [10.1103/PhysRevE.94.062152](https://doi.org/10.1103/PhysRevE.94.062152), arXiv:[1603.07289](https://arxiv.org/abs/1603.07289). ([arXiv record](https://arxiv.org/abs/1603.07289))
- Christian R. Scullard and Jesper Lykke Jacobsen, “Transfer matrix computation of generalised critical polynomials in percolation,” *Journal of Physics A: Mathematical and Theoretical* **45**, 494004 (2012), DOI [10.1088/1751-8113/45/49/494004](https://doi.org/10.1088/1751-8113/45/49/494004), arXiv:[1209.1451](https://arxiv.org/abs/1209.1451). ([arXiv record](https://arxiv.org/abs/1209.1451))
- Jesper Lykke Jacobsen, “High-precision percolation thresholds and Potts-model critical manifolds from graph polynomials,” *Journal of Physics A: Mathematical and Theoretical* **47**, 135001 (2014), DOI [10.1088/1751-8113/47/13/135001](https://doi.org/10.1088/1751-8113/47/13/135001), arXiv:[1401.7847](https://arxiv.org/abs/1401.7847). ([arXiv record](https://arxiv.org/abs/1401.7847))
- Jesper Lykke Jacobsen, “Critical points of Potts and \(O(N)\) models from eigenvalue identities in periodic Temperley–Lieb algebras,” *Journal of Physics A: Mathematical and Theoretical* **48**, 454003 (2015), DOI [10.1088/1751-8113/48/45/454003](https://doi.org/10.1088/1751-8113/48/45/454003), arXiv:[1507.03027](https://arxiv.org/abs/1507.03027). ([arXiv record](https://arxiv.org/abs/1507.03027))
- Mark E. J. Newman and Robert M. Ziff, “A fast Monte Carlo algorithm for site or bond percolation,” *Physical Review E* **64**, 016706 (2001), DOI [10.1103/PhysRevE.64.016706](https://doi.org/10.1103/PhysRevE.64.016706), arXiv:[cond-mat/0101295](https://arxiv.org/abs/cond-mat/0101295). ([APS/arXiv record](https://arxiv.org/abs/cond-mat/0101295))
- Oliver Riordan and Mark Walters, “Rigorous confidence intervals for critical probabilities,” *Physical Review E* **76**, 011110 (2007), DOI [10.1103/PhysRevE.76.011110](https://doi.org/10.1103/PhysRevE.76.011110), arXiv:[math/0702232](https://arxiv.org/abs/math/0702232). ([arXiv record](https://arxiv.org/abs/math/0702232))
- Geoffrey R. Grimmett and Zhongyang Li, “Percolation critical probabilities of matching lattice-pairs,” *Random Structures & Algorithms* **65**, 832–856 (2024), DOI [10.1002/rsa.21226](https://doi.org/10.1002/rsa.21226), arXiv:[2205.02734](https://arxiv.org/abs/2205.02734). ([arXiv record](https://arxiv.org/abs/2205.02734))
- Geoffrey R. Grimmett and Zhongyang Li, “Hyperbolic Site Percolation,” *Random Structures & Algorithms* **66**, e21262 (2025 record; accepted 2024), DOI [10.1002/rsa.21262](https://doi.org/10.1002/rsa.21262), arXiv:[2203.00981](https://arxiv.org/abs/2203.00981). ([DOI record](https://doi.org/10.1002/rsa.21262))
- Michael F. Sykes and John W. Essam, “Exact critical percolation probabilities for site and bond problems in two dimensions,” *Journal of Mathematical Physics* **5**, 1117–1127 (1964), DOI [10.1063/1.1704215](https://doi.org/10.1063/1.1704215). ([DOI record](https://doi.org/10.1063/1.1704215))
- John C. Wierman, “Bond percolation on honeycomb and triangular lattices,” *Advances in Applied Probability* **13**, 298–313 (1981), DOI [10.2307/1426685](https://doi.org/10.2307/1426685). ([DOI record](https://doi.org/10.2307/1426685))
- Paul N. Suding and Robert M. Ziff, “Site percolation thresholds for Archimedean lattices,” *Physical Review E* **60**, 275–283 (1999), DOI [10.1103/PhysRevE.60.275](https://doi.org/10.1103/PhysRevE.60.275). ([DOI record](https://doi.org/10.1103/PhysRevE.60.275))
- Xiaomei Feng, Youjin Deng, and Henk W. J. Blöte, “Percolation transitions in two dimensions,” *Physical Review E* **78**, 031136 (2008), DOI [10.1103/PhysRevE.78.031136](https://doi.org/10.1103/PhysRevE.78.031136). ([DOI record](https://doi.org/10.1103/PhysRevE.78.031136))
- Christian R. Scullard and Jesper Lykke Jacobsen, “Bond percolation thresholds on Archimedean lattices from critical polynomial roots,” *Physical Review Research* **2**, 012050 (2020), DOI [10.1103/PhysRevResearch.2.012050](https://doi.org/10.1103/PhysRevResearch.2.012050), arXiv:[1910.12376](https://arxiv.org/abs/1910.12376). ([arXiv record](https://arxiv.org/abs/1910.12376))
- Haru T. Pinson, “Critical percolation on the torus,” *Journal of Statistical Physics* **75**, 1167–1177 (1994), DOI [10.1007/BF02186762](https://doi.org/10.1007/BF02186762). ([DOI record](https://doi.org/10.1007/BF02186762))
- John C. Wierman, “Substitution Method Critical Probability Bounds for the Square Lattice Site Percolation Model,” *Combinatorics, Probability and Computing* **4**, 181–188 (1995), DOI [10.1017/S0963548300001565](https://doi.org/10.1017/S0963548300001565). ([DOI record](https://doi.org/10.1017/S0963548300001565))
- Jacob van den Berg and Alexey Ermakov, “A new lower bound for the critical probability of site percolation on the square lattice,” *Random Structures & Algorithms* **8**, 199–212 (1996), DOI [10.1002/(SICI)1098-2418(199605)8:3<199::AID-RSA4>3.0.CO;2-T](https://doi.org/10.1002/(SICI)1098-2418(199605)8:3%3C199::AID-RSA4%3E3.0.CO;2-T). ([DOI record](https://doi.org/10.1002/(SICI)1098-2418(199605)8:3%3C199::AID-RSA4%3E3.0.CO;2-T))
- John C. Wierman, “New bounds for the site percolation threshold of the hexagonal lattice,” *Journal of Physics A: Mathematical and Theoretical* **55**, 224017 (2022), DOI [10.1088/1751-8121/ac6916](https://doi.org/10.1088/1751-8121/ac6916). ([DOI record](https://doi.org/10.1088/1751-8121/ac6916))
- John C. Wierman and Samuel P. Oberly, “A New Upper Bound for the Site Percolation Threshold of the Square Lattice,” in *Combinatorics, Graph Theory and Computing*, Springer Proceedings in Mathematics & Statistics **462**, 129–138 (2024), DOI [10.1007/978-3-031-62166-6_9](https://doi.org/10.1007/978-3-031-62166-6_9). ([DOI record](https://doi.org/10.1007/978-3-031-62166-6_9))
- Tejasvi Singh Tomar, “Essential enhancements of site percolation in every dimension and on periodic lattices,” Hexagon preprint **2611.00465v2** (15 November 2026 record; current version 29 November 2026), no DOI assigned, [record](https://hexagonmath.org/2611.00465v2). ([Hexagon record](https://hexagonmath.org/2611.00465v2))
- Zhongyang Li, “Planar Site Percolation, End Structure, and the Benjamini–Schramm Conjecture,” arXiv:[2601.09958v2](https://arxiv.org/abs/2601.09958), submitted 15 January 2026 and revised 15 February 2026, arXiv-issued DOI [10.48550/arXiv.2601.09958](https://doi.org/10.48550/arXiv.2601.09958). ([arXiv record](https://arxiv.org/abs/2601.09958))
