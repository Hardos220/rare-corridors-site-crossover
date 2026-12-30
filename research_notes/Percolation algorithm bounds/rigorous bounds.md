# Rigorous and computer-assisted bounds for inverse correlation lengths

## 1. What is rigorously bounded and which inequalities are usable

### Scope and notation

For a periodic finite-range graph \(L\), write
\[
\phi_{L,p}(u,v)=\mathbb P^L_p(u\leftrightarrow v),\qquad
\xi_{L,p}(z)=-\lim_{m\to\infty}m^{-1}\log\phi_{L,p}(o,o+mz).
\]
For the corridor problem, \(\tau_L(p)\) is the minimum of \(\xi_{L,p}(z)\) over vectors with one unit of normal \(y\)-displacement. In the \((A,B)\) coordinates used by the project, reflection symmetry and convexity reduce this to \(\tau_L(p)=\xi_{L,p}(D)/2\), \(D=2B-A\). The logarithmic-corridor theorem then uses \(L=H\) and the appropriately scaled/oriented \(T^*\) (bond case), or the matching-graph formulation for site percolation. [Project theorem note](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md); [Campanino–Ioffe, DOI 10.1214/aop/1023481005](https://doi.org/10.1214/aop/1023481005)

The central rigor issue is that a finite-cylinder Perron root is not automatically the planar \(\tau_L\): the cylinder creates seam-wrapping paths, and the finite-width rate needs a \(W\)-dependent seam-excursion estimate. A finite torus or Monte Carlo estimate therefore gives an estimator, not a certificate for the infinite-volume rate. [Project theorem note, §8](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md#8-why-the-pure-cylinder-calculation-converges); [Elisov et al., arXiv:2610.31190](https://arxiv.org/abs/2610.31190)

### Foundational background: existence, positivity, and sharpness

- FKG gives the basic supermultiplicativity
  \[
  \phi_{L,p}(o,o+(m+n)z)\ge
  \phi_{L,p}(o,o+mz)\,
  \phi_{L,p}(o,o+nz),
  \]
  after translating the second event. Hence \(a_m=-\log\phi_{L,p}(o,o+mz)\) is subadditive and
  \[
  \xi_{L,p}(z)=\inf_{m\ge1}\frac{-\log\phi_{L,p}(o,o+mz)}m.
  \]
  This is the rigorous finite-box starting point: every finite connection probability gives an **upper** bound on \(\xi\) (and thus on \(\tau\)), but not a lower bound by itself. [Project theorem note, §2](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md#2-the-pure-graph-decay-lemma); [van den Berg–Kesten, DOI 10.2307/3213860](https://doi.org/10.2307/3213860)

- Menshikov and Aizenman–Barsky proved sharpness: below \(p_c\), cluster radius/diameter decays exponentially; Antunović–Veselić extended the susceptibility and exponential cluster-volume conclusions to quasi-transitive graphs and to both site and edge models. For a periodic tiling, this supplies \(\xi_{L,p}(z)>0\) and the exponential tail needed to control endpoint sums. [Aizenman–Barsky, DOI 10.1007/BF01212322](https://doi.org/10.1007/BF01212322); [Antunović–Veselić, DOI 10.1007/s10955-007-9459-x](https://doi.org/10.1007/s10955-007-9459-x)

- Campanino–Ioffe–Chayes’ Ornstein–Zernike theory gives, in appropriate cones, the sharper asymptotic
  \[
  \phi_{p}(0,x)\asymp |x|^{-(d-1)/2}e^{-\xi_p(x)}
  \]
  (with model- and direction-dependent prefactors). This is useful analytically for proving that transverse endpoint sums only change a prefactor, but it is not by itself a finite, machine-checkable numerical certificate. [Campanino–Ioffe, DOI 10.1214/aop/1023481005](https://doi.org/10.1214/aop/1023481005); [Campanino–Chayes–Chayes, bibliographic record](https://zbmath.org/authors?q=ai%3Acampanino.massimo)

### Explicit finite-box upper bounds on \(\tau\)

- If a finite rectangle/box \(R\) contains a connection event of probability \(q>0\) between two boundary windows separated by normal distance \(r\), then
  \[
  \tau_L(p)\le -\frac{\log q}{r}
  \]
  up to a fixed \(O(1)\) endpoint correction. A particularly clean version in the project uses a connection from \(o\) to \(o+kD\), giving
  \[
  \tau_L(p)\le-\frac{\log q}{2k}.
  \]
  The event can be enumerated exactly in a finite box; for rational \(p\), \(q\) can be a rational number, and the inequality can be checked without evaluating a logarithm. [Project theorem note, §8 and “Vérifiable numerical bounds”](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors.md#проверяемые-численные-границы)

- The proof is a finite-box version of FKG concatenation: translate a fixed local connection \(m\) times, apply FKG, and divide \(-\log\) of the product by total displacement. The finite box must include the whole local witness; truncating an event without accounting for paths leaving the box invalidates the claimed probability. [Project theorem note, Lemma 2.2](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md#lemma-22-finite-local-bridge)

### Weighted first-exit bounds giving lower bounds on \(\tau\)

- A usable converse is obtained by cutting a self-avoiding connection into successive first exits from finite neighborhoods. Let \(E_{u,v}\) be the event that a path starting at boundary type \(u\) reaches \(v\) as its first exit from the chosen finite box. If \(s\ge0\) satisfies, for every finite boundary type \(u\),
  \[
  \sum_v \mathbb P_p(E_{u,v})\,e^{s\,|y(v-u)|}<1,
  \tag{E}
  \]
  then BK applied to the edge-disjoint first-exit witnesses gives
  \[
  \mathbb P_p(u\leftrightarrow\{y\ge \ell\})
  \le C_M e^{-s\ell},
  \qquad\text{hence}\qquad
  \tau_L(p)\ge s.
  \]
  In the project’s \(Y=3y\) normalization, use \(q>1\) and check the rational inequality
  \[
  \sum_v \mathbb P_p(E_{u,v})q^{|Y(v-u)|}<1
  \quad\Longrightarrow\quad
  \tau_L(p)\ge 3\log q.
  \]
  Outward-rounded probabilities make this a deterministic certificate. [Project derivation and implementation specification](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors.md#проверяемые-численные-границы); [BK inequality, DOI 10.2307/3213860](https://doi.org/10.2307/3213860)

- The box radius \(M\) is a genuine truncation parameter. The certificate is valid for any finite \(M\), but convergence to the true \(\tau\) requires increasing \(M\); exponential decay supplies the tail control needed to show that every \(s<\tau\) eventually passes (E). A practical proof should publish the exact state-transition table, outward rounding rule, and the checked maximum over boundary orbits. [Project derivation](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors.md#проверяемые-численные-границы); [Antunović–Veselić, DOI 10.1007/s10955-007-9459-x](https://doi.org/10.1007/s10955-007-9459-x)

### Differential inequalities and finite-size criteria

- Duminil-Copin–Tassion define, in the \(\beta\)-parameterization \(p=1-e^{-\beta}\),
  \[
  \varphi_\beta(S)=
  \sum_{x\in S}\sum_{y\notin S}
  (1-e^{-\beta J_{x,y}})
  \mathbb P_\beta(0\stackrel S\longleftrightarrow x).
  \]
  For \(f_\Lambda(\beta)=\mathbb P_\beta(0\leftrightarrow\Lambda^c)\), Russo’s formula and BK yield
  \[
  f_\Lambda'(\beta)\ge
  \frac1\beta
  \inf_{\substack{S\subset\Lambda\\0\in S}}\varphi_\beta(S)
  \bigl(1-f_\Lambda(\beta)\bigr).
  \tag{D1}
  \]
  If \(\varphi_\beta(S)<1\) for one finite \(S\ni0\), then
  \[
  \chi(\beta)\le \frac{|S|}{1-\varphi_\beta(S)},
  \qquad
  \mathbb P_\beta(0\leftrightarrow\Lambda_n^c)
  \le \varphi_\beta(S)^{\lfloor n/L\rfloor}
  \tag{D2}
  \]
  for a suitable \(L\) containing \(S\). [Duminil-Copin–Tassion, arXiv:1502.03050](https://arxiv.org/abs/1502.03050)

- For a computer-assisted upper bound on a critical point, one can enumerate \(\varphi_p(S)\) exactly or with outward-rounded interval arithmetic on a finite \(S\). Finding \(\varphi_p(S)<1\) proves subcriticality at \(p\), while a finite-size crossing criterion with probability above a certified dependent-percolation threshold proves supercriticality. This is normally much easier to certify than a sharp \(\tau_L(p)\), but the resulting decay exponent is usually non-optimal. [Duminil-Copin–Tassion, arXiv:1502.03050](https://arxiv.org/abs/1502.03050); [Riordan–Walters, DOI 10.1103/PhysRevE.76.011110](https://doi.org/10.1103/PhysRevE.76.011110)

- A standard block proof uses a finite block event \(E_e\) depending only on the two blocks adjacent to a coarse edge. Vertex-disjoint coarse edges use disjoint microscopic regions, so the induced coarse bond field is 1-independent. Riordan–Walters quote the Balister–Bollobás–Walters criterion that a 1-independent bond field on \(\mathbb Z^2\) with edge-open probability at least \(0.8639\) percolates. If the finite event probability is rigorously above \(0.8639\), this proves \(p_c\le p\). Their reported 99.9999% intervals used random sampling rather than exact enumeration, so they are rigorous confidence intervals, not deterministic interval proofs. [Ball, arXiv:1312.0961, §2](https://arxiv.org/abs/1312.0961); [Riordan–Walters, arXiv:math/0702232](https://arxiv.org/abs/math/0702232)

- For subcritical corridor estimates, the corresponding contour/block argument is quantitative:
  \[
  \mathbb P(\text{a length-}L\text{ crossing fails})
  \le C(L+d+1)^2e^{-cd}
  \]
  in a supercritical triangular phase, because failure produces a dual subcritical crossing. In the logarithmic corridor construction, \(r_n=K\log n\) frame depth and \(n/r_n\) disjoint windows give
  \[
  \mathbb P(\text{no successful window})
  \le
  \exp\!\left[-c\frac n{r_n}
 e^{-(\tau_L(p)+\varepsilon)w}\right].
  \]
  Thus the transition is at \(a\tau_L(p)=1\), but the constants and the endpoint/interface construction must be certified if this is to be a proof rather than a heuristic. [Project theorem note, §§4–7](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md#4-upper-bound-no-percolation-when-a-tau_lp1)

### Coupling and stochastic-comparison alternatives

- Bernoulli thinning gives a rigorous monotone coupling: sample at \(q>p\), then retain each open edge independently with probability \(p/q\). This proves monotonicity of \(\tau_L\) and is useful for propagating bounds between sampled parameter values. The project note also derives continuity and strict decrease on the subcritical interval by combining this coupling with the exponential cluster-size tail. [Project theorem note, Lemma 2.3](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md#lemma-23-properties-of-the-rate); [Antunović–Veselić, DOI 10.1007/s10955-007-9459-x](https://doi.org/10.1007/s10955-007-9459-x)

- Vanneuville gives a non-differential-inequality route. With a ghost field of intensity \(h\), let \(m_h(p)=\mathbb P_{p,h}(C_o\cap\mathcal G\ne\varnothing)\) and \(q=p(1-m_h(p))\). Then
  \[
  \psi_n(q)\le
  \frac{\psi_n(p)}{1-m_h(p)}e^{-hn},
  \qquad
  \psi_n(p)=\mathbb P_p(|C_o|\ge n).
  \]
  The proof is an exploration coupling: conditioning on no green vertex is stochastically dominated by lowering \(p\). This is attractive for certificate design when a finite exploration can bound pivotal probabilities uniformly. [Vanneuville, arXiv:2304.12110](https://arxiv.org/abs/2304.12110); [Annales Henri Lebesgue DOI 10.5802/ahl.230](https://doi.org/10.5802/ahl.230)

- The 2026 revision by Gomes–Pereira–Sanchis gives explicit coupling upper bounds for \(p_c\) in higher-dimensional site and bond percolation. For non-oriented bond percolation on \(\mathbb Z^d\), it defines \(p^*(d)\) as the unique root of
  \[
  \prod_{i=0}^2\left(1-(1-p)^{\lfloor(d+i)/3\rfloor}\right)
  =
  2-\sum_{i=0}^2(1-p)^{\lfloor(d+i)/3\rfloor},
  \]
  and proves \(p_c(d)\le p^*(d)\). This is background for coupling-based bounds, not a direct \(\tau_H\) certificate for the planar tilings. [Gomes–Pereira–Sanchis, arXiv:2106.10388v2](https://arxiv.org/abs/2106.10388)

### Recent post-2610.31190 developments

- D’Alimonte–Gassmann prove joint analyticity of the subcritical FK mass in \((p,x)\) using an FK–Ruelle operator, a spectral-radius identity, Kato perturbation theory, and a cluster expansion. For \(q=1\), this is conceptually relevant to Bernoulli correlation lengths: it supports continuity/analyticity and isolated-root arguments, but it does not supply numerical interval bounds for \(H\) or \(T^*\). [arXiv:2610.23843](https://arxiv.org/abs/2610.23843); [HTML, theorem and mass definition](https://arxiv.org/html/2610.23843v1)

- Panis–Schapira prove a partial reversal of the Simon–Lieb inequality in \(d>6\), with applications to uniform \(\varphi_{p_c}(S)\) bounds and critical two-point estimates. It is not directly applicable to the two-dimensional \(k\)-uniform tilings, but the design principle—turning a finite-set connectivity inequality into a computable lower/upper comparison—is relevant to future finite-box certificates. [arXiv:2605.30299](https://arxiv.org/abs/2605.30299)

- The 2610.31190 paper itself uses Newman–Ziff sampling, exact binomial convolution, a monotone finite-torus root \(R_e(p)+R_x(p)=1\), validation against exact small tori, and \(1.4\times10^{10}\) atlas samples. Those are strong statistical and algorithmic methods, but the paper explicitly relies on scaling-limit universality and finite-size checks; they do not certify \(\tau_L\), \(p_*\), or \(a_*\) in the mathematical sense. [arXiv:2610.31190, §§III.1–III.4](https://arxiv.org/html/2610.31190v1); [code/data DOI 10.5281/zenodo.23533708](https://doi.org/10.5281/zenodo.23533708)

## 2. Certification of \(p_*\) and \(a_*\), rather than only finite-cylinder rates

### The target equations

For the bond problem, let \(t=p_c(T)\), \(h=p_c(H)=1-t\), and define
\[
g(p)=\tau_H(p)-\tau_{T^*}(1-p),\qquad p\in(t,h).
\]
The required constants are the unique root and its reciprocal rate:
\[
g(p_*)=0,\qquad a_*=\frac1{\tau_H(p_*)}.
\]
The project theorem proves that \(\tau_H\) is continuous and strictly decreasing, while \(p\mapsto\tau_{T^*}(1-p)\) is strictly increasing; endpoint signs are
\[
\tau_H(t)>0=\tau_{T^*}(h),\qquad
\tau_H(h)=0<\tau_{T^*}(t).
\]
Therefore \(g\) has exactly one zero. [Project theorem note, §7](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md#7-the-unique-crossover); [Campanino–Ioffe, DOI 10.1214/aop/1023481005](https://doi.org/10.1214/aop/1023481005)

For site percolation, do not substitute the bond dual graph blindly. The exact finite-range planar identity is
\[
p_c^{\rm site}(G)+p_c^{\rm site}(G^m)=1,
\]
where \(G^m\) is the matching graph, obtained by joining vertices on a common face. The site crossover must use the rate of the correct matching-graph background; the honeycomb matching graph is generally non-planar but remains periodic and finite-range. [Project theorem note, §9](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md#9-site-percolation-extension); [Bollobás–Riordan, arXiv:math/0606149](https://arxiv.org/abs/math/0606149)

### A deterministic interval certificate for the root

At rational sample parameters \(p\), compute certified intervals
\[
  \underline\tau_H(p)\le\tau_H(p)\le\overline\tau_H(p),
  \qquad
  \underline\tau_T(q)\le\tau_{T^*}(q)\le\overline\tau_T(q).
\]
These can be produced by the weighted first-exit lower bound (E) and a finite local bridge upper bound. A root bracket \([p_-,p_+]\) is certified if
\[
\underline\tau_H(p_-)
   >\overline\tau_T(1-p_-)
\tag{S+}
\]
and
\[
\overline\tau_H(p_+)
   <\underline\tau_T(1-p_+).
\tag{S-}
\]
The first inequality proves \(g(p_-)>0\), the second proves \(g(p_+)<0\). Strict monotonicity then proves
\[
p_*\in[p_-,p_+]
\]
without assuming a finite-cylinder extrapolation law. Use interval arguments for \(1-p\), not point evaluation: for an interval \(P=[p_-,p_+]\), the dual parameter interval is \(1-P=[1-p_+,1-p_-]\), and monotonicity should be used to avoid interval overestimation.

The same procedure can be implemented with exact rational comparisons. If a bridge probability is \(r/s\) and the displacement is an integer \(m\), compare candidate rates by cross-multiplication:
\[
\frac{r_1}{s_1}^{\,m_2}
\quad\text{versus}\quad
\frac{r_2}{s_2}^{\,m_1};
\]
this avoids floating-point logarithms. The project’s `strip_certify_summary.py` follows this principle. [Project certificate code](file:///C:/Cursor/Math_problems/percolation_k_uniform/analysis/strip_certify_summary.py); [project algorithm note](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors.md#проверяемые-численные-границы)

### Propagating the root bracket to \(a_*\)

Since \(\tau_H\) is decreasing and positive on \((t,h)\),
\[
\underline\tau_H(p_+)\le\tau_H(p_*)\le\overline\tau_H(p_-).
\]
Consequently a certified interval for \(a_*\) is
\[
\boxed{
\frac1{\overline\tau_H(p_-)}
\le a_*
\le
\frac1{\underline\tau_H(p_+)}
}.
\]
If the rate enclosures are obtained only on a parameter mesh, use monotonicity to extend them between mesh points; the extension is rigorous but can be wide. A tighter result requires a certified modulus of continuity or direct rate certificates at the two root endpoints. [Project theorem note, §§2 and 7](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md#7-the-unique-crossover)

### How to certify finite-cylinder computations

Let \(C_W(L)\) be the quotient by transverse period \(WA\), and let \(M_W(p)\) be the nonnegative transfer matrix for marked-component survival across one transfer period. Perron–Frobenius gives
\[
\tau_L^{(W)}(p)=-\frac1{\ell_{\rm per}}\log\rho(M_W(p)),
\]
where \(\ell_{\rm per}\) is the corresponding longitudinal \(y\)-advance. [Project theorem note, §8](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md#8-why-the-pure-cylinder-calculation-converges)

A machine-checkable spectral enclosure can be obtained without trusting an eigensolver:

- For a positive rational vector \(f\), the Collatz–Wielandt inequalities give
  \[
  \min_i\frac{(M f)_i}{f_i}
  \le\rho(M)\le
  \max_i\frac{(M f)_i}{f_i}.
  \]
  With interval entries \(M_{ij}\in[M^-_{ij},M^+_{ij}]\), use \(M^-\) for the lower bound and \(M^+\) for the upper bound, with outward rounding. Reducible matrices should first be decomposed into strongly connected components and the maximal component radius selected.

- A verified sub-eigenvector \(M^\top f\ge r f\), \(f\ge0\), proves \(\rho(M)\ge r\), hence
  \[
  \tau_L^{(W)}(p)\le-\ell_{\rm per}^{-1}\log r.
  \]
  Dually, \(M f\le Rf\) proves \(\rho(M)\le R\) and gives a lower bound on the cylinder rate. Rational \(f,r,R\) make these inequalities exactly checkable. [Project certificate note](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors.md#проверяемые-численные-границы); [Perron–Frobenius interval algorithm documentation](https://juliaintervals.github.io/IntervalLinearAlgebra.jl/stable/api/eigenvalues)

- A cylinder-to-plane correction is mandatory. A path that makes a seam excursion and returns has a lifted planar connection crossing transverse distance \(W-O(1)\), so sharp exponential decay gives a factor at most \(Ce^{-cW}\) per excursion. Summing \(m\) excursions by a renewal majorant yields a geometric correction once \(Ce^{-cW}<1\). Thus, for a prescribed \(\varepsilon\), choose \(W\) so that the certified renewal majorant changes the longitudinal rate by at most \(\varepsilon\), and then enclose
  \[
  \tau_L(p)\in
  [\,\tau_L^{(W)}(p)-\varepsilon,\,
     \tau_L^{(W)}(p)+\varepsilon\,].
  \]
  The correction is not justified by simply observing numerical convergence in \(W\); the seam-excursion probability and its combinatorial entropy must appear in the certificate. [Project theorem note, Lemma 8.1](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md#lemma-81)

### Why a finite-cylinder root alone is insufficient

The finite-width root
\[
\tau_H^{(W)}(p_W)=\tau_{T^*}^{(W')}(1-p_W)
\]
is evidence for \(p_*\), but is not a proof of \(p_*\) unless all of the following are supplied:

1. exact graph/transfer-state definitions and all boundary conventions;
2. certified interval enclosures for both spectral radii;
3. a rigorously bounded seam-excursion correction for each width;
4. the scale conversion \(3e_2=A+B\) for the \(T^*\) transfer step;
5. a sign bracket for the infinite-volume \(g(p)\), not merely a small residual at \(p_W\);
6. monotonicity/continuity (or analyticity) of the infinite-volume rates to establish uniqueness and propagate the bracket to \(a_*\).

The 2610.31190 torus estimator has an exact finite-torus root and extensive validation, but it deliberately invokes scaling-limit universality and finite-size extrapolation; those assumptions do not supply items 2–5 above. [Elisov et al., arXiv:2610.31190, §III.2](https://arxiv.org/html/2610.31190v1#S3.SS2); [D’Alimonte–Gassmann, arXiv:2610.23843](https://arxiv.org/abs/2610.23843)

## 3. Algorithms, resource implications, and source inventory

### Exact finite-box and frontier algorithms

- **Finite-box connectivity probabilities.** For a fixed box, exact enumeration over all \(2^{|E|}\) bond/site states is feasible only for very small boxes. A frontier dynamic program is preferable: process edges/sites in a scan order, retain the connectivity partition of the active frontier, and accumulate a rational probability or an integer polynomial in \(p\). For planar bond transfer, noncrossing partitions reduce the state count; for matching graphs and general periodic tilings, arbitrary set partitions can occur and the state count grows much faster.

- **Weighted-exit DP.** The same frontier state can carry first moments of \(q^{\Delta Y}\), or a vector of weights for each possible first exit. At each transition, round probability masses upward. The final row sums are the left side of (E); checking them below \(1\) is a short, independently reproducible certificate for a lower bound on \(\tau\). The project’s compact frontier implementation uses this idea and includes discarded-state mass in the upper bound. [Project implementation specification](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors.md#проверяемые-численные-границы)

- **Transfer matrix.** The matrix dimension is the number of frontier connectivity states, roughly exponential in transverse width \(W\) (Catalan-like for strictly planar connectivity; Bell/set-partition growth when nonplanar matching edges are present). Sparse matrix-vector multiplication is normally preferable to dense eigensolvers. Memory is \(O(S)\)–\(O(Sd_{\rm trans})\) for \(S\) reachable states; time is \(O(P S d_{\rm trans})\) per \(P\) transfer periods, before arbitrary-precision overhead.

- **Verified PF computation.** Floating-point Arnoldi or power iteration is useful for locating a candidate \(f\), but the final certificate should use rational/interval residual inequalities \(M^\top f\ge rf\) or Collatz–Wielandt bounds. Interval widths from \(p\)-uncertainty and probability truncation should be accumulated outward, not estimated statistically. [IntervalLinearAlgebra PF documentation](https://juliaintervals.github.io/IntervalLinearAlgebra.jl/stable/api/eigenvalues)

### Block/contour and confidence algorithms

- The Riordan–Walters/Balister–Bollobás–Walters method reduces an infinite planar lattice to a 1-independent coarse process. It can be very sharp, but exact event probabilities on large blocks are expensive; their published \(99.9999\%\) intervals use repeated simulation and a binomial tail, so the confidence statement is rigorous only under the stated sampling protocol, not a deterministic bound for every random seed. [Riordan–Walters, DOI 10.1103/PhysRevE.76.011110](https://doi.org/10.1103/PhysRevE.76.011110); [Ball, arXiv:1312.0961](https://arxiv.org/abs/1312.0961)

- A recent computer-assisted note reports deterministic exact-rational programs proving
  \[
  0.556921\le p_c^{\rm site}(\mathbb Z^2)\le0.6463.
  \]
  Its lower bound uses a scalar interval recursion for the van den Berg–Ermakov growth-process comparison; its upper bound uses two-stage \(4\times4\) substitution regions. The programs use exact rational and integer arithmetic, which is a useful model for a reproducible certificate. The source explicitly says the note was written with Claude and had not been reviewed by a professional mathematician; treat it as an algorithmic preprint to audit, not as established peer-reviewed authority. [Giraudin, Hexagon:2611.00065v1](https://hexagonmath.org/2611.00065v1); [van den Berg–Ermakov reference listed there](https://kaust-a-laut.github.io/pdfs/z2-site-lower-bound-0.5567-proof.pdf)

- Wierman’s substitution method and its later refinements provide rigorous upper bounds on planar site thresholds by stochastic domination of finite substitution regions. They are useful for certifying \(p_c\), but they do not directly bound a directional inverse correlation length unless the substitution event is designed as a weighted crossing/decay event. [Wierman, “Substitution method critical probability bounds”](https://doi.org/10.1017/S0963548300000547); [Wierman–Oberly, DOI 10.1007/978-3-031-62166-6_9](https://doi.org/10.1007/978-3-031-62166-6_9)

### Resource estimates for the \(p_*,a_*\) program

- **Best proof-oriented route:** use finite-box weighted-exit lower certificates and finite local bridges for both pure backgrounds. This avoids the cylinder seam entirely, but the state space is exponential in the box radius/width. It is naturally parallel over \(p\), boundary orbits, and the two lattice families; exact rational arithmetic is CPU- and memory-heavy but produces compact final inequalities.

- **Best hybrid route:** use a transfer matrix to find candidate \(p_*,W\), then rerun only a narrow \(p\)-bracket with interval PF and a seam-excursion certificate. This reduces expensive exact work, but the seam proof and interval constants dominate the final rigor.

- **Near-critical difficulty:** as \(p\) approaches \(h\), \(\tau_L(p)\downarrow0\), so a fixed absolute rate error produces a large relative error in \(a=1/\tau\). Parameter meshes should therefore be adaptive in \(p\), and \(a_*\) should be reported from the direct interval formula above rather than from reciprocal point estimates.

- **Monte Carlo role:** Newman–Ziff and torus simulations are excellent for locating the parameter bracket and testing state implementations. They should not be used as the sole error bar for \(p_*\) or \(a_*\), because statistical error, finite-width seam error, and infinite-volume finite-size bias are distinct. [Elisov et al., arXiv:2610.31190](https://arxiv.org/abs/2610.31190)

- **Data/certificate format:** publish the periodic cell, transfer scan order, reachable-state hash/list, exact rational \(p\), interval matrix or transition table, PF witness vector, seam constants, and a tiny verifier. A verifier should only check integer/rational inequalities, graph validity, and the final sign conditions (S+)–(S−); it should not need to reproduce exploratory floating-point computations.

### Gaps and caveats

- I found no published post-2610.31190 paper giving a fully machine-verified interval for the specific honeycomb/triangular rate equation \(\tau_H(p)=\tau_{T^*}(1-p)\). The 2610.23843 analyticity result supports the infinite-volume regularity needed for uniqueness but is not a numerical enclosure. [arXiv:2610.23843](https://arxiv.org/abs/2610.23843)

- The project’s seam-excursion argument gives the correct proof architecture, but a final numerical certificate still needs explicit values of \(C,c\), the excursion-state entropy/renewal majorant, and a checked width \(W\) for every parameter endpoint. A plot of \(\tau^{(W)}\) versus \(W\) is not a substitute. [Project theorem note, §8](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md#8-why-the-pure-cylinder-calculation-converges)

- For site percolation, the matching graph must be included in the actual certificate. Reusing the bond \(T^*\) transfer matrix or the ordinary honeycomb graph without proving the relevant matching-graph reduction can certify the wrong function. [Project theorem note, §9](file:///C:/Cursor/Math_problems/percolation_k_uniform/paper/rare_corridors_journal.md#9-site-percolation-extension)

### Core references

- [Elisov, “Site and bond percolation thresholds of all \(k\)-uniform tilings with \(k\le10\),” arXiv:2610.31190, DOI 10.48550/arXiv.2610.31190](https://doi.org/10.48550/arXiv.2610.31190); [data/code DOI 10.5281/zenodo.23533708](https://doi.org/10.5281/zenodo.23533708)
- [D’Alimonte–Gassmann, “Analyticity of the correlation length in subcritical FK-percolation and Potts models,” arXiv:2610.23843](https://arxiv.org/abs/2610.23843)
- [Panis–Schapira, “On reversing the Simon–Lieb inequality in high-dimensional percolation,” arXiv:2605.30299](https://arxiv.org/abs/2605.30299)
- [Duminil-Copin–Tassion, “A new proof of the sharpness…,” arXiv:1502.03050](https://arxiv.org/abs/1502.03050)
- [Vanneuville, “Exponential decay of the volume…,” arXiv:2304.12110](https://arxiv.org/abs/2304.12110); [DOI 10.5802/ahl.230](https://doi.org/10.5802/ahl.230)
- [Campanino–Ioffe, “Ornstein–Zernike theory for Bernoulli bond percolation,” DOI 10.1214/aop/1023481005](https://doi.org/10.1214/aop/1023481005)
- [Antunović–Veselić, “Sharpness… on quasi-transitive graphs,” DOI 10.1007/s10955-007-9459-x](https://doi.org/10.1007/s10955-007-9459-x)
- [Riordan–Walters, “Rigorous confidence intervals for critical probabilities,” DOI 10.1103/PhysRevE.76.011110](https://doi.org/10.1103/PhysRevE.76.011110)
- [Ball, “Rigorous Confidence Intervals on Critical Thresholds in 3 Dimensions,” arXiv:1312.0961](https://arxiv.org/abs/1312.0961)
- [Scullard–Jacobsen, “Transfer matrix computation of generalised critical polynomials,” arXiv:1209.1451](https://arxiv.org/abs/1209.1451)
- [Giraudin, “Computer-assisted bounds \(0.556921\le p_c\le0.6463\),” Hexagon:2611.00065v1](https://hexagonmath.org/2611.00065v1)
