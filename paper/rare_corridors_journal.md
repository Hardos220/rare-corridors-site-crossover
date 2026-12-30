# The logarithmic corridor theorem

> **Version note.** This is the extended working draft with the original
> sharp-cylinder programme and its geometric details. The theorem-proof
> version whose claims have been restricted to the independently checked
> bounds is [`rare_corridors_theorem.md`](rare_corridors_theorem.md).
> Sections 9.2--9.7 below remain a research draft for the sharper prefactor
> problem and should be read together with the Russian audit.

This note treats bond and site percolation on periodic triangle–hexagon
mosaics. Sections 1–8 give the bond argument. Section 9 gives the site
version, including a planar representation of its matching graph.
Section 9.1 gives an explicit site cylinder error test. Section 9.2
removes the polynomial factor in the asymptotic estimate by two
second-moment arguments. Section 9.3 locates the first crossing width
to within an additive constant in both models. Section 9.4 gives a
lower bound on the site cylinder error with the same exponential rate
as the upper bound. Section 9.5 matches the two bounds up to constant
factors. Section 9.6 proves the corresponding cylinder estimate for
bonds on H and the scaled dual of T. Section 9.7 treats unequal widths,
the signs of the crossing shifts and the error of the threshold curves
near their intersection. Section 10 compares tilings with
identical local statistics. Theorem 4
works for every sufficiently large period. Theorem 5 introduces a
graph-distance argument. Theorem 6 obtains common radii asymptotic to
`N/2` and `2N/3` for every sufficiently large `N`, with matching
detection radii within the constructed families. For a pair of prescribed
limits Theorem 7 increases the second radius to `4N/5−o(N)`. Theorem 8
proves asymptotic sharpness for prime `N` by recovering the tiling.
Theorem 9 gives a sharp `2N/3` scale for the local limit `T` along
primes, including joint observation of the tiling and its complement.
Section 10.11 extends both limits to prime powers with growing base.
Theorem 10 shows why the local-limit assumption matters for joint
observation: with a mixture of the two local limits, both histograms
can agree through `7N/10−o(N)`.
Theorem 11 treats a different quantifier: one fixed observation at
each period must allow an unbounded number of answers. For all integer
periods the sharp fractions are `2/3` for one histogram, `1/2` for
marked ambient patches or a triangular local limit, and `7/12` for
two separate histograms without a local-limit constraint.
Section 10.14 returns to a pair of limits. Moving the three operations
off the diagonal improves the joint lower bound to `21N/29−o(N)`.
Section 10.15 gives a joint recovery bound of `14N/19+O(1)` along
the primes by reading triples on trees with three arms.
Theorem 14 extends the limiting recovery bounds to arbitrary periods
whose least prime divisor tends to infinity. The proof uses triples
of small patches and a common translation along periodic lines.
Theorem 15 gives the converse for reconstruction from such triples:
on periods with bounded least prime divisor, even patches of a small
positive fraction of the period can fail. This converse concerns the
patch data extracted from the balls. Theorem 16 gives the order of the
required patch radius for every composite period `N≥6`: `N/p`, with
`p` the least prime divisor. Theorem 17 determines the exact radius
`⌊(N/p+1)/4⌋` for odd prime powers, including arrays with periods.
It uses pairs of entries within each patch and reduces the extra
graph radius in Section 10.11 by about half. Theorem 18 determines
the least total number of entries needed at this radius. For
`N=pᵃ`, `p` odd prime, the answer is `3,4,5` as `a=1,2,≥3`.
Allowing the entries to be anywhere on the torus gives the same answer.
Section 10.21 treats unrestricted entries for powers of two and gives
the sharp order `2r+1` for subsets of a class of rank-`r` abelian
prime-power groups, including `(ℤ/pᵃℤ)ʳ` for `r≥2` and `a≥3`.

Throughout, `log` is the natural logarithm. All constants below may depend
on a fixed parameter `p` and on the chosen pure lattice, but never on `n`
or `w`. Section 11 compares the results with earlier work.

## 1. Model and theorem

Let `T` be the unit triangular lattice and let `H` be the unit honeycomb
lattice obtained by deleting one colour class from the proper three-colouring
of `T`. Put

```
A = e1 + e2,       B = -e1 + 2 e2,
```

where `e1=(1,0)` and `e2=(1/2,sqrt(3)/2)`. Coordinates in the basis
`(A,B)` are denoted by `(x,y)`.

The omitted colour class has integer coordinates in this basis. In every
period cell `[0,n)^2` let the island be `[b,b+n-w)^2`, with `b=floor(w/2)`.
In `G^H_(n,w)` keep the colour-zero sites precisely inside the islands;
in `G^T_(n,w)` keep the complementary set. Retain all other vertices
and all edges of `T` between surviving vertices. The deleted sites are
pairwise nonadjacent, so each deletion replaces six unit triangles by a
regular hexagon. Allow `0 ≤ w ≤ n` in defining the first crossing width.

Write

```
t = pc(T) = 2 sin(pi/18),
h = pc(H) = 1-t.
```

For the bond model, let `T*` denote the honeycomb graph occurring as the
background of the planar dual of `G^T_(n,w)`, with its actual scale and
orientation in the `(A,B)` coordinates. The numerical bond computation is
implemented in `analysis/strip_decay.py`; the site computation is in
`analysis/site_strip_decay.py`.

### Theorem 1 (logarithmic corridor limit)

Let `w_n < n` and `w_n/log n -> a`, where `a` belongs to `(0,infinity)`.
For `L=H` and `L=T*`, let `tau_L(p)` be the inverse correlation length of
the pure graph `L` in the `y` direction, measured per unit increase of `y`.
Define

```
F_L(a) = t,                                      if a tau_L(t) <= 1,
          the unique p in (t,h) with a tau_L(p)=1, otherwise.
```

Then

```
pc(G^H_(n,w_n)) -> F_H(a),
pc(G^T_(n,w_n)) -> 1 - F_T*(a).
```

There is a unique `p*` in `(t,h)` satisfying

```
tau_H(p*) = tau_T*(1-p*).
```

With

```
a* = 1/tau_H(p*),
```

the two limiting thresholds are equal if and only if `a=a*`.
If `w_*(n)` is the first integer width for which

```
pc(G^H_(n,w)) >= pc(G^T_(n,w)),
```

then

```
w_*(n)/log n -> a*,
pc(G^H_(n,w_*(n))) -> p*,
pc(G^T_(n,w_*(n))) -> p*.
```

The proof is divided into pure-graph, geometric, coarse-graining, and
cylinder-approximation lemmas.

## 2. The pure-graph decay lemma

For a periodic finite-range plane graph `L`, write

```
phi_p(u,v) = P_p^L(u <-> v).
```

For a lattice vector `z`, define

```
xi_L,p(z) = -lim_{m->infinity} m^(-1)
             log phi_p(o,o+m z).
```

The limit exists by FKG and the subadditive lemma. The standard sharpness
theorem for subcritical Bernoulli percolation gives exponential decay and
therefore a positive, finite, convex, homogeneous extension of `xi_L,p`
to the plane. These facts hold for both honeycomb graphs used here; see
Aizenman--Barsky, Menshikov, and the inverse-correlation-length treatment
of [Campanino–Chayes–Chayes](https://doi.org/10.1007/BF01418864).

Set

```
tau_L(p) = inf { xi_L,p(z) : y(z)=1 }.
```

The set in the infimum can be restricted to a compact set because
`xi_L,p(z) >= c_p |z|`. The reflection symmetry of the honeycomb graph
across the normal to `A`, together with convexity, shows that the infimum
is attained on the normal direction. In the present coordinates this is
equivalently

```
tau_L(p) = xi_L,p(D)/2,       D = 2B-A.
```

The next two estimates suffice for the qualitative corridor comparison.

### Lemma 2.1 (half-plane upper bound)

For every `0<p<h` and every `epsilon>0`, there is `C=C(p,epsilon)` such that
for every vertex `u` and every `r>=0`,

```
P_p^L(u <-> {v : y(v-u) >= r})
 <= C exp(-(tau_L(p)-epsilon) r).                 (2.1)
```

#### Proof

For endpoints in the same translation orbit, the infimum formula from
subadditivity gives the two-point estimate below with constant one.
Otherwise append a bounded path to an endpoint in the starting orbit,
use FKG and absorb the bounded change in displacement into the constant:

```
phi_p(u,v) <= C exp(-xi_L,p(v-u)).
```

By homogeneity and compactness of the unit sphere, `xi_L,p(z)` is bounded
below by `(tau_L(p)-epsilon)y(z)` when `y(z)` is positive, after retaining
a positive fraction of the radial lower bound for the sum over possible
endpoints. Summing over the endpoints gives (2.1). The finitely many
vertex orbits only change `C`. ∎

### Lemma 2.2 (finite local bridge)

For every `0<p<h` and every `epsilon>0`, there are constants `c>0` and
`R<infinity` such that, for every sufficiently large integer `r`, one can
choose two boundary windows on opposite sides of a rectangle of normal
width `r` and tangential diameter at most `R r` for which

```
P_p^L(there is an open connection between the windows)
 >= c exp(-(tau_L(p)+epsilon) r).                  (2.2)
```

The event in (2.2) depends only on the bonds in that rectangle. Its
endpoints can be prescribed at bounded distance from the two sides.
The tangential displacement of their centres can be of order `r`.

#### Proof

Use the normal lattice period `D=2B−A`, of height two. Choose a fixed
positive integer `k` large enough that

```
P_p^L(o <-> o+k D)
 >= exp(-2k(tau_L(p)+epsilon/4)).
```

By finite exhaustion, the connection inside a fixed box has probability
at least `exp(−2k(tau_L(p)+epsilon/2))`. Use successive translates by
`kD`, leaving a fixed margin at either end so every box fits inside the
corridor. There are `⌊r/(2k)⌋−O(1)` copies. The remaining end paths,
including alignment to the terminal vertices, have bounded length.
FKG applies even where the boxes overlap, giving (2.2). The construction
has tangential extent `O(r)` in the oblique coordinates. ∎

### Lemma 2.3 (properties of the rate)

On `(0,h)`, `tau_L(p)` is continuous and strictly decreasing, and

```
lim_{p up to h} tau_L(p) = 0.
```

#### Proof

Write `p_c` for the critical point of the background. The infimum formula
in direction `D`, followed by finite exhaustion for each endpoint pair,
expresses the rate as an infimum of continuous functions of `p`. This
gives upper semicontinuity, including at `p_c`.

For the other inequality fix `0<λ<tau_L(p)` with `p<p_c`. In a box of
radius `R` about a root sum over outgoing edges `x → z` the probability
of reaching `x` inside the box, multiplied by `exp(λ y(z−root))`. For
bonds include the probability of opening the exiting bond. For sites the
outside vertex `z` belongs to the suffix. For all root orbits the sum
tends to zero: for every displacement `u`,

```
xi_L,p(u) − λ y(u) ≥ (1−λ/tau_L(p)) xi_L,p(u) ≥ c |u|.
```

Apply the two-point estimate of Lemma 2.1 and sum over `O(R)` edges.
Fix a box for which every sum is less than one. This strict finite
condition persists on a neighbourhood of `p`. In a finite domain maximize
the connection probability times `exp(λ y(displacement))` over endpoint
pairs. Targets inside the corresponding box give a fixed bound. For other
targets split a simple path at its first exit. BK bounds the weighted
probability by the maximum times the exit sum. The maximum is therefore
bounded uniformly in the domain. Exhaustion gives rate at least `λ` on
that neighbourhood, proving lower semicontinuity.

At `p_c` subadditivity still gives a seminorm. If nonzero, its kernel
would be trivial by lattice rotation symmetry. The resulting exponential
decay would imply the same finite condition above `p_c`, contradicting
percolation there. Upper semicontinuity now gives the claimed left limit.

Finally, for any increasing event `E` on finitely many independent bits
and any `b ≥ 1`, one has `P_(q^b)(E) ≤ P_q(E)^b`. Condition on one bit
and let `u ≤ v` be the section probabilities at `q`. By induction the
left side is at most `(1−q^b)u^b + q^b v^b`. Its `b`-th root is the
`L^b` norm of `u+(v−u)I` for a Bernoulli bit of mean `q^b`; the triangle
inequality bounds it by `u+(v−u)q`. Exhaustion and the rate limit give
`tau_L(q^b) ≥ b tau_L(q)`, proving strict decrease below `p_c`. ∎

## 3. Geometry of the mosaics

The following deterministic facts follow from the explicit `(A,B)`-coordinate
construction.

### Lemma 3.1 (corridor geometry)

For `w` sufficiently large and `w=o(n)`, there are constants `c_0,C_0`
independent of `n,w` with the following properties. Fix the error and
occupation in Lemma 2.2 before choosing these constants.

1. Outside a boundary layer of width `C_0`, every corridor is a translate
   of the pure background graph `L`.
2. Any background excursion between distinct islands `z,z'`, with no
   intervening visits to any island, has absolute displacement in at
   least one of the two coordinates of at least

   ```
   w + n (||z-z'||_infinity - 1) - C_0.
   ```

3. Along the facing sides of two neighbouring islands there are at least
   `c_0 n/r` pairwise disjoint windows of tangential diameter at most
   `C_0 r`, for every `r` with `w <= r <= n/C_0`.
4. A bridge supplied by Lemma 2.2 can be placed in each such window after
   changing its two terminal positions by at most `C_0` bonds.

#### Proof

The islands are axis-parallel squares in the `(A,B)` coordinates. Their
parallel sides are separated by `w` coordinate layers. Take a coordinate
realizing `||z-z'||_infinity` and subtract the island side `n−w` and
the bounded interface offsets from `n ||z-z'||_infinity`. This gives
item 2, including diagonal pairs. By reflection and interchange of the
coordinates the pure rates in the four signed directions are equal.
For item 3 place the rectangle of Lemma 2.2, of tangential size `O(w)`,
at intervals of order `r` along the middle half of the side. Take `C_0`
large enough for the end margins and the windows. At the interface of
the direct graph the common honeycomb connects the terminal patches.
In the dual, an interface face is a triangle or a hexagon. Following the
faces met by a generic segment between the two patches gives a dual path
of bounded length: face diameters are bounded and there are boundedly
many faces in a fixed disc. These adjustments prove item 4. ∎

## 4. Upper bound: no percolation when `a tau_L(p)>1`

Fix `p` in `(t,h)` and assume `a tau_L(p)>1`. Choose `epsilon>0` so that

```
a (tau_L(p)-epsilon) > 1.
```

Enlarge each island by a fixed number of layers to absorb the interfaces,
force its internal variables open and contract it to a deterministic
vertex. The enlargements are disjoint for all sufficiently large `n`.
This only increases connectivity. All remaining random variables are
pure background variables. For distinct island indices `z,z'`, let `E(z,z')` be
the event that there is an open connection from island `z` to island `z'`
which visits no other island.

There are `O(n)` possible starting vertices on the boundary of the first
island. By Lemma 3.1 and Lemma 2.1,

```
P_p(E(z,z'))
 <= C n exp(-(tau_L(p)-epsilon)
            [w+n(||z-z'||_infinity-1)]).             (4.1)
```

Summing over `z'` gives

```
s_n := sup_z sum_{z' != z} P_p(E(z,z'))
 <= C n exp(-(tau_L(p)-epsilon)w)
 -> 0.                                               (4.2)
```

An infinite simple path cannot eventually remain in the subcritical
background. Its successive transitions between distinct contracted
vertices have disjoint random witnesses. The shared island endpoints are
deterministic, which also permits the site version of BK. Thus for every `m`,

```
P_p(there is a transition chain of length m from z) <= s_n^m.
```

For large `n`, `s_n<1`, so the probability of an infinite chain is zero.
The background itself is subcritical, and hence the original mosaic does
not percolate. Consequently,

```
liminf pc(M_(n,w)) >= F_L(a).                         (4.3)
```

Here `M_(n,w)` denotes either mosaic with pure background `L`.

## 5. Lower bound: percolation when `a tau_L(p)<1`

Fix `p` in `(t,h)` and assume `a tau_L(p)<1`. Choose `epsilon>0` so that

```
a (tau_L(p)+epsilon) < 1.
```

Let

```
r_n = 2^J d_0 in [K log n,2 K log n),
```

where `d_0` is a sufficiently large fixed integer and `K>a` is chosen
large enough for the decay estimates below. In particular `r_n ≥ w`
eventually.
In every triangular island, construct a frame
at depth between `2 r_n` and `3 r_n` from its boundary. The frame consists
of four long supercritical crossings joined near the corners.

For `p>t`, the dual closed-bond model in the triangular island is
subcritical. The exponential decay theorem and a union bound over the four
rectangles give

```
P_p(frame is absent) <= C n^2 exp(-c r_n) = o(1)      (5.1)
```

when `K` is sufficiently large.

Consider one common side of two neighbouring islands. By Lemma 3.1, there
are at least `c n/r_n` disjoint windows. In each window require:

1. a background bridge from Lemma 2.2, with its bounded terminal paths;
2. local connections at both ends crossing the entire band of depths
   `[2 r_n,3 r_n]` into the corresponding island.

Use inward coordinate `u` from the island boundary and tangential coordinate
`v` from the terminal. At each scale `d=d_0,2d_0,…,r_n` require an inward
crossing of `[d,4d] × [−d,d]`. Join consecutive scales by a transverse
crossing of `[5d/2,7d/2] × [−3d,3d]`. Each join intersects both inward
crossings by planarity. Leave a fixed discretization margin and open a
fixed patch joining the terminal to the first crossing. The sum of the
failure probabilities of the rectangles is at most
`Σ_{j≥0} C (2^j d_0)^2 exp(−c 2^j d_0) < 1/2` for sufficiently large
`d_0`, by the subcritical dual crossing estimate. FKG gives a positive
uniform lower bound on the terminal event with the patch. The last
crossing meets the long frame crossing whenever the latter exists.

Test the common frame separately. Space the windows by a sufficiently
large constant times `r_n+w` on the middle half of the side. There are
still `Ω(n/r_n)` trials with disjoint supports in all three regions. FKG
within a trial and (2.2) give

```
P_p(one window is successful)
 >= c_2 exp(-(tau_L(p)+epsilon) w).                    (5.2)
```

Independence between trials gives

```
P_p(no successful window on the side)
 <= exp[-c_3 (n/r_n)
              exp(-(tau_L(p)+epsilon)w)]
 -> 0.                                                 (5.3)
```

because `w/log n -> a` and `a(tau_L(p)+epsilon)<1`.

Combine the two failure estimates by a union bound, without conditioning
on any frame. Call an island good if its frame exists and every one of its four sides has
at least one successful window. The good-island and successful-side events
form a finite-range dependent field on the square lattice of islands.
Equations (5.1)--(5.3) imply that the probability of a good local
connection tends to one. By the Liggett--Schonmann--Stacey domination
theorem, for all sufficiently large `n` this field dominates a
supercritical independent site process on the square lattice.
Every infinite coarse open path lifts to an open path in the mosaic.
Hence the mosaic percolates and

```
limsup pc(M_(n,w)) <= F_L(a).                           (5.4)
```

Combining (4.3) and (5.4) proves the limit for a fixed background `L`.
The case `F_L(a)=t` follows because the direct mosaic is a subgraph of
`T`, so its critical probability is at least `t`, while (5.4) holds
for every `p>t`.
For the dual mosaic, the same endpoint bound follows by bond duality
from the inclusion of `H` in the primal mosaic.

## 6. Applying the lemma to both mosaics

For `G^H_(n,w)`, the background is `H`, and the islands are triangular.
Therefore

```
pc(G^H_(n,w)) -> F_H(a).                                (6.1)
```

The planar dual of `G^T_(n,w)` has triangular islands (the dual of the
honeycomb island phase) in the `T*` honeycomb background.
For periodic one-ended planar graphs, bond duality gives

```
pc(G^T_(n,w)) + pc((G^T_(n,w))* ) = 1.
```

Applying the already proved result to the dual graph gives

```
pc(G^T_(n,w)) -> 1 - F_T*(a).                            (6.2)
```

## 7. The unique crossover

At `p=t`,

```
tau_H(t) > 0 = tau_T*(h),
```

while at `p=h`,

```
tau_H(h) = 0 < tau_T*(t).
```

By Lemma 2.3, the function

```
g(p) = tau_H(p) - tau_T*(1-p)
```

is continuous and strictly decreasing. It therefore has exactly one zero,
called `p*`. Define

```
a* = 1/tau_H(p*).
```

The monotonicity of `tau_H` and `tau_T*` implies that the two limits in
(6.1)--(6.2) are equal only at `a=a*`, and their difference changes sign
there.

For fixed `n`, increasing `w` removes vertices from the triangular island
of `G^H` and widens its honeycomb background; hence
`pc(G^H_(n,w))` is nondecreasing in `w`. The complementary operation in
`G^T` makes `pc(G^T_(n,w))` nonincreasing. Thus their difference is
nondecreasing. Applying (6.1)--(6.2) at any
`a_-<a*<a_+` gives

```
pc(G^H_(n,floor(a_- log n)))
 < pc(G^T_(n,floor(a_- log n))),

pc(G^H_(n,ceil(a_+ log n)))
 > pc(G^T_(n,ceil(a_+ log n)))
```

for all sufficiently large `n`. Monotonicity then gives

```
w_*(n)/log n -> a*.
```

Substitution into (6.1)--(6.2) gives convergence of both thresholds to
`p*`.

## 8. Why the pure-cylinder calculation converges

Let `C_W(L)` be the quotient of `L` by the transverse translation `WA`.
Let `tau_L^(W)(p)` be the exponential rate of an open connection across a
long cylinder, with the same unit of longitudinal `y`-advance.

Start at a wired transverse cut and take the event that the marked
cluster survives to the last cut. The transfer has finitely many
connectivity states. Killing a state when the marked component leaves
the frontier gives a nonnegative matrix `M_W(p)` on the states reachable
from that start. Perron--Frobenius implies that

```
tau_L^(W)(p) = -log rho(M_W(p))
```

per transfer period, up to the fixed conversion from the transfer period
to the `y` coordinate. Indeed, the total surviving mass is bounded above
by a matrix norm. A class attaining the spectral radius can be entered
with positive probability after a fixed number of steps. Its positive
Perron vector gives the reverse exponential bound, even if the class
is periodic. At fixed width, forcing a bounded number of end layers open
costs only a constant factor, so the same rate holds for crossings with
fixed accessible end vertices.

### Lemma 8.1

For every `0<p<h`,

```
tau_L^(W)(p) -> tau_L(p)          as W -> infinity.      (8.1)
```

#### Proof

Fix `epsilon>0` and use the finite box from the proof of Lemma 2.2. It
connects a specified pair differing by `kD` with probability at least
`exp(−2k(tau_L(p)+epsilon))`. For every sufficiently large `W` the box
projects injectively to the quotient. Each translate by a multiple of
`kD` has the same property, and consecutive endpoint pairs concatenate.
The projected boxes may overlap. FKG still lower-bounds the probability
of all the required connections by the product. Fit the first and last
boxes between the end cuts by leaving fixed margins, and join the ends
by bounded paths. Taking the length to infinity at this fixed `W` gives

```
tau_L^(W)(p) <= tau_L(p)+epsilon.                       (8.2)
```

For the reverse inequality explore the quotient cluster from a wired cut.
Choose one representative in the plane for each starting vertex, forcing
these finitely many representatives open in the site case. Whenever a
quotient vertex is first tested, lift the discovery edge from the previously
chosen representative of its predecessor. Its endpoint has a new projection,
so its occupation is independent of all earlier tests. Record this outcome
once. For bonds test each previously untested edge to a new vertex using
its lift, retaining the first successful representative. Edges between
already reached vertices need no test. This gives the quotient exploration
law and lifts every discovery path. Survival for a height `r` entails
a plane connection from one of the finitely many starting points to
height `r−O_W(1)`. The cost of conditioning the initial sites is fixed at
each width. By Lemma 2.1 and then sending `r` to infinity we obtain

```
tau_L^(W)(p) >= tau_L(p).                               (8.3)
```

Together, (8.2) and (8.3) prove (8.1). ∎

The dual graph `T*` has a primitive transfer step `e2` with one third of
the mosaic's `y`-advance, since `3e2=A+B`. Consequently its transfer
rate must be multiplied by three before it is compared with the rate for
`H`. At any fixed pair of parameters strictly straddling `p*`, (8.1)
eventually gives opposite signs of the finite difference. The finite
rates are continuous in the interior by continuity of the matrix entries
and the spectral radius. They decrease in occupation by coupling. This
traps every finite crossing between the two parameters; shrinking the
pair gives convergence to `p*`. Monotonicity and the same two fixed
parameters squeeze the common rate to `1/a*`.

The cylinder values are therefore approximations to the theorem's
constants; they are not themselves proofs of the numerical values.

## 9. Site-percolation extension

The same theorem holds for independent site percolation, but the second
phase must be expressed through the matching graph rather than the planar
dual.

For a plane graph `G`, let `G^m` be its matching graph: it has the same
vertices as `G`, and two vertices are joined whenever they lie on a common
face of `G`. Existing edges are retained. The matching theorem for
periodic amenable plane graphs gives

```
pc^site(G) + pc^site(G^m) = 1.                          (9.1)
```

This identity is applied to the infinite periodic mosaics, not to a finite
torus.

Let

```
t_s = pc^site(T) = 1/2,
h_s = pc^site(H).
```

The triangular lattice is self-matching, so `T^m=T`. Put

```
H_m = H^m,
pc^site(H_m) = 1-h_s.                                  (9.2)
```

Here `1/2 < h_s < 1`. After the first edge of a self-avoiding path
in `H`, at most 31 of the 32 non-backtracking continuations of length
five are possible: five successive left turns close a hexagon. Counting
paths in blocks of five gives `h_s ≥ 31^(−1/5) > 1/2`. The other strict
inequality follows from (9.2) and bounded degree of the matching graph.

The graph `H_m` has crossing edges. We give a planar representation for
island crossings below. The hypotheses for (9.1) hold here: the periodic
mosaics are one-ended, amenable, two-connected and quasi-transitive,
with periodic duals ([Grimmett–Li, Theorem 1.1(a), Remark 1.4 and (4.1)](https://arxiv.org/html/2203.00981)).

### Site inverse correlation length

For `L=T` or `L=H`, define `xi^s_L,q` and `tau^s_L(q)` exactly as in
Section 2, replacing open bonds by open vertices. FKG, BK, subadditivity,
sharpness, and the finite-type exponential two-point estimate all remain
valid because site states are independent product variables.

The matching islands are supercritical and their background subcritical
in the interval

```
pc^site(H_m) < q < pc^site(T)
```

Only the pure background rates on `H` and `T` enter the site limits.

### Site corridor lemma

In the direct mosaic the islands are triangular. For `p>1/2`, failure
of an occupied crossing implies a transverse crossing by closed sites
of `T`, subcritical at `1−p`. This supplies the exponential failure
estimates for the frame and the dyadic rectangles of Section 5.

In the matching mosaic restore the centre of each hexagon as a
deterministically occupied vertex of `T`. Every step between occupied
vertices of a matching clique can be routed through that centre.
Conversely a visit to a centre can be replaced by a clique edge.
Centres are pairwise nonadjacent, so this preserves connectivity among
the original occupied vertices and existence of an infinite cluster.
Inside an island all centres are open. Closed vertices there form ordinary
independent site percolation on `H` at `1−q<h_s`. The triangular crossing
alternative thus supplies the required exponential failure estimates.
Glue the crossings in this planar representation before contracting
the centres. The pure background is `T` at `q<1/2`.

All interface adjustments have bounded width. Fixed end paths may use
the always-present `H`. Force the enlarged islands open for Section 4,
so BK applies to disjoint sets of random sites. For Section 5 use the
disjoint local trials and test their common frames separately. This
proves the two required site comparisons.

### Site threshold limits

For the direct mosaic `G^H_(n,w)`, the background is `H` and the island
phase is `T`. Define

```
F^s_H(a) = t_s,                                      if a tau^s_H(t_s) <= 1,
            the unique p in (t_s,h_s) with
            a tau^s_H(p)=1,                           otherwise.
```

The corridor lemma gives

```
pc^site(G^H_(n,w_n)) -> F^s_H(a).                     (9.3)
```

For the other mosaic, apply the lemma to its matching graph. Away from
the interface, `(G^T_(n,w))^m` has triangular background and `H_m` islands.
At occupation parameter `q=1-p`, its background is subcritical and its
islands are supercritical precisely when

```
1-h_s < q < 1-t_s,
```

which is equivalent to `t_s < p < h_s`. Define the threshold in the
matching graph by

```
F^s_{T,m}(a) = 1-h_s,                                if
            a tau^s_T(1-h_s) <= 1,
            the unique q in (1-h_s,t_s) with
            a tau^s_T(q)=1,                           otherwise.
```

Using (9.1) gives

```
pc^site(G^T_(n,w_n)) -> 1 - F^s_{T,m}(a).             (9.4)
```

The site crossover is therefore determined by the unique solution
`p^s_*` in `(t_s,h_s)` of

```
tau^s_H(p^s_*) = tau^s_T(1-p^s_*),                   (9.5)
```

and

```
a^s_* = 1/tau^s_H(p^s_*).                            (9.6)
```

The endpoint signs are the same as in Section 7:

```
tau^s_H(t_s) > 0 = tau^s_T(1-t_s),
tau^s_H(h_s) = 0 < tau^s_T(1-h_s).
```

Strict monotonicity therefore gives uniqueness, and the monotonicity in
the integer width `w` gives the analogue of
`w_*(n)/log n -> a^s_*`.

One primitive `T` height step advances the common `y` coordinate by `1/3`.
Consequently the primitive site decay rate on `T` is multiplied by three
in (9.5). The plane comparisons and their finite verification procedures
are given in [the certificate report](../reports/site_crossover_certificate.md).

### 9.1. Quantitative convergence of the site cylinder

**Proposition.** For either pure site graph at any fixed subcritical
occupation `s`, in macroscopic height units,

```
0 ≤ τ^(W)(s) − τ(s) ≤ C(s) W³ exp(−τ(s) W).
```

An explicit sufficient test for an error below `δ` is given in
[Section 6.37 of the certificate report](../reports/site_crossover_certificate.md#637-an-exponential-error-bound-for-the-transverse-quotient).
Here is the argument, including the comparison of the two exploration
laws. Put `τ=τ(s)>0`, `U=τ^(W)(s)`. Use `K(x,h)=max(|x|,|h|,|x+h|)`
on displacements in the `A,B` basis, using the cell coordinates for
both honeycomb orbits. The same-orbit two-point probability is at most
`s exp(−τK)` on the plane, by concatenation conditional on the common
endpoint being open and the three rotations of the height bound.
On the quotient it is at most `s exp(−U|h|)`: repeat the displacement
by the same conditional FKG inequality and bound the long connection
by a wired crossing between two interior cuts. Different orbits cost
an extra factor `1/s`, by adjoining the edge within the endpoint cell.

Suppose `U≥τ+δ`. Explore the quotient breadth first from one random
root by testing one plane representative per projection as in Lemma 8.1.
In particular all neighbours of an open root are tested from it. Their
projections are distinct for `W≥2`; no reached representative can
therefore be adjacent to a different copy of the root. The reached
open representatives form a tree with vertex set `D`, finite almost
surely by closed transverse bands. Its untested plane neighbours form
`E`; for each `v∈E` another copy `v′=v+kWA`, `k≠0`, was tested.
For `λ<U`, the expected sum of `exp(λh)` over `D` is finite by the
quotient two-point bound. If the corresponding expectation over `E`
is below one for each root type, then `τ≥λ`. Indeed, after the last
visit of a plane path to `D`, its suffix uses only untested bits,
which retain their independent law. The weighted finite-domain
maximum in Lemma 2.3 is bounded by the first expectation plus the
second times this maximum.

Take a reached neighbour of `v` and the parent that tested `v′`. The
tree paths to them have a last common vertex `b`. Conditional on `b`
being open, BK separates the trunk from the two arms, using only the
existence of paths with these relative displacements. Neither a history
of the exploration nor a prescribed lift of the trunk is imposed.
Each arm has a simple projection. Its probability is at most the
plane probability of reaching a neighbour of the prescribed endpoint
without using that endpoint: split a quotient bit into independent
copies, one projection at a time, first for paths of bounded length.
Each witness uses at most one copy, so, conditional on the other
bits, the nonconstant event asks for at least one of some copies to
be open. Splitting can only increase its probability. Opening the
avoided endpoint then costs a factor `s`. This gives the plane
two-point bound for each arm up to a constant depending only on `s`.

At `λ=τ` summing over projected branch vertices costs
`O_s(W(1+1/δ))`. For a fixed branch vertex and relative displacement
there is at most one corresponding untested site in the exploration.
Summing over relative positions and windings therefore costs, up to
a fixed factor,

```
Σ_{k≠0} Σ_{x,h} exp(−τ [K(x,h)+K(x+kW,h)−h]).
```

The bracket dominates each K and `|k|W`, the last bound following
from `K(x,h)≥|x+h/2|+|h|/2`. There are `O((1+u)²)` sites with
`K≤u`. Summing in unit shells of the bracket starting at `|k|W`
gives `O_s(W² exp(−τ W))`. The explicit test uses a sharper row
sum. For `δ=C W³ exp(−τ W)` with C large enough the product is
less than one for all large W. It stays so for `λ` slightly above
`τ` by the geometric tails of both sums. This contradicts the
definition of `τ`; enlarge C for the finitely many remaining widths.
Lemma 8.1 gives the other direction. ∎

The original test at the unknown plane crossing gives
`0≤a*−a_Q<79524/798875` for widths H101 and T102. Counting unordered
pairs of lifts and using the H596 plane certificate gives
`0≤a*−a_Q<1986921257/19990717500` for H92 and T93
([Section 6.38](../reports/site_crossover_certificate.md#638-counting-unordered-pairs-of-lifts)).
These bounds control truncation. The numerical crossings at the
indicated widths are unknown.

### 9.2. A bound without the polynomial factor

**Proposition.** For either pure site graph and each fixed occupation
`0<s<p_c`, there is a finite constant `C_s` such that

```
0 ≤ τ^(W)(s) − τ(s) ≤ C_s exp(−τ(s) W)                   (9.7)
```

for every integer `W≥2`. We give a proof using BK, FKG and the
symmetries of the two graphs. We do not evaluate `C_s`. The explicit
finite-width test in Section 9.1 retains its own constants.

**Notation and a tree bound.** Write `τ=τ(s)`, `U=τ^(W)(s)`,
`z=(x,h)`. The translation lattices in these coordinates are `ℤ²`
for H and `ℤ²+ℤ(1/3,1/3)` for T. Use cell displacements for H.
Let `g(z)` be the probability of a connection from the origin to `z`
in a fixed orbit, including the two endpoint occupations, so `g(0)=s`.
Use `g_W` on the cylinder. On H both orbits give the same function
by inversion exchanging the two orbits and reversal. Joining the
endpoints to a fixed orbit in their own cells costs at most `s⁻²`
by FKG. Constants below can depend on `s` and the graph.

For four specified vertices `o,y,z,z′` the probability that all four
are connected is at most a constant times the sum over the three
pairings and two branch vertices `b,c` of the products of the five
two-point functions on the corresponding trees. For the pairing
`oz | z′y` the edges are `ob,bz,bc,cz′,cy`. Indeed, prune a finite
connecting tree to the four labels, suppress unlabelled degree-two
vertices and resolve coincidences and higher degrees by zero-length
edges. Given the at most six specified vertices open, the interiors
of the five paths witness disjoint occurrence, avoiding the other
specified vertices. Apply BK to the remaining product law. Removing
the conditioning on each path costs at most `s⁻²` per edge, including
zero-length edges. The same bound holds on the cylinder. We may sum
out the finitely many orbit choices using the preceding comparison.

**Uniform slice estimate.** Put `r=1` on H and `r=3` on T. Write
`Z(t)` for the sum of `g` along the row of height `t∈(1/r)ℤ`, or
of `g_W` over that row modulo the period. We claim

```
Z(t) ≤ C_s exp(−θ|t|),     θ = τ on the plane,
                           θ = min(U,3τ/2) on the cylinder.     (9.8)
```

First both sums are bounded by `C_s exp(−γ|t|)` with `γ=7τ/8`:
the lifted exploration of Section 9.1 bounds the cylinder row sum
by the plane sum, and `g(z)≤s exp(−τK(z))` suffices on the plane.
Initially take `0<θ<τ` on the plane. The supremum
`M=sup_t exp(θ|t|)Z(t)` is finite there by the same plane estimate,
and on each fixed cylinder by `g_W(z)≤s exp(−U|h|)`.

For `n≥0` let `X` count the sites of the fixed orbit at height `n`
connected to `o`. For `y` in that orbit at height `2n` put
`I_y=1{o↔y}`. FKG and translation give
`Σ_y E[X I_y]≥Z(n)²`. Apply the four-point bound to `Σ_y E[X² I_y]`.
All horizontal coordinates except the root's are summed, so the
products on a tree factor into row sums by taking successive edge
increments, also on shifted rows and modulo the period. With branch
heights `n+j,n+k`, the two possible products, up to reversal of the
middle labels, are

```
Z(n+j) Z(n−k) Z(j) Z(k−j) Z(k),
Z(n+j) Z(n−j) Z(k−j) Z(k)².
```

Bound the first two factors by the definition of `M`. After removing
`M² exp(−2θn)` the first product costs at most a constant times
`exp(θ(k−j)−γ(|j|+|k−j|+|k|))`, uniformly summable since
`2γ>3τ/2`. The second costs at most a constant times
`exp(−γ(|k−j|+2|k|))`. Hence Cauchy–Schwarz on outcomes and `y` gives

```
Z(n)⁴ ≤ Z(2n) Σ_y E[X² I_y] ≤ C_s M³ exp(−4θn).
```

Taking the supremum, using reversal, gives `M≤C_s`. Let `θ↑τ` on
the plane. This proves (9.8), including for any of the rotated plane
heights `±x,±h,±(x+h)`.

**The corners of the hexagon.** We will need the strict inequality
`ξ(A)>τ`. Here `ξ` is the plane inverse correlation norm. First,
if a linear form `L≤ξ` is discrete on the translation lattice and
equals `ξ` at a nonzero lattice vector, then at every nonnegative
attained level `l` we have

```
Σ_{L(z)=l} exp(l) g(z) ≥ c_L > 0.                            (9.9)
```

Indeed for `l>0` take the first edge crossing from `L<l` to `L≥l`.
The sum of the probabilities of reaching the inner endpoints,
weighted by `exp(L(outer endpoint))`, must be at least one for some
root orbit. Otherwise the strict inequality persists on replacing
`L` by `(1+ε)L`, by radial decay along this strip of bounded depth.
The finite-domain BK maximum argument of Lemma 2.3 would give
`ξ≥(1+ε)L`, a contradiction. Targets below the cut cost at most
`exp((1+ε)l)` in that argument. The sum uses bounded degree and
finitely many levels below `l`. Translate each such level to `l` by
a fixed lattice vector from a finite list, joining by bounded paths
and changing orbits by FKG. This bounds the edge sum from above by a
constant times the left side of (9.9). At level zero use `g(0)=s`.

If `ξ(A)=τ`, use `L=τ(x+h/2)` in (9.9) at `l=τn` for integral `n`.
On this line `K≥n+|h|/2`. The terms outside a fixed bounded range
of `h` therefore contribute less than `c_L/2`, uniformly in `n`.
Joining the remaining bounded offsets to `nA` gives
`g(nA)≥c exp(−τn)`. By symmetry the same holds for `nB`. FKG at
`jA` now gives `g(jA+(n−j)B)≥c² exp(−τn)` for every `0≤j≤n`.
Summing contradicts (9.8) for height `x+h`. Thus `ξ(A)>τ`.

**Two transverse weights.** Set `L₁(z)=−τx`, `L₂(z)=τ(x+h)` and
`f_i(z)=exp(L_i(z))g(z)`. For every choice of signs,

```
2ξ(z) − |L₁(z)| − |L₂(z)| ≥ c K(z)                         (9.10)
```

for some `c>0`. Indeed equality away from zero would require
`|x|=|x+h|=K(z)`, hence `h=0`, excluded by the strict corner bound.
Use compactness. We claim the uniform intersection estimate

```
sup_{a,b} Σ_z f₁(z−a) f₂(z−b) < ∞,                          (9.11)
```

where `a,b` range over lattice points. We include the proof because
separately bounding two sums over parallel rows can lose a factor W.

For one form `L=L_i` and an origin `a`, use the finite measure on
configurations with density

```
exp(l) Σ_{L(y−a)=l} 1{a↔y}
```

relative to percolation, using the fixed orbit. Its mass is bounded
above by (9.8) and below by (9.9): the normal directions for these
forms are rotations of `2B−A`. For `L(z−a)≤l` the measure of `a↔z`
is at least `c f_i(z−a)` by FKG, summing continuations from `z`.

Here is a useful upper bound for two visits `z,z′` under this measure.
For the order `z,z′`, put `D=z′−z` and `f=f_i`. The tree with
pairing `az | z′y` contributes at most

```
C Σ_{u,v} exp(−c₀(K(u)+K(v))) f(z+u−a) f(D+v−u).              (9.12)
```

In fact put the branch vertices at `z+u,z′+v`, apply (9.8) to the
last edge ending at `y`, and distribute the exponential along the
trunk. The two unweighted edges have radial exponential decay.
The reversed order gives the exchanged expression. For the pairing
`ay | zz′` put the first branch vertex at `z+u`. Summing the three
unweighted edges from it to the other branch vertex and the two
visits gives at most

```
C Σ_u exp(−c₀(K(u)+K(D))) f(z+u−a).                          (9.13)
```

Indeed the sum of the three lengths in K dominates each of `K(u)`
and `K(D)` by the triangle inequality; retain part of the exponential
for the summation. Decrease `c₀>0` as needed. All these bounds are
uniform in the terminal level, including branch vertices beyond it.

Fix a finite set `F` and let `M_F` be the supremum in (9.11) with
the sum restricted to `F`. Use the product of the two finite
measures, choosing their attained terminal levels above all points of
`F` relative to their respective origins. Let `Y` count the common
visits in `F`. Its integral is at least `c Σ_{z∈F} f₁(z−a)f₂(z−b)`.
We show its second moment is at most `C M_F`. Multiply the bounds
(9.12)–(9.13) for the two measures. For each fixed `D` and offsets
the two factors involving the origins sum over `z∈F, z+D∈F` to at
most `M_F`: an exchanged order just adds `D` to one of the offsets.
When (9.13) occurs the remaining factors are summable since `f_i≤1`.
For two terms of type (9.12) the remaining factors are
`f₁(±D+v₁−u₁) f₂(±D+v₂−u₂)`. By (9.10) and `g≤s exp(−ξ)` they are
at most

```
min(1, exp(−c K(D)+C Σ_i(K(u_i)+K(v_i)))).
```

Raise the exponential to a sufficiently small positive power so the
offset penalties still sum, leaving exponential decay in `D`.
This proves the second-moment bound. Cauchy–Schwarz, the mass bounds
and the supremum over the origins give `M_F²≤C M_F` with a constant
independent of `F`. Exhaustion proves (9.11).

**Completing the comparison.** In Section 9.1 retain the two plane
two-point functions in the arm estimates, absorbing orbit and endpoint
factors into a constant. For `w=|k|W`, exchanging the arms if needed,
their sum at `λ=τ` is bounded by

```
C Σ_z exp(τh) g(z) g(z+wA)
  = C exp(−τw) Σ_z f₁(z) f₂(z+wA) ≤ C′ exp(−τw).
```

For `U>τ` use (9.8) on the trunk with `δ=min(U−τ,τ/2)`. Its weighted
sum is `O_s(1/δ)` independently of W. Sum the geometric series over
nonzero windings. The expected exit weight is at most
`C_s exp(−τW)/δ`. As in Section 9.1 it cannot be below one: for fixed
W the earlier elementary majorants give continuity just above τ.
Thus `δ≤C_s exp(−τW)`. For large W this is smaller than `τ/2`; absorb
the finitely many remaining widths into the constant. This proves
(9.7). ∎

### 9.3. A bounded window for the first crossing width

**Theorem 1, quantitative form.** For the square islands of Section 1,
in either the bond or the site model, take the corresponding `a*` and
`p*` of Section 7 or 9. Then

```
w_*(n) = a* log n + O(1),
pc(G^H_(n,w_*(n))) = p* + O(1/log n),
pc(G^T_(n,w_*(n))) = p* + O(1/log n).                       (9.14)
```

The estimates for the thresholds hold throughout any fixed bounded
window about `a* log n`. This assertion allows a bounded oscillation
of the integer crossing width.

**Uniform comparison.** Work in the direct, bond-dual or site-matching
representation, with occupation `s` in a compact subinterval on which
the islands are supercritical and the background is subcritical.
Let `τ=τ_L(s)` and suppose `w/log n` stays in a compact subinterval
of `(0,∞)`. There exist constants `0<c<C<∞`, uniform in these ranges,
such that for all large `n`

```
n exp(−τw) < c  ⇒  no percolation,
n exp(−τw) > C  ⇒  percolation.                              (9.15)
```

For the plane background, the slice estimates (9.8)–(9.9) give
`c₁ exp(−τt) ≤ Z(t) ≤ C₁ exp(−τt)` for attained `t≥0`. Here use
`L(z)=τh` in (9.9), or interchange the two coordinates. Both plane
arguments hold for bonds: tree paths have disjoint edge witnesses,
`g(0)=1`, and one includes the exit edge in the first-exit bound.
For `T*` use the centres of the two orientations of triangular faces
as the two orbits, pairing adjacent faces in each primitive cell.
Their translation lattice is that of T, and the same-orbit rotations,
reversal and bounded change of orbit used above apply. Uniformity in
(9.8) follows from the positive minimum of τ, its bounded maximum,
and the uniform cost of bounded paths. In (9.9) the number and
distances of layers to translate depend only on the lattice. The
continuity argument giving the edge sum at least one is pointwise
and needs no uniform choice of ε. The supercritical frame and terminal
estimates in Section 5 are uniform by comparison at the least favourable
occupation of the compact interval.

Summing the upper slice estimate from any given height to infinity
removes ε in (4.1). The row sum of (4.2) is at most `C₂ n exp(−τw)`,
which gives the first implication of (9.15).

**Many possible starting sites in one window.** Inside a central part
of the corridor choose two rows of a single orbit with height difference
`d=w−O(1)` and a fixed margin `m` on either side in the pure region.
More precisely, first allow a fixed interface margin, then choose the
rows a further `m+O(1)` layers inwards. Use row heights zero and `d`.
We claim that for a site `u` on the first row the expected number
of connections to sites on the second, restricted to the box

```
−m ≤ h ≤ d+m,             |x−x(u)| ≤ K₀ w,
```

is at least `c₃ exp(−τd)` for sufficiently large fixed `m,K₀`.
A connection lost by restriction has a simple path through a vertex
outside the box. Split at that vertex, using BK with the vertex open
in the site case. For departures above or below the indicated levels,
the lost sum is at most

```
C₃ Σ_{j<−m or j>d+m} exp(−τ(|j|+|d−j|))
    ≤ C₄ exp(−τd−2τm).
```

For lateral departures sum the first factor `C exp(−τK(z−u))`
over `|x(z)−x(u)|>K₀w` and bound the second row sum by a constant.
The result is `o(exp(−τd))` for large fixed `K₀`. The claim follows
from the lower slice estimate. Bounded lattice offsets can be absorbed
in the interface margin.

For every target `y` add to this restricted connection the two
terminal events of Section 5, including bounded paths across the
fixed margins from `u` and `y`. Let `X_u` count successful targets.
FKG gives `E X_u≥c₄ exp(−τd)`. To bound the second moment discard
the terminal conditions. Two targets joined to `u` are in one
background cluster. The three-point tree bound, proved as for four
points in Section 9.2, gives

```
E X_u² ≤ C Σ_j exp(−τ(|j|+2|d−j|)) ≤ C′ exp(−τd).
```

The sum includes coincident targets. Hence `P(X_u>0)≥c₅ exp(−τd)`.
No independence between paths from the same starting site is used.

In one window use a consecutive stretch of `b=⌊log n⌋` starting sites
and let `Y` count those with `X_u>0`. For two successes discard the
terminal events. If the background paths are disjoint, BK bounds this
contribution by `C exp(−2τd)` for each ordered pair of starts. In the
other case the two starts are in one cluster reaching the second row.
For a fixed first start, summing over **all** second starts on its row
and all targets, the three-point bound gives

```
C Σ_j exp(−τ(2|j|+|d−j|)) ≤ C′ exp(−τd).
```

This argument uses vertex-disjoint paths in the site case. For bonds
one may also use vertex-disjoint paths for the first alternative.
Consequently `E Y≥c b exp(−τd)` and
`E Y²≤C(b exp(−τd)+b² exp(−2τd))`. Since `b exp(−τd)=o(1)`,
Cauchy–Schwarz gives `P(Y>0)≥c′ b exp(−τw)`.

The entire window, including all possible dyadic terminal rectangles,
has tangential extent `O(log n)`. Use `Ω(n/log n)` disjoint windows.
The probability that all fail on one side is at most
`exp(−c₆ n exp(−τw))`. Test the common frames separately as in
Section 5. The resulting finite dependence range is bounded uniformly
in the parameters. For `C` large the good-island probability exceeds
the fixed domination threshold, proving the second part of (9.15).

**Location of the crossing.** At the complementary occupations
`p*,1−p*` both rates are `τ*=1/a*`. Choose `B` so large that
`exp(τ*B)>C` and `exp(−τ*B)<c` for both representations. At
`⌊a* log n−B⌋` both representations percolate, and at
`⌈a* log n+B⌉` neither does. The inequalities persist in an open
occupation interval at each such `n` by continuity and uniformity in
(9.15). Thus the two original critical probabilities are strictly
ordered in opposite ways by duality or matching. Monotonicity traps the
first crossing between these two widths.

Finally for `u<v` in either compact occupation interval Lemma 2.3 gives
`log τ(u)−log τ(v)≥log(−log u)−log(−log v)≥e(v−u)`.
Thus the rate drops by at least a fixed positive multiple of `v−u`.
At `w=a* log n+O(1)` the expression `log n−τ*·w` is bounded.
Varying either occupation by
`±B′/log n` with sufficiently large fixed `B′` places its two tests
on opposite sides of (9.15). This proves the two remaining claims
of (9.14). ∎

### 9.4. The exponential rate of the cylinder error

**Theorem (site cylinder).** Fix either H or T, `0<s<p_c`, and put
`τ=τ(s)`, `U=τ^(W)(s)`. For constants `c,C,M>0` depending on the graph
and `s` and all sufficiently large integer `W`,

```
c W^(−M) exp(−τW) ≤ U−τ ≤ C exp(−τW).                       (9.16)
```

In particular `−log(U−τ)/W → τ`. At the site crossover let `a_W` be
the coefficient obtained by matching the two quotients, **both** of
width `W` in units of `A`. Then

```
−log(a*−a_W) = W/a* + O(log W).                             (9.17)
```

These estimates do not specify a prefactor for use at a given width.

**Strategy.** The upper bound is (9.7). For the lower bound we use
the single-representative coupling of Lemma 8.1, with a prescribed
order of exploration. A cylinder cluster can stop with two reached
sites whose plane representatives are almost a period apart. From at
least one of them there is a short path of untested copies to the fresh
upper half-plane. We count these possibilities at different *last*
heights, so their probabilities add. The two connections leading to
the last height cost `exp(−4τW/3)` up to polynomial factors, and their
height advance earns back `exp(τW/3)` in the comparison.

**Coordinates.** Write sites as `(o,i,j)`, with orbit `o` and integer
indices `i,j`. On H use `(x,h)=(i,j)`. The neighbours of `(0,i,j)`
are the orbit-one sites in cells `(i,j),(i−1,j),(i,j−1)`. On T use
one orbit and `(x,h)=(i+j/3,j/3)`; upward steps in `(i,j)` are
`(0,1),(−1,1),(−1,2)`. Write `r=1,3` and `d=1,2` respectively, so
`h=j/r` and the largest upward step in `j` is `d`. The projection
reduces `i` modulo `W`. We use cell coordinates for all height tests.

**Two normal connections.** For `D₁=(−2,1)` and `D₂=(1,1)` in `(x,h)`,
and integer `t≥1`, either same-orbit plane function satisfies

```
g(tD_i) ≥ c (1+t)⁻² exp(−2τt).                              (9.18)
```

Use respectively `l₁=−x`, `l₂=x+h`. On `l_i=t` the sum of `g` is
at least `c exp(−τt)` by (9.9). The radial bound discards the part
`K>C₀(1+t)` at a loss of at most half, for a fixed large `C₀`.
There are `O(1+t)` remaining sites, so one point `z` has at least
the corresponding average. Reflection about the normal sends `z` to
`tD_i−z`, with equal two-point function. Indeed the two axes are
rotations of the normal in Section 2; reversal may be used for a
same-orbit displacement. Concatenate by FKG to obtain (9.18).

For both directions this lower bound, with a halved constant, holds
inside the coordinate rectangle joining the endpoints enlarged by
`b−1` on all sides when `t≤W` and `b=⌈C₁ log W⌉`, for sufficiently
large `C₁=C₁(s)`. In fact for a point `v` outside that rectangle,

```
K(v)+K(tD_i−v) ≥ 2t+b−1.
```

For `D₁` a negative height costs at least its magnitude in `K−l₁`,
as does a positive `x` coordinate. For `D₂` either negative coordinate
costs at least its magnitude in `K−l₂`. Apply this to `v` and to
`tD_i−v`. BK at a site outside the rectangle and the radial bound
give a lost probability at most
`C(1+t+b)² exp(−τ(2t+b−1))`, by counting in unit shells of the sum
of the two norms. This proves the restricted estimate. We will freely
decrease `c` and increase powers of `W` below.

**Reaching the next block.** Start separately from one random site of
each root orbit at height zero. In `j≤k`, `k≥0`, let `F_k` mean that
the root reaches a site with a neighbour above `k`. Summing over
the root orbits gives

```
Σ_o P_o(F_k) ≥ c W⁻¹ exp(−Uk/r).                             (9.19)
```

Here and below the root itself must be open. The sum over outgoing
edges of the probability of reaching the inner endpoint in this
half-cylinder, weighted by `exp(U j_outer/r)`, is at least one for
some root type. Otherwise the finitely many terms still give strict
inequalities at `U+ε`. Translate the half-cylinder with each root.
For a target below or on the cut the weighted probability is bounded
by `exp((U+ε)k/r)`; for a target above it apply the first-exit BK
maximum argument of Lemma 2.3. This would give all cylinder two-point
functions a strictly faster rate than U, contradicting the fixed-end
comparison of Section 8. There are `O(W)` outgoing edges and `U` is
bounded uniformly in W by forcing a single vertical path. This proves
(9.19).

**One exploration for all blocks.** Put

```
m=⌊W/3⌋,     t=m−2b,     D=rm+b,     B=D+d+1.
```

Use successive ceilings `k=0,B,2B,…`. At each ceiling finish the
root exploration in `j≤k`, retaining the representative of every
projection tested so far, including closed tests. Never test above
the current ceiling until starting the next block. If `F_k` fails,
the cluster is complete. Otherwise choose deterministically a reached
site with an upward neighbour above `k`. On H it has type one and
height `k`; on T it is at `k` or `k−1`. Set its lifted `i` to zero
by translation and use `j−k` as local row index in this block.

First explore from this site only into rows `1,…,D`, along edges
inside the following set of representatives. In the core `1≤j≤rm`
use `−2m≤x<W−2m` with local indices. At the last core row the two
extreme integer columns are `i=L,R` with

```
L=−2m on H,    L=−3m on T,    R=L+W−1.
```

For `rm<j≤D` retain this same interval `[L,R]` of integer columns.
Every row contains exactly one copy per projection per orbit. Use
only the plane edges within this set and edges from the chosen site
to it. Then complete the ordinary exploration through `k+B`, using
all remaining edges and retaining every previous test. This order
defines the usual quotient law: every newly requested bit is fresh
and is tested at a lift adjacent to a reached representative. All
open tests remain connected to the root in the plane. No choice of
order depends on future tests. In particular these instructions
give one coupling, independent of the eventual target height.

Given the past through `k` and `F_k`, with probability at least

```
c W^(−M₁) exp(−4τW/3)                                      (9.20)
```

the final cluster has maximum row `k+D` and both extreme columns
there have reached representatives in the specified lifts (type one
on H). To see this, join the chosen site to the cell `(x,h)=(0,b)`
in the core, using type one on H. Use both restricted connections
(9.18) from that cell. Their enlarged rectangles fit inside the core:
the lowest row has `h≥1`, the highest `h≤m−1`, and the two outer
horizontal coordinates before enlargement are `−2t,t`. Join their
endpoints to columns `L,R` on row `rm` by paths of length `O(b)`.
On H go up in the same column and then use horizontal two-step moves.
On T use triples of upward unit-row steps with total index increment
`(−1,3)` to keep `x` fixed at the end of each triple. Horizontal
unit moves on the last row use the preceding row: for a left move
take `(0,−1),(−1,1)`, for a right move `(1,−1),(0,1)`. At the start
one may take `(−1,2)` from row `−1` on T and compensate the bounded
offset in the interior. FKG gives the product lower bound, including
the `O(b)` forced sites. Projection is injective on the core.

In the last `b` rows force the two vertical columns open (both types
on H). Close all their other neighbours strictly above row `rm`,
including neighbours above `D`. These prescriptions cost only
`exp(−O_s(b))`. Require also that the rest of these `b` rows have no
open crossing from their bottom `d` rows to their top `d` rows
avoiding the two columns. Conditional on the prescriptions, the
remaining sites there are independent or fixed closed. The failure
probability is at most `C W² exp(−τ(b−2d)/r)` by the quotient
two-point bound, below `1/2` on increasing `C₁`. This blocks every
other ascent even from a fully wired lower region. The forced columns
themselves have no open exit above the block. The two extreme sites
have already been reached in their specified lifts by the restricted
exploration. This proves (9.20).

**Fresh continuation.** Use only the event about the maximum and the
two representatives in (9.20), which is measurable from the completed
exploration. We do not condition on any untested buffer sites used to
prove its probability. Write `J=k+D` and keep the shifted horizontal
index. No site above `J+d` has been tested.

* On T the sites `(R,J+1)` and `(L−1,J+1)` are neighbours of the
  right and left tips respectively. They project to one vertex, so at
  least one is untested. From it the step `(−1,2)` enters row `J+3`.
* On H the two type-zero sites in cells `(L,J)` and `(R+1,J)` touch
  the left and right tips respectively. Choose an untested one.
  From it go to the copy of the **opposite** type-one tip next to it,
  at `L−1` or `R+1` respectively. This copy is untested, since the
  opposite tip has already been tested one period away. Its upward
  neighbour of type zero at `J+1` is also untested: the only possible
  test from below would have used this very copy, and there are no
  reached sites above `J`. Continue through type one in that cell to
  row `J+2`.

For either graph this path followed by a fixed further upward margin
costs a positive constant. In the fresh half-plane above `J+d` the
expected number of connected sites on row `n` is at least
`c exp(−τ(n−J)/r)` for `n≥J+C₂`. Indeed use (9.9) with `L(z)=τh`
and discard paths leaving the
half-plane by the lower-margin estimate in Section 9.3. Take the
fixed upward margin sufficiently large. FKG joins the short forced
path to this event for each target. All these estimates are
conditional on the exploration transcript; unrevealed plane sites
still have their product law.

**Summation.** The events of (9.20) for different ceilings are
disjoint by the maximum reached row. Sum the lower bounds for the
expected number of plane connections on row `n` over the root types
and ceilings, and use (9.8) for the upper bound. Cancelling
`exp(−τn/r)` gives

```
C ≥ c W^(−1−M₁) exp(−4τW/3+τD/r)
      Σ_{k∈Bℕ₀, k+D+C₂≤n} exp(−(U−τ) k/r).
```

Send `n→∞` at fixed W. The sum forces `U>τ` and then equals
`1/(1−exp(−(U−τ)B/r)) ≥ r/((U−τ)B)`. Since `B=O(W)` and
`D/r≥W/3−1`, this proves the lower half of (9.16).

At the plane crossing evaluate the two quotient rates at `p*` and
`1−p*`. Their common value at the quotient crossing lies between
these two values by monotonicity. Both excesses over `τ*=1/a*`
satisfy (9.16) with this same exponent. Taking reciprocals changes
the absolute error by a factor bounded above and below by positive
constants. This proves (9.17). ∎

### 9.5. Matching the cylinder bounds up to constant factors

**Theorem.** Under the hypotheses of Section 9.4 there are constants
`0<c_s≤C_s<∞` such that for all sufficiently large `W`,

```
c_s exp(−τW) ≤ U−τ ≤ C_s exp(−τW).                         (9.21)
```

In particular at equal transverse widths the site coefficient satisfies
`−log(a*−a_W)=W/a*+O(1)`. We do not identify a limiting prefactor.

We prove the improved lower bound. The proof of Section 9.4 explains
the role of the two tips and the continuation into the plane. Here
we sum over the possible tip positions, close a bounded number of
sites to keep the two branches separate, and distinguish the possible
starting rows by the last narrow passage of the cluster.

**A lower bound for the intersection sum.** Keep the notation of
Section 9.2. Write `ψ_i=ξ−L_i`. Away from the origin the zero set of
`ψ₁` lies strictly inside `−x>h>0`, and that of `ψ₂` strictly inside
`x>0, h>0`. Indeed `ξ≥τK` gives the closed sectors, and every boundary
ray is a rotated corner, where `ξ>τK` by Section 9.2. Choose closed
cones `C_i` inside these open sectors, apart from their vertices,
containing the respective contact directions in their interiors.
Outside `C_i` we have `ψ_i(v)≥cK(v)` by compactness.

For positive integers `w` put `z₁=z`, `z₂=z+wA`. We claim that

```
c ≤ Σ_z f₁(z₁) f₂(z₂) ≤ C.                                 (9.22)
```

The upper bound is (9.11). For the lower bound start two independent
plane configurations at `a₁=0,a₂=−wA`, using orbit zero on H. Use
the two measures preceding (9.12) with terminal levels
`L_i(y−a_i)=τ n`, for an integer `n` sufficiently large compared
to `w`. With mass bounded below independently of `w`, each measure
has a path from its origin to a terminal site, strictly above height
zero after starting, whose first hit on the horizontal line of height
`2w` is to the left of `−w` for the first path and to the right of
`−w` for the second. Use physical coordinates on edges for this
statement; the type-one offset on H is `(1/3,1/3)`.

Here are the details. First start the measured connection at
`a_i+mB` for a large fixed integer `m`, keeping the same terminal
line. The change in weight is a fixed factor. By (9.9) the mass with
the new weight is bounded below. Restrict to paths whose displacements
from this raised start stay in `C_i ∪ {K≤m/2}`. Splitting a simple
path at any violation, BK and the terminal slice bound (9.8) give
a loss at most

```
C Σ_{v∉C_i, K(v)>m/2} exp(L_i(v)) g(v) ≤ C′ exp(−cm).
```

Orbit changes cost only bounded factors. Choose `m` large and force a
fixed ascending path from `a_i` to the raised start by FKG. This
gives the claimed mass in the original measure. The cones have height
bounded below by a positive multiple of `K`, so the terminal is above
`2w` when `n` is large enough. The inequalities for the first hits
follow from the strict cone inclusions with bounded lattice offsets.
The ascending paths exist on H by alternating the two types and on T
by the three steps of total increment `(−1,3)` in Section 9.4.

The orders at the bottom and top of this strip are opposite. By
planarity the two paths have a common vertex. Under the original
measure the mass of visiting a given site in cell `v` is at most

```
C Σ_u exp(−τK(u)) f_i(v+u−a_i).
```

Use the three-point tree bound with the branch site in cell `v+u`
and sum the last edge to the terminal line by (9.8). Thus the integral
of the number of common visits, bounded below by a positive constant,
is bounded above by a sum of shifted versions of (9.22), with
exponentially summable coefficients in the two shifts. By (9.11)
shifts outside a fixed box contribute less than half the lower bound.
For shifts in a fixed finite box, a fixed path of bounded length from
`v+u` to `v`, together with FKG, gives `g(v+u)≤C_u g(v)`, with the
analogous bound for the finitely many vertex orbits. Thus each such
shifted intersection sum is at most a constant times the unshifted one.
For shifts outside the box use the uniform bound (9.11) directly; the
exponentially summable coefficients in the boundary estimate make their
total arbitrarily small after the box is enlarged. This proves (9.22).

**Connections with room on each side.** We may restrict the sum to
`z_i∈C_i` for both indices at an exponentially small loss. In fact
on the excluded set `ψ₁(z₁)+ψ₂(z₂)≥c(K(z₁)+K(z₂))`. Normalize the
sum of the two norms to one and use compactness: two contact vectors
of equal height must either both vanish or both have positive height
and lie in the interiors of the cones. Also `K(z₁)+K(z₂)≥w`.
On the retained set, writing `z=(x,h)`, each of `−x,x+w,h` is
between `c w` and `C w`, since the two horizontal lengths sum to `w`.

Let `R_i` be the coordinate rectangle from zero to `z_i`, enlarged
by a fixed integer `m` on its four sides, using cell coordinates.
In separate copies let `A_i` be the connection between its two
specified orbit-zero sites inside `R_i`. For `m` large enough,

```
Σ_z exp(τ(w+h)) P(A₁) P(A₂) ≥ c > 0,                        (9.23)
```

with the cone restrictions understood. Indeed `L₁(z₁)+L₂(z₂)=τ(w+h)`.
For an exit through a side near the start, split the path at an
outside site `u`. Its contribution after weighting is bounded by
`C f_i(u) f_i(z_i−u)`. Here `u` is outside `C_i` with `K(u)≥m`.
The sum over `z` of the second factor times the other arm is bounded
by (9.11). For a side near the end use `z_i−u` in place of `u`.
The total loss is `O(exp(−cm))`.

We also need a uniform bound on the cost of isolating these two
connections. On `A_i` count the sites in `R_i` adjacent to its
exterior which belong to the connecting cluster. The weighted sum
in (9.23) with this count inserted is bounded above by a constant.
For a side near the start, the three-point bound at a boundary site
`v` gives, after tilting the arm,

```
C Σ_u f_i(u) g(v−u) f_i(z_i−u).
```

In this boundary strip `f_i(u)g(v−u)≤C exp(−c(K(u)+K(v−u)))`.
To verify it, the forbidden signed coordinate of `v` is within a
fixed distance of or beyond zero on the wrong side. Either `u` is
outside the cone or its signed coordinate is at least `cK(u)` on
the correct side, so `K(v−u)≥cK(u)−O(1)`. Now sum over `z` by (9.11)
and over `u,v` by the exponential bound. At the other two sides
reverse the increments along the connection, using `z_i−v,z_i−u`.

The same conclusion holds if one also counts boundary sites in
clusters touching any prescribed bounded number of sites in the
rectangle, whose positions can depend on `z`. Indeed a cluster
different from the connecting cluster witnesses a disjoint connection
to one of those sites. BK bounds the extra expected count by a
constant times `P(A_i)` since `Σ_v g(v)<∞`. We may further require
a bounded number of prescribed sites in each rectangle open: the
lower sum stays positive by FKG and the count bound still holds
with the extra indicators. Consequently, after fixing any such
prescriptions, we may require at most a fixed number of boundary
contacts in total and still retain a positive lower bound in (9.23),
by Markov's inequality. All constants here are independent of `w`.

**A single entrance.** Use the coordinates `i,j,r,d` of Section 9.4.
In the quotient restricted to `j≤k` let `X_k` be the number of
reached sites with a neighbour above the cut. For some fixed `D₀`,
uniformly in `k≥0` and large `W`,

```
Σ_o P_o(1≤X_k≤D₀) ≥ c exp(−Uk/r).                           (9.24)
```

The outgoing-edge argument for (9.19) gives this lower bound for
`Σ_o E_o X_k`, since degree and `U` are bounded. For large widths
`U≤3τ/2`, so (9.8) holds with `θ=U`. The three-point bound gives
`E_o X_k²≤C exp(−Uk/r)` by summing over the last `d` rows as in
Section 9.3. Discard `X_k>D₀` in the first moment and divide by `D₀`.

Work first with the **quotient law**. Reveal the lower cluster
through row `k` and suppose `1≤X_k≤D₀`. Select one upward edge
deterministically to row `k+1`; on T use the two-row step if its
source is in row `k−1`. Shift the selected endpoint to column zero
and take `k` as local row zero. Open this endpoint and close all other
outgoing neighbours of the revealed cluster. Close any untested
neighbours of the endpoint in rows at or below the cut. This costs
a bounded number of bits. On H continue through type one in the
same cell, and on T use the step `(−1,2)` to row three, leaving no
reached site in row two. No other site in the first `d` rows is to
be reached. From here the construction lies strictly above those rows.

**Two separated branches.** Fix `a>10m+100` integral and set
`w=W−4a`. Translate the two rectangles so that the starting cells are
`(−a,m+10),(a,m+10)` in `(x,h)` coordinates. Their final cells,
of common height `H′=m+10+h`, differ horizontally by `W−2a`.
Both gaps between the rectangles on the cylinder are at least
`2a−2m`. In particular their projections are disjoint and each is
injective, including its one-step neighbourhood. Use (9.23) here.
We specify the bounded connecting paths to make the geometry explicit.

* Continue up to `(0,6)` in cell coordinates. At height six go
  horizontally to `x=±a`, then rise to the two starting cells.
  On H use the two-step moves within a row and between successive
  rows. On T use the row and its predecessor for horizontal moves
  and triples of upward steps as in Section 9.4. In particular the
  cell `(i,j)=(−1,3)` is at `(x,h)=(0,1)`.
* From both final cells rise at constant `x` at the end of every
  unit of height to row `P=r(H′+m+5)`. Let the resulting integer
  columns be `b₁,b₂=b₁+W−2a`. Set `L=b₁−a`, `R=L+W−1`. Move in
  row `P` to `L+1,R` respectively, again using the preceding row
  as needed. Continue up these columns to end at row `J=P+3`.
  On H the last left step goes from type zero at `L+1,J` to type
  one at `L,J`, and the right tip is type one at `R,J`. On T the
  last left step is `(−1,1)` from `L+1,J−1`, and the right tip is
  at `R,J`. These are the only two reached tips of the specified
  type on row `J`.

Open the prescribed connecting paths. Inside each rectangle include
their sites and all interior neighbours of their exterior sites in
the contact list above. After exposing the interiors, close every
exterior neighbour of the clusters touching this list, except on
the prescribed paths. Close all other neighbours of the exterior
paths except inside the rectangles and at the entrance from below.
All imposed closures are on unexposed sites or sites already
closed; a neighbour below the cut already reached is allowed at the
entrance. The number of prescriptions is bounded after the contact
restriction. Their conditional cost is bounded below by a positive
constant. No other cluster can now join the two branches or ascend
from the lower region.

In the resulting upper portion all edges between reached sites lift
consistently to the indicated positions. Below the final horizontal
moves this follows from the gap in `x`, since every edge changes
`x` by at most one. In and above those moves the only column at
which a seam edge could occur is `L`, reached just at the last row.
On H the type-zero vertex at `L,J` is absent. On T a step across
the seam from `L` to `R` would have to go upwards. The few rows
where the two descriptions overlap are separated from the rectangle
tops by the height margin five. Thus there is no open seam edge.
Any discovery tree from the original root must enter through the
selected endpoint. Its lift gives the two specified tips one column
short of a full period apart, up to a common horizontal translation.
This conclusion holds for any fixed exploration order.

**Adding the alternatives.** Choose a fixed integer `M>r(m+12)+10`
and use cuts `k∈Mℕ₀`. Write `j_*` for the absolute last row. In
the completed exploration let `G(k,j_*)` require the two lifted tips
of Section 9.4 at this last row, a single reached column in the band
`k+1,…,k+d`, and at least two reached columns in each such band
at later grid cuts strictly below `j_*`. Require `k<j_*`. These
events are disjoint over the two indices and depend only on the
exploration transcript. The construction satisfies them: after the
first `M` rows the two separate ascending connections cross every
such band, in distinct columns, up to and including the last tips.
The two sites in a band need not be in the same row; the gap between
the two rectangles also separates their column indices across `d`
rows. The final paths use distinct columns modulo `W`.

For a fixed cut and lower history the constructed alternatives for
different `z` are disjoint. The last row `k+J` determines `h`, and
the two adjacent projected tip columns determine `L mod W`, hence
`x`, since `−w<x<0` and at fixed height the spacing is one.
Consequently (9.23), the bounded costs and (9.24) give

```
Σ_o Σ_{j_*>k} exp(τ(j_*−k)/r) P_o(G(k,j_*))
    ≥ c exp(−τW) exp(−Uk/r).
```

Indeed `J/r=h+O(1)` and `W−w=4a`. The lower-history calculation
estimates probabilities in the ordinary quotient configuration.
We use just one coupling with the plane, exploring from the root in a
fixed order. No condition on unused sites in the construction is
retained when continuing from the two tips.

Apply the fresh continuation of Section 9.4 to each transcript,
with final row `j_*`, and (9.8) to the plane target row `n`.
Cancel `exp(−τn/r)` and let `n→∞`, using monotone convergence for
the included indices `j_*≤n−C₂`. The result is

```
C ≥ c exp(−τW) Σ_{k∈Mℕ₀} exp(−(U−τ)k/r).
```

Now `M` is fixed. The sum first forces `U>τ` and is then at least `r/(M(U−τ))`,
proving (9.21). The conclusion for `a_W` follows by the same
monotonicity and reciprocal comparison as in Section 9.4. ∎

**Consequences for comparing finite widths.** At equal widths the
two quotient rates at `p*` have log ratio of order at most
`exp(−W/a*)`. The power inequality of Lemma 2.3 applies also to
each cylinder, by finite exhaustion. The log ratio decreases by at
least `2e` times the increase in occupation. Hence

```
|p_W−p*| = O(exp(−W/a*)).
```

There is no corresponding lower bound here for the shift of `p_W`:
the two rate errors enter the difference with opposite signs. For
the coefficient, the least sufficiently large equal width giving
actual error at most `ε` is `a* log(1/ε)+O(1)` as `ε↓0`. More
precisely, minimize over widths beyond any fixed onset of (9.21);
the lower estimate excludes all widths below this window and the
upper estimate accepts all widths above it. No monotonicity in
width is required. For any positive integer `b=b(W)→∞`,

```
(a_{W+b}−a_W)/(a*−a_W) = 1−O(exp(−b/a*)).
```

This follows by dividing the upper error at `W+b` by the lower
error at `W`. A fixed spacing, such as two successive widths, does
not meet the hypothesis. A prescribed numerical error at a specific
width still needs explicit constants or a separate finite test.

### 9.6. The two bond cylinders

**Theorem.** For independent bonds on either `H` or `T*` of Section 1
and fixed `0<s<p_c`, the quotient by `WA` satisfies

```
c_s exp(−τW) ≤ τ^(W)(s)−τ(s) ≤ C_s exp(−τW)                  (9.25)
```

for all sufficiently large `W`, with `0<c_s≤C_s<∞`. In particular
the equal-width **bond** crossing of Section 8 satisfies
`−log(a*−a_W)=W/a*+O(1)` and `|p_W−p*|=O(exp(−W/a*))`,
using the bond constants of Section 7.

**Coordinates.** Put `(q,r,d)=(0,1,1)` on H and `(1,3,2)` on T*.
Use a cell `(i,j)` with coordinates `(x,h)=(i+qj/r,j/r)`. In either
graph the neighbours of vertex `(0,i,j)` are

```
(1,i−1,j),     (1,i,j−q),     (1,i,j−d).                    (9.26)
```

For T* take the two faces of the elementary rhombus with vertices
`0,e₁,e₂,A`, based at translates by `iA+j e₂`. The first face has
centre `A/3`; the second has centre `2A/3`. In (9.26) take as type
one in cell `(i,j)` the **second face based one step e₂ higher**.
Indeed the second faces adjacent to the first have bases translated
by `0,−e₁,−e₂`; subtract `e₂` and use `e₁+e₂=A`. Relative to the
first centre the offset of type one is `(2/3,1/3)` in the `A,B`
basis. This changes row labels by a bounded amount, with the same
period and rate. All tests on rows below use cell labels. Both graphs
have exactly one edge from type zero to the preceding column in the
same row.

**Upper bound.** Use the bond exploration of Lemma 8.1 from one vertex,
testing an edge only from a reached representative to an unreached
projection. Keep the first successful representative. Each tested
open plane edge lies in the discovery tree. Write `D` for its vertices.
On a plane connection to a target outside `D`, consider the first edge
`uv` after the last visit `u` to `D`. This plane edge is untested.
The projection of `v` must be reached: otherwise the quotient edge
would have been tested from `u` at this very lift and found closed.
Thus `v` has a different reached representative `v′`. Everything
after `u` uses untested plane edges. Conditional on the transcript,
charge the exit at most `s exp(λh(v))` times the finite-domain maximum
of Section 9.1: the suffix from `v` can be required to avoid `uv`.
Count exits by edges, allowing bounded multiplicity at a vertex.

Take the last common vertex of the paths to `u,v′`. BK separates the
trunk and the two arms, now ending at `u` and `v′`. The arm splitting
argument of Section 9.1 works for independent copies of **edges**,
since each witness has simple projection. The displacement to `u`
differs from that to `v` by one step. Thus the arm product is bounded
by `C_s g(z)g(z+kWA)` for a relative displacement `z` to `v` and
some `k≠0`. Here and throughout this proof `g` is the same-orbit bond
function; bounded changes of cell or type cost bounded factors by FKG.
For fixed projected fork and relative positions only boundedly many
edges are possible. This includes a zero arm or `v′` equal to the root.

The proofs of (9.8)–(9.13) apply verbatim with disjoint edge witnesses,
`g(0)=1` and the exiting bond included in the first-exit test. The
initial comparison of row sums follows by the lifted discovery tree.
The two face orientations have equal same-orbit functions by inversion,
and the translation lattice and the six symmetries of the norm are
the ones used in Section 9.2. Thus (9.11) and the trunk estimate give
the upper bound in (9.25), exactly as after (9.13).

**The two connections.** In the plane use the proof of (9.22)–(9.23)
with type-zero endpoints. For clarity, here are the bounded moves
needed for the planar intersection argument and for joining the
rectangles. Write `o(i,j)` for a vertex. From `0(i,j)` on H a rise
to `0(i,j+1)` uses `1(i,j)` and a left step to `0(i−1,j)` uses
`1(i−1,j)`. On T* the corresponding lists after `0(i,j)` are

```
rise:  1(i−1,j), 0(i−1,j+2), 1(i−1,j+1), 0(i−1,j+3);
left:  1(i−1,j), 0(i−1,j+1), 1(i−1,j−1), 0(i−1,j).
```

A right step reverses a left one. Each rise advances one unit of
height at fixed final `x`, staying strictly above the initial physical
height after the first step. This last assertion uses the type-one
offset on both graphs. The first-hit order at height `2w` and the
intersection of paths follow as before. The cluster boundary estimate
after (9.23) counts vertices incident to outgoing edges, with at most
three edges per vertex. Force finitely many internal connector bonds
by FKG and include their endpoints and the interior ends of all
prescribed crossings of the rectangle boundary on the contact list.
The same Markov bound then permits closing all unprescribed outgoing
bonds of the listed clusters at bounded cost.

**One entrance and two tips.** In `j≤k` use (9.24), counting reached
vertices incident to bonds across the cut. Its first moment proof now
includes the factor `s` on each outgoing edge; the second moment uses
the bond tree bound. On `1≤X_k≤D₀` open one selected outgoing bond to
local `0(0,1)` and close all others from the lower cluster. This choice
is always possible by (9.26), including from row `k−1` on T*. Close
all other bonds back below the cut from the prescribed upper path.
On T* begin with `0(0,1),1(−1,1),0(−1,3)`. On both graphs the current
type-zero cell is now `(x,h)=(0,1)`. Use the rises to height six, then
the horizontal moves and rises to the two starting points of Section
9.5. Use the same `a,w,R_i,H′,P,b₁,b₂,L,R`, with `r` as above.

In row `P` take the horizontal moves from `b₁,b₂` to `L+q,R+q`
respectively, ending in type zero. Put `J=P+3`. On H rise three
times in each column, then add `1(R,J)` on the right. On T* rise
once on each side, ending at `0(L,J),0(R,J)`. On the right append

```
1(R,J−1), 0(R,J+1), 1(R,J).
```

Open the prescribed bonds. Outside the rectangles close all other
bonds incident to these paths, except at the connection to the lower
cluster. Apply the preceding contact rule at the rectangles. These
closures include every edge across the seam between the two final
branches, even if its two projected endpoints are reached.

The indicated vertices above the entrance project injectively.
Below the final horizontal moves use the two gaps of Section 9.5.
Those moves and the final rises use columns `L,…,R` on H. On T*
the only extra column is `R+1`, used just by `0(R+1,P)`; column `L`
has no type-zero vertex before `P+2`. The horizontal moves use rows
`P−1,…,P+1`, separated from the rectangles by the fixed margin.
Any open edge in this part of the cluster therefore lifts consistently:
we prescribed its lift or it lies inside a rectangle. A discovery
tree in the quotient has to enter through the selected bond and
reaches `0(L,J),1(R,J)` in the specified lifts up to a common shift.
The last row is `J+q` in local indices. Its unique type-one vertex
on H or its unique type-zero vertex on T* identifies `R mod W`.
Hence for a fixed cut and lower history the last row and terminal
position recover `h,x` as in Section 9.5.

**Distinguishing the cuts.** Fix one exploration order, independent
of the construction. In its discovery tree count edges across each
horizontal cut, including edges jumping over a row. At the chosen
grid cut there is exactly one. At every later grid cut strictly below
the absolute row `k+J` there are at least two: the arms have separated
before the next cut and each reaches `k+J`. On T* the right arm
extends **one row higher**, so the cut at `k+J` is excluded.
Require the chosen cut itself to be below that row. This rule identifies
the last grid cut with one edge below `k+J`. It uses only the transcript
and the maximum reached row, so the alternatives indexed by `k` and
the maximum are disjoint. The lower construction estimates probabilities
in the ordinary bond law; the coupling will condition only on the
discovery transcript.

**A fresh bond.** The two edges

```
0(L,J)   — 1(L−1,J),          1(R,J) — 0(R+1,J)
```

have one projection. At most one has been tested. Take an untested
one. From the first new vertex go to `0(L−1,J+d)`. From the second
new vertex on H go through `1(R+1,J)` to `0(R+1,J+1)`. From the
second new vertex on T* follow

```
1(R+1,J−1), 0(R+1,J+1), 1(R+1,J), 0(R+1,J+2).
```

All vertices after the first step lie outside the reached lifts:
require in the transcript the indicated terminal pattern of the
construction in rows `J−1` and higher, up to common translation.
In particular there is no representative in column `R+1` or `L−1`
there. Each further edge has two unreached ends and is untested.
From the resulting type-zero site above the last row, rises reach
the fresh half-plane above the last row plus `d`, with any fixed
additional margin. Their edges also have two unreached ends. The
conditional continuation estimate of Section 9.4 follows, with a
constant cost for the prescribed bonds.

Finally sum over the disjoint alternatives as at the end of Section
9.5. The depth is `J/r=h+O(1)` and `w=W−4a`, so (9.23) and (9.24)
again give `C≥c exp(−τW) Σ_{k∈Mℕ₀} exp(−(U−τ)k/r)`. This proves
the lower bound in (9.25). Monotonicity at the crossing, reciprocals
and the log ratio argument following (9.21) give the two conclusions
for the bond coefficients. ∎

### 9.7. Unequal widths and the location of the crossing

Use `L=H` and `L′=T` for sites, `L=H` and `L′=T*` for bonds. In
either model let `p_{W,V}` be the intersection of the two finite rates
`U_W(p)` on L and `U′_V(1−p)` on L′. The prime here designates the
second lattice. Write `a_{W,V}` for the reciprocal of the intersection
rate. All heights are in the same macroscopic units as before.

**Theorem.** There exist an integer `B₀≥1` and constants `0<c<C<∞`
such that for all sufficiently large `m=min(W,V)`,

```
c exp(−m/a*) ≤ a*−a_{W,V} ≤ C exp(−m/a*),
                     |p_{W,V}−p*| ≤ C exp(−m/a*).             (9.27)
```

If `|V−W|≥B₀`, then also

```
sign(V−W) (p_{W,V}−p*) ≥ c exp(−m/a*).                       (9.28)
```

Thus one can bracket `p*` asymptotically using `(m+b,m)` and
`(m,m+b)` for any integer `b=b(m)→∞`. Their separation has order
`exp(−m/a*)`. The assertion also works for every fixed `b≥B₀`. It
does not give numerical values of `B₀` or the onset in `m`.

**A uniform bound on changes of occupation.** On a fixed compact
interval `[s₀,s₁]⊂(0,p_c)` of either pure lattice, let `R` denote
its plane rate or any of its cylinder rates for widths at least two.
For some constants `0<l≤D<∞` independent of the width,

```
l(v−u) ≤ R(u)−R(v) ≤ D(v−u),           s₀≤u<v≤s₁.           (9.29)
```

The lower bound follows from the power inequality, as in Section
9.3, since `R(v)≥τ(s₁)>0`. For the upper bound we detail a common
tail estimate. The plane cluster of one root at `s₁` satisfies
`P(|C|≥t)≤C₀ exp(−c₀t)` in number of vertices. Indeed divide the
integer cell coordinates into disjoint squares of a fixed large side
`k`. The squares visited by a cluster form a connected set on the
square lattice with diagonal adjacency. For each square in such a
set of size `j>9`, a vertex in it connects out of its surrounding
three-by-three block. Test this up to the first exit, using at most
the surrounding five-by-five block. By the plane exponential bound
the probability of this test is at most `C₁k² exp(−c₁k)`, uniformly
in the square. From the prescribed set take the largest of the 25
residue classes of squares modulo five. The corresponding tests are
independent. There are at most `8^(2j)` connected sets of size `j`
containing the root square, by a traversal of a spanning tree.
Choose `k` making the resulting sum geometric. Each square contains
at most `2k²` vertices. This proves the tail, using almost sure
finiteness in the plane. From a single root the lifted discovery
tree of Section 8 embeds the entire quotient cluster in the plane
cluster. Hence the same tail holds on every cylinder and at all
smaller occupations. No wired starting row is used in this estimate.

Let `P_s(n)` be the probability of reaching height at least `n` from
a fixed root, with that root random for sites. Its rate is R: on the
plane use Lemma 2.1 and the connections along `2B−A`; on a fixed
cylinder use the end comparison of
Section 8. Equivalently take a union over the finitely many first
and last cut vertices and force bounded end paths at that width.
A fixed advancing route gives `P_s(n)≥exp(−C₂(n+1))` uniformly in
the width. Take an integer `K` with `c₀K>C₂`. At occupation v,
except on an event of probability at most `C₀ exp(−c₀Kn)`, a success
has a simple witness using at most `Kn` open variables. Choose one
deterministically before retaining each open variable independently
with probability `u/v`. Then

```
P_u(n) ≥ (u/v)^(Kn) (P_v(n)−C₀ exp(−c₀Kn)).
```

Take exponential rates at each fixed width or on the plane. This
gives `R(u)−R(v)≤K log(v/u)≤(K/s₀)(v−u)`, proving (9.29).

**Proof of (9.27)–(9.28).** By Section 8 the finite crossing,
for either ordering of the widths, lies in any fixed small
neighbourhood of `p*` once m is sufficiently large. Use common
constants in (9.29) there and on the reflected interval. At `p*`
the two finite rates are `τ*+x,τ*+y`, where `τ*=1/a*`. By (9.21)
or (9.25), for some `α,β>0`,

```
α exp(−τ*W) ≤ x ≤ β exp(−τ*W),
α exp(−τ*V) ≤ y ≤ β exp(−τ*V).
```

The shift has the sign of `x−y`, and its absolute value lies between
`|x−y|/(2D)` and `|x−y|/(2l)`. If `x≥y`, the crossing rate exceeds
`τ*` by at least `y+l(x−y)/(2D)` since the second rate increases.
The exchanged inequality holds when `y≥x`. In either case the
excess is between `l max(x,y)/(2D)` and `max(x,y)`. Taking reciprocals
proves (9.27), even for unbounded ratios of widths. Choose `B₀` so that
`β exp(−τ*B₀)≤α/2`. With this separation the narrower branch has the
larger excess by at least `(α/2)exp(−τ*m)`, proving (9.28). ∎

Among pairs beyond a fixed onset of (9.27), the smallest **sum** of
widths giving coefficient error at most `ε` is therefore
`2a* log(1/ε)+O(1)`. The lower bound follows by applying (9.27) to
the smaller width and the upper bound by choosing equal widths. This
counts geometric width; the two transfer tables have different costs.

**Consequence for the original islands.** Write `P_n(w),Q_n(w)` for
the direct and complementary thresholds in Section 1 and `F,G` for
their limiting curves in the corresponding model. On any compact
interval of positive `a` where both curves are in their interior
regimes, uniformly for `a=w/log n` in that interval,

```
|P_n(w)−F(a)| + |Q_n(w)−G(a)| ≤ C/log n.                     (9.30)
```

Indeed `τ_L(F(a))=τ_{L′}(1−G(a))=1/a`. Change either occupation
by `±D₀/log n` in the direct or complementary representation.
By (9.29) the two values of `log n−τw` straddle zero by at least
`lD₀ min a`. For sufficiently large fixed `D₀`, (9.15) therefore
traps each threshold between its two test values. The required
compact occupation intervals exist by the interior assumption.

Take such an interval containing `a*` in its interior. For each
curve, (9.29) bounds the absolute change from its crossing value
above and below by positive constants times `|1/a−1/a*|`. The
two changes have opposite signs. Consequently for `d=w−a* log n`
there are constants `c,C>0` such that

```
c|d|−C ≤ (log n) |P_n(w)−Q_n(w)| ≤ C(|d|+1).                (9.31)
```

In particular a threshold gap of order at most `1/log n` locates the
width within `O(1)` of the first crossing, and conversely. For the
forward implication widths outside this neighbourhood of ratios are
excluded by monotonicity and the two strict limiting signs at its
ends. No nonzero lower bound is asserted inside the bounded window.

## 10. Exact local statistics and different threshold limits

**Theorem 2.** For all sufficiently large `N` divisible by eight, two
periodic triangle–hexagon tilings with common periods `NA, NB` have
identical multiplicities of rooted balls of every radius up to `⌊N/32⌋`,
even with all oriented relative positions retained. Both converge locally
to `T` with a uniform root in a period cell. Their critical probabilities
converge to the two extremes `p_c(T)` and `p_c(H)`, simultaneously for
bonds and sites.

**Proof.** Put `n=N/2` and `W=⌈(log n)²⌉`. Start from the direct array
of side `n` with gaps of width `W`. Across selected sides restore all
missing colour-zero sites on the middle half of the side. For the right
side of cell `(i,j)` the modified rectangle has coordinates

```
[(i+1)n−⌈W/2⌉,(i+1)n+⌊W/2⌋) × [jn+n/4,jn+3n/4).
```

Use the transposed rule for an upper side. In the first array select
right sides when `j` is even and upper sides when `i` is even. In the
second select right sides when `i` is even and upper sides when `j` is
even. Each array has two rectangles of each orientation per common
period cell.

Every ambient edge changes each coordinate by at most `2/3`. Distinct
rectangles, including their translates, are separated in maximum norm by
at least `n/4−⌈W/2⌉ > 2⌊n/16⌋`. Thus a marked ambient ball in the
stated range sees at most one modification. The effect on its histogram
of one rectangle depends only on the orientation, by the original
periods `nA,nB`. These changes add. Discard missing roots and recover
each graph ball from the marked ambient ball of the same radius. For
each fixed radius the proportion seeing a deletion tends to zero.

In the first array the middle thirds of even rows and columns contain
continuous strips of `T` with widths proportional to `n`. At any fixed
`p>p_c(T)` join successive strip intersections by long crossings, with
both crossings in each intersection square. Extend each long crossing
across both end squares. The failure probability per intersection is
`O(n² exp(−cn))` by subcriticality of the complementary variables.
The bounded dependence argument of Section 5 proves percolation.

In the second array every seam between two-by-two blocks retains the
whole gap. Place block boundaries on the midlines of these seams.
The band of width `W/8` immediately outside each block lies in `H` with
a fixed lattice margin. At fixed `p<p_c(H)` its crossing probability is
at most `C n² exp(−cW)`. An infinite simple path yields arbitrarily long
simple chains of visited blocks, each with a band crossing. Among `ℓ`
distinct blocks at least `ℓ/9` have a common index modulo three in both
coordinates and independent crossing events. Summing over at most `8^ℓ`
chains from a fixed block excludes percolation for large `n`. Inclusion
between `H` and `T` supplies the other inequalities in both limits. ∎

**Corollary.** A rule based on the common histogram has worst-case
absolute error at least half the limiting gap, up to `o(1)`. For bonds
the gap is `1−4 sin(π/18)`; for sites it is `h_s−1/2`.

### 10.1. All limiting thresholds at the same observation radius

**Theorem 3.** Fix `0 < c < 1/4`. For each sufficiently large integer
`N` there is a family of tilings with full translation lattice
generated by `NA, NB` and a single common histogram through radius
`⌊cN⌋` in the sense of Theorem 2. For either model, every number in
`[p_c(T),p_c(H)]` occurs as a limit along a choice of one member for
each `N`. All choices have local weak limit `T`.

**Construction.** Put `L=⌊2N/3⌋` and use `I=[0,L)`, `J=[L,N)`
modulo `N`. Put

```
W=⌈(log N)²⌉,   m=W+1,   b=m²,   M=2b+m,   D=⌊L/M⌋.
```

Here `D/W → ∞`, `log D/log N → 1` and `bD/N → 1/3`.
Retain colour zero throughout the square `I×I` and the inner square
`[L+W,N−W)²` of `J×J`. In `J×I` retain it on the horizontal bands

```
J × [jD,(j+1)D−W),       j=0,…,M−1,
```

subject to two cuts across each band. The first cut begins at `L+2W`
and has width `W`. The second begins at `N−2W` and has width `j−b`
for `b≤j<b+m`, and `W` elsewhere. Cuts are half-open and delete colour
zero. Member `k`, for `0≤k≤W`, fills the first cut on band `j=b+k`.
Use the transpose in `I×J`. Delete all remaining colour-zero sites.
Thus the selected band has only a gap of width `k`; all other bands
have a gap of width `W` at the first cut.

**Periods.** A translation preserving the tiling preserves its hexagon
centres. These form a nonempty subset of the integer coordinate lattice,
so both components of a period are integers. Count retained colour-zero
sites in each row over one period. The rows with at least `N−2W` such
sites are exactly the intervals `[jD,(j+1)D−W)` in `I`. Indeed each
has at most two cuts, whereas the other rows of `I` retain just `L`
sites. A row of `J` retains at most `M(D−W)+(N−L)−2W < N−2W`.
In this cyclic list of intervals the unique longest gap ends at zero.
It follows that the vertical component of a period is divisible by `N`.
The column counts give the same conclusion for the horizontal component.

**Counts.** First leave every first cut in place. If a radius-`r` ball
meets a restored rectangle, its entire support lies within `4r/3` of
that rectangle in the coordinate maximum norm, since an ambient
edge changes either coordinate by at most `2/3`. For `r≤⌊cN⌋` this
is at most `4cN/3 < N/3`. The longitudinal distance to every second
cut, including periodic copies, is at least `N−L−5W`. The transverse
distance to either end of the list of bands is at least `bD`. Both
exceed `4cN/3` for all sufficiently large `N`.

In particular the entire enlarged horizontal modification has its
second coordinate in `[0,MD)`. It can extend into `I×I` in the first
coordinate. There the background is constant; in `J×I` the visible
pattern repeats with pitch `D`. Translating by a multiple of `D` from
any eligible band to any other therefore preserves the unmodified
pattern on the enlarged rectangles. The transposed argument applies
to the vertical modifications. No ball meets both restorations:
a ball meeting the horizontal one has all its second coordinates in
`I`, while the vertical restoration has second coordinate in `J`. Consequently
the changes of the oriented histograms are identical by translation,
and the two orientations affect disjoint sets of roots. This includes
changes of root status. The proportion of deleted sites is
`O((MW+M)/N)`, uniformly in `k`, giving the local limit.

**Threshold.** Let `k/log N → a` and take `t<p<h`, using the site or
bond values as appropriate. Suppose first that `a tau_H(p)>1`, allowing
`a=∞`. Fill all second cuts except on the selected bands. Split each
band at its remaining cut and attach each half to the square `I×I` at
its end. Regard each inner square of `J×J` as a separate island. Distinct
islands have coordinate maximum distance at least `k` before bounded
interface adjustments. Indeed, on one band the two halves are separated
by `k` or `W`, and different parallel bands by at least `W`. The inner
squares have margin `W`. Near an intersection of perpendicular arrays,
both bands belong to the same incident square at distances strictly
less than `W` from the corner: the first `2W` and last `W` units of
each band are uncut. The same observation applies to a square and a band at its end.
Thus changing bands cannot bypass the minimum separation.

Each island has `O(MN)` boundary sites and diameter `O(N)`. Contract
the enlarged islands as in Section 4. From every boundary site a
transition must reach one of four half-planes at distance `k−O(1)`.
Only boundedly many islands are within three period cells; the sum for
more distant cells is exponentially small in `N` by radial decay.
Hence the row sum is at most
`C M N exp(−(tau_H(p)−epsilon) k) + O(exp(−c′N))`, which tends to zero
for small enough `epsilon` since `log M = o(log N)`. Section 4 excludes percolation.

If `a tau_H(p)<1`, the selected bands and the squares `I×I` contain
a square grid of strips of width `D−W`, interrupted only at the second
cuts. For `k→∞`, use Section 5 there, with `r_N` of order `log N`.
There are `Ω(D/r_N)` disjoint trials on the middle half of each cut.
Since `log D/log N → 1`, (5.3) still tends to zero. For bounded `k`
use a fixed terminal path across the gap, with probability bounded
below uniformly for bounded widths. On each side of a cut require a
transverse crossing in the band at depths `[2r_N,3r_N]` spanning the
middle three quarters of the strip. Connect it to the grid intersection
by a longitudinal crossing in the middle third of the strip, extending
from depth `r_N` through the whole intersection square. Require crossings
in both directions of the middle half of that square. Planarity connects
the paths, and the additional failure probability is at most
`C N² (exp(−c r_N)+exp(−c′D))`. A sufficiently large constant in `r_N`
and bounded dependence at period scale give percolation. The two
estimates also cover `a=0` by splitting at a fixed large gap width.

For any interior target `p` choose `k=⌊log N/tau_H(p)⌋`. Strict
monotonicity of the rate gives convergence to `p`; the choices `0,W`
give the endpoints. The same finite family serves both models, with
the choice of `k` allowed to depend on the model. ∎

In particular, in either model the finite set of thresholds at period
`N` converges in Hausdorff distance to the entire interval. Indeed take
a finite ε-net of the interval and apply the theorem to its finitely
many points. For all sufficiently large `N`, the family then realizes
a `2ε`-net, and graph inclusion puts all its thresholds in the interval.

### 10.2. Locating the crossover from two fixed histograms

Write `P_N(k)` for the threshold of member `k` of Theorem 3 and
`Q_N(k)` for the threshold after interchanging present and absent
colour-zero sites. Use the same percolation model in both. Define
`F(a),G(a)` by (6.1)–(6.2) for bonds and by (9.3)–(9.4) for sites.
Extend the curves continuously to `a=0,∞` by the ordered pairs
`(t,h),(h,t)`, using the corresponding thresholds for the model.

**Corollary.** The complemented family also has a single histogram
through radius `⌊cN⌋` and full translation lattice generated by `NA,NB`.
Its local limit is `H`. Uniformly for `0≤k≤W`,

```
|P_N(k) − F(k/log N)| + |Q_N(k) − G(k/log N)| → 0.
```

For any choice of `k_N` with `|P_N(k_N)−Q_N(k_N)| → 0` one has
`k_N/log N → a*` and both thresholds tend to `p*` for that model.
In particular this holds for the first `k` with `P_N(k) ≥ Q_N(k)`.

**Proof.** Complementing the marked colour-zero pattern commutes with
translation and preserves equality of the ambient patch counts. In
the complemented tiling the hexagon centres again force integer periods,
and integer translations preserve the pattern exactly when they preserve
its complement. Only a vanishing fraction of fixed-radius balls can meet
a retained colour-zero vertex.

Take any sequence with `k/log N → a` in the compactified half-line.
The direct limit was proved in Section 10.1. For the complemented
family use the bond dual or the planar representation of the site
matching graph from Section 9. Now the same islands are supercritical
at the complementary parameter and the intervening background is `T*`
or `T`, respectively, in the corresponding open parameter interval.
For the estimate excluding percolation we may again fill the unused
second cuts in the *direct* pattern. This deletes primal sites in the
complement, increasing its threshold by inclusion. By duality or (9.1)
this decreases the threshold of the graph being tested. Thus exclusion
there suffices. The distances, the `O(MN)` boundary bound and the
half-plane estimate apply unchanged. For the reverse estimate the
selected strips have the same margins. Use the bounded terminal
adjustments of Lemma 3.1 for dual bonds and the occupied centres of
Section 9 for matching sites. The frame crossings and disjoint trials
of Section 10.1 therefore give the complementary limit, including the
bounded-gap and divergent-ratio cases. This proves convergence along
every such sequence. If uniform convergence failed, a subsequence of
offending ratios would have a limit in `[0,∞]`, a contradiction.

The curves have a unique intersection. Compactness gives the assertion
for approximate equality. For each `ε` with `0<ε<a*`, the difference
`F−G` is bounded strictly below zero on `[0,a*−ε]` and strictly above
zero on `[a*+ε,∞]`. The grid reaches beyond `a*+ε` and its mesh tends
to zero. This proves the first-crossing assertion even though moving
the restored band need not give nested graphs. ∎

### 10.3. A common radius asymptotic to half the period parameter

**Theorem 4.** There are integers `r_N` with `r_N/N → 1/2` for which
all conclusions of Theorem 3 and Section 10.2 hold with common radius
`r_N`. The periods are still `NA,NB` and the edge length is one. In
particular the shortest translation has length `√3 N` in the plane
and length `2N` in the ambient triangular graph.

**Construction.** The ambient triangular distance between colour-zero
sites with coordinate difference `(x,y)` is

```
d(x,y) = max(|x−y|, |x+2y|, |2x+y|).
```

The hexagons `d≤N` centred at `Nℤ²` tile the plane. Indeed distinct
centres have distance at least `2N`, and each hexagon has coordinate
area `N²` (the change to triangular coordinates has determinant three).
For the distance assertion, `d(x,y)≤1` for integers forces
`|3x|,|3y|≤2`, so only the origin is possible; `d(1,0)=2`. The
disjoint interiors and the area identity give a covering, since any
uncovered point would lie in an open set of positive area. The
eroded hexagons below are disjoint even along their boundaries.
Use the following integers, with all intervals half-open:

```
W = ⌈(log N)²⌉,   m = W+1,   D = ⌊N/(log N)⁴⌋,   L = mD,
C = ⌊N/2⌋,        r_N = ⌊N/2 − 4L⌋.
```

Thus `L=o(N)`, `D/W → ∞`, and `log D/log N → 1`. In each cell use
coordinates relative to its centre.

* Outside `0≤y<L`, retain colour zero only in `d≤N−3W`, on the bands
  `[jD,(j+1)D−W)` for integer `j`, excluding `0≤x<W`. On each horizontal
  row of this set discard singleton intervals.
* In `0≤y<L` use the entire horizontal period, taking `x` modulo `N`.
  This slab meets only cells of the same row since `L<N/3`. On band
  `[jD,(j+1)D−W)` with `0≤j<m` retain colour zero except at two cuts
  `[0,W)` and `[C,C+j)`. Member `k` restores the first cut on band
  `j=k` alone. Leave the gaps between bands empty of colour-zero sites.
* Retain also the single colour-zero site `(0,C)` in each period.

All remaining colour-zero sites are deleted. Each member has the
specified full periods: every translation is integral by the hexagon
centres, and `(0,C)` is the unique retained centre modulo the periods
with neither horizontal neighbour at coordinate distance one retained.
Indeed this point is within one layer of a hexagon side, and the other
retained intervals have length at least two. This criterion is a
property of the marked array, which an integral period preserves.

**Histograms.** In the array before restoration, on `d≤N−5L` the
entire pattern is given by `y mod D < D−W` and `x` outside `[0,W)`.
Here the second cuts are absent because `|2x+y|` near those cuts is
at least `N−2W−L−2` in the special slab. Trimming, the marker and
the cell boundary cannot affect this inner hexagon. Each restoration
lies in `d≤2L+2W`, so its ambient `2r_N` neighbourhood lies inside
that hexagon. No radius-`r_N` ball meets two different copies. Translate
the roots whose balls meet a restoration by `(0,(k′−k)D)` when changing
from `k` to `k′`. On their entire supports both the old and new words
match under this translation. The changes to the common histogram
therefore agree, including the status of the roots. The same reasoning
applies to the complemented words. The missing fraction in the direct
array is `O(W/D+W/N)` by counting the band gaps, sides and cuts.
This gives both local limits.

**Exclusion of percolation.** We work in the direct model, or in the
dual or matching representation of its complement as in Section 10.2.
Write `τ` for the relevant pure background rate at the fixed occupation
of the model being tested. The four signed coordinate directions have
the same rate. Suppose `k/log N → a` and `aτ>1`. In the special slab
fill the second cuts on all unselected bands, so that each band has
one gap per period of width `W` or `k`. Use each interval between gaps,
with the full height of its band, as a separate island. Group all
ordinary pieces of each eroded hexagon into one island, even if they
are disconnected. Treat the marker separately. We may wire each of
these groups for an upper bound on connectivity.

The coordinate maximum distance between different groups is at least
`k−O(1)`. Within the special slab this follows from the cuts and
band spacing. At both edges of the slab there is a gap of width `W`
to the ordinary bands. Distinct eroded cells have `d`-distance at
least `6W`, and the marker has distance at least `3W−1` from every
eroded cell. Use `d≤3‖·‖∞`. All groups have diameter `O(N)` and
`O(N(1+N/D))` boundary sites, by slicing the hexagons into `O(1+N/D)`
bands. The `O(1+N/D)` groups per period contribute only powers of
`log N` to the row sum in Section 4. In detail, for boundedly many
nearby periods the sum is at most

```
C₁ N (1+N/D)² exp(−(τ−ε) k).
```

Farther periods have an exponentially small total by radial decay.
The row sum tends to zero for small enough `ε`, also for `a=∞`.
The BK argument applies since the wired groups are finite and their
bounded interface enlargements are disjoint for large `N`.

**Percolation.** Suppose `aτ<1`. The selected horizontal band has
height `D−W` and just one gap of width `k` per period. We first show
that it carries a crossing over many periods. Put

```
R ≍ (log N)¹⁰,       B_N = ⌈exp((log N)⁹)⌉,
```

using a dyadic scale as in Section 5 for `R`. Between gaps require
longitudinal crossings in the middle third of the band, joined to
transverse crossings at depths `[2R,3R]` from both ends spanning its
middle three quarters. Extend the longitudinal crossings through both
end rectangles. Across each gap use the disjoint trials of Section 5
on its middle half, with `Ω(D/R)` trials. The local terminal crossings
meet the transverse ones. For bounded `k` use fixed paths between the
terminals; one may also introduce a fictitious interface when `k=0`.
Thus, with constants depending on the fixed occupation, the failure
probability per period is bounded by

```
C₂ N² exp(−c₂ R) + exp(−c₃ (D/R) exp(−(τ+ε) k)).
```

The inner exponent of the second term has magnitude `N^{1−a(τ+ε)+o(1)}`.
Choose `ε` so this power stays positive. A union bound over `3B_N+O(1)`
periods still gives failure probability tending to zero. The resulting
connected path crosses the entire horizontal interval inside its band.

We need a vertical connection between two consecutive copies of that
band only once per long block. In each period take a column of width
`W` centred at `x=N/8` up to rounding. From the bottom of the selected
band to the top of its next copy, this column avoids both vertical
cuts and the marker. It leaves the cell at zero through `x+2y=N`
and enters the cell centred at `(0,N)`: substituting `x=N/8`
gives `y=7N/16`, strictly inside the common side. In fact, for
`|x−N/8|≤W+O(1)` and `0≤y≤N+L`, all the inequalities other than
the shared side have slack at least `N/4` in the relevant cell, for
large `N`. To see this, use `y` up to `(N−x)/2` and `y−N` thereafter:
the largest possible `|x−y|` or `|2x+y|` in the respective coordinates
is `11N/16+O(W+L)`. Thus the side erosion removes only a single
interval of height `O(W)` across the entire column. The column crosses
`O(1+N/D)` band gaps, and the eroded region at the common side costs
only `O(W)` more in height. Consequently, outside `O(1+N/D)` intervals
of height `O(W)`, the whole column with a fixed margin lies in pure
supercritical material. This description includes the two changes
to the special slab; the singleton trimming cannot affect the column
away from the cell sides.

Enlarge the exceptional intervals by `2W` on each side and merge
overlaps. Force all random variables open there across the column
with a fixed lateral margin. Include the two end sections of height
`O(W)` as well. In each intervening pure rectangle require a vertical
crossing of the middle half of the column, extending distance `W` into
both forced sections. The extensions lie in the pure margins of the
sections. The open sections connect these crossings by planarity and
bounded face diameter, including in the dual and the planar matching
representation. The pure crossings together have probability at least
`1−O((1+N/D)N² exp(−c₄ W))`. By FKG the entire vertical event thus has
probability at least

```
½ exp(−C₃ (1+N/D) W²) ≥ exp(−C₄ (log N)⁸).
```

Choose the end sections to extend a fixed distance below the lower
band and above the upper one. This costs `O(W)` further variables.
The resulting crossing traverses both selected bands, hence meets
their horizontal paths.
Different period columns give independent vertical trials. In `B_N`
consecutive periods their joint failure probability tends to zero.

Index blocks by `(i,j)∈ℤ²`, of length `B_N` periods and height one
period. Require a horizontal crossing on row `j` across blocks
`i−1,i,i+1`, and vertical links in block `i` to rows `j−1` and `j+1`.
Use the links to join neighbouring horizontal crossings: for two good
blocks on the same row, the link in the first traverses both paths
inside their common horizontal interval. For vertical neighbours it
joins the two rows directly. All trials are tested without conditioning
on the horizontal events. The good-block events have bounded dependence
range in block indices: all their random variables lie in the three
horizontal blocks and rows `j−1` to `j+1`, with at most one extra
block on each side for the end margins. Hence sets separated by more
than five in the maximum norm are independent. The two vertical
directions need not be independent; a union bound with the horizontal
failure probability gives good-block probability tending to one. The domination
argument of Section 5 proves percolation.

This proves the same sequential limits for every `a∈[0,∞]`. The
finite-net and compactness arguments in Sections 10.1–10.2 now give
the full interval of limiting thresholds and the first-crossing
conclusion at the stated radius. ∎

### 10.4. Error of a threshold estimate from local statistics

Fix the bond or site model. Let `𝒢_N` consist of the mosaics in Section 1
with arbitrary periodic choices of colour-zero sites and full translation
lattice generated by `NA,NB`. Let `D_N(G)` record the oriented rooted-ball
histograms through the radius `r_N` of Theorem 4. Allow a rule to use `N`,
the two period vectors and all of `D_N`, with optional independent
randomness. Its best possible worst-case expected absolute error satisfies

```
lim_{N→∞} inf_f sup_{G∈𝒢_N} E |f(D_N(G)) − p_c(G)| = (p_c(H) − p_c(T))/2.
```

Indeed, the midpoint of the two pure thresholds attains the upper bound
by graph inclusion. Members `0` and `W` of Theorem 4 give the same data,
so the rule has the same output distribution for both. The sum of their
expected errors is at least the difference of their thresholds in absolute
value, which tends to `p_c(H)−p_c(T)`. This proves the lower bound. The
same argument works if the rule is also given the histograms of the
complemented array, by Section 10.2. ∎

### 10.5. Detecting the selected band

**Proposition.** Within the family of Theorem 4 the oriented graph-ball
histogram at radius `C=⌊N/2⌋` determines `k`. This also holds for the
complemented family. Consequently the largest radius of identical
histograms divided by `N` tends to `1/2` for this construction. For
the corresponding extremal questions see Sections 10.8–10.15.

**Proof.** Count ordered pairs of missing sites displaced by `CA`, per
period. This statistic is available even when roots carry no colour
labels. In the ambient lattice prescribe the word of `2C` steps

```
e₁ (e₁ e₂)^(C−1) e₂.
```

Its displacement is `CA`. With its midpoint at the root, count balls
containing all the specified interior positions and neither endpoint.
Each endpoint would be visible if present: its neighbour on the word
is reached in `C−1` steps, and every edge between present sites is
retained. Conversely, starting at a missing site, the internal colours
alternate between the two never-deleted colours. Every missing pair
therefore contributes exactly once, including pairs across period seams.

Let `S` be the missing colour-zero set before restoration, and write
`P(S)` for this count. Only the `D−W` rows of band `k` change. On each,
the missing intervals before restoration are `[0,W)` and `[C,C+k)`
modulo `N`. The displacement `C` takes `k` points of the first interval
to the second. In the reverse direction it takes `k` points for even
`N` and `max(0,k−1)` for odd `N`, since `2C=N−1` in the latter case.
There are no pairs within either interval. Thus the count for member
`k` is

```
P(S) − (D−W) [2k − 𝟙{N odd and k>0}].
```

This is strictly decreasing in `k`. Complementing a missing set `U`
changes its count to `N²−2|U|+P(U)`, and `|U|` is constant over the
family. The radius assertion now follows from Theorem 4. ∎

### 10.6. Larger graph balls in the family converging locally to H

**Theorem 5.** Along an explicit sequence of integers `N → ∞` there
are families `P_N(k)` and their complements `Q_N(k)`, `0≤k≤W`, with
the full periods `NA,NB` and the uniform threshold limits of Section
10.2. Here and below we also use the family names for their thresholds.
The direct family converges locally to `T`, the complement to `H`.
Within each family the oriented rooted **graph** balls have identical
multiplicities through the following radii:

```
direct:       N/2 − o(N),        complement:  2N/3 − o(N).
```

At radius `2N/3` the complemented histogram determines `k`. Thus its
largest common radius divided by `N` tends to `2/3`. In particular, on
this sequence a single histogram at radius `2N/3−o(N)` suffices to
realize every limiting threshold in `[t,h]`, for either model. The
minimax error in Section 10.4 at that radius tends to `(h−t)/2` when
the observation is the histogram of the given graph. If both histograms
are supplied, our claim here uses the smaller of their two radii for
the direct graph. The choice of model fixes `t,h,F,G` throughout.

**Construction.** Let `d` run through large positive integers and put

```
m = 3⌈(log d)⁴⌉,    D = 3d,       N = mD,       C = N/3,
W = ⌈(log N)²⌉,      b = ⌊d/2⌋,   L = (W+1)D.
```

Thus `log d/log N → 1`, `L=o(N)` and `m=O((log N)⁴)`. Define the
retained colour-zero sites in the direct array. For `i,j∈ℤ`, write
`x=id+u`, `y=id+jD+v`, `0≤u<d`. Use the following two rectangles
at step `i` of lane `j`:

```
W ≤ u < d,       0 ≤ v < 3d−W,         plateau,
0 ≤ u < W,       0 ≤ v < 2d−W,         join.
```

The join occupies the overlap in height of consecutive plateaux of
the same lane. It starts one gap of width `W` away from the plateau
immediately below it on the right and ends one such gap before the
plateau above it on the left. Other lanes stay separated too.
At steps `i≡0 mod 3m` cut out `b≤u<b+W` across the plateau, except
on lane `j≡k mod m`. At steps `i≡m mod 3m` cut out
`b≤u<b+min(j mod m,W)`, taking residues in `[0,m)`. Delete all
remaining colour-zero sites. A lane repeats under translation by
`(N,N)` and the list of lanes repeats under `(0,N)`.

Every period is integral by the hexagon centres. The numbers of
retained centres per vertical column over one period are `m(3d−W)`
on ordinary plateau columns and `m(2d−W)` on joins. The first cut
leaves `3d−W` centres on every column. At the second cut, offset
`u−b=t∈[0,W)` leaves `(t+1)(3d−W)` centres. Thus the only run of
`W` consecutive columns with count `3d−W` marks the first cut.
This forces the horizontal component of a period to be divisible
by `N`. The one surviving interval there forces the same for the
vertical component. Complementation preserves the period lattice.
The fraction of missing centres in the direct graph is `O(W/d)`,
which proves the two local limits.

**What a graph ball can see.** Initially give both cuts width `W`
in every lane. This reference pattern has the extra period `(0,D)`.
There are two sets of possible changes: the first cut in lanes
`0,…,W` and the second cut in the same lanes, with all their period
translates. Call them `U,V`, respectively, including the full width
even when some sites do not change. Modulo the periods,

```
U ⊆ [b,b+W) × [0,L),       V = U+(C,C).
```

For the direct graph take as an upper graph the reference with both
cuts filled on *all* lanes. For the complement take the complement
of the initial reference. Both upper graphs have the extra period.
Every array under consideration, including the one with the changes
on `V` alone, is an induced subgraph of the corresponding upper graph.

In either upper graph suppose the distance from `U` to `V` is greater
than `2r`. Count ambient roots modulo the full periods, giving an absent
root a separate symbol. A root within distance `r` of `U` in the upper
graph cannot see `V` by any path of length at most `r`. On all other
roots the change on `U` has no effect. Consequently the change in
the histogram from modifying one lane at the first cut is exactly
the change it would make in the reference without the changes on `V`.
Those changes of histogram are identical by translation through
`(0,D)`. Discard the absent-root symbol. This argument uses graph
distances in a common upper graph, so it includes changes in which
vertices are accessible within the radius.

The triangular norm of every representative of `(C,C) mod Nℤ²` is
at least `N`: after division by `C` the two coordinates are `1 mod 3`,
and the three forms in Section 10.3 are multiples of three, not all
zero. Perturbing the coordinates by at most `W,L` costs at most
`3(W+L)`. This proves the direct assertion with, for example,
`r=⌊N/2−2(W+L)⌋`.

For the complemented upper graph set

```
H₀(x,y) = 2 max(|x|, |y|, |x+y|).
```

Every two consecutive steps in the honeycomb have `H₀` displacement
at most two, by listing the six nonzero possibilities
`±(1,0), ±(0,1), ±(1,−1)`. A honeycomb path of length `s` therefore
has `H₀` displacement at most `s+1`. In the complemented upper graph
all additional vertices lie in the strips

```
x ∈ [id,id+W) or [id+b,id+b+W),     or     y ∈ [id−W,id),
                                                       i ∈ ℤ.
```

For a subpath with endpoints in one vertical strip its `H₀`
displacement is at most its length plus `2W`: the triangular distance
bounds `|x+2y|`, and `|x|≤W` for the displacement. Interchanging
coordinates treats a horizontal strip. Break a path of length at most
`2N` into pieces of at most `⌊d/3⌋` edges. Each piece can visit at most
one strip of each orientation since a step changes a coordinate by
at most `2/3`. Starting at its first extra vertex, take the subpath
through the last extra vertex of the same strip. Repeat on the suffix
if needed. There are at most two such subpaths, at most three honeycomb
pieces and at most four connecting edges. Each connecting edge costs
at most `4/3` in `H₀`. Hence every such path has length at least its
`H₀` displacement minus

```
E = (1+8N/d)(4W+5) = o(N).
```

At `(C,C)` the minimum of `H₀` over all period translates is `4C`.
Indeed a nonzero period shift gives some coordinate of absolute value
at least `2C`, and the unshifted sum is `2C`. Thus the distance
between `U` and `V` is at least `4C−2(W+L)−E`, also when the shortest
path is longer than `2N`. We may take `r=2C−2(W+L)−E` for the
complement. Here the upper graph is essential: the ordinary triangular
distance between `(0,0)` and `(C,C)` is only `N`.

**Thresholds.** Work in the direct graph or in the dual or planar
matching representation of the complement as in Section 10.2. Fix
the occupation between the two relevant pure thresholds. Write `τ`
for the corresponding background rate, and take `k/log N → a`.
If `aτ>1`, fill the second cut on all unselected lanes in the direct
pattern. Section 10.2 gives the direction of comparison in both
models. In each lane wire every piece between two successive remaining
cuts as a single island. Each has diameter `O(N)` and `O(md)=O(N)`
boundary sites. Distinct pieces are separated in coordinate maximum
norm by at least `k−O(1)`. To check separation across a join, the
left and right plateaux are already `W` apart in the horizontal
coordinate. The join is contained in both height intervals for its
own lane, so it is at least `W` from either adjacent lane on either
side. The cuts lie in the middle of plateaux. Nonconsecutive steps
are separated horizontally by at least `d`. There are `O(m)` pieces
per period. As in Section 4 the row sum is at most
`O(mN exp(−(τ−ε)k))+O(exp(−cN))`, which tends to zero.

If `aτ<1`, use the selected lane. It has a single gap of width `k`
per diagonal period. We detail how to apply the long-block argument
of Section 10.3 to the turns. Write `R≍(log N)¹⁰` and
`B_N=⌈exp((log N)⁹)⌉`. At each step use a longitudinal crossing in
the strip `5d/4≤v≤7d/4` between its ends, split at the gap if present.
At a join use a crossing in the direction of increasing `x` across
`−d/5≤u≤d/5` and `3d/4≤v≤5d/4`. In the left and right plateaux join it
to their longitudinal crossings by vertical crossings in
`−d/5≤u≤−d/10` and `d/10≤u≤d/5`, respectively. Use heights
`d/8≤v≤15d/8` in the coordinates of the join. These include the left
longitudinal strip at `d/4≤v≤3d/4` and the right one at
`5d/4≤v≤7d/4`. Extend longitudinal crossings through these rectangles.
All rectangles have a fixed lattice margin available; the extra
failure probability per step is `O(N² exp(−cd))`.

At a gap join the two longitudinal crossings to transverse crossings
at depths `[2R,3R]` spanning `d/2≤v≤5d/2`. Use the local trials of
Section 5 along `d≤v≤2d`, with fixed paths for bounded gaps. The failure
bound of Section 10.3 now has `d` in place of `D` and an additional
`O(mN² exp(−cd))` per period. It still tends to zero after summing
over `3B_N+O(1)` periods. Within each period take a vertical column
of width `W` near `x=d/4`, away from cuts and joins. Between the
selected plateau and its translate by `(0,N)` it crosses only `m`
horizontal gaps of width `W`. The forced sections and pure crossings
of Section 10.3 therefore give a vertical link with probability at
least `exp(−C₁mW²)`. Extend the link through both end plateaux.
Independent trials over `B_N` columns succeed with probability tending
to one. In block coordinates use the vectors `B_N(N,N)` and `(0,N)`.
The lane stays within `O(d)` of its diagonal line; each vertical link
traverses the longitudinal crossings in both end plateaux. Thus
neighbouring good blocks connect and the dependence range stays
bounded, as in Section 10.3. This proves percolation.

Compactness now gives the uniform limits, including the first crossing,
and the two endpoint choices give the minimax claim by Section 10.4.
In particular the complement alone runs from `h` to `t` in the limit.

**Detection.** Count ordered pairs of missing centres at displacement
`(C,C)`, which is `3C e₂`. Use the following word in the argument
of Section 10.5:

```
e₂ (e₂ e₁)^(C−1) (e₂ (e₂−e₁))^C e₁.
```

It has length `4C` and all its internal colours are nonzero when the
first site is missing. Its midpoint therefore detects the pair from
an uncoloured oriented graph ball of radius `2C`. Before the first-cut
restoration, the displacement takes the first cut of lane `k` onto the
second one in that lane. It hits exactly `k(3d−W)` missing sites. The
opposite shift lands on an intact plateau at step `2m` modulo `3m`.
There are no pairs internal to the restoration. The direct count
therefore drops by `k(3d−W)` from a common baseline, and the complement
has the same drop because the number of retained centres is constant.
This proves the stated upper radius for this family. ∎

The radius `2N/3` is one third of the shortest translation measured
in the ambient triangular graph.

### 10.7. Winding lanes for every sufficiently large period

**Theorem 6.** For every sufficiently large integer `N` there is a
family of direct arrays and their complements, indexed by `0≤k≤W`,
`W=⌈(log N)²⌉`, with full translation lattice `Nℤ²` in the `A,B`
coordinates. Their respective local limits are `T` and `H`. Write
`R_N^P,R_N^Q` for the largest radii through which all members of the
respective family have the same oriented rooted graph-ball counts.
Then

```
R_N^P/N → 1/2,                 R_N^Q/N → 2/3.
```

For each of the bond and site models the uniform approximation of
Section 10.2 holds with the same functions `F,G`, including the
first-crossing conclusion. Consequently at the larger common radius
the complemented arrays alone realize the entire interval of limiting
thresholds, with limiting minimax error `(h−t)/2`. The same error
holds for the joint observation of both arrays at their smaller
common radius. These assertions allow the rule to know `N` and the
full translation lattice.

**Construction.** A lane advances by one level relative to the period
cell on each diagonal turn. A bridge connects consecutive levels.
An extra cut blocks the route around the other side of the winding
lane. This permits an arbitrary remainder in the division of `N` by
the number of levels. Put

```
m = ⌈(log N)³⌉,    N = md + r₀,    0 ≤ r₀ < m,    D = N/m,
σ = 1 + 1/m,       C = ⌊N/3⌋,     b = ⌊m/2⌋−r₀,   H₁ = ⌈D/8⌉.
```

Only `D,σ` need be nonintegral. In particular `W=o(m)`, `m²=o(D)`
and `WD=o(N)`. Use half-open intervals for the integer centres. For
every integer `x,j` write

```
x+jN = im + u,       0 ≤ u < m,
fⱼ(x) = (m+1)i − jN,       gⱼ(x) = fⱼ(x) − W − (m+1)𝟙{u<W}.
```

Delete the centres in all gaps `[gⱼ(x),fⱼ(x))` in column `x`.
Lane `j` is `[fⱼ(x),gⱼ₊₁(x))`. Both endpoints of gap `j` are
`σx+jD+O(m)` uniformly, since `fⱼ(x)=σx+jD−σu`. At a rise the
extra `m+1` missing sites keep the lanes apart. Indeed
`gⱼ(x) ≤ fⱼ(x′)−W` for `|x−x′|<W`: if `x′` lies before the most
recent rise, then `u<W` and only one rise can intervene.

Call this background `S` (the set of missing centres). Its translations
by `(N,0)`, `(0,N)` and `v=(−r₀,d−r₀)` send index `j` to `j−m−1`,
`j+m` and `j+1`, respectively, by the division formula. In particular
`(N,N)` sends `j` to `j−1`. The following sets include all translates
by `Nℤ²`. Write `bⱼ=b−jr₀`.

* `Uₖ` consists of gap `k+1` on `[bₖ−H₁,bₖ+H₁)`. Restore it to
  join lanes `k` and `k+1`. Thus `Uₖ=U₀+kv`.
* For `0≤j≤W+1`, delete lane `j` across the columns
  `[C+bⱼ,C+bⱼ+min(j,W))`. The union of these cuts is `V`. The last
  cut, of width `W`, is required even when the selected width is `W`.

The direct missing set is `(S ∪ V) ∖ Uₖ`. For the complement take
its set complement on the centre lattice. The missing fraction for
the direct family is `O(m²/N+W/N)`, by bounding the height of every
gap by `W+m+1` and summing the areas of the cuts. This proves both
local limits, uniformly in `k`.

Every period is integral, by the hexagon centres. The columns with
a run of more than `D/2` consecutive missing centres in the direct
array are precisely those meeting cuts. This nonempty set modulo `N`
lies in an interval of length `O(Wm)=o(N)`. A nonzero cyclic shift
preserving it would put a whole coset of a subgroup of order at least
two in that interval, which is impossible. In column `bₖ` exactly
one retained run has length greater than `3D/2`: its length is
`2D+O(m)` and the others have length `D+O(m)`. Its initial point
fixes the vertical period. The complement has the same periods.

**Common counts.** Write `U=⋃ₖ Uₖ`. Modulo the periods these sets lie
within coordinate distance `O(WD)` of `(0,0)` for `U` and of `(C,C)`
for `V`. Use `T` as a common upper graph in the direct problem. In
the complementary problem take `H` with the centres of `S∪V` added.
In either problem, if the distance from `U` to `V` in the upper
graph exceeds `2r`, then the histogram at radius `r` has zero mixed
difference under the two modifications. Indeed at each ambient root
at least one of the changes is invisible in all four arrays, counting
missing roots as in Section 10.6. With `V` omitted, the arrays with
different `Uₖ` are translates by multiples of `v`. This proves the
common count. Only the background needs the extra period `v`.

The triangular distance of `(C,C)` from `Nℤ²` is `N+O(1)`, by
Section 10.6 applied first to the real point `(N/3,N/3)`. For the
complementary upper graph we claim that every path of length `s≤2N`
has `H₀` displacement at most `s+O(NW/m)`. Divide it into pieces of
at most `⌊m/4⌋` edges. Each meets at most one gap index `j`, by
the estimate `y−σx=jD+O(m)` at gap sites. The extra centres there
lie in horizontal strips of width `W` with spacing `m+1` and vertical
strips of width `W` with spacing `m`. The piece meets at most one
of each. All cut columns in any one period lie in an interval of
width `O(Wm)`, but their individual left ends can be close. Treat
these cuts by **lane**: the piece can meet at most two lane indices
since each lane has width `D+O(m)` and its boundaries vary by `O(m)`
on the piece. For a fixed lane and a fixed horizontal period there
is at most one cut, of width at most `W`. Thus at most four strips
suffice on the piece. Take the subpath from its first extra centre
to its last extra centre in the same strip and repeat on the suffix.
Each such subpath costs at most `2W` in excess displacement by
Section 10.6, and the remaining honeycomb portions and connecting
edges cost `O(1)` in total per piece. This proves the claim.

The minimum `H₀` displacement for `(C,C)` modulo periods is `4C`,
since `N−C≥2C`. We obtain distances of at least `N−O(WD)` and
`4C−O(WD)` respectively, using `NW/m=WD`. Paths longer than `2N`
already satisfy these bounds. Taking integer radii strictly below
half the proved distances gives the required lower estimates for
`R_N^P,R_N^Q`.

**Exclusion of percolation.** As in Section 10.2 work on the direct
array, or on the dual or planar matching representation of its
complement. Fix the occupation strictly between the relevant pure
thresholds, and suppose `k/log N → a` and `aτ>1`. Fill all cuts
except `k` and `W+1` in the direct pattern. This is a valid comparison
in all three representations. We describe the components that may
be wired together, on the plane before taking any quotient.

In horizontal period `l`, near `x=lN+bₖ`, the bridge joins lane
`j` to `j+1` exactly when `j+l ≡ k (mod m)`. Near `x=lN+C+bᵢ`
the cut of type `i` interrupts lane `j` exactly when `j+l ≡ i
(mod m)`. Along a fixed lane `j` the bridge to the lower lane
therefore occurs in phase `j+l=k+1`, and the bridge to the upper
lane in phase `k` (residues modulo `m`). In their cyclic order we see

```
bridge to upper, cut k, bridge to lower, cut W+1, bridge to upper.
```

When `k=W` the lower bridge and the last cut are in the same period,
in the displayed order. Every segment between cuts thus meets exactly
one bridge. Pair the segments joined by a bridge and include the bridge
in the pair. Each group is finite, of diameter `O(mN)` and boundary
size `O(mN)` since a staircase makes jumps of size `m+1` once per
`m` columns. The last cut prevents the two bridges on opposite ends
of the long remaining segment from reconnecting the array.

Distinct groups have coordinate maximum distance at least `k−O(1)`.
For points on one lane use the intervening cut. For different lanes
use `gⱼ(x) ≤ fⱼ(x′)−W` above. At a bridge the two adjacent segments
are in the same group throughout its `W`-neighbourhood in `x`, and
all other lanes remain at distance at least `D−O(m)`. Different
bridge copies are far apart. Bounded interface margins only change
the constant. Each period contains `O(m)` segment starts, so all
groups within distance `O(mN)` contribute at most
`O(m⁴ N exp(−(τ−ε)k))` to a row sum: there are `O(m²)` nearby
periods and `O(mN)` possible departures from a fixed group.
The remaining tail is exponentially small by radial decay, taking
the nearby region large enough to include the diameters. The row
sum tends to zero for small `ε>0`, including `a=∞`. Section 4 applies.

**Percolation.** Suppose `aτ<1`. Travel from the bridge in period
`l` to the next one on lane `j=k−l`, and translate this route by
`(0,N)` to obtain the other rows. The next bridge joins `j−1` to
`j`, so the route repeats under `(N,N)`. Its only cut in that
period has width `k`. In coordinates `x,z=y−σx−jD`, use the strip
`2D/5≤z≤3D/5` for longitudinal crossings, splitting at the cut.
These parallelograms have angles bounded away from zero and width
comparable to `D`. Except at the cut they have a pure margin of
order `D`. At each bridge, with centre abscissa `x₀`, use a vertical
crossing of

```
|x−x₀|≤D/32,    |y−σx₀−(j+1)D|≤4D/5
```

where `j` denotes the lower lane there. This rectangle lies in the
joined region with margin of order `D` and traverses both longitudinal
strips. Extend the longitudinal crossings past its two sides. At the
cut use vertical crossings at depths `[2R,3R]` on both sides,
spanning the middle three quarters in height, and disjoint trials on
the middle third as in Section 10.3. The lateral drift over `O(R+k)`
columns is `o(D)`; hence these rectangles and trials have the required
fixed margins. Bounded `k`, including zero, uses the same fixed-path
convention. At `R≍(log N)¹⁰` the failure bound per period is

```
O(N² exp(−cR)) + exp(−c′ (D/R) exp(−(τ+ε) k)).
```

It tends to zero even after summing over `3B_N+O(1)` periods with
`B_N=⌈exp((log N)⁹)⌉`, since `log D/log N → 1`.

For a vertical link take a column of width `W` at `x=lN+N/8`.
It avoids the bridges and cuts. Each gap met is confined on this
column, including a fixed margin, to a height interval of size `O(m)`.
There are `O(m)` such intervals between consecutive copies of the
route. Force these sections with margins and require pure vertical
crossings between them as in Section 10.3. The number of forced
variables is `O(m²W)=O((log N)⁸)`. The probability of a link
traversing both longitudinal strips is at least `exp(−c″(log N)⁸)`.
Columns in distinct periods give independent trials. The route lies
in `|y−x−kD|=O(D)` before vertical translations, by `j=k−l`.
Consequently the good-block events in the basis `B_N(N,N),(0,N)`
use a bounded number of neighbouring blocks, with a vertical link
in the shared interval intersecting both longitudinal crossings.
The domination argument of Section 10.3 proves percolation.

The two strict cases give the sequential limits for every
`a∈[0,∞]`. Compactness, the mesh `1/log N` and the two extreme choices
of `k` give the uniform, first-crossing and minimax statements as in
Sections 10.2 and 10.4.

**Upper estimates for the common radii.** Count ordered missing pairs
separated by `Δ=(C,C)` with the word of Section 10.6. The effect of
restoring `Uₖ` in the absence of `V` is independent of `k` by translation.
In the mixed difference, only a pair from `Uₖ` to `V` can occur: the
reverse order is excluded by the horizontal separation modulo `N`.
Adding `Δ` changes `y−σx` by `−C/m=−D/3+O(1/m)`. Thus a point on gap
`k+1` lands strictly inside lane `k`, at relative height `2D/3+O(m)`.
Only cut `k` contributes. Its `k` columns start at `C+bₖ`, and in
each preimage column `x=bₖ+t`, `0≤t<k`, the gap has height `W`:
`(x+(k+1)N) mod m = ⌊m/2⌋+t`, away from the rise. Hence the count
drops by `kW` from its value at zero. Complementing preserves that
drop by the constant number of missing centres. This detects `k`
at radius `2C` in the complement.

For the direct array write `J=⌈D⌉`. Use the word of Section 10.6
with `C` replaced by `J`, then `3(C−2J)` steps `e₂`, then another
copy of the word for `J`. Its length is `3C+2J`. Use the same test
of missing endpoints and a present interior from a midpoint root.
If the first endpoint is missing, the only interior positions of
colour zero have displacements `(i,i)` for `J≤i≤C−J`. The positions
whose status can depend on both modifications must include a point
of `Uₖ` and a point of `V`. Their horizontal separation along the
word is at least `C−H₁−O(Wm)>C−J`. Thus only its two endpoints
can give a mixed difference. For each of the `kW` pairs just counted,
all the intermediate centres are retained: at offset `i` their
distance below the line `y=σx+(k+1)D` has increased by `i/m`,
with `J/m>2(m+1)+W` eventually. They lie above the lower boundary
by at least `2D/3−O(m)`, and their columns avoid the cuts. Thus each
pair contributes exactly `−1` to the mixed difference, just as for
the longer word. The statistic detects `k` at radius
`⌈(3C+2J)/2⌉=N/2+o(N)`. Both detection arguments concern the
constructed families. ∎

### 10.8. Three modifications in two orders

**Theorem 7.** Fix integers `0≤a_N,b_N≤W` for each sufficiently
large `N`, with `W=⌈(log N)²⌉`. There are two direct mosaics and
their two complements in `𝒢_N` with the following properties.

* The direct pair has identical oriented rooted graph-ball counts
  through radius `3N/5−o(N)`, and local limit `T`. The complemented
  pair has identical counts through `4N/5−o(N)`, and local limit `H`.
  The radii can be chosen independently of `a_N,b_N`.
* For each of the bond and site models the two direct thresholds are
  `F(a_N/log N)+o(1), F(b_N/log N)+o(1)` in that order. For the
  complements replace `F` by `G`. The errors are uniform in the two
  integers.

Thus for either model one can prescribe **any pair** of limits in
`[t,h]`. The histogram may depend on the pair. In particular the
limiting minimax error in Section 10.4 is `(h−t)/2` at the larger
radius for one histogram and at the smaller radius for joint observation
of the direct and complemented histograms. Use `a_N=0,b_N=W` for
both models simultaneously.

**Construction.** Use the background of Section 10.7 with the same
`m,d,r₀,D,W,H₁,σ,v`. In addition to `v`, the vector `w=(m,m+1)`
preserves the background, keeping the lane index unchanged. Write
`a=a_N`, `b=b_N` just in this section. Define one operation at the
origin:

* restore gap 1 in `−H₁≤x<H₁`, joining lanes 0 and 1;
* delete lane `j` in `0≤x<k` for the four `(j,k)` in
  `(-3,W), (4,W), (-7,b), (8,a)`.

All copies include their period translates. Set

```
L = ⌊N/(5m)⌋,      X = Lw + 3v,       Y = Lw + 7v.
```

Use the operation at `0,X,X+Y` for the first mosaic and at `0,Y,X+Y`
for the second. The modifications are disjoint. Their supports have
coordinate diameter `O(D)` and lie within `O(D)` of
`0,(N/5,N/5),(2N/5,2N/5)` respectively. The background estimate on
the missing fraction still applies. Columns with a missing run longer
than `D/2` are precisely the three groups of `W` cut columns. They
lie in an arc of length `2N/5+O(m+W)<N/2`, so any period has first
coordinate divisible by `N`. At the origin the unique retained run
longer than `3D/2` is the joined pair of lanes. As in Section 10.7
this gives the full period lattice for both mosaics and their complements.

**Identical counts.** For either mosaic and either choice of
complementation, take a common upper graph for its eight subsets
of operations. Use `T` in the direct case. For the complement add
all possible cut sites to the complement of the background. The
path estimate of Section 10.7 applies: locally the additional cuts
lie in at most one vertical strip of width `W` on any piece of at
most `⌊m/4⌋` steps. In particular on paths of length at most `2N`
the excess of `H₀` displacement over length is `O(NW/m)`.

For clarity consider the three ideal positions in the real torus.
In the norm `K=H₀/2` their least enclosing radius is `2N/5`. Indeed
if it were smaller, lifts into a common ball would give consecutive
coordinate differences of absolute value less than `4N/5`. Both
successive displacements must then be `(N/5,N/5)`. The endpoint
displacement has coordinate sum `4N/5`, a contradiction. The middle
point attains the radius. In the triangular norm `d` the corresponding
radius is `3N/5`: every other representative of `(N/5,N/5)` has
`d≥7N/5`, by the three forms defining `d`. Hence both consecutive
displacements would again be fixed in a ball of smaller radius, with
endpoints at `d`-distance `6N/5`.

Take paths from a common root to the three supports and lift all
three from the same root. Perturbing the ends to the ideal positions
costs `O(D)` in either norm. The preceding estimates show that no
root sees all three operations in the upper graph through radii
`3N/5−O(D)` and `4N/5−O(D+NW/m)` respectively, with the implied
constants chosen sufficiently large and the radii rounded down.

For each possible rooted ball, count its occurrences over ambient
roots, with the absent-root convention. The alternating sum of this
count over all eight subsets is zero: at each root at least one
change has no effect, regardless of the others. The count with all
three operations therefore depends only on the counts for the empty
set, the three singletons and the three pairs, summed at each order.
Singleton counts agree by translation. The three pair displacements,
in order of increasing horizontal position, form the same multiset
`{X,Y,X+Y}` in both arrays. The translating vectors are background
periods and the operations are identical, so the sums for pairs also
agree. This proves equality for actual graph balls, without assigning
colours to the roots.

**Which cut controls a turn?** On the period torus the lanes before
the operations form a single winding strip. Its longitudinal coordinate
on lane `j` is

```
z = x+jN  mod mN.
```

The two period translations change this by multiples of `mN`.
Conversely, a horizontal turn takes phase `j` to `j+1` relative to
the period cell, so the strip makes `m` turns before closing. An
operation with horizontal position `xᵢ` and phase `pᵢ` joins small
intervals around `zᵢ=xᵢ+pᵢN` and `zᵢ+N`. It makes cuts starting at
`zᵢ+jN` for the four indicated offsets `j`. The three forward arcs
`[zᵢ,zᵢ+N]` are disjoint with margins of order `N`. No cut meets
their endpoint intervals. The following table lists all widths
inside the respective arcs, including a zero for an empty cut:

| Phases in horizontal order | First arc | Middle arc | Last arc |
|---|---|---|---|
| `0,3,10` | `W` | `W,b` | `a` |
| `0,7,10` | `b` | `W,a` | `W` |

Indeed, a later operation contributes to an arc of phase `p` if its
shifted lane is `p`; an earlier one contributes if its shifted lane
is `p+1`. For large `m` there are no additional congruences. The
first operation's cut at offset `−3` lies outside all three arcs.

Let `k=a` in the first array and `k=b` in the second. Work in the
direct model, or the dual or planar matching representation of the
complement. Fix the occupation in the relevant open interval, and
suppose `k/log N → c`. For `cτ>1` leave just one cut of width at least
`k` inside each arc and the exterior width-`W` cut. Fill the rest
in the direct pattern as in Section 10.2. The four segments of the
circle between cuts, joined by the three bridges, form a tree: each
bridge joins the two segments on opposite sides of its own cut, and
no bridge bypasses the exterior cut. An entire bridge interval on
each bank belongs to the same segment. Each straightened segment
lifts to finite pieces of horizontal length at most `mN`. A lifted
bridge joins one such piece on each bank, since neither bank crosses
a cut on that interval. The tree therefore lifts to disjoint finite
groups of diameter and boundary size `O(mN)`; a walk returning over
an edge returns to the same lifted piece. This argument also covers
the seams of the period cell.

The gap inequality of Section 10.7 separates distinct groups by at
least `k−O(1)` in coordinate maximum distance, including near bridges.
Indeed every pair of adjacent lanes joined at a bridge belongs to
one group on the whole bridge interval and its `W`-margin. Other
lanes are `D−O(m)` away there. The same boundary count and BK
estimate as in Section 10.7 exclude percolation.

For `cτ<1` use the arc with just the cut of width `k` and its own
bridge. Starting in the lower lane, advance `N` columns to the
upper bank of the next copy of this bridge and cross back to the
lower bank there. This path repeats by `(N,N)`. On this lane pair
the other operations do not interrupt the route: their bridges are
several lane widths away, and all cuts on the route are listed in
the table. Use the longitudinal strips and bridge rectangles of
Section 10.7. At the cut there is room of order `D` on each side
in the transverse direction, and the distance along the lane from
the bridge is of order `N`. A vertical linking column at `x=N/8`
modulo `N` avoids all three operations. Thus the horizontal failure
bound and vertical success bound of Section 10.7 apply with the
same scales `R,B_N`. This proves percolation. The sequential limits
and compactness give the asserted uniform approximation separately
in each array. Section 10.4 gives the minimax assertion. ∎

### 10.9. Recovery from oriented balls

**Theorem 8.** For prime `N` the histogram of oriented rooted graph
balls at radius `2⌈2N/5⌉+1` determines every mosaic in `𝒢_N` up to
translation. In particular it determines both thresholds. If `R(N)`
is the largest radius at which two mosaics in this class can have
the same histogram and distinct thresholds in a specified model, then

```
lim_{N→∞, N prime} R(N)/N = liminf_{N→∞} R(N)/N = 4/5.
```

This applies to the histogram of one graph. The least enclosing
radius of triples is the key geometric quantity in the proof.

**Covering three points.** In the torus with norm
`K(x,y)=max(|x|,|y|,|x+y|)` every triple has lifts in a common ball
of radius `2N/5`. Section 10.8 shows that the constant is sharp.
Here is a small finite proof for **real** coordinates. Scale the
period to 5 and move the first point to zero. For proposed lifts
`(xᵢ,yᵢ)`, `i=0,1,2`, write `sᵢ=xᵢ+yᵢ`. A centre `(u,v)` of radius
2 exists precisely when the three ranges of `x,y,s` are each at
most 4 and

```
|xᵢ + yⱼ − sₖ| ≤ 6     for the six permutations (i,j,k).
```

Indeed `u,v,u+v` must belong to the respective intervals from
maximum minus 2 to minimum plus 2. The sum of the first two intervals
must meet the third. Triples of indices with repetitions are covered
by the range conditions. This gives 30 signed linear inequalities.

For reproducibility the entire enumeration is specified below.
Let `t=(x₁,y₁,x₂,y₂)` with point 0 fixed. Write each inequality
as `A·t≤B`, and put `M(A)=Σ max(0,Aᵢ)`. A cell has the form
`c+[0,1]⁴`. Each lift adds `d` to `c`. A surviving inequality
`(A,h)` means `A·δ≤h` on the fractional variables `δ∈[0,1]⁴`.

```
for c in {0,1,2,3,4}^4:
    singles = []
    for d in {0,-5}^4:
        E = [(A, B-A·(c+d)) for all 30 inequalities
                              if M(A) > B-A·(c+d)]
        if E is empty: accept c and proceed to the next cell
        if E has length one: append its element to singles
    check that some two entries (A,h),(A′,h′) of singles
          satisfy M(A+A′) ≤ h+h′
```

Of the 625 cells, 593 pass the empty-list test and the remaining
32 pass the two-entry test. In the latter case simultaneous strict
failure of the two inequalities contradicts the bound on their sum.
The integer check is `test_continuous_cover` in
[`analysis/test_corridor_triples.py`](../analysis/test_corridor_triples.py).
The cells include their boundaries. On scaling back, for integer
points and radius `⌈2N/5⌉` the intervals for `u,v,u+v` have integer
ends, so the centre can be taken integral: choose an integer in the
intersection for the sum and split it within the first two intervals.

**Reading the counts.** Write `f` for the indicator of the missing
centres on `Λ=(ℤ/Nℤ)²`. For any selected offsets `δᵢ` from such an
integer centre, including repetitions, count balls containing all
positions `δᵢ` relative to the root and missing all `δᵢ−e₁`, interpreting
`δᵢ` in the `A,B` basis. Each tested absence is genuine: its specified
neighbour is within `2⌈2N/5⌉` steps when the root has colour `e₁`.
To avoid presupposing that colour, test that the neighbours are
reached within that many steps **inside the ball**. Any successful
test forces the root to have colour `e₁`, since every deleted vertex
has colour zero. Conversely a translated missing triple gives such
a root. From a vertex of colour `e₁`, two honeycomb steps realize
each of `±A, ±B, ±(A−B)`, whose word distance is `K`. Thus all its
tested neighbours are reached in time. There is one root per translate,
so the histogram gives all sums

```
Σ_{x∈Λ} f(x) f(x+h) f(x+k).
```

In particular this includes the two-point sums and the total mass.

**The algebraic step.** This is the three-deck reconstruction argument
for a two-dimensional vector space over a prime field; see also
[Pebody](https://www.cambridge.org/core/journals/combinatorics-probability-and-computing/article/abs/reconstructibility-of-finite-abelian-groups/AC34CE37E4EADC905C023A24E93C9951)
for the general reconstruction problem. Suppose `f,g` have these
same sums. Fourier transformation gives equal magnitudes and equal
products `f̂(ξ) f̂(η) f̂(−ξ−η)` and their counterparts for `g`. The
common support contains zero, and it contains every nonzero multiple
of each of its vectors: replacing an `N`th root of unity by a nonzero
power is a field automorphism and the coefficients are rational.
The ratio `χ=ĝ/f̂` has modulus one on the support, `χ(0)=1`, and
`χ(ξ+η)=χ(ξ)χ(η)` whenever all three arguments belong to the support.
In particular `χ` is a character on each supported line. The support
spans the plane, since an annihilating nonzero translation would be
a period by Fourier inversion. Choose a basis in the support. Every
supported vector is a sum of two supported multiples of these basis
vectors. Its ratio is therefore the restriction of the single character
specified on the basis. Fourier inversion gives a translate. Applying
Theorem 7 on all sufficiently large integers and this upper bound on
the primes proves the two limits. ∎

**A bound for arbitrary periods.** One can also use the higher
autocorrelation theorem of [Casper and Orozco](https://arxiv.org/abs/2503.21022v2):
their Main Theorem gives `3r+3` for even order and `2r+2` for odd
order at rank `r`. Our missing-site indicator is rational on the
rank-two group of order `N²`, so the respective orders are `b=9` and
`b=6`. In the unit torus a
`K` ball of radius `s∈[1/2,2/3]`
has complement of area `(2−3s)²`. In the centred unit square the
uncovered part consists of two triangles, one given by
`x,y<1−s, x+y>s` in the positive quadrant and the other by its
negative, up to boundaries. At `s=(2−1/√b)/3` the `b` open complements
around `b` proposed points have total area one. They cannot cover:
positive overlap wastes area, and disjoint nonempty open sets cannot
partition the connected torus. Thus there is a common centre. The
same rounding and neighbour test give recovery at `2⌈sN⌉+1`, in
particular at `2⌈5N/9⌉+1` for every `N`. This argument leaves the
sharp limsup over all composite periods open.

### 10.10. The triangular local limit and joint observation

**Theorem 9.** The two prescribed direct thresholds and their
complementary thresholds in Theorem 7 can instead be realized with
both pairs of histograms identical through `2N/3−o(N)`, for every
sufficiently large `N`. Even the oriented ambient triangular patches
marked by all deletions have identical counts at that radius.
Consequently the limiting minimax error of Section 10.4 for the joint
observation at this radius is `(h−t)/2`.

Conversely, let `N` be prime and let `M` be the number of missing
centres per cell in an arbitrary member of `𝒢_N`. For `N≥7`, the
single oriented graph-ball histogram at radius

```
⌈2N/3⌉ + 2 + 5⌈√M⌉
```

determines the mosaic up to translation. In particular along primes,
if the local limit is `T`, every fixed radius fraction strictly above
`2/3` eventually determines the graph. This is sharp for distinguishing
different threshold limits, even with the complementary histogram
supplied. The same conclusion holds with the roles interchanged when
the other graph of the observed pair converges locally to `T`. For
marked ambient patches the same upper bound holds with the term
`5⌈√M⌉` omitted, with no local-limit hypothesis.

**Lower construction.** Keep the four cuts and the two orders of
Section 10.8. Change the slope of the lanes by using, in the notation
`x+jN=im+u` of Section 10.7,

```
fⱼ(x) = i,       gⱼ(x) = i−W−𝟙{u<W},     σ = 1/m,
w = (m,1),       v = (−r₀,d),            L = ⌊N/(3m)⌋−1.
```

Thus `fⱼ(x)=σx+jD+O(1)`. At a rise the extra layer again gives
`gⱼ(x)≤fⱼ(x′)−W` for `|x−x′|<W`. The shifts `w,v,(N,0),(0,N)`
send `j` to `j,j+1,j−1,j+m`, respectively. The coordinate `x+jN`
modulo `mN` and all four types of cut in the turn table are unchanged
in meaning: the two interior abscissas are in increasing order, with
separations of order `N` from each other and from the ends of the
period. The two spacings of the starts of successive groups of cut
columns are `Lm−3r₀` and `Lm−7r₀`, in either order. Both are strictly
less than `N/3`; the third spacing exceeds `N/3`. The unique longest
gap and the joined run in column zero give the full translation
lattice. The missing fraction tends to zero.

The tree and the separation proof of Section 10.8 apply with the
new gap inequality. For the percolating route use the same strips in
`z=y−σx−jD` and the same bridge rectangles. The slope has decreased,
so the margins in Section 10.7 are sufficient. The route now repeats
by `(N,0)` and stays in `|y−pD|=O(D)` for the phase `p` of the selected
bridge, since in period `l` the lane index is `p−l`. The column at
`N/8` still avoids the modifications; its `O(m)` exceptional intervals
have length `O(W+1)`. The horizontal failure bound and the vertical
link estimate apply in the block basis `B_N(N,0),(0,N)`. This proves
the threshold assertions.

The three supports are within `O(D)` of the positions
`0,(N/3,0),(2N/3,0)` modulo periods. In the norm `d` of Section 10.3
their ideal least enclosing radius is `2N/3`. Indeed `d(N/3,0)=2N/3`
and each other representative of this displacement has norm at least
`4N/3`, by the reverse triangle inequality and the shortest period
`2N`. In a smaller ball both successive displacements would have to
be the displayed representative. The endpoints would then be at
distance `4N/3`. The middle point attains the radius. Apply the
alternating-sum argument of Section 10.8 to the marked ambient balls,
including all root positions in `T`. Here the common upper graph for
both observations can be taken to be `T`. This proves the lower claim.

**Triangular covering lemma.** Every three points of the real period
torus have lifts in a common `d` ball of radius `2N/3`. To verify this
scale the period to 3 and pass to triangular coordinates
`(a,b)=(x−y,x+2y)`. The norm becomes `max(|a|,|b|,|a+b|)` and the
period lattice is generated by `(3,3),(−3,6)`. The 30 inequalities
in Section 10.9 apply in these coordinates with radius 2. Reduce the
first point to zero. Representatives for the integer corners of the
other two unit squares are `(i,j)∈{0,1,2}×{0,…,8}`, since the class
is specified by `i mod 3` and `i−j mod 9`. For each such corner try
the following lifts in lexicographic order:

```
−4 ≤ a,b ≤ 3,   −5 ≤ a+b ≤ 3,   a≡i mod 3,   a−b≡i−j mod 9.
```

It suffices to certify a cover using this list. Here is the entire
additional integer test, with `M(A)` as in Section 10.9. For each
ordered pair of the 27 classes, try the Cartesian product of its
two lists. For each lift form `h=B−A·corner` for each inequality.
Discard this lift if some `h<−M(−A)`. Otherwise keep its list of
tests `(A,h)` with `h<M(A)`. In stable order of increasing list length:

```
pending = {empty tuple}
for list in order:
    extend each pending tuple in every way by one test of this list
    discard an extension if some subset containing the new test
        and at least one old test has M(Σ A) ≤ Σ h
    if no tuple remains: accept the cell and stop
```

An uncovered point would supply a strict violation for every retained
lift. No subset of those violations can pass the discard test, so its
tuple could not disappear. The numbers of cells accepted at list
`1,2,3,4,5` are `643,62,15,7,2`, summing to 729; see
[`test_ambient_triples_continuous_cover`](../analysis/test_corridor_recovery.py).
This covers the boundaries as well. After scaling back, round the
centre to the nearest colour-zero site in `d`, at cost at most one
by the hexagon tiling in Section 10.3 with period one.

**Effect of the deletions.** For two vertices of colour `e₁` with
ambient distance `s<N`, there is a path in the mosaic of length at
most `s+5⌈√M⌉`. The assertion is immediate for `M=0`. Put `q=⌈√M⌉`.
Take an ambient geodesic. In triangular coordinates one of the signed
forms `a,b,a+b` increases by exactly one on every step. Translate the
path by `j` times a colour-preserving vector in its kernel, using
`q` consecutive integers `j` centred at zero. The vectors for the three
forms can be taken as `(0,3),(3,0),(3,−3)` in triangular coordinates.
Each costs four honeycomb steps and has order `N` on the colour-zero
torus. The paths visit distinct sites modulo periods: the form fixes
the step number modulo `N`, hence exactly, and then the translation
fixes `j` since `q≤N`. Some path therefore meets at most `M/q` missing
sites. Route around each along its six present neighbours, replacing
two steps by at most three. Connect both ends by honeycomb paths at
total cost at most `8⌊q/2⌋`. This proves the estimate.

Use the rounded centre of the covering lemma in the neighbour test
of Section 10.9. The tested neighbour distances in `T` are at most
`⌈2N/3⌉+1<N`. The detour estimate and one final step give the stated
radius. The number `M` is known from the histogram mass `3N²−M`.
For marked ambient balls one reads the missing sites directly.
The Fourier argument of Theorem 8 now applies. Finally local
convergence to `T` is equivalent to `M=o(N²)`: for the reverse
implication count fixed-radius neighbourhoods of deletions, and for
the forward one count the `6M` incidences of degree loss among the
surviving vertices, with bounded multiplicity. ∎

### 10.11. Prime powers with growing base

**Proposition.** Let `N=pᵉ` for an odd prime `p` and `e≥1`. Set
`m₀=N/p`, `u=⌊2m₀/3⌋`. The conclusion of Theorem 8 about recovery
holds at radius `2⌈2N/5⌉+1+2u`. In the recovery part of Theorem 9
add `2u` to the radii and require `⌈2N/3⌉+1+2u<N` for the graph
version. In particular both sharp limiting fractions continue to
hold along **any** prime powers with `p→∞`, with unrestricted
exponents. Sharpness at `2/3` for graph balls retains the local-limit
condition of Theorem 9.

**Proof.** Set `J=m₀Λ`, the subgroup of elements killed by `p`.
Choose a set `E` of representatives of `Λ/J`, including zero,
with `K` norm at most `u`. Indeed in the centred square of side `m₀`
the only obstruction to `K≤2m₀/3` is a sum of like-signed coordinates
of magnitude exceeding this value. Subtract a signed period `m₀`
from the larger coordinate in absolute value. Its magnitude was
at least `m₀/3`, and all three bounds now hold. Use integrality.

At each `x` take as a letter the entire vector `(f(x+t):t∈E)`.
For any three letter positions the covering arguments permit all
their entries to be tested together: the extra cost is at most
`2u` since `d≤2K`. The displacements to test are relative to the
same chosen centre. For every nonempty subset the neighbour test gives
the count with these entries missing, and the empty subset has count
`N²`. Inclusion–exclusion yields the counts of every ordered triple
of letters at every two shifts. This also handles overlaps.

Let `F(x)` be the coordinate unit vector of its letter in the common
alphabet. The Fourier support `S` is now the union of the supports
of its entries. For another array with the same data, the cross-channel
two-point sums give the same matrix `F̂(ξ)F̂(ξ)*` at each frequency.
Thus the second vector is a unit scalar `χ(ξ)` times the first on
`S`. The triple products, using a nonzero entry at each of the three
frequencies, give the same multiplication rule as in Theorem 8.
The support is closed under unit multiples. For any `ξ∈S` of order
`N`, `χ(jξ)=χ(ξ)ʲ` for all units `1≤j<N`: starting at 1, use the
relation for 2 and then increase by 1 or 2, skipping multiples of `p`.
Taking `j=N−1` and using conjugation gives `χ(ξ)ᴺ=1`.

The reductions of `S` modulo `p` meet at least three nonzero
directions. Indeed the letter array restricted to **any** coset
`x+J` has no nonzero period in `J`: equality after such a shift
there would imply equality for `f` everywhere by the choice of `E`.
The Fourier support of this restriction is contained in the reduction
of `S`. If that reduction were contained in two lines through zero,
choose coordinates on `J` making the lines the coordinate axes in
the dual. Fourier inversion would express the unit vector of the
letter as `A(i)+B(j)`. If two rows differ, their constant nonzero
difference specifies both coordinate unit vectors uniquely. Those
rows are constant across columns, so `B` is constant. If all rows
agree the other direction is a period. Both outcomes are impossible.

Choose three supported frequencies with distinct nonzero directions
modulo `p`. Any two form a basis over `ℤ/Nℤ`. After a translation
we may set the first two ratios to one. The third frequency is a sum
of unit multiples of the first two, so its ratio is also one. Every
supported frequency of order `N` is a sum of unit multiples of two
of the three: choose directions different from its reduction. Thus
all these ratios are one. The vector difference of the letter arrays
has only frequencies divisible by `p`, so it is constant on each
coset of `J`. A nonzero difference would specify a constant letter
there, again impossible. Hence the arrays agree, and the entry at
zero in each letter recovers the original field. ∎

The larger alphabet matters. On `N=9` consider the two indicators
indexed by `s=0,1`, using coordinates `0,…,8`. On rows `y≡0 mod 3`
take `((x+s) mod 9)<3`; elsewhere take `⌊y/3⌋=x² mod 3`. Both have
full period and equal point triple counts, but the numbers of fully
marked unit squares are 5 and 3. Direct integer enumeration of all
translations and triples is in `test_corridor_recovery.py`. This
example concerns the input to the Fourier argument only. It gives
no ambiguity result for graph balls at the proposed recovery radius.

### 10.12. Joint observation with a mixed local limit

**Theorem 10.** For every sufficiently large `N`, and every pair of
integers `0≤a_N,b_N≤W`, there are two mosaics and their complements
in `𝒢_N` with the threshold conclusions of Theorem 7. In each of the
two comparisons the largest radius with identical oriented graph-ball
histograms is `7N/10+o(N)`, uniformly in the two integers. All four
graphs have the same local weak limit: `T` with probability `3/5` and
`H` with probability `2/5`, using a uniform vertex in a period cell.

In particular the limiting minimax error of Section 10.4 is `(h−t)/2`
even when **both** histograms are supplied through a common radius
`7N/10−o(N)`. The observation consists of the two separate histograms;
it does not identify corresponding roots. This improves the joint
lower bound of Theorem 9 by `N/30+o(N)` when the triangular local
limit is no longer required.

**Construction.** Use `m,d,r₀,D,W,H₁` from Section 10.7. Put

```
c = 4−1/m,     Z = y+cx,     z = Z−jD,
w = (m,1−4m),  v = (−r₀,d+4r₀),    L = ⌊N/(5m)⌋.
```

In lane `j` retain the colour-zero sites of the core `0≤z<D/2`.
In columns `0≤(x+jN) mod m<W` extend that core up to `z<D−6W`.
These vertical strips of width `W` will be used for connections between
successive cores. Delete every other centre. The vectors `w,v` preserve
this background, sending `j` to `j,j+1`, respectively: their changes
in `Z` are `0,D`, and their changes in `x+jN` are multiples of `m`.
The periods `(N,0),(0,N)` send `j` to `j+4m−1,j+m`. In particular a
translation by `(N,−4N)` lowers the lane index by one.

Use the three operations of Section 10.8, at `0,X,X+Y` or `0,Y,X+Y`
with `X=Lw+3v`, `Y=Lw+7v`. At the origin join lanes 0 and 1 by
retaining the entire gap `D/2≤Z<D` for `−H₁≤x<H₁`. The four cuts
`(−3,W),(4,W),(−7,b_N),(8,a_N)` delete the indicated lane **including
its extension** in the specified number of columns starting at zero.
Translate this operation as a whole. Each support lies in a box of
diameter `O(D)`. Modulo the periods the ideal positions are again
`0,(N/5,N/5),(2N/5,2N/5)`, up to `O(D)`, since `−4/5≡1/5 mod 1`.

Here is a local way to recognize all three positions, in the direct
array of retained centres. Mark `(x,y)` if

1. a vertical retained run of length greater than `5D/4` starts there;
2. at height `y−⌊11D/4⌋`, the centre in column `x` is missing and
   the one in column `x−1` is retained.

The first test finds exactly the lower ends of runs joined by a bridge:
unjoined lengths are at most `D+1`, and joined lengths at least
`3D/2−1`. At the test height one is in the interior of core `−3`
relative to that bridge, near depth `D/4` in both columns. Hence the
second test selects the first cut column there. The three marks are
exactly the three translation vectors of the operation. The origin
is the unique one from which both others are at positive horizontal
offsets less than `N/2`. Any period is integral and fixes this mark
modulo `Nℤ²`. This gives the full periods for the direct and
complemented mosaics. The two triples of marks are different even
when `r₀=0`, since `4v` is nonzero modulo the periods.

The cores occupy half the centre sites up to `o(N²)`, by counting in
each column. Extensions have density `O(W/m+mW/N)`, by counting the
eligible columns on each of `O(m)` lanes meeting the cell. The
modifications have area `O(D²)`. Fixed neighbourhoods of the slopes,
extensions and modifications still have vanishing area fraction.
The numbers of surviving vertices per centre cell in the two pure
phases are three and two. This proves the stated local limit.

**Metric estimate.** In either comparison use an upper graph for each
array and all its subsets of modifications, adding every potentially
present site in the three support boxes. Outside these boxes one half
of each interval of length `D` in `Z` is a triangular layer, and the
other a honeycomb layer, up to the vertical strips. The roles reverse
on complementation. In the direct upper graph the strips add centres
in the honeycomb layer. In the complementary one they only remove
centres from the triangular layer.

Let `I` be the `D`-periodic indicator of the triangular half appropriate
to the comparison. Define a continuous piecewise linear function

```
Φ(x,y) = 2x+2y − (1/(c+1)) ∫[0,Z] I(t) dt,       Z = y+cx
```

where the upper limit in the integral is the global coordinate `Z`.
In a triangular layer its gradient is
`(2−c/(c+1), 2−1/(c+1))`, a convex combination of `(1,2)` and
`(2,1)`. Its absolute increment on any triangular path within that
layer is at most the path length. In a honeycomb layer the gradient
is `(2,2)`, so the same bound holds up to an additive constant on
each honeycomb path, by Section 10.6.

On every path of length `s≤2N` in the upper graph we claim

```
|ΔΦ| ≤ s + O(D+NW/m).
```

Only boundedly many period copies of support boxes can occur. From
the first visit to a box up to the last visit to that box charge
`O(D)` for the increment and continue on the suffix. The number of
such charges is bounded. Split the other paths into pieces of at most
`⌊m/10⌋` edges. Each piece can meet at most one layer boundary, since
`m=o(D)`. If it meets one, take its first and last intersection with
that line, interpolating edges linearly. The increment between them
is the triangular linear form on their displacement, bounded by
their intervening path length even if the path crosses the line many
times. The two tails are each in a single layer. Fractional end
edges cost `O(1)`.

In a honeycomb portion the lane index is fixed and at most one of
its width-`W` strips can be met, by the spacing `m` and the bound on
the horizontal change per step. Between the first and last extra
centres in that strip,
`|2Δx+2Δy| ≤ |Δx+2Δy|+W`, hence the excess over length is at most
`W`. The other portions use only honeycomb edges up to `O(1)`
connecting edges. Summing the `O(W+1)` errors proves the claim.
Since the mean of `I` is `1/2`, on a displacement `(t,t)+O(D)` the
increment is `7t/2+O(D)`.

If a common root sees the three supports, lift its three paths from
one starting point. At radius strictly below
`7N/10−C(D+NW/m)`, for a sufficiently large constant `C`, each of
the two successive displacements must be `(N/5,N/5)+O(D)` in these
lifts. Indeed every other representative of the ideal displacement
has triangular length at least `7N/5` by Section 10.8. Joining the
two outer paths at the root would give a path of length at most twice
the radius, with `Φ` increment `7N/5+O(D)`. This contradicts the
metric estimate. The alternating sum over subsets of the three
operations now vanishes in both comparisons. The singleton and pair
terms agree by translation as before.

**Detection.** The corresponding upper bound on the common radius
is for this construction. At any site of colour `e₁`, a straight
triangular path of displacement `(t,t)` has `3|t|` steps and one
colour-zero position per three steps. For `|t|≤N/5+1` at most
`|t|/2+O(D+NW/m)` of those positions are missing, in either array
and either complement. In fact `Z` advances in steps of `±(c+1)`
on these positions. Each full layer period contributes an error of
`O(1)` to its half count, with `O(D)` end error. The vertical strips
contribute `O((1+N/D)(D/m+1)W)` by counting on each visited lane.
The support boxes contribute `O(D)`. Detouring along a missing
centre's neighbours adds at most one step per deletion.

Thus a ball of radius `7N/10+O(D+NW/m)` can test the three marks
of the first array relative to its middle mark. Use the site of
colour `e₁` one step from that middle position as root. In either
array, for **any** such root, the neighbours of all tested positions
are reached with one step to spare: take the preceding diagonal paths
to the two ideal offsets, rounded to integers, and use `O(D)` more
honeycomb steps within the three local tests. To perform the tests
without root labels, require those neighbours at the prescribed
offsets within the smaller ball as in Section 10.9. Read the states
one step away, inverting the centre bits for the complemented problem.
Require at least one actual absence, which forces the root colour.
The mark conditions specify both present and missing bits. The
pattern occurs in the first array but cannot occur in the second
since the triples are not translates. This proves detection.

**Threshold comparison.** The coordinate `x+jN mod mN` has exactly
the transformation law in Section 10.8. The arc table and tree
therefore apply with no change. Use `k=a_N` or `b_N` according to
the order, and assume `k/log N → λ`. As before work directly or in
the dual or planar matching representation of the complement.

For `λτ>1` keep the four cuts specified in the tree argument. Each
lifted group is finite with diameter `O(mN)`. Distinct lanes away
from bridges differ by at least `6W` in `Z`, so points on them have
coordinate maximum distance greater than `W`. At a bridge, both
banks in its `W`-margin belong to one group and any other lane stays
separated by at least `6W` in `Z`. Distinct groups on one lane are
separated by an intervening cut of width at least `k`.

The vertical extensions can make the total boundary much longer
than `N` times a power of `log N`. Count separately the departures
within coordinate distance `W` of another group, before the bounded
interface enlargements. They must be within `W` columns of a cut on
their own lane. There are only `O(NW)` positions of this kind per
period, including the margins. Within distance `O(mN)` there are
only `O(m²)` period cells and polynomially many sites. The near
departures contribute at most `N (log N)^{O(1)} exp(−(τ−ε) k)`
to a row sum, and the others contribute at most a polynomial in
`N` times `exp(−(τ−ε) W)`. The farther tail is exponentially small
by radial decay. The BK estimate gives exclusion.

For `λτ<1` use the selected arc. It repeats by `(N,−4N)`. Its
longitudinal strips have `D/5≤z≤3D/10` within the cores. At a bridge
centred at `x₀`, with lower lane `j`, take a vertical crossing of

```
|x−x₀|≤D/128,       D/10 ≤ y+cx₀−jD ≤ 7D/5.
```

The change of `cx` across a half-width is at most `D/32`. The
rectangle is inside the joined region with a margin of order `D`
and traverses both longitudinal strips. At a cut, use trials along
the middle third of the **core** and transverse crossings across its
middle three quarters as in Section 10.7. The slope is bounded and
`R+k=o(D)`. The same failure bound applies over `3B_N+O(1)` periods.

For each vertical trial use `x_* = lN+N/8`. On every intervening
lane `j`, one extension starts within `m` columns to the right of
`x_*`. Work in its middle half, with centre abscissa `xⱼ`. Require
vertical crossings from depth `D/8` to `D−12W` and from `D+12W` to
`D+3D/8`, with depths measured by `y+cxⱼ−jD`. These rectangles are
pure with a fixed margin since the variation of `cx` is at most `W`.
Force open the section from `D−20W` to `D+20W` across the column with
a fixed margin. This connects into the next core for a cost of
`O(W²)` variables. In each intervening core join the two vertical
crossings by a longitudinal crossing of `D/5≤z≤3D/10` across
`|x−x_*|≤2m`. The first and last vertical crossings already traverse
the long routes. The column system avoids every cut and bridge.
All its pure crossings together fail with probability at most
`O(mN² exp(−c₁W))`. FKG therefore gives a link probability at least
`exp(−c₂mW²)` for large `N`. The trials are independent in different
periods. Since `mW²=O((log N)⁷)`, the `B_N` trials suffice.

The selected route stays within `O(D)` of a line of slope `−4`,
as its lane index decreases by one per turn. In the block basis
`B_N(N,−4N),(0,N)` the dependence range is bounded, and the
overlapping crossings connect as in Section 10.3. This proves
percolation. Compactness gives the uniform limits, and choosing
`a_N=0,b_N=W` proves the minimax claim for both models. ∎

The fraction `7/10` is sharp within this particular construction.
Section 10.14 changes both the slope and the positions of the operations.

### 10.13. One observation allowing the whole interval

**Theorem 11.** Fix either percolation model. For each observation
in the table there are radii `r_N = (α−o(1))N` and, for every
sufficiently large integer `N`, a family in `𝒢_N` with identical
observations through `r_N` whose thresholds converge as a set in
Hausdorff distance to `[t,h]`.

| Observation | `α` |
|---|---:|
| One oriented graph-ball histogram | `2/3` |
| Two separate oriented graph-ball histograms, direct and complemented | `7/12` |
| One or both graph histograms, with local limit `T` for an observed graph | `1/2` |
| Marked ambient triangular patches | `1/2` |

For each fixed `ε>0`, at radius at least `(α+ε)N` the number of
compatible arrays up to translation is bounded by a constant depending
only on `ε`, for all sufficiently large `N`. In the third row this
applies along any sequence satisfying the indicated limit. In particular
even approximating an interval of positive length with vanishing mesh
is impossible there. The fixed observation may vary with `N`. No
primality condition is used. The assertion does not concern the union
of subsequential limits obtained by changing the observation with `N`
and retaining only one member per period.

We first prove a counting lemma, then show how to read its data, and
finally construct the family for the second row.

**Lemma (pairs of square patches).** On `Λ=(ℤ/Nℤ)²`, fix `δ>0` and
let `P_z` be the oriented square word of a finite-alphabet array around
`z` with coordinate radius `⌊δN⌋`. Given, for every displacement `a`,
the multiplicities of all ordered pairs `(P_z,P_{z+a})`, the number
of possible arrays modulo translation is bounded in terms of `δ` alone.

**Proof.** We may decrease `δ` to at most `1/10` by restriction. Set
`L=⌊δN/100⌋`, `R=100L`, `b=12L`. Work with the periodic extension to
the plane, writing `B_s=[−s,s]²∩ℤ²`. A period of a word on a square
means equality at all pairs of positions in that square separated by
the indicated vector. Call a nonzero vector short if its maximum norm
is at most `L`. We may assume `L≥1`; for smaller `N` the single-letter
counts already bound the number of arrays by `(N²)!`.

Fix one reference array `f`. Partition a period cell into at most
`C=⌈N/L⌉²` squares or rectangles of side at most `L`. Choose a grid of
at most `C` centres `x_i` whose `B_b` cover the cell. Throughout, `C`
is bounded in terms of `δ`. We know the single counts and may restrict
either word of a pair separately. If some `B_R` word occurs at most
`C` times and at least once, translate every candidate to put one such
occurrence at zero. At each grid centre its word has at most `C`
possibilities, by reading it together with this anchor in `f`. This
gives at most `C^C` arrays. Otherwise every `B_R` word has a short
period: two occurrences are in the same small rectangle, and their
difference is a period of the word.

Call a centre *single* if all short periods of its `B_b` word are
parallel, and *double* if two are independent. At least one short
period exists by the preceding paragraph. We use two elementary
continuation facts.

1. A double word agrees on `B_{b−2L}` with an array periodic under
   two independent short vectors `u,v` of that word. To see this, take
   representatives `s u+t v` with `−1/2≤s,t<1/2` for the integer
   cosets of their lattice. They lie in `B_L`. For an integer point
   `z=αu+βv` of `B_{b−2L}`, subtract the rounded multiples of `u,v`
   along `(tα,tβ)`, `0≤t≤1`, starting at zero multiples. Each jump
   uses one period; break simultaneous ties one at a time. The points
   stay within `L` of `(1−t)z` in maximum norm, hence inside `B_b`.
   The last point is the chosen representative. This proves the claim.
   Two such infinite extensions agreeing on a square of radius `3L`
   agree everywhere: test the first pair of periods on representatives
   for the second lattice and their translates, then compare on
   representatives for the first. Thus double centres separated by
   at most `L` have the same extension, in absolute coordinates. If
   all centres are double the whole array is one extension, determined
   up to translation by any one of its `B_b` words.
2. At a single centre `z` let `e` be the primitive integer vector in
   its direction and `Q=⌊L/‖e‖∞⌋`. The two-sided sequence of `B_b`
   words at `z+ne` is periodic with a period `k≤Q`. Indeed at every
   occurrence of the initial word the containing `B_R` has a period
   `k′e`, `1≤k′≤Q`, giving a periodic extension of the sequence on
   the interval of indices of radius `10Q` there. Two extensions
   of periods at most `Q` agreeing on `2Q` consecutive indices agree
   everywhere: this interval tests one period on a full residue system
   of the other. Starting with the period `k` at zero, extend at
   `k,2k,…` and at `−k,−2k,…`; each next centre has the initial word
    and the overlaps give the same extension. The full smaller words
    used in this argument fit since `b+10Q‖e‖∞≤22L<R`.

All single centres have parallel directions. Otherwise the two real
lines through two such centres in their respective directions intersect.
By fact 2 each has copies of its word along the line at spacing at most
`L` in maximum norm. Take copies within `L` of the intersection. The
larger `B_R` at either contains both `B_b` words, so its short period
must be parallel to both, a contradiction. This works across all seams
by using the plane. The common primitive direction `e` is determined
up to sign by the common words. Fix its sign and put `E=⟨e⟩⊂Λ`.
Each particular single word occurs in at most `C` cosets of `E`: two
occurrences in one small rectangle have a short difference parallel
to `e`, hence an integer multiple of `e`.

Every sequence of **letters** along a line of step `e` has a period
at most `Q`. If the line contains a single centre this follows from
fact 2. Otherwise its double centres belong to one component for steps
of maximum norm at most `L`. By fact 1 they share one extension. This
component touches a single centre, since there is at least one and
unit steps connect the plane. A short period `ke` of that centre's
`B_R` is a period of the extension: their common part contains a
square of radius `3L`, sufficient to test it. This proves the claim
even if the periods on different lines vary. Consequently equality of
two `B_R` words, in any two candidates, extends to equality on

```
S = B_{3b} + E
```

at the same relative positions. For each site of `B_{3b}` compare
`2Q` consecutive translates inside `B_R` and use the one-dimensional
argument of fact 2.

Fix a single word at the origin in every candidate `g`. For each `i`
there is a displacement `y_i` in the reference `f` taking this anchor
and the `B_R` word at `x_i` to occurrences in `f`, by the pair data.
Record `y_i mod E`, with at most `C` choices. Within one list of these
labels, the restrictions of the candidates to each `x_i+S` agree up
to a shift in `E`, by the extension just proved. Let `I` consist of
the indices for which `x_i+B_b+E` contains a single centre. This is
well defined within the list because its `B_b` test lies in `x_i+S`.

For each pair `i,j∈I`, choose a common displacement taking the two
`B_R` words to `f`, and again record its coset modulo `E`. There are
at most `C` choices per pair within the list: on the strip at `i`
choose one single word of a fixed candidate in this list. Its position
is fixed modulo `E` in all the strip images, since each is a translate
along `E` of the same strip. Thus every possible displacement coset
places a copy of this one word in a corresponding coset in `f`.
Only existence of a copy in that coset is needed. If any choice is
ambiguous, fix one of the possible labels for that candidate.

For two candidates with identical labels the shifts in `E` aligning
their restrictions on `x_i+S` form a nonempty coset of a subgroup of
`E` for each `i∈I`. These cosets intersect pairwise: subtract the two
displacements chosen for the corresponding pair in `f`. In a cyclic
group, pairwise compatible congruences have a common solution by the
Chinese remainder theorem. Apply this single translation. The two
arrays now agree on the `B_b` words of all their single centres,
since the grid covers them and the strips are invariant under `E`.
In particular the single sets coincide. On every component of the
remaining double centres, fact 1 propagates equality from a neighbour
of a single centre. Indeed a unit edge reaches the boundary of each
component, and on its double side both extensions agree with the
common single word on a square of radius `b−2L−1≥3L`. The arrays
are identical. The labels give at most `C^(C+C²)` classes, which
proves the lemma. ∎

**Reading pairs.** In the `K` torus any displacement has a representative
of norm at most `2N/3` by the rounding argument of Section 10.11.
Its midpoint therefore covers the two positions at radius `N/3`.
Round to an integer centre at bounded cost. Including the two squares
of radius `s=⌊δN⌋` adds at most `2s` in `K`. The neighbour test and
inclusion–exclusion of Sections 10.9–10.11 give their pair counts
from graph balls of radius `2N/3+4s+O(1)`. For marked ambient patches
use the `d` hexagons of Section 10.3 to choose a displacement of length
at most `N`. The midpoint costs `N/2+O(1)` and the squares add `3s`.
For a graph with local limit `T`, apply the detour bound of Section
10.10 to the tested neighbours at extra cost `5⌈√M⌉=o(N)`; its proof
uses only `s′<N` for their ambient distance `s′`, irrespective of
primality. The observed mass fixes `M` for every compatible array.
Choosing `δ` small proves the upper bounds in rows one, three and four.

For row two the observations give no correspondence between roots.
Choose the displacement with `d≤N` as above and use a lattice symmetry
to write it as `(x,y)` with `x≥y≥0`. Thus `2x+y≤N` and `y≤N/3`.
From a site of colour `e₁` neighbouring the first centre, take
`x−y` honeycomb two-step moves of displacement `A`, then `3y`
straight steps `e₂`. This is an ambient geodesic between corresponding
neighbours of the two centres. Exactly `y` of its positions have
colour zero. Transform the entire prescription back, keeping track
of its orientation.

Prescribe the full binary word on the two squares **and** on these
`y` positions, counting repeated sites modulo the period only once
as variables. If `j` visits are missing in the direct graph, `y−j`
are missing in the complement. Use the graph with fewer missing visits,
breaking a tie in favour of the direct graph. Replace each missing
visit by the three-step detour on its six neighbours, in a fixed
direction. This gives a prescribed walk of length at most

```
2x+y+min(j,y−j) ≤ 7N/6.
```

Root at its middle vertex, choosing the earlier one in a tie. Every
tested site has a specified surviving neighbour within `⌈7N/12⌉+4s`
steps: use the preceding vertex for each visit and honeycomb paths
from the ends for the squares. When a site occurs more than once
choose any one such prescription; all lifts test the same bit.
Test these neighbour distances inside the ball and
read each bit one step away. For a nonconstant word there is an actual
absence in the chosen graph; this fixes the root colour without a
label. Conversely each occurrence supplies exactly the prescribed
root. The root offset depends only on the word, so this obtains its
count from **one** of the two histograms. The two constant words are
recovered by subtraction from the total `N²` and the total with the
first bit missing, known from the mass. Sum out the path bits. This
proves the upper bound in row two by the lemma.

**Families attaining the bounds.** Theorem 6 gives row one and its
direct family gives row three. In the direct construction the two
modifications have ambient distance `N−o(N)`, so the same mixed
difference argument applies to marked ambient patches in row four.
We give details for row two, where the two graphs must slow travel
in three different directions.

Fix an integer `h₀≥5` congruent to `−1 mod 3` and put `c=h₀−1/m`.
Use the cores of Section 10.12 with this slope, replacing `6W` by
`(h₀+2)W` in the extensions. The background periods are
`w=(m,1−h₀m)` and `v=(−r₀,d+h₀r₀)`. The translation `(N,−h₀N)`
lowers the lane index by one. Use **one** bridge joining lanes 0 and 1
on `−H₁≤x<H₁`, translated by `kv`, `0≤k≤W`. At `C=⌊N/3⌋` cut
lanes `j=0,…,W+1` for `min(j,W)` columns, including their extensions.
Include all period translates as usual. A retained vertical run longer
than `5D/4` occurs precisely in the bridge columns, once per such
column. This one proper interval of columns forces the horizontal
period to be a multiple of `N` and the unique long run forces the
vertical one. The complements have the same periods. All local limits
are the mixture of Section 10.12.

The threshold proof of Section 10.7 applies with the following
geometric details. The phase is still `j+l mod m` in horizontal
period `l`. The bridge displacement in `x` is `O(Wm)`, so the order
of the two bridges and cuts `k,W+1` on a lane is unchanged. For
exclusion the finite groups are the same paired segments. Distinct
lanes away from a bridge have separation at least `(h₀+2)W` in `Z`,
which exceeds `(1+c)W`. Use the count of departures near cuts in
Section 10.12: there are `O(NW)` sites per period within `W` columns
of the cut line, and all other departures to different groups cost
at least `W−O(1)` in maximum distance. For percolation the selected
arc repeats by `(N,−h₀N)`. Use the core crossings of Section 10.12,
with bridge half-width `D/(32h₀)` for the crossing rectangle, so the
depth variation is at most `D/32`. On each vertical trial at `N/8`
use the middle half of an extension as before. Replace `12W,20W`
in the end depths and forced margins by `3(h₀+2)W,5(h₀+2)W`,
respectively. The variation across the column is at most `h₀W`,
the pure parts have the required margins, and the forced cost is
`O_{h₀}(mW²)`. The crossing and dependence estimates hold for each
fixed `h₀`. Thus the uniform limits of Section 10.2, including the
first crossing, hold in this family.

The two supports are now within `O_{h₀}(WD)` of `0` and `(N/3,N/3)`
modulo the periods, since `−h₀≡1 mod 3`. The three nearest lifts of
the ideal displacement, up to signs, are `N/3` times `(1,1),(2,−1)`
and `(1,−2)`; all other lifts have `d≥2N`. For each row of the table
use a potential with honeycomb gradient `g_H` and triangular gradient
`g_T=g_H−λ(c,1)`:

| Direction `u` | `g_H` | `λ` | `g_T·u` | `g_H·u` |
|---|---|---:|---:|---:|
| `(1,1)` | `(2,2)` | `1/(c+1)` | `3` | `4` |
| `(2,−1)` | `(2,0)` | `1/(2c−1)` | `3` | `4` |
| `(1,−2)` | `(1/(c−1),−2+1/(c−1))` | `1/(c−1)` | `3` | `4−1/(c−1)` |

Indeed the potential is `g_H·(x,y)−λ ∫[0,Z] I(t) dt` with the
appropriate triangular half in either graph. The triangular gradients
belong respectively to the segment from `(1,2)` to `(2,1)`, the
segment from `(1,−1)` to `(2,1)`, and the singleton `(-1,−2)`.
The honeycomb gradients have both entries and their difference of
absolute value at most two. For endpoints in a vertical strip of
width `W`, `|g_H·Δ|≤|Δx+2Δy|+3W` by the bound on the second entry.
The path estimate of Section 10.12 therefore applies to all three
potentials. Fill the two entire support boxes in each upper graph;
the cost of removing excursions between first and last visits is
now `O_{h₀}(WD)`. The mean gradient is `(g_H+g_T)/2`. Hence the
support distance in **both** upper graphs is at least

```
(7/6 − 1/(6(c−1))) N − O_{h₀}(WD + NW/m).
```

As in Section 10.7 the change due to the bridge alone is independent
of `k` by translation, and the mixed difference vanishes below half
this distance. For fixed `h₀` we reach every fraction strictly below
`7/12−1/(12(h₀−1))`. Take `h₀=5,8,11,…` successively, changing to
each value only beyond a period where its radius loss beyond this
formula, uniform threshold errors in both models and errors in the
first `h₀` local frequencies are all at most `1/h₀` (radius loss
measured as a fraction of `N`). Such increasing cutoffs exist by
the fixed-slope results. This gives the asserted radius for every
sufficiently large `N` and finishes the proof. ∎

### 10.14. Three operations away from the diagonal

**Theorem 12.** In the setting of Theorem 10 the common radius of
each pair can be made `21N/29+o(N)`, with the same local limits and
uniform threshold conclusions, for every sufficiently large `N`.
In particular the joint minimax error tends to `(h−t)/2` through
`21N/29−o(N)`. Here the data can depend on the two prescribed limits.

**Choice of positions.** The three mean gradients in Section 10.13
converge, as the slope tends to infinity, to

```
g₁ = (3/2,2),     g₂ = (7/4,0),     g₃ = (−1/2,−2).
```

We choose the successive displacement `P=(u,v)` by balancing the
cost of the two consecutive displacements with the costs of taking
either of the two short alternative lifts of one displacement:

```
u = 5/29,    v = 27/116,    ρ = 21/29,
g₁·P = g₂·(1−u,−v)/2 = g₃·(u,v−1)/2 = ρ.
```

First fix a sufficiently large integer `h₀`. Keep the slope, gaps,
extensions and background periods of Section 10.13, and use the
three operations of Section 10.12. To prescribe both coordinates put

```
u₀ = (⌈h₀u⌉−v)/h₀,          L = ⌊u₀ N/m⌋,
X = Lw+3v₀,                 Y = Lw+7v₀,
v₀ = (−r₀,d+h₀r₀),          w = (m,1−h₀m).
```

Here `v₀` denotes the lane translation and `v` the scalar second
coordinate. Since `−h₀u₀ ≡ v mod 1` and `|u₀−u|≤1/h₀`, the three
positions modulo periods, in either order, are within `O_{h₀}(D)` of
`0,NP₀,2NP₀`, where `P₀=(u₀,v)`. The inequalities `1/8<u₀<1/4`
hold with fixed slack. Thus the order of the three columns, their
positive separations on the period scale, the mark test at depth
`⌊11D/4⌋` and the uniqueness of the mark starting a horizontal arc
of length less than `N/2` persist. In the mark test the change in
depth between adjacent columns is at most `h₀=o(D)` for fixed `h₀`.
The two marked triples differ by the nonzero change `4v₀` of the
middle mark. This proves the full-period claim.

The phase table of Section 10.8 depends only on the order, the
phases and the cuts. The proof by the lifted tree still applies.
Use the `Z` separation, count near departures only at the cuts, and
use the bridge and vertical crossing dimensions of Section 10.13.
The trial columns at `N/8` are separated from every operation by
order `N`. The selected arc repeats by `(N,−h₀N)` and the cost of
forcing the vertical links is `O_{h₀}(mW²)`. This gives the uniform
threshold conclusions for each fixed slope. The density computation
in Theorem 10 is unchanged.

**Common counts.** In either upper graph of Section 10.12, each of
the three potentials in Section 10.13 bounds absolute increments on
paths of length `s≤2N` by `s+O_{h₀}(D+NW/m)`. Its mean gradient
differs from the corresponding `gᵢ` by `O(1/h₀)`, with an absolute
constant, and the periodic remainder in the potential is `O(D)`.
For a common root seeing all three boxes, lift all paths from this
root. Consecutive displacements between the boxes are of the form
`N(P₀+(i,j))+O_{h₀}(D)`. When either integer is outside `{0,−1}`,
the ideal triangular length divided by `N` is at least
`(3/2)(1+min(u₀,v))`, by `d≥(3/2)‖·‖∞`. For `i=j=−1` it is at
least `3−2u₀−v`. Both bounds exceed `2ρ` with fixed slack.
The other two nonzero choices are bounded below by the second and
third potentials respectively, using absolute increments. Each costs
at least `2ρN−O(N/h₀)−O_{h₀}(D+NW/m)`. If neither successive
displacement uses a nonzero lift correction, the path via the root
between the outer boxes has displacement `2NP₀+O_{h₀}(D)`. Now the
first potential gives the same lower bound.

Consequently no common root sees all three boxes at a radius below
`ρN−C N/h₀−C(h₀)(D+NW/m)` for suitable constants. The alternating
sum of Section 10.8 vanishes, and the pair displacements still agree
as multisets. This works separately for the two observations.

**Detection in this family.** To travel between corresponding
honeycomb neighbours at a displacement near `±NP₀`, take the diagonal
for `⌊Nu₀⌋` units and the remaining `⌊Nv⌋−⌊Nu₀⌋` units vertically,
with the appropriate signs. Each vertical unit costs two honeycomb
steps. On the diagonal the count of missing centres of Section 10.12
is `Nu₀/2+O_{h₀}(D+NW/m)` in either graph: `Z` advances by `±(c+1)`
between successive centre visits, and there are `O_{h₀}(1+N/D)`
lane intervals. The length including detours is at most

```
(3u₀/2+2v)N + O_{h₀}(D+NW/m) = ρN + O(N/h₀) + O_{h₀}(D+NW/m).
```

The remaining offsets in the mark tests cost `O_{h₀}(D)` honeycomb
steps, including an extra step for reading the actual absences. Thus
the three marks distinguish the two arrays at this radius in each
observation. Finally choose increasing cutoffs as in Section 10.13,
including the upper and lower radius errors among the finitely many
conditions at each slope. This proves both asymptotics. ∎

### 10.15. Recovering triples from two separate histograms

**Theorem 13.** For every `N`, the two oriented graph-ball histograms
of a mosaic and its complement at radius `⌈14N/19⌉+2` determine all
the point triple counts of Section 10.9. No matching of the roots or
assumption on a local limit is required. For prime `N` this determines
the mosaic up to translation. For `N=pᵉ` with `p` odd, add
`2⌊2N/(3p)⌋` to the radius for recovery.

**A geometric criterion.** For three positions in the real unit
torus choose lifts `Pᵢ` and a junction `z` in the plane. Write

```
hᵢ = H₀(Pᵢ−z),      dᵢ = d(Pᵢ−z),      sᵢ = hᵢ+dᵢ.
```

For `r=14/19` there is always a choice satisfying

```
max_{i<j} (sᵢ+sⱼ) ≤ 4r,       Σ hᵢ + max dᵢ ≤ 4r.           (10.1)
```

We prove the criterion below. Its two expressions allow the longest
pair of arms to change when the graph is complemented.

**Reading a word.** Multiply the lifts and junction by `N`, using the
given integer positions. Round the junction to a nearest centre in
`d` at cost at most one by the unit hexagon tiling. Since `H₀≤4d/3`,
the two left sides of (10.1) increase by at most `14/3` and `5`,
respectively. We can therefore use `4rN+5` on both right sides.

Start **all three arms at the same vertex**, the `e₁` neighbour of
the rounded junction. End each arm at the `e₁` neighbour of its
endpoint. By a rotation and possibly a reflection write its centre
displacement as `(x,y)` with `x≥y≥0`. Use `x−y` honeycomb moves of
two steps along the image of `A` in the original coordinates, followed
by `3y` straight triangular steps along the corresponding image of
`e₂`. The starting offset `e₁` need not transform under the symmetry:
from either surviving colour every one of `±A,±B,±(A−B)` is available
in two honeycomb steps, and a straight segment of three steps visits
each colour once among its three new vertices. Thus the unmodified
walk has length `2x+y=dᵢ` and visits exactly `y=hᵢ−dᵢ` colour-zero
sites, using the norms after rounding. There is no restriction on the
length of an arm.

Prescribe a binary word on the three endpoints and all the visits,
identifying variables equal modulo periods. For every occurrence of
the word, replace missing visits by the three-step bypasses. In the
two graphs the resulting lengths `lᵢ,l′ᵢ` satisfy

```
lᵢ+l′ᵢ = sᵢ,                 dᵢ ≤ lᵢ,l′ᵢ ≤ hᵢ.
```

Let `D,D′` be the maximum sums of lengths over pairs of distinct
arms, one maximum per graph. If the same pair realizes both maxima,
their sum is bounded by the first expression in (10.1). Otherwise
one arm occurs twice and contributes `hᵢ+dᵢ`; each of the others
contributes at most its honeycomb length. The second expression
therefore gives the bound. Regard the three walks as an abstract
tree joined at their common start, allowing its image to intersect
itself. In the graph with smaller maximum the diameter is an integer
at most `2rN+5/2`, hence at most `2⌈rN⌉+2`. A middle vertex of a
longest path has distance at most `⌈rN⌉+1` from every tree vertex.

Use this vertex as root. All choices, including ties and the bypass
directions, are fixed for the prescribed word. Every endpoint and
every visit has an always-present neighbour on the tree. Test for
these neighbours within the smaller radius, then read the bits one
step farther. In a nonconstant word some actual absence in the
chosen graph forces the correct root colour. The offset of the
root from the first endpoint is fixed by the word. Thus every
occurrence supplies one root and each accepting root one occurrence.
Recover the two constant counts from the mass and total as in
Section 10.13. Summing out the visit bits gives the ordered triple
counts, including repetitions. For the larger alphabet of Section
10.11 include the letter entries in the prescribed word; their
neighbours are reached from the endpoint neighbours by at most
`2⌊2N/(3p)⌋` additional honeycomb steps. The reconstruction arguments
in Sections 10.9 and 10.11 apply.

**Proof of (10.1).** For fixed lift corrections the set of triples
admitting a junction is convex. In fact one can interpolate both
the triples and their junctions, since each left side is convex in
all these variables. This reduces the continuous claim to rational
tests on vertices. The following exceptional region resolves the
case where a lift must change inside a cell.

Suppose that, after a symmetry, reordering and lifting, the two
successive displacements `X=(x,y)` and `Y` both belong to
`B=[1/6,1/4]²`. If both displacements satisfy `4x+y≤20/19` and
`x+4y≤20/19` in their own coordinates, both have `H₀+d≤28/19`.
Indeed the forms `4x+3y,3x+4y` are nonnegative combinations of
the two tested forms with coefficient sum `7/5`. Put the junction
at the middle point. The second expression of (10.1) is then at
most the first. Otherwise, reversing the order and negating the
positions if necessary, and interchanging the coordinates if needed,
assume `4x+y≥20/19`. Use the lifts

```
0,    X−(1,0),    X+Y−(1,0).
```

For these lifts it suffices to test the four corners of `B` for `Y`
and the four vertices of the clipped box for `X`: `y=1/6,1/4` and
`x=(20/19−y)/4,1/4`. All sixteen tests pass.

Here are the other cells and the full verification procedure.
Move the first point to zero. The hexagon `d≤1` is a fundamental
region by Section 10.3. It consists of the twelve images of the
triangle `Δ` with vertices `0,(1/2,0),(1/3,1/3)` under rotations
`(x,y)↦(−y,x+y)` and reflection `(x,y)↦(y,x)`. By joint symmetry
start with the twelve products of `Δ` and one such image. In each
product of two triangles:

1. For each of the last two points try corrections from
   `{0,±(1,0),±(0,1),±(1,−1)}`. Accept if one pair of corrections
   gives junctions at all nine product vertices. The junction can
   vary between vertices.
2. From depth three onwards also accept if all vertices fall under
   the exceptional argument with a single ordering, rotation and
   integer shift of each displacement. Each coordinate must lie in
   one translate of `[1/6,1/4]` for the entire product.
3. Otherwise divide each triangle at its three edge midpoints and
   test the sixteen products recursively.

The first test accepts `3,51,1293,2895,3378,2700,576` products at
depths zero through six. The second accepts another 126 products.
There are no unresolved products. The integer verifier is
[`test_continuous_tree_bound`](../analysis/test_corridor_joint.py).
It scales coordinates by `6·19·2⁶` and retains rational junctions.
For clarity, to find a junction one may start at the centroid and
expand each violated maximum into an active linear inequality on
the junction. On its equality line project the centroid and clip to
previous half-planes. Repeat until a witness is found or abandon
that lift. Only the direct tests of (10.1) on proposed junctions
can accept a vertex. In particular, the proof needs no completeness
or numerical accuracy guarantee for a search procedure. This proves
(10.1) and the theorem. ∎

**Scope of the constant.** The criterion (10.1) itself cannot use a
smaller `r`. Take two successive displacements `(4/19,4/19)`. Every
other representative of either one costs at least `56/19` in `H₀+d`;
keeping both gives the same cost between the outer points. Apply
the triangle inequality through the junction. This shows a limit
of this criterion only. If `R₂(N)` denotes the analogue of `R(N)`
in Theorem 8 with the two histograms given separately, we have

```
21/29 ≤ liminf R₂(N)/N ≤ limsup R₂(N)/N ≤ 14/19
```

along primes, and also along odd prime powers with growing base.
The gap is `7/551`. The lower estimate holds along all integers;
the exact joint fraction remains open.

### 10.16. Periods with large least prime divisor

**Theorem 14 (triples of patches).** Let `N≥2`, let `p` be its least
prime divisor, and let `L≥1` be an integer with

```
C = ⌈N/L⌉² < p,                 R = 100L.
```

For an arbitrary finite-alphabet array on `Λ=(ℤ/Nℤ)²`, write `P_x`
for the word on `x+B_R`, with offsets retained. The counts of
`(P_x,P_{x+a},P_{x+b})` at all `a,b∈Λ` determine the array up to
translation. There is no assumption on its stabilizer.

**Application to mosaics.** In the following table each radius, **plus
`4R`**, suffices for recovery up to translation.

| Observation | Radius before adding `4R` |
|---|---:|
| One oriented graph-ball histogram | `2⌈2N/5⌉+1` |
| Two separate oriented graph-ball histograms | `⌈14N/19⌉+2` |
| One graph with `M` missing centres, `N≥7` | `⌈2N/3⌉+2+5⌈√M⌉` |
| Marked ambient triangular patches | `⌈2N/3⌉+2` |

Indeed the tests of Sections 10.9, 10.10 and 10.15 reach the
neighbours of three positions. From **each** such neighbour at most
`4R` further honeycomb steps reach the corresponding neighbours of
all entries of its square, since `2K≤4R` there. In the third row
apply the detour estimate only up to the original three neighbours.
For the last row use `d≤2K`. For two histograms include all the
square entries in the prescribed word before choosing the graph,
and sum out the visits afterwards. For one graph use the subset
tests and inclusion–exclusion of Section 10.11. Repeated coordinates
are single variables throughout.

Take `L=⌈N/⌊√(p−1)⌋⌉`. Then `C≤p−1` and `4R=O(N/√p)`. Hence on
**every** sequence with `p→∞` the sharp fraction for one histogram
and a prescribed pair of limits is `4/5`; the sharp fraction for
marked patches or under the triangular local-limit hypothesis is
`2/3`. For two histograms without that hypothesis the bounds
`21/29,14/19` continue to hold on every such sequence. This includes
periods having several distinct prime factors, with arbitrary
multiplicities. The additive bounds in Sections 10.9–10.11 and 10.15
remain better for primes and prime powers. For small `p` the present
finite bound can exceed the radius for reading the entire cell.

**Proof of Theorem 14.** First, a nonempty sum of fewer than `p`
complex `N`th roots of unity, with repetitions allowed, cannot
vanish. Here is the elementary cyclotomic argument. Write `N=qᵃm`
where `q` is prime and `q∤m`. Express each term as a product of
a `qᵃ`th root and an `m`th root. Collect by the exponent of a
primitive `qᵃ`th root to obtain a polynomial of degree `<qᵃ` over
the `m`th cyclotomic field. Its nonempty coefficients are nonzero
by induction on the number of prime factors, starting with `m=1`.
The minimal polynomial is
`1+X^(qᵃ⁻¹)+⋯+X^((q−1)qᵃ⁻¹)` by the cyclotomic degree formula
`φ(N)/φ(m)=φ(qᵃ)`. A nonzero multiple of this degree less than
`qᵃ` has at least `q` terms: its multiplier has degree below
`qᵃ⁻¹`, so the shifted copies do not overlap. This is impossible.

Use the vector of word indicators as in Section 10.11. For any two
candidates there is a common phase ratio `χ` on the union `S` of
the Fourier supports, multiplicative whenever both summands and
their sum are in `S`. This applies also to every linear combination
of the indicators, in particular to the indicator of a prescribed
restriction of a word. On any subgroup contained in `S` the ratio
is a character.

If some word occurs between one and `C` times, its indicator has
full Fourier support by the root-sum argument. Then `χ` is a
character on the whole dual group, giving a translation. Otherwise
every `B_R` word has a short period, by the rectangle argument in
Section 10.13. Use `b=12L` and the single and double centres of
that section. If all are double, continuation fact 1 already gives
recovery. In the remaining case all single centres have the same
primitive direction `e` up to sign, determined by the words.
Fix its sign. Set `E=⟨e⟩` and `Q=⌊L/‖e‖∞⌋`.

Consider the indicator of any occurring word on

```
U = ⋃_{−Q≤j≤Q} (je+B_b) ⊂ B_R
```

whose central `B_b` word is single. On a line through an occurrence,
the sequence of `B_b` words in steps of `e` has period at most `Q`,
by continuation fact 2. The `2Q+1` words specified on `U` determine
that entire two-sided sequence, including its least period `k`. In
particular `k` divides `N` and is the same at every occurrence. On
each line meeting the occurrence set, the starting positions form
**one coset of `kE`**: equality of those blocks is equivalent to
equality of the whole shifted sequences. There are at most `C` such
lines, because two occurrences in one small rectangle differ by a
short period of the central single word and hence by an element of
`E`. These arguments concern the periodic extension, including
lines crossing the cell boundaries.

It follows that this indicator has support exactly

```
S_k = (kE)⊥ = {ξ : k⟨ξ,e⟩ = 0 mod N}.
```

Off this subgroup each coset sum vanishes. On it the transform is,
up to normalization, `N/k` times a nonempty sum of at most `C`
roots, hence nonzero. Consequently `χ` on `S_k` is represented by
a translation `t_k` unique modulo `kE`. This also follows directly
by completing the primitive `e` to an integer basis `e,e′` of
determinant one: the first dual coordinate ranges over multiples
of `N/k` and the second is unrestricted.

For any two periods so obtained the ratios agree on
`S_k∩S_l=S_gcd(k,l)`. Thus the second coordinates of `t_k,t_l`
agree modulo `N`, and their first coordinates agree modulo
`gcd(k,l)`. The generalized Chinese remainder theorem gives a
single translation representing all these characters. After that
translation the two arrays have identical indicators for **all**
the selected `U` words. Hence the single centres coincide, together
with their `B_b` words. Fact 1 propagates this agreement through
each component of double centres from its boundary with the single
centres, exactly as at the end of the counting lemma. This proves
recovery. ∎

### 10.17. When sublinear patches suffice

Let `D₃(N)` be the least integer `R≥0` for which the data of Theorem
14 determine every binary array up to translation. Define `D₃⁰(N)`
by restricting the candidates to arrays with trivial translation
stabilizer on the torus.

**Theorem 15.** For every composite `N≥6` with least prime divisor `p`,

```
⌈N/(8p)⌉ ≤ D₃⁰(N) ≤ D₃(N) ≤ 100⌈N/⌊√(p−1)⌋⌉.
```

For odd prime powers `N=pᵃ`, `a≥2`, we have the stronger bounds

```
⌈(p−1)N/(4p²)⌉ ≤ D₃⁰(N) ≤ D₃(N) ≤ ⌊N/(2p)⌋.
```

Thus the two radii have order `N/p` on composite odd prime powers.
For primes both radii are zero.

Consequently, along any sequence `N→∞`, recovery from triples of
square words of some radius `o(N)` is possible for all arrays if and
only if the least prime divisor tends to infinity. The equivalence
holds also for full periods and for any alphabet with at least two
letters. The lower bound already uses binary arrays. The result does
not give indistinguishable graph balls at the recovery radii: the balls
can contain information beyond these triple counts.

**Proof.** Theorem 14 gives the general upper bound. Put `N=pm` and
fix an integer `0≤R<m/8`. We give two constructions. Throughout the
counts at specified relative offsets are sums over all translations
on the torus. By expanding products, equality of the sums for up to
three functions implies it for any linear combinations of those
functions and the constant one. Offsets may coincide.

**Separated representatives.** Suppose `p` is odd and divides `m`,
or `p=2` and `4` divides `m`. In the first case put `q=p`,
`r=(p−1)/2`; in the second put `q=4`, `r=1`. Work first on the torus
of side `n=pq`. Take

```
A = {(x,y): x∈X, y≡0 mod q},
B = {(x,y): y=r+q g(x mod q)}.
```

For `p=2,3` use `X={0,…,q−1}` and `g(i)=𝟙{i=0}`. For `p≥5`
list the residues `0,…,p−1` as `σ₀,…,σ_{p−1}`, first the evens
in increasing order and then the odds in decreasing order. Put
`X={ip+σᵢ:0≤i<p}` and let `g` interchange 0 and 1 and fix the
other residues. In all cases `X` contains one representative of each
residue modulo `q` and has no nonzero period. For the latter assertion
the interval case is immediate; for `p≥5` a nontrivial stabilizer
would contain the shift `p`, contradicting the distinct residues.
The cyclic differences `g(i+1)−g(i)` are nonconstant modulo `p`.

In either array below distinct marked sites are at maximum-norm
distance at least `r` on this torus. Between the two parts use the
vertical residues. For `p≥5` the cyclic gaps of `X` are at least
`p−2`, including the wrap, and points of `B` with equal height have
horizontal spacing at least `p`, since `g` is a permutation.

Compare the indicators of `A∪B` and `(A+(1,0))∪B`. The two parts
are disjoint. All products involving just one part have the same
sums. In a mixed product with one `A` factor, the other factors are
`q`-periodic in `x`. The representative property of each occupied
row of `A` or its shift gives the same sum.
With two `A` factors, translate the product to align them. The `B`
factor has one point in each column at the same residue of `y`
modulo `q`, also after the translation. The `A` factors are periodic
in `y` with period `q`. This proves equality through order three.

The projection of the support on `y mod q` is `{0,r}`. Its only
period is zero since `0<2r<q`. A translation from one array to either
must therefore take the `A` rows to the `A` rows, fixing the
horizontal shift to be zero within one array or one from the first
to the second. In the latter case preservation of `B` would require
the adjacent differences of `g` to be constant modulo `p`. In the former case
the unique point of `B` in each column fixes the vertical shift.
Thus both periods are full and the arrays are inequivalent.

Embed both supports by multiplication by `N/n`, leaving the other
sites zero. A translating vector must lie in this same sublattice.
The point sums still agree: for any nonempty product the offsets
must agree modulo `N/n` in both coordinates for a contribution, and
then the sum reduces to the smaller torus. For every `2R<rN/n`,
a square contains at most one marked site. This range includes
`R<m/8`, and for odd `p` gives the stronger lower bound in the
statement whenever `p²` divides `N`. Each nonempty word indicator is a
translated site indicator or zero, and the empty one is obtained by
subtraction. This proves the assertion for patches.

**Three sets of columns.** Otherwise, if `p∤m`, put `b=p` and
choose `d` from `m−1,m−2` so that `p∤d`. Here `m≥3`.
The only other case is `p=2`, `m≡2 mod 4`, `m≥6`; put `b=4` and
`d=m−4`. In both cases `b | N`, `b ∤ m`, `N/b>p` and
`⌊m/3⌋≤d<m`. Take, modulo `N`,

```
U = {(0,y): all y},
V = {(⌊m/3⌋+jm,y): 0≤j<p, y≡0 mod b},
W = {(⌊2m/3⌋+jm, jm+id): 0≤i,j<p}.
```

Compare `U∪V∪W` with `U∪V∪W′`, where `W′=W+(m,0)=W+(0,−m)`.
Their three kinds of nonempty columns have distinct sizes `N,N/b,p`.
The unique full column fixes the horizontal coordinate. The `V`
columns require a vertical shift divisible by `b`. Within any `W`
column the cyclic gaps are `d` repeated `p−1` times and one larger
gap `N−(p−1)d>d`. This fixes its vertical phase uniquely, so both
stabilizers are trivial and the shift `−m` between the two patterns
is incompatible with `V`.

In fact the example works for every `2R<⌊m/3⌋`. This includes our
range since `2R<m/4≤⌊m/3⌋` for `m≥6` and `R=0` for `3≤m≤5`. No patch
meets two kinds of columns. A patch meeting `W` contains at most one
of its points since its vertical gaps are at least `⌊m/3⌋` and its
columns have spacing `m`. Thus it suffices to compare products
of nonempty word indicators taken in the three individual fields.
The empty word again follows by subtraction.

Terms omitting `W` agree. Terms using `W` and at most one other
kind agree by a common translation: use `(0,−m)` with `U` and
`(m,0)` with `V`. Only terms with one factor from each kind remain.
The `U` word indicator is constant in `y`; the `V` word indicator
is `b`-periodic in `y`. The `W` word indicator is zero or a translated
point indicator. Within any column the multisets of `y mod b` for
`W` and `W′` agree: when `b=p`, `id` runs through all residues;
when `b=4`, `id≡im mod b` and `pm≡0 mod b`.
Consequently even these last products have equal sums column by
column, for all offsets. This finishes the construction.

**Upper bound for odd prime powers, including arrays with periods.**
Use `R=⌊m/2⌋`, so that `B_R` meets every residue class modulo `m`.
The pair counts determine the translation stabilizer `H`: a shift
belongs to it precisely when all paired letters agree. Pass to the
quotient `G=Λ/H`, dividing counts by `|H|`. The constant case is
immediate. Put `J=G[p]`, the subgroup killed by `p`. The vector of
word indicators restricted to any coset of `J` has no nonzero period
in `J`. Indeed `J` contains the image of `mΛ`, so the entries of
the words on this coset cover `G`. A period there would preserve
every original letter on `G`.

Write `D` for the dual group of `G`. The restriction of its characters
to `J` identifies `D/pD` with the dual of `J`, of dimension one or
two over the prime field. As in Section 10.11 the phase ratio `χ`
on the common support is multiplicative on supported sums and satisfies
`χ(jξ)=χ(ξ)ʲ` for every unit `j` modulo the order of `ξ`, with
`χ(ξ)` a root of unity of that order or a divisor of it. The same
argument applies at every positive power of the odd prime.

If `D` is cyclic, the support contains a generator, since otherwise
the word vector has a period. Its ratio defines a character agreeing
with `χ` outside `pD`. In rank two the support modulo `pD` meets at
least three directions by the coordinate-unit-vector argument of
Section 10.11 on a coset of `J`. Choose supported `ξ,η,ζ` in three
such directions. Any two generate `D`: modulo the subgroup they
generate the quotient equals its own multiple by `p`, hence vanishes.
Write `ζ=aξ+bη`; both coefficients are units. For any relation
`cξ+dη=0`, both `c,d` are divisible by `p`. Using the representations
`(a,b)` and `(a+c,b+d)` for `ζ` gives
`χ(ξ)ᶜχ(η)ᵈ=1`. Therefore the prescribed phases on `ξ,η` define a
character of `D`, even when the two cyclic subgroups intersect.
It agrees on `ζ` and on every supported frequency outside `pD` by
using the two directions different from its own.

After the corresponding translation the difference of the word
vectors is constant on each coset of `J`, because only frequencies
in `pD` remain. A nonzero difference of coordinate unit vectors
specifies both vectors, forcing a constant word on that coset,
which was excluded above. This proves recovery. The argument includes
odd primes with `R=0`; for `N=2`, the supported nonzero frequencies
span the dual of the quotient and the multiplication rule determines
the signs on their span from any supported basis (rank at most two).

Along a subsequence with bounded least prime divisor the lower bound
is a positive fraction of `N`. Theorem 14 supplies sublinear radii
in the converse direction. ∎

The direct finite checks in
[`test_corridor_patch_obstruction.py`](../analysis/test_corridor_patch_obstruction.py)
sort the three actual square words over every origin for each pair of
shifts, including the empty words. They also check the stabilizers
and the case split. These examples impose no separation of percolation
thresholds.

### 10.18. The order of the patch radius for all composite periods

**Theorem 16.** Let `N≥6` be composite, `p` its least prime divisor.
For the ordered triple counts of Theorem 14,

```
⌈N/(8p)⌉ ≤ D₃⁰(N) ≤ D₃(N) ≤ min(⌊N/2⌋, 100⌈2N/(p−1)⌉).
```

The upper bound holds for every finite alphabet, with arbitrary
translation stabilizer. Thus the two radii are both of order `N/p`
with absolute constants. In all four rows of the table in Section
10.16 one may use the new upper bound in place of `R`, giving an
additive cost `O(N/p)` even for periods with many prime factors.
The lower estimate is for triples of patches only.

The main point is to use a word occurring fewer than `p²/4` times.
Such a word can have vanishing Fourier coefficients. We show that
at most one prime needs a separate argument, then use the two
coordinates at that prime.

**Phase rule for odd periods** ([Keleti–Kolountzakis, Lemma 2.11](https://arxiv.org/html/math/0603415v1#S2.Thmtheorem11)). Keep the vector of word indicators,
its support `S` and the common ratio `χ` of Section 10.16. For odd
`N`, if `ξ,jξ∈S` then

```
χ(jξ) = χ(ξ)ʲ,             χ(ξ)^ord(ξ) = 1.                    (10.2)
```

Indeed, if `n=ord(ξ)`, the ratio lies in the `n`th cyclotomic field.
Its automorphism of exponent two sends the ratio to its square by
the triple identity. Iteration gives a root of unity of odd order.
This order divides `n`: adjoining a primitive root of any odd order
`d` not dividing `n` would increase the degree from `φ(n)` to
`φ(lcm(n,d))`. Galois conjugation now gives (10.2) for units modulo
`n`. Every residue modulo odd `n` is a sum of two units: choose the
first summand to avoid zero and the given residue modulo each prime
and apply CRT. This gives (10.2) for every supported multiple.

**Lemma (a sparse word).** Suppose `N` is odd, `R≥⌊N/(2p)⌋` and a
word has occurrence set `E` of size `0<K<p²/4`. Then the triples
determine the array up to translation.

**Proof.** For each prime `q|N` with `q∤K`, the entire `q`-primary
subgroup of the dual belongs to `S`. A zero of the transform of
`1_E` there would be a vanishing sum of `K` roots of `q`-power
order, so `q|K` by the cyclotomic polynomial at one. Translate the
second array to make `χ=1` on each of these subgroups, independently
by CRT. For any supported frequency its projection onto a primary
subgroup is an integer multiple of it. Thus (10.2) removes the
corresponding prime part of its ratio. At most one prime `r|N` can
divide `K`. If none does, we are done.

Write the position group as `P×B` where `P=(ℤ/rᵃℤ)²` is the full
`r`-primary group. Denote frequencies by `(t,w)∈P̂×B̂`, and write
`S_w={t:(t,w)∈S}`. Put `J=P[r]`, the subgroup killed by `r`.
Call `t` primitive if its restriction to `J` is nonzero, and call
the line of that restriction in the two-dimensional dual of `J`
its direction. Equivalently reduce the two frequency coordinates
modulo `r`. Two primitive elements in different directions form a
basis of `P̂` over `ℤ/rᵃℤ`. For units `c` modulo `rᵃ` and `d` modulo
the exponent of `B`, the support and ratios obey

```
t ∈ S_w   ⇒   ct ∈ S_{dw},       χ(ct,dw) = χ(t,w)ᶜ.          (10.3)
```

This follows by combining the two units via CRT, since the remaining
phase has `r`-power order. Whenever `t∈S_0∩S_w`, (10.2) also gives
`χ(t,w)=χ(t,0)` by projection. In particular if `S_0=P̂` the result
follows by translating on `P`. Assume henceforth that `S_0≠P̂`.

For each `w` consider the complex function

```
f_w(x) = Σ_{y:(x,y)∈E} conjugate(w(y)),       x∈P.
```

Its Fourier support is contained in `S_w`. Some nonempty fibre over
`x` has size less than `p`: otherwise fewer than `p` points of `P`
carry the projection of `E`. A nonempty vanishing sum of roots of
`r`-power order requires at least `r` **distinct** roots, by grouping
exponents as in Section 10.16. Thus every pure `P` frequency would
belong to `S_0`. The short fibre and the root-sum argument of
Section 10.16 give `f_w≠0` for every `w`. Its support has size at
most `K<r²/4`. In particular it cannot be constant on every coset
of `J`, each of size `r²`; some primitive frequency occurs for each
`w`.

We record three consequences.

1. Suppose the primitive frequencies of `f_w` have at most two
   directions. For **each** such direction let `H≤J` be its kernel,
   a group of order `r`. Then `H⊥⊂S_0`, with the annihilator taken
   in `P̂`. To see this, restrict to a coset of `J` on which that
   direction occurs. Such a coset exists by Fourier inversion on
   the cosets. In coordinates of the two directions the restriction
   is `A(i)+B(j)`, with, say, `A` nonconstant. Two rows whose
   difference is a nonzero constant have at least `r` nonzero
   entries between them. One coset of `H` therefore contains at
   least `r/2` points of the projection of `E`. At any frequency
   annihilating `H` these supply at least `r/2` identical roots in
   the pure transform of `1_E`. Cancellation would require the
   same multiplicity at all `r` roots in this cycle, by the prime
   power cyclotomic polynomial. This would give `K≥r²/2`.
2. If `f_w` is invariant under `H≤J` of order `r`, then
   `H⊥⊂S_w`. On each nonzero coset choose the fibre of least size.
   Its character sum gives the common value there. The sum of the
   chosen sizes is at most `K/r<p`. At a frequency in `H⊥` the
   transform, divided by `r`, is therefore a nonempty sum of fewer
   than `p` roots of order dividing `N`.
3. If `S_w` meets at least three primitive directions, the ratios
   `χ(t,w)` for primitive `t∈S_w` agree with one character of `P̂`.
   Prescribe it on two supported basis elements; their ratios have
   order dividing `rᵃ`. Any element of a third direction is a sum
   of unit multiples of the two. Take the other frequency coordinate
   of each summand to be `w/2` in (10.3), and use the triple
   identity. Now use two directions different from the direction
   being tested, as in Section 10.11. Moreover this character
   agrees with `χ(t,0)` on every primitive `t∈S_0`: use the same
   expansion with outside coordinates `w,−w`.

**Two or more directions at zero.** We may normalize all primitive
ratios on `S_0` to one. With three directions use consequence 3.
With exactly two, consequence 1 for `f_0` gives `H⊥⊂S_0`. Translate
to normalize this subgroup, then normalize a transverse primitive
`b∈S_0` by a translation in `H`. Indeed `rb∈H⊥` forces its remaining
ratio to have order dividing `r`. Each `t∈S_0` outside `H⊥` differs
from a unit multiple of `b` by an element of `H⊥`, proving the
normalization. We used here that a character of a subgroup extends
to the finite abelian group, equivalently the restriction map from
the dual is surjective by the annihilator size formula.

For any `w` with three or more directions in `S_w`, consequence 3
and a pure basis give the desired ratios on its primitive elements.
With at most two, consequence 1 and projection already treat every
direction occurring in `f_w`, including every primitive lift of
that direction in `S_w`. If only one direction occurs in `f_w`,
it is invariant under the kernel `H` of that direction. By
consequences 1 and 2, `H⊥` lies in both `S_0` and `S_w`, with
ratios one: in the pure subgroup its primitive elements generate
it. Take any transverse primitive `b∈S_0`. For `t∈S_w` transverse,
write `(t,w)=(cb,0)+(t−cb,w)` with `c` a unit and `t−cb∈H⊥`.
This completes the primitive comparisons.

Only frequencies annihilating `J` can remain in the difference of
the word vectors. Thus the difference is constant on each coset of
`J`. A nonzero difference specifies both coordinate unit vectors,
so the word would be constant on that coset. The square of offsets
meets every class modulo `N/r` in both coordinates, and
`J=(N/r)Λ`. Hence constancy on a single coset would make the
original array invariant under `J`, forcing `r²|K`, a contradiction.

**One direction at zero.** Now `S_0=H⊥` for its kernel `H`, by
consequence 1. Normalize the ratio on this subgroup to one. Fix a
generator of `H` and let `u(t)∈𝔽_r` record the exponent of the
restriction of `t` on that generator. For a fixed `w`, two elements
of `S_w` with equal `u` have equal ratios by subtracting a pure
element of `H⊥`. A ratio with `u=0` is one by projection. If a
nonzero `u` occurs, all nonzero values occur by (10.3), and

```
χ(t,w) = exp(2πi λ_w u(t)/r)        for some λ_w∈𝔽_r.
```

Indeed the unit `1+r` preserves `u`, so each such ratio has order
dividing `r`; then use all units in (10.3). In particular
`λ_{−w}=λ_w`.

For each `w` we have the following alternative:

* `H⊥⊂S_w`, or
* `S_w` contains at least four distinct directions transverse to `H`
  (that is, `u≠0`).

In fact `f_0` is constant on cosets of `H`, so the support of
every `f_w` lies on at most `K/r<r/4` such cosets. If `f_w` is
invariant under `H`, apply consequence 2. Otherwise on some coset of
`J` there is a nonzero Fourier component along `H` at a nonzero
frequency. As a function of the parallel lines on this coset, this
component vanishes on three consecutive lines, since fewer than
`r/4` lines are occupied. It must have at least four frequencies:
three or fewer distinct exponentials vanishing at three consecutive
arguments have zero coefficients by Vandermonde inversion. With
the same nonzero frequency along `H`, the four distinct transverse
frequencies give four distinct directions. Restriction to a coset
uses only reductions of elements of `S_w`.

To see that all defined `λ_w` agree, take any two indices `w₁,w₂`
with slopes and put `w₃=w₁+w₂`. If `H⊥⊂S_{w₃}`, use (10.3) to
give the first two summands opposite nonzero `u` values. Their sum
has ratio one, so `λ₁=λ₂`, where the subscripts denote the three
indices. Otherwise the third index has four transverse directions.
If each of the first two contains `H⊥`, apply the preceding argument
to `w₃,−w₁` and to `w₃,−w₂`. In the remaining case at least one of
the first two has four transverse directions. Choose transverse
`t₁,t₂` there and at the other index in distinct directions. Choose
two different transverse directions at the third index avoiding
both chosen ones. In each write a supported representative as
`ct₁+dt₂` with both coefficients units. Using (10.3) gives

```
c u(t₁)(λ₁−λ₃) + d u(t₂)(λ₂−λ₃) = 0    in 𝔽_r.
```

The two coefficient pairs are independent modulo `r`, so both
differences vanish. A single translation in `H` removes this common
slope. All ratios are now one, also when no slope was needed. This
proves the lemma. ∎

**Completion of Theorem 16.** The lower bound is Theorem 15. Reading
the whole cell proves the `⌊N/2⌋` bound, sufficient also when `p=2`.
For odd `N` use `m=(p−1)/2`, `L=⌈N/m⌉`, `R=100L`. With
`C=⌈N/L⌉²≤m²<p²/4` any word with multiplicity between one and `C`
is covered by the lemma. Otherwise apply the continuation argument
of Theorem 14. The only place still requiring a short root sum is
the count of lines meeting an occurring `U` word with a single centre.

Each such line contains `N/k` occurrences. In one small rectangle
all occurrences differ by integer multiples of the primitive `e`;
these multiples must be divisible by `k` by the single-coset property
and `k|N`. Thus a rectangle contains at most
`1+L/(k‖e‖∞)≤2L/k` occurrences. The number of lines is at most

```
2CL/N ≤ 2m + 2m²/N < p,
```

since `N≥p²`. This restores the exact supports `(kE)⊥` of Section
10.16, where `E` there denotes the line subgroup. The common
translation and continuation proof now applies without change. ∎

### 10.19. The exact radius for odd prime powers

**Theorem 17.** If `N=pᵃ` for an odd prime `p` and `a≥1`, set `m=N/p`.
Then

```
D₃⁰(N) = D₃(N) = ⌈⌊m/2⌋/2⌉ = ⌊(m+1)/4⌋.                    (10.4)
```

The upper bound holds for every finite alphabet. In fact it suffices
to record the ordered joint counts at three translates of the square
when we specify at most two entries per translate and at most **five**
entries in total. The choices of entries can differ among the three
translates. The lower bound holds for the full square words, already
on binary arrays with trivial stabilizer.

**A difference criterion.** Let `E⊂Λ` be a nonempty set of offsets.
For the upper bound the only requirement on the shape is

```
E−E + mΛ = Λ.                                                (10.5)
```

We can translate `E` to contain zero. The point pair counts determine
the common translation stabilizer `H` of any two candidates. Pass as
in Section 10.17 to `G=Λ/H` and divide counts by `|H|`. We use the
same notation for offsets and their images. Exclude the trivial
group. Put `J=G[p]` and write `D` for the dual of `G`. Since `mΛ`
maps into `J`, every two cosets of `J` can be met simultaneously by
one translate of `E`. Call a frequency primitive if it is outside
`pD`, so that its restriction to `J` is nonzero.

Use the channels consisting of the indicators of all prescribed
single entries and all prescribed pairs of entries of `E`. The
two-channel counts determine the common support and ratios `χ` by
Section 10.11. The triple identity applies whenever at least one of
the three frequencies is supported by a single-entry channel, since
the other two channels specify at most four more entries. The
supports of singles and pairs are separately closed under unit
multiples, by rationality. On any frequency supported by a single,
the proof of (10.2) gives the power rule for unit multiples and the
order bound using just singles.

The single-entry frequencies generate `D`, by absence of a period
on `G`. In rank one take a supported generator. Its ratio gives a
character, and all primitive frequencies are unit multiples of this
generator. In rank two choose single-entry frequencies `ξ,η` with
independent restrictions to `J`. We claim there is a supported `ζ`
in a third direction, allowing a pair channel for `ζ`. If singles
alone do not give one, choose coordinates on `J` dual to the first
two directions. On each coset the coordinate unit vector of the
original letter has the form `A(i)+B(j)`. By the argument of
Section 10.11 it depends on at most one coordinate. Both types of
nonconstant coset occur, since otherwise a nonzero element of `J`
would be a period. Use (10.5) to meet one of each type in one
translate of `E`. On that coset of starting points the ordered pair
of the two entries depends nontrivially on **both** coordinates.
Its coordinate unit vector cannot have the form `A(i)+B(j)`.
Restriction to a coset uses only reductions of supported frequencies.
This proves the claim.

Write `ζ=cξ+dη`. Both coefficients are units. Exactly as in Section
10.17, comparing this representation with the one obtained by adding
any relation on `ξ,η` shows that their ratios define a character
of `D`. Indeed the coefficients in a relation are divisible by `p`,
and both summands in either representation are supported singles.
The same argument with unit multiples of `ζ` gives agreement with
the character on all those multiples. For any remaining primitive
frequency use two of the three directions different from its own.
It is a sum of unit multiples of the corresponding two generators,
at least one of which is supported by a single. Thus the allowed
triple identities give agreement on every primitive frequency.

Translate the second array by the resulting character. For each
ordered pair of offsets the difference of the two vectors of pair
indicators is constant on each coset of `J`, because its Fourier
support is in `pD`. A nonzero difference of coordinate unit vectors
determines each vector, forcing the ordered pair to be constant
there in the first array. Choose a coset on which the original
letter varies; such a coset exists since `J` is nontrivial and
there are no periods. Pair this coset with **any** other coset
using (10.5). The first entry varies as the starting point runs
over its coset, so the difference must vanish. The second entry
then agrees throughout the chosen other coset. Repetition of an
offset is allowed. This proves recovery. For the square `B_R`,
`B_R−B_R=B_{2R}` covers the residues modulo `m` precisely when
`2R≥⌊m/2⌋`. This proves the upper bound in (10.4).

**A construction with a diagonal period.** More generally let
`N=p²t`, `p≥2`, `t≥1` integers, `m=pt`, `d=⌊m/2⌋`. Work modulo `N`.
Put

```
X = {i(m−t) : 0≤i<p},            g(k) = k + ⌊k/p⌋  mod p,
A = X × {0,m,…,(p−1)m},          B = {(kt,d+m g(k)) : 0≤k<p²}.
```

The function `g` is periodic modulo `p²`, with `g(k+p)=g(k)+1`.
Compare `A∪B` with `(A+(t,0))∪B`. The marks of `A` can be recognized
as those with another mark `m` units directly above; `B` has one
point in each occupied column and a different vertical residue
modulo `m`. The cyclic gaps of `X` have one unique largest member,
so the first part has no horizontal period. A translation between
the arrays would have horizontal component `t` and vertical component
a multiple of `m`. Preservation of `B` would make `g(k+1)−g(k)`
constant modulo `p`, impossible by summing `p` increments. Within
either array a period must have horizontal component zero, and then
`B` forces vertical component zero. Thus the periods are full.

All point counts through order three agree. In the expansion into
the two disjoint parts this is immediate for unmixed terms. With
one `B` factor, fix the horizontal summation coordinate and sum
vertically. The other factors are `m`-periodic in height. The occupied
columns of `B` are `tℤ` modulo `N`, and the height in each is `d`
modulo `m`. Thus aligning the `A` factors by the horizontal shift
`t` preserves the sum. With one `A` and two `B` factors, take the
`A` offset to be zero. For fixed horizontal coordinate sum the
product of the `B` factors over heights in `mℤ`. This sum is
`m`-periodic in the horizontal coordinate because `(m,m)` is a
period of `B`. Both `X` and `X+t` represent every multiple of `t`
modulo `m` once, giving the same total.

Distinct marks in either array have cyclic maximum distance at least
`d`. Between the two parts use the vertical residues. Within `A` use
the gaps of `X`, all at least `m−t`. Within `B` distinct heights differ
by at least `m`. At equal height, two indices at positive cyclic
separation `j<p−1` are impossible: `g(k+j)−g(k)` is `j` or `j+1`
modulo `p`. Thus the horizontal gap is at least `(p−1)t=m−t`.
When `2R<d`, each square contains at most one mark. Every nonempty
word indicator is zero or a translated point indicator, and the
empty word follows by subtraction. This proves the lower bound
`D₃⁰(N)≥⌈d/2⌉` whenever `p²|N`. Taking `t=p^(a−2)` for `a≥2`
completes (10.4); the prime case has radius zero. ∎

**Graph consequence.** For odd prime powers use the `K` ball of
integer radius `v=⌈⌊2m/3⌋/2⌉` for `E`. Its difference set is the
`K` ball of radius `2v`, by splitting shortest walks in the six
centre directions. Section 10.11 gives (10.5). In each row of
Section 10.16 the extra graph radius can thus be taken to be

```
2⌈⌊2N/(3p)⌋/2⌉.
```

Use the original three neighbour tests and then at most `2v`
honeycomb steps to any offset neighbour. This includes the graph
with `M` deletions for `N≥7`: the detour estimate is needed only
for the original three neighbours. The lower construction concerns
the data of patch triples and places no restriction on what else
an oriented graph ball can reveal. Finite controls, including the
twist at `p=3`, are in
[`test_corridor_patch_exact.py`](../analysis/test_corridor_patch_exact.py).

### 10.20. How many prescribed entries are necessary?

For a finite alphabet, count translations at which the letters at
specified offsets have specified values. Let `k(N)` be the least
order through which these counts determine every array on
`Λ=(ℤ/Nℤ)²` up to translation, allowing arbitrary offsets. For a
binary array it suffices to count all-one patterns, by expanding each
factor `1−f`. Repeated offsets can be merged. If one counts copies
of an unlabelled subset up to translation instead, multiply its
multiplicity by the size of its translation stabilizer to obtain the
translation count. Thus in the binary case this is the cumulative
set-reconstruction problem of [Pebody](https://doi.org/10.1017/S0963548303005807).

**Theorem 18.** For `N=pᵃ`, with `p` an odd prime,

```
k(N) = min(a+2,5).                                            (10.6)
```

The value is the same for binary arrays with trivial stabilizer.
The upper bound holds for any finite alphabet and still holds if the
specified offsets have to lie in three translates of **any** shape
satisfying (10.5), at most two entries per translate. In particular
both the minimum radius (10.4) and the minimum order (10.6) can be
attained at once. For `a=2` just one of the three translates needs
to carry a pair.

**Upper bound.** The cases `a=1` and `a≥3` follow from Sections
10.17 and 10.19 respectively. Suppose `a=2`. Use `G,J,D` as in
Theorem 17. We explain the phase argument with at most one pair
channel and two singles. For any primitive frequency supported by a
single, the single-channel phase obeys (10.2). In rank one a
supported generator and (10.2) settle every supported single, so
assume rank two.

Choose `ξ,η` supported by singles and independent modulo `pD`.
As in Section 10.19 there is a third direction `ζ`, supported by a
single or by a pair in the first array. Write `ζ=cξ+dη` with both
coefficients units. The joint counts of the two singles at `cξ,dη`
and the channel at `−ζ` determine the coefficient of that channel
in the second array from the phases of the two singles. In particular
it is nonzero, and its ratio is `χ(ξ)ᶜχ(η)ᵈ`. Comparing representations
as in Section 10.19 gives a character on `D`; the same calculation
works for all unit multiples of `ζ`. Using two of the three directions
different from the one under consideration now fixes every supported
primitive **single**. This uses at most one pair even when `ζ` is
needed. Translate so that these phases are one.

If singles supply three directions, write **any** primitive frequency
as the sum of two supported singles in different directions. Equality
of the two-single and one-pair triple products gives equality of all
primitive pair coefficients, including zeros. The last coset argument
of Section 10.19 proves recovery.

Suppose then that singles supply only two directions. It remains
to compare single coefficients on `pD`. If this group has dimension
at most one over `𝔽_p`, it is zero or is generated by one of
`pξ,pη`. Every supported element of `pD` is then a multiple of the
corresponding `ξ` or `η` and has the required phase by (10.2).
Otherwise `D` is free of
rank two over `ℤ/p²ℤ`, with basis `ξ,η`. Some primitive single must
lie outside `⟨ξ⟩∪⟨η⟩`. Indeed, in the contrary case Fourier inversion
in the dual position coordinates gives the vector of letter indicators
the form

```
A(x) + B(y) + C(x mod p,y mod p).
```

The coefficients at `ξ,η` imply that `A` varies on some residue of
`x` modulo `p` and `B` varies on some residue of `y`. On the product
of these two residues the vector would vary in both coordinates,
impossible for a sum of separate functions taking values among
coordinate unit vectors: the difference of two unequal rows would
be a fixed nonzero difference of unit vectors, fixing both rows.

Interchange the basis elements if necessary and multiply the additional
frequency by a unit to obtain a supported `ξ+pbη` with `b` nonzero
modulo `p`. Every `puξ+pvη` with `v≠0 mod p` is a sum

```
(pu−j)ξ + j(ξ+pbη),             jb ≡ v mod p.
```

Both summands are supported singles with known phase. The single
triple identity fixes the phase of the sum whenever supported. For
`v=0 mod p` use (10.2) directly. This proves the four-entry bound.

**Lower bounds.** For `a=1` take the triangle `0,e₁,e₂` in torus
coordinates and its negative. They have the same difference counts.
The triangle has no nonzero period and no centre of symmetry: either
would force collinearity. For `a=2` the construction of Section 10.19
with `t=1` has equal counts through order three.

For `a≥3` first take `N=p³`. In the following sets `i,j` run
independently over `0,…,p²−1` subject to the displayed restrictions.
Define
three sets in distinct residue classes modulo `p`:

```
A   = {(pi,pj)   : 0≤i<p},
B   = {(1+pi,pj) : 0≤j<p},
C_l = {(pi,1+pj) : i+j ≡ l mod p},         l=0,1.
```

Compare `F_l=A∪B∪C_l`. Both have `3p³` points. A translation from
either set to either one must preserve the triangle of residues, so
has both components divisible by `p`. Preservation of `A` forces the
horizontal component to vanish, since a proper nonempty interval in
a cyclic group has trivial stabilizer. Preservation of `B` forces the
vertical component to vanish. This proves both full period and
inequivalence.

Expand a product of at most four translated indicators into terms
with specified parts. Terms using `C_l` have at most one `A` or at
most one `B`. In the former case translate all positions by `(p,0)`,
which takes `C_0` to `C_1` and preserves `B`. If there is one `A`
factor, sum over the horizontal coordinate in each residue class
modulo `p²` at fixed height. All other factors are constant there.
The lone `A` factor, before or after the shift, contributes exactly
once if its two residues modulo `p` match and zero otherwise.
The case of at most one `B` uses `(0,p)` and vertical sums. Thus all
counts through order four agree, with no restriction on the offsets.

For an explicit distinction let `d=p(p−1)`. The five offsets

```
(0,0), (1,0), (d,d), (d+1,d), (0,1)
```

have all-one counts `1,0` respectively. The triangle of residues
forces the translating vector to be `(pi,pj)`. The two `A` tests
force `i=0`, the two `B` tests force `j=0`, and the last test reads
`l`. For larger `a` multiply both sets and the five offsets by
`p^(a−3)`. Translate a nonempty pattern to contain zero. Any
contributing translation then belongs to this embedded subgroup,
and offsets outside it give zero counts in both sets. The period
and comparison statements follow unchanged. ∎

The two adjacent pairs in this last example fit in two squares of
the optimal radius even after dilation. For `p=3` the finite check
in [`test_corridor_patch_order.py`](../analysis/test_corridor_patch_order.py)
compares all `729³` ordered choices of the three relative offsets in
the fourth correlation, using symmetry in the first two and exact
integer counts. It also tests the distinguishing five offsets and
the four-entry calculation at prime squares. The classical unrestricted
question and the restriction to triples of local patches have different
data; neither lower bound implies equality of graph-ball histograms.

### 10.21. Unrestricted positions: powers of two and higher rank

For a finite abelian group `P`, let `k(P)` denote the order in
Section 10.20 with positions anywhere in `P`, uniformly over finite
alphabets. Write `k_set(P)` for its restriction to binary arrays.
In particular `k(N)` abbreviates `k((ℤ/Nℤ)²)`. We give the upper
arguments explicitly to indicate where the alphabet matters.
[Pebody](https://doi.org/10.1017/S0963548303005807) evaluates the
multiset reconstruction number for finite abelian groups. This also
bounds the order for prescribed letters (Section 11). The lower constructions
below use subsets with trivial translation stabilizer.

**Theorem 19.** Let `p` be any prime and `r≥2`.

1. On the square torus of side `2ᵃ`, `k_set=k` equals `2,4,5` for
   `a=1,2,≥3`, respectively. For `a≥2` the binary lower bounds hold
   with trivial stabilizer. For triples of full square words,
   `⌈N/8⌉ ≤ D₃⁰(N) ≤ D₃(N) ≤ N/4` for `N=2ᵃ`, `a≥2`.
2. Every abelian `p`-group of rank `r` has `k(P)≤2r+1`. For
   `P=∏ᵢ ℤ/p^{aᵢ}ℤ`, equality holds already for `k_set(P)` if

   ```
   aᵢ ≥ 2 for all i,           ∏ᵢ p^(aᵢ−2) ≥ r+1.              (10.7)
   ```

   This includes all `aᵢ≥3`, even for `p=2`.
3. On `P=(ℤ/p²ℤ)ʳ` the upper bound improves to `2r`. It is attained
   by subsets if `p≥r+1`, and also if `r=p=2`.

**Four entries and powers.** Divide out the common translation
stabilizer, putting `D` equal to the dual of the quotient. A single
channel prescribes one letter. Write `S` for the union of their
Fourier supports. Pair counts give a common phase ratio `χ` as in
Section 10.11. For any zero-sum list of supported frequencies of
length at most the available order, the product of their ratios is
one. Indeed, Fourier transform the counts in the relative offsets,
choosing at each frequency a channel with a nonzero coefficient.
This also allows repeated frequencies; coincident *positions* in the
original counts can always be merged or give an inconsistent pattern.

For odd `p`, (10.2) applies. For `p=2` and `ξ∈S` of order `n>1`,
every odd multiple belongs to `S` by rationality. Using four entries,

```
χ((j+2)ξ) = χ(jξ) χ(ξ)²                  (j odd).
```

Start at `j=1` and go around the cycle. This gives the power rule on
odd multiples and `χ(ξ)ⁿ=1`. Any supported even multiple is a sum of
two odd multiples, giving its power rule as well. The fourth entry
here can be at any offset.

**The rank bound.** Let `d=dim(D/pD)≤r`; the constant case is
immediate. Choose supported `ξ₁,…,ξ_d` forming a basis modulo `pD`.
They generate `D`, since `S` has trivial annihilator and the quotient
by their span equals its own multiple by `p`. For every relation
`Σ cᵢξᵢ=0`, all `cᵢ` are divisible by `p`. Write each nonzero term
as `ξᵢ+(cᵢ−1)ξᵢ`, a sum of two supported unit multiples. The product
identity with at most `2d` entries shows that assigning `χ(ξᵢ)` to
these generators defines a character of `D`. Translate to remove it.

Any frequency is a sum of at most `2d` supported multiples with
known phase: use one term for a unit coefficient, two for any
nonzero nonunit. One more entry now fixes the phase of the frequency
itself whenever supported. This proves the upper bound `2r+1`. Up
to here the same argument works for rational channels with the
corresponding product correlations.

**Subsets attaining the rank bound.** In (10.7) put `hᵢ=p^(aᵢ−2)`.
Use `r+1` distinct classes modulo the `hᵢ`, with representatives
`b⁽⁰⁾,…,b⁽ʳ⁾`. Inside class `b` write a point as
`xᵢ=bᵢ+hᵢzᵢ`, `0≤bᵢ<hᵢ`, `zᵢ∈ℤ/p²ℤ`. In class `b⁽ⁱ⁾`
mark the set `A_i` given by `0≤z_i<p`, leaving
all other coordinates free. In class `b⁽⁰⁾` mark
`C_l={Σ zᵢ≡l mod p}`. Compare the unions for `l=0,1`.

Translations permute whole classes and induce translations in the
internal coordinates. The stabilizers within a class distinguish
the parts: `A_i` has stabilizer `{z_i=0}` and `C_l` has stabilizer
`{Σ zᵢ≡0 mod p}`. Thus a translation between either two unions must
fix the classes of all the `A_i`. It belongs to the internal group,
where the intersection of these stabilizers of the `A_i` is zero.
Both sets have full period and they are inequivalent.

In the expansion of a product through order `2r`, any term involving
the diagonal has at most one occurrence of some `A_i`. Shift the
summation variable by `hᵢeᵢ`, taking `C₀` to `C₁` and preserving all
other parts except `A_i`. In case of a single `A_i` factor sum first
over `x_i` in each class modulo `phᵢ`. All other factors are constant
there. For that one factor there is precisely one choice among the
`p` lifts if its class modulo the `hᵢ` matches, and none otherwise,
both before and after the shift. Hence the counts agree. This proves
the lower bound even when individual exponents differ.

**The square of the prime.** Use the rank argument with `2r` entries.
If `d<r` we are done. Every supported primitive frequency has at
least one unit coefficient, hence has known phase. Frequencies in
`pD` are generated by the `pξᵢ`; if `dim pD<r` take a basis among
these to finish with at most `2(r−1)+1` entries. Otherwise `D` is
free of rank `r` over `ℤ/p²ℤ` with the indicated basis. Only
`γ=Σ puᵢξᵢ` with all `uᵢ` units still needs attention.

There is a supported primitive `ζ` outside the union of the `r`
cyclic coordinate subgroups. Otherwise the vector of letter
indicators in dual coordinates would be
`Σ Aᵢ(xᵢ)+C(x mod p)`. Each `Aᵢ` varies on some residue class
because `ξᵢ` is supported. Fix two such residues and the remaining
coordinates. Independent variation in two coordinates contradicts
the coordinate-unit-vector argument in Section 10.20. This step
uses the alphabet assumption.

If `ζ` has at least two unit coefficients, write `γ=ζ+(γ−ζ)`.
The second term uses at most `2r−2` supported multiples. Otherwise
normalize the unique unit coefficient to one, say at `i`, and
choose another nonzero coefficient `pb` at `j`. Take a unit `v`
with `vb≡u_j mod p`. In `γ−vζ` the `j` coefficient vanishes and
the `i` coefficient is a unit. In either case at most `2r−1`
known terms express `γ`, as required.

For the lower bound when `p≥r+1`, write the coordinates as
`x₁,…,x_{r−1},y` modulo `p²`. Use the disjoint parts

```
A_i : y≡i mod p, 0≤x_i<p       (1≤i<r),
B   : y=r mod p²,
C_l : y=pj, j+Σ xᵢ≡l mod p    (l=0,1).
```

The `B` slice is the unique completely filled horizontal slice, so
the vertical shift must vanish. The `A_i` then force every horizontal
shift to vanish. For any product through order `2r−1` containing
`C_l`, if `B` is absent use a vertical shift by `p`. If `B` is
present some `A_i` occurs at most once. Use the horizontal shift
by `eᵢ` and sum over the lifts modulo `p` as above. Thus all the
required counts agree for two inequivalent sets of full period.

**The dyadic square torus.** For `N=4` use the lower example of
Section 10.19 with `p=2,t=1`; for `N≥8` apply (10.7). At `N=2`
a singleton colour locates the rest by pair counts. Without one,
apart from a constant colouring there are two pairs, determined up
to translation by their difference, which is the same on both
pairs. Different directions give the lower example. If only binary
arrays with trivial stabilizer are admitted at `N=2`, just the
number of marks suffices: there is a singleton or its complement.

For `N≥4` the separated example of Section 10.19 gives the radius
lower bound. At radius `N/4` every two positions can lie in a common
translated square, since its difference set is the whole torus.
Group at most five positions as two pairs and a singleton. This
proves the radius upper bound. ∎

For powers of two the exact unrestricted order leaves a factor of
two between the radius bounds when `N≥8`. The four positions used
to obtain the power rule need not fit in three translates of a
shape satisfying only (10.5): the four elements of `(N/2)Λ` have
pairwise maximum distance `N/2`, while the square of radius `N/8`
has diameter `N/4` and satisfies (10.5). This explains the limitation
of that proof; it gives no further radius lower bound. The finite examples
and the short relations are checked in
[`test_corridor_patch_rank.py`](../analysis/test_corridor_patch_rank.py).

See the [construction note](../reports/corridor_locality.md) for finite
checks and a further construction using an array of squares.

## 11. Related results and consequences for the observations

### 11.1. Crossings and the longitudinal rate

For subcritical bond percolation on the square lattice,
[Grimmett (1981), Theorems 1–3](https://www.statslab.cam.ac.uk/~grg1000/papers/aap13-314.pdf)
gives the criterion `aτ=1` for rectangles of width `a log n` and an
application to logarithmic wedges. The inverse-rate formula for a
wedge appears in [Grimmett (1983), pp. 600–601](https://www.statslab.cam.ac.uk/~grg1000/papers/jphysa16-599.pdf).
There is also a bounded window for a single homogeneous rectangle.
In dimension two [Damron–Lam, Proposition 2.5](https://arxiv.org/pdf/2502.18235v2#page=13)
gives, for fixed subcritical occupation and `n≥6w`,

```
c x/(1+c x) ≤ P(cross the short side) ≤ C x,     x=n exp(−w/ξ).
```

Here `ξ` is their correlation length. Taking `w=ξ log n±B` with
integer rounding puts the two probabilities on opposite sides of
any fixed level in `(0,1)` for B sufficiently large. In (9.15) the
event is percolation on an infinite periodic graph. The required
steps include the tilted sections of the pure lattices, connections
to the same crossing cluster inside each island, and control of
connections skipping neighbouring islands. We apply this comparison
to two complementary mosaics. For sites, the deterministic centres
in Section 9 implement the matching construction of
[Grimmett–Li, (4.1)](https://arxiv.org/html/2203.00981).

For the transfer along a periodic strip see
[Derrida–Vannimenus, §§2–3](https://doi.org/10.1051/jphyslet:019800041020047300).
The decomposition of a lost connection into a trunk, paths to two
copies of one edge and a continuation has a close precedent for bond
percolation on tori in [Heydenreich–van der Hofstad, Proposition 2.1,
(2.2)–(2.3)](https://arxiv.org/html/math/0512522v3). For the comparison
by splitting bits on witnesses with injective projection see
[Cardona-Tobón–Sturm–Swart, Proposition 5](https://arxiv.org/pdf/2409.02660).
[Martineau–Severo](https://doi.org/10.1214/19-AOP1355) compare critical
probabilities under coverings. Every fixed cylinder here has critical
probability one, by the closed-band argument. Sections 9.2–9.6 fix
the occupation strictly below the **plane** threshold and first take
the infinite-length limit at each W. The two-sided assertion concerns
`−log(τ^(W)−τ)=τW+O_s(1)`. An additive error bound for a finite
connection probability can exceed that probability at long distances.
It does not by itself control this difference of rates.

### 11.2. Root laws and triples of words

[Beringer–Pete–Timár, Example 3.7](https://arxiv.org/pdf/1609.07043v3#page=23)
give periodically connected square boxes with local limit `ℤ²` and
bond thresholds bounded away from `1/2`. In Theorem 11 at each N
the same **exact** distribution of growing balls must hold for every
member of the family, and the finite sets of thresholds approach the
whole interval. The number of vertex orbits can grow with N; the
vertex-transitivity hypothesis in [Easo–Hutchcroft, Theorem 1.1](https://arxiv.org/abs/2310.10983)
does not hold in general.

In fact exact normalized graph-ball laws and counts are equivalent
here when N is known and the radius is at least one. If M sites in
the cell are missing, `V=3N²−M` vertices remain. The deleted sites
are pairwise nonadjacent, so each costs the remaining vertices six
incidences in total. For a uniform surviving root put
`d₀=6−E deg(o)`. Then

```
d₀ = 6M/V,             V = 18N²/(6+d₀).
```

Multiplying the law by V recovers the counts separately for each
observed graph. This requires neither root colours nor a matching of
the roots. It uses the exact expectation; a local weak limit alone
loses this information.

For a nonempty shape E let `P_x=(f(x+e):e∈E)`. The triples in
Section 10.16 are the combinatorial three-deck of the colouring
`x↦P_x` in the sense of [Simon, Definitions 1.1–1.2](https://publications.rwth-aachen.de/record/698365/files/698365.pdf)
(see also [The Combinatorial k-Deck](https://doi.org/10.1007/s00373-018-1939-z)).
Repeated centres give lower orders, also available by marginalization.
The relative offsets of the three centres are retained. Any one
coordinate of E recovers f up to translation from this colouring.
On a p-group one can pass to the quotient by the common stabilizer H
and divide counts by `|H|`. If a word then occurs a number of times
coprime to p, Simon's Theorem 2.31 suffices for groups of order at
least three; the smaller groups are immediate. Sections 10.16–10.19
also cover the case in which every such count is divisible by p.
For (10.2) restrict the additive phase to the supported multiples
of `ξ` in the cyclic group of order `ord(ξ)`. All units occur, so
[Keleti–Kolountzakis, Lemma 2.11, (4)](https://arxiv.org/html/math/0603415v1#S2.Thmtheorem11)
applies. Section 10.18 gives a direct derivation.

**A smaller observation shape.** At the radius R of (10.4), keep
only the left, top and bottom sides of `B_R`. The resulting E has
`6R+1` sites and `E−E=B_{2R}`. Indeed for a displacement `(u,v)`
with `0≤u≤2R` start on the left side. End at abscissa `−R+u`
on the top side if `v≥0`, and on the bottom side otherwise. Subtract
v from this final ordinate to get a valid starting ordinate. Reverse
the pair if `u<0`. Thus all placements used in Theorem 18 are
available with these three sides. This gives a sufficient shape;
minimal cardinality of a shape is a separate question.

**The four-by-four example.** The pair of Section 10.19 at `p=2,t=1`
also occurs in [Ball, *The Impossible Twins*, preprint, pp. 4–5](https://doi.org/10.5281/zenodo.25204215).
Write `D_j=⟨(2,2j)⟩+{(0,0),(0,1)}` for `j=0,1` and put

```
A′=(D₀+(1,0)) ∪ (D₁+(2,0)),      B′=(D₀+(1,0)) ∪ (D₁+(0,3)).
```

With `σ(x,y)=(y,x)` our sets in order are `σ(B′)+(0,1)` and
`σ(A′)+(1,1)`. In our coordinates each is taken to its complement
by `(2,0)`. The common pair counts `R(u)` are 8 at zero, 0 at
`(2,0)` and 4 elsewhere. Expanding the three factors of the
complement gives the common triple count
`(R(u)+R(v)+R(v−u))/2−4`, as in [Simon, Corollary 3.4](https://publications.rwth-aachen.de/record/698365/files/698365.pdf).
Dilate both sets by t into the torus of side `4t`. For an all-one
pattern anchored at zero its count is zero if any offset is outside
the image subgroup, and otherwise equals the original count at the
divided offsets. The sets still have full period and are inequivalent,
since a translation taking one into the subgroup must belong to it.
Their marks are at least t apart. For `2R<t` each word thus sees at
most one mark, giving `D₃⁰(N)≥⌈N/8⌉` whenever `4|N`. Complementation
was used only on the original torus.

**Selection by pair counts.** [Cluff et al., Sections 2.1.1 and
3.2](https://doi.org/10.3390/jcs10030119) evaluate the directed
three-point statistic on the largest classes with a common directed
two-point statistic at each side length and density. They identify
translations and half-turns. At half density on the four-by-four torus
there are 108, 102 and 36 pair classes of sizes one, two and four,
respectively. In exactly three classes two inequivalent arrays share
all triples. Each has size two, with the pair counts just given and
the exceptional displacement any nonzero element of order two. Thus
selection by largest size misses all three. The
[finite check](../analysis/test_corridor_microstructures.py) enumerates
all 65,536 arrays, allowing simultaneous reversal of both offsets when
comparing triples, then checks the three pairs in fixed coordinates.

**A minimum supplement to triples at side four.** One extra measurement
counts translates on which all four sites of a prescribed pattern are
occupied. The patterns must be fixed in advance, with no averaging over
orientations. Four measurements are necessary and sufficient for recovery
up to translation. If a half-turn is allowed, two are necessary and
sufficient. Here are optimal lists, with the first two patterns sufficient
in the latter case:

```
Q = {(0,0),(0,1),(1,0),(1,1)},    Z = {(0,0),(0,1),(1,1),(1,2)},
X = {(0,0),(1,0),(2,0),(1,1)},    Y = {(0,0),(0,1),(0,2),(1,1)}.
```

For the lower bound the second enumeration in the finite check uses
ordered triples of occupied points and retains orientation. It groups
4,156 translation classes by their 256 counts: 4,126 singleton groups
and 15 pairs. Twelve pairs are related by a half-turn (type I); the
other three are the pairs above (type II). All 30 arrays have full
period. For each of the 1,820 four-subsets, keep one pattern per
translation orbit and tabulate how many pairs of each type its count
separates. The complete list is

```
(type I, type II)   (0,0)   (4,0)   (6,0)   (0,2)
patterns              38      24      48      12.
```

Thus each type requires two measurements, and none contributes to
both. Prescribing zeros as well as ones cannot improve the bound:
inclusion-exclusion changes the leading coefficient only by a sign
and all lower counts are known. The check verifies that X and Y
together separate type I and Q and Z together separate type II.
Both Q and Z are centrally symmetric up to translation, so they work
also when the triple table is supplied up to simultaneous reversal.
If the pattern may be chosen *after* seeing the directed triple table,
one measurement suffices in the worst case, since at most two candidates
remain.

For existence of an infinite nearest-neighbour occupied component in
the periodic lift, Q alone suffices as a supplement. It leaves just one
type II pair, with exceptional displacement `(2,2)`. Each of those two
arrays admits both a horizontal and a vertical cut crossed by no occupied
edge, so all components are finite. Half-turns preserve connectivity.
Triples alone fail: in the ordered pair of Section 10.19 the Q counts
are 0 and 2. The first lift contains the periodically repeated path
`(0,0),(0,1),(0,2),(1,2),(1,3),(1,4),(0,4)` and the second admits
cuts in both directions.

Here is a second example at side six. Read columns and rows from zero.

```
011100     001110
001110     011100
001110     001110
101010     100011
101010     101010
100011     101010
```

The displacement `(3,0)` takes each set to its complement. Their
common pair count at `(i,j)` is `9+(−1)ⁱ(2C(i mod 3,j)−1)`, where
the rows of C indexed by `i mod 3` are
`521012`, `111112`, `121111` (one digit per entry). Indeed, mark
`(x,y)` when `x mod 2` equals the indicator of a five-point set
at `(x mod 3,y)`. For the two arrays these sets consist of
`(0,0),(0,1),(0,2)` and respectively `(1,0),(2,5)` or `(1,1),(2,3)`.
Both have pair counts C. An even displacement in x requires matching
indicators, an odd one requires different indicators. The triple
counts therefore agree by complementation. Only zero has pair count
18, so both periods are full. In the left lift no occupied edge
crosses between columns 0 and 1 or between rows 5 and 6, including
all translates of those cuts by periods. In the right lift the path
`(4,0),(3,0),(3,1),(3,2),(4,2),(4,3),(4,4),(4,5),(4,6)` repeats
vertically. Here the Q counts are 3 and 2. This concerns deterministic
nearest-neighbour connectivity on the square grid. The example again
lies in a nonmaximal pair class;
the finite check verifies this by enumerating five-point sets on
`C₃ × C₆`. Neither example conflicts with the observations on the
selected classes.

**Finite cluster statistics.** In fact both occupied sets above are
connected on the torus. Consequently in each array the sole occupied
grain has size 18, and the table of pairs in the same torus component
is the ordinary pair table. For lengths 1 through 6, the numbers of
fully occupied straight segments, counting starting points, are
`(18,8,4,0,0,0)` horizontally and `(18,12,8,4,2,0)` vertically in both
arrays. All three additional statistics in [Cluff et al., Sections
2.1.2–2.1.4](https://doi.org/10.3390/jcs10030119) thus agree together
with the triples, even if recorded for each phase. The latter follows
from the colour-reversing shift. Their [implementation of the cluster
function](https://github.com/EthanCluff/TwoPointStatisticsDegeneracy/blob/4acd8848e8977110d3b5897f986cee4048f6115c/Calculate_Cluster_Function.m#L24-L58)
labels components on the quotient, discarding the displacement of a
lifted path. The distinction matters: in the right array `(4,0)`
and `(4,6)` are connected in the plane; in the left no occupied site
is connected to its translate by `(0,6)`. The actual plane cluster
functions therefore differ at this displacement. For the definition
and use of the latter see [Torquato, Beasley and Chiew](https://doi.org/10.1063/1.454440)
and [Jiao, Stillinger and Torquato](https://doi.org/10.1073/pnas.0905919106).

Six is the first square side for such a failure of the joint statistics.
At side four the two type II pairs with different outcomes are the
pair of Section 10.19 and its transpose, up to translation. Their
lists of grain sizes are `(8)` and `(2,6)`. Even the sum of the
same-grain pair counts distinguishes them, being the sum of squared
grain sizes. At sides one and two the mask is determined up to
translation by its mass and pairs (at side two only mass two requires
the difference of the occupied sites). Sides three and five follow
from the prime-field argument.

**The first square size where all triples and all two-by-two words
can miss connectivity is six.** Apply `(x,y)↦(x,x+y)` to the two
six-by-six masks just given. This invertible change preserves equality
of the directed tables, relabelling both by the same map. The images
are

```
001010     001010
010010     001010
001010     011011
101110     101110
101101     101110
101110     100100
```

Both have Q count two. By inclusion-exclusion the full distribution
of the sixteen oriented two-by-two words agrees, since all counts on
proper subsets of those four sites agree by the triple table. The left
lift now has the repeating path
`(4,0),(4,1),(4,2),(4,3),(3,3),(3,4),(3,5),(4,5),(4,6)`. The right
lift has cuts between columns 0 and 1 and between rows 5 and 6. At
sides one and two a word sees the whole torus, at three and five the
prime-field argument of Section 10.9 recovers the mask from triples,
and at four the preceding square test decides connectivity.

Inflate each site to a constant `b × b` block, `b≥1`. The directed
triples still agree: condition the starting position on its two
residues modulo b, which fixes all three coarse displacements, allowing
coincidences. Under the same conditioning every square of side `b+1`
reads a deterministic function of a two-by-two coarse word. Thus all
these square-word histograms agree at side `N=6b`. Each occupied block
is connected and distinct blocks share an edge precisely for adjacent
coarse sites, so the connectivity distinction persists. All horizontal
changes lie at block boundaries and some occur; the same holds for
vertical changes. A period must therefore be a multiple of b in both
coordinates. The original full periods give full periods after
inflation. The word histogram and the triple table here are separate
observations; no joint triples of words are asserted.

For the original unsheared pair the same inflation preserves equality
of all the finite cluster and straight-segment statistics at every
side `6b`. The torus still has a single grain of each phase, of size
`18b²`. Conditional on the starting residues, a straight segment reads
one coarse axial segment. A segment spanning six or more coarse sites
in a row or column always fails. This construction and the sheared
one illustrate two distinct supplements to the triple table.

In fact at side six no single fixed four-point count added to triples
decides connectivity for all masks. Apply each of the matrices below
(listed by rows) to the original, unsheared six-by-six pair. For each
matrix the two lifts differ in connectivity. Starting with all
`binom(35,3)=6545` four-subsets containing the origin, retain those
whose all-one counts separate the images in *every* pair considered so far:

```
matrix    0110   0510   1001   1005   1025   1110   2314
left      2496   1472    536    288    128     12      0
```

The [finite check](../analysis/test_corridor_six.py) also tests each
determinant, both connectivity outcomes and all triple entries.
Translation of the pattern and inclusion-exclusion cover any placement
and any assignment of binary values.

**Reducing the enumeration at side six.** Identify the torus with
`P × V = 𝔽₂² × 𝔽₃²` by reducing each coordinate modulo two and three.
For each `a∈P` form the integer function

```
H_a(v) = Σ_{u∈P} (−1)^{a·u} f(u,v),       h = H_0.
```

The nine entries of h are in `{0,1,2,3,4}`. We call h the profile.
The claim below reduces the test to 24,875 of the `5⁹` profiles.

*Claim.* If h contains both an even and an odd entry and its Fourier
support contains nonzero vectors on at least three of the four lines
in the dual of V, the directed triple table determines f up to
translation.

Indeed the full Fourier coefficients at `(a,ξ)` are those of `H_a`
at ξ. Using `a=0`, the table gives the triple products for h and
hence h up to translation: its support is symmetric, and on every
supported line the phase ratio at a generator has cube one by taking
that generator three times. The basis argument of Section 10.9 gives
a character on the span, which extends to the whole dual. This also
applies to constant and one-directional profiles (the zero profile
is determined by the mass). Align the profiles.

Write `S_a` for the support of the transform of `H_a`. For fixed
nonzero a, join two points of `S_a` whenever their difference belongs
to `S_0`. The triple with frequencies `(a,ξ),(a,−η),(0,η−ξ)` makes
the phase ratios equal on each component. If `S_0` is full this
graph is complete. Otherwise exactly one line L has its two nonzero
points missing. Points in different cosets of L are joined, so
disconnection would put `S_a` in one coset, necessarily L by symmetry
and odd order. Then `H_a` is constant on every coset of the annihilator
of L, and h has constant parity there because `H_a≡h mod 2`. The
sums of h over those three cosets are equal by the missing line.
Each coset has odd size, forcing the same parity throughout, a
contradiction.

Thus each `H_a` agrees up to a sign by conjugation symmetry. At a
cell with one mark the three nonconstant Walsh coefficients have
product 1; at a cell with three marks the product is −1. In particular
all three functions are nonzero, and the three signs relating the
candidates have product 1. Such a sign assignment is evaluation at
one element of P. Inverting both transforms proves the claim.

To enumerate the remaining cases take all `3⁹` even and `2⁹` odd
profiles. A profile with at most two nonzero directions is, after a
linear change on V, `h(x,y)=u(x)+v(y)` by Fourier inversion. The two
summands can be taken integral and nonnegative: choose the row with
minimum vertical contribution for u and subtract that row to obtain
v. Every permutation of a three-point coordinate is affine, so both
lists can be sorted. Enumerate nondecreasing triples in `0,…,4` with
`min v=0` and `max u+max v≤4`. Together these cases give 109 orbits
under affine maps on V and simultaneous complementation. Complementing
both candidates preserves equality of the tables by expansion, and
affine maps simply relabel offsets. Both operations are undone for
counts of masks and tests of connectivity.

For each representative h the [enumerator](../analysis/corridor_six.cpp)
takes all `∏_v binom(4,h(v))` choices and retains the least bit mask
in each orbit of translations preserving h. This suffices since the
profiles of two candidates can always be aligned by translation.
The comparison key has 221 counts: one for a singleton, 19 for pairs
and 201 for triples of distinct sites up to translation. All entries
of the ordered table are recovered by translating a point to zero,
permuting the sites and merging repetitions. The
[driver](../analysis/corridor_six.py) checks the orbit totals by
Burnside's lemma and the reported coincidences on all 1,296 entries.
The [summary](../analysis/corridor_six_summary.py) restores profile
orientations before checking for two different lifts of a single
residue in the same component. Such a pair gives a periodic path
and is necessary for an infinite component by finiteness of the torus.

**Census.** The above reduction covers all `2³⁶` masks: the claim
handles 67,733,065,728, while 986,411,008 belong to the retained
profiles. The 109 representatives require 23,523,607 mask visits,
yielding 2,733,591 translation classes within the specified profiles.
An [independently indexed enumeration](../analysis/corridor_six_verify.cpp)
checks all `5⁹` profiles by their line sums, uses the product
coordinates to enumerate masks and compares all ordered entries after
a preliminary filter on ten entries. The [comparison](../analysis/corridor_six_verify.py)
agrees on all 8,052 nonsingleton groups before restoring orientations.

| Equivalence | Classes | Triple tables | Multiplicity 2 | 3 | 4 | 6 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Translations | 1,908,897,152 | 1,908,883,892 | 6,312 | 294 | 1,344 | 264 | 144 |
| Translations and half-turns | 954,677,952 | 954,675,132 | 1,656 | 366 | 144 | 0 | 0 |

Multiplicity counts distinct classes per table. All unlisted tables
are singletons. In the second row identify the two tables obtained
by simultaneous reversal of the offsets. This convention is independent
of which representative of a half-turn class was chosen. The authors'
[comparison script](https://github.com/EthanCluff/TwoPointStatisticsDegeneracy/blob/4acd8848e8977110d3b5897f986cee4048f6115c/analyzeDegeneracyBreaking.m#L387-L423)
compares the oriented tensors of chosen representatives directly.
In both rows the two phases retain their labels.

The respective numbers of individual masks in ambiguous groups are
777,384 and 341,064. Of the oriented tables, 606 admit both answers
to the infinite-component question. Modulo reversal there are 600.
These groups contain the same 101,520 masks under either convention.
All fourth counts together separate every remaining pair up to
translation. Indeed a direct [audit](../analysis/corridor_six_audit.py)
tests each of 22,770 candidate pairs on the profile representatives
by finding a four-subset contained in different numbers of translated
masks. Pair counts determine the stabilizer, so counting distinct
translates suffices. Equality at all orders through four is invariant
under the affine maps and complementation. Thus the exact unrestricted
order for binary masks of side six is four.

The [pair-class check](../analysis/corridor_six_selection.py) places
all 2,166 ambiguous tables modulo reversal outside the largest pair
classes at their densities. With 12, 15, 16 and 18 occupied sites,
respectively, a pair class with a triple ambiguity has size at most
3, 3, 2 and 4. The [witness lists](../results/corridor_microstructures/six_selection.json)
exhibit classes of sizes at least 6, 112, 36 and 24 at those densities.
Complementation covers the remaining cases. To include every candidate
in each pair class, sum the pair counts over the binary factor P to
obtain the autocorrelation of h. In each direction on V the three
parallel line sums have known sum and known sum of squares, the latter
obtained by summing this autocorrelation over displacements parallel
to the lines. Enumerate the possible ordered triples in `0,…,12` for
each direction. The four sums through v add to `3h(v)+Σh`, determining
each profile entry. The [enumerator](../analysis/corridor_six_selection.cpp)
then counts all masks on the compatible profiles up to translation
and inversion, including those uniquely identified by triples.

Among 606 directed tables with both outcomes, 84 still admit both
after adding all three finite statistics of Section 2.1 of Cluff et al.
other than triples. The [joint check](../analysis/corridor_six_observations.py)
shows that the torus same-component pair counts and Q together suffice
as a supplement for the infinite-component decision at side six.

More precisely, given the directed triples and Q, exactly four fixed
entries of the occupied torus same-component pair table suffice in the
worst case. One choice is `(2,0),(0,2),(2,2),(−2,2)`, the four
order-three directions up to sign. For each offset t count origins x
such that x and x+t belong to the same occupied component on the torus.
The [finite check](../analysis/corridor_six_samples.py) finds 1,052
unordered pairs of translation classes with equal triples and Q but
opposite outcomes in the plane. Displacement zero gives the mass and
opposite displacements yield equal counts. Among the 19 remaining
offsets up to sign, the maximum numbers of pairs separated by one,
two, three and four entries are 838, 992, 1,044 and 1,052. There are
[22 optimal lists](../results/corridor_microstructures/six_samples.json).
This minimum concerns individual offsets chosen before seeing the data.

### 11.3. The unrestricted bound for scalar weights

The multiset problem is covered by [Pebody (2004)](https://doi.org/10.1017/S0963548303005807);
see [Pebody (2017), §1](https://arxiv.org/pdf/1607.05675v2#page=2)
for the distinction from subsets. We include a derivation for
p-groups to locate the extra information used in Theorems 18–19.
For `P=∏ᵢ ℤ/p^{aᵢ}ℤ` of rank `r≥2` set `s=rank(pP)`. Use all scalar
product correlations through the indicated order, with arbitrary
positions and repetitions. Their reconstruction number is

```
k_set(P) ≤ k(P) ≤ k_ℚ(P) = r+s+1.
```

Indeed, an injective integer coding of the letters gives all these
scalar products by summing over letter assignments. For a pair of
rational signals a common affine rescaling gives nonnegative integer
signals; expanding products preserves equality through any given
order in both directions.

For the upper bound put `K=r+s+1`. Work in the group D generated by
the common Fourier support as in Section 10.21, and set `d=rank D`,
`t=rank(pD)`. Then `d≤r` and `t≤s` by inclusion of the subgroups
killed by p. The cyclic power rule costs at most K entries: if
`p=2,K=3` every frequency has order at most two and the pair rule
suffices. Choose supported generators `ξ₁,…,ξ_d` forming a basis
modulo `pD` and reorder so the first t multiples `pξᵢ` generate
`pD`. Relations on these multiples cost at most `2t` entries by
splitting each nonzero multiple of p into two units. If `t<d`,
expressing any other `pξᵢ` in them costs at most `2t+2≤d+t+1`.
Thus the assignments `pξᵢ↦χ(ξᵢ)^p` are consistent. Every relation
on the original generators has coefficients divisible by p, giving
a character on D. Translate to remove it. In an expansion of any
frequency, reduce the last `d−t` coefficients modulo p, absorbing
the discarded multiples in the first t terms. This uses at most
`d+t` supported unit multiples, so one further entry determines the
phase at any supported frequency.

For the lower bound use overlapping indicators. Take `Iᵢ={0}` if
`aᵢ=1`, and `Iᵢ={0,…,p−1}` otherwise. For `l=0,1` put

```
F_l(x) = Σᵢ 1{xᵢ∈Iᵢ} + 1{Σᵢ xᵢ ≡ l mod p}.
```

Each one-coordinate marginal is a constant plus a positive multiple
of the corresponding interval indicator, so a translation between
the two signals must vanish. In a product of at most `r+s` factors,
expand each sum. A term using the diagonal condition omits some
coordinate test or uses a test with `aᵢ≥2` just once. Shift this
coordinate by one to align the diagonal conditions. In the latter
case sum first over each residue modulo p in this coordinate: every
translate of the interval has exactly one representative there.
The terms without a diagonal condition coincide directly. This proves
the lower bound even with nonnegative integer weights.

For example on `(ℤ/4ℤ)²`, with `u=(1,1)`, the two sums
`Σ_x F_l(x)² F_l(x+u)³` are 432 and 420. All scalar correlations
through order four agree. Yet the prescribed pair `(3,3)` at offsets
`0,u` has counts 1 and 0. Thus the improvement to `2r` in Theorem
19(3) uses information that scalar products of that order can lose.
