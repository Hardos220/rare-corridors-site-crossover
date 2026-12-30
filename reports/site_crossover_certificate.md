# Strict site-crossover certification

**Correction, 2026-12-19.** Exclude every `site-finite-box-v1` exit
and every plane summary or crossover that depends on one. The v1 code
charged the first outside site twice and passed the orbit-zero root to
both H sweeps. The old files are preserved for comparison. The v2
verifier rejects them, including old summaries with `verified: true`.
The correction leaves the separate open-strip computations unaffected.

## Statement

Let H be the honeycomb plane and let T be the triangular matching branch. For
site occupation p, define

  g(p) = τ_H(p) − τ_T(1 − p).

One primitive T height step advances the macroscopic B-coordinate by 1/3.
Thus the T exit rate is multiplied by 3. Each open strip is converted using
its actual period (Section 2). The target constants are the unique root and
its logarithmic coefficient:

  g(p*) = 0,
  a* = 1 / τ_H(p*).

**Strict plane bounds with independent finite checks (Level C).**
RMQ #3563, reproduced in isolation by #3571 on 2026-12-22, gives

    0.585053 < p* < 0.601971,
    3.665644514600 < a* < 4.220116245781.

The full widths are 0.016918 and 0.554471731181. The two sign tests use
H584/T11 and T396/H15. Section 6.35 supplies the lower endpoint for a*.
The [H595/T405 calculation](#h595-and-t405-plane-interval) at complementary
occupations `119/200` and `81/200` bounds a* from above by rounding
`1/log((108219/100000)³)` upwards. These occupations need not equal the
unknown crossing. The [previous comparison](#h596-plane-interval-and-cross-checks)
at `11919/20000` and `8081/20000` gave 4.324393232623 (#3284, #3287,
GPUQ #10943). The new interval is narrower by 0.104276986842 (15.83%).

The isolated baseline #3259 had upper endpoint 4.508193229490.
The earlier #3188 with #3250 would give `0.586434 < p* < 0.601971`
and `3.665644514600 < a* < 4.409599227426`. RMQ #3203 completed
the H598 replay. H586 in that comparison still lacks one. We retain the H584
sign in the displayed fully covered interval. The original JSON
files retain their historical bounds.
Section 6.3 proves existence of arbitrarily narrow finite certificates.
Section 6.34 shows that an upper endpoint obtained by the specified
T402/T404 v4 comparison must exceed 4.02 directly and 4 even after
power transfer. With the current lower endpoint its width must therefore
exceed 0.334355485400. Even optimizing the lower endpoint over the two
exact quotient rates H15/T11 leaves width greater than 0.331147.
These restrictions concern the specified comparisons. Sections 6.36–6.38
give two sufficient finite sizes for width 0.1, including an exponential
estimate of the cylinder error. The reduced widths H92 and T93 have
not been evaluated. The asymptotic result of Sections 9.2–9.5 of the manuscript
has unspecified constants; it is separate from the numerical tests.

The numerical certificate is accepted only when rational numbers
0 < p₋ < p₊ < 1 and four independent plane-rate certificates prove

  τ_H(p₋) > τ_T(1 − p₋),
  τ_H(p₊) < τ_T(1 − p₊).

Two machine checks use the same lower-rate certificates. The first,
`analysis/site_crossover_certificate.py`, takes upper bounds from open
strips. The second, `analysis/site_cover_bracket.py`, takes upper bounds
from a height-preserving lift (Section 2.1). Both compare exact
binary-rational spectral bounds and rational exit tilts. Displayed
decimal logarithms are diagnostic only.

## Proof of the rate bounds

### 1. Fixed transfer intervals

For a fixed open planar strip, the site frontier compiler enumerates every
reachable state of the compiled transfer. A state records which active
frontier sites are closed and the connectivity partition of the open sites.
The v2 crossover uses `--no-pruning` throughout. Closure and opening
are the two exhaustive branches with probabilities 1 − p and p. Edges
merge connectivity blocks. A strip state ceases to contribute when the
marked component has no active sites. The partition representation may
change its labels; no reachable partition is excluded by a topological test.

The resulting finite nonnegative transfer operator is M(p). The interval
routine computes one positive test vector v and evaluates Mv with every
floating-point product and sum rounded outwards. If the componentwise ratios
satisfy

  α ≤ (Mv)i / vi ≤ β

then the Collatz–Wielandt inequalities give

  α ≤ ρ(M(p)) ≤ β.

Since the strip decay rate is −log ρ(M(p)), the certificate records

  −log β ≤ τ_strip(p) ≤ −log α.

The transfer interval is rigorous for the compiled finite strip. It does not
yet invoke the infinite-width limit.

For larger strips the implementation can encode each five-bit frontier label
in a compact integer key (`--packed`). This changes only the representation of
the same reachable state graph. The compiler writes atomic pickle checkpoints
and resumes an interrupted width before the Perron interval is evaluated.

### 2. Open-strip upper bound for the plane

The open strip is a subgraph of the corresponding infinite plane. The
initial wired frontier is a finite set of possible starting sites. Each
surviving path from it has an open segment in the plane, starting at one of
finitely many sites just beyond that frontier. Its endpoint has height
at least nΔ − C after n transfer periods of height Δ, with C independent of n.
This permits a finite union bound even if the wired starting sites are
regarded as deterministically open.

The compiler retains states reachable from this initial condition over
successive periods. For any such state i, some fixed prefix reaches i
with positive probability. Since there are finitely many states, the
exponential rate of survival from the initial frontier is controlled by
the spectral radius: the maximum column sum of Mⁿ is at least ρⁿ and a
prefix of bounded length reaches a maximizing column. Equivalently one
can use any accessible irreducible block attaining the spectral radius.
Together with the plane half-space upper estimate in Lemma 2.1 of
`paper/rare_corridors_journal.md` this yields

  τ_plane ≤ −log(ρ) / Δ ≤ −log(α) / Δ.

The ordinary open strip has Δ = 1. The optional `--normal` strip follows
D = 2B − A, perpendicular to A. The following are bijective changes of
coordinates before the transverse cut. All edges touching the missing
columns are omitted.

* H: `(2s+o,d,n)` represents `(o,d−floor((s+o)/2)−n,2n+s)`, s,o ∈ {0,1}.
  The transfer period is D, with Δ = 2.
* T: use the primitive triangular coordinates `(x,y)`. A column d and
  period n represent `(−n,d+2n)`. The three unoriented edge differences
  in `(d,n)` are `(1,0)`, `(0,1)`, `(−1,1)`. The period is D/3, advancing
  two primitive steps, with Δ = 2/3.

The raw JSON records ρ and −log ρ per transfer period. For the normal
strips `plane_rate_summary.py` computes the greatest multiple b of 2⁻⁵³
with b² ≤ α for H or b² ≤ α³ for T, by integer square root. Then
τ_plane ≤ −log b in the common macroscopic unit. All sign products use b.

### 2.1. A second upper bound: lifting the discovery forest

Let π be the quotient of the infinite plane by translations by W·A.
The longitudinal height is unchanged. Each incidence in the quotient
has a lift at **every** representative of its starting point. This
includes seam edges. Only the transverse coordinate is reduced modulo W.

Fix a finite sweep of n periods with wired starting vertices. Explore
the occupied cluster from these vertices in the quotient, in a fixed
breadth-first order. Give each starting vertex one representative in
the plane, forced open. Whenever the exploration first tests a new
vertex v via an edge from u, lift that edge from the already chosen
representative of u and read the site state at its other end. The end
projects to v, so it has never been tested. Conditional on the entire
past its law is Bernoulli(p). Record this outcome once, even if another
edge later encounters v. This constructs exactly the quotient law.

Every discovered open vertex is joined in the plane to one of the
starting representatives along the lifted discovery forest. Edges
between previously discovered vertices need no simultaneous lift.
If the transfer survives n periods, a lifted path has reached height
nΔ − O(1). Conditioning the finitely many starting sites to be open
costs at most p⁻ᵏ with k the number of starts. A union bound over starts
and Lemma 2.1 therefore give

  P(quotient survival for n periods) ≤ Cε exp(−(τ_plane−ε)nΔ).

This comparison concerns survival from a wired cut. In particular a
finite-cylinder *crossing of two rates* by itself gives no sign on the
plane.

`analysis/site_cover.cpp` enumerates all reachable marked states from
the wired cut. Each step adds one site, chooses closed or open, merges
all its occupied incoming neighbours, and projects the partition in
the original frontier order. Loss of the mark is death. The compiler
stores both successors, including the death sentinel. It performs no
non-crossing test. A cache key includes the actual ordered steps, plane
cell, period, initial frontier and compiler source. The compiler saves
its processed prefixes atomically. The subsequent search for a positive
vector saves every eight periods and writes a separate result per p.

For a positive vector v, `analysis/site_cover.py` checks Mᵀv ≥ αv with
outward-rounded operations on binary64 values. In particular survival
from the initial state 0 is at least αⁿ v₀/max(v), by iteration.
The stored binary64 vector is read back and the inequalities replayed
on the compiled tables before the job reports success. Comparing with
the preceding upper estimate and letting ε decrease to zero proves

  τ_plane ≤ −log(α)/Δ.

H uses the two-orbit cell with Δ = 1. T uses the primitive one-orbit
cell with Δ = 1/3. Thus the exact macroscopic spectral lower endpoints
are α_H and α_T³. In both arguments a bounded change in the height
of site representatives affects only the constant in the inequality.

### 2.2. Identifying equivalent frontier states

With `--cliques` the H quotient introduces orbits 0 and 1 successively
at each x. For T take x in {0,…,W−1} and use the cut y < −x. Introduce
the sites `(0,x,−x)` in decreasing order of x. Each period advances this
cut by one primitive step, including at the seam. The initial frontier
is exactly the set of sites below the cut with at least one neighbour
above it. The compiler checks that every previously processed neighbour
of each new site is present. It also checks the final frontier against
the translate of the initial one. For fixed W the sloping cut changes
the endpoint height by a bounded amount. It uses the same quotient by
W·A as the flat cut, with no longitudinal identification.

At any cut consider a processed open component C with just **one**
active vertex u. Suppose all still unprocessed neighbours of u are
pairwise adjacent. No future path needs C to join two future sites:
its segment through C can be replaced by the edge between the respective
open neighbours. Thus an unmarked C can be forgotten. The quotient
compiler maps it to the same representation as a closed u. If a path
later enters C from the marked component and u is still active at the
final cut, the first entering neighbour is also active there: it is
adjacent to each remaining neighbour of u. This preserves the survival
event even when the terminal cut intersects the component. Both
probabilistic branches are retained. The operation identifies states
with identical future behaviour; it never discards probability mass.

The new layout stores the exact little-endian binary64 vector as base64
in the JSON, with the cut, incidences and per-step eligibility masks in
the geometry fingerprint. Small controls compare exact integer survival
counts with and without this identification at the same cuts. They
also compare spectral intervals with the original flat sweep.

### 2.3. Elimination onto the unprocessed boundary

`--graph` uses the same quotient and a different description of its
connectivity. H uses the interleaved order; T uses increasing x at each
fixed height. A boundary vertex is **unprocessed** and has a processed
neighbour. Its occupation is still unknown. Keep a graph on these
vertices and one permanent vertex representing the wired source. A wire
edge leads to a boundary vertex through open processed sites. An edge
between two boundary vertices allows transit through open processed
sites when both endpoints are open. Physical lattice edges are always
available between their open endpoints.

Initially every boundary vertex is joined to the wire. Remove a closed
vertex with all its edges. Before removing an open vertex, join every
pair of its remaining neighbours, including the wire when present.
Indeed, a segment using that vertex can be replaced by the new edge,
and each new edge can be expanded back into a walk. This proves the
connectivity invariant by induction, for every completion of the
unprocessed field. A physical edge and an edge between two neighbours
of the wire can be omitted from storage. In the latter case the route
between its open endpoints already exists through the wire. Importantly,
an edge from a wired neighbour to an unwired neighbour must be kept:
the former vertex can still be closed.

The wire has a neighbour at a cut precisely when a reached processed
vertex is still active there. Thus the same survival event is tested.
The next boundary consists of the surviving vertices and all later
neighbours of the processed vertex. The code checks this identity,
the incidence order and the translation after one complete period.
Every state has both successors and is indexed by full equality of
the wire and edge bits. `analysis/site_cover_graph.hpp` holds just the
destination dictionary in memory and appends immutable key and edge
prefixes to disk. An atomic manifest commits their lengths together.
This changes neither the quotient nor the reachable survival probabilities.

The compiler packs the H boundary of 16–19 sites in three 64-bit words.
For test-vector search `--apply-lib` applies the two successors to a pair
of reusable buffers and starts the next occupation from the preceding
positive vector. Each occupation has its own checkpoint. This search
supplies a candidate only. The original outward evaluation and the
independent integer check below both read the resulting binary vector.

The T cut of 24 sites has 24 wire bits and 276 possible edge bits.
The compiler uses five 64-bit words. For cuts of 23 or 24 sites the
on-disk prefix stores a five-byte bitmap of nonzero bytes and then
those bytes in order. Each phase records both the written length and
the read cursor; restart discards uncommitted appends. Equality always
uses the full decoded key. The independent checker packs by columns
with the wire on the diagonal. `--release-scratch` discards only the
build prefixes after checking the complete table, or the independent
labels after saving the complete batch. A later fresh integer run then
has to reconstruct those labels.

### 2.4. Independent transition and spectral checks

`analysis/site_cover_replay.py` and `analysis/site_cover_replay.cpp`
construct the cuts again from the lattice neighbours, and assign new
labels starting at the wired index. In the partition layout, a component
is named by its first surviving position. In the future graph layout the
wire occupies the diagonal of a triangular bit matrix. The checker
reconstructs the two images of every row and compares them to the
states assigned to the supplied target indices. It checks each death,
each new index, consistency at all revisits and exhaustion of all
phases. Splitting equivalent states across indices would still preserve
every branch by this induction. A merge with unequal images fails.

The stored binary vector is required to be exactly representable on
the grid 2⁻⁶². At occupation a/b each step combines the two successor
values u,v as ((b−a)u+av)/b, rounding down for the lower image and up
for the upper image. Death contributes zero. For b < 2⁶⁴ and inputs at
most 2⁶² in integer units the largest rounded numerator is at most
b·2⁶² + b−1 < 2¹²⁸. The checker compares both end images with the exact
binary endpoints by integer cross multiplication. A fresh work directory
starts from the wired state; subsequent occupations reuse the checked
graph for the same geometry, table SHA-256 and checker source version.
The checker tests the supplied transitions rather than assuming the
producer generated them correctly.

### 3. Weighted first-exit lower bound

Fix a finite box B containing the root and a number q > 1. For every internal
vertex x, let E(x) be the set of neighbours immediately outside B. The
finite-box calculation enumerates all site configurations inside B and
computes the outward-rounded weighted exit sum

  S(B,p,q) = Σ_x P(root ↔ x inside B) · Σ_{z ∈ E(x)} q^(y(z)−y(root)).

Choose an open simple path from the root to a distant vertex. At its
first exit x → z the prefix through x and the suffix starting at z
witness disjoint occurrence of two increasing events on sites. By BK,
their joint contribution is bounded above by the product of the two
unconditional probabilities. The second probability already includes
the opening of z. The root is also random: P(root ↔ root) = p.

For example, on the path graph with a singleton box, p = 1/2 and q = 3,
S = p(q+1/q) = 5/3. Multiplying by p again would give 5/6 and falsely
certify log 3 although the exact rate is log 2.

For a box translated to each root orbit we check S < 1. Alternatively,
group exits by z, using the probability of reaching **any** of its
neighbours in the box. If the only two parents u and v are adjacent,
this probability is the sum of the probabilities of reaching u and of
reaching v with u closed. Indeed, reaching v with u open also reaches u.
Only the combined event is used in BK. The disjoint partition is a way
to compute its probability. For any ungrouped exits the edge sum is
still an upper bound.

### 3.1. Refinement using the incoming step

`analysis/site_induced_exit.py` uses the following version of the same
inequality. A shortest open path has no chord. If x immediately precedes
z, its suffix from z avoids the closed neighbourhood N[x] except for z
itself. Given a **deterministic** set P of possible predecessors containing
x, the suffix therefore avoids

  F(z,P) = (⋂_{u ∈ P} N[u]) ∖ {z}.

Use H singletons and T pairs of adjacent neighbours of z. At a singleton
T exit, either adjacent pair containing its parent is valid. The calculation
uses one with minimum prescribed positive weight. At a paired exit it uses
both parents. It aborts if these sets fail to cover all parents. Each
choice is independent of the random configuration.

An entrance type i records the root orbit and the incoming set, up to
reflection. With root `(o,0,0)`, reflection acts on H as
`(b,x,y) ↦ (b,−x−y−b+o,y)` and on T as `(x,y) ↦ (−x−y,y)`.
These involutions preserve the edge differences and heights. The H
types are `(0,−1), (0,0), (1,0), (1,1)` indexed by orbit and predecessor
height. For T the sums of the two predecessor heights are −3, 0 and 3.
The generator checks that each class consists exactly of the chosen set
and its reflected image.

Let fᵢ(v) be the unconditional probability of reaching v from the
representative root in the graph with the fixed set Fᵢ deleted. Use a
finite mask Bᵢ in this graph. For a first exit z let j(z) be the next
type, h(z) the relative height and Aᵢ(z) the event that the root reaches
a parent of z inside Bᵢ. Apply BK to Aᵢ(z) and the connection in the graph
with F(z,P) deleted. The latter may use vertices forbidden by the earlier
entrance. This relaxation preserves the upper bound. A shortest path in
the current induced graph still has no chord among its vertices.

For positive rational weights wᵢ check **every** row

  Sᵢ = Σ_z P(Aᵢ(z)) q^h(z) wⱼ₍z₎ / wᵢ < 1.

To justify iteration even for exits of nonpositive height, restrict all
paths first to an arbitrary finite domain Λ. Take M to be the maximum
of q^h(v) fᵢ(v)/wᵢ over roots, orientations, types and targets in Λ.
Masks at the boundary can use the full-mask prefix probabilities as
upper bounds. Targets inside the translated mask contribute at most a
fixed C, and the other targets contribute at most (max Sᵢ) M by the
preceding inequality. Thus M ≤ C uniformly in Λ. Exhaust the plane.
For an unrestricted root split a shortest path after its first edge;
its suffix belongs to one of the finitely many entrance types. The
resulting finite prefactor has no effect on the exponential rate.
For the ordinary exit test use a type per root orbit, empty forbidden
sets and weights 1. Either version gives a uniform two-point bound
const·q⁻ʰ. Taking directional limits and the infimum at unit height gives

  τ_plane(p) ≥ log q.

For the triangular primitive cell, one primitive transfer step advances only
one third of the macroscopic longitudinal coordinate. The converted bound is

  τ_T,macroscopic(p) ≥ 3 log q.

### 3.2. Last contact with the explored cluster

For T, `--last-contact` uses four single-predecessor types indexed by
the incoming height −2, −1, 1 or 2 up to the same reflection. This
removes six sites N[x] ∖ {z} at the entrance. The change from two
possible parents to one requires a separate probability argument.

Restrict the connection to a finite domain Λ with the current fixed
forbidden sites removed. Sample the environment on the **full** translated
mask, including sites outside Λ, using fresh independent sites there.
Explore just the root cluster C inside this mask by testing sites from
its boundary queue. If the root is closed, there is no connection.
Otherwise the revealed sites are precisely C and its closed neighbours
inside the mask. All untested sites retain their independent product law.

For a target outside the mask, take the **last** vertex z of a connecting
path in the closed neighbourhood N[C]. It must belong to N[C] ∖ C:
every neighbour of C belongs to N[C], and the target cannot lie in C.
The vertex z is open, hence outside the mask. Its suffix, which can be
the singleton z, avoids all of N[C] except z itself. For any reached
parent x of z in C this suffix avoids N[x] ∖ {z}. The suffix uses only
untested sites. Conditional on the exploration, bound its probability
by the two-point function in Λ with just N[x] ∖ {z} removed, restoring
previous exclusions by fresh independent sites. Keep the suffix inside
Λ; its chosen parent may be outside Λ. The full-mask exploration keeps
the law of the selector unchanged even for a mask crossing the boundary
of Λ. This matters because requiring one parent to be closed is not
an increasing event.

Take a union bound over z, then average over the exploration. At each
z choose the first reached parent in reverse triangular sweep order.
If there are two adjacent parents u,v in that order, the two terms are

  q^h(z) [ P(root ↔ u) w_type(z,u)
         + P(root ↔ v, u closed) w_type(z,v) ] / wᵢ.

Both probabilities refer to the restricted mask. These are exactly the
two cases of the selection rule: when v is reached and u open, u is
also reached. The compiler checks adjacency and rejects larger groups.
The same finite-domain maximum argument as in Section 3.1 applies to
these four rows. The implementation uses a distinct calculation ID and
checks the full forbidden sets and selector counts. Its small controls
enumerate all open subsets and choose a parent directly from each cluster.

### 3.3. Two successive last-contact steps

Let Kᵢⱼ be the contribution in Section 3.2 to row i from exits of type j,
including the ratio of weights. For a finite Λ let mᵢ be the maximum in
Section 3.1 for type i, over both orientations and all roots and targets
in Λ. The preceding comparison gives m ≤ c + K m componentwise, where
c is a fixed vector bounding targets within one mask. This also covers
domains in which some entrance types have no admissible targets. Therefore

  m ≤ c + K c + K² m.

It suffices to bound every row sum of K² strictly below 1: taking the
maximum gives a uniform finite bound for m, and exhaustion and the
unrestricted initial step work as before. Two steps retain the original
tilt q, since each factor already contains its own relative height.

The sweep supplies upper row sums R ≥ K 1. Obtain an entrywise lower
bound L ≤ K by exhibiting one deterministic path for each selector.
For the first parent, a shortest path of d edges from the root inside
the restricted mask contributes at least p^(d+1). For the second,
delete the first parent before searching and multiply the resulting
probability by (1−p). If that deletion removes the root or disconnects
the parent, use zero. The forced closed vertex is disjoint from the
path. Multiply these lower bounds by the same positive tilt and weight
ratios as in K. Linearity permits addition over distinct exits even
when these path events overlap.

Writing s = max Rᵢ gives a rational componentwise upper bound:

  K² 1 ≤ K R = s K 1 − K(s 1 − R) ≤ s R − L(s 1 − R).

`--two-step` is restricted to complete T last-contact records. The verifier
reconstructs L, checks the original one-step verdict and saves R, L and
the four exact upper bounds. A failed one-step test remains failed.
The ordinary `--exit` check and its height improvement still require
all one-step rows below 1.

### 3.4. Changing the tilt using lower bounds on individual exits

Consider an H row with one parent per exit, or a T last-contact row.
Write Kᵢⱼₕ for the contribution at relative height h and next type j,
including the original qʰ wⱼ/wᵢ. We know Σⱼ,ₕ Kᵢⱼₕ ≤ Rᵢ from a complete
upper sweep. For each selector choose an induced subgraph of the mask
containing the root and the selected parent. Restricting the connection
to this subgraph gives a **lower** bound on its probability. For a second
parent delete the first one, then multiply the resulting lower bound by
1−p. This uses independence of the deleted site. A missing path contributes
zero. Every selector is still present in the list of possible exits.

`analysis/site_exit_tubes.py` uses small strips around the segment to the
parent. In the H coordinates `(x,y)` choose one of `(y,−x)`, `(x,−y)`,
`(x+y,x)`. In the T coordinates of Section 3.5 use `(a,b)`, `(b,a)`,
`(a−b,a)`. Choose the pair whose first coordinate has greatest absolute
value at the parent. The two coordinates give a bijective relabelling,
with the orbit unchanged. If the parent has coordinates `(D,E)`, take
width w in the second coordinate about round(uE/D) at first coordinate
u, extending ⌊w/2⌋ rows beyond either end. Use center zero for D = 0.
Only edges of the restricted mask are retained. The computed numerator
is rounded down at scale 2¹²⁸. The driver saves each selector atomically
and fingerprints the full ordered list of induced graphs.

Sum these contributions with their original weights to get Lᵢⱼₕ ≤ Kᵢⱼₕ.
Then 0 ≤ Σⱼ,ₕ (Kᵢⱼₕ − Lᵢⱼₕ) ≤ dᵢ := Rᵢ − Σⱼ,ₕ Lᵢⱼₕ. For any t > 0
and positive multipliers xᵢ, the row sum at tilt qt with weights wᵢxᵢ is
at most

  [ Σⱼ,ₕ Lᵢⱼₕ tʰ xⱼ + dᵢ max_{j,h} (tʰ xⱼ) ] / xᵢ.

The maximum includes **all** possible pairs (j,h) in this row, even
those whose computed lower bound vanishes. This follows by placing all
remaining mass at the largest multiplier. No assumption on its
distribution or independence across exits is needed. For `--reweight`
the verifier reconstructs the supports and checks the original row
verdict, both source hashes, the tilt qt > 1 and all four strict
inequalities with rational arithmetic. Integer iteration and a search
on a grid of step 10⁻⁶ provide candidate multipliers and t. Only the
resulting inequalities are needed; no optimality of the search is used.

### 3.5. Finite masks, rounding and restarts

The aligned H mask of radius R uses |2x+y+b−o| ≤ R at site `(b,x,y)`
with root orbit o, and bottom ≤ y ≤ top. On T use a = −x, b = x+y,
|a−b| ≤ R and bottom ≤ a,b ≤ top. The primitive height is a+b.
Deleting the fixed forbidden vertices and taking the component of the
root gives the finite graph for a row. Deleted vertices are excluded
from the exit list.

The Python integer sweep rounds masses outwards at scale 2¹²⁸. The
packed C++ sweep (mode 3, or 4 with paired exits) rounds nonnegative
products and sums upwards in binary64 and converts the final bound to
an integer ceiling at the same scale. Compile with `-fno-fast-math
-ffp-contract=off`. Each orbit or entrance has an atomic JSON checkpoint.
Long packed sweeps also save the ordered state table and accumulator
approximately every 90 seconds, keyed by the full input payload. The
summary verifier checks all row numerators against 2¹²⁸, the orbit
maxima, root coordinates, version, mask and tilt. Old checkpoints are
incompatible with the corrected exit convention.

The optional `--pair-masses` implementation in `analysis/site_pair_masses.hpp`
shares each unmarked partition across different locations of the marks.
For k open blocks, before the root is processed its k+1 entries correspond
to no selected terminal or to one terminal in each block. After the root,
k entries place the root alone and k(k−1)/2 entries place the two marks
in distinct unordered blocks. Once both marks exist, only their merger
matters; exchanging them gives identical future transitions and forbids
further selections. Thus their masses may be added. Both site branches
map the old blocks through the same partition update for every placement.
Pay for a merger before projecting off blocks that leave the frontier.
Discard a pending connection only if a required block has disappeared
without a merger. This is an exact regrouping with outward rounding.
There is no planarity filter. This layout has a distinct checkpoint key;
its cap and peak count logical mass slots, including unused zero slots.

The sparse implementation keeps the same partition order. After processing
the root, it stores only the nonzero entries of each block, in pages with
32-bit indices. A missing entry is exactly zero. It unpacks a block into
slot order before propagation, preserving the order of additions. The old
metadata field `allocated mass slots` still counts the entire logical array.
The snapshot header distinguishes sparse and dense payloads. At a state
limit the sweep checkpoints the input table to the interrupted step and
the subtotal **before** that step. Under `--resume-from`, the driver checks
the entrance prefix, recalculates the source snapshot name from the full
protocol at the old cap and copies it atomically under the raised cap.
`--resume-digests` pins both source SHA-256 values. A control forces a
third-row interruption, resumes dense and sparse snapshots and compares
each complete record to an uninterrupted run. Incomplete jobs provide no
standalone rate bound.

With `--pair-masses --cliques`, a closed eligible position and an
eligible singleton share a placeholder. Its mark slot represents only
histories in which that component actually carries a mark. In such a
history the first future open neighbour receives the mark. Every later
open neighbour is adjacent to the first, so u has no further role in
connectivity. The tag merger is counted even when both tags disappear
from the next cut. The unmarked slot needs no information about the
occupancy of u. For the conditional weights of Section 3.2, a site
remains ineligible until **all** later queries of its occupancy have
been processed. Eligibility is computed from the actual remaining
neighbours in the finite graph, after the entrance deletions. The
binary checkpoint format and JSON fingerprint distinguish this layout.

**Independent integer replay of exits and tubes.** `site_exit_replay.py`
rebuilds the two lattices, predecessor deletions, root components,
parent priorities and restricted tube graphs from coordinates. It works
without imports from the original transfer code. In a descending height
sweep a future vertex keeps its slot until tested. A separate bit for each
pending first parent records its actual occupation until the last query.
The sweep checks that all queried parents precede the corresponding
selectors. A tube uses its own longitudinal order and a single unit charge
at its destination, with the first parent deleted for a second selector.

`site_exit_replay.cpp` eliminates tested vertices as in Section 2.3, with
two permanent marks instead of one. Before the root, a single mark is
a selected terminal. After the root a single mark is the root itself.
When both exist, their order is immaterial. Each unselected history
continues with its original mass and, at an open charged site, also
produces a copy multiplied by the charge, with that site marked as the
terminal. This sums over the possible choices by linearity. A closed
root contributes zero. When an open site meets both marks, or the
second mark is created in contact with the first, accumulate the mass
before forgetting the site; the untested bits sum to probability one.
If a mark loses all neighbours without a merger it can no longer
contribute. Edges redundant through the same mark can be omitted.
These rules preserve every connection for every completion, with no
planarity assumptions.

For mass X in units of 2⁻⁹⁶ and p = a/b, put k = ⌊aX/b⌋ and let e
indicate nonzero remainder. The upper children are k+e and X−k, and
the lower children are k and X−k−e. Charge factors use directed rounding
on a 2⁻⁶⁴ grid. The program checks integer overflow and performs the
scaled product by splitting off the low 64 bits. Each new 96-bit-grid
numerator is multiplied by 2³² to compare to the original grid: it must
be at most the recorded upper row or at least the recorded tube lower
bound, respectively. A zero lower bound for a disconnected tube remains
zero. The raw one-step verdict is checked separately. Per-sweep snapshots
are keyed by checker source and input; completed entries are committed
atomically. `--check` validates the inputs, geometry, protocol digests and
directed comparisons in a saved report. A fresh `--out` recomputes the
integer sweeps.

The implementation also permits a finite bulged mask: an outer half-width is
used near the longitudinal ends and a larger inner half-width on a specified
interval containing the root. This is still an ordinary finite set B, so the
same first-exit argument applies. The mask is recorded in the JSON result and
does not change the no-pruning requirement. It is a computational device for
spending frontier states where they reduce the weighted exit sum; it is not an
infinite-width or extrapolation argument.

### 3.6. Overlap of continuations at neighbouring exits

The option `--bridge EXIT TUBES` uses the same finite computations as
`--reweight`. It subtracts a proved part of the overlap in the union
over exterior sites. On H the last-contact decomposition of Section 3.2
with one parent has precisely the coefficients of Section 3.1 before
the subtraction. On T keep the first-reached rule of Section 3.2.

Define fᵢ,ₙ as in Section 3.1 with at most n edges and take the maximum
Mₙ over displacements and types. It is finite by finite range. Given
the root cluster C in the restricted mask, call z a contact if it is an
allowed exterior site adjacent to C. At each contact let x_z denote the
selected parent. Condition on the exploration in Section 3.2 and resample
the tested sites independently, keeping the untested sites. Conditional
on the exploration the resulting field has the full product law.

For a target outside the mask consider two events in this field:

* A_z: an open path from z to the target avoiding N[C] except z,
  with at most n−dist(root,z) edges. A negative budget gives the empty
  event. Here dist is the unrestricted graph distance.
* B_z: an open path from z to the target avoiding N[x_z] except z,
  with at most n edges.

The original connection implies some A_z by taking its last contact.
That suffix uses only untested sites. Earlier entrance exclusions may
be dropped. Also A_z ⊆ B_z. Write a_z, b_z for their conditional
probabilities. For a fixed z and selected parent, b_z is fⱼ,ₙ at the new
entrance and is independent of the rest of C.

Write u_z for the **first** possible parent, whether reached or not,
and I_z for the event of reaching u_z inside the mask. This event is
increasing. On I_z, x_z = u_z. No saving is charged to a selector
requiring a closed parent. A directed edge w → z in the certificate
stores two simple paths:

1. an internal path from u_z to u_w;
2. an external path from z to w, avoiding N[u_w] except w, of length
   at most dist(root,z).

Suppose I_z and I_w hold. If A_z occurs and the external path is open,
then B_w occurs: concatenate the paths at z and remove loops. The
distance condition ensures the length is at most n. Both continuation
events use the **same** product field.

**H.** Colour the exterior sites with two colours, retaining edges only
between opposite colours. Fix one colour as anchors. Cover the union by
the B_w of all reached anchors and the A_z at other contacts where no
incoming path from a reached anchor succeeds. For a fixed non-anchor z,
each candidate needs four opens besides u_z and z: the vertices after
u_z on the internal path and after z on the external one. These sets
are pairwise disjoint for the different candidates at that z. They need
not be disjoint for different z.

Conditional on C and z open, A_z and the event that some external
path to a reached anchor is open are increasing. By Harris's inequality
the uncovered probability is at most b_z times the probability of no
such path conditional on z open. To average this last probability on
I_z, it suffices that all internal sites after u_z on the corresponding
path were open in the original field: then u_w is reached. Use an
independent copy of the external path sites for this average, since their
conditional product law is fixed. The union of these sufficient events
is increasing in the original and independent variables. Conditioning
on I_z can only increase its probability. With k paths the unconditional
probability is 1−(1−p⁴)^k. Average the bounds for the two choices of
anchor colour. The fraction saved from P(I_z)b_z is at least

  δ_z = [1−(1−p⁴)^k]/2.

**T.** Both paths are single edges. Retain directed edges of strictly
decreasing height with in-degree and out-degree at most one. For a fixed
exploration activate only edges with I_w and I_z. Put U = P(⋃ A_z | C)
and S = Σ b_z − U. First S ≥ Σ(b_z − a_z). Second, S bounds the sum
of P(B_w ∩ A_z | C) over active edges. Indeed, in any realization with
k positive B events there are at most max(0,k−1) edges between them:
the graph is a union of paths. When an A event occurs, its B event
is positive as well. Each active edge contributes at least p a_z, since
A_z and the opening of w imply B_w and Harris's inequality applies.
Combine the second inequality with weight 1/(1+p) and the first with
weight p/(1+p). As each head occurs only once,

  S ≥ [p/(1+p)] Σ_{active w → z} b_z.

Conditional on I_z, the adjacent first parent u_w is open with
probability at least p, again by Harris. This suffices for I_w. Thus the
fraction saved at each head is at least δ_z = p²/(1+p).

In either family these deductions precede the use of the positive
weights in the bound for Mₙ. The remaining coefficients are nonnegative.
As in Section 3.1, strict row inequalities bound Mₙ uniformly in n;
letting n increase gives the plane bound. The length cutoff also allows
the external connectors to leave any finite spatial box.

Replace each first-selector tube lower mass L by (1−δ_z)L in the fixed
term of Section 3.4. Leave the remainder dᵢ and its support unchanged:
this is conservative even if the true selector mass exceeds L. The
saved amount at the original tilt in each row is Σ δ_z L over first
selectors. For a larger occupation s the same saving is valid at the
original tilt, since both δ_z and P(I_z) are nondecreasing. Section 5.1
transports the original row bound first, then subtracts the saved amount
before rounding up. The JSON stores the paths, H anchor sets, rational
savings, multipliers and new rows. The independent arithmetic check
verifies each path by edge incidence and checks the distance, colouring,
disjointness and degree conditions.

### 3.7. Compulsory steps and alternative parents

`--local-overlap` refines the preceding discounts. Include targets at
the exterior contacts in the bounded set of near targets in the argument
for Mₙ. Thus every A_z under consideration uses a first edge from z.
The maximum over near targets still has a constant bound independent of n.

**Two-site conditional bound.** Suppose an increasing event E implies
that at least one of two specified sites is open. To bound from below
the conditional mean of an increasing nonnegative payoff, first fix
the two bits. Harris's inequality bounds the conditional mean on the
remaining sites below by the ordinary product mean for those bits.
The law of the bits given E is a mixture of product laws conditioned
on nonempty upper sets excluding 00. Indeed, fix the remaining sites
to see such an upper set, or use the level sets of the conditional
probability of E. These upper sets require the first bit, the second
bit, either bit, or both. Requiring both maximizes the payoff.

In particular consider a payoff with unconditional mean a+b+c, vanishing
at 00, where a needs the first bit, b needs the second, and the correction
c needs both. These three terms are the corresponding monomials in the
two bits averaged under the product law. The lower bound is

  Fₚ(a,b,c) = min((a+b+c)/(2p−p²), (a+c)/p+b, a+(b+c)/p).

**H.** For an exit with two incoming paths, check that their first
internal steps exhaust the neighbours of u_z in the mask and that their
first external steps exhaust the neighbours of z other than u_z. Assume
u_z differs from the root. Let i,j be the internal lengths; the
external lengths are 4−i, 4−j. Write r = p^(4−i), s = p^(4−j).

Given the exploration and z open, A_z requires at least one of the two
first external steps. If both anchors are reached the lower bound on the
probability of a successful external route conditional on A_z is
e = Fₚ(r,s,−rs), using disjointness of the two routes after z. For only
one reached anchor the bound is r or s by Harris. These quantities form
an increasing payoff in the reached anchor set. As in Section 3.6 use
the constant b_z to bound the uncovered mass, and lower bound anchor
availability by the two disjoint internal paths. Conditional on I_z at
least one first internal step must be open. Applying the two-site bound
again gives the discount after averaging over colours:

  δ_z = Fₚ(p⁴,p⁴,(e−r−s)p^(i+j))/2.

With one path exhausting the internal neighbours, its first internal step
is compulsory and the discount is p³/2. For a root parent or incomplete
internal coverage retain Section 3.6. These bounds persist at every larger
occupation. Each of the four conditional laws of the bits increases with
p (for the “either” law the probability of 11 is p/(2−p) and the other
two patterns are equiprobable). The remaining independent variables also
increase. Taking minima of these increasing expectations preserves the
lower bound, first on the outside and then on the inside.

**T.** Keep the directed paths w → z of Section 3.6. For a fixed
exploration an active edge may now certify P(B_w ∩ A_z | C) ≥ c_z a_z
with 0 ≤ c_z ≤ p. Use c_z = 0 for unused edges. The same two inequalities
for the union slack, with the same weights, give

  S ≥ Σ c_z b_z / (1+p).

Indeed the second bound supplies c_z a_z, and the first supplies at least
c_z(b_z−a_z) after multiplying by p. The in-degree bound is essential.
Each coefficient is averaged separately conditional on the selected parent
of z, for which b_z is fixed.

Write u and x for the first parents of z and w. When u is reached, x is
reached with conditional probability at least p. In that case c_z = p.
If u is also the second parent of w and x is closed, then w is a contact
with selected parent u. The direct route via z is forbidden for B_w.
Instead the checker exhibits a path w,y₁,y₂,y₃ whose last three sites
are exactly the neighbours of z outside N[u]. The next step of A_z
is one of those sites. Opening w,y₁,y₂ suffices to join that suffix,
using at most three edges in place of its initial edge. Require
dist(root,z) ≥ 2. Harris gives c_z = p³ in this case. Thus the first
selector discount here is (p²+(1−p)p³)/(1+p).

For a second selector at z, condition first on u being closed. Reaching
the second parent is increasing in all remaining bits. A certified
internal path of length d from that parent to x avoids u, so the
conditional chance of reaching x is at least pᵈ. The direct external
edge gives c_z = p when x is reached. The discount for this selector
is p^(d+1)/(1+p). Both formulas increase on (0,1). The two cases use
the same directed edge and are mutually exclusive.

### 3.8. Retaining the overlap discount on unknown mass

With `--selector-support` (also implied by `--local-overlap`) use one
index e per selector, including every zero lower bound. Write j(e), h(e)
for its type and height, Lₑ for its original lower mass and Dₑ = 1−δₑ.
The upper row at tilt qt with weights wᵢxᵢ is

  [ Σₑ Dₑ Lₑ t^h(e) xⱼ₍ₑ₎ + (Rᵢ−Σₑ Lₑ) maxₑ Dₑ t^h(e) xⱼ₍ₑ₎ ] / xᵢ.

This follows by applying the maximum to each nonnegative residual
individually. Grouping equal (j,h) pairs requires the **largest** Dₑ
within each group. The verifier retains the original one-step verdict;
the refined inequalities can be strict even when that verdict is false.

### 3.9. Several contacts along the boundary

`--contact-chains` uses the same A and B events as Section 3.6. For each
fixed cluster C, the resampled field has product law. Thus for calculations
involving only C and this field we can generate C from one product field
and take the entire second field independently. In particular, on a fixed
selector at z the event B_z in the second field uses only that selector's
parent. We exclude targets equal to any contact from the recursion as in
Section 3.7.

**H: sharing the charge within a component.** Make an undirected graph on
the reached contacts by retaining a reversible arc when its exterior path
is open in the second field. The interior path is a sufficient condition
for a neighbouring parent to be reached; it need not be used to define
the graph. The checker requires degree at most two, both orientations
of each arc, and verifies every simple route z,w,y of two edges.
The concatenated exterior path avoids N[u_y] except y and has length
at most dist(root,z); analogous checks hold for one edge.

If A_z occurs, every contact within two graph steps has its B event:
append the corresponding exterior path to the original suffix. A component
of size c with such a z therefore has at least min(c,3) B events. Pointwise,

  1{some A_z} ≤ Σ_z 1{B_z} / min(c_z,3),

where c_z is the size of the component containing z. Apply this inequality
before inserting the tilt and entrance weights.

Given I_z and B_z, lower bound the expected saving 1−1/min(c_z,3).
For each of the at most two neighbours take the conjunction Eᵢ that the
interior path in the first field and the exterior path in the second are
open, omitting the already open u_z and z. Let Fᵢ require the same along
the next edge as well, or be empty if there is no next edge. Two new
contacts are guaranteed if both E events occur, or if just one occurs
and its F event occurs. The saving is thus at least the expectation of

  ½ 1{E₁ ∪ E₂} + ⅙ 1{(E₁ ∩ E₂) ∪ F₁ ∪ F₂}.

This payoff is increasing. Apply the upper-set argument of Section 3.7
to the compulsory first bits in each independent field: a step from u_z
toward the root in the mask, unless u_z is the root, and a step from z
other than u_z. For a fixed upper-set law requiring an open site in D,
the probability that every site of S opens is p^|S| divided by
1−(1−p)^|D| if S intersects D, and p^|S| otherwise. An empty D means
there is no condition. Compute each intersection by taking unions of
required sites separately in the two fields. Minimize over the two
bit laws independently. As in Section 3.7, each admissible law is
stochastically increasing in p, so the bound persists at larger occupations.

**T: follow a suffix to a contact where it will be counted.** Read the
arcs w → z of Section 3.7 in the reverse direction, from z to the higher w.
Use only the recorded eligible steps. For a given C and resampled field,
skip the contribution at z if either of the following rules applies.

1. The first parent x of w is reached and w is open. Prepend w to the
   current path, at cost one.
2. The selected parent of z is its first parent u, and w has the same
   selected parent u as its second parent. Use the checked detour of
   Section 3.7 when w,y₁,y₂ are open. A path from z avoiding N[u] except
   z must start at one of y₁,y₂,y₃. Replace that first edge by the path
   from w to this first site. The extra length is at most two.

Start at any successful A_z. At a direct step to w the existing prefix
must avoid N[x] except w. The checker verifies this for the union of
all earlier direct and detour vertices, starting with the original z.
The original suffix after z already avoids N[C], which includes N[x].
At a detour step the current path already avoids N[u] except its start;
remove loops before replacing the first edge. Its new prefix avoids
N[u] except w. These properties give the required avoidance inductively.

Each step increases height, so the procedure terminates. For a site
with no eligible step let both extra-length budgets be zero. At z with
successor w, use 1+L₁(w) for L₂(z) and also for L₁(z), maximizing the
latter with 2+L₂(w) if a detour is allowed. The subscript is the selected
parent index. The checker requires L₁(z) ≤ dist(root,z) at each eligible
site; in T coordinates this distance is max(|a|,|b|,|a−b|). The final
unskipped contact therefore has a B event within the n-edge allowance.
Consequently the union is bounded by the sum of **unskipped** B events.

Conditional on the first selector at z, x is reached with probability
at least p. The direct rule saves at least a fraction p of B_z in that
case. With a certified shared-parent detour, if x is closed then w has
second parent u, and the saving is at least p³. This gives p²+(1−p)p³,
or just p² without a detour. For a second selector at z the alternate
path of d edges in Section 3.7 gives a saving p^(d+1). Each bound uses
Harris in the independent second field conditional on B_z, and the
interior conditioning of Section 3.7. All these savings increase with
occupation. No discount is taken on an ineligible step. The terminal
contact argument replaces the two slack inequalities of Section 3.7.

### 3.10. Bounds from the next entrance

`--next-steps` retains the component and chain constructions of Section 3.9.
It also bounds what a terminal contact can contribute through each of
its possible next neighbours. Write s for the occupation being tested
(s ≥ the recorded p), Q for the new tilt, and Vᵢ = wᵢxᵢ for the positive
weights. For a contact z with selected parent u and type j, divide
probabilities by J = Mₙ Vⱼ Q^(h(z)−h(target)), with Mₙ as in Section 3.6
using Q and V. In particular b_z/J ≤ 1. We can exclude targets at distance
at most one from any contact by enlarging the fixed set of near targets.

For a neighbour y of z outside N[u], let k be its entrance type with
predecessor z. Put

  r_y = s Q^(h(y)−h(z)) Vₖ/Vⱼ.

On a simple path witnessing B_z take the **last** neighbour y of z along
that path. Its suffix avoids N[z] except y. Conversely such a suffix of
length at most n−1 avoiding N[u] gives a path for B_z when z is open.
Keep the N[u] exclusion for this equivalence; dropping it only for the
upper bound gives the charge r_y in units of J. The factor s pays for z,
since the successor two-point function already includes y. This event
uses no other neighbours of z. It is independent of any specified states
at the other neighbours. This observation lets us keep factors for both
open and closed neighbours below.

**H.** Let the two possible neighbours be y₁,y₂. Fix all the bits of the
second field except z,y₁,y₂. Let K be the subset of the two neighbours
having the required suffix when their own site is forced open. Then B_z
holds exactly when z and some member of K are open. Let b = b_z/J and
let d be the part of b for which both neighbours are available, K = {1,2}.
Adding the two individual charges counts this part with multiplicity
2/(2−s). Thus

  b + s d/(2−s) ≤ r₁+r₂.

Let δ be the component saving of Section 3.9, and δ₁ the minimum from
the same calculation with the **exterior** law restricted to the two
single-bit laws. Then δ₁ ≥ δ. The saving in units of J is at least
δ₁(b−d)+δd. To justify this use of the two laws, first fix the two
neighbour bits and z open. The sufficient payoff of Section 3.9 and
the connection event are increasing in the remaining second-field bits.
By Harris their joint mean is at least the product of their means, also
after averaging the independent interior field conditional on I_z.
Now expand just the connection probability by the distribution of K.
For each K the other factor is averaged over the original product bits
conditioned on at least one open member of K. For singleton K this gives
δ₁; for double K it gives δ. This order avoids conditioning the payoff
on an event specifying the exact set K, which need not be increasing.
Both lower bounds calculated at p persist at s as in Section 3.7.

Set c = (δ₁−δ)(2−p)/p. Since s ≥ p and r₁+r₂ ≥ b, an upper bound for the
remaining charge is (1−δ₁−c)b + c(r₁+r₂). Use this only for c ≤ 1−δ₁,
then replace b by 1. Take the smaller of

  1−δ,     1−δ₁−c + c(r₁+r₂).

**T.** Use this refinement only for an eligible first selector with the
shared-parent detour w,y₁,y₂,y₃. The first parent x of w is reached with
conditional probability at least s. If reached, the unskipped contribution
is at most 1−s: w is independent of B_z, since w belongs to N[u]. If x
is closed, w still has parent u. Use the following refinement of the
detour on the actual path being followed. When w is open, redirect to w
if the path visits y₁, if y₁ is open and it visits y₂, or if y₁,y₂ are
open and it visits y₃. Join at that visit and erase loops. The added
length is at most two, since the visit replaces at least one edge.
All new prefix vertices were already included in the checked detour.
The height ordering, later forbidden sets and length budgets of Section
3.9 are unchanged.

Consequently every path that terminates unskipped in this case fits one
of the following charges:

* w closed: at most 1−s.
* w open and y₁ closed: its last neighbour is y₂ or y₃. Use
  s(1−s)(r₂+r₃).
* w,y₁ open and y₂ closed: a path visiting y₁ would have been redirected.
  Only y₃ remains as last neighbour. Use s²(1−s)r₃.

There is no terminal charge when w,y₁,y₂ are all open. The displayed
bounds use the last-neighbour exclusion, so the prescribed local bits
are independent of the remaining suffix. The extra terms are nonnegative
and the conditional probability that x is closed is at most 1−s.
The new bound after averaging is therefore

  1−s + s(1−s)² [r₂+(1+s)r₃].

Take the smaller of this expression and the original Section 3.9 charge.
Both bounds apply to the same terminal event: the new redirection
includes every old detour. All second selectors keep their old bound.

**Implementation.** The two alternatives, after multiplication by xⱼ,
are nonnegative linear forms in x. At each trial tilt and occupation
the verifier evaluates their minimum separately for every distinct
selector rule. For Section 3.8 the residual uses the maximum of these
minima over the full support. Section 5.3 transports the undiscounted
masses; apply the comparison only after transport at the new occupation.
The recorded `saved_lower` is still the original component or chain
saving. The new inequalities are recomputed for every multiplier witness.
Small controls enumerate correlated neighbour availability on H, all
local detour bits on T and the ungrouped charges before taking a residual
maximum. The independent arithmetic check reconstructs all next types
from the actual neighbour coordinates.

### 3.11. Relations between probabilities at neighbouring parents

`--parent-relations` uses the selector order recorded in the tube file.
At the occupation s being tested, write m(u) for the probability of
reaching u inside the mask. This is the full probability of any first
selector whose parent is u. For an interior path of d edges from u to v,
Harris applied to reaching u and opening the remaining path gives

  m(v) ≥ sᵈ m(u).

The two directions for d = 0 express equality of repeated first-parent
probabilities. For a T exit with ordered adjacent parents u,v put
e = P(v reached, u closed). Then

  s e ≤ (1−s)m(u),   e ≤ (1−s)m(v),

  e ≤ m(v)−s m(u) ≤ (1+s)e.

Here is a direct proof. Remove u,v and fix the other sites. Let A,B be
the respective indicators that u,v can be reached if just that one of
the two is open. If a parent is the root, use the same convention.
With both open they are both reached precisely when A or B holds.
Conditionally, e is s(1−s)B, and the joint reach probability is
s² 1{A or B}. This proves the first inequality; opening u preserves
reach of v, giving the second. The difference m(v)−s m(u) equals
e + s²(1−s)P(B and not A) after averaging. This gives the other two
inequalities. Each is used only when all its terms occur as selectors.

**Shared parent in the T detour.** In the notation of Section 3.10,
on reaching u at z, the event that x is closed is exactly the second
selector at w. Its probability e is unconditional. The bound 1−s
applies to the contribution with w closed for either value of x. When
x is closed and w is open, the additional charge, in units of J for z,
is at most

  e min(s−s³, s(1−s)[r₂+(1+s)r₃]).

The first alternative uses the detour with w,y₁,y₂ open and Harris
conditional on B_z. The second uses the disjoint cases of Section 3.10.
Thus the base charge is (1−s)m(u), and only the extra term is assigned
to the second selector at w. Its coefficient still uses the height and
type of z. The second selector also retains its own ordinary charge.
These estimates apply before splitting off any thinned events.

**Rational verification.** Let mₖ be all selector probabilities in a row,
and bₖ = q^h(k) wⱼ/wᵢ their original weights. Write the bound at the new
tilt, with multiplier x, as Σ cₖ mₖ before division by xᵢ. Each relation
above is a vector A with Σ Aₖ mₖ ≥ 0. For any nonnegative coefficients λ
form prices

  dₖ = max(0, cₖ + Σ_A λ_A Aₖ) / bₖ.

Adding the inequalities and discarding negative coefficients can only
raise the sum. Thus it suffices to check

  Σ dₖ Uₖ + D maxₖ dₖ < xᵢ,

where Uₖ bounds the known part of bₖ mₖ and D bounds the sum of the
remaining parts. At the original occupation use the exact thinned
expectations of Section 3.4; for a larger occupation use Section 5.3.
The relations hold for the **full** probabilities at s. They need not
hold for either part separately.

`analysis/site_parent_relations.py` uses a linear program to propose
positive integer x and nonnegative integer λ after a common rescaling.
The certificate stores the nonzero multipliers with their relation and
selector indices in `parent_dual`. The `--check` path reconstructs the
allowed relations, checks every index and sign, and evaluates all prices
and row inequalities over the rationals without calling the optimizer.
`crosscheck.py` checks each used path by a fresh search in the mask and
starts in probability units. Tests enumerate the four possible access
patterns of a parent pair and every configuration of small masks of
both families. They include an intentionally unsuccessful proposal.

### 3.12. Local paths at a contact

`--local-paths` keeps the inequalities of Section 3.11 and makes three
changes. All three precede the split into tube events and residuals.
Here p is the original occupation, s ≥ p the occupation being checked,
Q the new tilt and V the new positive weights.

**H: how often both inward steps can lead to the root.** Let u be the
parent of z. Suppose u has two neighbours inside the mask. Their other
neighbours in the mask form disjoint sets G₁ and G₂, each of size at most
two. Exclude cases in which the root is u or lies in either of these two
layers. Delete u and its two neighbours. Call branch i available if the
root reaches some open site of Gᵢ in what remains. Opening u and at least
one first neighbour on an available branch is exactly the event I_z:
consider the first visit to a neighbour of u on a path from the root.

Put m = max |Gᵢ| and g = 1−(1−s)ᵐ. Temporarily delete both Gᵢ as well,
and fix the remaining sites. Let Dᵢ ⊆ Gᵢ consist of the sites adjacent
to the resulting root cluster. Some branch is available exactly when
one of D₁,D₂ contains an open site. If both branches are available,
each Gᵢ contains an open site. Write dᵢ for the chance of an open site
in Dᵢ, gᵢ for the corresponding chance in Gᵢ. By independence across the
two sets, the probability of both branches being available is at most

  d₁g₂ + d₂g₁ − d₁d₂ ≤ g(d₁ + d₂ − d₁d₂).

After averaging, the fraction with both branches available among
configurations with at least one available is at most g. To condition
further on I_z, weight the case of one available branch by s and the
case of two by 2s−s², cancelling the common factor for u. The resulting
fraction with both available is at most

  β = (2−s)g / [1+(1−s)g].

For each of the two exterior laws in Section 3.10 (unrestricted or only
one available neighbour), let δ be the corresponding minimum saving
and δ′ the minimum when only one inward branch is available. Replace
the saving by βδ + (1−β)δ′. For this use of the mixture, fix the first
neighbour bits of both fields and apply Harris on the remaining bits to
the increasing payoff and the two connection events. Only then expand
the connection probabilities by the available branches in each field.
This is the conditioning order of Section 3.10. The payoff bounds computed
at p still apply at s, whereas β and the factor (2−s)/s in the exterior
bound use the tested occupation s. When the geometric test fails,
retain the earlier rule.

**T: alternate paths within the mask.** For an eligible second selector
at z let v be the reached parent and u the required closed parent. Let
x be the first parent of the higher contact w. Delete u. On the induced
subgraph of sites whose two graph distances to v and x sum to at most
five, compute the probability P of connecting v to x with v forced open.
With u closed and v open, reaching v and this connection are increasing
in the remaining bits. Harris gives conditional probability at least P
of reaching x. The direct step to w therefore saves at least pP at all
s ≥ p. It adds just one edge to the exterior path irrespective of the
length used inside the mask. The original path of at most three edges is
contained in this induced subgraph. One implementation counts connected
subsets with both endpoints forced open and multiplies by p for x; the
other enumerates simple paths and sums the probabilities of their union
by listing its distinct open supersets.

**T: a shared exterior neighbour.** Consider the detour in Section 3.10
when w is open and y₁ closed. For i = 2,3 let Yᵢ require z open and a
suffix from yᵢ of at most n−1 edges avoiding N[z] except yᵢ, with the
old exclusions retained. Their union has normalized probability at most
r₂+r₃. Fix either ordering (i,j) of (2,3). The three neighbours of yᵢ
outside N[z] form a path. One end c is adjacent to yⱼ; call the other
end t. The verifier checks these incidences. Set

  Rᵢ = s² Q^(h(t)−h(z)) V_type(t,yᵢ) / V_type(z,u).

On Yᵢ with yⱼ and c open, a suffix visiting c or its middle neighbour
also gives a suffix from yⱼ of at most n edges. Replace its prefix of
at least one edge by at most two edges from yⱼ via c, erasing loops.
This enlarged event, with z open, still costs at most rⱼ and covers Yⱼ.
Otherwise a simple suffix must leave yᵢ via t and never visit any other
neighbour of yᵢ. Its tail avoids N[yᵢ] except t. The factors for z and
yᵢ give Rᵢ, and yⱼ and c are independent of this last bound. Near targets
are excluded as in Section 3.10. Harris bounds the part of Yᵢ with yⱼ or
c closed by (1−s²) times its probability. Thus the union costs at most

  U = min(r₂+r₃, r₃+(1−s²)r₂+s²R₂, r₂+(1−s²)r₃+s²R₃).

The prescribed bits w and y₁ do not occur in Y₂ or Y₃. The extra charge
assigned to the second selector of w is consequently bounded by
min(s−s³, s(1−s)(U+s r₃)). The argument about enlarged events is only
an upper bound on this terminal charge. It leaves the directed chain,
its length budget and the available redirections unchanged.

### 3.13. Simultaneous reach and long triangular chains

`--joint-contacts` uses the same unpruned row and tube inputs as
Section 3.12. All probabilities below refer to the tested occupation
s ≥ p unless a different argument is displayed.

**Two sites joined by a short path.** Let m₀,m₁ be the probabilities of
reaching the two endpoints of a simple path of d edges inside the mask.
Let J be the probability of reaching both. Then

  J ≥ α_d(s) (m₀+m₁),   α_d(s) = sᵈ/(1+s^(d−1)).

Fix the sites off the path and use conditional probabilities initially.
If neither endpoint can be reached, the bound holds. Otherwise opening
the entire path suffices, so J ≥ s^(d+1). Also J ≥ m₀m₁ by Harris, and
each marginal is at most s. For m₀+m₁ ≤ s+sᵈ use the first inequality.
For a larger sum S, the smallest product for marginals at most s is
s(S−s), and s(S−s)/S increases with S. The two bounds agree at S = s+sᵈ.
Average over the fixed sites. The same result holds with a site off the
path required closed, including the closure probability in all three
terms.

The main checker independently obtains the coefficient for d = 1,2,3.
After conditioning off the path, each remaining external component
adds a clique on its neighbours on the path. Allow arbitrary extra edges
and any nonempty set of path sites accessible from the source when open.
If the root lies on the path it alone is initially accessible. Enumerate
the 2^(d+1) occupations and count both hits and the sum of the two hits
by open count. There are respectively 2, 6 and 21 distinct pairs of count
vectors. The minimum ratio of their exact expectations agrees with the
formula above, which the separate arithmetic checker uses directly.

**H: reserve part of a component saving.** Fix contact z with reached
parent u. For a neighbouring contact w, let I_w be the event that its
parent is reached. Denote its prescribed exterior path, with z omitted,
by D_w. Use only vertices z with two neighbours w,y in the contact graph
of possible arcs. For each exterior first-step law L of Section 3.9,
choose a common coefficient κ_w satisfying

  0 ≤ κ_w ≤ [Pₚ(D_w open | L) − Pₚ(D_w ∪ D_y open | L)] / 2.

The implementation also caps κ_w at 1/16 for the three-edge interior
path in a pair of lengths 1,3, and at 1/24 for lengths 2,2. Other arcs
reserve zero. The checker verifies the inequalities for each law.

To justify the subtraction, use the actual reached neighbours in E
of Section 3.9, keeping the original sufficient two-edge paths for F.
Fix the interior field. Apply Harris to the exterior payoff and the
suffix event after fixing the first bits. Expand the suffix probability
over the available exterior neighbours as in Section 3.10. For each
resulting law L the increasing exterior payoff can be evaluated at p
for a lower bound. In this average, changing I_w from false to true
increases the payoff by at least κ_w: on D_w open and D_y broken, the
saving increases by at least 1/2. This remains true whichever other
neighbours were already reached. The two-edge indicators can only add
to the saving.

Consequently, after subtracting Σ_w κ_w 1{I_w}, the averaged residual
payoff is increasing in the interior field with u open. Bound it from
below by using just the prescribed interior path conjunctions for the
neighbours, also in the subtraction. Apply the interior Harris and
availability calculations of Sections 3.9–3.12 to this residual. These
steps give δ and δ₁ for the residual, indexed by the same exterior
laws. The reserved part contributes b Σ_w κ_w J_uw in the units of
Section 3.10, where J_uw is unconditional simultaneous reach and
b = b_z/J in that section's normalization. The exterior field is
independent of the interior one.

In the direct charge and in the alternative using c, replacing b by 1
is valid provided the respective coefficients 1−δ and 1−δ₁−c are at
least Σ_w κ_w: indeed J_uw ≤ m(u). Check this separately for each
alternative. From the resulting charge subtract

  Σ_w κ_w α_d(s) [m(u)+m(u_w)].

Each term uses the original contact z's new height and entrance weight.
All signed coefficients are combined in probability units before the
clipping and residual test of Section 3.11.

**T: two reach events with the same closed parent.** At a second selector
of z, write v for the reached parent and u for the closed first parent.
Use this rule when the next contact w has ordered parents x,u and an
alternate path from v to x of d ≤ 3 edges avoids u. Write e_z and e_w
for the two second-selector probabilities. With u closed the two
unconditional endpoint masses are e_z and

  P(x reached, u closed) = m(x) − m(u) + e_w.

Indeed x and u are adjacent. If one is reached and the other is open,
both are reached. Conditional on reaching both v and x with u closed,
opening w permits the direct step. Harris in the resampled field gives
a saving at least s times the simultaneous reach probability, in units
of the original continuation bound at z. Replace the alternate-path
saving on this selector by

  s α_d(s) [e_z + m(x) − m(u) + e_w].

This uses a single saving for the direct step. The detour cost assigned
to e_w by Section 3.11 is retained.

**T: pay for exceeding the path length.** Allow the complete directed
paths of Section 3.9, subject to the same forbidden-neighbourhood tests.
Starting at z, let k be the first prefix length for which the worst
additional cost can exceed dist(root,z). Each direct step costs one and
each detour costs at most two. Detours are allowed only at certified
positions and never consecutively. To maximize their number in a prefix
one can always use the first available position: shifting the first chosen
detour there cannot forbid any later chosen detour. The second checker
instead propagates separate maximum costs for the two parent indices
and computes distances by breadth-first search.

Follow the original A_z suffix until a terminal charge or a length
overflow. In the latter case the first k successor contacts had to be
open. Conditional on the explored cluster, the successors are fixed
along a unique chain, have strictly increasing heights and, if visited,
belong to N[C]. If any required successor is absent the overflow is
impossible. Otherwise these k distinct bits are independent of A_z,
whose suffix avoids N[C] except z. No conditioning on earlier successful
steps is needed. Thus the exceptional probability is at most sᵏ a_z
and hence at most sᵏ b_z. Add sᵏ to the original charge at z for each
of its selectors, without any overlap discount on that addition. If
no prefix can overflow, the additional charge is zero. Every remaining
terminal path has the original n-edge allowance. This argument keeps
the finite-length maximum Mₙ throughout.

### 3.14. Conditioning on several adjacent parents

`--contact-profiles` changes the charge calculation in Section 3.13.
The underlying mask, the two independent fields, the path-length checks
and the source sweeps stay the same. Use the actual comparison occupation
s, including after transport.

**H: five consecutive contacts.** At a contact z, take two successive
reversible arcs in each direction as in Section 3.9. Require that the
two interior arms together form an induced path of nine distinct sites
numbered 0,…,8. The five parents have indices

  0, 4−d, 4, 8−d, 8,   d ∈ {1,2}.

The middle parent belongs to z. Call its immediate neighbours in this
list L and R, with the shorter interior arm on the left in case d = 1.
At the three middle parents every in-mask neighbour must lie on the path.
At each of the other six sites at most one edge may lead into the fixed
complement, and the root must be off the path. Require that the two
exterior arms form a simple nine-site path with z in the middle and
first arc lengths 4−d and d. The two first exterior sites must exhaust
the possible steps out of z with the predecessor deletion. The original
arc tests still apply in both directions. Use Section 3.13 where the
additional tests fail.

Fix the original sites off the interior path. The connected components
of the fixed open subgraph partition the incident ports, with a separate
distinguished label for the root cluster. Unattached ports can be
singletons. Two open ports in the same block communicate through that
component, so contract each block to a clique and start from the open
ports in the root block. This representation is exact because every
port has at most one edge to the complement. A closed root or an empty
root block contributes zero to all five reach probabilities. Enumerate
all partitions of the six ports and the root label, allowing even those
that cannot arise in the embedding. For each partition enumerate the
512 possible occupations of the path. No connection through the
complement depends on the nine remaining site bits.

For a fixed partition write m, m_L, m_R for the probabilities of reaching
the central parent and the two adjacent parents. In the second field use
the single-left, single-right and double laws of Section 3.10, indexed
by K = L,R,LR. For each law, let C_K be the expectation of

  1{central parent reached} / min(3, 1 + number of other contacts reached
  within two steps of z in the open contact component).

Here we use only the four displayed arcs. A neighbouring contact counts
if its parent was reached and its exterior arc is open; a contact two
arcs away also needs the intervening contact and the second open arc.
Averaging this charge gives an upper bound by Section 3.9. More precisely,
after fixing z open and the two exterior first bits, the charge decreases
as the other exterior bits open, and B_z increases. Harris bounds their
joint expectation above by the product of the expectations. Expand only
the B_z factor using the distribution of K as in Section 3.10. This
order permits arbitrary correlations between the exterior arms and
the available suffixes.

Define D = d s³/10 and E = s³/5. These are fixed choices of coefficients
in the comparison. For each law compute

  F_K = max (C_K + D m_L + E m_R) / m

over the enumerated partitions with m positive. Also compute F₀ with
C₀ = 0. Every nonempty root block has m positive by the all-open
configuration. Hence these inequalities also hold after averaging the
first field. In units of J from Section 3.10 let λ_L, λ_R, λ_LR be the
parts of b_z/J from the three availability laws. They are independent
of the original interior configuration. The remaining weight is
λ₀ = 1−λ_L−λ_R−λ_LR ≥ 0. The last-neighbour bounds give

  λ_L + λ_LR/(2−s) ≤ r_L,   λ_R + λ_LR/(2−s) ≤ r_R.

For instance, when both neighbours are available, the left exit has
probability s and the union probability is s(2−s). Thus the total
charge in units of J is bounded above by

  m (A + B r_L + C r_R) − D m_L − E m_R

for any B,C ≥ 0 with A ≥ F₀, A+B ≥ F_L, A+C ≥ F_R and
A+(B+C)/(2−s) ≥ F_LR. The extra law F₀ is essential when b_z < J.
The two negative terms use the weight and height of z. They replace
the joint credits of Section 3.13 at this contact. Apply the clipping
of Section 3.11 only after combining all the signed contributions.

`analysis/site_contact_profiles.py` propagates sets of configurations
in parallel with integer bit operations. The ten reach and intersection
counts by open cardinality give 460 and 535 distinct profiles for d = 1
and d = 2. The exterior expectation follows by counting a first hit
with saving 1/2 and a second hit with additional saving 1/6. The solver
uses a finite list of feasible A,B,C; exact verification takes the least
charge on this list. The independent checker floods each interior subset
separately, enumerates the 256 exterior patterns and maximizes the primal
bound Σ_K λ_K F_K. For fixed λ_LR, allocate the remaining weight to the
two singleton laws in decreasing price order up to their ceilings, with
the rest at price F₀. Checking the endpoints and the breakpoints of
this piecewise linear function suffices. The two answers must agree.

**T: all four inward neighbours.** For the second-selector comparison
of Section 3.13 suppose the path from v to x avoiding u consists of
exactly the four in-mask neighbours of u, and u is not the root. Write
J₀ for the probability of reaching v and x with u closed, and
E₀ = e_z + m(x) − m(u) + e_w for the corresponding sum of marginals.
Then a second lower bound is

  J₀ ≥ E₀ − (1−s) [m(v)+m(x)−s m(u)].

To verify it, fix all sites outside these five. When u is removed, the
four sites form a path with a set of source vertices and possibly
additional edges through fixed components. A path vertex can touch
several such components. Allow all 15 nonempty source sets and all
eight subsets of the three possible extra edges. If the root is on
the path, take just that vertex as the source. No source gives zero
throughout, as u has no other neighbour in the mask.

For a fixed occupation of the four vertices let G indicate an open
source. With u closed let H indicate that at least one endpoint is
reached and P indicate that both are reached. Let Z count the open
endpoints. With u open, u is reached exactly on G and the number of
reached endpoints is ZG. The desired slack divided by 1−s is therefore

  E[ s(ZG−H) + (1−s)P − s²G ].

For a mask with k open vertices and G = 1, add P, Z−H+P and Z−H−1
to coefficient indices k, k+1 and k+2 in the basis sⁱ(1−s)^(6−i).
The other masks add zero. The 120 wirings give eleven distinct vectors
with nonnegative integer coefficients, including one all-zero vector.
The independent checker instead sums the event probabilities over all
32 five-site configurations for every wiring at the specified s.

Both this bound and α₃(s)E₀ from Section 3.13 lower-bound the same J₀.
Use a convex combination before multiplying by s for the opening of w.
A record `["fan", a, b, c, t]` indexes the second selector at z and
first selectors with parents v and x. Its mixing fraction is t/xⱼ,
where xⱼ is the multiplier of the second selector's entrance type.
Enforce 0 < t ≤ xⱼ and at most one record per eligible contact. Missing
records use the old bound alone. The same fraction applies to every
signed term, including e_w. The detour and overflow charges stay in
place. The LP proposes the mixture and the other multipliers together;
verification uses integer and rational operations.

### 3.15. Closed steps in a continuation

`--branch-caps` uses the profiles of Section 3.14. The new bounds apply
at the tested occupation s and the tested tilt Q with weights Vᵢ. Enlarge
the finite set of near targets to include the two neighbourhood layers
of each exit. Use the normalization J from Section 3.10 throughout.

**H: retaining part of the covariance.** For one arm let y be its first
exterior site and let ℓ be its first exterior arc length. The interior
length to the adjacent parent is 4−ℓ. Let t be the second exterior site
if ℓ ≥ 2, or the parent of y if ℓ = 1. Let g be the third neighbour
of y besides z and t. Put

  R = s² Q^(h(g)−h(z)) V_type(g,y) / V_type(z,u).

With z and y forced open and the opposite first bit closed, let B be
the event that y has the suffix of Section 3.10, with y's own occupation
omitted. Write b = P(B), b₀ = P(B | t closed). These probabilities
refer to the resampled field. With t closed the suffix must use g and
avoid z and t. Dropping all other exclusions bounds s²b₀/J by R. Also
s²b/J is exactly μ = λ_y + λ_LR/(2−s), since the event defining the
availability of y omits the opposite first site.

Use only the pattern with y open and the opposite first site closed.
Conditional on z open, this pattern has probability s(1−s). Let I be
the event that the central parent is reached and I′ the corresponding
event on this arm. Harris in the original field gives
P(I ∩ I′) ≥ m s^(4−ℓ) by opening the prescribed interior path.

* For ℓ ≥ 2, fix the first field on I ∩ I′. The component charge C of
  Section 3.14 is decreasing in the exterior bits. Writing Cᵢ and bᵢ
  for conditional means given the state i of t, Harris on the remaining
  bits bounds E[C 1_B] by

    E[C] b − (1−s)(C₀−C₁)(b−b₀).

  Indeed the difference of the two product averages is the binary
  covariance s(1−s)(C₀−C₁)(b₁−b₀). When t is closed no arm can connect.
  With t open the remaining ℓ−2 bits suffice for a saving of at least
  1/2. Thus C₀−C₁ ≥ s^(ℓ−2)/2. After including I ∩ I′, z and the
  first-bit pattern, the improvement in units of J is at least
  m s²(1−s)² (μ−R)/2 whenever μ ≥ R.
* For ℓ = 1, y is itself a contact on I ∩ I′. In the component count
  of Section 3.9 we may require the paths for B_z to avoid **every
  reached parent**. The original A suffix avoids N[C] except its start,
  and every connector appended to it is exterior to the mask. Thus all
  the B events used to pay for that component still occur with this
  restriction. In particular we can delete t on I ∩ I′. This changes the
  suffix probability from b to b₀. The charge uses no bit at t in the
  resampled field. Its mean is at least 1/2−s³/6, since another hit on
  this side requires three further opens. Harris bounds the restricted
  joint charge by E[C] b₀. The improvement is therefore at least
  m (1−s)s³(1/2−s³/6)(μ−R) whenever μ ≥ R.

The two improvements use disjoint first-bit patterns. On each arm
choose either zero or the coefficient just derived, writing a,b′ for
the choices on the left and right. Subtract a, b′, (a+b′)/(2−s)
respectively from F_L, F_R, F_LR, leave F₀ unchanged and add
m(a R_L+b′ R_R) to the resulting charge. The adjacent parent credits
D and E are unchanged. The main checker tests feasible dual prices for
all four choices. The second checker solves each primal problem directly.

**T: a closed successor at the second selector.** Use the fan of
Section 3.14 with v reached, u closed and x reached, of probability J₀.
The direct rule redirects when w is open. With w closed only two
neighbours of z outside N[v] remain. Require that w was among the
three possibilities and that the remaining pair are adjacent. Use U
from Section 3.12 with the entrance (z,v). Both last-neighbour events
avoid w; the enlarged comparison events may also omit w by retaining
the N[z] exclusion. Hence this part of the terminal charge is at most
(1−s) min(1,U) J₀. The bound by 1 here uses Harris for the increasing
suffix event and the closure of w. On the rest of the second-selector
event the charge is at most one. The saving on J₀ therefore has coefficient
at least

  s + (1−s) max(0,1−U).

Write xⱼ for the multiplier of this entrance. A `branch` entry of
amount h uses part of the extra coefficient, with
0 < h ≤ xⱼ (1−s) max(0,1−U)/s. Apply α₃(s) E₀ to the entire coefficient
s(xⱼ+h), then allow a `fan` switch of amount at most xⱼ+h to the
other lower bound on J₀. Missing entries have amount zero. Require at
most one entry of each kind per fan, with every signed contribution
attached to its own selector. All amounts are integers; the cap is
checked by rational comparison. The extra charge for chain overflow
still uses the full undiscounted starting mass.

### 4. Site matching graph

For site percolation the relevant graph is the matching graph. The triangular lattice
is self-matching, so the T calculation is a triangular site calculation at
occupation 1 − p. The finite-range matching construction preserves the
periodic finite-type assumptions needed for the rate and corridor arguments.

### 5. Strict root bracket

All H occupations here are at most 5/8. This lies below the exact
honeycomb bond threshold 1 − 2 sin(π/18), which is a lower bound for
the site threshold: explore the site cluster from an open root, testing
each fresh site by an independent bond to the discovering parent.
The resulting discovery tree lies in a bond cluster. The T occupations
are below the triangular site threshold 1/2.

For clarity, strict decrease and continuity on this subcritical interval
can be seen directly by thinning. By reflection in the normal and
convexity, the infimum defining τ is attained along D = 2B − A. Fix
two sites separated by nD. On a compact subinterval of (0,p_c), a
prescribed path gives a connection probability at least exp(−c n).
The subcritical exponential cluster-size tail at the largest parameter
allows K to be fixed so that the probability of a root cluster larger
than Kn is at most exp(−(c+1)n) for all large n.

For p < r in this interval, independently retain each r-open vertex
with probability p/r. On connections with cluster size ≤ Kn, preserving
one deterministically selected path costs at most a factor (r/p)ᴷⁿ
in inverse probability. The large clusters are exponentially negligible.
Taking rates bounds τ(p)−τ(r) above by (K/2) log(r/p), proving continuity.
For strictness, partition the intervening heights into disjoint slabs
of fixed thickness greater than the maximum height jump. Any connecting
path must meet each slab. In a cluster of size ≤ Kn, at least δn such
slabs contain at most L cluster sites each for fixed δ > 0 and finite L.
Conditional on this cluster the chance of retaining a connection is at
most (1−(1−p/r)ᴸ)^(δn). Adding back the exponentially negligible tail
still gives a strictly larger decay rate at p. Therefore

  g(p) = τ_H(p) − τ_T(1 − p)

is continuous and strictly decreasing.

Suppose the four plane certificates prove

  τ_H(p₋) > τ_T(1 − p₋),
  τ_H(p₊) < τ_T(1 − p₊).

Then g(p₋) > 0 and g(p₊) < 0. The intermediate value theorem gives a root,
and strict decrease makes it unique:

  p₋ < p* < p₊.

The signs use the exact products q_H b_T > 1 at the left endpoint
and b_H q_T³ > 1 at the right endpoint, with b the lower spectral
endpoint in the common unit. No logarithm enters either test.

### 5.1. Changing the occupations in a strict comparison

Option `--shift-grid N` can move a one-step sign inward using the same
two finite calculations. Increase the occupation p on the exit side to
s = p + k/N. For each entrance i, let Y be the weighted sum of the
selected exits in its mask of n sites, at the original tilt and weights.
Write R for the certified upper bound on EₚY and W for the sum over
exterior sites of the largest possible contribution at each site. Thus
0 ≤ Y ≤ W, including for a selector that requires a closed parent.

Let J count open sites in the mask. The likelihood ratio of the two
product laws on J = j is

  ℓⱼ = (s/p)^j ((1−s)/(1−p))^(n−j).

It is increasing in j. For any cutoff h we have

  EₛY ≤ ℓₕ R + W [Pₛ(J > h) − ℓₕ Pₚ(J > h)].

Indeed, bound the positive part of (ℓⱼ−ℓₕ)Y by W(ℓⱼ−ℓₕ)₊. The verifier
fills the largest binomial layers down to mass min(1,R/W), keeping the
required fraction of layer h. This computes the same upper bound with
R replaced by min(R,W). In the basic test, subtract any Section 3.6
savings, round up at scale 2¹²⁸ and require all rows below one. Section 6
then gives an admissible tilt for this sign.

With Section 3.8, round the **raw** transported bounds up before applying
the selector estimate. At s ≥ p the corresponding lower mass for every
selector is at least Lₑ(1−s)/(1−p). The connection inside each tube is
increasing; only a prescribed closure can lose that factor. The original
discounts still apply. Use these scaled lower masses in both terms of
Section 3.8 and check all four new rows with exact positive multipliers.
Here the raw bounds can exceed one. The search chooses a tilt ratio on
the grid of step 10⁻⁷ giving strict sign separation, and accepts only
after checking the contraction. No optimality of the search is needed.

On the opposite side let r be the occupation of a checked quotient,
α its lower survival factor per primitive period and m the number of
fresh sites per period. If u = 1−s ≥ r, monotonicity suffices. Otherwise,
choose an integer b with r < z = b/(16m) ≤ 1. When z < 1 require

  (r/z)^b ((1−r)/(1−z))^(16m−b) < α^16.

Among the mn sites in n periods, the chance under r of strictly more
than bn/16 opens is at most the nth power of a constant smaller than α,
by the binomial Chernoff bound. For z = 1 this chance is zero. The
survival event has probability at least c αⁿ by Section 2.1; one may
sample even the sites after an early death. Removing the exceptional
configurations leaves probability at least (c/2) αⁿ for all large n.
On what remains, the likelihood ratio of u to r is at least

  [(u/r)^b ((1−u)/(1−r))^(16m−b)]^(n/16).

Multiplying α by the 16th root of the bracketed expression therefore
gives a lower exponential survival factor at u. Four integer square
roots round it down to a multiple of 2⁻⁶⁴. The lift and the usual
factor 3 for T still apply. The `extension` object preserves the new
occupations, cutoffs, row bounds, tilt and exact product, alongside
the original comparison. The reported p* endpoints use the extensions
when present. No extrapolation in width or in occupation is involved.

### 5.2. A two-occupation comparison on a fixed quotient

`--cover-secants` uses a lower bound α for ρ(p) and an upper bound β for
ρ(r) of the **same** quotient transfer with m fresh sites per period.
The geometry fingerprints must agree. Let Sₙ(v) be the survival
probability at occupation v for n periods. The positive-vector inequalities
give Sₙ(p) ≥ c αⁿ and Sₙ(r) ≤ C βⁿ, with fixed positive constants.

For any λ > 0 and a target occupation u, put

  d = min{ (u/p)(r/p)^λ, ((1−u)/(1−p))((1−r)/(1−p))^λ }.

Sample all mn sites, including those after a possible death. For each
surviving configuration ω,

  Pᵤ(ω) Pᵣ(ω)^λ ≥ d^(mn) Pₚ(ω)^(1+λ).

Take the (1+λ)th root, sum over this same event and apply Hölder with
conjugate exponents 1+λ and (1+λ)/λ. It follows that

  Sₙ(u) ≥ d^(mn) Sₙ(p)^(1+λ) / Sₙ(r)^λ.

The primitive lower survival factor is therefore at least
α(α/β)^λ dᵐ. The case λ = 0 follows directly. Section 2.1 converts
this lower factor to a plane rate upper bound. This argument needs
the actual finite upper endpoint β as well as α.

For each of the all-open and all-closed cases the verifier evaluates
an expression A B^λ with rational A,B > 0. It uses a dyadic λ with
denominator dividing 2²². Repeated integer square roots for the
fractional bits and rounding down at scale 2⁹⁶ give a lower bound for
each case. The smaller bound is valid for every intermediate open
count as well. The search compares it to Section 5.1; the chosen
sources, exponent and primitive lower bound are stored in `cover_secant`.
The arithmetic cross-check uses exact integer powers and a separate
160-bit square-root bound for the fractional part.

If no direct sign exists among the supplied probe pairs, the verifier
can already apply this comparison to the complementary occupation of
the original exit sweep. In that case `cover_secant` appears in the
base sign. `rho_lower_per_B` in the base record still refers to the
original quotient occupation, and `exact_product` uses the transported
factor raised to the appropriate power. A further change in occupation
recomputes the comparison directly from the two quotient records.
For a shifted sign with parent relations, an exact probe at u is also
eligible: record the same source twice and exponent zero. This retains
the original binary rational without any square-root rounding.

### 5.3. Transport on the separate tube graphs

`--tube-shift` applies Section 5.1 separately to the known pieces of each
row and to the remainder. Write Vₑ for the tube connection event with
any prescribed closed parent removed from its graph. Its certified
probability lower bound at p is mₑ. Thin Vₑ by a separate independent
coin with probability mₑ/Pₚ(Vₑ), using zero if mₑ = 0. This theoretical
coin is held fixed as the occupation changes. Also require the deleted
parent to be closed when the selector calls for it. For every configuration
the resulting indicator is bounded by the selector indicator, because
every tube connection is a mask connection. Overlaps between different
tubes cause no difficulty: subtract the indicators term by term.

The thinned connection before the closure test requires the root and parent
to be open. For d distinct endpoints (one or two) and a tube with n+d
vertices, its conditional probability given the endpoints at p is
mₑ/pᵈ. The remaining n sites have product law; the coin can be integrated
out to give a function in [0,1]. Apply the binomial comparison to that
function, multiply by sᵈ and round up at scale 2¹²⁸. The closure costs
the independent factor 1−s. A disconnected tube contributes zero.

At the original tilt and weights the residual Y is nonnegative, bounded
by W, and its expectation at p is at most Rᵢ−Σₑ Lₑ. Every term requires
an open root. Apply the same comparison on the mask with this one bit
fixed, using conditional upper bound (Rᵢ−Σₑ Lₑ)/(pW) for Y/W and
multiplying by sW at the end. Round up on the same grid. In Section 3.8
use the transported **upper** bounds on the known pieces in the first
term and this separate residual upper bound in the second. Discounts
apply to the full selector probabilities; the split is used only to
bound the resulting nonnegative expression. It does not assume a
discount conditional on a particular tube event.

**Choosing a separating tilt.** The minimum tilt ratio on the 10⁻⁷ grid
giving a strict product above one need not minimize the row bound. Some
exit heights are negative. If this first test fails below the original
tilt, the parent comparison also tries the midpoint and quarter points
up to the original tilt, rounding the grid indices down, and the original
tilt itself. The search certifies only successful probes. Replay checks
the recorded ratio, its grid, the strict product and the entire rational
row comparison without invoking the LP. For example the exploratory
RMQ #2871 test at H occupation 585001/1000000 on #8215/#8232 gave a
largest row above 1.00053 at tilt 1.28485 and below 0.99977 at 1.289
with the Section 3.14 comparison. This diagnostic motivated the search;
the certified sign uses the saved exact tilt and weights.

### 6. Bounds on the common rate and a*

At the crossover let τ* = τ_H(p*) = τ_T(1−p*) > 0. Use the
nonincreasing dependence of each rate on its own occupation. For two
plane upper bounds U_H(u), U_T(v) with u+v ≤ 1, at least one of
p* ≥ u and 1−p* ≥ v holds. Hence

  τ* ≤ max(U_H(u), U_T(v)).

For two verified exit lower bounds L_H(s), L_T(t) with s+t ≥ 1,
at least one of p* ≤ s and 1−p* ≤ t holds. Thus

  τ* ≥ min(L_H(s), L_T(t)).

The two pairs may be evaluated at different probes. The code compares
the rational bounds for exp(τ*) before taking reciprocals of logarithms.
With `--use-height-bound`, the coefficient calculation can also increase
the tilt of a verified entrance test. Write R for the largest certified
row sum, and M for `top+1` on H or `2(top+1)` on T. All exterior
heights are ≤ M, since an H edge advances at most one step and a T edge
at most two. For t ≥ 1 each row at qt is at most R tᴹ. The verifier
chooses t on the grid m/10⁶ in [1,2) with R tᴹ < 1 by integer comparison.
This simple height bound is used for the coefficient only. For an
explicit `--reweight` input Section 3.4 provides its own verified tilt
for both kinds of comparison.

For x > 1 put z = (x−1)/(x+1). The first 16 terms of
2 Σ_{k≥0} z^(2k+1)/(2k+1) give a strict lower bound for log x.
Adding 2 z³³/(33(1−z²)) gives a strict upper bound. Both expressions
are evaluated with rational arithmetic to round the displayed a* interval
outwards.

### 6.1. Balancing the two occupations

For any increasing event A in finitely many independent sites and t ≥ 1,

  P_{pᵗ}(A) ≤ Pₚ(A)ᵗ.

To see this, condition on one bit. If the two section probabilities at p
are a ≤ b, induction bounds the probability at pᵗ by
(1−pᵗ)aᵗ + pᵗbᵗ. Its t-th root is the Lᵗ norm of a+(b−a)I under a
Bernoulli indicator I of mean pᵗ. The triangle inequality bounds this
norm by a+(b−a)p. The zero-bit case is equality. Exhausting finite
domains proves the comparison for two-point connections in the plane.
Taking rates gives τ(pᵗ) ≥ t τ(p), including in macroscopic T units.

`--balance-rates` retains the direct source pairs and can add two separate
witnesses in `a_star`. Each uses complementary occupations; the two
witnesses need not use the same pair of occupations.

* `balance_lower`: for the upper rates, a survival bound α at p gives
  the lower survival factor αᵗ at s ≥ p if 0 < t ≤ 1 and pᵗ ≤ s.
  Apply the power inequality at pᵗ with exponent 1/t and then use
  monotonicity. The code checks (1/p)ᵗ ≥ 1/s. It can also use either
  quotient comparison of Sections 5.1 and 5.2. Raise the primitive
  factor for T to the third power, then take the smaller survival factor.
* `balance_upper`: write x for the smaller of the two verified lower
  bounds on exp(τ) at the direct probes. If this side has occupation p,
  choose a smaller occupation r and check pᵗ ≥ r for a dyadic t ≥ 1.
  Then exp(τ(r)) ≥ xᵗ. At the other occupation s = 1−r the checker
  applies Section 5.3 to a fresh tilt and four positive multipliers.
  This side must beat the recorded lower bound on xᵗ by strict rational
  comparison. The common rate bound then follows from Section 6.

The grid searches in `analysis/site_rate_balance.py` are used to select
witnesses. They require no assertion of optimality. The power bounds
use the same 2⁻⁹⁶ downward operations as Section 5.2; exponent denominators
divide 2²². The archived `crosscheck.py` tests the selected inequalities
using 160 fractional bits for square roots and an independent evaluation
of all binomial sums. The logarithm enclosures of Section 6 are applied
only at the end.

### 6.2. Transporting individual selectors to a smaller occupation

`--selector-power` uses Section 6.1 before summing the exits. Fix an
entrance row, the old occupation p and original positive selector weights
bᵢ (including the old tilt and entrance ratio). Let mᵢ denote the
probability at p of connecting to the selected parent. For a second
parent compute it on the graph with the first parent removed. Write
cᵢ(p) = 1−p in this case and 1 otherwise. Thus the actual selector
probability is cᵢ(p)mᵢ, by independence of the removed bit. The event
defining mᵢ is increasing in both cases.

Let ℓᵢ be the lower tube probability before the closure factor, and R
the original outward upper bound on the sum. Define

    d = R − Σᵢ bᵢ cᵢ(p) ℓᵢ,
    uᵢ = min(p, ℓᵢ + d / (bᵢ cᵢ(p))).

Then ℓᵢ ≤ mᵢ ≤ uᵢ: the residual is nonnegative term by term, and a
connection requires the open root. Take 0 < s < p, with s ≤ pᵉ for
1 ≤ e ≤ 2. At s, the selector probability is at most cᵢ(s)mᵢᵉ.
Choose nonnegative dyadic numbers Aᵢ,Bᵢ such that

    Aᵢ ≥ ℓᵢᵉ,     Aᵢ + Bᵢ(uᵢ−ℓᵢ) ≥ uᵢᵉ.

By convexity this affine majorant works throughout the interval, including
the degenerate interval. The verifier checks each positive endpoint x
by multiplying the proposed upper bound by a lower bound on (1/x)ᵉ.
For zero it checks nonnegativity. This avoids subtracting two rounded
approximations to estimate a derivative.

At s regenerate all path, profile and branch probabilities. Combine the
signed terms from Sections 3.11–3.15 and clip each resulting coefficient
below at zero. Let vᵢ be that nonnegative coefficient divided by bᵢ.
Before the final division by the entrance multiplier, the new upper
bound is

    Σᵢ vᵢ bᵢ cᵢ(s) Aᵢ + d maxᵢ [vᵢ Bᵢ cᵢ(s)/cᵢ(p)].

Indeed the unknown masses bᵢ cᵢ(p)(mᵢ−ℓᵢ) sum to at most d. The maximum
includes every selector. The closure ratio may exceed one. Neither Aᵢ
nor the residual alone is assumed to be a lower bound at s. The other
family uses Section 5.3 at 1−s. Both contractions and their comparison
in macroscopic units are checked with rationals. `analysis/site_selector_power.py`
uses a 2⁻⁹⁶ grid for the chord and `analysis/site_certificate_crosscheck.py`
checks its endpoints with a separate 160-bit square-root calculation.

### 6.3. What accuracy can finite comparisons achieve?

At fixed subcritical occupation consider an increasing sequence of boxes
of radius R in lattice coordinates. For a prescribed rate λ strictly
between zero and τ, the ordinary weighted exit test of Section 3
eventually succeeds. Indeed ξ(d) ≥ τ h(d) for h(d) ≥ 0 by the definition
of τ in the macroscopic height h. Also ξ(d) ≥ c |d| by subcritical
exponential decay. Consequently ξ(d)−λ h(d) ≥ c(1−λ/τ)|d| for both
signs of the height. Every boundary displacement has length at least
c′R. Bounded endpoint offsets and finitely many orbits cost only a fixed
factor. The weighted sum is O(R exp(−c″R)), hence eventually below one.
Rational tilts with log q = λ on H or 3 log q = λ on T can approximate
the desired rate from below.

For a bound from above, choose a connection over k normal periods
D = 2B−A whose negative log probability divided by 2k is below τ+ε.
Such k exist by subadditivity. Restrict to a sufficiently large finite
box, retaining the strict inequality by exhaustion. The event can be
enumerated with rational arithmetic. Translating the box repeatedly and
using FKG gives the plane upper bound; the same concatenation fits in
a sufficiently wide normal strip. Thus complementary rational probes
arbitrarily close to p*, continuity and the two comparisons of Section 6
give arbitrarily small widths for a*, since τ* > 0. This is an existence
argument. The box size and precision are free to increase, and there is
no runtime guarantee for a specific state cap, binary64 or 2⁻¹²⁸ grid.

**A limitation of the direct four-entrance sum.** Consider just the H
mask (14,−11,24) and T mask (9,−10,15), with the entrance order and the
parent choices of Sections 3.1 and 3.2. Use the uncorrected sum over the
individual contacts, before any overlap saving. The following exact
finite check rules out reaching an upper endpoint of 4 by changing
the four positive weights or tilts in this direct test.

| Family | Tube job | Occupation floor | q₀ | v | min (K v)ᵢ/vᵢ > | min derivative > |
|---|---|---|---|---|---|---|
| H | #8344 | 149/250 | 641/500 | (1000,695,997,603) | 1.02712 | 11.88 |
| T | #8343 | 101/250 | 217/200 | (1000,879,617,481) | 1.04623 | 13.06 |

Here K(q) is a **lower** matrix for the unweighted entrance kernel at
every occupation at or above the given floor, with T occupation at most
1/2. Each entry sums the indicated tube probabilities times qʰ, using
the primitive height h. For a second T parent first delete the required
closed site; multiply the lower probability by 1/2. The connection
probabilities in these fixed graphs are increasing. The table uses q₀
and the derivative with respect to log q. Each row ratio is a positive
sum of exponentials, hence convex in log q. Its positive derivative
rules out a return below one for any q ≥ q₀, including when some exits
have negative height. If K v ≥ v, a positive w with K w < w cannot
exist: take i minimizing wᵢ/vᵢ and use positivity in this row. The same
obstruction applies to powers of the uncorrected kernel.

For any direct pair with occupations summing to at least one, one of
the two occupation floors is met. The common lower rate obtained by
this direct comparison must then be below max(log(641/500),3 log(217/200)).
The corresponding upper endpoint for a* must exceed 4.025418772541.
This is a restriction on the specified test. It gives **no lower
bound on a***. It does not apply to overlap corrections, different
masks or new ways of transporting rates.

The finite calculation is conditional on the directed tube sweeps. The
result `raw_obstruction_h596r14_t404r9.json` has SHA-256
`6c0629e83b8646eac18a69cfdf131f8485e44cb56738be589a255a96738a7e45`.
Reproduce it from the repository root:

```powershell
$r = "results/followup_a100"
python analysis/site_exit_obstruction.py "$r/8344/out/H596_l14.json" `
  "$r/8343/out/T404_l9.json" --out "$r/bk_v2/cover/raw_obstruction_h596r14_t404r9.json"
```

### 6.4. Applying the contact prices inside the exit sweep

For fixed occupation s, tilt Q, weights w and positive integer multipliers
x, write bᵢₖ = Qʰ⁽ᵏ⁾ wⱼ₍ₖ₎/wᵢ. The k-th selector of entrance i has
probability Pᵢₖ, including any required closure. Use the same geometry as
in Sections 3.9–3.15 and combine **all** signed contributions, including
the credits from other contacts and the dual relations, before taking the
positive part. Let cᵢₖ be this signed coefficient in units of bᵢₖ. The
quantity to bound directly is

    Rᵢ = Σₖ Pᵢₖ bᵢₖ max(0,cᵢₖ) / xᵢ.

Clipping increases the sum because the selector probabilities are
nonnegative. The earlier upper bound treated the unknown part of the row
as if it could concentrate on whichever selector had the largest price.
Here each selector carries its own final price into the finite transfer.
The comparison requires Rᵢ < 1 in all four rows. There is no extra factor
for opening the exterior contact: the suffix bound already includes it.

`analysis/site_priced_exit.py` saves the occupation, mask, tilt, four
weights, multipliers and signed-relation choices in a plan. The proposal
may use estimates and lower tube bounds. The verifier regenerates all
selectors with zero placeholder probabilities, checks the local rules and
the multiplier limits, and compares every rational charge with the
independent reconstruction in `site_certificate_crosscheck.py`. The
placeholder probabilities are discarded. Neither the Monte Carlo data
nor the proposal's tube probabilities enter Rᵢ.

The `pair` engine uses the outward binary64 frontier with the paired
marks of Section 3.5. The `integer` engine reconstructs the mask and
selector priorities with a second graph representation. It uses a
descending cut, permanent marks, a 2⁻⁶⁴ ceiling for weights and a 2⁻⁹⁶
ceiling for masses. A zero charge can be omitted from this second
sweep after its selector identity has been checked. The reports record
the sources, plan digest, rational price digest, input protocol digest
and a chain of prefix hashes. A restart validates the completed rows.
`check` validates the records; a fresh `sweep` recomputes the probabilities.
`combine` requires the two engines, the same charge digests, four strict
contractions per engine and integer upper bounds no larger than the
corresponding outward binary64 bounds after exact rescaling. It then
checks s_H+s_T ≥ 1 and uses min(Q_H,Q_T³) in Section 6.

The H proposal `plan_H596r14_2507.json` uses 149/250, (14,−11,24),
Q = 2507/2000 and weights (1160,837,1153,747). Its SHA-256 is
`2c26ab6e9b2400b564041a962caa7c26de1295adf8da2a4c9dfd2899e8409a09`.
The T proposal `plan_T404r9_4313.json` uses 101/250, (9,−10,15),
Q = 4313/4000 and weights (1313,1167,857,693). Its SHA-256 is
`30367f4bd08668b4deac359b2afdd8dfde34cc79462b9ca28252a3e864b473bf`.
Both are in `results/followup_a100/bk_v2/cover/`. The planned upper
endpoint 4.425960872225 is conditional on all four GPUQ reports.

| GPUQ | Mask | Engine | Cap | RAM | Limit |
|---|---|---|---:|---:|---:|
| #8379 | H14 | pair | 240,000,000 slots | 8 GB | 12 h |
| #8382 | H14 | integer | 85,000,000 states | 11 GB | 20 h |
| #8381 | T9 | pair | 1,500,000,000 slots | 14 GB | 10 h |
| #8380 | T9 | integer | 25,000,000 states | 3 GB | 6 h |

All request one CPU and zero GPU memory. RMQ #2895 (one CPU, 180 MB,
46 s, peak 116 MB) used six million trials per entrance for choosing
weights only. #2896 (two CPUs, 352 MB, 114 s, peak 261 MB) passed 128
tests in fourteen suites without skips.

GPUQ #8380 completed in 3206 s (peak 3072 MB, 12,728,975 states).
The T integer row bounds rounded upwards to twelve decimal places are
0.986539285221, 0.985304812052, 0.984334439077 and 0.985527793558.
`8380/out/priced_T404r9_4313_integer.json` has SHA-256
`27a9f937b9e0944b8d39265495d4a7518f19e496b3f044da7833f47fef0ae9b4`,
with code digest
`831f6781317f2dd16e758144352300b28c824cd27395a410990f4f2db229f698`.
GPUQ #8381 completed in 17,601 s (peak 8903 MB, 1,194,521,971
allocated slots). Its primary bounds, rounded upwards, are
0.986539289708, 0.985304816029, 0.984334447622 and 0.985527802055.
`8381/out/priced_T404r9_4313_pair.json` has SHA-256
`e96b89f821c7b1f57aae8ef22b7993c5769cdb470023e785fdaa5d9a0e846aba`.
The combined direct upper bound still requires both H sweeps. Jobs
#8379 and #8382 stopped with incomplete reports.

**Changing the prices without another sweep.** Keep the mask, occupation,
entrance and selector order fixed. Let cₖ and c′ₖ now denote the entire
old and new nonnegative charges, including their weight ratios. In each
row require c′ₖ = 0 whenever cₖ = 0, and set M = max_{cₖ>0} c′ₖ/cₖ.
Then Σ c′ₖ Pₖ ≤ M Σ cₖ Pₖ. The nonnegative probabilities are the same
in these two sums. Check the new contraction by multiplying M by the
original upper bound. This uses no tube assumptions. The optimizer in
`analysis/site_price_transfer.py` proposes a tilt and dual coefficients.
Both reconstructions of the charges must agree exactly. `combine` first
verifies both original plans, including all four sweeps, then checks
the rational domination in each row against the primary upper bound.
`join` keeps the signed p* bracket and lower a* endpoint of a checked
cover certificate. The audit requires four distinct successful job IDs
and matching plan and result digests for the two engines on each family.

RMQ #2942 used only #8380 to propose T tilt 863/800, with maximum
comparison below 0.999797548. The proposed file `offer_T404r9_8380.json`
has SHA-256 `2b88f7c28de62309f4f4162c85f85a16538fdaeccc01203adb12ec6ce9e1d868`.
The stronger offer #3095 has since been checked against both reports
in #3113. RMQ #2941 explored a variant
using tube credits; #2942 omits them. #2942 and #2943 used one CPU,
190 and 210 MB respectively, took 7 and 40 s, and peaked at 111 and
121 MB. #2943 tested the two encodings and transfer, including zero
charges, corrupted inputs and mismatched occupations.

### 6.5. A limitation even after the branch corrections

Fix the two masks, selector order and deterministic arc choices in
Section 6.4. Allow all positive entrance weights, tilts and admissible
dual coefficients in the **one-step** `contact-branch-caps-v1` test at
the actual probe occupation. Suppose s_H ≤ 5/8, s_T ≤ 1/2 and
s_H+s_T ≥ 1. Under the finite lower tube bounds #8344 and #8343, the
upper endpoint obtainable by this particular procedure must exceed
**3.783786928381**. With the lower endpoint 3.665627303583, its width
must therefore exceed 0.118159624798. This statement concerns the
test's attainable precision. It places no new lower bound on a*. It
does not apply to Section 6.6, changing the masks, subsequent transport
of rates or a better lower endpoint in the width comparison.

Here are the details of the finite check in `analysis/site_price_obstruction.py`.
Use the following comparison vectors v and occupation intervals, split
by rational bisection when an interval estimate is inconclusive.

| Family | p ≤ s ≤ end | Q₀ | v | k | Subintervals | Minimum ratio > | Minimum slope > |
|---|---|---|---|---:|---:|---:|---:|
| H | 149/250 … 5/8 | 521/400 | (11600,7981,11676,6769) | 8 | 36 | 1.00048 | 10.79 |
| T | 101/250 … 1/2 | 4367/4000 | (13130,11498,7928,6066) | 4 | 6 | 1.00500 | 10.11 |

For each subinterval [l,u] let m start with the tube lower probabilities
at p, taken before any closure factor. Each entry b satisfies 0 < b ≤ pᵏ.
By Section 6.1 the increasing event at s has probability at least
b^(log s/log p) ≥ b (l/p)ᵏ. For a second T selector impose the additional
factor 1−u. `shadow` may lower some entries further and checks that all
unweighted parent inequalities of Section 3.11 have nonnegative scalar
product with m, uniformly over [l,u]. They are affine in s except for
the reach inequality, whose worst case is u. Thus (l/p)ᵏ m is a lower
vector of selector probabilities. Applying the clipped prices to this
vector, removing the clipping and then omitting the nonnegative parent
terms gives a lower bound for every admissible dual proposal.

Group the remaining signed terms by the contact that generated them,
so that a debit involving a neighbour retains the central height and
weight. For H profiles the debit is at most u³(d m_L+2m_R)/10.
The lower bound for F₀ is F₀(l)(l/u)⁹. For the other three F values
use their values at l times

    ((1−u)/(1−l))¹⁷ (l/u)¹⁰.

Indeed, before division by the central marginal the costs are sums of
nonnegative probabilities on nine interior and eight exterior bits,
with increasing credit coefficients. The denominator's interior factor
increases by at most (u/l)⁹ and the conditioning probability of a
nonempty first-bit law by at most u/l. These bounds hold for each
wiring and hence for the maximum. In the primal of Section 3.14 use
the smaller feasible region given by the first-step prices at l and
the double-law factor 1/(2−u). For each of the four choices in Section
3.15, keep each unused penalty at zero. For a used penalty bound the
subtraction and the payback **separately**. For an ordinary arm use
the interval [l²(1−u)²/2, u²(1−l)²/2]. For a one-edge arm use
[(1−u)l³(1/2−u³/6), (1−l)u³(1/2−l³/6)]. Subtract the upper endpoint
in the primal objective and multiply the lower endpoint by the
second-step price at l in the payback. This gives a pointwise lower
bound before maximizing over the restricted primal. Take the minimum
of the four lower bounds. Simply minimizing a convex function at the
endpoints of a penalty interval would not justify this step.

For the H corners the two first-neighbour charges at v,Q₀ sum to at
least one. Hence use one minus an upper bound for the largest
single-branch rebate. At the leftmost occupation p this rebate bounds
each of the mixed rebates. Add 20(u−p) to it: the two arcs in each
direction use at most sixteen additional ordinary bits. Each compulsory
pair conditioned to be nonempty has total variation derivative
2/(2−s)² ≤ 2, and a forced singleton does not vary. The payoff range
has length at most one, including the reserves. `check_reserves`
verifies that the chosen reserves remain at their fixed caps by bounding
the two conjunction probabilities at opposite ends. Subtract the
Section 3.13 debits at u.

For T the shared-parent first charge is at least (1−u)m_z plus the
shared-selector mass times the cheaper of the two extra prices of
Section 3.12, bounding each positive factor below. Put E equal to the
four-term signed sum of Section 3.14 on m. At a second selector bound
the joint mass used by either switch above by

    J = max(0, α₃(u) E, E−(1−u)(m_v+m_x−u m_u)).

The code checks m_v+m_x−u m_u ≥ 0 and J ≤ m_z. With U a lower bound
for the two-neighbour price, the resulting charge is at least
m_z−J+(1−u) min(1,U) J. In both calculations `last_two` uses the
minimum over both orderings and the original sum. The nonnegative
overflow term may be dropped.

Finally let V be any proposed vector of effective weights, and take
i minimizing Vᵢ/vᵢ. After subtracting the debits just described, the
coefficients on the central weight are nonnegative: for H this uses
the F₀ and reserve checks, and for T the check J ≤ m_z. Every successor
coefficient is nonnegative. Thus in row i we can use v for the ratios
of weights to Vᵢ. For Q ≥ Q₀ each term at height h retains a factor at
least (Q/Q₀)^(h−b), with b = 2 on H and 4 on T, since the successor
prices extend at most two edges. The lower terms at Q₀ are individually
nonnegative. Sum these exponentials and their slopes in log Q. The
strict bounds in the table and convexity exclude a contraction for
any larger tilt. At least one of the two occupation floors is met.
The reciprocal of log max(521/400,(4367/4000)³) gives the stated limit.

Use the v2 comparison #2902, one CPU, 160 MB, 10 s, peak 130 MB,
SHA-256 `e4e60343295b8b517e94b171ba035066da1b82db88baf5b7cf558578a786bd7e`.
It supersedes the preliminary #2897 and #2898, which used the same
penalty endpoint for the subtraction and the payback. The finite claim
assumes the two tube bounds. It is separate from the plane certificate.

```powershell
$r = "results/followup_a100"
python analysis/site_price_obstruction.py "$r/8344/out/H596_l14.json" `
  "$r/8343/out/T404_l9.json" --out "$r/bk_v2/cover/price_obstruction_v2_h596r14_t404r9.json"
```

### 6.6. Two additional site variables on H

Use the interior path and the five contacts of Section 3.14. Retain
the first bits l,r of the two exterior arms and, in the independent
second field, the bits t,v at their respective second sites defined in
Section 3.15. For d = 1 the right second site is the parent of the
first site r. These four sites are distinct from each other, z and the
exclusions for the entrance at z. Write L and R for reaching the two
adjacent parents in the first field, and I for reaching the central one.
Keep the same definitions of J, rᵢ and Rᵢ for the local normalization
and the two successive entrance bounds.

Given the second field off z,l,r,t,v, the last-neighbour suffixes
from Section 3.10 specify two monotone Boolean functions f(t,v) and
g(t,v). Each suffix ignores both first bits, with its own starting site
forced open. There are six monotone maps on two bits, hence 36 pairs.
Write X = l f(t,v), Y = r g(t,v), Z = X ∨ Y. The open z bit is paid
separately. When d = 1 and R holds, replace Z in the component charge
by Z′ evaluated at v = 0. Otherwise Z′ = Z. Every original last-contact
suffix avoids all reached parents, and all connectors paying for its
component lie outside the mask. Thus the modified events still cover
the original connection with the multiplicities of Section 3.9. This
step only drops paths from the auxiliary events that are unnecessary
for that pointwise inequality.

For each interior configuration and fixed l,r,t,v, the component
charge C = 1/min(3, component size counted within two arcs) decreases
in the remaining exterior bits. The modified suffix indicator increases
in them. By Harris, bound the joint expectation above by the product
of their means, **before** expanding the suffix mean in the 36 pairs.
Thus the remaining arm bits in C are integrated independently of the
choice of f,g. This avoids conditioning the component count on a
specified availability function.

Use a vector A of five nonnegative rational prices. For each wiring of
the interior in Section 3.14 and each pair of functions require

    E[I C Z′] + (D m_L + E₀ m_R) E[Z]
      ≤ m A · (E[Z], E[X], E[Y], E[X | t = 0], E[Y | v = 0]),

where D = d s³/10, E₀ = s³/5, m = P(I). Here the expectation on the
left uses the independent averaging just described. Also require
m A₀ ≥ D m_L + E₀ m_R for the unused part of the budget. The identically
zero pair contributes only the tautology 0 ≤ 0. Average over the pairs
and the interior wiring and multiply by s/J for the opening of z. The
five resources are then bounded by (1, r_L, r_R, R_L, R_R). For the
first resource the actual value is b_z/J. Fill its unused portion
with the last inequality. For example, with t closed, an X suffix must
pass through the third neighbour of the first left site and avoid
both z and t. The two factors s for z and the first site leave the
second entrance bound R_L. Thus the price, in units of J, is at most

    m A · (1, r_L, r_R, R_L, R_R) − D m_L − E₀ m_R.

The old price in Section 3.15 uses the same debits. We may take the
smaller of the two prices separately at every eligible central contact
and combine the signed contributions before clipping. For a fixed
nonnegative improvement Δ the identity max(0,max(0,c)−Δ) = max(0,c−Δ)
also permits the second checker to start from the old clipped charge.
Apply the selector chords of Section 6.2 only after this step.

`analysis/site_gate_bound.py` uses ten moments of the five reach
events. The search proposes A by a linear program, rounds four entries
on a rational grid, and raises the first until every exact inequality
holds. `analysis/site_gate_crosscheck.py` enumerates the eight exterior
bits and also the resampled parent bit for d = 1, reads the five actual
reach indicators for all 512 interior subsets in each wiring, checks
the 36 inequalities (including the unused budget), and reconstructs
the charges. The T calculation is unchanged. The two checks share the
finite source bounds, which are checked separately by the integer
transfer reports.

### 6.7. Does the two-bit refinement allow width 0.1 with the current lower endpoint?

On the two masks of Section 6.5, allow the **smaller** of the branch
price and any price from Section 6.6 separately at each H contact.
Keep the stated coefficients D and E₀, the one-step rule and the
occupation restrictions of Section 6.5. Under the same finite selector
lower bounds, the resulting upper endpoint must exceed
**3.778299965343**. With 3.665627303583 as the lower endpoint, this
forces width greater than **0.112672661760**. In particular, retuning
the weights, dual coefficients and tilts within this test cannot give
width 0.1. This conclusion leaves open other comparisons and other
lower endpoints. It gives no additional inequality on the true a*.

Keep the comparison vectors and the T calculation of Section 6.5. On H
use Q₀ = 1303/1000. For each pair (d,j), with j the central entrance
type, take a nonnegative combination of the 36 inequalities of Section
6.6. The integer coefficients are the `mixtures` array in the result.
For clarity, write the k-th inequality as A · cₖ(s) ≥ bₖ(s), taking
the maximum over the interior wirings on the right. On [l,u] each
resource satisfies cₖ(s) ≤ (u/l)⁴ cₖ(l) coordinatewise: the event
uses at most four bits, including at most three in a conditional law
with a forced closure. Also

    bₖ(s) ≥ ((1−u)/(1−l))¹⁸ (l/u)⁹ bₖ(l).

This holds for every wiring. The numerator is an expectation of
nonnegative terms on nine interior and at most nine exterior bits,
with nondecreasing coefficients on the adjacent-parent terms. The
denominator is a nine-bit event. Compare the probabilities of each
configuration separately, then take the maximum.

Set C = Σₖ nₖ cₖ(l) and B = Σₖ nₖ bₖ(l) for the stored coefficients.
Let r be the five entrance bounds at the comparison vector, Q₀ and l.
They are nondecreasing in occupation. Scale the combination by

    (l/u)⁴ min_{i:Cᵢ>0} rᵢ/Cᵢ.

Its resource use is now at most r. Since A ≥ 0, multiplying B by this
scale and the preceding likelihood factor gives a lower bound on
every admissible price at the comparison vector. Take the minimum
with the Section 6.5 lower branch price. A₀ ≥ F₀ preserves the argument
with the smallest weight ratio and the derivative in log Q. The two
new resources have height offsets of magnitude at most two.

RMQ #2908 verified 48 H subintervals with minimum ratio above 1.000389
and minimum log slope above 11.115. The six T subintervals are unchanged.
RMQ #2909 reproduced the exact rational results using the explicit
exterior enumeration in place of both five-contact moment calculations.
The two checks share the tube data, geometry and interval assembly.
Each used one CPU, taking 21 s and 37 s, with 174 MB and 176 MB requested
and 134 MB and 139 MB peak, respectively. The SHA-256 of the result is
`2d82d7974a34903558ef500a697a29b6f9b8bc57e76ef4d8b70afc0f8d16240a`.

```powershell
$r = "results/followup_a100"
$b = "$r/bk_v2/cover/gate_obstruction_h596r14_t404r9.json"
python analysis/site_price_obstruction.py "$r/8344/out/H596_l14.json" `
  "$r/8343/out/T404_l9.json" --gates --check $b
```

### 6.8. Reached contacts joined across a missing contact

Keep the two independent fields of Section 3.9. In the first field
explore C in the mask B. The *rim* is the graph of all H contacts with
the reversible exterior arcs of that section, including contacts whose
parent was not reached. In the second field keep an arc if its entire
path is open. For z whose parent was reached, let k(z) count the
contacts with reached parents that are at most two open arcs away,
including z. A path of two open arcs is allowed to pass through a
contact whose parent was not reached.

In the second field replace B_z by the event B′_z which also avoids all
of N[C] ∩ B. Here and below C and N[C] are from the first field. Use
the original length bound n for B′_z. We claim

    1{some A_z} ≤ Σ_{z: parent reached} 1{B′_z}/k(z).

Indeed, let A_y occur. Along each rim direction starting at y, every
reached contact within four open arcs satisfies B′. Concatenate the
exterior route with the A_y suffix and erase loops. The route lies
outside B and avoids the closed neighbourhood of the destination
contact's parent except for that contact. Its length is at most
dist(root,y). Both checks are made on all such routes, including those
passing through corners. The suffix already avoids N[C] after y.

The rim has degree at most two; a walk without reversal out to six
arcs on either side visits distinct positions. At a break in the open
arcs, pad the rest of that side by zeros. Write bᵢ for the indicator
of a reached parent on this open interval, −6 ≤ i ≤ 6, with b₀ = 1.
Then

    Σ_{−4≤i≤4: bᵢ=1} 1/(bᵢ₋₂+…+bᵢ₊₂) ≥ 1.

This is an exact finite inequality: multiply by 60, set the four
outer bits to one (this only enlarges the denominators), and test the
256 remaining words. The second implementation tests all 4096 words.
Three arcs would be insufficient: reached positions −4, −2, 0 give
only 5/6 over the central seven positions. This proves the claim.
At an unprofiled corner the previous charge is still an upper bound,
since the earlier count required all intermediate parents to be reached
and capped the denominator at three.

**Conditioning at one profiled contact.** Use the nine interior sites
of Section 3.14 and call their five parent indices LL,L,z,R,RR in that
order. For d = 1 the site v of Section 6.6 is interior site 7. Suppress
it in the continuation whenever any of 6, 7, 8 is reached: this puts
it in N[C] ∩ B. This suppression is a necessary restriction for B′_z.
Other extra exclusions may be dropped. For d = 2 use the unmodified
suffix. In both cases use the two-bit functions and the five resources
of Section 6.6. Given the four exterior bits l,r,t,v, the price 1/k(z)
decreases in the remaining exterior bits and the allowed suffix event
increases. Apply Harris before expanding the suffix probability in the
35 nonzero pairs of functions. In computing the price, a far reached
parent contributes whenever all four exterior sites on its side are
open, regardless of the nearer parent's status. The test for suppressing
v depends solely on the first field.

For each fixed wiring of the complement of the nine interior sites,
write mᵢ for the five conditional reach probabilities. The second field
has its unconditioned product law for every wiring. Hence the nonnegative
price vector A can be chosen **separately for each wiring**. For each of
the 35 laws check

    E[1{z's parent reached} Z′/k(z)] ≤ m_z A · c,

where c = (E[Z], E[X], E[Y], E[X | t = 0], E[Y | v = 0]). The left
side uses the Harris averaging above. Empty root blocks contribute zero.
For every other wiring m_z is positive. After averaging the laws and
paying for the opening of z, the upper bound in units of J is
m_z A · (1,r_L,r_R,R_L,R_R), as in Section 6.6.

Let xⱼ be the entrance multiplier for z. Use a signed vector K of five
coefficients shared by all wirings of the same (d,j). Require for
every wiring

    Σᵢ mᵢ Kᵢ ≥ m_z xⱼ A · (1,r_L,r_R,R_L,R_R).

Now average the first field. The left side uses just the five individual
selector probabilities, so the new coefficients replace the old central
charge and its two debits. All contributions of a centre z to its five
selectors carry the common factor Qʰ⁽ᶻ⁾ wⱼ/(wᵢ xᵢ) for entrance i.
Add the corner terms and parent relations, clip the final coefficients
at zero, then apply the selector chords. No independence among the
different contacts is required. The argument of Section 3.6 bounds the
finite-length maximum uniformly when all four rows contract.

`analysis/site_rim_bound.py` generates interior subsets in parallel and
integrates the exterior run lengths. It proposes A and K by linear
programming, rounds onto the 10⁻¹⁰ grid and raises each central
coefficient to satisfy all inequalities. `analysis/site_rim_crosscheck.py`
instead floods each interior assignment separately, enumerates the 256
or 512 exterior assignments, and recovers the corner terms by removing
the old profile charges before applying the dual corrections. Both use
integer products and rational comparisons for acceptance. The comparison
in Section 6.7 does not constrain this new rule.

### 6.9. Two occupations on the same induced tubes

The T exit #8292 at p = 401/1000 used width-eight tubes in the earlier
comparison. At l = 201/500 (#8281) and h = 101/250 (#8343) there are
width-ten calculations on exactly the same mask (9,−10,15). This lets us
use the larger induced graphs for both the subtraction at p and the
addition at a test occupation s between l and h. The full exit probabilities
are still those of the unpruned plane mask. Both new inputs use 500,000
states as a cap. Each has 568 entries with peak 85,143. Their SHA-256
digests, in order, are
`7f7c8eac7165e96caef697ae97302a4fc86eca03c785ca2d4ed7e5d1956e2c7f` and
`aaf77265807b314ce0e42545fd36f263abd8c1bb51b20507e3667f06e97b90fe`.

Let V be the connection event on an induced tube of n sites, with the
prescribed closed parent removed if applicable. Its graph is fixed at
all occupations. Denote Pₓ(V) by M(x). For x ≤ y ≤ z, x < z, take
nonnegative integers a,b with a+b = D > 0 and y = (ax+bz)/D. Set

    G = max(yᴰ/(xᵃ zᵇ), (1−y)ᴰ/((1−x)ᵃ (1−z)ᵇ)).

For every configuration, its probability at y raised to D is bounded
by Gⁿ times its two endpoint probabilities raised to a and b. Summing
the D-th roots over V and applying Hölder gives

    M(y)ᴰ ≤ Gⁿ M(x)ᵃ M(z)ᵇ.

For (x,y,z) = (p,l,h) use (a,b) = (2,1). A lower bound for M(l)
and an upper bound for M(h) give a lower bound for M(p) by division
and a square root. For (x,y,z) = (l,s,h) use both upper bounds to
bound M(s) from above. At s = 2019/5000 the weights are (1,9).
Integer root comparisons round outwards on the 2⁻⁹⁶ grid. The independent
checker raises both proposed endpoints to integer powers and checks
the inequalities directly. The closure factors 1−p and 1−s are applied
after these operations because the removed site is independent of V.

**Two-sided inputs.** For a single unit terminal, the mode-zero C++
calculation in Section 3.5 records m = ⌊2¹²⁸ times the downward-rounded
answer⌋. The bound used here, with C the cap on the number of states at
the end of each site, is

    m/2¹²⁸ ≤ M ≤ min(1, ((m+1)/2¹²⁸) / (1−n(C+1)/2⁴⁴)).

Here n ≤ 400, C ≤ 500,000, m ≥ 2⁵⁰ and both Bernoulli parameters are
at least 1/4. A site starts with at most C states. There are at most
2C split children; each of at most six incoming edges only coalesces
or pays these states. Root marking cannot increase the count. Terminal
marking makes at most one extra copy per state, leaving at most 4C
terms for projection. Including products, accumulations into the answer
and the two input roundings along a branch, 64(C+1) rounding factors
per site suffice. All operations on the masses are nonnegative additions
or products by a branch probability or by one. For normal binary64
each downward factor costs at most 2⁻⁵⁰ relatively, including one
predecessor step. The smallest positive exact history weighs at least
4⁻⁴⁰⁰; even after the product of these factors it exceeds 2⁻⁸⁰¹.
Induction therefore stays in the normal range. The same operation count
also suffices for the Python integer version: each lost grid unit affects
the final unit-terminal answer by at most one grid unit, and m ≥ 2⁵⁰
absorbs this absolute error. These estimates assume the actual unpruned
single-terminal sweeps, with no arbitrary weakening of a stored lower
bound. `analysis/site_tube_replay.py` independently reconstructs the
induced graphs and computes both integer directions, checking containment
in the displayed enclosures for each input. The report binds the two
input digests, the program digest and all ordered protocols.

**Remainder.** In every configuration subtract the full tube indicators
from the corresponding full-mask selectors. The weighted difference is
nonnegative, vanishes at a closed root, and is at most W from Section 5.3
because at most one parent is selected at each exit. Bound its expectation
at p by subtracting the lower tube contributions from the upper row.
Transport just this difference to s using the n_mask−1 remaining sites
and the binomial split of Section 5.1. Compute the signed contact prices
for the full mask at s, combine them and clip at zero. Use the upper
tube contributions with their individual prices and the transported
remainder with the largest price relative to its original weight. All
dual inequalities concern the full selector probabilities; the tube
and the difference need not satisfy them separately.

### 6.10. The two interior neighbours of a honeycomb parent

In the full induced H mask write R(v) for the probability that the
root reaches v at occupation s. Let u be a parent different from the
root, with exactly two neighbours v,w inside the mask. Then

    (1+s²) R(u) ≤ s [R(v)+R(w)].

Delete u, and let A be the event that at least one of v,w is reached.
The first visit to {v,w} cannot pass through u, so R(u) = s P(A)
and the union of the two reach events in the original mask equals A.
We claim that the probability of reaching both in the original mask
is at least s² P(A). Fix everything except u,v,w. The root component
off these sites defines which of v,w can be entered first. If the root
is itself one of them, just that one is eligible. If only v is eligible,
A requires v open, and opening u and w then suffices for both. The
case of w is symmetric. If both are eligible, A has conditional
probability 2s−s² and opening both suffices, of probability s².
If neither is eligible the claim is vacuous. This proves the inequality.

Let the two internal paths from u to parents l and r start with v and w
and have lengths a and b. By Harris's inequality,
R(l) ≥ s^(a−1) R(v) and R(r) ≥ s^(b−1) R(w). Thus the expression

    s^(2−a) R(l) + s^(2−b) R(r) − (1+s²) R(u)

is nonnegative. Add nonnegative multiples before clipping the signed
prices in Section 6.8. The independent checker finds admissible paths
by a separate search on the induced graph. The two first steps must
be distinct. The inequalities apply at s to full reach probabilities.

At the raw occupation p, if the reflection of Section 3.1 preserves
the forbidden set, it fixes the root and interchanges reflected
parents of the aligned mask. Their full reach probabilities are equal.
Take the larger of their two tube lower bounds for both terms of the
raw row before bounding the remainder and constructing the chords.
The two tubes themselves can differ. The separate checker tests
reflection of the whole induced vertex set. The rule is enabled by
`--neighbours` and recorded as `reflected-two-neighbours-v1`.

### 6.11. Individual contact prices and five-bit payments

For each fixed entrance i and profiled contact k one can choose a
separate signed vector K in Section 6.8. Its inequality has to hold for
every wiring, before any averaging. The law of the exterior field and
the table of nonnegative A vectors may still be shared within each type
(d,j). The `--per-contact` witness keys are `d:j:i:k`; no choice may
depend on a realized site configuration. Both verifiers reconstruct the
entire set of keys. There are 308 such vectors for H13 and 161,396
inequalities on their five components. The search adds violated rows,
then increases each central coefficient by the exact maximum shortfall
divided by m_z, rounded up on the integer grid. This last operation
uses **all** rows including those absent from the search. The separate
checker tests the full inequalities without the LP solver.

With `--word-prices` replace 1/k(z) in Section 6.8 by a function of
the five visible reached bits centered at z. Keep 1/k except as follows:

| Bits, allowing reversal | Payment |
|---|---:|
| 01101 | 1/4 |
| 10111 | 1/6 |
| 11111 | 5/36 |

The function is positive, invariant under reversal and decreasing as
bits are added. It is bounded above by 1/k, so the old unprofiled corner
estimates still apply. The sum of payments from positions −4 through 4
is at least one on each of the 4096 thirteen-bit words with central bit
one. The primary check sets all four outer bits to one by monotonicity
and sums integers in units of 1/180. The second check enumerates all
words. Thus both the covering step and the Harris step in Section 6.8
remain valid. Recompute the exterior laws with these new payments.

### 6.12. Necessary connections at the two endpoints

**H.** In the original mask, with tilt factors bᵥ, raw upper R, and
individual lower probabilities ℓᵥ, let m be the probability of reaching
parent u. The sum below is over selectors, allowing repeated parents.
For an internal path of length d from u to v, Harris's inequality gives
P(reach v) ≥ pᵈ m. A reflected copy of u may serve as an additional
source when reflection preserves the whole rooted mask. Consequently

    Σᵥ bᵥ max(ℓᵥ, pᵈ⁽ᵛ⁾ m) ≤ R.

Use distances through ten and just ℓᵥ beyond. The left side increases
strictly for m ≥ ℓᵤ because of the term at u. Solve this piecewise
linear inequality and also impose m ≤ p² for u distinct from the root.
Round the cap up on the 2⁻⁹⁶ grid. The separate check tests the endpoint
bound or verifies that the displayed sum there is at least R. Use the
smaller of this cap and the previous one in Section 6.2.

**T.** Consider the nonnegative residual of Section 6.9. On a selector
requiring a closure, remove the closed vertex and require its bit to be
zero. Around each endpoint form the induced distance-two ball after
this deletion. The balls must be disjoint. A full connection requires
each centre to be open and to have an open path of two steps to its
second layer. Indeed a simple path to the other endpoint has to leave
the first layer; just before it first hits the second layer it is at a
neighbour of the centre. This also applies in reverse.

Let Cⱼ be the sum of original selector weights times the number of
assignments on the full n-site mask with j open sites satisfying these
necessary conditions. Count the two balls separately, convolve with
the binomial counts of the free sites and include the closure in n.
One implementation fixes the first layer, the other the second. There
is no independence assumption between selectors. The residual's total
weight on layer j is between zero and Cⱼ. With D its mean upper bound
at p and Sₖ(x) = Σ_{j>k} Cⱼ xʲ(1−x)ⁿ⁻ʲ, its mean at s > p is at most

    Sₖ(s) + (s/p)ᵏ ((1−s)/(1−p))ⁿ⁻ᵏ [D − Sₖ(p)].

This follows by subtracting the cutoff likelihood ratio times the old
mean. Only layers above k have positive coefficients. The producer
fills the highest layers first; the checker allows the positive part
of the bracket and rounds up on the original grid. If D covers all
layers, S₀(s) alone suffices since the closed-root layer contributes
zero. `--endpoint-bounds` selects both refinements.

### 6.13. Entropy of a honeycomb connection

Fix one H mask and distinct terminals. Write m(x) for their connection
probability at x, L = −log x and N for the number of open pivotal sites:
closing any one of them destroys a connection that presently exists.
Then E N = x m′(x) by differentiation. For the masks checked below and
149/250 ≤ x ≤ 3/5 we obtain

    m log(1/m) ≤ L [(1−δ) x m′(x) + 6δ m],   δ = 47/500.

**One reveal.** Order all bits in advance. Given the previous bits, let
a and a+d be the conditional connection probabilities with the next
site v closed and open respectively. Monotonicity gives d ≥ 0. With
φ(u) = u log u, φ(0) = 0, the expected increment of φ of the conditional
probability is

    J = (1−x) φ(a) + x φ(a+d) − φ(a+xd).

These increments telescope in expectation to m log(1/m). The deficit
D(a,d) = xLd − J is homogeneous, nonnegative and increasing in each
argument. Indeed D(0,d) = D(a,0) = 0, its derivative in d is
x log((a+xd)/(x(a+d))) ≥ 0, and its derivative in a is nonnegative by
concavity of log. The conditional probability of an open pivotal is xd.

Suppose one turn through v has a bypass along the rest of a hexagon:
the three internal bypass vertices are all later in this order. Write
h for the conditional probability over the other bits that v is pivotal
when opened and some simple connecting path uses that turn. Then h ≤ d.
Fix all remaining bits except the three bypass bits. If any assignment
contributes to h, opening all three permits a connection with v closed:
replace the turn and erase loops. Hence a ≥ x³ h/(1−x³), since in each
such fibre the all-open assignment is excluded from h. For c = 67/250,
we have x³/(1−x³) ≥ c, so D(a,d) ≥ h D(c,1) ≥ (47/100) x L h.
For the last inequality observe that

    D(c,1)/(xL) = ∫₀¹ log(1+(exp(L)−1)c/(c+t)) / L dt.

The integrand increases with L by convexity of the numerator in L and
its value zero at L = 0. At x = 3/5 the inequality is exactly

    (317/250)¹⁹⁰² (67/250)²⁶⁸ (3/5)⁷⁹⁵ ≤ (217/250)²¹⁷⁰,

checked with integers. This proves the local saving without estimating
logarithms numerically.

**Ten reveal orders.** Order (o,X,Y) by increasing uX+vY for the six
directions ±(1,2), ±(2,1), ±(1,−1), breaking ties arbitrarily. Also take
two copies each of two orders that place all degree-two vertices first,
in lexicographic and reverse lexicographic order within that class.
For these four orders count turns only at degree-two vertices. In a
given order at most one turn per vertex is selected. The following are
finite checks on the actual graph, repeated independently by enumerating
six-cycles:

* Every turn with an intact hexagon is selected by two of the first six
  orders, using strict rank comparisons for its three bypass vertices.
  At a degree-two site its unique turn has an intact hexagon and is
  selected in at least two more orders, four more if its bypass has
  no other degree-two site.
* Disregard turns touching a leaf for a moment. At each vertex at most
  one turn lacks an intact hexagon. At most two of these missing turns
  have no degree-two neighbour on the turn. Assign each other missing
  turn to the lexicographically first degree-two neighbour on it. A
  degree-two vertex receives at most one assignment per two extra orders
  selecting its turn.

On a successful configuration call a nonterminal pivotal good if some
simple path through it uses an intact turn. This pays for the site in
at least two orders. A pivotal which is neither good nor a terminal
uses only missing turns, since every successful simple path contains it.
If a path uses a leaf, that leaf is a terminal and its adjacent vertex
can be excluded. Otherwise a nongood pivotal has a unique possible
turn. Both neighbours on it are then also pivotal, because every simple
path uses them. Its assigned degree-two neighbour, when nonterminal,
is good and pays the additional two orders. If the assigned neighbour
is a terminal, the missing turn forces the adjacent edge on every path.
At most one such unpaid adjacent vertex is possible per terminal,
including the leaf case. Thus at most six pivotals are unaccounted for:
two terminals, two adjacent sites and the two exceptions above.

Averaging the ten chain rules, each paid pivotal earns at least
(2/10)(47/100)L of deficit. The count is zero on failure. This yields
the displayed differential inequality, including when N < 6.

**Integration.** Put y(L) = −log m(exp(−L)). The inequality above says
that (y−6L)/L^γ is nondecreasing for γ = 1/(1−δ). Thus, with
t = log(s)/log(p) ≥ 1,

    m(s) ≤ s⁶ [m(p)/p⁶]^(t^γ).

Take the certified e ≤ t of Section 6.2 and dyadic
0 ≤ η ≤ 47(e−1)/453. Convexity gives t^γ ≥ t+η. For m(p) ≤ p⁶,
m(s) ≤ m(p)ᵉ [m(p)/p⁶]^η. Use the chord of this convex function only
when the entire support lies below p⁶, retaining the earlier power
elsewhere. The case of zero probability follows by monotonicity. The
producer `analysis/site_hex_entropy.py` and the independent arithmetic
checker use separate powers with directed integer square roots. This
argument concerns the original full-mask event, before the split into
tube and residual. It requires no scaling assumption about the plane.

**Extension to 591/1000 ≤ s < 149/250.** For the exterior comparison
`hexagon-entropy-wide-v2` checks the same proof with a lower bound on
the bypass ratio chosen at the actual s. If 317s³ ≥ 67, then
s³/(1−s³) ≥ 67/250 and all constants above remain valid. Otherwise
use c = 13/50 ≤ s³/(1−s³). The integer inequality

    (63/50)¹⁸⁹⁰ (13/50)²⁶⁰ (3/5)⁸¹⁰ ≤ (43/50)²¹⁵⁰

gives a local deficit of at least 46/100 in place of 47/100. This
gives δ = 46/500 and η ≤ 46(e−1)/454, with the same six exceptions.
For s below 149/250, the complementary T occupation can exceed the
original T probe. In that case `tube_transfer` applies Section 5.3
to the original T tubes, with the closed factors and remainder
transported before rechecking the row contraction at 1−s.

### 6.14. Including the faces just inside the boundary

The five reach indicators in Section 6.8 can be kept while changing
which sites are fixed. For `--inner-faces`, number the original path
0,…,8 from LL to RR. Append a second path, with its vertices in order
starting at 9. Use the following edges between paths and possible
ports to the rest of the mask:

| d | Second path | Edges between paths | Ports |
|---|---|---|---|
| 1 | 9,…,10 | 2–9, 5–10 | 0,1,6,8,9,10 |
| 2 | 9,…,15 | 1–9, 3–11, 5–13, 7–15 | 0,8,9,10,12,14,15 |

These patches contain one and three inner hexagons respectively.
Check the induced edges at each actual placement, exclude the root
from the patch, and require at most one remaining incident edge at
each port and none elsewhere. A missing port edge is allowed. Fix the
outside sites. Each component of open sites there induces a block of
ports, with one distinguished block for the component of the root.
An unused port can be a singleton. Enumerating all such partitions
includes every possible outside configuration. An empty distinguished
block contributes zero. For every other partition we integrate all
11 or 16 Bernoulli variables before choosing the five nonnegative
prices in Section 6.8. This gives a valid conditional bound because
the continuation field is independent of the entire first field.
The suppression test on sites 6,7,8 and the exterior law are unchanged.

The producer propagates reachable sets in parallel over 2¹¹ or 2¹⁶
assignments. The checker enumerates the second path separately, contracts
its open runs along with the fixed outside components, then uses the
resulting partition on the original path to look up the nine-site
enumeration. In both calculations retain the five marginals and the
joint masses on central reach. At 2981/5000 the two arm lengths give
553 and 2838 distinct vectors. The two entrance types for each length
require 6782 price vectors and 237,370 checks against nonzero exterior
laws. There are 308 separate five-marginal envelopes, with 343,984
additional inequalities. All acceptance checks use integers or rationals.

### 6.15. Two downward occupation comparisons

Suppose H and T estimates start at p and r with p+r ≥ 1. For a
complementary pair s, 1−s with 1−r ≤ s < p, apply Section 6.2 on H,
including Sections 6.8 and 6.10–6.14 when indicated. If 1−s < r,
apply Section 6.2 also to T. A second T selector has an independent
closed-site factor. Its contribution changes from (1−r)m to at most
s mᵉ, where rᵉ ≥ 1−s and the increasing event defining m excludes the
closed site. The same residual budget and the factor s/(1−r) on its
chord slope apply. At 1−s = r use the already checked T witness, including
all four row bounds. There is no interpolation at this endpoint.

The option `--both-down` in `analysis/site_rim_certificate.py` records
the choice. `analysis/site_rim_paircheck.py` rechecks the parent signs
and lower endpoint, reconstructs H through `site_rim_crosscheck.h_rows`
and replays T through `site_certificate_crosscheck.row_proof`. It enforces
the exact complement and cubes the primitive T tilt. At the endpoint it
also requires the stated T tilt and rows to equal those in the parent.

### 6.16. Direct summation with the enlarged H patch

For a fixed H occupation, the conditional inequalities of Sections
6.8, 6.10, 6.11 and 6.14 yield a signed linear combination of the full
reach probabilities. They do not require a likelihood comparison.
Apply all of these inequalities and the corner terms before taking
the positive part in Section 6.4. `analysis/site_rim_direct.py` keeps
only the exact inputs, wiring tables, contact envelopes and multipliers.
It regenerates the full mask, with no supplied probabilities. One
implementation starts from the corner terms and adds the individual
envelopes. The second starts from the old five-contact charges, verifies
strict positivity before undoing their contributions, checks all patch
wirings by contraction and applies the new payments. It requires equality
of every resulting rational coefficient, including every zero.

The two native transfers use the same protocols as Section 6.4. The
combined checker accepts only a contracted H pair and integer replay,
and a contracted T pair and integer replay, with the same plans and
prices in each family. Each integer upper bound must be at most the
corresponding binary64 bound. A proposal alone proves no rate inequality.

### 6.17. An exterior hexagon and two exponential weights

An open component of a fixed complement records connectivity, but
forgets how many edges it takes to traverse the component. For this
reason a partition of its ports need not determine whether a path
fits a prescribed length budget. The following H comparison works
with unrestricted finite paths on the infinite graph.

**A finite supremum.** Let A be the H tilt in the original checked
parent comparison at occupation p, and take 0 < s < p and Q > A > 1.
The length argument in Section 3.6, followed by monotone convergence
and thinning from p to s, gives fᵢ(v) ≤ C A⁻ʸ for the unrestricted
entrance probabilities at s and target height y. Changing the positive
entrance weights costs a finite constant. For η > 0 set

    Mη = supᵢ,ᵥ fᵢ(v) / [Vᵢ (Q⁻ʸ + η A⁻ʸ)].

This is finite for each η. The desired uniform bound will follow
from two strict row comparisons. At a contact z of height h and type
j use the common normalization

    J = Mη Vⱼ [Q^(h−y) + η (Q/A)² A^(h−y)].

For a successor of type k at height h+Δ reached after n steps, the
resource including n compulsory opens is at most

    J sⁿ Q^Δ Vₖ/Vⱼ,

provided Δ ≥ −2: indeed A^Δ ≤ (Q/A)² Q^Δ. This includes n = 0
at z. Check the height condition at every placement, including the
ordinary one-step comparisons at corners. All heights here refer to
the translation coordinate of the orbit representative. Exclude a
fixed finite set of near targets containing the masks, all contacts
and all displayed local patches.

**The unrestricted exterior event.** Use the contact cover of
Sections 6.8 and 6.11, with the same four-arc checks. Fix z, its
parent u and the two possible first sites l,r. Delete N[u] except z.
On a simple open path take its last visit to a neighbour of z.
Thus conditional on z open the continuation is Z = X ∨ Y, where
X requires l open and a suffix from l avoiding z and r; Y is the
corresponding event from r avoiding z and l. Both suffixes retain the
original exclusions. Conversely each such suffix gives a path. As
in Section 6.8 use Z′ in the charge, deleting the resampled right
parent v if d = 1 and one of the interior sites 6,7,8 is reached.
All other extra exclusions may be relaxed. The unrestricted version
of the pointwise cover follows by the same concatenation and loop
erasure, without a length condition.

Besides z the neighbours of l are t,a and those of r are v,b. Here
t is the second left rim site; v is the second right rim site for
d = 2 and the right parent for d = 1. Let c be the common neighbour
of a and b. The five-site induced patch (t,a,v,b,c) has edges a–c
and b–c only, and avoids N[u], z, l and r. After removing the two
first sites there are respectively 2,1,2,1,1 possible edges from
these five vertices into the remaining complement. Neither first
site has another route into that complement. Fix its open sites.
Their components partition the seven half-edges, with a distinguished
component for the target. An unused half-edge can be a singleton.
If the target is closed or no half-edge leads to its component,
the two branch events vanish. Otherwise the open patch connects
to the target exactly by propagation through the two induced edges
and the blocks of open ports. X tests t or a so connected, and l
open; Y tests v or b and r open. The same partition applies after
closing v. Enumerating all partitions, including nonplanar ones,
gives 146 nonzero maps from the 32 patch assignments to the two
possibilities of branch availability and their unions.

**Nine probabilities.** For each wiring of the interior patch in
Section 6.14 bound the expected payment in Section 6.11 by the
central reach probability times a nonnegative linear combination
of the following nine quantities in the second field:

    P(Z), P(X), P(Y),
    P(X | t closed), P(Y | v closed),
    P(X | a closed), P(Y | b closed),
    P(X | t,c closed), P(Y | v,c closed).

Before conditioning on complement components, fix the five patch
bits and the two first bits. The payment decreases in the remaining
bits and the event Z′ increases, so Harris bounds the expectation
of their product by the product of their expectations. Average the
four remaining rim bits in the payment under their product law.
Only now expand the event probability by exterior partitions.
The conditional resource probabilities divide the joint masses by
1−s or (1−s)². These denominators are unchanged for every exterior
partition, by independence of its determining bits. Thus checking
the linear inequality for each map separately is sufficient.

After including the open z bit, the first three probabilities cost
the zero-step and both one-step bounds. With t closed, the l suffix
must go through a, avoiding N[l] except a. With a closed it must
instead go through t. This gives the two left second-step bounds,
and the same argument applies on the right. With both t and c
closed, a must use its only neighbour other than l,c. The remaining
suffix avoids N[a] except this new vertex. The three paid sites are
z,l,a. The new entrance event ignores l,a,c; the further exclusion
of t can be dropped on the graph with t deleted, then restored with
an independent unrestricted state. This proves the third-step bound
without paying for a closure twice. Use the reflected argument on b.

**Combining the two sums.** Apply the signed five-marginal envelopes
of Section 6.8 to those nine bounds, and use the corner estimates
with their nonnegative continuation budgets. At a given centre all
terms, including the negative coefficients, carry the same factor J.
Expand J into its two summands. In the first sum weight centres by
Qʰ; in the second by Aʰ, keeping Q in every successor bound. Apply
the reach inequalities, final clipping and selector chords separately
to each sum. Call the resulting normalized row bounds Uᵢ and Wᵢ,
including (Q/A)² in Wᵢ. For every far target this gives

    fᵢ(v) ≤ Mη Vᵢ [Uᵢ Q⁻ʸ + η Wᵢ A⁻ʸ].

If γ = maxᵢ max(Uᵢ,Wᵢ) < 1, the near targets give a bound C₀
independent of η, so Mη ≤ max(C₀, γ Mη) implies Mη ≤ C₀.
Let η decrease to zero to obtain τ_H(s) ≥ log Q. The finite
supremum at the outset requires only the old bound at A.

`analysis/site_outer_bound.py` uses flooding from the target block
and integrates the remaining open runs. `analysis/site_outer_crosscheck.py`
instead merges components and enumerates all 2¹¹ assignments of
the eight arm sites and three additional sites. It checks the
conditional prices, geometry, both row sums and the exact attachment
to the original tilt. It also replays the unchanged lower endpoint,
both signs and the complementary T comparison. At the occupations
below the H calculation tests 6,782 × 146 = 990,172 conditional
inequalities before checking the individual contact envelopes.

**Joint search.** With `--joint-weights`, `analysis/site_outer_joint.py`
maximizes a common additive slack before dividing the two sums by the
entrance multipliers. There are eight inequalities: four entrances,
each at Q and at A. The two sums have separate nonnegative clipped
prices and separate maximum prices on the residual. They use one set
of entrance multipliers, reach corrections and contact envelopes.
The solver adds violated interior inequalities in batches. Integer
repair raises the central coefficient where needed, using every
interior distribution. The saved witness has the same format as in
the original search; the two exact checks are unchanged.

With `--split-envelopes` the two partial sums may use different
five-marginal envelopes and reach corrections. In fact, for each
fixed interior wiring the conditional charge is bounded by J times
the same function of the wiring in both sums. After expanding J,
each positive summand can majorize that function separately. Each
sum can then use any of the valid marginal inequalities. The entrance
weights, conditional prices and successor bounds are still common.
Both checkers require `anchor_envelope` and `anchor_dual` together,
and check the extra set against all the same wiring laws.
The split search first maximizes common slack on the current subset of
constraints. A second solve minimizes the sum of the eight costs with
slack at least the proposed optimum minus 2 × 10⁻⁷. This tolerance
affects only the choice of a candidate. All eight final tests use
strict rational comparisons after repairing the intercepts.

### 6.18. Sharing the charge between the two ends of a path

The absence of a length cutoff in Section 6.17 allows every open arc
of a rim component to be used. This requires an extra geometric check.
For each component of the full, deterministic rim, take the union D of
its contacts and all its exterior paths. Check that D avoids the mask
and that D ∩ N[u_z] = {z} for every contact z of that component. Two
exits of the same parent can occur in different components. The check
is made on the entire component, including the sites between contacts.

Fix the first field and keep only the arcs whose paths are open in
the second. If some A_y occurs, then B′_z occurs for every contact z
in the open component of y with reached parent. Indeed concatenate
the open route from z to y with the suffix at y. The route satisfies
all the required exclusions by the check on D, and the suffix after y
avoids N[C]. A component consisting only of y is allowed.

Write the five bits visible from z as LL,L,1,R,RR. Each outer bit
requires both the corresponding reached parent in the first field
and an open route from z on the indicated side in the second field.
A missing position gives zero. In units of 1/180, take a charge
from the left as follows:

* If LL = L = 0, take 90, reduced to 60 if R = RR = 1.
* If LL = 0 and L = R = 1, take 30.
* Otherwise take zero.

Add the reflected charge from the right. On a path with at least one
reached contact, the leftmost such contact contributes 90 from the
left, or 60 with another 30 at the next contact. In the latter case
the next two contacts are reached, so the second rule applies at the
next one. The reflected argument supplies the other 90, including
when both ends fall on a single contact. The charge never exceeds
180 divided by the number of visible hits. At unprofiled corners
we can therefore keep paying that reciprocal count and use the
previous corner estimates.

An open cycle with two consecutive absent hits can be cut between
them without changing any visible hits at reached contacts. For the
remaining cycles, verify five disjoint pairs of consecutive unprofiled
contacts on each deterministic cycle. Each pair has at least one
reached contact whose reciprocal-count payment is at least 1/5.
This supplies the full unit even if every profiled payment vanishes.

For Harris averaging the first field is fixed. Opening more exterior
sites can extend the visible run on either side; it cannot add a
nearer hit behind one already visible farther away. On these
extensions the price is decreasing. This last restriction matters:
the charge of 01101 is zero while that of 01111 is 30. Such a change
would require a different first field. The primary implementation
tests every permitted addition. The independent checker shortens the
visible runs of each fixed word in all nine ways. The subsequent
conditional inequalities and both exponential row tests are those of
Section 6.17. The option `--rim-ends` records the payment rule
`open-rim-endpoints-v1` and includes `--outer-face`.

### 6.19. Interpolating two sweeps of the same mask

Use the same entrance, finite vertex set of size n, edges, exclusions,
exit priorities and target types at occupations l < s < h. Write
s = (a l + b h)/d with a,b positive integers and d = a+b. For each
selector k let Pₖ(p) be the probability of its full event at p.
On T the second selector includes the prescribed closure of the
earlier parent. Choose G with

    Gᵈ ≥ max(sᵈ/(lᵃ hᵇ), (1−s)ᵈ/((1−l)ᵃ (1−h)ᵇ))ⁿ.

The product probabilities of every configuration satisfy the
corresponding geometric-mean bound. Sum on the selector event and
apply Hölder to obtain Pₖ(s) ≤ G Pₖ(l)^(a/d) Pₖ(h)^(b/d).
This holds for any fixed event, including the nonmonotone second
selector. Events may overlap.

Let uₖ and vₖ be the positive base charges qʸ wⱼ/wᵢ of the two sweeps.
They can use different tilts and entrance weights. With Fₖᵈ ≥ (vₖ/uₖ)ᵃ,
Young's inequality gives

    vₖ Pₖ(s) ≤ G Fₖ [a uₖ Pₖ(l) + b vₖ Pₖ(h)] / d.

Split uₖ Pₖ(l) into the certified lower mass mₖ and an unknown
nonnegative remainder, and similarly split vₖ Pₖ(h) at tₖ. The
remainders sum to at most X and Y, obtained by subtracting the lower
masses from each original row bound. Each tube only supplies a lower
bound for its own endpoint. Their widths can differ. The closure
factor is included once at each endpoint.

For nonnegative final prices cₖ in the units of the second sweep,
after all signed credits and clipping at the target occupation, use

    Σ cₖ vₖ Pₖ(s) ≤ Σ cₖ G Fₖ (a mₖ + b tₖ)/d
                        + maxₖ(cₖ G Fₖ) (a X + b Y)/d.

The first term is an upper allowance. It does not assert a lower
probability at s. Apply the inequality separately to both H sums
when using Section 6.17. The calculation uses d ≤ 64 and upward
integer roots on the 2⁹⁶ grid. `analysis/site_mask_interpolation.py`
generates these factors. `analysis/site_outer_crosscheck.py`
rebuilds both graphs and selector lists, checks both inequalities
for G and every Fₖ by integer powers, and sums the prices in
unweighted probability units. The audit requires a paired replay for
each additional sweep. Tiny H and T masks with different weights,
tilts and tube widths are tested in `test_site_tube_interpolation.py`.

### 6.20. A second triangular detour without a length cutoff

The `--ring-t` comparison uses the last-contact exploration in Section
3.2, with the two independent fields of Section 3.9. The entrance
probability fᵢ(v) now allows arbitrary finite paths. Start with a
checked bound fᵢ(v) ≤ C A⁻ʸ, where y is the primitive target height
and 1 < A ≤ Q. For s at or below the occupation of the parent
comparison this follows by monotonicity of the entrance event. For
a higher s, first check the finite-length comparison at s itself
using Section 6.9, and take its limit. The latter witness is recorded
as `initial_witness`. One may decrease its tilt to Q: for negative
heights use fᵢ(v) ≤ 1. This initial step uses the original overflow
payments of Section 3.13.

**Redirection.** Keep the full directed chains. At z write u for its
first parent and x,u for the ordered parents of its successor w. Keep
the direct rule whenever x is reached. On the event that u is reached
and x closed, write w,a,b,c for the checked detour of Section 3.10.
The neighbours of z outside N[u] are precisely a,b,c. In the resampled
field, in addition to the old redirections, use the route

    w,g,m,h,n,k,c

where h neighbours both a and b. The five new sites are distinct,
outside N[z] and disjoint from N[u]. For each later direct step to t
with first parent v, check that the new sites avoid N[v] except
possibly t. A later shared-parent detour retains the current
exclusion when it replaces the first edge. Thus the induction of
Section 3.9 applies to the longer prefixes, with loop erasure before
each step. Heights increase strictly, so every successful path has a
terminal contact. There is no overflow charge in this comparison.

For w open a sufficient condition for redirection from every possible
open first neighbour is the increasing event

    D = (a ∧ b) ∨ (a ∧ h ∧ n ∧ k) ∨ (g ∧ m ∧ h ∧ (b ∨ (n ∧ k))).

Indeed the first clause reaches a and b and hence c if open. The
second reaches a, any open b and any open c. The third reaches
an open b or reaches c if open via n,k; an open a is adjacent to w.
Here and below a letter in an event means that site is open.

**Conditional saving.** Separate the old failure event into two
disjoint cases: a closed; a open and b closed. Leave b random in
the first case. The conditional probabilities of D are respectively

    δ = s³ [s + (1−s)s²],     s³ ≥ δ.

Fix w open and the bits specifying just one of these cases. All
remaining bits are product bits. The event B_z of a suffix and the
union of the allowed last-neighbour events in Section 3.12 are each
increasing on this space. Harris bounds the probability of any such
event intersected with Dᶜ by at most 1−δ times its probability.
In the second case a path visiting a already redirects, so only the
last neighbour c needs to be considered. In the first use the union
through b or c. Apply Harris **before** bounding this union by U;
the subtractions in the calculation of U need no conditional estimate.
For the simpler B_z bound, after extracting 1−δ, recombine the two
cases and use Harris for B_z and a ∧ b, with w independent of B_z.
Thus the only changed part of the old charge is the extra amount on
the second selector at w, in units of the continuation at z:

    (1−δ) min(s−s³, s(1−s)(U+s r_c)).

The term for w closed, the direct steps, the fan inequalities and
their closed-successor improvements are unchanged. In particular no
independence is asserted after conditioning on failure of a detour.

**Controlling the two heights.** Use Mη of Section 6.17 with T
entrances, and at contact z of height d and type j put

    J_z = Mη Vⱼ [Q^(d−y) + η (Q/A)⁴ A^(d−y)].

Every local bound uses at most two primitive edges, hence height
increment Δ ≥ −4. This proves the same successor bounds as before
since A^Δ ≤ (Q/A)⁴ Q^Δ. For each original selector, before redistributing
any charges, let t be its terminal probability divided by J_z, including
its first-field event of probability m. Then 0 ≤ t ≤ m, since a
terminal event requires B_z. For the second summand use

    (Q/A)⁴ Aᵈ t ≤ Qᵈ t + max(0, Q⁴ A^(d−4) − Qᵈ) m.

This argument attaches the surcharge to the original selector even
when one of its costs is subsequently assigned to a neighbour. Bound
the common sum of Vⱼ Qᵈ t by all the signed comparisons above, adding
reach corrections and clipping each final price at zero. Only now add
Vⱼ max(0, Q⁴ A^(d−4) − Qᵈ) per unit of original probability. Divide
by the starting entrance weight and apply the appropriate tube or
mask allowance. The same four strict row bounds now dominate both
summands. The finite-supremum argument of Section 6.17 gives the
primitive rate log Q and the macroscopic lower bound 3 log Q.

`analysis/site_triangle_ring.py` constructs the five sites by common
neighbours. `analysis/site_triangle_check.py` walks the induced arc,
enumerates the 32 new assignments for each pair a,b and checks all
later exclusions. It subtracts the old overflow and the new discount
from the earlier clipped prices, using max(0,max(0,x)−d) = max(0,x−d)
for d ≥ 0. It then adds the surcharge. Each T row below has 67 extended
detours. The finite test enumerates all 256 assignments to a,b,c and
the five new bits, checking reachability and monotonicity of D.

### 6.21. Lower bounds on H reaches from a second tube

Fix the entrance, full mask, excluded sites and target parent. Let M(p)
be the unconditional probability of reaching that parent in the full
mask at p. On H there is no prescribed closure. If a tube calculation
at l < p gives a lower bound m, then m ≤ M(l). Choose a dyadic exponent
0 < e ≤ 1 such that (1/l)ᵉ ≥ 1/p. Section 6.1 at occupation lᵉ, with
exponent 1/e, gives

    M(p) ≥ M(lᵉ) ≥ M(l)ᵉ ≥ mᵉ.

Take the maximum of the original lower bound at p, m and the downward
approximation to mᵉ. This bounds the **full** event. The two tubes need
only lie inside the same mask; neither must contain the other. Apply
reflection, if valid for this entrance, after taking the maximum. Deduct
the new lower bounds from the original upper row at p and rebuild the
chords of Section 6.2. The row and the reach probabilities to which the
chords apply still refer to p. The proof does not identify either tube
probability with a full-mask probability.

`--lift-h` stores `honeycomb-reach-power-v1` with the lower tube's
digest, exponent and 2⁻¹²⁸ lower numerators. The producer uses downward
2⁻⁹⁶ power calculations. The independent checker uses 160 fractional
bits and checks the occupation inequality, the mask and the ordered
entrances, exits, parents and target types. The audit requires an
integer report covering the exact lower tube digest, including when
the four exit rows in that report are unused in the inequality.

### 6.22. Separate triangular failure cases

The `triangular-outer-pair-v2` option adds two choices to the minimum
in Section 6.20. Keep the notation w,a,b,c and write rᵢ and Rᵢ for the
normalized costs of Yᵢ and its far continuation in Section 3.12, with
i in {b,c}. Paths may have arbitrary finite length. The three outer
neighbours of i form a chain t,m′,d, where d is also adjacent to the
other endpoint j. All three are outside N[u]. For the union Y_b ∪ Y_c
one may use either bound

    Uᵢ = rⱼ + (1−s²) rᵢ + s²(1−s) Rᵢ.

Indeed the part of Yᵢ where j or d is closed costs at most (1−s²)rᵢ
by Harris. If j,d are open, any visit to d or m′ connects j. If a
suffix leaves via t and m′ is open it also connects j through d,m′,t.
Thus the remaining case requires m′ closed and a suffix from t avoiding
N[i] except t. The latter event ignores m′ and d. It also ignores j
since j neighbours i. Hence we can charge s²(1−s) Rᵢ. Near targets
are excluded as before.

Now condition on w open. In the case a closed, split according to b.
When b is open, the route through g,m,h suffices; when b is closed,
the longer route uses all five bits. In the case a open and b closed
only c remains, and h,n,k suffice. In each case apply Harris to
the increasing last-neighbour event and the decreasing failure event
with the specified bits fixed. Put F = 1−s³ and G = 1−s⁵. In the first
case use F times the whole union probability plus G−F times its part
with b closed. The latter part costs at most (1−s)r_c since Y_c
ignores b. In the second case Y_c ignores both a and b. Including w
and the case probabilities gives the new upper bound

    s(1−s) [F Uᵢ + ((1−s)(G−F) + s F) r_c].

The coefficient G−F is nonnegative. No lower estimate on the union
or one of its events is used. The verifier also accepts the previous
rule `triangular-outer-detour-v1` using its original minimum. Both
rules pay the same surcharge on each original selector. The tests
enumerate the five bypass bits at each failure case and the five
outer sites of the pair with all additional links and target sets.

### 6.23. Redirecting to the second triangular contact

Consider two consecutive arcs z → w → r with first parents u,x,y.
The ordered parent lists at w and r are (x,u) and (y,x). Use this
rule only on the first selector at z. With x closed, let θ be sᵈ
if the recorded path from u to y avoiding x has d edges; otherwise
take θ = 0. Conditional on u reached and x closed, Harris on the
remaining mask bits gives probability at least θ of reaching y.
Conditional on u reached, x is reached with probability at least s
because it is adjacent to u. Consequently r has a reached parent
with conditional probability at least R = s + (1−s)θ.

Use the labels a,b,c,g,m,h of Section 6.20. Check the two paths

    r,g,a,z    and    r,g,m,h,b,z.

Apart from r both avoid N[x] and N[y]. Their vertices occur in the
checked earlier prefixes or the extended detour at z. Before z the
direct-step tests at w and r already exclude N[x] except w and N[y]
except r, respectively. With w closed the prefix cannot contain w.
The original suffix avoids the neighbourhood of every reached parent.
Therefore, whenever r has a reached parent and one of these paths
is open, prepend it and erase loops. The resulting path has the
required exclusion for the selected parent at r. Later direct steps
remain valid by the same prefix tests. A shared-parent detour at r
keeps the current exclusion. Each step still strictly increases height.

In the resampled field w is independent of B_z, since w belongs to
N[u]. With w closed and a open it suffices to open r,g. With w and
a closed it suffices to open r,g,m,h,b. For each fixed value of a,
Harris applies to B_z and the respective opening event. Let B be the
probability of B_z in units of J_z, and B₀ the part with a closed.
Then B ≤ 1 and B₀ ≤ (1−s) min(1,r_b+r_c), by Harris and the two
last-neighbour bounds, whose suffixes ignore a. After averaging over
the first field, the part with w closed thus costs at most

    (1−s) [(1−R s²) B + R (s²−s⁵) B₀]
    ≤ (1−s) [1−R s² + (1−s) R (s²−s⁵) min(1,r_b+r_c)].

This replaces the former 1−s term on m(u). For w open and x closed,
there is a further option when y is reached and r is open: prepend
r,w to z. Here w and z avoid N[y]. In the failed-detour estimates
the bit at r is distinct from all specified detour bits. Given those
bits, the remaining event being bounded (B_z or a union of allowed
last-neighbour events) is increasing. Requiring r closed therefore
costs at most a factor 1−s, by Harris. Apply this factor before the
union estimates, including the split by b in Section 6.22. Averaging
over y multiplies the extra charge on the second selector at w by
at most 1−sθ. These changes concern disjoint states of w. The existing
second-selector estimates for paths starting at w and the original
height surcharge are retained.

`triangular-two-contacts-v3` checks both routes and uses the two
linear forms for the w-closed charge. The second checker walks the
paths from r, subtracts the savings from the former charges and
recomputes the total. For the mask (9,−10,15), each of the four
rows has 61 such arc pairs. The finite tests enumerate all assignments
of b,h,m,g,r at both values of a, and reject changed parent lists.
Upward transport from a single set of tubes first checks a finite-length
contraction at s using Section 5.3. It provides the initial bound A
for Section 6.20.

### 6.24. Two observations of an increasing tube event

For a triangular selector fix the same induced tube at occupations
l < p < s. Delete the prescribed closed site, if present, and force
the root and parent open. Write k for the number of distinct forced
vertices and n for the number of other vertices in the tube. Its
connection event E is increasing on these n independent bits. The
lower observation L at l and upper observation U at p are divided by
lᵏ and pᵏ respectively. The latter uses the rounding bound of Section
6.9 and may be capped at one. The closure factor is applied separately.

For a uniformly random permutation of the n bits, open them in that
order. The first index at which E occurs is a random threshold K in
{0,…,n+1}, with n+1 denoting failure even with every bit open. At
occupation t the probability of E equals the average of
Tₜ(K) = P(Bin(n,t) ≥ K): the initial segment of random binomial
length has the Bernoulli product law. The distribution of K is common
to all three occupations. Thus for any nonnegative α, β,

    Pₛ(E) ≤ α U − β L + maxⱼ [Tₛ(j) − α Tₚ(j) + β Tₗ(j)].

This is a finite inequality. It does not require a fit or any
regularity of the occupation derivative. The producer proposes α, β
by equating the values at zero and two adjacent thresholds and rounds
them to the 2⁻⁹⁶ grid. It computes the maximum over every threshold
using cumulative probabilities. The independent checker adds the
binomial masses from the all-open layer down, including the empty
tail, and checks the final upward rounding. Multiply the resulting
bound by sᵏ and by 1−s when a closure was prescribed.

Subtract only the original tube **lower** bounds from the full
upper row at p. The complementary event need not be increasing;
transport this remainder separately with the endpoint counts of
Section 6.12. Check the finite-length comparison at s and then the
unrestricted comparison with its surcharge. The option `--tube-pair`
selects `increasing-tube-tails-v1` when the second file is the original
T tube at p and the first is at a lower occupation. The paired replay
report must cover both exact digests. The four-bit test checks all
168 increasing events, including the two constant events.

### 6.25. A precision limit for the triangular comparison

Fix the four T entrances, mask (9,−10,15), ordered selectors, arcs
and one-step test `triangular-two-contacts-v3` of Section 6.23. Use
the raw sweeps and width-ten tubes #8293/#8281 at P = 201/500 and
#8345/#8343 at R = 101/250. Allow arbitrary positive effective
entrance weights, every admissible marginal correction and all
admissible initial bounds. The following are **lower bounds on the
upper endpoint obtainable from this test**, with its rate used at the
probe itself. They have no implication of the form a* > 4.

| T occupation s and test | Tilt Q₀ | Comparison vector v | Minimum ratio > | Minimum slope > | Test endpoint > |
|---|---|---|---:|---:|---:|
| P to R, Section 6.19 or unchanged endpoint | 543/500 | (10000,8809,6234,4887) | 1.00755 | 8.75409 | 4.040344218247 |
| R to 409/1000, unchanged R, Section 5.3 or 6.24 | 541/500 | (10000,8847,6393,5101) | 1.00840 | 8.10247 | 4.229518344209 |

With the then available lower endpoint 3.665627303583 these procedures leave
width greater than 0.374716914664 throughout the indicated range.
Other masks, direct summation at prescribed prices, different transports
or a further argument about the rate have separate precision questions.

**Budget.** Write the test on nonnegative final prices c in unweighted
probability units as Σ aᵢ cᵢ + D maxᵢ bᵢ cᵢ. This dominates Σ mᵢ cᵢ
for any m ≥ 0 with Σ (mᵢ−aᵢ)₊/bᵢ ≤ D. We construct such m, with
no assumption that they are realizable by a percolation law.

In Section 6.19 use, for each selector, the smaller of the two
unweighted lower masses for a and 1/max(u,v) for b, where u,v are
the two old charges. Use the smaller of the two residuals for D.
These substitutions only decrease the test: the likelihood factor
is at least one by weighted AM–GM, the weighted arithmetic mean of
u,v is at least their geometric mean and the residual multiplier
in unweighted units is at least 1/(u^(a/d) v^(b/d)) in the notation
of that section. This also covers the two unmoved endpoints.

For the second interval use the original masses, reciprocal charges
and residual at R. In Section 5.3 the fractional binomial tail
increases in s. In Section 6.24 the new upper allowance before
restoring the endpoints is at least the conditional upper observation
U: the constant and empty tails alone imply
αU−βL+max(0,1−α+β) ≥ U for 0 ≤ L ≤ U ≤ 1. Each selector has two
distinct required open endpoints. Both s² and s²(1−s) increase
here. This also explains why the endpoint-ball residual bound is
nondecreasing: after fixing the two opens and any required closure,
the two ball events and the fractional cutoff in the total number
of opens are increasing functions of the other bits. The producer
checks that both residual cutoffs retain the entire budget at R.
The second checker exhibits a two-edge path from each endpoint in
disjoint balls, avoiding the prescribed closure. The sum of the
resulting capacities with factors R⁶ or R⁶(1−R) already pays for D.

**Charges.** For each cell [l,h] start at the tube masses of the
left endpoint before applying the closure factor. Keep first masses
and reduce each second mass by the constraints of Section 6.5.
Check every homogeneous parent inequality throughout [l,h] by
its endpoints. Scale this direction by the rational number recorded
in the row, and check the budget above directly. When evaluating
the resulting linear functional we may drop the nonnegative height
surcharge, final clipping and all ordinary dual corrections: their
contributions are nonnegative. Group the signed fan terms at their
generating contact and use the upper J and the nonnegative
decomposition from Section 6.5.

For a shared first contact put r₁,r₂ and R₁,R₂ equal to its one-
and two-step resources at l,Q₀,v. Let U be the minimum of r₁+r₂
and the two orders (1−h²)rᵢ+rⱼ+l²Rᵢ. Let U′ use only the latter
two orders and replace l² by l²(1−h). For the second-successor rule
write θ for the path probability at h and B = h+(1−h)θ. In its
absence set θ=B=0. Section 6.23 charges at least

    (1−h)[1−B h²+(1−h)B(l²−h⁵) min(1,r₁+r₂)]

on the first mass. Indeed the exact charge decreases in readiness;
first raise readiness to B, then bound the two terms separately.
On the shared mass the lower charge is 1−hθ times the smaller of

    (1−h³[h+(1−l)h²]) min(l(1−h²), l(1−h)(U+l r₂)),
    l(1−h)[(1−h³)(U′+l r₂)+(1−h)(l³−h⁵)r₂].

Both are in units of the generating centre. All coefficients on
successor weights after these replacements are nonnegative. For a
proposed weight vector V take the row minimizing Vᵢ/vᵢ. Each ratio
of an arrival weight to the row weight is at least the corresponding
comparison ratio. At Q ≥ Q₀ each lower charge generated at height y
retains at least (Q/Q₀)^(y−4) of its value, since successors move
at most two steps. The resulting sum of exponentials in log(Q/Q₀)
is convex. Its value and derivative at zero satisfy the strict
inequalities in the table in all four rows. Thus the test cannot
contract at or above Q₀. Use the macroscopic rate 3 log Q₀ in
converting to the endpoint.

**Finite verification (Level A, conditional on the specified records).**
RMQ #3059 proposed the vectors (one CPU, 181 MB, 24 s requested;
7 s, 128 MB peak). #3061 verified the rational inequalities (one CPU,
185 MB, 15 s requested; 5 s, 127 MB peak). The independent checker
reconstructs both incidences and absolute charges directly from
coordinates, avoiding the generator's row and LP code. It bounds
3 log Q₀ by the first twelve odd powers of (Q₀−1)/(Q₀+1) with the
remaining terms bounded by a geometric series. #3063 reproduced the
same file with `--check` (one CPU, 185 MB and 10 s requested; 6 s,
128 MB measured). The output
`triangular_obstruction_t402_t404_jumps.json` has SHA-256
`b2b3b08a6360b9e6cc47e2e455da9d2c21afd49d7e259aab7a188bf1b1fa3c15`.

```powershell
$r = "results/followup_a100"
$out = "$r/bk_v2/cover/triangular_obstruction_t402_t404_jumps.json"
python analysis/site_triangle_obstruction.py "$r/8293/out/T402_s9.json" `
  "$r/8281/out/T402_l9.json" "$r/8345/out/T404_s9.json" "$r/8343/out/T404_l9.json" --check $out
python analysis/site_triangle_obstruction_check.py $out
```

### 6.26. Redistributing the endpoint payments on a honeycomb edge

Use the endpoint rule of Section 6.18, with the following change on
some disjoint edges of the deterministic rim. At a profiled centre
of kind d = 1 the right contact is one step away. Select the edge if
both ends are profiled. Verify that they are each other's right
contacts, of entrance types 1 and 2 (zero based), and that the two
lists of the four sites on the rest of the outer hexagon are reverses.
In Section 6.17 notation the list is l,a,c,b. From the other end
it is b,c,a,l. Thus each end sees the same four independent bits
among the seven bits already fixed in its outer comparison.

Change the payments only when both ends are reached contacts in the
same open component via their common edge. At one such end the two
central bits, for itself and its right contact, are then both one.
List the hit pattern of the open component in six consecutive
positions as A,B,1,1,C,D, with the type-1 end first. An absent
position has bit zero. The two old payment words, read in the local
orientations, are

    (A,B,1,1,C)  and  (D,C,1,1,B).

Let f be the old payment in units of 1/180. For each of the 16
assignments to l,a,c,b at the type-1 end, take two arrays U,V of
eight nonnegative integers from the certificate. Require

    U[A+2B+4C] + V[D+2C+4B] ≥ f(A,B,1,1,C) + f(D,C,1,1,B)

for all 16 choices of A,B,C,D. Use U at type 1 and V at type 2.
Both ends have the required continuation whenever this component
contains a successful last contact, by Section 6.18. Summing the
inequality over disjoint edges preserves the pointwise cover, including
the separate argument for cycles. Individual charges can exceed the
old reciprocal-count payment. Only the unmodified corners still need
that bound.

For Harris averaging, fix the first field and the seven explicitly
integrated bits. In particular the choice between the old and new
prices is fixed, since the right contact is the first site on its
arm. Neither the four-bit index nor the partner's reach can change.
Require each array to be nonincreasing when a farther hit becomes
visible at either end of the local word. In particular B may be
newly visible only when A was invisible. This proves the needed
monotonicity in the remaining exterior variables. No monotonicity
in the four index bits is used. All nine resources, signed marginal
corrections and both exponential comparisons stay as in Section 6.17.

The generator checks single-bit extensions and integrates open run
lengths. The independent checker shortens each six-site word in both
directions and enumerates all 2¹¹ exterior assignments. It also
reconstructs both descriptions of the bypass from lattice neighbours.
With `--rim-pairs` the certificate records `open-rim-pairs-v1`,
the 256 integers and separate price tables for paired and unpaired
profiles. Sections 6.18 and 6.26 use the same unpruned finite sweeps.
The (14,−11,24) mask has 30, 30, 32, 32 matched edges by entrance;
the H599 mask has 28 in each row.

### 6.27. Joint reach at the next triangular contact

For a pair of arcs z → w → r keep the notation of Section 6.23.
Let M, X, Y be the first-field reach probabilities of u, x, y.
Write E for the second-selector probability at w (u reached, x closed),
and F for that at r (x reached, y closed). Let J be the probability
of u and y both reached with x closed, and let θ be the certified
alternate-path probability. There are three useful inequalities:

    E ≤ (1−s)M,    J ≥ θE,
    J ≥ J₀ := E + Y − X + F − (1−s)(M + Y − sX).

The first two follow by Harris, the second after fixing x closed.
The third requires the complete four-neighbour fan of Section 3.14
at x, with θ=s³. The first selector at z can be used for M even
when several boundary contacts have the same parent.

Use the charge at z as unit. Let C be the saving for w closed at
readiness one, including the factor 1−s, and let f be the minimum
failed-detour fee on E before the factor 1−sθ. Both are nonnegative.
When u is reached, an open x is reached, so the mass on which r has
a reached parent is exactly M−E+J. The closed-w part of the cost is
at most `(1−s)M−C(M−E+J)`. With w open and x closed, the extra
option through r cuts the cost to at most `f(E−sJ)`. These use
disjoint states of the second-field bit w. Compared with Section 6.23
the gain is at least

    (1−θ) C [(1−s)M−E] + (C+s f) [J−θE].

The same first-field event may appear in both terms: the factors C
and s f pay for different second-field cases. The separate estimate
for a path starting at the second selector of w is unchanged.

For `--reached-t` (`triangular-reached-parents-v4`) choose two amounts

    0 ≤ α ≤ (1−θ)C,       0 ≤ β ≤ C+s f.

Set β=0 without the checked fan. Subtract α times the first bracket
and β times `J₀−θE`. The latter remains safe if J₀−θE is negative,
since J−θE ≥ 0. In order M,E,X,Y,F the subtracted coefficients are

    ((1−s)(α−β), (1−θ)β−α, −(1−s+s²)β, sβ, β).

The two recorded integer amounts have denominator the entrance
multiplier of z. The checker recomputes the limits from the final
weights. It starts from the clipped original charges, subtracts the
signed corrections, clips again, and retains the low-height surcharge.
The preliminary clipping can only increase the sum. The producer
builds the shifts from incidence lists. The second checker uses the
five coefficients above. A finite control enumerates the 16 source
sets, eight chord choices and 32 occupations of the fan at s=2/5;
it checks all four extreme pairs of amounts against the actual J
and rejects excessive amounts and an unsupported β.

### 6.28. Precision limit with both new triangular corrections

Use the same directions, tilted vectors and residual budgets as in
Section 6.25. We now allow both optional amounts of Section 6.27.
On a shadow direction evaluate M,E,X,Y,F as the corresponding entries
of that vector. At every eligible pair the check gives E ≤ (1−h)M
and M+Y ≥ hX, where `[l,h]` is the occupation interval. Hence

    J⁺ = max(h³E, E+Y−X+F−(1−h)(M+Y−hX))

dominates both θE and J₀ throughout the interval. Check `J⁺ ≤ E`
directly. The reduction is largest when α takes its full value and
β takes its full value if J₀ ≥ θE, zero otherwise. The resulting
cost on this direction is bounded below by using

    B = (M−E+J⁺)/M,          θ′ = J⁺/E

in the two lower estimates of Section 6.25: B replaces the readiness
in the first term and `1−hθ′` multiplies the fee in the second.
Both replacements are in `[0,1]`. This preserves the nonnegative
resource coefficients and the argument for every larger tilt and
every positive weight vector. Preliminary clipping in Section 6.27
can only increase the test.

| T occupation interval | Q₀ | Minimum row ratio > | Minimum log slope > | Test upper endpoint must exceed |
|---|---|---|---|---|
| [201/500,101/250] | 543/500 | 1.000406787 | 8.719996628 | 4.040344218247 |
| [101/250,409/1000] | 541/500 | 1.000823297 | 8.071801722 | 4.229518344209 |

Thus even the strengthened test cannot reduce the reported width to
0.1 with lower endpoint 3.665627303583. This is a Level A obstruction
to the specified one-step comparison on T402/T404. It supplies no
lower bound on a*. It does not cover additional priced sums, the
long T405 mask, other geometries or different continuation rules.
RMQ #3072 (one CPU, 175 MB, 11 s requested; 5 s, 128 MB measured)
produced `triangular_obstruction_t402_t404_reached.json`, SHA-256
`547e24d6e48af256e96faed6fd2264e5c2de987d4afd68895650f1b7dc27b0f9`.
Use the commands in Section 6.25 with this filename and add
`--reached-t` to the producer. The independent checker reads the rule
from the record and passed for both versions.
RMQ #3076 reproduced the file with `--check` (one CPU, 180 MB,
11 s requested; 5 s, 127 MB measured).

### 6.29. A second budget on the same triangular selectors

The raw T404 row and the directly priced sweep constrain the same
selector probabilities at `p=101/250`. Write `bᵢ` for the raw charge
and `cᵢ` for the direct charge after clipping. Match the site, parent,
optional closed vertex and entrance type in their original order. In
particular `bᵢ>0` and `cᵢ≥0`. To use the extra measurement for a plane
bound, both deterministic sweeps must agree on the plan and charges,
and the integer upper bound must be at most the primary upper bound.
The contraction flag of either original test is immaterial here.

Let `U,V` be the primary upper bounds on the two sums and `aᵢ` the
known tube masses, including `1−p` for a required closure. Write
`mᵢ(p)=aᵢ+rᵢ`, with `rᵢ≥0`. For a rational `0<λ<1` use

    bᵢ(λ) = (1−λ)bᵢ + λcᵢ,
    ∑ bᵢ(λ)rᵢ ≤ D(λ) = (1−λ)U + λV − ∑ bᵢ(λ)aᵢ.

The selector difference outside the induced tube remains supported
on the endpoint events of Section 6.12. Rebuild their cardinality
layers with `bᵢ(λ)` and transport `D(λ)` by the same likelihood-ratio
cutoff. Keep Section 6.24's tube estimates in raw units. If the final
nonnegative coefficients in those units are `dᵢ`, the cost of the
transported residual is bounded by its new budget times
`maxᵢ dᵢ bᵢ/bᵢ(λ)`. The ratio is finite even if `cᵢ=0`. The producer
and separate arithmetic check reconstruct this calculation from the
three digests in `triangular-priced-remainder-v1`. The audit also
requires two distinct completed job records for the charged sweeps.

**Scope of the obstruction.** The direction of Section 6.28 works for
all these mixtures at once. At the high source let `mᵢ` now denote the
chosen shadow vector. The two spending checks are

    ∑ bᵢ (mᵢ−aᵢ)₊ ≤ U−∑ bᵢaᵢ,
    ∑ cᵢ (mᵢ−aᵢ)₊ ≤ V₀−∑ cᵢaᵢ,

where `V₀` is the directed integer upper bound from GPUQ #8380. Every
admissible primary has `V≥V₀`. For the second inequality the producer
uses `mᵢ≤scale·aᵢ`; the independent program additionally sums the
positive parts. The ratios `V₀/∑ cᵢaᵢ` are approximately 1.21968448,
1.22303709, 1.24189882 and 1.25245350, exceeding the four scales
1.21508, 1.21858, 1.23664 and 1.24678. For each price system the
endpoint layers have enough capacity for the displayed residual: use
two disjoint two-edge paths at the endpoints, avoiding the prescribed
closure, of joint mass at least `p⁶` times its closure factor. Both
spending and capacity pass to the convex combination by linearity.
For a larger primary budget the cutoff is monotone, so the floor
`V₀` suffices throughout. The lower estimates on the transported
budget and known terms from Section 6.25 now apply to the same
direction. The row ratios and log slopes of Section 6.28 are unchanged.

Thus with lower endpoint 3.665627303583 this family of one-step tests
on `[0.402,0.409]` still has width greater than 0.374716914664. This
Level A limitation concerns the specified T402/T404 rules. It leaves
open other masks, further comparisons and the actual value of a*.
It requires no completed primary #8381. Using the mixed budget for a
new Level C bound does require that primary.

RMQ #3080 and #3081 produced and replayed
`triangular_obstruction_t402_t404_mixed.json`, SHA-256
`0021e11f7b80dcbeadba8e7180d07a669fe4ba6d9046f3101c8596c1659a2d9b`
(one CPU each, 170/163 MB and 14/12 s requested; 8 s, 128 MB each).
The separate checker passed. Reproduce from the repository root:

```powershell
$r = "results/followup_a100"
$d = "$r/bk_v2/cover"
$f = "$d/triangular_obstruction_t402_t404_mixed.json"
python analysis/site_triangle_obstruction.py `
  "$r/8293/out/T402_s9.json" "$r/8281/out/T402_l9.json" `
  "$r/8345/out/T404_s9.json" "$r/8343/out/T404_l9.json" `
  --reached-t --priced "$d/plan_T404r9_4313.json" "$r/8380/out/priced_T404r9_4313_integer.json" `
  --check $f
python analysis/site_triangle_obstruction_check.py $f
```

### 6.30. Averaging the honeycomb prices over five more sites

Use the numbering in Section 6.14. The rule `inner-five-site-path-v1`
adds an induced path a–m–b–n–c to the inner patch. Its only edges
to the old patch join a,b,c, in that order, to the following slots:

| Kind | Old sites | Three slots | Possible ports to the rest of the mask |
|---|---:|---|---|
| 3 | 11 | 10,6,8 | 0,1,9,a,m,n,c |
| 4 | 16 | 10,12,14 | 0,8,9,15,a,m,n,c |

At each placement check the old patch, these extra incidences, the
absence of the root, and the bound of one outward edge per listed port
and none at other sites. A missing outward edge is allowed: assigning
that port a singleton block suffices. The checks cover 256 and 84
placements on H598 and 232 and 76 on H599, summed over the four
entrances. The two independent fields are those of Section 6.17.

Fix the first field off the **enlarged** patch. Represent its components
by a partition of the remaining ports with a distinguished root block.
Keep every partition, including ones unrealizable in the plane. For an
assignment ω to the five added vertices, eliminate its open runs and
the fixed components to obtain the old partition i(ω). An empty root
block gives zero throughout. Conditional on this assignment, the old
sites are independent Bernoulli(s) variables. In particular the old
conditional inequality against each of the 146 exterior laws applies
with its own nine nonnegative prices, including the pair payments of
Section 6.26. The path is in the first field; it imposes no conditioning
on the second field.

Let Mᵢ be the old vector of five reach probabilities, with central
entry Mᵢ,₂ (indices start at zero), and let Cᵢ be the nine prices.
Write wᵢ for the sum of s^|ω| (1−s)^(5−|ω|) over assignments giving i.
For a vector V of nine continuation bounds the signed envelope L
must satisfy, for every enlarged wiring,

    L · Σᵢ wᵢ Mᵢ  ≥  V · Σᵢ wᵢ Mᵢ,₂ Cᵢ.

The central reach factor is essential. This follows by conditioning
first on ω, applying the old inequality, and then averaging. Only
after this averaging is the signed envelope used. The coefficients
L are fixed for a given entrance and contact, so taking expectation
over the rest of the mask gives a bound in ordinary marginal reach
probabilities. Both sums of Section 6.17 and final clipping are
unchanged. Every old feasible envelope remains feasible by summation.

`analysis/site_inner_strip.py` uses bit sets to recover the old
histograms, merges sets of open vertices, and accumulates the two
vectors with integer weights. `analysis/site_outer_crosscheck.py`
eliminates the third and second paths successively by contracting
open runs. At s = 1862/3125 the two enumerations agree on all 2,668
and 14,934 distinct mixture rows. The unit test uses unequal prices,
compares the scaled inequalities by cross multiplication, and checks
that reducing the repaired intercept by one grid unit fails. It also
tests invalid roots. RMQ #3083 compared unnormalised numerators and
failed because the checker had cancelled a factor of seven. After
correcting the test #3084 passed both controls (one CPU, 717 MB,
70 s requested; 34 s and 2.0 GB peak). The geometric and arithmetic
checks are Level A. A plane bound additionally requires the validated
inputs, the two strict H comparisons and the complementary T test.

### 6.31. Transferring the prices after the height correction

**Triangular rows.** Fix the occupation, full mask, entrance order and
selector priority of a directly priced sweep. Require both contractions
of Section 6.4 before using the old tilt A as the initial exponential
bound in Section 6.20. The positive entrance weights in the new
comparison may change. Write Q > A for its primitive tilt. In a given
row let m be the vector of full selector probabilities, including each
prescribed closure. All of the following coefficients are expressed per
unit probability, in the same normalization within the row.

Let B denote the original signed finite-length price at Q and let C
include the changes for unrestricted paths and the two signed corrections
of Section 6.27. Use

    d = max(0, max(0,B) + C − B) = max(0,C,C−B)

coordinatewise. This dominates C even when a correction is signed. Add
the full low-height surcharge P of Section 6.20 at the original selector.
For each inequality v · m ≥ 0 of Section 3.11 choose a new nonnegative
multiplier λᵥ. Then

    m · (d + P) ≤ m · max(0, d + P + Σᵥ λᵥ v).

This second application uses the same *full* reach probabilities. It
does not act on probabilities conditioned on a failed detour. It can
move a charge from an originally free selector to a paid neighbour,
including when the charge arose from P. The final vector must vanish
at every old zero and satisfy the coefficient comparison of Section 6.4.
There is no exception for negative heights or small positive coefficients.

`analysis/site_triangle_transfer.py` proposes integer multipliers by a
linear program with two inequalities for C and C−B and a nonnegative
epigraph variable. `reconstruct` verifies the switch caps, the two
clippings, the surcharge and each later relation with rational arithmetic.
`replay` rebuilds the old prices from the graph, follows the exterior
paths, subtracts the new savings, and checks the later multipliers by
graph distance and the identities of the adjacent parents. It requires
equality of every final price. The solver is absent from both checks.

**A uniform H bound.** For the finite-length H rules of Sections 6.4
and 6.16 let A be the original tilt, V the original weights and b ≥ 1.
Every resource used in the comparison starts at a height h at most
M = top + 3: an exit is at most one level above the mask and there are
at most two more steps. With a target at height y, the induction bound
at tilt bA gives

    C Vⱼ (bA)^(h−y) ≤ C b^(M−y) Vⱼ A^(h−y).

Use the common constant on the right in *all* of the original resource
bounds before applying any signed comparison. Thus the old normalized
row bound Uᵢ becomes at most bᴹ Uᵢ in the new induction. Enlarge C once
for the bounded set of near targets. Strict contraction of all four
rows proves the new tilt. This rule preserves all zero prices. It
uses only the finite-length rules with at most two additional steps;
the nine-resource exterior calculation has its own height analysis.

`analysis/site_price_transfer.py` implements these options as `offer
--late-t` and `offer --height-h`. A proposal from one report has no
plane verdict. `combine` checks both original pairs, uses the larger
binary64 upper bounds and requires strict improvement of the smaller
of the H factor and the cube of the T factor. A transfer is checked
again by `join` and `check`. The independent job coverage check still
requires four distinct successful sweep jobs.

### 6.32. Reusing a priced H row with two exponential weights

Fix a mask, an occupation s and one entrance. Let Pᵢ be the
probability of reaching parent i in this mask. Suppose the original
paired sweeps, with identical signed corrections followed by clipping,
prove ∑ cᵢPᵢ ≤ U < 1. The original contraction for all four entrances
supplies the initial bound at A in Section 6.17. Use a new Q > A,
the same s, and the two sums in that section. Reconstruct each
nonnegative coefficient dᵢ including its entrance normalization;
in the second sum include the height factor (Q/A)². The following
test is applied separately to each sum and each entrance.

First require dᵢ = 0 wherever cᵢ = 0. Take λ = max_{cᵢ>0} dᵢ/cᵢ.
For any simultaneous lower bounds 0 ≤ mᵢ ≤ Pᵢ,

    ∑ dᵢPᵢ ≤ ∑ dᵢmᵢ + λ (U − ∑ cᵢmᵢ)
             = λU − ∑ (λcᵢ − dᵢ)mᵢ.

Indeed the unknown differences are nonnegative and each credit on
the second line is nonnegative. No disjointness of parent events is
needed. Check that U − ∑ cᵢmᵢ ≥ 0. All eight resulting bounds must be
strictly below one for the conclusion at Q. Taking all mᵢ = 0 recovers
the plain coefficient test.

For `--lower-h`, match the entrance and the parent in the original
coordinates. A tube at p ≥ s must be contained in the new mask, with
the same root and with all its edges present. If a is its checked
lower probability and the tube has n vertices, one may use
mᵢ = a(s/p)ⁿ. Couple the fields by retaining each open site with
probability s/p. It suffices that all n independent retention bits
are one. Use the largest such lower bound for a common parent and
zero for an unmatched parent. This includes the equal-occupation case.

`analysis/site_outer_transfer.py` regenerates both coefficient arrays,
including all exterior and interior tests; `analysis/site_outer_remainder.py`
checks containment twice and evaluates both forms of the inequality.
The floating search can suppress a tiny positive original coefficient
to stabilize the proposal. Both rational tests use the actual cᵢ and
require exact coverage of every zero. The planning budgets in `--budget`
are discarded. Only the larger of the two checked sweep bounds is
eligible as U, with the integer bound required to be no larger.

### 6.33. Successive triangular comparisons at fixed occupation

Start with the checked finite-length inequality at the target
occupation s. Passage to the limit gives fᵢ(v) ≤ C₀ A₀⁻ʸ for each
entrance. Suppose this holds at Aⱼ. The argument of Section 6.20
with A = Aⱼ and Q = Aⱼ₊₁ > Aⱼ gives a uniform bound at Aⱼ₊₁
whenever all four new rows contract. This is again an estimate of
the same unrestricted fᵢ(v), so it is an admissible initial estimate
for the next step. Positive entrance weights can be absorbed into the
constant because the set of entrances is finite. The number of
steps is finite; no uniformity in the step count is required.

At each step use the original selector inequalities at s, including
the same tube and residual budgets. Recompute the signed corrections,
clipping, and surcharge max(0, Q⁴ Aⱼ^(h−4) − Qʰ) at the current
anchor for each height h. The previous step only supplies a decay
bound. There is no multiplication of contraction factors or repeated
subtraction from a residual. The final primitive Q proves the
macroscopic lower rate 3 log Q.

`--via-t` specifies increasing macroscopic search targets. The saved
`intermediate_witnesses` contain the actual primitive factors.
`site_triangle_ring.strengthen` and `site_triangle_check.check_step`
check the exact link to the previous factor and each strict contraction.
For the final comparison the cube of the last T factor must strictly
exceed the H factor. Pilot calculations with a fictitious initial
factor cannot be used here.

### 6.34. Limitation of the last T comparison over the full range

Consider the Section 6 lower-rate comparison for a proposed **upper**
endpoint of a*. Write s for the T occupation at the last row test,
v for the occupation after any downward transfers, and u for the H
occupation in the final pair, so u+v ≥ 1. Allow any valid H lower
bound. For T use the same mask, tubes, arcs and price data as in
Sections 6.25, 6.28 and 6.29, with `triangular-reached-parents-v4`
at the last step. Thus s starts at 201/500 or above. Below 101/250
use the two original endpoints or the same-mask Young comparison;
on the upper side use the unchanged T404 rows, the single-tube
transfer, or the increasing-tail test with the allowed T404 budgets.
The additional price constraint applies to the latter test. This
statement does not allow a fresh row test below 201/500, different
selector data or extra constraints on the residuals.

**Result.** For v=s the proposed endpoint exceeds 201/50. Allowing
any finite succession of Section 6.1 powers and monotonicity after
the last comparison, it exceeds 4. In particular, searching the step
count, weights, corrections, occupation or mixing fraction within
this class cannot reach width 0.1 from 3.665627303583. No inequality
of the form a* > 4 follows.

**Why the last step suffices.** Section 6.33 uses the same tube bounds
and residuals at each step. In `site_triangle_check.check_step` the
previous bound A enters the final row only through terms

    max(0, Q⁴ A^(y−4) − Qʸ) Vⱼ/Vᵢ.

They are nonnegative and were already dropped in Section 6.25. Thus
the argument works for any admissible anchor, including one reached
by an arbitrarily long finite chain. On the high side the two
inequalities in Section 6.29 hold for **one and the same** vector m.
For clarity, at the source write a for the tube vector and set
zᵢ=(mᵢ−aᵢ)₊. For each of the two price vectors w check w·z ≤ D_w.
After transport let the separate budgets be D′_w and the known upper
allowances be a′. If D′_w ≥ gD_w and a′ ≥ ga, the single vector gz
satisfies both residual constraints. For any nonnegative final price c,

    c·a′ + sup{c·x : x≥0, w·x≤D′_w for both w} ≥ g c·m.

This covers the exact maximum with the two constraints, any valid
upper estimate of that maximum, and every nonnegative mixture of the
two constraints. Zero prices cause no division here. The statement
does not apply if individual residuals are further constrained, for
example by prescribing common layer allocations across selectors.

For T404 put p=101/250. One can take g=1 for the first two cells below
(the first uses the low-side argument of Section 6.25). In the last
cell `[l,h]` take g=l/p. The tube multiplier at s≥l is at least
`(s/p)²(1−s)/(1−p) ≥ s/p`, since s(1−s) increases up to 1/2. There
are two distinct forced open endpoints and at most one closure. The
same argument applies to the endpoint-ball residual: fix both opens
and the closure, then the fractional upper cutoff and the two reach
conditions are increasing in the remaining bits. In the simpler
root-only binomial cutoff, the forced root alone supplies s/p.
The source capacities were checked before transporting. Homogeneity
preserves all the selector inequalities on multiplying m by g.

**Exact row checks.** Use the first and second vectors of Section
6.25 on the low and high sides respectively. Rebuild the direction at
each cell's upper end, checking both residuals on each high cell.
The high-side scales are 30377/25000, 60929/50000, 7729/6250 and
62339/50000. At Q ≥ Q₀, Section 6.28 gives a lower sum of exponentials
in log(Q/Q₀) in at least one row, for every choice of positive weights.
The following numbers are rounded down from the minima over all four
rows of its value and derivative at zero. Convexity excludes contraction.

| Source s | Q₀ | g | Value > | Derivative > | Power cap |
|---|---|---|---:|---:|---|
| [201/500,101/250] | 543/500 | 1 | 1.000406787 | 8.719996628 | 101/100 |
| [101/250,103/250] | 271/250 | 1 | 1.017979423 | 8.599593482 | 129/125 |
| [103/250,21/50] | 10821/10000 | 103/101 | 1.001261611 | 8.114321847 | 211/200 |

**The two exterior ranges.** Set v₀=801/2000. If v≤v₀ then
u≥1199/2000. At that H occupation Section 5.2 with H15, p=603/1000,
r=151/250, 30 sites and exponent 7/2 gives a plane upper rate
strictly below 50/201. The verifier squares the survival inequality
to avoid any root operation. Monotonicity bounds every H lower
rate at u by this same number.

For v≥v₀ and source s in a table cell ending at h, the product of
the downward exponents is at most log(v)/log(s) ≤ log(v₀)/log(h).
For each displayed cap e=m/n check hᵐ ≤ v₀ⁿ. Directly
3 log Q₀ < 50/201, and 3e log Q₀ < 1/4 after the power transfer.
Finally for s≥21/50 obtain an upper bound U on τ_T(21/50) by the
T11 secant from p=52/125, r=83/200, exponent 4. Use **33** sites per
macroscopic period and the cubes of both primitive spectral factors.
Section 6.1 with exponent log(21/50)/log(s) gives

    τ_T(s) / (−log s) ≤ U / (−log(21/50)).

Thus even the transferred lower rate is at most (211/200)U.
The strict checks are U < 50/201 and (211/200)U < 1/4. In these
comparisons `exp_lower(x)` uses terms 0 through 8 of the positive
Taylor series. Section 6 takes the smaller of the two achievable
lower rates. This proves both endpoint restrictions.

**Evidence and reproduction.** The obstruction is a Level A calculation
on the specified records, combined with the one-sided plane comparisons
in the two exterior ranges. `physical_bound` is false. The independent
arithmetic check reconstructs the prices from incidences and binds
the 14 inputs to `jobs_20261220_through_8526_75_rmq3103.json`. It
checks the reports #8451/#8447 (572 inequalities each), #8403 (2,272),
and the H15/T11 integer checks #8353/#8317 with common table and
geometry digests at both occupations. #8380 supplies the floor for
the second budget. This uses saved independent transfer reports.

| RMQ | Scope | Requested, one CPU | Elapsed / peak |
|---|---|---|---|
| #3211 | Two cells through 52/125 | 175 MiB, 12 s | 21 s / 129 MiB |
| #3212 | Two-cell check with H15 and T11 | 980 MiB, 55 s | 48 s / 743 MiB |
| #3214 | Three cells through 21/50 | 162 MiB, 36 s | 24 s / 129 MiB |
| #3215 | Three-cell check and both secants | 910 MiB, 75 s | 51 s / 643 MiB |

The earlier #3211/#3212 split at 201/500 and 52/125 used Q₀=543/500
on both cells, v₀=201/500, H exponent 5, T11 directly at 52/125 and
power cap 26/25. It gave 3.93 directly and 3.8849 after transfer.
All files below are in `results/followup_a100/bk_v2/cover/`:

* `triangular_obstruction_t402_t416_mixed.json`:
  `7befd4930bac734b5d71be0eb173b6aeddc50ded435f9336ae6b048721c149d2`.
* `triangular_obstruction_v4_range.json`:
  `fe299023e31378570b5783ba2dcc3181454c1eea6d84dadc4394e7c1fbb370bc`.
* `triangular_obstruction_t402_t420_mixed.json`:
  `1e0ed5f3fedc650f58f2a474041c9cf559ca1053e4a61c7f7ec977d41aa203de`.
* `triangular_obstruction_v4_power.json`:
  `f5c70795a346895e847f5064f2343e0db1bea04687e86fb438298a9277888078`.

```powershell
$r = "results/followup_a100"
$d = "$r/bk_v2/cover"
$f = "$d/triangular_obstruction_t402_t420_mixed.json"
python analysis/site_triangle_obstruction.py `
  "$r/8293/out/T402_s9.json" "$r/8281/out/T402_l9.json" `
  "$r/8345/out/T404_s9.json" "$r/8343/out/T404_l9.json" `
  --reached-t --priced "$d/plan_T404r9_4313.json" "$r/8380/out/priced_T404r9_4313_integer.json" `
  --through-420 --check $f
python analysis/site_triangle_range.py $f "$d/jobs_20261220_through_8526_75_rmq3103.json" `
  --check "$d/triangular_obstruction_v4_power.json"
```

For the earlier check substitute `--through-416`, `t416` and `v4_range`.
Use ordinary Python with assertions enabled.

### 6.35. The remaining gain from H15 and T11

Write U_H(s) and U_T(s) for the two exact quotient decay rates, per
macroscopic B. The occupation on T is its own argument. Define

    a_Q = 1 / min_{0<s<1} max(U_H(s), U_T(1−s)).

These rates are positive at occupations strictly below one (a fixed
number of consecutive closed layers kills every connection). They are
continuous by the finite transfer and strictly decreasing by Section 6.1
applied to wired survival. Their endpoint limits are infinity and zero,
by path counting at small occupation and a fixed advancing route at
large occupation. Thus the minimum is the finite crossing. Section 2.1
gives a_Q ≤ a* by the same minimax formula in the plane. Allowing two
occupations with sum ≤ 1 cannot increase the optimum, by monotonicity.

For H15/T11 the following comparison is strict:

    3.665644514600 < a_Q < 3.668853.

Only the left inequality supplies a plane endpoint. Both bounds use
five stored vectors on the two unpruned tables, from #8276/#8353 and
#8266/#8317. Use α and β for lower and upper survival factors **per B**,
cubing the primitive T endpoints. For the left inequality take
`s=591282683/1000000000`. Use Section 5.2 with the following inputs;
the common denominator of the four exponents below is 2⁴².

| Branch | Lower source | Upper source | Sites per B | Exponent numerator |
|---|---|---|---:|---:|
| H | 2957/5000 | 1183/2000 | 30 | 5159232159538 |
| T | 409/1000 | 83/200 | 33 | 207688388613 |

For both extreme site counts on each branch the logarithm of the
resulting survival lower factor exceeds −1/3.665644514600. This proves
the lower endpoint without interpolation of a finite-width root.

For the other direction split at `s₀=59124523/100000000`. For s ≤ s₀,
`(2957/5000)^b > s₀` with numerator 4400238031797 for b. By the
power inequality, U_H(s) ≥ −b log β_H(2957/5000) > 1/3.668853.
For s ≥ s₀, take `u=1−s₀`, `v=2043/5000`, `w=409/1000` and exponent
θ with numerator 1701871650261. For a site of either state let
`l_x` denote its probability under occupation x. Put

    D = max over the two states of l_u / (l_v^(1−θ) l_w^θ).

For survival across n macroscopic periods, bound each configuration
by D^(33n) times the geometric interpolation of its two probabilities.
Summation and Hölder give an upper survival factor at u of
`D^33 β_T(v)^(1−θ) β_T(w)^θ`. Its negative log exceeds 1/3.668853.
This proves the uniform upper restriction, including between probes.

`analysis/site_quotient_window.py` verifies the full file digests against
the pinned job index, zero exit codes, geometry, common table, two integer
slacks and the conversion per B. Each of the eight final comparisons is
checked by a rational odd logarithm series with a tail bound and again
by 128-bit fixed-point lower roots and Taylor bounds on the exponential.
These are two arithmetic evaluations of the same formula. The independent
transfer computations are the integer replays. The improvement of the
plane lower endpoint is 0.000017211017. A further gain of 0.003208485400
is already excluded for this pair of quotients.

### 6.36. A sufficient radius for grouped exits

Here and in Section 6.37 we use only the following enclosures from the
isolated #3124/#3129 certificate:

    0.585 < p* < 0.602,     3.6 < a* < A = 4.512.

Let h be macroscopic height. For a displacement in the same orbit write
`K(x,h)=max(|x|,|h|,|x+h|)` in the A,B basis. For H use integer cell
coordinates. For T, a primitive cell `(i,j)` has `(x,h)=(i+j/3,j/3)`.
For either graph, same-orbit endpoints at displacement z satisfy

    P_s(o ↔ o+z) / s ≤ exp(−ξ_s(z)) ≤ exp(−τ(s) K(z)).         (6.36a)

Indeed the left side is supermultiplicative under concatenation:
condition the common endpoint open and use FKG in the remaining product
measure. Repeating the displacement proves the first inequality. Rotation
symmetry, reversal and the definition of the height rate give the three
absolute linear forms of K. On H, rotations through 120 degrees about
a vertex and reversal suffice. We use a zero rate when there is no
exponential decay.

**Two domains.** On H take every site in the root orbit with K < R
and all its neighbours. All exterior neighbours have the root orbit
and K = R, since the two-step moves are the six K units. There are at
most `6R²+2` sites inside: bound the two orbits by the integer K balls
of radii R−1 and R. Test both root orbits and take the larger row.
On T take K < R. An edge changes 3K by at most two. The two possible
exterior shells have 3K = 3R, 3R+1. At 3K = j the lattice in the
scaled coordinates `(u,v)` obeys `u ≡ v mod 3`. On each half-open side
of the hexagon count one residue class: for j = 3k−1, 3k, 3k+1 the
shell has 6k points (j > 0). There are `9R²−3R+1` inside and at most
12R outside. These counts include the root in the interior.

Group the exits by exterior vertex z. Charge the probability of reaching
**any** neighbour of z inside the domain, with the root random. Multiply
by exp(λh(z)). Denote the resulting row maximum by S(s,λ). Multiplication
of the individual probability by s would give the connection to z with
that one additional site available. Thus (6.36a) bounds the probability
used in S by exp(−τ K(z)). This cancellation uses the conditional
normalization of (6.36a); the BK row itself charges no extra occupation.
By Section 3, S < 1 implies τ > λ, since strictness persists on slightly
increasing λ. This also rules out supercritical occupations: rotating
the estimate gives radial exponential decay.

**Balancing.** Take R = 1700, `δ=3/625`, `λ=3 log q`,
`107/100 ≤ q ≤ 11/10`. All weights are rational at rational q.
Here 1/5 < λ < 3/10. If τ ≥ λ+δ, then

    S ≤ exp(−δ R) (2(R+1) + 1 + 4·15) < 99/100.              (6.36b)

On each shell there are at most R+1 points on top and as many on
the bottom. The bottom weights relative to the top sum to at most
`2(R+1) exp(−2R/5) < 1`. At each intermediate primitive height
there are at most two points per shell. Their geometric tail costs
at most `1/(exp(λ/3)−1) < 15` per series. H needs only one shell.
The comparison uses 3463 < (99/100) exp(8.16), with the exponential
bounded from below by its Taylor sum through degree 24.

At each q balance `S_H(p,λ)=S_T(1−p,λ)` on `[1/4,3/4]`.
Each row is continuous and strictly increasing in its own occupation
by the finite product law and a nonempty connection event. At occupation
1/4 either rate is at least `3/(2A)` by Section 6.1 and
`0.398^(3/2)>1/4`. The rough bound `12R exp(−(3/(2A)−3/10)R)`
is below 99/100 there. At 3/4 either rate is below 1/5 by
`0.602^(2/3)<3/4` and Section 6.1, hence the row is at least one.
This gives a unique balance. Its common value is the minimum over p
of the maximum of the two rows, and the maximum of their minimum.
At the low q endpoint both rows at p* are below 99/100 by
`12R exp(−(1/A−0.21)R)<99/100`. At the high endpoint both are at
least one because `3 log(11/10)>1/3.6`.

Use 38 bisections in p, returning the midpoint of the remaining bracket.
The log error in either row relative to the balanced value is at most
`max(n_H,n_T)/2^38`, since the initial interval has length 1/2
and the log derivative of each configuration probability has magnitude
at most 4n. The log of the balanced value
is Lipschitz in q with constant 3R+1 by the monomial weights and the
minimax characterization. Bisect q twenty times, using the approximate
H row and threshold 199/200, keeping the lower side below the threshold
and the upper side at or above it. No monotonicity in q is needed.
At the final upper q use its approximate p. Comparing to the two
endpoint tests costs at most

    2 max(n_H,n_T)/2^38 + (3R+1)·(3/100)/2^20 < 1/1000

in log, including both p errors. Thus both row maxima lie in
`[99/100,1)` by `exp(x) ≤ 1/(1−x)` for `0 ≤ x < 1`.

The two plane rates now lie strictly between λ and λ+δ by (6.36b)
and BK, and the common crossing rate lies between them by monotonicity.
Hence `1/(λ+δ) < a* < 1/λ`. As `λ > 1/A−δ`, the width is less than
`δ A²/(1−δ A) = 954288/9554125 < 0.099883`. For either rate, changing
its occupation from u to v with u < v gives a log rate drop at least
`log(−log u)−log(−log v) ≥ e(v−u)` by Section 6.1 and
`−x log x ≤ 1/e`. Thus the absolute log ratio of the two rates
at p is at least `2e |p−p*|`. This gives
`|p−p*| < δ/((27/5)(1/A−δ)) = 940/229299`.

This is a finite procedure with exact probability sums. Its T domain
has 26,004,901 sites and each H domain at most 17,340,002. Only the
constants and small examples were checked. No value of the balancing
p or q was computed for these domains.

### 6.37. An exponential error bound for the transverse quotient

There is a much smaller sufficient transverse scale. We give the proof
because an ordinary comparison of cylinder roots has only one direction.
Here `τ` is the plane site rate at occupation s, `U` the corresponding
wired survival rate modulo WA, W ≥ 2. Write r = 1 for H, r = 3 for T.
All rates are per B. Suppose `τ ≥ 1/A > 0`. Define

    B = 1+2A,                         z = exp(−W/A),
    L(w) = (rw+1)(w/2+B) + rA(B+A) + rA/2 (w+B+A/2),
    C_T(s) = 1/s,                     C_H(s) = (1+s)(1+s⁻²)/s²,
    J(W,δ) = C(s) W (1+r/δ+rA/2) · 2z(1+z) L(W)/(1−z)³.

**Claim.** If δ > 0 and J(W,δ) < 1, then `0 ≤ U−τ < δ`. In particular
for each fixed subcritical occupation the difference is
`O_s(W³ exp(−τ W))` (take A = 1/τ and a sufficiently large constant
times this expression for δ).

**Exploration.** The lower inequality is Section 2.1. For the reverse
direction suppose `U ≥ τ+δ`. Explore from a single random root using
independent plane sites as in Section 2.1, assigning a representative
on the first test of each projection, including closed tests. For
each reached representative consider **all** adjacent plane vertices.
If a neighbour v has the projection of an earlier tested representative
v′ but differs from it, put v in a set E, counting each such untested
site once. The root itself cannot be the earlier representative in
this breadth-first search: its incident edges project to distinct
neighbours, all assigned immediately. The exploration terminates almost
surely because closed transverse bands separate this finite-width
cylinder. Let D be the set of reached open representatives.

In the full plane take a simple open path from the root to a target
outside D. Immediately after its last visit to D it goes to some v in E.
The rest of the path uses only untested sites: every tested open site
belongs to D. Conditional on the exploration these untested bits are
still independent. For `0 < λ < U`, let `J₀(λ)` be the maximum over
root types of the expected sum of exp(λh(v)) over E, measuring heights
from the root. If `J₀(λ)<1`, the plane rate is at least λ. Indeed for
connections restricted to any finite domain, the maximum M of the
weighted two-point probabilities over all endpoint pairs satisfies

    M ≤ max over root types E[Σ_{v∈D} exp(λh(v))] + J₀(λ) M.

Here the first term covers targets in D, even if some of the discovery
paths leave the finite domain. The suffix can be bounded by the
unconditional domain connection from v, which includes its occupation.
The first term is finite by the quotient bound below. Exhaust the
plane. It suffices to prove `J₀(τ)<1` with a summable majorant in a
neighbourhood of τ, since then a slightly larger λ gives a contradiction.

**Two-point bounds.** For orbit indices i,j put `c_ij=1` for i=j
and `c_ij=1/s` otherwise. Use cell coordinates on H even for different
orbits. On the plane the connection probability is at most
`s c_ij exp(−τ K(x,h))` by (6.36a): for different orbits append the
edge within the endpoint cell using FKG. On the quotient the bound is
`s c_ij exp(−U |h|)`. For endpoints of the same orbit repeat the
displacement by conditional FKG in the infinite cylinder. A connection
of height n|h| contains a crossing between two cuts with bounded end
loss, by taking the last departure from the lower end and the first
arrival at the upper end. Its probability has exponential rate at
least U by wiring the starting cut. Taking nth roots proves the bound;
reverse the displacement for negative height. Again append a single
edge for different orbits. These estimates include the case h = 0.

**The two arms.** For v in E take a reached parent adjacent to v
and the parent which first tested v′. Let b be the last common
vertex of their two discovery paths. In the quotient the trunk to b
and the two arms from b to the parents are simple, with disjoint
vertex sets apart from b. Empty arms are allowed. With b open apply
BK to these three increasing events on the remaining sites. Retain
the projected b and the two displacements from its lift to v and v′.
The displacements differ by `(kW,0)` with nonzero integer k. A lift
of b need not be chosen in advance: relative arm displacements are
unchanged on translating by WA. We do not condition BK on any search
history. The three paths merely witness the events; multiplying the
trunk's conditional probability by s restores its ordinary probability.

Each arm event asks for a simple quotient path whose lift from b ends
at a neighbour of the specified site, avoiding that site in the lift.
It may use a different copy of its projection. Its conditional
probability is bounded by the plane probability with b open. To see
this, first truncate path lengths. Each individual path requires at
most one copy of each random quotient bit. Replace the common bit
of any projection by independent bits of the same law for its copies.
Condition on all other bits. If success is not already decided, it
requires at least one of a nonempty set of these copies to be open.
Its probability can only increase. Split all projections and remove
the truncation. Simplicity excludes any second copy of b. This argument
is for an individual arm event after BK; splitting a path with repeated
projections would not be justified.

Opening the avoided site independently completes a plane connection
from b. Thus with b of orbit j and the exit of orbit l, an arm has
conditional probability at most
`c_jl exp(−τ K(x,h))/s`. In the degenerate case that the specified
site is b itself this bound is at least one. For a fixed projected b
and relative displacement to v, an exploration has at most one such
v, since b has one representative. Summing the product bounds over
these labels and k therefore bounds the expected number, including
when several parents could have been chosen.

**Summation.** At λ = τ, for each orbit of b the sum of the trunk
exponentials is at most

    W Σ_{j∈ℤ} exp((τj−U|j|)/r) ≤ W(1+r/δ+rA/2).

The remaining orbit factors sum to `Σ_j s c_ij Σ_l c_jl²/s² = C(s)`.
For a given winding, write w = |k|W. The weighted two-arm exponential
at horizontal displacement x and height h is exp(−τD), where, up to
horizontal reflection in the centred coordinate,

    D = K(x,h)+K(x+w,h)−h
      = |h|−h + max(|h|/2,|x+h/2|) + max(|h|/2,|x+h/2+w|).

At fixed h its minimum is `|h|−h+max(|h|,w)`. The minimizing interval
has length `|w−|h||`; outside it D increases by at least the distance
to the interval. The x coordinates have spacing one, with an arbitrary
offset. The sum of the exponentials divided by the maximum is at most
`|w−|h||+1+2/τ`: take the expected number of sites within an exponential
distance of rate τ from the interval. This accounts for the shifted T
rows as well as the integer H rows.

After factoring out exp(−τw), heights `0 ≤ h ≤ w` contribute at most
`(rw+1)(w/2+B)`. Above w the contribution is at most `rA(B+A)`.
For h < 0 use `D ≥ w+2|h|` at the minimum and the bound `w+|h|+B`
on the normalized horizontal sum, giving `rA/2 (w+B+A/2)`.
Here `Σ_{j≥1} exp(−tj) ≤ 1/t` and
`Σ_{j≥1} j exp(−tj) = 1/(4 sinh²(t/2)) ≤ 1/t²`.
Finally `L(kW) ≤ k²L(W)` for k ≥ 1. Summing over both winding signs
gives the factor `2z(1+z)/(1−z)³`. The resulting bound is J(W,δ).
For λ slightly above τ the trunk still has a geometric tail. For the
arms `D ≥ |h|`, so the same estimates with τ replaced by
`τ−|λ−τ|>0` give a summable majorant. This completes the proof.

**Application at the unknown p*.** Use A = 564/125 and δ = 1/200.
The functions C decrease in occupation. The #3129 parent permits the
following rational checks at the two lower occupation floors:

| Branch | Floor | W | J less than |
|---|---:|---:|---:|
| H | 117/200 | 101 | 0.919611 |
| T | 199/500 | 102 | 0.933738 |

The exponentials use the reciprocal Taylor sum through degree 70,
rounded up to a multiple of 10⁻¹⁸. At p* both quotient rates are in
`[τ*,τ*+δ)`. By minimax the quotient crossing rate lies in the same
interval. Consequently for the crossing of **these two widths**

    0 ≤ a*−a_Q < A²δ/(1+Aδ) = 79524/798875 < 0.099545,
    |p*−p_Q| < Aδ/(27/5) = 47/11250.

For the second inequality apply the log ratio estimate from Section
6.36 to the quotient rates from p* to p_Q. A certified interval for
a_Q of width at most 1/2500 would leave the total width below 0.1.
This gives a sufficient size with no unknown constants. It does not
show that either of these widths is necessary. In particular neither
this theorem nor the reported rational checks give the missing
numerical value of a_Q. The present `future-graph-v1` implementation
is limited to H21 and T12 and has a signed 32-bit table size cap.

**Verification of Sections 6.35–6.37.** All three checks ran on one
CPU without GPU. The first gives a Level C lower bound using the
independently replayed inputs. The latter two are Level A checks of
constants in analytic implications; the JSON explicitly records zero
large domains or operators evaluated. Peak zero in the scheduler is
reported as unmeasured for the two subsecond jobs.

| RMQ | Request | Elapsed / peak | Result under `results/followup_a100/bk_v2/cover/` |
|---|---|---|---|
| #3250 | 40 MiB, 12 s | 2.05 s / 48.3 MiB | `quotient_window_h15_t11.json` |
| #3253 | 58 MiB, 3 s | 0.52 s / unmeasured | `hexagon_size_r1700.json` |
| #3254 | 58 MiB, 3 s | 0.51 s / unmeasured | `quotient_gap_h101_t102.json` |

SHA-256 in table order:

```
6bd22a536ea19c613dc64d3e4548cb8103d73c7b549640be955b0fe2aea6708e
789c4a858bce9f721dbf1a771366d5639594bebd355a8ca51c3f223b898d02d7
d4665f9922e796da549df27432fae5d89af681899a8c7fa82ee92f6960a408d1
```

```powershell
$d = "results/followup_a100/bk_v2/cover"
$base = "$d/mix50_h599w9_t402_t404_h15_t11_59510_59515.json"
python analysis/site_quotient_window.py "$d/jobs_20261220_through_8526_75_rmq3103.json" --check "$d/quotient_window_h15_t11.json"
python analysis/site_hexagon_budget.py $base --check "$d/hexagon_size_r1700.json"
python analysis/site_quotient_gap.py $base --check "$d/quotient_gap_h101_t102.json"
python -m unittest discover -s analysis -p test_site_precision.py
```

### 6.38. Counting unordered pairs of lifts

There is a factor of two to save in Section 6.37. Label an exit by
the projected fork `b`, the orbit of the exit and the **unordered**
pair of displacements from the representative of `b` to the two
copies. Given the quotient exploration, `b` has only one representative.
Exactly one member of the pair has been tested. Thus at most one exit
can have this label, even if the first test was closed or several
edges lead to the untested site. The label determines the height of
the exit. Choose one witness for each exit before counting.

For the probability bound on a label retain just the trunk and the
arms to neighbours of the left and right copies respectively. These
are disjoint witnesses off the fork in either temporal order. The BK
bound of Section 6.37 uses neither the test result nor the order of
the two arms. Hence there is a single product bound on the union of
the two orders. Take the left copy as reference and sum over positive
windings only. This argument uses the uniqueness of the representative,
with no assumption of a symmetric exploration.

Use the strict plane result #3284/#3287, so `A=10811/2500`,
`exp(τ*)>393803/312500`, and the occupation floors in Section 6.37
are unchanged. With `δ=17/3125`, set `z=(312500/393803)^W`.
An upper bound on the collision weight is now

    C(s) W (1+r/δ+rA/2) Σ_{k≥1} z^k L(kW).

For the constant, linear and quadratic terms in k the sums of powers
are `z/(1−z)`, `z/(1−z)²` and `z(1+z)/(1−z)³`. As a second check,
use the earlier Taylor majorant for `exp(−W/A)`, `L(kW)≤k²L(W)`
and `J(W,δ)/2` with this new A. The two rational tests give:

| Branch | W | Polynomial sum less than | Taylor bound less than |
|---|---:|---:|---:|
| H | 92 | 0.983038 | 0.983071 |
| T | 93 | 0.990239 | 0.990272 |

Applying the same minimax and rate-ratio arguments gives

    0 ≤ a*−a_Q < 1986921257/19990717500 < 0.099393,
    |p*−p_Q| < 183787/42187500 < 0.004357.

The allowed width `1/2500` of a certified interval for this `a_Q`
would leave a total width below `0.099793`. The older H101/T102
procedure has a slightly smaller bound on the p error. Neither
procedure locates a new numerical crossing. One step less in each
width fails this particular sufficient test, without implying a
necessary width.

RMQ #3289 (one CPU, 33 MiB, 3 s requested, 0.51 s active, peak
unmeasured, exit 0) saved the Level A rational check of the constants
in `results/followup_a100/bk_v2/cover/quotient_unordered_h92_t93.json`,
SHA-256 `b42eff6af750c99ff4a31c42716a34f203516193cb08d8044c79a2bc912bcb8f`.
It records `operators_evaluated: 0`. The tests enumerate collisions
on two tiny quotients, including both temporal orders. They also
check the rectangle margins, top seam and fresh paths of Sections
9.4–9.5 of the manuscript. These are finite geometric controls.

```powershell
$d = "results/followup_a100/bk_v2/cover"
python analysis/site_quotient_unordered.py "$d/precision_h596w9_t402_t404_h15_t11_59595.json" `
  --check "$d/quotient_unordered_h92_t93.json"
python -m unittest discover -s analysis -p test_site_cylinder_gap.py
```

### 6.39. Limitation even with the exact short-mask selector probabilities

**Scope.** Keep the four T entrances, mask `(9,−10,15)`, selector order,
67 arcs and `triangular-reached-parents-v4` comparison used in the
H596 certificate. Give the test the exact probability of every one
of the 142 selectors in each row at **any** occupation s. Allow any
positive weights, admissible switches, anchors and nonnegative
surcharges, then any finite chain of downward powers and monotonicity
as in Section 6.34. The H branch may have any valid lower rate bound.
The upper endpoint this procedure supplies must exceed **19/5**.
Together with Section 6.35 even the best H15/T11 lower endpoint
leaves width greater than **0.131147**. With the current lower
endpoint it leaves more than 0.134355485400.

Section 6.34 gives a larger obstruction for the previously available
two budgets. Here the class is wider: no residual uncertainty is
required. The conclusion is about this sufficient test. It gives
no physical lower bound on a*. New continuation rules, information
about joint events used to improve those rules, the longer T405
mask and other geometries are outside its scope.

**Exterior ranges.** Write v for the final T occupation and u for
the H occupation, with `u+v≥1` and `v≤s`. Put `v₀=4053/10000`. If
`v≤v₀`, then `u≥5947/10000`. Use the stored H15 survival endpoints
of Section 6.35 and the Section 5.2 secant from `p=1183/2000`,
`r=2957/5000` with exponent 32 and 30 sites. At `5947/10000`
this gives a plane upper rate less than `5/19`. For `v≥v₀` and
`s≥83/200`, use the stored T11 lower survival at `83/200`, already
cubed. Its upper rate times `10269/10000` is less than `5/19`.
The power comparison in Section 6.34 applies since
`(83/200)^10269 < v₀^10000`. These checks use the spectral factors
in the hash-pinned #3250 record. The first arithmetic uses lower
Taylor bounds on exp; the second uses upper bounds on log.

**An upper bound on the credits allowed by the rule.** Work on the
actual first-field distribution at s. In Section 6.27 let

    e = E + Y − X + F.

This is the sum of the two probabilities of reaching the respective
endpoints u and y with their common neighbour x closed. For instance
`Y−X+F` uses adjacency: if both adjacent vertices are open and one
is reached then both are reached. Let Z be the event that x is reached
when forced open. Let U count the reached endpoints with x forced
closed, and V count them with x forced open. Thus

    e = (1−s) E[U],   M+Y = (1−s) E[U] + s E[V],   X = s P(Z).

We have `V≥U`. On Z every open endpoint is reached, and a reached
endpoint forces Z when x is open. Harris gives `E[V]≥2s P(Z)`.
Consequently `E[V]−s P(Z)≥E[U]/2` and

    M+Y−sX ≥ (1−s/2) E[U],
    J₀ = e−(1−s)(M+Y−sX) ≤ s e/2.

For `s≤1/2` the other credits `s³E` and `s³e/(1+s²)` also do
not exceed `se/2`. This bounds the lower estimates used by the
test, not the true probability J of joint reach. The same argument
applies to the four inward neighbours in Sections 3.14–3.15.

**Two linear forms.** For a cell `[l,h]`, use comparison weights vᵢ
and tilt Q₀ as in Section 6.25. The occupation v above is a scalar
unrelated to these weights. At a proposed weight vector Vᵢ take a
row minimizing `Vᵢ/vᵢ`. Write A for the comparison price of a first
selector at z. In absolute price units write f for the smaller of the
two fee bounds of Section 6.25 before the factor `1−hθ`. For a chain
of two arcs put

    C = (1−h)[h²A − (1−h)(l²−h⁵) min(A, l(A_b+A_c))],

where `A_b,A_c` are the comparison prices of the two remaining
successors. The first-selector contribution including the shared
fee is bounded below at Q₀ by

    ((1−h)A−C) M + (f+C) E − (C+h f) h e/2.

Indeed maximizing the allowed switches at the actual masses uses
`J′=max(s³E,J₀)` in Section 6.28. Before replacing J′ by `he/2`,
the expression is `(1−h)A M−C(M−E+J′)+f(E−hJ′)`. The readiness
`(M−E+J′)/M` lies in `[0,1]`, and `E−hJ′≥0`. This justifies the
nonnegative price comparison and the cell bounds of Section 6.25.
When only the first arc exists put `C=0` and omit the last debit.
Without an arc use `A M`. At an eligible second selector of price B
and probability D the corresponding lower form is

    B D − [B−(1−h) min(B,U)] h e/2,

using that selector's own fan and absolute two-start price U from
Section 6.25. The actual credit used before substitution is at most D.
All other second selectors retain their full price. Ordinary parent
corrections have nonnegative sum on the actual distribution, clipping
only raises charges, and the anchor and overflow terms are nonnegative.

At `Q=Q₀(1+x)`, `x≥0`, each contribution **before** the `he/2`
substitution has the nonnegative resource decomposition of Sections
6.25 and 6.28. All its prices therefore retain a factor at least
`(1+x)^d`, `d=height(z)−4≥−26`, with z the generating contact.
Use `t=min(1,26x)` and `b_d=1+d/26` for `d>0`, zero otherwise.
The tangent inequality gives

    (1+x)^d ≥ 1−t+t b_d.

Apply this before the signed fan expansion. The first form has unit
weight at every generating contact, the second has weight `b_d`;
in both forms multiply a whole fan by its generating weight. The
checks verify that after collecting equal selector terms every
coefficient c in each form is nonnegative. It suffices to prove
both forms exceed one. This avoids assigning a positive derivative
to a signed summand.

**Lower bounds from the saved T404 data.** Put `p=101/250`. For each
selector let δ be one if it prescribes a closure, zero otherwise.
Let X be its full reach probability at p with that conditioning, and
a the lower tube probability before restoring the closure. Then
`0<a≤X≤p²` since root and parent are distinct. The actual probability
at `s≥l` in the cell is at least `(1−l)^δ X^λ` for
`λ=log(l)/log(p)`. Indeed Section 6.1 applies with the closure fixed.
After also fixing the two open endpoints the remaining event is
increasing, and `s²(1−s)^δ` increases throughout the cells.
On `[a,p²]` the derivative of `X^λ` is at least
`λ(l/p)²≥1` since `−x² log x` increases here. Take the largest
integer k with `a≤pᵏ`. Hence

    X^λ ≥ a^λ + X−a ≥ a(l/p)ᵏ + X−a.

For original raw prices w let L be a lower bound on the raw weighted
sum at p. Each form has expectation at least

    Σ c (1−l)^δ a(l/p)ᵏ
      + min_i [ (cᵢ/wᵢ) ((1−l)/(1−p))^δᵢ ]
        · [ L − Σ w (1−p)^δ a ].

The bracket is checked positive. This is a lower bound at the
**actual** selector probabilities. No adversarial allocation needs
to be feasible.

**Rounding in L.** Use the upper numerator in #8447 divided by 2⁹⁶,
less `10⁻⁹`. The direction change requires an error bound. In
`site_exit_replay.cpp` branch rounding injects less than one grid
unit per branch, and the weighted selection injects at most one
further unit. The exact continuation of an unselected unit can
contribute at most the sum of all rounded selector prices; a selected
unit can contribute at most once. The two branch probabilities sum
to one, merges are exact and all updates are nonnegative. Thus one
may propagate each local rounding error using the exact future
operator with the already rounded prices. There are at most 400
steps, 26 million states per step and 142 prices, each below 32.
Rounding each price up to the 2⁻⁶⁴ grid costs at most 2⁻⁶⁴ in
the exact expected sum. A conservative total bound is

    142/2⁶⁴ + 4·400·26000000·(1+64·142)/2⁹⁶ < 5·10⁻¹⁵.

The original binary64 sweep is not used as a lower bound. #8447
also checks the 568 lower tube probabilities from #8343. The first
checker verifies both source identities, the backend hash, the
protocols and the directed inequalities for the unpruned sweeps.

**Finite check (Level A on the specified records).** Each power e
satisfies `h^e ≤ v₀` and `3e log Q₀ < 5/19`. By the last-step
argument the T test must use a smaller tilt, even if it knows all
the exact selector probabilities. The two right columns are lower
bounds rounded down over all four rows.

| s | e | Q₀ | First form | Second form |
|---|---:|---:|---:|---:|
| [0.4053,0.406] | 1.0020 | 1.091490 | 1.013787 | 1.118974 |
| [0.406,0.407] | 1.0047 | 1.091233 | 1.017326 | 1.124400 |
| [0.407,0.409] | 1.0102 | 1.090715 | 1.019545 | 1.123451 |
| [0.409,0.412] | 1.0185 | 1.089943 | 1.029612 | 1.131294 |
| [0.412,0.415] | 1.0269 | 1.089176 | 1.053358 | 1.157351 |

RMQ #3302 saved `triangular_v4_exact_selector_limit.json` in the
cover directory, SHA-256
`c6a35060ccd5a530f67cfe7ea82bd0a2462a5151d8c4b224f9580e4a7fa6c120`.
The separate arithmetic in #3303 reads the 67 routes and 62 fans
per row from the hash-pinned H596 certificate, rebuilds the two
forms in relative price units, checks their 5,680 coefficients by
digest and evaluates the bound by a dual intercept. The checks use
the saved transfers; neither reruns a large mask.

| RMQ on Пароварка, CPU only | Requested CPU / RAM / time | Active / peak RAM | Exit |
|---|---|---|---:|
| #3299, preliminary screen | 1 / 45 MiB / 5 s | 6.64 s / 45.6 MiB | 0 |
| #3301, numerical proposal | 1 / 55 MiB / 7 s | 4.06 s / 44.9 MiB | 0 |
| #3302, rational proof | 1 / 62 MiB / 14 s | 9.15 s / 48.9 MiB | 0 |
| #3303, separate check | 1 / 83 MiB / 9 s | 3.56 s / 55.2 MiB | 0 |

```powershell
$d = "results/followup_a100/bk_v2/cover"
$f = "$d/triangular_v4_exact_selector_limit.json"
python analysis/site_triangle_exact_limit.py --check $f
python analysis/site_triangle_exact_check.py $f
python -m unittest discover -s analysis -p test_site_triangle_exact_limit.py
```

## Open-strip comparison

`results/followup_a100/bk_v2/final/site_crossover.json` checks
`114326065300107791/112589990684262400 > 1` and
`9039723812738622203518941/9007199254740992000000000 > 1`. It gives
`9/16 < p* < 5/8` and `2.784403962916 < a* < 12.273909531131`.
The endpoint comparisons use #8140 with #8138 and #8137 with #8136.
Jobs #8108 and #8109 supply additional one-sided bounds in the summaries.
The raw files, GPUQ parameters and SHA-256 hashes are indexed in
`bk_v2/final/jobs_20261219.json`. Reproduce from the repository root:

```powershell
$r = "results/followup_a100"
$d = "$r/bk_v2/final"
python analysis/site_crossover_certificate.py `
  --p-minus 9/16 --p-plus 5/8 --use-height-bound `
  --h-minus "$d/H5625.json" --t-minus "$d/T4375.json" `
  --h-plus "$d/H625.json" --t-plus "$d/T375.json" `
  --extra-strip "$r/8141/out/H585_n9.json" --extra-strip "$r/8142/out/T415_n13.json" `
  --extra-exit "$r/8135/out/H608_i9.json" --extra-exit "$r/8134/out/T392_i6.json" `
  --out "$r/bk_v2/recheck_05625_0625.json"
```

The command exits with code 0 when the strict inequalities are proved and code
2 when the intervals overlap. The latter is a computationally inconclusive
result, not a proof that the inequalities are false. The summaries must be
created by `analysis/plane_rate_summary.py` after both the orbit-complete
exit certificate and the interval open-strip certificate have been checked.
When only an upper bound is needed for a sign, `--upper-only` creates the
valid exact lower endpoint τ ≥ 0. A summary may transfer an upper bound to a
larger occupation, or a lower bound to a smaller occupation, by monotonicity;
the transfer is recorded in the JSON.

The verifier rereads the finite records, including the orbit and
entrance checks, exact spectral endpoints, strip metadata and test-vector
size, positivity and extrema. Its assumptions include the correctness
of the supplied finite sweeps and transfer computations. Replaying the
numerical operations requires rerunning the original drivers.

## Transverse quotient comparison

The separate `site_cover_bracket.py` reads unpruned exits and transverse
quotients directly. It checks the cell and longitudinal unit, binary
spectral endpoints, positive vectors, entrance classes and rational
sign products. A direct sign transfers an upper bound from an equal or
smaller occupation. Sections 5.1 and 5.2 justify the optional changes
of occupation in the other direction. With `--check`
it recalculates the products and endpoints and compares all raw SHA-256
hashes. With `--replay` it also reconstructs the finite state tables,
reapplies Mᵀ to the recorded test vectors and reruns the entrance tests.
Use a fresh replay directory for a run independent of previous checkpoints.
The cache supports resuming a partially completed verification.

The intermediate `bk_v2/cover/probe_0578_061_w11_w8.json` gives
`0.578 < p* < 0.61` and `3.523601661822 < a* < 7.817425771346`.
The calculation at the left endpoint illustrates why exact sign checks
matter. H uses q = 321/250 at 289/500 (#8169). T uses W = 8 at 21/50
(#8160), transferred by monotonicity to 211/500. The product q·α_T³ is

  22836420918928993576694673319070582866286577239937 /
  22835963083295358096932575511191922182123945984000 > 1.

At the right endpoint, #8159 at 39/100 and #8162 at 61/100 give
`9082353541713643272769559/9007199254740992000000000 > 1`.
The lower bound on a* uses #8162 at 59/100 and #8160 at 41/100;
the upper bound uses #8150 at 3/5 and #8152 at 2/5.

The first two-step result `bk_v2/cover/probe_0578_06075.json` replaces
the right endpoint by 243/400. At T occupation 157/400 with q = 5403/5000
(#8177), the largest one-step row is about 1.000004679224352. Section 3.3
gives upper bounds below 0.996663, 0.998069, 0.999983 and 0.985708 for
the four rows of K². With H at 243/400 (#8162), the exact sign test is
`1126157649607127715632308107/1125899906842624000000000000 > 1`.

`bk_v2/cover/shift_0578_06075_r11_r7.json` improves the left endpoint
to 578223/1000000 by applying Section 5.1 to #8169. It gives
`3.529582961470 < a* < 6.461914352710`. The lower endpoint for a*
uses #8200 and #8193. The upper endpoint uses #8196 with #8205 and
#8174. The pair of raw exit occupations is 599/1000 and 401/1000.
The four reweighted H rows use 324 selector bounds from #8205 and
the exact tilt 1191215037/1000000000. The T lower rate limits this
particular coefficient comparison.

The T probe at occupation 197/500 (#8198) passes the one-step check.
The four original row bounds are below 0.984980, 0.983713, 0.975775
and 0.966621. At occupation 197067/500000 the binomial cutoff counts
are 161, 161, 162 and 163. With the W = 11 H quotient at 303/500
(#8200), the cover cutoff is 239/16 opens per period. The resulting
right sign at 302933/500000 is certified by
`29525649688147303396005059/29514790517935282585600000 > 1`.

### R = 11 and R = 8 with selector bounds

`bk_v2/cover/shift_0581_0606_r11_r8.json` gives
`0.581151 < p* < 0.605866` and `3.529582961470 < a* < 5.715140512733`.
The left sign uses #8199 with #8193. The two sides of the coefficient
upper bound use #8196 with #8205 and #8197 with #8220. The latter
completed the last 41 entries of a 520-selector calculation; the
first 479 entries match the partial output of #8206. Its timeout
record itself supplies no certificate. The upper bound is limited by H.

The local step restrictions and the two-occupation inequality give
`bk_v2/cover/secant_0581_0606_r11_r8.json`:

  **0.581898 < p* < 0.605283,   3.595219889340 < a* < 5.275463284984.**

The four rows of each exit start from the following inputs. A triple
denotes (radius, bottom, top). The caps are 26 million allocated tag
slots for H and 92 million for T. The selector widths are 7 for H, 8
for #8226 and 10 for #8220. All jobs use one CPU on the A100 host,
without GPU work.

| Exit / tubes | Site occupation | Mask | Original tilt | Entrance weights |
|---|---|---|---|---|
| #8199 / #8225 | H 581/1000 | (11,−9,23) | 2577/2000 | 116,80,114,73 |
| #8198 / #8226 | T 197/500 | (8,−9,15) | 433/400 | 131,116,85,69 |
| #8196 / #8205 | H 599/1000 | (11,−10,18) | 1187/1000 | 113,87,110,82 |
| #8197 / #8220 | T 401/1000 | (8,−10,13) | 1059/1000 | 124,112,88,76 |

For the left sign the cutoffs are (488,490,489,490). Use the W = 10
T quotient at 52/125 and 83/200 (#8241) with λ = 2201755/1048576.
The exact check is

  (1021411989/800000000) · (73031339829064247120928922339/2⁹⁶)³ > 1.

For the right sign the T occupation is 394717/1000000 and the cutoffs
are (161,161,162,163). Use the W = 13 H quotient at 151/250 and
603/1000 (#8210) with λ = 2693321/2097152. The check is

  (4323341759/4000000000)³ · (62748143924692672484524446533/2⁹⁶) > 1.

The largest reweighted rows for these signs are below 0.999969 and
0.999970. The positive sign margins are approximately 4.08·10⁻⁸ and
6.80·10⁻⁸. The coefficient lower bound uses #8210 at 369/625 with #8241
at 4091/10000; its limiting reciprocal is 1/log(9007199254740992/6820120026508303).
For the upper bound the two primitive tilts after overlap and reweighting
are 1208713791/1000000000 and 535173063/500000000. The first is smaller
than the cube of the second.

The audit `bk_v2/cover/jobs_20261219_through_8245_36.json` indexes 55
files across 36 jobs including excluded runs, with requests, elapsed
seconds, peak RAM and server SHA-256 comparisons. The second encoding
in #8235 checks 370,690,360 states across four quotients and eight
vectors. Job #8245 checks another 46,691,283 states of the T future
graph and four vectors. Every transition and both Collatz inequalities
were checked as in Section 2.4. That audit preceded the separate integer
checks of the large exit and tube sweeps below.
The archive `bk_v2/cover/secant_0581_0606_r11_r8.zip` contains the
selected raw records, checks, proof, source and arithmetic cross-check.

### Independent integer checks for R = 11 and R = 8

Using the four exit/tube pairs above, Sections 3.9, 5.3 and 6.1 give
`bk_v2/cover/balanced_0581_0606_r11_r8.json`:

  **0.582747 < p* < 0.604684,   3.608126997999 < a* < 5.177813519506.**

The cutoffs for the row remainders are (490,491,490,492) and
(162,162,163,164). The two sign comparisons are

  (25602574887/20000000000) · (72967317408788768041699163821/2⁹⁶)³ > 1,

  (216287397/200000000)³ · (15660875734204380479311319271/2⁹⁴) > 1.

The corresponding secant exponents are 5251375/4194304 on T and
2871003/4194304 on H. For the coefficient lower bound take H at
295757/500000 and T at 204243/500000. The H comparison uses #8210
with exponent 1044825/1048576; the T secant uses #8241 at 4091/10000
and 83/200 with exponent 109385/1048576. For the upper bound, use
H at 597819/1000000 with exponent 4210455/4194304 from #8196, and
the T tube comparison from #8197 at 402181/1000000.

The integer exit checks of Section 3.5 used one CPU each, without GPU.
Each row and each tube passed its own directed comparison. The minimum
positive slack across the four batches was 81636623000780406784 units
of 2⁻¹²⁸. These are slacks in finite recomputations, distinct from the
strict signs above.

| GPUQ | Exit / tubes | Rows + selectors | State cap | Peak states | Request / peak RAM | Elapsed / limit |
|---|---|---:|---:|---:|---|---|
| #8254 | #8196 / #8205 | 4 + 324 | 10,000,000 | 1,242,036 | 2 GB / 233 MB | 463 s / 55 min |
| #8255 | #8197 / #8220 | 4 + 520 | 11,000,000 | 2,225,726 | 2 GB / 444 MB | 433 s / 55 min |
| #8263 | #8199 / #8225 | 4 + 356 | 6,000,000 | 1,242,036 | 1 GB / 235 MB | 466 s / 22 min |
| #8264 | #8198 / #8226 | 4 + 536 | 11,000,000 | 2,208,808 | 2 GB / 378 MB | 364 s / 45 min |

For this bracket the six selected spectral vectors use two tables with
169,209,555 states and 338,419,110 branches, verified in #8235 and #8245.
`bk_v2/cover/jobs_20261219_through_8264_42.json` indexes 61 server files
and 42 jobs including superseded calculations. The self-contained
`bk_v2/cover/balanced_0581_0606_r11_r8.zip` includes the 16 jobs needed
for this bracket, both kinds of replay report, and the verification code.
The checks in `VERIFY.txt` read the saved evidence. Recomputing the
transfers requires the dedicated commands below.

### Wider H masks

`bk_v2/cover/balanced_0584_0606_r13_r8.json` uses #8215 / #8232 and
#8214 / #8227 in place of the two smaller H masks. It gives

  **0.584745 < p* < 0.604684,   3.608126997999 < a* < 4.888682047989.**

The H runs used `--pair-masses --cliques` with 82 million slots, peak
49,794,181, one CPU, 4 GB and a three-hour limit. Their tube width was 7.
The two original one-step tests **failed**. The certificate uses the
separate positive multipliers and contact inequalities of Section 3.9.

| Exit / tubes | H occupation | Mask | Tilt and factors | Largest raw row (approx.) | Refined tilt | Elapsed / peak RAM |
|---|---|---|---|---:|---|---|
| #8215 / #8232 | 73/125 | (13,−10,25) | 647/500; 116,80,114,73 | 1.036763 | 326038181/250000000 | 5664 s / 2225 MB |
| #8214 / #8227 | 599/1000 | (13,−11,21) | 121/100; 113,86,110,81 | 1.004133 | 6133611/5000000 | 5181 s / 2217 MB |

After the change of tilt the largest rows are below 0.999999 and
0.9999997 respectively. For the left sign use the T secant of #8241
at 83/200 and 4091/10000, exponent 11305/262144, with remainder
cutoffs (625,626,625,627). The checked product is

  (6443276959/5000000000) · (72806025482945546818140925391/2⁹⁶)³ > 1.

The right sign and the coefficient lower bound are unchanged. The
coefficient upper bound uses H at 598687/1000000 with power
4198581/4194304 and T at 401313/1000000. The two R = 13 inputs
require their own integer reports; the R = 11 archive covers only
the preceding bracket.

### W = 14 on H and relations between parents

GPUQ #8242 used one CPU and 6 GB for 2211 s of a three-hour limit
(peak 6144 MB). Its H quotient at W = 14 contains 408,841,408 states
over 28 phases, including 6,841,467 states on the initial cut. Job
#8270 checked 817,682,816 branches and both integer inequalities for
each of the three vectors at 5909/10000, 151/250 and 591/1000.
It took 1214 s of 55 min, one CPU and 5 GB (peak 5120 MB). All six
minimum slacks were positive. The T quotient at W = 10 is from #8241,
checked by #8245. All four calculations were CPU-only.

With the R = 13 and R = 8 exit pairs the successive comparisons are:

| File in `bk_v2/cover/` | p* interval | a* interval |
|---|---|---|
| `graph_0584_0606_r13_r8.json` | (0.584745, 0.604662) | (3.636565833441, 4.888682047989) |
| `steps_0584_0606_r13_r8.json` | (0.584788, 0.604242) | (3.636565833441, 4.864010662814) |
| `parents_0584_0606_r13_r8.json` | (0.584891, 0.603939) | (3.636565833441, 4.840578843531) |

The last two use Sections 3.10 and 3.11 respectively. The last comparison
checks the products

  (6446157403/5000000000) · (72795179763742187130558838975/2⁹⁶)³ > 1,

  (4326545093/4000000000)³ · (3644316668538811189/2⁶²) > 1.

Their margins are approximately 4.35·10⁻⁸ and 2.43·10⁻⁷. The left sign
uses the W = 10 secant at 83/200 and 4091/10000 with exponent
77321/4194304. The right uses the H survival factor at 151/250 with
the cutoff 299/16. The four remainder cutoffs are (625,626,625,627)
and (162,162,163,164). The maximum transported rows are below 0.999874
and 0.999967. In the coefficient lower bound the complementary H and T
occupations are 118191/200000 and 81809/200000. The upper bound uses
the power 131513/131072 on #8214 and transports #8197 to 25127/62500.
The separate raw verdicts for #8214 and #8215 remain false.

For the larger T masks, jobs #8216 and #8217 stopped at the cap of
465 million logical slots during the third row. Each had two complete
rows. A restart can import these and the next snapshot as described in
Section 3.5. No partial row is used by any of the comparisons above.

The same comparison with the independently checked R = 11 and R = 8
pairs gives `bk_v2/cover/parents_0581_0606_r11_r8.json`:

  **0.582876 < p* < 0.603939,   3.636565833441 < a* < 5.122247750543.**

Its six vectors are covered by #8270 and #8245, its 16 rows and 1736
tubes by #8254, #8255, #8263 and #8264. The two tables together have
455,532,691 states and 911,065,382 branches. The index
`bk_v2/cover/jobs_20261219_through_8270_46.json` covers 67 server files
from 46 jobs, including the two incomplete prefixes.

### W = 11 on T and local paths

GPUQ #8266 compiled 286,322,870 states in 11 phases, with 23,502,668
states at the initial cut. The calculation used one CPU and 7 GB
(peak 7168 MB) for 4508 s of 3 h by the scheduler. Its four T occupations are 409/1000,
52/125, 83/200 and 2043/5000. The finite intervals give one-sided
plane bounds by Section 2.1. The comparison uses the cube of the
primitive T survival factor.

| File in `bk_v2/cover/` | p* interval | a* interval |
|---|---|---|
| `parents_0584_0606_r13_r8_t11.json` | (0.584896, 0.603939) | (3.658210394218, 4.840578843531) |
| `paths_0584_0606_r13_r8_t11.json` | (0.584904, 0.603895) | (3.658210394218, 4.837155594650) |
| `paths_0581_0606_r11_r8.json` | (0.582889, 0.603895) | (3.636565833441, 5.117968073433) |

The first two rows use H W = 14 and T W = 11. The last uses H W = 14
and T W = 10 with the same six integer reports as the R = 11 parent
comparison. The last two rows use Section 3.12, with the same raw
one-step verdicts as before. For the R = 13 path comparison, the
left sign uses #8215/#8232 at 73,113/125,000 after transport, with
tilt 6422298631/5000000000 and T secant exponent 33481/2097152.
The right sign uses #8198/#8226 at T occupation 79221/200000 with
tilt 432701663/400000000. The exact sign products exceed one by
more than 4.13 × 10⁻⁸ and 1.63 × 10⁻⁷. Each of the four transported
rows is below 0.999911 on H and 0.999953 on T.

The coefficient lower bound uses complementary occupations 118293/200000
and 81707/200000. The upper bound uses power 4209059/4194304 for H
(#8214/#8227), and transports T (#8197/#8220) to 402079/1000000.
RMQ #2853 assembled the certificate and ran the independent arithmetic
check (1 CPU, 950 MB, 77 s, peak 845 MB); #2855 checked the saved
witnesses without running the optimizer (1 CPU, 1 GB, 29 s, peak 757 MB).
The R = 11 path comparison was produced by #2852 (1 CPU, 384 MB,
66 s, peak 266 MB). These checks use the finite output files. A
separate integer report is required for each new transfer before it
can be included in a fully replayed archive.

`paths_0581_0606_r11_r8.zip` contains the R = 11 comparison and its six
integer reports. RMQ #2857 extracted and checked the archive (1 CPU,
384 MB, 50 s, peak 309 MB). The 332,666,246-byte ZIP has SHA-256
`32dc008fc811a38eb29d1fcd97d7d35960cb36bc5e64765a1859e73117262a37`.
The subsequent audit `jobs_20261220_through_8310_50.json` checked
74 server files from 50 jobs (RMQ #2856, 1 CPU, 1 GB, 150 s, peak
791 MB). It includes the incomplete 355-selector prefix from #8273,
the completed 404 selectors in #8310 and the 568 selectors of #8281.
Only the completed results can be used with their respective exit rows.

### Simultaneous contact comparison

Applying Section 3.13 to the same two sets of finite data gives the
following strict plane bounds (Level C):

| File in `bk_v2/cover/` | p* interval | a* interval |
|---|---|---|
| `joint_0584_0606_r13_r8_t11.json` | (0.584920, 0.603668) | (3.658210394218, 4.831161126171) |
| `joint_0581_0606_r11_r8.json` | (0.582906, 0.603668) | (3.636565833441, 5.106855548800) |

The first comparison uses #8215/#8232 on H and #8198/#8226 on T
for the signs. The transported tilts are 3211307507/2500000000
and 4329455719/4000000000. The H sign at 14623/25000 uses the
T secant with exponent 27901/2097152. At the other endpoint the T
occupation is 99083/250000. After transport the largest rows are below
0.999931 and 0.999946. The products exceed one by more than 10⁻⁸
and 2.10 × 10⁻⁷. The upper bound on a* uses the H power 1052891/1048576
from #8214/#8227 and the T occupation 201131/500000 from #8197/#8220.
The coefficient lower bound still uses only #8242 and #8266.

The second comparison uses #8199/#8225 for the left sign and
#8196/#8205 for the H lower rate in the coefficient comparison, and
uses #8241 in place of #8266. These inputs have separate integer
reports for both tables and all four exit/tube pairs. The R = 13
comparison requires additional reports for the two larger H exit pairs
and the T table at W = 11.

The two assemblies and independent arithmetic checks ran under RMQ
#2858 (1 CPU, 1 GB, 80 s, peak 737 MB) and #2859 (1 CPU, 384 MB,
69 s, peak 285 MB). The respective JSON SHA-256 values are
`ed4995e039bc16ad291a367a8dff99832c0fedb4d75106fb70c2848ead744590`
and `3b5252f295af10cb14b971aa67265076fe629170e8188a0fdcfa1120e553c2de`.

RMQ #2861 checked the R = 13 witnesses without optimization (1 CPU,
1 GB, 30 s, peak 757 MB). RMQ #2862 checked the extracted archive
`joint_0581_0606_r11_r8.zip` (1 CPU, 384 MB, 51 s, peak 316 MB).
It contains six checked vectors, two tables with 455,532,691 states
and 911,065,382 branches, 16 exit rows and 1736 selectors. The ZIP is
332,700,786 bytes, SHA-256
`b29422b792ecb420eee20aa4a0c9610af63edd3773034dd2b2e050964b416300`.

### Five-contact and fan comparison

The following are Level C plane bounds using Section 3.14. Each row
refers to a separately checked JSON under `results/followup_a100/bk_v2/cover/`.

| RMQ | File | p* interval | a* interval |
|---|---|---|---|
| #2868 | `profiles_0581_0606_r11_r8.json` | (0.583027, 0.603581) | (3.636565833441, 5.070323412910) |
| #2867 | `profiles_0584_0606_r13_r8_t11.json` | (0.585000, 0.603581) | (3.658210394218, 4.807947738126) |
| #2873 | `profiles_0584_0606_r13_r8_t11_t401r9.json` | (0.585000, 0.603581) | (3.658210394218, 4.799925898967) |

The first two use the corresponding R = 11 and R = 13 input sets above.
For #2867 the transported sign tilts are 3219175027/2500000000 and
1082598291/1000000000, with maximum rows below 0.999662 and 0.999910.
The T secant at the left endpoint has exponent 62766509/4194304. The
strict products exceed one by more than 9.00 × 10⁻⁸ and 2.94 × 10⁻⁷.
The coefficient comparison uses H power 32919/32768 from #8214/#8227
and T occupation 402413/1000000 from #8197/#8220. For #2873 the T pair
changes to #8292/#8228. The H power becomes 2110337/2097152 and the T
occupation 402927/1000000. The two sign witnesses stay unchanged.

GPUQ #8292 resumed the two completed rows and the third-row snapshot
from #8217 at T occupation 401/1000, mask (9,−10,15), q = 1067/1000
and weights (125,112,87,75). The new cap was 2,100,000,000 logical
mass slots. The sparse unpruned computation peaked at 1,194,521,971
slots, with all four raw rows below 0.936 and rate scale 3. It used
one CPU, 14 GB requested for 10 h, 10,326 MB peak and 3197 s. The
SHA-256 of `8292/out/T401_s9.json` is
`3394204c91cbc29af05fd9b92a1daf12af6119860a4140bf371fe1dfb71f068f`.
Separately #8308 finished the 412 width-8 tube entries for H at
293/500, mask (14,−10,26), cap 1,800,000, peak 245,871 states
(1 CPU, 1 GB, 55 min limit, 3221 s, 208 MB peak). These entries alone
provide no plane-rate lower bound. The SHA-256 of `8308/out/H586_l14.json`
is `6eb8c56f6cb2cfa5384d61a2d70d6f6ca52e2731a8eec54699147476968fa5e2`.

The three assemblies used one CPU each: #2868 (384 MB, 71 s, 286 MB
peak), #2867 (1 GB, 92 s, 778 MB peak), #2873 (1 GB, 83 s, 747 MB
peak). Their JSON SHA-256 values, in table order, are
`0a0d3421a91728ee545a7a14b1e3af2e44596f9b8f2416c8c21b76772d33d73c`,
`cdfaec1f604558e74cf31d55e6217bce9547e9b65c242a04dacebb9c051fe751`,
`c8fae63df870641dfa37d99055097a33dea930ff82b17daa8483c818461b558d`.
RMQ #2870 checked #2867 without optimization (1 CPU, 1 GB, 30 s,
742 MB peak). RMQ #2869 ran 111 tests in eleven suites with the native
backends enabled and no skips (2 CPUs, 352 MB, 135 s, 260 MB peak).

RMQ #2872 verified the extracted `profiles_0581_0606_r11_r8.zip`,
including independent integer reports for six vectors on two tables
with 455,532,691 states and 911,065,382 branches, 16 rows and 1736
selectors (1 CPU, 384 MB, 53 s, 316 MB peak). The archive contains
332,731,084 bytes, SHA-256
`d0672f195ac04e8758871a377e5d11c97fb394c84fa104efd82c7518ca89713f`.

### Closed steps in a continuation

Section 3.15 gives the following Level C bounds with the same inputs
as #2868 and #2873, respectively. The output directory is
`results/followup_a100/bk_v2/cover/`. Both checks preserve the raw
verdict for each entrance test.

| RMQ | Certificate | p* interval | a* interval |
|---|---|---|---|
| #2877 | `branches_0581_0606_r11_r8.json` | (0.583097, 0.603532) | (3.636565833441, 5.046839169873) |
| #2876 | `branches_0584_0606_r13_r8_t11_t401r9.json` | (0.585053, 0.603532) | (3.658210394218, 4.784630700167) |

At the left endpoint of #2876 the H tilt is 6436544277/5000000000.
The T W = 11 secant uses 83/200 and 52/125, with exponent 55595/1048576.
The largest transported row is below 0.999955 and the product exceeds
one by more than 0.001735. The smaller-mask comparison #2877 uses H
tilt 1025241411/800000000 and T W = 10 secant exponent 946241/1048576;
the corresponding bounds are 0.999974 and 9.56 × 10⁻⁸. Both right
endpoints use T occupation 99117/250000, tilt 270682589/250000000,
maximum row below 0.999936 and product margin above 1.01 × 10⁻⁷.
The upper bound on a* uses H power 2110447/2097152 and T occupation
402943/1000000 for #2876, or 4225487/4194304 and 201639/500000 for #2877.

The SHA-256 values in table order are
`9d5e61cf6c1ffab817e424eef0468131fa10c07363ee9ce6b82fc6a191c61d20` and
`4d721a1d67fe1682a17a9c4ffc39a5b52c12cac39ffa7a501b02a3dcc8200a19`.
Both assemblies ran the independent arithmetic check. #2877 used one
CPU, 384 MB requested, 114 s, 276 MB peak; #2876 used one CPU, 1 GB
requested, 135 s, 771 MB peak. Replays without optimization passed in
#2882 (one CPU, 384 MB, 11 s, 171 MB peak) and #2879 (one CPU, 1 GB,
18 s, 749 MB peak). #2880 also reproduced #2873 (one CPU, 1 GB, 17 s,
735 MB peak). Seven focused tests passed in #2875, followed by 118 tests
in eleven suites without skips in #2878 (2 CPUs, 352 MB, 162 s, peak
258 MB). #2881 tested the separate wide-cut implementation on the first
1,178,042 states of T W = 12 after a restart, checking 1,817,604
transitions (one CPU, 256 MB, 3 s, 125 MB peak). This partial finite
test provides no spectral bound.

For the H input of the left sign in #2876, GPUQ #8267 independently
checked the four upper rows of #8215 and 396 lower tube entries of
#8232 (one CPU, 3 GB, 3 h limit, 8941 s, 2997 MB peak; cap 27 million,
peak 16,169,659 states). The raw contraction still fails. The integer
report `8267/out/check_H584_r13.json` has SHA-256
`fab794b19875ba4724cb87d529b549b33608dd3f6f67cd34ff95496280c175a4`.

### W = 15 on H and selector powers

All files in the table are in `results/followup_a100/bk_v2/cover/`.
The rate bounds have Level C under the finite transfer and comparison
hypotheses above. All three assemblies passed the separate arithmetic
check. The last two use #8276 on H and #8266 on T. They use H exits
#8215/#8232 and #8214/#8227 and T exits #8198/#8226 and #8292/#8228.

| RMQ | Certificate | p* interval | a* interval |
|---|---|---|---|
| #2884 | `branches_0584_0606_r13_r8_t11_h599r11.json` | (0.585053, 0.603532) | (3.658210394218, 5.046839169873) |
| #2886 | `branches_0584_0606_r13_r8_h15_t11_t401r9.json` | (0.585053, 0.603303) | (3.665627303583, 4.784630700167) |
| #2890 | `power_0584_0606_r13_r8_h15_t11_t401r9.json` | (0.585053, 0.603303) | (3.665627303583, 4.765480545787) |

The corresponding SHA-256 values are
`13e511b9fc9cd5355763f1ee0c06f8061a4ded112ba3d098ec1bec72b1ea64a5`,
`5fa8850f265f4209dfbcd00529bb8ca7c4a436fccf9375d4140dc3b78387c332` and
`2d45bce333a14c8600a4725a4f8c852cb5888ed31e8cf318db4b1c3078e748c8`.
The last two use complementary upper-rate probes 591283/1000000 and
408717/1000000 and have sign margins above 0.001735 and 5.53 × 10⁻⁹.
In #2890 the H exit moves down to 298597/500000 with exponent
527377/524288. Its tilt 7709273/6250000 gives maximum row below
0.999994. The T exit moves up to 201403/500000 with tilt
1340564929/1250000000 and maximum row below 0.994687. The cube of
the latter tilt divided by the H tilt exceeds one by more than
2.61 × 10⁻⁷. Hence τ* ≥ log(7709273/6250000), approximately 0.20984243.
The current lower endpoint plus 0.1 is 3.765627303583, corresponding
to a required rate of about 0.26556000. The width achieved is
1.099853242204.

GPUQ #8276 used 1 CPU, 17 GB, 6 h limit, 6671 s, 17408 MB peak, cap
1.65 billion, and 1,552,285,785 states. The four occupations were
2957/5000, 1183/2000, 603/1000 and 151/250. #8317 independently
checked all four #8266 vectors and 572,645,740 branches (1 CPU, 4 GB,
55 min limit, 770 s, 4096 MB peak). #8265 reached its three-hour
limit after three complete H599 rows and a partial fourth (1 CPU,
3 GB, 10811 s, 2862 MB peak). #8359 checked the hashes of the copied
prefix and snapshot, resumed the fourth row and completed all four
rows and 372 selectors (1 CPU, 3 GB, 1 h limit, 574 s, 2301 MB peak;
cap 27 million, peak 16,169,659 states). The report
`8359/out/check_H599_r13.json` has SHA-256
`664690545d299bf88500c8351542cce19eb86c8d25248747d7631ec43452fce2`.
The raw H599 result still has `verified: false`.

The two tube jobs in Section 6.3 used 1 CPU and 1 GB each, with a
100 min limit. #8344 completed 404 selectors (width 8, cap 1.8 million,
peak 245871 states, 1388 s, 208 MB); #8343 completed 568 selectors
(width 10, cap 500000, peak 85143 states, 1716 s, 214 MB). Both
completion markers and the server SHA-256 hashes were checked.

RMQ #2884 used 1 CPU, 1 GB, 72 s, peak 708 MB. #2885 checked 78 files
from 54 jobs in `jobs_20261220_through_8317_54.json` (1 CPU, 1 GB,
199 s, 792 MB peak). #2888 built, extracted and checked the #2884
archive with all independent input reports (1 CPU, 1 GB, 66 s,
759 MB peak). The ZIP of the same basename is 1,166,248,842 bytes,
SHA-256 `02a35a65e0345f66e18193896f9292e574544538ce4e61a30ae514a97962be40`.
Its reports cover seven vectors, two tables, 695,164,278 states,
1,390,328,556 branches, 16 rows and 1776 selectors. This archive
covers #2884 only. For #2890 the independent H15 and T401 R9 replays
are separate GPUQ jobs #8353 and #8341.

RMQ #2886 used 1 CPU, 1280 MB, 86 s, peak 853 MB. #2889 reproduced
it without optimization (1 CPU, 1088 MB, 27 s, 732 MB peak).
#2890 used 1 CPU, 1088 MB, 100 s, peak 786 MB. #2891 reproduced it
without optimization (1 CPU, 920 MB, 28 s, 762 MB peak). #2887 passed
119 tests in eleven suites (2 CPUs, 352 MB, 98 s, 259 MB peak);
#2892 passed 124 tests in thirteen suites without skips, including
the selector transport and finite locality controls (2 CPUs, 352 MB,
104 s, 258 MB peak).

### Two additional exterior bits and independent replay

The following records use complementary occupations 298597/500000 and
201403/500000. The two tilts are 12340809/10000000 and 5363125053/5000000000,
with maximum rows below 0.999999294 and 0.998054236, respectively. Hence
τ* ≥ log(12340809/10000000). The second tilt is cubed before comparison.
Both records are in `results/followup_a100/bk_v2/cover/`.

| RMQ | Certificate | a* interval | Width |
|---|---|---|---:|
| #2899 | `gates_0597194_h13_t9_h15_t11.json` | (3.665627303583, 4.754513022584) | 1.088885719001 |
| #2900 | `gates_0597194_h13_t9_h14_t11.json` | (3.658210394218, 4.754513022584) | 1.096302628366 |

Their SHA-256 values are
`b8efab3b92269a892350f861d5abe5e334cc4d3c6652de6654f458b4437571e3`
and `500aa0db261a49ed814308f055c67b92378c1e7071559cc7c7574f468819491c`.
The respective source certificates are #2890 and #2876. #2899 used
one CPU, 920 MB, 37 s, peak 832 MB. #2900 used one CPU, 1000 MB, 23 s,
peak 696 MB. #2901 checked #2899 with no optimizer (one CPU, 1000 MB,
24 s, peak 813 MB). All three passed the separate arithmetic check.

GPUQ #8341 completed the second transfer for #8292/#8228 (T at 401/1000,
radius 9, cap 25 million, one CPU, 3 GB, 2 h limit, 4501 s, 3072 MB
peak, 12,728,975 states at peak). Its four upper rows and 568 lower
selectors all had positive slacks. The SHA-256 of
`8341/out/check_T401_r9.json` is
`341d1c6f37a70629cb1fc09544e7c0bedbaea4bd3f883ed4a323635f63320443`.
RMQ #2904 extended the audit to 82 files in 58 jobs (one CPU, 236 MB,
43 s, peak 149 MB), checking the server hashes and matching the previous
index. `jobs_20261220_through_8359_58.json` has SHA-256
`53c710372760d2c0fd2c2b0118a180264ed800dee06e0d059eddd6d49d00c5ae`.
The initial audit attempt #2903 failed to connect. The initial cluster
enumeration test #2905 was stopped for excessive runtime. The replacement
#2906 (one CPU, 220 MB, 4 s, peak 112 MB) passed four tests including
the full 53-site H charge calculation for four entrances by exact
deletion and contraction, and the complete comparison of the 36 laws
in each of the two geometries at both tested occupations.

RMQ #2907 built and extracted `gates_0597194_h13_t9_h14_t11.zip`
(one CPU, 960 MB, 79 s, peak 752 MB). The archive contains the #2900
certificate, #2876, their source data, the audit index and integer reports.
The isolated checks matched seven quotient vectors, two tables,
695,164,278 states, 1,390,328,556 branches, 16 exit rows and 1872
selectors. The size is 1,166,450,279 bytes, SHA-256
`4f938be8baaf5033d2f6ccd7db9ba4e2aff08be86f1d6818218aaa7f6e09ca1d`.
The archive predates the separate limitation in Section 6.7.

### T at 99/250 and the right endpoint

GPUQ #8301 used one CPU, 14 GB, no GPU and a 12 h limit. It completed
in 5246 s, peaking at 8782 MB and 1,137,032,261 logical slots. It
imported the two completed rows and the partial third sweep of #8216
after checking their digests. With cap 2,100,000,000, mask (9,−9,17),
tilt 433/400 and weights (130,115,85,70), all four rows contracted
even before the contact corrections, with maximum below 0.979642.
The SHA-256 of `8301/out/T396_s9.json` is
`710f0f76f29f67325d5a94ae0b62841ac1ff93afa1e3036939f17eec9485cf98`.
The selector tubes are `8231/out/T396_l9.json`, width 8. GPUQ #8390
is the corresponding integer replay (one CPU, 4 GB, 3 h, cap 26 million).

RMQ #2910 (one CPU, 1 GB, 83 s, peak 761 MB) checked
`branches_0584_0604_r13_r9_h15_t11_t401r9.json`, SHA-256
`4d18f12e1d833bc760fe580d50daa41064868034fc2479364def458c3c76a5d2`.
The transported T occupation is 398029/1000000 and its tilt is
433276687/400000000. Cubing the tilt and multiplying by the H15 survival
lower bound at 601971/1000000 gives a product above 1.0000002799.
Hence 0.585053 < p* < 0.601971. The H15/T11 lower bound on a* is unchanged.
RMQ #2911 passed 133 tests in 15 suites without skips (two CPUs, 352 MB,
117 s, peak 261 MB).

RMQ #2912 used the same certificate with the Section 6.6 comparison at
29859/50000 and 20141/50000. The H and T tilts are 6170507/5000000 and
10726308791/10000000000; the maximum rows are below 0.999998949 and
0.999305490. This gives 3.665627303583 < a* < 4.754137544661,
width 1.088510241078. RMQ #2913 reproduced the witness without optimization.
Both ran on one CPU, with 1 GB and 780 MB requested, 36 s and 23 s runtime,
624 MB and 781 MB peak. The file `gates_0597180_h13_t9_h15_t11_t396.json`
has SHA-256 `7a297acf52558210608927868076abb0e14f7f63a5cae08e6dfda64462e32e47`.

### Five-contact comparison with missing intermediate parents

The Section 6.8 test uses 77 profiles in each of the four H entrance
rows. For d = 1 and d = 2 the two encodings agree on 506 and 579 distinct
interior distributions. With two central types per geometry the witness
has 2170 price vectors and 75,950 nonzero-law inequalities. RMQ #2914
explored the prices and #2915 proposed the witness (one CPU, 174 and
220 MB requested, 7 and 44 s, peaks 129 and 150 MB).

RMQ #2916 gave 0.585053 < p* < 0.601971 and
3.665627303583 < a* < 4.715636732797, width 1.050009429214.
Its parent is #2910. The occupations are 14933/25000 and 10067/25000,
the tilts 6181113/5000000 and 1073245151/1000000000, and the respective
row maxima are below 0.999999238 and 0.999928405. The T tilt cubed exceeds
the H tilt. The H exponent for selector transport is 2108645/2097152.
The SHA-256 of `rim_h13_t9_h15_t11_t396.json` is
`476b7eb970ed1ad897807e7fbdc2b9bbf7d02bf38826a2989014d7bb94aa6435`.
RMQ #2917 reproduced the result without an optimizer. The two checks
each used one CPU and 23 s, with 950 and 800 MB requested and peaks
626 and 827 MB. The wider H15 quotient and T396 exit still require
their own independent finite transfer reports for full replay coverage.

RMQ #2918 used #2876 as parent, retaining the same upper rate comparison.
The result `rim_h13_t9_h14_t11.json`, SHA-256
`c8bc640112a2c03adc3f7105ca1fb4df340bcd55165fb58b9f46e11f742ddd50`,
gives 0.585053 < p* < 0.603532 and 3.658210394218 < a* < 4.715636732797,
width 1.057426338579. Its inputs have the integer reports used for #2900.
It used one CPU, 810 MB, 38 s, peak 674 MB.

RMQ #2919 assembled `rim_h13_t9_h14_t11.zip`, 1,166,540,528 bytes,
SHA-256 `04eecbec7c93ad33db34b528e3db5282bbeca075d501205d98429b4328c829ba`.
Verification after extraction covered seven vectors, two tables,
695,164,278 states, 1,390,328,556 branches, sixteen exit rows and
1872 selectors. The job took 80 s, with one CPU and 960 MB requested,
peak 797 MB. RMQ #2920 ran 137 tests in sixteen suites without skips
(two CPUs, 352 MB, 116 s, peak 265 MB).

### Two-occupation T interpolation

The exploratory #2921 used floating-point arithmetic (one CPU, 190 MB,
11 s, peak 161 MB). The rational certificate #2922 uses H at 2981/5000
with exponent 4232649/4194304 and tilt 6189251/5000000 and T at
2019/5000 with tilt 5368579557/5000000000. The row maxima are below
0.999999268 and 0.997343141 respectively. The four T cutoffs are
187, 187, 188, 189. The cube of the primitive T tilt exceeds the H
tilt, so the upper endpoint is 1/log(6189251/5000000), rounded up.

| RMQ | Parent | Certificate under `bk_v2/cover/` | Interval for a* | Full width |
|---|---|---|---|---|
| #2922 | #2910 | `rim_interpolated_h13_t9_h15_t11_t396.json` | (3.665627303583, 4.686559056276) | 1.020931752693 |
| #2924 | #2876 | `rim_interpolated_h13_t9_h14_t11.json` | (3.658210394218, 4.686559056276) | 1.028348662058 |

SHA-256 in table order:
`60befd0c33010b85a369273348cba77c7a72c1e6f1841526a15e0534e7a6fdcd`,
`680983395e2f69dfd6ff049473bd43484f4202469a936b60bcf358f676c96984`.
The p* intervals are inherited unchanged from the parents. RMQ #2923
reproduced #2922 without any LP calls. Each run included the separate
standard-library arithmetic check. #2922, #2923 and #2924 used one CPU
each, with 880, 990 and 820 MB requested, 53, 26 and 42 s elapsed, and
900, 653 and 869 MB peak, respectively.

GPUQ #8403 (`8403/out/check_T402_T404.json`, SHA-256
`1792826e5440b03dc2c6c5903178b9d947b9e72741483bb36cba18b428ce1ff7`)
independently certified 1136 lower and 1136 upper endpoints with strictly
positive integer slacks. The maximum number of states was 8625 at a cap
of 500,000 (one CPU, 1 GB, 1 h limit, 255 s elapsed, 205 MB peak).
RMQ #2931 verified 84 source digests for 60 jobs, including #8380 and
#8403, in `jobs_20261220_through_8403_60.json`, SHA-256
`a35a32234e7d9d770f5c0939bdfbdb5511e983af5517737d80be388b60b7426e`
(one CPU, 280 MB, 47 s, peak 141 MB). RMQ #2930 passed 141 tests in
17 suites without skips (two CPUs, 330 MB, 122 s, peak 270 MB).

RMQ #2932 assembled and checked `rim_interpolated_h13_t9_h14_t11.zip`
(1,167,019,758 bytes, SHA-256
`5bbe04afab73a9ad27734e24b8790b814e2b07224e5ea6449b77397781290081`).
The isolated checks covered seven quotient vectors, two transition
tables, 695,164,278 states, 1,390,328,556 branches, 16 exit rows and
3008 selector probabilities (one CPU, 1 GB, 87 s, peak 782 MB).
GPUQ #8390 independently checked four rows of #8301 and 584 tubes of
#8231 with positive integer slacks, peak 12,319,660 states at a cap of
26 million, 1 CPU, 4 GB, 3 h limit, 2066 s elapsed, peak 3251 MB.
`8390/out/check_T396_r9.json` has SHA-256
`fad8b50dcf6412da7c1ef4875abc0593a6da3f96214a7b42fba9d1419e827ea7`.
RMQ #2934 extended the audit to 90 files from 63 jobs, including #8276,
#8301 and #8390, in `jobs_20261220_through_8403_63.json`, SHA-256
`3b9d1794b4edc70fd2caa3f90508b808a13fc1871bf2e392972c41fdca68e89c`
(one CPU, 1 GB, 59 s, peak 766 MB).

### Two-neighbour and reflection comparison

After the exploratory #2933 (1 CPU, 320 MB, 8 s, peak 137 MB), three
plane certificates used Section 6.10. Files are in `bk_v2/cover/`.

| RMQ | Parent | File | H occupation | a* interval | Full width |
|---|---|---|---|---|---|
| #2935 | #2910 | `rim_neighbours_h13_t9_h15_t11_t396.json` | 2981/5000 | (3.665627303583, 4.681504640589) | 1.015877337006 |
| #2936 | #2876 | `rim_neighbours_h13_t9_h14_t11.json` | 3279/5500 | (3.658210394218, 4.681030301556) | 1.022819907338 |
| #2937 | #2910 | `rim_neighbours_h13_t9_h15_t11_t396_3279.json` | 3279/5500 | (3.665627303583, 4.681030301556) | 1.015402997973 |

SHA-256 in table order:
`3fcf380438064d8d46dd1fe7d57342b374d6aaf1205f2a3c83a076fe03466b46`,
`e585eb2b526f1e6aea672c0a25d817b11433f34904897459326e680be9720aeb`,
`f22a47bcadf13393e3c24f0b6d7b3cb0f1a6d989979ad1139ea6651d01aa1205`.
The runs used one CPU each, with requests 1050 MB, 1040 MB and 1 GB,
elapsed times 68, 67 and 27 s, and peaks 777, 683 and 861 MB.
Each passed the separate arithmetic check. #2937 checked the upper
witness from #2936 against a different signed parent without an optimizer.
The H exponent is 4232899/4194304, the tilt is 6190811/5000000 and the
largest H row is below 0.999999888. T uses 2221/5500 with primitive
tilt 10738060729/10000000000, all rows below 0.999961073. Its cube
exceeds the H tilt.

RMQ #2938 assembled `rim_neighbours_h13_t9_h14_t11.zip` from #2936
and the #2934 audit. It verified the checksums in an isolated extraction,
rechecked both certificates, ran the separate arithmetic checker and
confirmed integer replay coverage for all seven quotient vectors, both
tables, 16 exit rows and 3008 selector probabilities. The archive has
1,167,034,660 bytes, SHA-256
`04c4459dd85e0fc5d07f554ec455604253b23d90adcb93a3d171130b5852ca83`.
The job used one CPU, 1 GB, 86 s, peak 795 MB. RMQ #2940 passed 145
tests in 17 suites without skips (two CPUs, 360 MB, 120 s, 269 MB peak).

### Separate contact envelopes, endpoint restrictions and hexagon turns

These are plane comparisons using the same masks and finite sweeps
as #2936 and #2937. The parent #2876 uses H14/T11; #2910 uses H15/T11.
The upper comparison uses H #8214/#8227 at 599/1000, mask (13,−11,21),
and T #8292/#8228 at 401/1000, mask (9,−10,15). The two additional
T inputs are #8281 and #8343, checked together in #8403. All filenames
in this table have extension `.json` under `results/followup_a100/bk_v2/cover/`.

| RMQ | Parent | Filename stem | Upper a* | Requested MB | Seconds | Peak MB |
|---|---|---|---:|---:|---:|---:|
| #2948 | #2876 | `rim_by_contact_h13_t9_h14_t11` | 4.678555907208 | 1030 | 67 | 640 |
| #2949 | #2876 | `rim_by_contact_h13_t9_h14_t11_2981` | 4.677702303183 | 850 | 64 | 638 |
| #2950 | #2910 | `rim_by_contact_h13_t9_h15_t11_t396_2981` | 4.677702303183 | 1030 | 28 | 656 |
| #2951 | #2876 | `rim_endpoint_h13_t9_h14_t11_5961` | 4.669091918235 | 860 | 82 | 836 |
| #2952 | #2910 | `rim_endpoint_h13_t9_h15_t11_t396_5961` | 4.669091918235 | 980 | 29 | 717 |
| #2955 | #2876 | `rim_hex_h13_t9_h14_t11_15499` | 4.666380134067 | 1010 | 76 | 645 |
| #2956 | #2876 | `rim_hex_words_h13_t9_h14_t11_4769` | 4.665487521209 | 940 | 79 | 643 |
| #2958 | #2910 | `rim_hex_words_h13_t9_h15_t11_t396_4769` | 4.665487521209 | 1024 | 29 | 864 |

All used one CPU. The two final SHA-256 digests are
`1fafd0af4302de02e612f16d169284a8ab2956cfe84bbe34faaad327ca9ad2c1`
and `6d28fa93303fa4fb2438e03c9e13beea3216ab209fc6beb811967bb31f608bf2`.
H uses 4769/8000 with e = 4233679/4194304 and η = 4085/4194304.
The largest H row at tilt 12390437/10000000 is below 0.999999755.
T uses 3231/8000, with cutoffs 185,185,186,187. Its maximum at
primitive tilt 429624349/400000000 is below 0.999789714. Cubing this
tilt gives a larger value than the H tilt. The exact common upper
endpoint is therefore 1/log(12390437/10000000).

RMQ #2957 passed 151 tests in 17 suites without skips (2 CPUs, 365 MB,
135 s, peak 272 MB). After strengthening the locality statement,
#2959 passed all five locality tests (1 CPU, 140 MB, 6 s, peak 53 MB).
The tests include a rejected turn without a detour and an independent
check of all 4096 words used in Section 6.11.

RMQ #2960 (one CPU, 1 GB, 89 s, peak 727 MB) assembled
`rim_hex_words_h13_t9_h14_t11_4769.zip` for #2956, 1,167,078,629 bytes,
SHA-256 `0cacb5e688491ed28c55add22258304398fcc11ab32a622dd43130393b302dfb`.
Verification after a clean extraction matched 19 jobs, seven quotient
vectors on two tables (695,164,278 states, 1,390,328,556 branches),
16 exit rows and 3008 selector inputs. The archive includes the reports
of the independent recomputations. Its isolated test checks those
reports and the arithmetic without regenerating the large tables.

### Additional inner hexagons

RMQ #2961 failed on the initial nine-element array, before producing a
bound. After extending the array, #2962 and #2963 checked the enumeration
and its agreement with the second implementation at 4769/8000. These
one-CPU runs took 8 s and 12 s (195 and 245 MB requested, 961 and
980 MB peak). The two plane comparisons below reuse the same finite
inputs as #2956 and #2958 respectively. The reported RAM peaks exceeded
the requests; allow 2 GB for a new check.

| RMQ | Parent | Filename stem | Requested MB | Seconds | Peak GB |
|---|---|---|---:|---:|---:|
| #2964 | #2876 | `rim_faces_h13_t9_h14_t11_2981` | 1400 | 95 | 1.5 |
| #2965 | #2910 | `rim_faces_h13_t9_h15_t11_t396_2981` | 1300 | 39 | 1.6 |

SHA-256, in table order:
`1f46ee99b449374417030c42b4f016143470a990dca4b660d88090d52ee0d988`
and `d1610fd80c6a67e7cb11233686be3877aed872044a0513cac711e262a99a7c01`.
Both use one CPU, with H occupation 2981/5000, e = 4232649/4194304,
η = 1989/2097152, and T occupation 2019/5000. The maximum H row at
tilt 12395767/10000000 is below 0.999999429; the maximum T row at
primitive tilt 5371074203/5000000000 is below 0.998872078. The exact
common endpoint is 1/log(12395767/10000000), rounded up to 4.656144857707.

RMQ #2966 (one CPU, 2 GB, 96 s, peak 1.6 GB) packed #2964 into
`rim_faces_h13_t9_h14_t11_2981.zip`, 1,167,243,506 bytes, SHA-256
`4764530cef61dff02cd3446ef4942391e1d55f55f53f3d2d106b39f51720eff4`.
The isolated verification matched the same 19 jobs and the same counts
as #2960. RMQ #2967 (one CPU, 1350 MB, 71 s, peak 1011 MB) passed all
15 tests in the rim and direct-price suites. These include deleting a
required site from either inner path and changing a price offer after
forming the bracket.

### Height pilots

RMQ #2968 and #2969 used independent blocks with splitting at
successive cluster heights. They sampled selector probabilities and
used them to choose trial multipliers, with no interval assertions.
They took 49 s and 65 s on one CPU (200 and 190 MB requested; 125 and
122 MB peak). At occupation 101/250, T radius 9, macroscopic rate
0.24, the observed mean charge dropped from about 1.07 on
(9,−10,15) to 0.98 on (9,−14,36). At H occupation 149/250, radius
14 and the same rate, raising the top from 24 to 54 left the mean
near 1.20. At rate 0.26556 none of the twelve trial masks gave a mean
below one. These are Level D diagnostics of a sufficient test. They
neither exclude other tests nor bound the physical coefficient.

RMQ #2970 proposed H prices on (14,−11,36) from 320,000 trials per
entrance. At 119/200 the four means lay between 0.9763 and 0.9770.
With the prices held fixed, #2973 used 24 new blocks of 60,000 trials
per entrance. The largest mean was 0.98561 (estimated standard error
0.00307). On T at 81/200, (9,−15,32), #2971 used the same numbers of
training and validation trials. The largest validation mean for the
chosen tilt was 0.98306 (estimated standard error 0.00170). All are
Level D diagnostics. The following are one-CPU RMQ jobs.

| Job | Work | Requested MB | Seconds | Peak MB |
|---|---|---:|---:|---:|
| #2970 | H pilots | 1850 | 90 | ≈1024 |
| #2971 | T proposal and validation | 225 | 36 | 122 |
| #2972 | 500 rational H prices, both implementations | 2048 | 20 | 1001 |
| #2973 | independent H sample | 1350 | 42 | 1001 |
| #2974 | recheck and package both H inputs | 1300 | 22 | ≈1024 |
| #2976 | two tests of direct H summation | 1350 | 34 | 1005 |

The plans in `results/followup_a100/bk_v2/cover/` are
`plan_H595r14_long_12661743.json` (SHA-256
`eddda15b0ece47db29ec8ffddb58b36786f4921be2a465aa0abc267a1214ef9f`)
and `plan_T405r9_long_10817.json` (SHA-256
`b3a28bdb51c60e170f2a9a285607d8a3deeeab9037b6fd9f02dd512a67228483`).
The H mask has 1,389 sites, 436 profiled contacts and two zero prices.
T has 816 sites and 230 selectors per entrance. The four A100-server
jobs are CPU-only, one thread each, with atomic sweep checkpoints:

| Job | Plan | Engine | Cap | GB | Limit |
|---|---|---|---:|---:|---:|
| #8444 | T | pair | 2,050,000,000 | 16 | 24 h |
| #8445 | T | integer | 29,000,000 | 4 | 8 h |
| #8449 | H | integer | 85,000,000 | 11 | 30 h |
| #8450 | H | pair | 250,000,000 | 10 | 16 h |

Conditional on four successful sweeps and Section 6.16, the smaller
rate factor would be (10817/10000)³ = 1265670008513/10¹², giving
an upper endpoint of 4.244452754536. This is a target for the jobs.

GPUQ #8445 completed with exit code zero in 3 h 21 min, peak 3248 MB.
The integer sweep reached 12,825,071 states and its largest of four
rows is below 0.983252579. The output
`8445/out/priced_T405r9_long_10817_integer.json` has SHA-256
`b25a77371f72763e59f712ba141f27b1db721cfe0dc1dca3db7d93fc60e215c2`.
RMQ #3074 (one CPU, 210 MB, 32 s requested; 16 s, 120 MB) proposed
`offer_T405_long_8445.json` at 541/500. The largest comparison against
the integer rows alone is below 0.999627985. The proposal hash is
`d4d8788d08cfe75898ccd13c2a011e19e91b5e6a16878e29dd09bae7ccbcbef7`.
An independent sweep of the original charges and both H sweeps are
still needed for this route to a plane bracket.

**Exploratory calculations.** #2939 tested a transverse quotient with
additional exits at collisions. At rate 0.26556, the estimates from
32,000 trials per entrance exceeded one on both H14 and T11. #2944 and
#2945 used resampled populations and finite memory for a cluster
exploration. At rate 0.255 the latter estimated logarithmic growth
times 1000 of −0.229 ± 0.115 on H and +0.191 ± 0.111 on T, using five
seeds. These are diagnostics only. #2946 and #2947 explored individual
contact prices and complementary occupations, #2953 searched for
five-bit payments, and #2954 sampled local entropy deficits. The
certificate uses the inequalities in Sections 6.11–6.13 independently
of all these estimates.

### Complementary H598 and T404 inputs

GPUQ #8274 and #8345 completed with code zero. The raw four-row maxima
were 1.1594372970 and 1.1823631902 respectively. Both raw verdicts
remain false. #8293 at T occupation 201/500 also had a false raw
verdict (maximum 1.0540091313). These three runs used one CPU each
and no GPU, the paired frontier without pruning, and the following
resources. The count is in logical mass slots.

| Job | File in `results/followup_a100/<job>/out/` | Mask | q | Cap | Peak | GB / limit | Seconds | Peak MB |
|---|---|---|---|---:|---:|---|---:|---:|
| #8274 | `H598_i14c.json` | (14,−11,24) | 1237/1000 | 210000000 | 186975191 | 8 / 10 h | 22054 | 7840 |
| #8345 | `T404_s9.json` | (9,−10,15) | 43/40 | 1500000000 | 1194521971 | 14 / 8 h | 9406 | 9468 |
| #8293 | `T402_s9.json` | (9,−10,15) | 1073/1000 | 2100000000 | 1194521971 | 14 / 12 h | 17900 | 8960 |

The entrance weights are (110,80,110,74), (132,117,85,69) and
(125,111,83,68), in table order. The corresponding tube jobs are
#8310, #8343 and #8281. Independent checks #8446, #8447 and #8451
request one CPU each, 11/4/4 GB, 18/3/3 h and caps 85/26/26 million.

RMQ #2975 combined the first two pairs with the signs and lower rate
comparison used in #2910. It gave the intermediate upper endpoint
4.549245972466. The file is `branches_0584_0604_h598_t404_h15_t11.json`,
SHA-256 `deab1001479af98f8eef07b23b5aeb9e3427fb9eaa728f3183edbb088879b89b`.
RMQ #2977 applied Section 6.15 at H occupation 149/250 with exponent
65963/65536 and entropy increment 2835/4194304. The T occupation is
101/250. The H tilt 1563567/1250000 has maximum row below 0.999999308;
the T tilt 43099459/40000000 has maximum row below 0.999999172.
The H comparison uses 340 contact envelopes. The smaller factor is
1563567/1250000, giving 1/log(1563567/1250000) < 4.467752246091.
The result is `rim_down_h598_t404_h15_t11_596.json`, SHA-256
`f862574c3284ba7f1309bd80d1b311eab5244853ca39a98d7baca7f2835c0334`.
Both comparisons passed independent arithmetic checks. The jobs used
one CPU each (1050 MB / 130 s and 2 GB / 145 s requested), took
87 and 111 s and peaked at 752 MB and 1.7 GB. RMQ #2978 (2 CPUs,
1500 MB / 275 s) passed 156 tests across eighteen suites in 172 s
with 1.1 GB peak and no skips.

### Exterior faces, endpoint payments and full-mask interpolation

The next table records Level C plane comparisons. Every line passed
the separate rational checker. The lower endpoint uses H14 or H15
with T11. The labels H599, H598, T401, T402 and T404 specify thousandths
of occupation in the finite inputs; the comparison occupations are
listed separately. Q is the H factor and is smaller than the cube of
the T factor in these rows. The reported upper endpoint rounds
1/log Q up. Resource columns give requested MB / seconds and measured
seconds / peak MB for each single-CPU local calculation.

| RMQ | H input, T input | s_H | Q | Upper a* | Request | Measured |
|---|---|---|---|---:|---:|---:|
| #2981 | H599, T401, inner faces | 3279/5500 | 1239607/1000000 | 4.655614989994 | 2048 / 156 | 86 / 1285 |
| #2992 | H598, T404 | 1491/2500 | 12513893/10000000 | 4.459221827512 | 2048 / 110 | 45 / 1548 |
| #2993 | H599, T401 | 1491/2500 | 6202837/5000000 | 4.638889032454 | 2048 / 191 | 150 / 1331 |
| #2995 | H598, T404 | 23849/40000 | 6257447/5000000 | 4.457631862575 | 2048 / 180 | 104 / 1787 |
| #2999 | H598, T404 | 59627/100000 | 2503199/2000000 | 4.455884515544 | 2048 / 230 | 160 / 1740 |
| #3000 | H599, T401 | 3727/6250 | 775437/625000 | 4.636604033691 | 2048 / 200 | 105 / 1572 |
| #3003 | H599, T401, ends | 1491/2500 | 12407021/10000000 | 4.636553784821 | 1900 / 168 | 150 / 1329 |
| #3005 | H598, T404, ends | 5963/10000 | 12516719/10000000 | 4.454736318159 | 2090 / 155 | 103 / 1810 |
| #3006 | H599 width 9, T401, ends | 373/625 | 6220607/5000000 | 4.578134560566 | 1900 / 180 | 151 / 1738 |
| #3009 | H599 width 9, T401, ends | 9547/16000 | 155541/125000 | 4.574656968896 | 2050 / 180 | 101 / 1766 |
| #3013 | H598, T402–404, ends | 477/800 | 3129397/2500000 | 4.453359032863 | 2190 / 161 | 121 / 1624 |
| #3019 | H598, T402–404, joint search | 2981/5000 | 12518769/10000000 | 4.451488773877 | 2180 / 185 | 126 / 1768 |
| #3026, #3028 | H598, T402–404, second detour | 11923/20000 | 6259801/5000000 | 4.450170666240 | 2190 / 163; 2020 / 76 | 127 / 1600; 47 / 1690 |
| #3027, #3029 | H599 width 9, T401, second detour | 179/300 | 12443663/10000000 | 4.574012928456 | 2080 / 173; 1920 / 71 | 110 / 1565; 46 / 1542 |

**Independent inputs.** #8407 at H occupation 599/1000 on
(13,−11,21) used width 9 for the 372 selectors. Its maximum frontier
was 1,178,736 states. #8526 reused the same four authenticated integer
rows as #8359 for #8214 and checked the new tube probabilities by
integer elimination. The smallest new slack was 1660712416149237661696
in the report units. Both jobs used one CPU, 1 GB, no GPU, limits 4 h
and 3 h; elapsed 9537 and 269 s, peak 357 and 204 MB. Files:

* `8407/out/H599_l13_w9.json`, SHA-256 `44b850ae3722cfbb10133c52e741d6a6af98c3e71fdf70f4daf7016c671feb53`;
* `8526/out/check_H599_r13_w9.json`, SHA-256 `f983606d75bbb984b3a3fc668dd702f4af1f967a104cc0c4233e9da0e60a2b3b`.

RMQ #2987 checked 93 files from 66 jobs (450 MB / 180 s, 95 s /
142 MB). #3007 extended this index to 95 files from 68 jobs (195 MB /
110 s, 37 s / 141 MB). `jobs_20261220_through_8526_68.json` has
SHA-256 `c26b609ac3bf40e376b6eea8662188088093ae9dca9f2db933162d259bd702b5`.
The index covers more jobs than any one certificate. Only exact source
digest matches are counted towards independent coverage.

**Using the same upper comparison with different sign probes.**
#3001, #3011 and #3014 built three parents with the new width-9 tubes
and T401. They used 1050 / 125, 1060 / 112 and 1050 / 110 MB / s and
ran for 77, 77 and 74 s (842, 769 and 774 MB peak). The unmodified
upper endpoint was 4.740555791702 in all three. #3009 used the first
parent. #3012 and #3015 checked its prices again with the other two
parents (2040 / 72 and 2020 / 68 MB / s; 49 / 1549 and 47 / 1536 s / MB).
#3012 uses H15. #3015 uses H14 and T396 for the right sign, giving
0.585053 < p* < 0.602531. The two sign products exceed 1 by more
than 0.00173563 and 0.00000017305, respectively. At 9547/16000 the
H strong and auxiliary maxima are below 0.999999809 and 0.91925136,
with A = 61667287/50000000. The complementary T occupation is
6453/16000 and the T factor 2151171231/2000000000 gives maximum
below 0.999705225. This T comparison uses the two tube sweeps
#8281 and #8343 and their joint independent check #8403.

**Full masks.** #3013 uses #2975 and adds T402 (#8293, #8281)
to T404 (#8345, #8343) on (9,−10,15), with 398 vertices per row.
At 323/800 the relative weights a/d and b/d of Section 6.19 are
1/8 and 7/8. The T tilt 17243559/16000000 gives maximum below
0.997798709. At 477/800 the H exponent is 4218211/4194304, with
entropy increment 155/262144. The maxima for Q and A = 310945927/250000000
are below 0.999526448 and 0.999999682. Both must be checked.

**Left sign and joint search.** GPUQ #8307 evaluated H at 293/500 on
(14,−10,26), q = 1299/1000, factors (118,81,120,74), with the paired
frontier and clique reduction, cap 330,000,000. The peak was 186,975,191
slots. The raw maximum is 1.1853094841 rounded up; its verdict remains
false. #8308 supplied 412 width-8 selector bounds. Both used one CPU
and no GPU (8 GB / 10 h and 1 GB / 55 min requested; 24,279 s /
4,740 MB and 3,221 s / 208 MB measured). The files are
`8307/out/H586_s14.json` and `8308/out/H586_l14.json`, with respective
SHA-256 digests `a7f254cdab231a03860fc8a12265a6a8873088ae0933de00ef8b96cbd416c494`
and `6eb8c56f6cb2cfa5384d61a2d70d6f6ca52e2731a8eec54699147476968fa5e2`.
The independent integer replay #8544 was submitted for this pair
(one CPU, 11 GB, 18 h, cap 85,000,000).

RMQ #3016 used the refined H row at 293217/500000 with factor
6457377063/5000000000 against T11 at 206783/500000. The opposite
comparison uses T396 transported to 398029/1000000 with primitive
factor 433276687/400000000 against H15 at 601971/1000000. The exact
sign products exceed one by more than 3.94242 × 10⁻⁸ and 2.79907 × 10⁻⁷.
The two survival bounds for the lower endpoint use the H15 and T11
secants at 591283/1000000 and 408717/1000000. #3017 rechecked the #3013
upper witness using #3016 as parent. Requests were 1030 / 119 and
2030 / 71 MB / s on one CPU, with 79 / 806 and 47 / 1730 s / MB measured.

At 2981/5000 the #3019 H exponent is 4218895/4194304 with increment
2551/4194304. The strong and auxiliary maxima are below 0.999999943
and 0.999999940, with A = 310945927/250000000. The T comparison at
2019/5000 uses weights 1/10 and 9/10 in Section 6.19, tilt
10777563/10000000 and maximum below 0.999735537. The smaller factor
per B is the H factor. This improves the upper endpoint by
0.001870258986 over #3017.

GPUQ #8408 evaluated 404 width-9 H selector bounds at 149/250 on
(14,−11,24), peak 1,178,736 of 2,500,000 states. It used one CPU,
1 GB, no GPU, limit 5 h; elapsed 11,280 s, peak 360 MB. The file
`8408/out/H596_l14_w9.json` has SHA-256
`28b593b206b25f5cfd5b34221a595bfd264740d6582bb54d0243323186f8a726`.
It is separate from the inputs of #3019. RMQ #3021 extended the index
with #8307 and #8408: 97 files from 70 jobs, `jobs_20261220_through_8526_70.json`,
SHA-256 `a2c6b321f1b5698ce981c186452ad1b4db29e0e65d2d77d59986fea90355c0c5`
(one CPU, 220 MB, 94 s requested; 65 s, 142 MB measured).

**H15 replay.** GPUQ #8353 independently checked all four vectors of
#8276 at 2957/5000, 1183/2000, 603/1000 and 151/250, both inequalities
per vector, over 1,552,285,785 states and 3,104,571,570 branches.
The smallest integer cross-product slack was 50459883763096421376.
It used one CPU, 10 GB, no GPU, 4 h requested; 6117 s, 10240 MB peak.
`8353/out/replay_graph_H15.json` has SHA-256
`c9cdf0645c83369df000b6ea5a1a80f3f8233c492eabec8fb9e991a5b2bbf1f9`.
RMQ #3022 checked 98 files from 71 jobs, including this report, in
`jobs_20261220_through_8526_71.json`, SHA-256
`64454b56fc1ef450b9ced42818087db1d1a7fa3111c3d2a3a0ef5370098d6232`
(one CPU, 195 MB / 82 s requested; 50 s, 345 MB peak).

**Second detour.** #3026 uses #3016 as parent. The H exponent and
entropy increment are 4219579/4194304 and 1311/2097152, respectively.
At A = 310945927/250000000 the strong and auxiliary row maxima are
below 0.999999653 and 0.999999637. At the complementary T occupation
8077/20000 the tilt 215556033/200000000 uses A = 43099459/40000000
and the maximum is below 0.999756639. The T mask weights in Section
6.19 are 3/40 and 37/40. #3027 instead uses the H15 parent of #3012.
At H occupation 179/300 the exponent and increment are 2113123/2097152
and 1657/2097152. At A = 61667287/50000000 the two maxima are below
0.999999690 and 0.958535213. At 121/300, T first contracts with the
finite-length tilt 2151/2000 (maximum below 0.999172257), then with
1344495757/1250000000 (maximum below 0.999070798). In each comparison
the H tilt is smaller than the cube of the final T tilt. #3026 and
#3027 saved their certificates after arithmetic verification and then
failed while printing a diagnostic that expected two T row vectors.
#3028 and #3029 rechecked the saved files after the printing fix and
exited successfully.

**Independent T404 inputs.** GPUQ #8447 replayed #8345/#8343 at
101/250 on (9,−10,15), including all four upper sums and 568 tube
lower bounds. The minimum integer slack was 12310906397712745234432;
peak 12,728,975 states. One CPU, 4 GB, no GPU, 3 h limit; measured
2404 s and 2777 MB. `8447/out/check_T404_r9.json` has SHA-256
`736be69f42e40ce218ca64997e05035ebf55093ef662fb6635c7d8ce54f9ac5d`.
RMQ #3035 added this report to `jobs_20261220_through_8526_72.json`
(99 files from 72 jobs), SHA-256
`fbcb8f4cfb9285b701a694e8fcf434ca4e4c0303f61419a5371fb593d7ede9f8`.
One CPU, 425 MB and 78 s requested; 47 s and 142 MB measured.

**Independent T402 inputs.** GPUQ #8451 replayed #8293/#8281 at
201/500 on (9,−10,15), with four upper rows and 568 lower bounds.
The minimum integer slack was 11238680011360740311040; peak 12,728,975
of 26 million states. One CPU, 4 GB, no GPU, 3 h limit; measured
2356 s and 3365 MB. `8451/out/check_T402_r9.json` has SHA-256
`fe113758b341aa14e0b421094510299824edd618f543ad2fb5c47bc76e6f95d6`.
RMQ #3047 checked 100 files from 73 jobs, producing
`jobs_20261220_through_8526_73.json`, SHA-256
`9a4d6217bc8d93f25a4dc8f656c32850cb26e14a0004aa8d9e4861e2497235b7`.
One CPU, 365 MB and 74 s requested; 42 s and 142 MB measured.

RMQ #3034 paired H584 with #8232, H599 with #8407, T396 with #8231
and T404 with #8343. #3033 rejected the wrong H584 tube input, #8227.
The parent upper endpoint was 4.710301635855. #3036 uses H at 149/250,
exponent 4235395/4194304 and increment 4263/4194304, with tilts
389247/312500 and 61667287/50000000. Their maxima are below
0.999999917 and 0.965681663. At 101/250 the original T comparison
already suffices: tilt 43099459/40000000 and maximum below 0.999999172.
The upper endpoint is 4.553534287457. Each job used one CPU: #3034
requested 1010 MB and 115 s, measured 82 s and 754 MB; #3036 requested
2030 MB and 240 s, measured 169 s and 1685 MB.

**H reaches and the triangular pair.** #3037 and #3041 use #3016 as
parent. Section 6.21 with #8408 and exponent 4167153/4194304 improved
376 of the 404 lower bounds at 299/500. After reflection, the four
remaining budgets fell from approximately (0.40135,0.41760,0.41517,0.39059)
to (0.34900,0.36342,0.36471,0.32993). Both checks use the same H and
T anchors as #3026. Each job used one CPU.

| RMQ | H occupation | H tilt | H maximum < | Auxiliary maximum < | T tilt | T maximum < | Upper a* | MB / s requested | s / MB measured |
|---|---|---|---|---|---|---|---|---|---|
| #3037 | 5963/10000 | 12522539/10000000 | 0.999998942 | 0.990235228 | 215572889/200000000 | 0.997442246 | 4.445530188240 | 2210 / 248 | 130 / 1812 |
| #3041 | 2981/5000 | 12524249/10000000 | 0.999999975 | 0.990085423 | 431165429/400000000 | 0.998960021 | 4.442833332895 | 2220 / 245 | 126 / 1579 |
| #3043 | 3279/5500 | 156557/125000 | 0.999999907 | 0.910158430 | 215584499/200000000 | 0.999611478 | 4.442343243351 | 2150 / 338 | 259 / 1596 |
| #3045 | 5957/10000 | 12461411/10000000 | 0.999999057 | 0.906524279 | 86088623/80000000 | 0.998861695 | 4.544387516461 | 2170 / 228 | 113 / 1585 |

#3037 uses the original second detour with H exponent 4217527/4194304
and increment 2409/4194304. #3041 adds Section 6.22 with the H exponent
and increment of #3019. Each T occupation is the complement of the H
occupation, and the comparison cubes the T tilt. #3039, #3040 and #3042
tested only the T side (one CPU, 340/210/190 MB, limits 165/99/49 s,
elapsed 9/16/11 s, peak 154/158/155 MB). #3030 and #3032 tried split
envelopes before the two-stage search. They failed the auxiliary and
strong inequalities, respectively, with maxima above 1.05092 and
1.00045. These trials do not give bounds on either plane constant.

#3043 uses the two-stage split search with the #3041 inputs. Its H
exponent and increment are 527393/524288 and 2577/4194304. The T
occupation is 2221/5500, with the two mask weights 1/11 and 10/11.
#3044 tested four T occupations above 101/250 (one CPU, 220 MB, 56 s
requested; 9 s and 135 MB measured). #3045 uses the #3034 parent,
the H extension of Section 6.13 with exponent 1059879/1048576 and
increment 2345/2097152, anchor 61667287/50000000 and the single T
tube family at 101/250 transported to 4043/10000. The T comparison
uses a length cutoff and requires no auxiliary tilt.

**Two successive triangular contacts and upward transport.** The first four
comparisons below use Section 6.23 with the same four entrance classes
on each lattice. #3051 and #3054 start from #3016, lift H reaches using
#8408 and use H anchor 310945927/250000000 and T anchor 1077/1000.
#3052 and #3055 start from #3034 and use anchors 61667287/50000000
and 2151/2000. In each row the T occupation is one minus the stated
H occupation. Both arithmetic checks establish Q < Q_T³, so the
reported upper endpoint rounds 1/log Q upwards. The T columns bound
the initial finite-length comparison and the unrestricted comparison,
in that order. All maxima in the table are rounded up.

| RMQ | H occupation | Q | H maximum < | H auxiliary < | Q_T | T initial < | T final < | Upper a* |
|---|---|---|---|---|---|---|---|---|
| #3051 | 59593/100000 | 391527/312500 | 0.999999920 | 0.989687123 | 215609181/200000000 | 0.996752610 | 0.997930194 | 4.435573113036 |
| #3052 | 11911/20000 | 1246409/1000000 | 0.999999602 | 0.904656531 | 215236973/200000000 | 0.999783495 | 0.993792450 | 4.539952599513 |
| #3054 | 59589/100000 | 3132387/2500000 | 0.999999325 | 0.989628596 | 107806547/100000000 | 0.996522273 | 0.998102081 | 4.434499304417 |
| #3055 | 5953/10000 | 12468673/10000000 | 0.999999093 | 0.962552169 | 430526707/400000000 | 0.998206759 | 0.994876516 | 4.532387966820 |
| #3067 | 5953/10000 | 1558753/1250000 | 0.999999841 | 0.900378510 | 43054223/40000000 | 0.998206759 | 0.995626855 | 4.530163363773 |
| #3068 | 59589/100000 | 2506149/2000000 | 0.999999860 | 0.989416880 | 107809987/100000000 | 0.996522273 | 0.998777387 | 4.432621530749 |
| #3070 | 372/625 | 779491/625000 | 0.999999901 | 0.886631569 | 430563343/400000000 | 0.994365984 | 0.997777288 | 4.527150599963 |
| #3071 | 1862/3125 | 6265799/5000000 | 0.999999983 | 0.903016462 | 431249709/400000000 | 0.998935176 | 0.997228158 | 4.431284480771 |

| RMQ | H power | Entropy increment | T inputs | MB / s requested | s / peak GB measured |
|---|---|---|---|---|---|
| #3051 | 2111295/2097152 | 1467/2097152 | #8343 | 2080 / 199 | 139 / 1.7 |
| #3052 | 4241577/4194304 | 4789/4194304 | #8343 | 2010 / 159 | 173 / 1.6 |
| #3054 | 2111569/2097152 | 2991/4194304 | #8281, #8343 | 2110 / 202 | 136 / 1.6 |
| #3055 | 4245013/4194304 | 5137/4194304 | #8281, #8343 | 2060 / 219 | 128 / 1.6 |
| #3067 | 4245013/4194304 | 5137/4194304 | #8281, #8343 | 2050 / 184 | 181 / 1.6 |
| #3068 | 2111569/2097152 | 2991/4194304 | #8281, #8343 | 2100 / 197 | 139 / 1.8 |
| #3070 | 1061597/1048576 | 5277/4194304 | #8281, #8343 | 2190 / 228 | 243 / 1.7 |
| #3071 | 2111911/2097152 | 1531/2097152 | #8281, #8343 | 2240 / 225 | 304 / 1.5 |

All eight use the T404 full mask #8345. #3051 and #3052 transport
the original tube measurements. #3054 and #3055 use Section 6.24
with #8281 at 201/500 and #8343 at 101/250. Only the tube event is
treated as increasing. #8403 covers both bounds on both sets of
568 selectors. The residual is transported separately in each row.
The two lower endpoints and the signs are inherited from the stated
parents and rechecked.

#3067 and #3068 add the paired H rule of Section 6.26 to #3055 and
#3054, respectively. #3070 and #3071 use the same parents as #3067
and #3068, respectively, with separate H envelopes, changed occupations
and Section 6.27. Both have 244 nonzero amounts of each of the two
new kinds. The H anchors are unchanged; the T anchors are 43/40 and
1077/1000. Both producer and independent checker passed. The T pilot
#3069 passed two of six proposals (one CPU, 265 MB, 103 s requested;
54 s, 186 MB measured).

Each local job here used one CPU. #3048 and #3050 tested the T side
(420/217 MB and 85/49 s requested; 35/31 s and 136/137 MB measured).
#3049 at 149/250 with Q = 12528/10000 failed its H comparison,
maximum 1.0004709494 (2030 MB and 181 s requested, 71 s and 1.1 GB
measured). #3053 passed three of seven T proposals with two tubes:
at 4041/10000, 4046/10000 and 4047/10000 the H tilts were 1253/1000,
12472/10000 and 12474/10000, respectively (283 MB and 83 s requested,
59 s and 189 MB measured). A failed proposal gives no bound on a*.

Selected records in `results/followup_a100/bk_v2/cover/`:

| RMQ | File | SHA-256 |
|---|---|---|
| #2999 | `outer_h598_t404_h15_t11_59629_59627.json` | `0ca28dffbc079aa8f3cdd4a171763f0e719c242a7f100a58a422ebae9aa18acf` |
| #3000 | `outer_h13_t9_h14_t11_59632.json` | `f69f358fb9c8c5f415443bd26eeaa9776cc43166d758df28fc1b1f071323b58d` |
| #3003 | `ends_h13_t9_h14_t11_5964.json` | `db266fdd9e0a0307347f0b2c071d77de18a013f3d597e858a773ff7d5a07d22e` |
| #3005 | `ends_h598_t404_h15_t11_5963.json` | `e93fa4c39e9a78109bb68cc9de83072673315adba1c4dd408e6986535994cb98` |
| #3009 | `ends_h599w9_t401_h14_t11_5966875.json` | `fe9fd6b217ddbd8d423b8d62cd5cfa6961ce5d9d24a94ccdf372db431f6f3b90` |
| #3012 | `ends_h599w9_t401_h15_t11_5966875.json` | `4869c9c6e9e15d5d1f3382928902b42b0b246c683b414a115f99432e9a92e544` |
| #3013 | `ends_h598_t402_t404_h15_t11_59625.json` | `366861d1e369682e7fde72a171522cd13d91dcc11eeb1727241ff75d4007dd76` |
| #3015 | `ends_h599w9_t401_h14_t11_t396_5966875.json` | `4d6def1fc3b1d6a7ac15fe13320267c7e9f430a3bae99c9c14eb38f0f9adc31c` |
| #3016 | `branches_0586_0604_h598_t404_h15_t11.json` | `57f42a3ed2f9592e2dcd9eef4bf441c86605db7f43125339f3d8ef27557f2c79` |
| #3017 | `ends_h586_h598_t402_t404_h15_t11_59625.json` | `4d058e9049022ca4e7aa9fd8b048ef881d418b3b067125e7b2912d22b9f2ae27` |
| #3019 | `joint_h586_h598_t402_t404_h15_t11_5962.json` | `2f5f206ac374d3d0470800e4e4456baeabdefb35b5c41a71b01a484beb83ab62` |
| #3026, #3028 | `ring_h586_h598_t402_t404_h15_t11_59615.json` | `3d72213ec89bee945cf75d69742c5c5d03284ca98de1d5ffc7f7fbedfe0f0270` |
| #3027, #3029 | `ring_h599w9_t401_h15_t11_179_300.json` | `b37b8dd43d10e4cc0d7d061a3422a2f509ea9bb5e2fdbe0c46f7a07f631042db` |
| #3034 | `paired_0584_0604_h599w9_t404_h15_t11.json` | `d72e4a7a811a36fda746e6d872706a1e414ead0eaacb31466fb81d2df066fcc5` |
| #3036 | `paired_ends_h599w9_t404_h15_t11_596.json` | `7eaeab42382053dac9f9e07c136a99055a30e30ffca845277c65249e8a6af86f` |
| #3037 | `lift_h586_h596_h598_t402_t404_h15_t11_5963.json` | `4a315e68403d8a0f50ca022b12e2e7dbc6259e52cbd784baab681785e661e227` |
| #3041 | `pair_lift_h586_h596_h598_t402_t404_h15_t11_5962.json` | `dba818ad9cc0b2d5203ed43ac0ca52fc951a624caacf3870b8b1d9d2bbf7e607` |
| #3043 | `pair_split_h586_h596_h598_t402_t404_h15_t11_59618.json` | `133ebc539e7f10dcdf9e73b303d2e12eb39fee77af6afbb1fc7c3df803c9d0f2` |
| #3045 | `paired_up_h599w9_t404_h15_t11_5957.json` | `541d8707114c2b8659be0dd4f73c765dd765ef179ed46d4232dbf3bba58cf9a0` |
| #3051 | `jump_up_h586_h596_h598_t404_h15_t11_59593.json` | `50418912666b00493351b261629ea61f440b2b8fca2f3d3bccbce9d6bad292a9` |
| #3052 | `jump_up_h599w9_t404_h15_t11_59555.json` | `dfe44fa6f16faefafa729d742a661ad86757dd9bdd8165156a8abfe06b8ff28f` |
| #3054 | `tails_h586_h596_h598_t402_t404_h15_t11_59589.json` | `2174f9943c3dcc09c3bcbbd82263842b26fa54c4a9f47934260295afd633030c` |
| #3055 | `tails_h599w9_t402_t404_h15_t11_5953.json` | `5f80ba4dd12d8de6602efef06ad0c46c263da1e4ee3860a452feb45e45faff92` |
| #3067 | `edge_h599w9_t402_t404_h15_t11_5953.json` | `fa1229bde65dc740acb507495e3d72760052bcb66c1cb09a0fc6d7f6b0ddea9a` |
| #3068 | `edge_h586_h596_h598_t402_t404_h15_t11_59589.json` | `77016dcef8cab87ce4ba8293b1131dd96b05ae2b52d23d93c2558a5b752dee8d` |
| #3070 | `ready_h599w9_t402_t404_h15_t11_5952.json` | `2cd38d91d5b616e26ad2aab7a1e2b7e801e0358b16a1f7c98b006776aad2f67c` |
| #3071 | `ready_h586_h596_h598_t402_t404_h15_t11_59584.json` | `ba15f90d177c0a94c6c425b94524f27221cb4d61884da777e7e543b1bad8a967` |

**Earlier isolated verification.** #2985 and #2998 each checked 19
jobs with seven vectors, two quotient tables, 695,164,278 states,
1,390,328,556 branches, 16 exit rows and 3,008 selectors. Each used
one CPU and 2048 MB; limits 155 and 125 s, elapsed 95 and 102 s,
peak 1521 and 1807 MB. The archives contain their own verification
instructions, manifests and arithmetic checks. These checks inspect
the independent transfer reports without rerunning the long transfers.

* #2985 `rim_faces_h13_t9_h14_t11_3279.zip`, 1,167,261,762 bytes,
  SHA-256 `444fbf68b556a69ef4f98a81ab2ff035da2872695c7cc912907f43df7d21a3df`.
* #2998 `outer_h13_t9_h14_t11_5964.zip`, 1,167,378,548 bytes,
  SHA-256 `ba3426474c015e75c0d4b1ff438c6c0ed6efe9a2df84511b3d3b059d60523776`.
* #3018 `ends_h599w9_t401_h14_t11_t396_5966875.zip`, 1,167,412,171 bytes,
  SHA-256 `399e893c63404dc2cac9425e8a4793536daec187cb16fafb5a7e6349c8349276`.
  This verifies #3015 with 3,056 selectors and the same other counts.
  One CPU, 2180 MB, 140 s requested; 107 s, 1571 MB measured.
* #3023 `ends_h599w9_t401_h15_t11_5966875.zip`, 1,945,621,465 bytes,
  SHA-256 `0e840f091f32d808d9f0cd27f21e262c78d3189fbcebd7e438a9f1d9d7644462`.
  This verifies #3012 with eight vectors, two tables, 1,838,608,655
  states, 3,677,217,310 branches, 16 exit rows and 3,056 selectors.
  One CPU, 2090 MB, 183 s requested; 128 s, 1337 MB measured.
* #3031 `ring_h599w9_t401_h15_t11_179_300.zip`, 1,945,645,589 bytes,
  SHA-256 `1a475538d23b133ac141231baad4d8dd750ce6c9583f561b60dad90963737eb4`.
  This verifies #3027 with the same counts as #3023. One CPU, 1890 MB,
  166 s requested; 125 s, 1763 MB measured.
* #3038 `paired_ends_h599w9_t404_h15_t11_596.zip`, 1,945,156,666 bytes,
  SHA-256 `6b09061452e078bf1516efde009b1522674a057f2cb4ede14439af4bbadec758`.
  This verifies #3036 with eight vectors, two tables, 1,838,608,655
  states, 3,677,217,310 branches, 16 exit rows and 1,920 selectors.
  One CPU, 2120 MB, 198 s requested; 118 s, 1326 MB measured.
* #3046 `paired_up_h599w9_t404_h15_t11_5957.zip`, 1,945,188,730 bytes,
  SHA-256 `246c4fead0a37d2f1710a3f582ed4e437437da5eafb50033e4539c00ad78caa3`.
  This verifies #3045 with the same counts as #3038. One CPU, 2020 MB,
  170 s requested; 121 s, 1393 MB measured.
* #3057 `tails_h599w9_t402_t404_h15_t11_5953.zip`, 1,945,645,502 bytes,
  SHA-256 `78714e5b2e95e9152e687bcca5738882599bd195b47d0b018ac94655cac8e39a`.
  This verifies #3055 with 18 jobs, eight vectors, two tables,
  1,838,608,655 states, 3,677,217,310 branches and 16 full-mask rows.
  The 3,056 selector checks count 1,920 paired with those rows and
  1,136 in the additional two-sided replay #8403, including the repeated
  T404 inputs. One CPU, 2020 MB, 170 s requested; 131 s, 1.3 GB measured.
* #3078 `ready_h599w9_t402_t404_h15_t11_5952.zip`, 1,945,745,122 bytes,
  SHA-256 `909545f5caa49cbb48633c9830f83a723206478d0d2f84c33121f7b550c78c9d`.
  The isolated replay of #3070 passed with the same counts as #3057.
  One CPU, 1740 MB, 178 s requested; 132 s and 1.6 GB measured.

RMQ #3020 passed 167 tests across 19 suites, with no skips (two CPUs,
1570 MB, 251 s requested; 181 s and about 1.1 GB measured).
#3058 passed all 175 tests in the extended 19 suites with all native
backends enabled (two CPUs, 1530 MB, 255 s requested; 180 s, 1.1 GB).
#3060 reconstructed and cross-checked #3026, #3027, #3043, #3045,
#3051 and #3054, including all three T rules (one CPU, 2030 MB,
246 s requested; 186 s, 1.8 GB). Three additional unit tests compare
the Section 6.25 detour bounds with the actual linear choices, check
the budget rounding and reject changed scale factors and endpoints.

**Controls and diagnostics.** #2979 sampled groups of five contacts
(114 s, 127 MB peak). The diagnostic rates were about 0.245884 for
H with 60 patterns and 0.254142 for T with 112 patterns. #2997 lost
too much survival probability when deleting weak edges from a small
quotient approximation. Neither diagnostic enters a bound. #2980,
#2986, #2994 and #3004 checked replay, downward transport, exterior
prices and endpoint payments. #2982 transferred the #2981 witness
and #2983 checked strict downward T transport. #2984, #2989–#2991
were price proposals; #2988 was a failed prototype. #2996 and #3002
failed the required contractions. The last point of #3010 exceeded
the degree cap; the accepted #3013 calculation runs separately.
#3056 explored mixtures of H interior and exterior laws (one CPU,
450 MB, 49 s requested; 19 s, 1.0 GB peak). Its assumed corner cost
and scaling were heuristic; no H obstruction follows from that run.
#3062 tested charges based on orientation alone (one CPU, 1850 MB,
95 s requested; 126 s and 1.0 GB). #3064 proposed a distribution
using the common four bits (one CPU, 1370 MB, 115 s requested;
55 s and 1.0 GB). The old H598 tilt gave a diagnostic maximum of
0.998404. The first integration attempts #3065 and #3066 stopped
at the edge matching check, before fitting prices (one CPU each,
2100/2050 MB and 197/184 s requested; 25/24 s, 172 MB each).
The inner successor loop had overwritten the central contact index.
The implementation now keeps the indices separate and tests the
pairing on each of the four actual H14 entrance graphs.

RMQ #3073 and #3077 tested Section 6.29 with only the integer report
#8380. At T occupation 40416/100000 and H tilt 125317/100000 the
maxima for λ = 0, 1/2, 4/5 and 97/100 were approximately 0.99728722,
0.98244314, 0.97302710 and 0.96791362. At T occupation 4045/10000 and
H tilt 12538/10000 the last two choices gave 0.99404460 and 0.99090555.
The proposals at 0.4046, 0.4047, 0.40495 and 0.405 failed. These
diagnostics (57/92 s, 172/177 MB peak) do not certify a plane rate.
RMQ #3079 checked the mixture with both native engines on a small
example, including altered inputs, selector order and audit coverage
(one CPU, 190 MB, 25 s requested; 20 s, 111 MB measured). The finite
obstruction tests also reject corrupted prices, ratios, excess spending,
insufficient endpoint capacity and altered digests.

### Five more interior sites

RMQ #3082 used the prices and tilts of #3071 with rounded averages.
The largest H row decreased from 0.9999999822 to 0.9912300205. This
was a diagnostic (one CPU, 1690 MB and 97 s requested; 57 s and
230 MB peak). The four Level C comparisons below use exact averaging
as in Section 6.30. Each uses common H envelopes for the two sums,
paired endpoint payments, and the reached-parent T rule with the
lower and upper tube calculations #8281 and #8343. The H and T
occupations are complementary. T tilts are in primitive units.

| RMQ | Parent | H occupation | H tilt | H maximum | H anchor maximum | T tilt | T maximum | Upper a* |
|---|---|---|---|---:|---:|---|---:|---:|
| #3085 | #3016 | 1862/3125 | 12536513/10000000 | 0.997842711 | 0.934849661 | 215653041/200000000 | 0.999999022 | 4.423597829427 |
| #3086 | #3034 | 14881/25000 | 6239537/5000000 | 0.999999835 | 0.946236276 | 53830797/50000000 | 0.999850491 | 4.515323616987 |
| #3087 | #3016 | 11917/20000 | 12537379/10000000 | 0.999242945 | 0.935051844 | 86263203/80000000 | 0.999999620 | 4.422246551368 |
| #3098 | #3016 | 119171/200000 | 1253781/1000000 | 0.999940357 | 0.981172749 | 673939/625000 | 0.999998901 | 4.421574375468 |

The H anchor and initial T tilt are 310945927/250000000 and 1077/1000
for #3085, #3087 and #3098, which use the H lift #8408. For #3086 they are
61667287/50000000 and 43/40 with the independently checked width-nine
H599 tubes. Maxima in this table are rounded up. All four comparisons
keep the H15 and T11 quotient lower endpoint 3.665627303583.

* #3085 `inner5_h586_h596_h598_t402_t404_h15_t11_59584.json`, SHA-256
  `0def2c94c128157eb88ae803cfb495fe63e9d196d3233802e54ab0454eafa563`.
  One CPU, 2360 MB and 415 s requested; 142 s, 2.7 GB peak.
* #3086 `inner5_h599w9_t402_t404_h15_t11_59524.json`, SHA-256
  `c13eb83e24f4d66a7b67b8d5bec7e0af8b2b711d4768caeb426f3053ce9c3cc1`.
  One CPU, 3290 MB and 245 s requested; 163 s, 2.7 GB peak.
* #3087 `inner5_h586_h596_h598_t402_t404_h15_t11_59585.json`, SHA-256
  `d73ef9df479cff3b384e5fec2f6cf941856bd8319a0061fa74f89dd679b55511`.
  One CPU, 3330 MB and 202 s requested; 147 s, 2.7 GB peak.
* #3098 `inner5_h586_h596_h598_t402_t404_h15_t11_595855.json`, SHA-256
  `2efd481b657d5734eb874c892a00f088309ae15b8db21c4b026d6e4016f0f288`.
  One CPU, 3330 MB and 205 s requested; 146 s, 2.6 GB peak. The T
  occupation is 80829/200000. The strict comparison uses
  (673939/625000)³ > 1253781/1000000, giving the common upper endpoint
  1/log(1253781/1000000) before outward rounding. The lower endpoint
  and both signs still use #3016.

RMQ #3088 built and checked `inner5_h599w9_t402_t404_h15_t11_59524.zip`
in isolation (one CPU, 3330 MB and 230 s requested; 147 s, 2.6 GB
peak). It contains 1,945,758,501 bytes, SHA-256
`6a63be6368cd6a116342b74027497f767bf4ea2b0132bc4382c3a297a04c7139`.
Coverage for #3086 includes eight vectors on two quotient tables with
1,838,608,655 states and 3,677,217,310 branches, 16 full-mask rows and
3,056 selector checks. These are counts in the independent reports;
the archive check validates their provenance and the two arithmetic
calculations without rerunning the large transfers.

### Second reach comparison on priced sweeps

RMQ #3089 found 14 previously free T405 selectors per entrance with a
positive low-height correction. The second reach comparison in Section
6.31 covers all of these. RMQ #3091 and #3092 were preliminary searches;
#3094 and #3095 then checked the exact prices by two implementations.
Each uses only the integer sweep in the table. These are coefficient
checks (Level A), pending the other sweep and the H partner for Level C.
Maxima are rounded up.

| RMQ | GPUQ input | Occupation | Mask | New tilt | Maximum < | Awaiting |
|---|---|---|---|---|---:|---|
| #3094 | #8445 | 81/200 | (9,−15,32) | 108219/100000 | 0.998320916 | primary T sweep; #8444 cancelled |
| #3095 | #8380 | 101/250 | (9,−10,15) | 1349/1250 | 0.999978382 | confirmed by #3113 |

* `offer_T405_late_8445.json`, SHA-256
  `8912bcba6ba1705b19d781458f0cc1570df178f6bb1a6fc8e09a1f7e91f3b4ae`.
* `offer_T404_late_8380.json`, SHA-256
  `83e67daaa34469fd6f2add8b5ae788e05249785c311372b899f432d1d6ae16c8`.

RMQ #3113 checked the two engines, exact common prices, ordering of
the upper bounds and all four comparisons against the larger bounds
from #8381. The largest is below 0.999978391. The result
`offer_T404_late_8381_8380_checked.json`, SHA-256
`f491622a5c2e78519eee72abbc867dee3ebd75718ff3228ae835483be770e9f1`,
is a T-only check. It supplies no H estimate. One CPU, 180 MB and
21 s requested; 8 s, 105 MB peak.

At the first T tilt, the unchanged H595 plan would limit the common
factor to 12661743/10000000, giving an upper endpoint of 4.237288279762
and width 0.571660976179 **if** all the remaining reports pass. This
conditional estimate is excluded from the statement above. The T tilt
alone would correspond to 4.220116245781. For example, lifting H to
1.2666 by the common height bound M = 39 would require all four original
H upper bounds to be below (12661743/12666000)³⁹ ≈ 0.9869755893.
RMQ #3090 tried a separate H price fit with artificial 0.99 row bounds
and with sampled masses; no trial gave both maxima below one.

All these RMQ jobs used one CPU without a GPU:

| Job | Requested MB | Limit (s) | Runtime (s) | Peak |
|---|---:|---:|---:|---:|
| #3089 | 221 | 67 | 31 | 138 MB |
| #3090 | 3180 | 152 | 441 | 2.2 GB |
| #3091 | 198 | 40 | 22 | 144 MB |
| #3092 | 185 | 33 | 14 | 124 MB |
| #3094 | 179 | 30 | 17 | 145 MB |
| #3095 | 156 | 24 | 7 | 122 MB |
| #3096 | 185 | 32 | 27 | 120 MB |

RMQ #3096 passed three tests with no skips: transfer of a positive
surcharge off a zero price, independent coefficient checks with forged
relations and altered order rejected, and a small paired transfer on
both lattices with audit and rejection of a duplicated report.
RMQ #3097 passed 191 tests in 21 suites without skips, including the
two native sweeps, the quotient and exit replays, the obstruction
controls and the finite locality tests (two CPUs, 3100 MB, 360 s
requested; 225 s, 2.2 GB peak).

RMQ #3101 constructed a small test parent from two width-four quotients
and four induced exits. RMQ #3102 repeated the construction, combined
two pairs of priced sweeps, joined them to the parent and rechecked the
saved bracket with the proposal routines disabled. The test rejects a
changed sign endpoint, a modified height and a repeated primary report.
It also checks the uniform height bound on a profiled H plan. All five
tests passed without skips (one CPU, 375 MB, 95 s requested; 67 s,
1012 MB peak, above the request). Use at least 1.25 GB to repeat this
control. The test parent has intentionally weak bounds.

### Independent H596 checks and the mixed T404 budget

RMQ #3103 on Пароварка used a different elimination order and directed
integer arithmetic to verify the lower bounds in #8408, without
assuming any full-mask H596 upper bound. Its report is
`rmq/3103/out/check_H596_r14_w9.json` relative to `results/followup_a100/bk_v2/cover`,
SHA-256 `db775034d333389629df72ce5c6cc516f97fd233822ee1c0d2eed332f1e88087`.
The tube file SHA-256 is
`28b593b206b25f5cfd5b34221a595bfd264740d6582bb54d0243323186f8a726`.
The smallest slack over 404 inequalities is 528294106006332375040
in units of 2⁻¹²⁸. The maximum number of states was 265,887 under a
cap of 1,500,000. Three CPUs, 640 MB and 10 min requested; 148 s,
102 MB peak. The adjacent `status.json` and `log.txt` record the
successful job and the printed digest. The replay audit checks these
and the tube and report hashes before accepting an `rmq_lifts` entry.

RMQ #3106 passed six tests of the replay and its provenance (two CPUs,
245 MB, 23 s requested; 12 s, 109 MB peak). RMQ #3108 compared the
separate row and tube protocols to a complete small replay, including
restart and rejection of an upper bound one unit too small (two tests,
two CPUs, 158 MB, 12 s requested; 7 s, 107 MB peak). RMQ #3111 passed
195 tests in 22 suites without skips (two CPUs, 3150 MB, 360 s
requested; 247 s, 2.2 GB peak). These tests check the implementation.
The four H596 full rows are a separate computation, #8346 on GPUQ and
#3110 on Пароварка. Neither is used in #3112.

RMQ #3114 authenticated the primary #8381 and integer #8445 results,
bringing the GPUQ index to 102 files from 75 jobs (one CPU, 405 MB,
120 s requested; 43 s, 142 MB peak). The index
`jobs_20261220_through_8526_75.json` has SHA-256
`309bd0f87a82e0d2a142dcd1df42a6338be5f971ba4009e8967912255164697f`.
Adding the separate #3103 entry produced
`jobs_20261220_through_8526_75_rmq3103.json`, SHA-256
`1a393c5b374b7de72c748acfaa6da84b7d1b8b7f7c2e97360e69624bbe68a6f8`.
Only successful jobs with exact matching digests contribute evidence.

RMQ #3112 used the same #3016 parent, H lift and five-site extension
as #3098. At T occupation 101/250, 97/100 of the residual budget comes
from the priced sweep and 3/100 from the raw one. Transport to 809/2000
uses the increasing tube tails. The H occupation is 1191/2000. The
maxima rounded upwards are 0.998647481 for H, 0.930863389 at its
anchor 310945927/250000000 and 0.999986497 for T with initial tilt
1077/1000. Since (86275673/80000000)³ > 12542817/10000000 the upper
endpoint is 1/log(12542817/10000000) before rounding. Both arithmetic
implementations agree. The result is
`mix97_h586_h596_h598_t402_t404_h15_t11_59550.json`, SHA-256
`456b271e78d087d07bdc286764eef9db4d9f525c4c8d1dda13ad971aad95586d`.
One CPU, 3350 MB and 5 min requested; 158 s, 2.7 GB peak.

```powershell
$r = "results/followup_a100"
$c = "$r/bk_v2/cover"
python analysis/site_lift_replay.py "$r/8408/out/H596_l14_w9.json" `
  --check "$c/rmq/3103/out/check_H596_r14_w9.json"
python analysis/site_rim_certificate.py `
  --source "$c/branches_0586_0604_h598_t404_h15_t11.json" `
  --rim-pairs --inner-five --reached-t --lift-h "$r/8408/out/H596_l14_w9.json" `
  --tube-pair "$r/8281/out/T402_l9.json" "$r/8343/out/T404_l9.json" `
  --mix-t 97/100 "$c/plan_T404r9_4313.json" "$r/8381/out/priced_T404r9_4313_pair.json" `
    "$r/8380/out/priced_T404r9_4313_integer.json" `
  --occupation 1191/2000 --start 12538/10000 --out "$c/mix97_3112_repeat.json"
python analysis/site_rim_certificate.py --check "$c/mix97_3112_repeat.json"
python analysis/site_outer_crosscheck.py "$c/mix97_3112_repeat.json"
```

To repeat the separate T-only offer searches:

```powershell
$r = "results/followup_a100"
$c = "$r/bk_v2/cover"
python analysis/site_price_transfer.py offer "$c/plan_T405r9_long_10817.json" `
  "$r/8445/out/priced_T405r9_long_10817_integer.json" `
  54111/50000 108219/100000 10821/10000 --late-t --out "$c/offer_T405_late_recheck.json"
python analysis/site_price_transfer.py offer "$c/plan_T404r9_4313.json" `
  "$r/8380/out/priced_T404r9_4313_integer.json" `
  10792/10000 107919/100000 1079/1000 10789/10000 --late-t --out "$c/offer_T404_late_recheck.json"
```

### Plane comparisons with two arithmetic checks

RMQ #3124 used the independently replayed #3034 parent and equal
weights for the raw and priced T404 inequalities. The chosen occupations
were 5951/10000 and 4049/10000. At H factor 1560203/1250000 the strong
and weak maxima were below 0.999999422 and 0.897811441, respectively;
the weak factor was 61667287/50000000. The T factor 215337851/200000000
from 43/40 gave maximum below 0.997356138. The endpoint is
1/log(1560203/1250000), improving the rounded upper endpoint of
#3086 by 0.004161891277. One CPU, 3350 MB, 7 min requested;
234 s, 2.6 GB peak.

* `mix50_h599w9_t402_t404_h15_t11_59510_59515.json`, SHA-256
  `a6d1b7e8493c56f657a1ae7ccfa208b87a0cf88656e401392998d38400df7e32`.
* `mix50_h599w9_t402_t404_h15_t11_59510_59515.zip`, 1,945,823,142 bytes,
  SHA-256 `66926fd822494efa3585d635269a5f842a54e020a609ef8d74bac87e1df35b03`.

RMQ #3129 verified the archive after extraction into a separate
directory (one CPU, 3320 MB and 4 min requested; 150 s, 2.6 GB peak).
The audit linked 20 successful GPUQ jobs: #8214, #8215, #8231, #8232,
#8266, #8267, #8276, #8281, #8301, #8317, #8343, #8345, #8353, #8380,
#8381, #8390, #8403, #8407, #8447 and #8526. It covered eight vectors
on two quotient tables (1,838,608,655 states and 3,677,217,310
branches), 16 full rows, 3,056 selectors and four priced rows with
two engines. The isolated run rechecked arithmetic and the matching
digests of the independent replay reports. Transition generation had
already taken place in the separate GPUQ jobs.

RMQ #3188 used #3016, the H lift, and a 97/100 priced T fraction.
At H occupation 2977/5000 the strong and weak maxima were below
0.999999909 and 0.988890258. At T occupation 2023/5000 the factors
were 673/625 → 431231391/400000000 → 215704641/200000000. The
successive maxima were below 0.999731753, 0.993709873 and 0.996954220.
The last cube exceeds 12545513/10000000, giving the exact endpoint
1/log(12545513/10000000). Both arithmetic implementations passed.
Of the two replays outstanding at that point, H598 was completed by
#3203; H586 is still pending.
One CPU, 3360 MB and 7 min requested; 211 s, 2.8 GB peak.

* `via97_h586_h596_h598_t402_t404_h15_t11_59540_59537.json`, SHA-256
  `ffaa915e0875f01697e74f9e91de39f66d2d7e9009d1b4c4630a4a0e84ce66a1`.

To repeat either search use the #3112 command above, retaining its
`--tube-pair`, `--rim-pairs`, `--inner-five` and `--reached-t` options
and using a fresh output name. For #3124 use the parent
`paired_0584_0604_h599w9_t404_h15_t11.json`, omit `--lift-h`, change the
`--mix-t` fraction to `1/2`, and use `--occupation 59510/100000
--occupation 59515/100000 --start 1248/1000`. For #3188 keep the
#3112 parent, lift and fraction, and use `--via-t 1253/1000
--occupation 2977/5000 --occupation 59537/100000 --start 125434/100000`.

RMQ #3191 tested successive T comparisons at 81/200, using a priced
fraction of 4/5 (one CPU, 224 MB and 3 min requested; 95 s, 170 MB
peak). The first joint search #3195 failed at H factor 3121/2500:
the largest row was 1.00071691 (one CPU, 3400 MB and 5 min requested;
136 s, 2.1 GB peak). It contributes no bound.

RMQ #3201 started lower on the same grid. At H occupation 119/200,
the strong and weak maxima were below 0.999998992 and 0.896629177,
using 6241723/5000000 and 61667287/50000000 respectively. For T at
81/200, using only the shorter T402/T404 mask and the two #8381/#8380
reports, the factors were
1343/1250 → 430495919/400000000 → 215348343/200000000.
The respective maxima were below 0.999108740, 0.999654678 and
0.995164218. The final cube exceeds the H factor by more than
3.71 × 10⁻⁷. The resulting upper endpoint 1/log(6241723/5000000)
improves the outward decimal from #3124 by 0.002968496220. The
two checks agree. One CPU, 3370 MB and 5 min requested; 242 s,
2.5 GB peak. For reproduction use the #3124 parent and inputs above,
`--mix-t 4/5` with the same three files, and
`--via-t 12466/10000 --occupation 119/200 --start 124818/100000`.

* `via80_h599w9_t402_t404_h15_t11_59500_fine.json`, SHA-256
  `316cc9730df22621510cd25f6110785019674d5463b5ad2a9c7a9e09366d2317`.

### H coefficient trials and incomplete sweeps

RMQ #3189 passed all five controls of the H remainder and successive
T comparisons (one CPU, 2800 MB and 150 s requested; 58 s, 2.0 GB
peak). In #3187 and #3190 the two arithmetic implementations checked
the H prices and the first inequality in Section 6.32 with hypothetical
row budgets. Both trials used #8408. These are finite checks (Level A).

| RMQ | H occupation | Q | Assumed U per row | Positive lower bounds | Largest cost < | Request / actual |
|---|---|---|---|---|---:|---|
| #3187 | 149/250 | 31423/25000 | 49/50 | 404 | 0.947636274 | 1 CPU, 3450 MB, 4 min / 85 s, 2.1 GB |
| #3190 | 119/200 | 6337/5000 | 99/100 | 346 | 0.994440612 | 1 CPU, 2840 MB, 4 min / 196 s, 2.1 GB |

* `offer_H596_outer_tube_125692.json`, SHA-256
  `c709e5d8a198282d263f1c52ab50a2414693b48d77c0e0ede1430c5e56cc43b7`.
* `offer_H595_long_outer_tube_126740.json`, SHA-256
`d71c36355276b9e522f0f68805237062cc178f7ee68292139d8fe61a3647658d`.

The T factor is smaller in each hypothetical pairing:
(1349/1250)³ < 31423/25000 and (108219/100000)³ < 6337/5000.
If both H596 reports pass with the stated budgets, the first pairing
would give an upper endpoint rounded up to 4.373303857451. The long
pairing was subsequently verified in [#3563](#h595-and-t405-plane-interval).

On 2026-12-20 at 07:59:55 UTC GPUQ recorded cancellations for #8379,
#8382, #8446 and #8450 during execution, and #8350, #8444, #8449 and
#8544 before execution. #8346 reached its time limit at 08:30:40 UTC.
The three-row prefix `8346/out/H596_s14.json` has SHA-256
`e06c6ecec26916a3e2f483291c7089ee2cb991b95987b4db5c3aae3783a6ec49`.
The next sweep has SHA-256
`63dd3784ba3b68b74ad3dead9b2e4e7a31e51bdafa2c8c2e385240309f7ccd8e`.
All these partial records are excluded from both plane comparisons.

### Memory and restart record, 2026-12-20

The five concurrent one-CPU jobs had reserved 48 GiB of the shared
57 GiB on the A100 server. Their individually recorded peaks sum to
25,268 MiB (24.68 GiB). This is an upper estimate of concurrent use at
sample times: peaks occurred at different times. Each job requested
zero GPU memory. The unstarted jobs used no execution memory.

| GPUQ | Task | Reserved GiB | Observed peak MiB | Elapsed s | Last state |
|---|---|---:|---:|---:|---|
| #8346 | H596 raw pair | 8 | 4117 | 32427 | TIMEOUT, 3 of 4 rows |
| #8379 | H596 priced pair | 8 | 4272 | 20552 | CANCELLED, partial |
| #8382 | H596 priced integer | 11 | 10418 | 14913 | CANCELLED, partial |
| #8446 | H598 integer replay | 11 | 2606 | 2350 | CANCELLED, first row |
| #8450 | H595 long priced pair | 10 | 3855 | 11947 | CANCELLED, partial |

For this campaign, keep at most one large CPU job outstanding on the
shared A100 host and use low priority. Size the request from a comparable
completed sweep, including its largest layer. For #8346 the first three
rows had the same peak of 186,975,191 logical slots. A 5 GiB request for
the last row covers the observed 4117 MiB with 24% headroom. Check the
checkpoint and the memory peak again on completion. For a full H14
sparse pair sweep, #8307 reached 4740 MiB; 6 GiB covers that peak with
the scheduler's integer rounding. The integer replay has a different
memory profile: #8382 reached 10.17 GiB after growing to 49,625,109
states. The early sample for #8446 at 397 of 1041 vertices gives no
safe basis for reducing an integer replay to 3 GiB. Use the complete
profile from the separate integer run before scheduling more such jobs.

RMQ #3198 copied nine files from the interrupted runs and checked all
hashes (1 CPU, 150 MB, 12 min requested; 221 s, 71 MB peak).
`recovery_20261220/index.json`, SHA-256
`d399d09fc6391cb95240373fb4b045b7e722baa33ecb5e9b714c52cff31e252a`,
lists 3,868,230,813 bytes. The recovered snapshot steps for #8346,
#8379, #8382, #8446, #8450 are 506, 691, 818, 397 and 270 respectively.
The `complete` flag of this inventory covers the copy operation only.

RMQ #3203 on Пароварка followed #3110 to continue the H598
integer replay from #8446 (one CPU, 8 GiB, 30 h, low priority, cap
85,000,000). `analysis/site_rmq_exit_replay.py` binds the first-row
snapshot to the checker sources, geometry, charges, state cap and
snapshot digest. The original is preserved. RMQ #3204 requested one
local CPU, 5 GiB and 2 h at low priority for the last H596 primary row
from #8346, using `analysis/site_rmq_primary.py`, the frozen sparse
backend and cap 330,000,000. These continuations have separate result
paths. The two RMQ requests use no GPU.

`analysis/site_replay_audit.py` requires successful RMQ completion and
the printed report digest. For a resumed primary it checks the exact
three-row prefix and the logged import digest. Every such full result
still needs four independent directed integer inequalities and the
matching tube checks. The regression #3196 passed 202 tests across
23 suites without skips (two CPUs, 2850 MB, 7 min requested; 284 s,
2.2 GB peak). Two subsequent native tests also compared resumed
outputs to fresh ones, rejected altered imports and checked receipts.

### Archived baseline and recovery of H at 149/250

All local paths in this section are relative to
`results/followup_a100/bk_v2/cover/`. The historical endpoints in the
original certificates are unchanged.

RMQ #3202 substituted H584 for the H586 sign computation in #3188.
It retained the upper estimate 4.409599227426, with the weaker lower
endpoint 0.585053 for p*. Its last missing independent transfer was H598.
The file `via97_h584_h596_h598_t402_t404_h15_t11_59540.json` has SHA-256
`d27b7fd3f2c9d0c55e00f55ee5f94e78bb444f7e8d15a0e5aedff6034a791f97`.

**H598 replay and scope of the audit, 2026-12-21.** RMQ #3203 resumed
at 397/1041 from #8446. At `s=299/500`, mask `(14,−11,24)`, the
integer checker compared four upper sums and 404 tube lower bounds
against #8274 and #8310. Peak 58,317,551 states, 26,471.72 s,
5.767 GiB, exit 0. The original `raw_verified: false` is preserved.
The independent inequalities compare the inputs to the enhanced test.

* [`rmq/3203/out/check_H598_r14.json`](../results/followup_a100/bk_v2/cover/rmq/3203/out/check_H598_r14.json):
  `7e955feac1e2f247f838dac19e3612dcebb89af3956da5da219bf7ef257e29cf`.
* `jobs_20261220_through_8526_75_rmq3103_H598.json`:
  `e2dd6c9912c716856b5bf6c8cafe0b65e2d10b2c0cb65d950330201ea2b228cb`.
* [`audit_3202_h598_rmq3203.json`](../results/followup_a100/bk_v2/cover/audit_3202_h598_rmq3203.json):
  `57e5fd94cc716fc5bca9bc5110360d0925b6b7c1bbbd6633e71c76ce5e9cb2f9`.

RMQ #3342 (1 CPU, 1 GiB, 80 s requested, low priority; 33.73 s,
513 MiB peak, exit 0) checked that the saved independent replays
cover #3202: 20 GPUQ jobs, #3103 and #3203, eight quotient vectors,
16 rows, 3,492 selectors and four priced rows. All ten source hashes
were rechecked. This is a coverage check of the older result. The
stronger upper bound from #3284 does not require H598.

RMQ #3205 checked #3201 in an isolated directory: 20 GPUQ jobs, eight
vectors, two tables (1,838,608,655 states and 3,677,217,310 branches),
16 mask rows, 3,056 selectors and both priced T404 sweeps. RMQ #3259
added the independently replayed lower bound #3250, with the same
coverage. It ran the precision tests, constructed the intersection and
rechecked it from extracted files. This gives the strict plane interval
`0.585053 < p* < 0.601971`, `3.665644514600 < a* < 4.508193229490`.
The two sufficient-size calculations bundled with #3259 are separate
from the endpoints. Archive sizes and SHA-256:

* #3205 `via80_h599w9_t402_t404_h15_t11_59500_fine.zip`, 173 entries,
  1,945,977,327 bytes,
  `adbf9fe86e05fefe33fc5038d015613b93e02ddd33d7236387b1a9861f05bc0a`.
* #3259 `precision_h599w9_t402_t404_h15_t11.zip`, 12 entries, 326,799
  bytes, `6c09c965a16c75ac716c62f7b909025f6ef18b90b8b12b530945c37064c55811`.
  Summary `precision_h599w9_t402_t404_h15_t11.json`,
  `4b1cc599093cdcf2566a6aa6575e35029447095c9a62e5bcf2a58f6565610e46`.

**H596 source.** RMQ #3204 finished the fourth row of #8346, retaining
the three-row prefix and its exact configuration. For the H mask
`(14,−11,24)` the occupation is `149/250`, the base tilt `623/500`
and the entrance weights `116,82,117,76`. The sparse pair backend
uses the unpruned `pair-cliques-v1` representation, cap 330,000,000;
the peak logical size was 186,975,191. The result is complete and
the raw contraction flag is **false**. Independently RMQ #3110 used
the reverse integer elimination order on Пароварка, cap 85,000,000,
peak 58,317,551 states. The four comparisons below use rounded
display values; the checker compares the numerators at a common scale.

| H entrance | Primary #3204 | Integer #3110 |
|---|---:|---:|
| (0,−1) | 1.145397312346057 | 1.145397281274854 |
| (0,0)  | 1.155562409015049 | 1.155562375953913 |
| (1,0)  | 1.120849870119265 | 1.120849839845753 |
| (1,1)  | 1.126465097989910 | 1.126465063868139 |

Every independent upper bound lies below its primary counterpart.
RMQ #3103 supplies the other direction for the 404 width-nine tube
lower bounds from #8408. The audit checks the completed jobs, the
logged snapshot digest and the unchanged prefix. In particular the
timeout itself supplies no accepted row bound.

* `rmq/3204/out/H596_s14_resume.json`,
  `f16c52584cb17338438c08b225ecd8b4fffcada5cf630457f0e106c185afbe05`.
* `rmq/3110/out/rows_H596_r14.json`,
  `a84f3b95586376d861fdb21c775aac6c4f05a1196187c0c2037f41dcf2ed2d16`.
* `jobs_20261220_through_8526_75_rmq3103_H596.json`,
  `27ec9f77c1a7ab63c75ad4b7dd43cd245c910eaaabe2e86224a68e1629c1bccf`.
  This retains the previous 75-job index and adds the two RMQ records.

**Parent and coefficients.** RMQ #3275 combined H584/H596 and
T396/T404, without H586 or H598, with the eight unpruned H15 and T11
quotient probes. The permitted H and T factors at 149/250 and 101/250
are `626881913/500000000` and `43099459/40000000` respectively, the
latter before cubing. Its strict upper endpoint is 4.463811292507.
The parent `branches_0584_0604_h596w9_t404_h15_t11.json` has SHA-256
`9bcea999790aa8f3e94c03799316f659ef76433a470bc31bd7c2283c8d403016`.

RMQ #3271 searched with a provisional margin on the integer H rows.
The separate-envelope alternative failed (maximum above 1.00089).
RMQ #3282 retained only the tables and coefficients of the first
proposal. It recomputed the actual H row sums using #3204 and #3275.
The draft `via97_h596w9_t402_t404_h15_t11_59595.work/proposal_HT.json`,
SHA-256 `047c642d4dae06d7ef57e3d435ded8aec95564d7dbbcf736a10bc4493ecfbc58`,
has no `verified` field. All proposed factors are checked again, with
no LP solve and no provisional added margin. RMQ #3281 compared 3,263
port wirings against 2,838 distinct profiles. The later batched
implementation in `analysis/site_profile_cache.py` handles 256
partitions at a time, checks that the sets of integer histograms
agree, and restores the original enumerators. The independent exterior
checker runs in a separate interpreter without this batching code.

| RMQ | CPU | Requested RAM, time | Run seconds / peak GiB | Scope |
|---|---:|---|---:|---|
| #3110 | 1 | 11 GiB, 18 h | 29514.12 / 5.7664 | Independent H rows |
| #3202 | 1 | 3370 MiB, 2 min | 88.18 / 2.5513 | H584 sign, H598 upper calculation |
| #3204 | 1 | 5 GiB, 2 h | 2350.43 / 2.2033 | Fourth H596 row |
| #3205 | 1 | 3250 MiB, 4 min | 169.50 / 2.6261 | H599 archive |
| #3209 | 2 | 2800 MiB, 7 min | 352.80 / 2.0503 | 249 tests, 31 suites |
| #3258 | 1 | 198 MiB, 96 s | 96.83 / 0.1407 | 62 tests, 9 suites |
| #3259 | 1 | 3180 MiB, 140 s | 113.25 / 0.7827 | Precision supplement |
| #3271 | 1 | 3510 MiB, 7 min | 317.74 / 2.1504 | Coefficient search |
| #3272 | 2 | 2540 MiB, 8 min | 349.71 / 2.0497 | 268 tests, 34 suites |
| #3275 | 1 | 1050 MiB, 2 min | 139.07 / 0.7535 | H596 parent |
| #3281 | 1 | 1330 MiB, 38 s | 47.03 / 1.0826 | Compact H profiles |
| #3282 | 1 | 1335 MiB, 2 min | 163.62 / 1.0473 | H596 and T404 draft |

All these jobs used CPU only. Test counts are snapshots of successive
revisions; their sums would count many tests repeatedly.

### H596 plane interval and cross-checks

The two verification paths agree on the rational endpoints for p* and
on both displayed endpoints for a*. Relative paths in this subsection
start at `results/followup_a100/`; `d` denotes `bk_v2/cover/`.

The H comparison moves `149/250` down to `11919/20000` with exponent
`4194983/4194304` and entropy correction `35/2097152`. It uses
`open-rim-pairs-v1` and `inner-five-site-path-v1`. For T, use both
tubes (#8281 and #8343), the T404 exit mask (#8345), the price
fraction `97/100` from the two sweeps #8381/#8380 and the rule
`triangular-reached-parents-v4`. The T occupation moves up from
`101/250` to `8081/20000`. Section 6.33 explains the successive
comparisons. The decimal maxima below are for orientation; the
strict tests are rational.

| Branch | Factor | Largest row, approximately |
|---|---:|---:|
| H, weak comparison | 626881913/500000000 | 0.981665254834 |
| H, strong comparison | 393803/312500 | 0.999999724901 |
| T, initial | 2697/2500 | 0.998471434174 |
| T, intermediate | 431964369/400000000 | 0.997810149394 |
| T, intermediate | 108005379/100000000 | 0.998310862736 |
| T, final | 27003269/25000000 | 0.999621481879 |

The T cube exceeds the strong H factor by exactly
`168630174714109/15625000000000000000000`. Strict contraction allows a
small increase in the tilt. Since the occupations add to one, the
minimum of the two rate bounds is a strict lower bound at the crossing
(Section 6). The weak H row is a second test on the same corrections.
The unmodified raw rows of #3204 all exceed one.

**Separate comparison.** GPUQ #10943 checked the H596 restart and
all four H rows against #3110, the 404 H selectors against #3103,
four T rows and 568 T selectors against #8447, 2,272 two-sided tube
inequalities against #8403 and the two T price reports. It used ten
tests and two separate processes to evaluate the rational witnesses.
The SHA-256 manifest covers 138 input files, with 33 direct sources
in the result. The inherited endpoints are bound to #3259 by hash.
This route reads no cylinder vectors.

* `10943/out/exit_only_h596w9_t402_t404_59595.json`:
  `e67f36254475ea5bc54244b1cde238ce5b7e5bd4f4d2aebda1dcafe2e0cb5f52`.
* `10943/out/inputs.json`:
  `be6de754e69bd32a6b0c520496fffbf7c28b37d1b53cf2d6a10d83a032cb0ab6`.

**Combined comparison.** RMQ #3284 rebuilt the parent, both arithmetic
comparisons and the #3250 quotient window. The coverage check used
18 GPUQ jobs and RMQ #3103/#3110/#3204. The reports cover eight
vectors on two tables (1,838,608,655 states, 3,677,217,310 branches),
16 rows, 3,088 selectors and two priced sweeps. These are checks of
stored independent transfer reports, without repeating the original
large sweeps. The sign products exceeded one by about 0.001735635
and 0.000000279907. All 16 source digests in the new summary were
matched; the verified upper file agrees with the #3282 draft after
adding the verification flag.

* `d/via97_h596w9_t402_t404_h15_t11_59595.json`:
  `dac4dc849125375fcea9e50001e1d3dc5ae0e05bcafa27635f0d718eda2a3ee8`.
* `d/precision_h596w9_t402_t404_h15_t11_59595.json`:
  `4cfa1a33e2160ff93e38e7b83a342ee1b3a9ae85ea8e1dbd5242f7152469c6e8`.

**Isolated reproduction.** RMQ #3287 verified the two earlier archive
digests, extracted 206 distinct paths to a fresh directory, passed
the seven `test_site_h596.py` tests, then ran the full first check
below with user packages disabled. The summary hash, all endpoints
and the replay counts agree with #3284. Extract all three archives
under `d/` into the same new directory. `H596.txt` has the commands;
`H596.sha256` lists the other 20 files of the last supplement.

| RMQ | ZIP filename | Files | Bytes | SHA-256 |
|---|---|---:|---:|---|
| #3205 | `via80_h599w9_t402_t404_h15_t11_59500_fine.zip` | 173 | 1,945,977,327 | `adbf9fe86e05fefe33fc5038d015613b93e02ddd33d7236387b1a9861f05bc0a` |
| #3259 | `precision_h599w9_t402_t404_h15_t11.zip` | 12 | 326,799 | `6c09c965a16c75ac716c62f7b909025f6ef18b90b8b12b530945c37064c55811` |
| #3287 | `precision_h596w9_t402_t404_h15_t11_59595.zip` | 21 | 591,799 | `1a07d8b3bd79a1acc9f881237248524847c3b48662bb8b7ca1260364a3f1d641` |

```powershell
$r = "results/followup_a100"
$d = "$r/bk_v2/cover"
$name = "h596w9_t402_t404_h15_t11_59595"
python analysis/site_h596_certificate.py "$d/via97_$name.json" --check "$d/precision_$name.json"
python analysis/site_h596_upper.py "$d/via97_$name.work/proposal_HT.json" `
  --check "$r/10943/out/exit_only_h596w9_t402_t404_59595.json"
```

The first command uses the combined inputs. The second uses the
original draft and the additional files of #10943. Use Python 3.11+
with assertions enabled, NumPy and SciPy.

**Search and incomplete runs.** The first Linux combined check
#10940 was cancelled; no `exit.json` or final summary was produced.
Its intermediate log is excluded. At a separate proposed factor
`126017/100000`, #10936 screened eight same-mask Young interpolations
using H596/H598 and T402/T404. Only two passed the T search. In #10944
neither H proposal contracted:

| H | T | T maximum | H strong | H weak |
|---:|---:|---:|---:|---:|
| 239/400 | 161/400 | 0.98485223 | 1.12715772 | 1.12717839 |
| 3827/6400 | 2573/6400 | 0.96907267 | 1.16617828 | 1.16620135 |

These are diagnostics of the proposed coefficients and points. They
do not give a universal obstruction. Both outputs have `search_only`
set; the second binds the first by SHA-256.

* `10936/out/mask_joint_1220.json`:
  `428e491a328d1779d6d6c79877af0ce798b7bafbb1e5b3b669a24a7f40d2d7b9`.
* `10944/out/mask_joint_h_1220.json`:
  `e9e6a5ffcdd5e214a9d676c83e272a16f93be6b174318e5f39bb547d22b636e3`.

| Job | RAM and time requested | Active seconds / peak MiB | Outcome |
|---|---|---:|---|
| GPUQ #10936 | 1 GiB, 5 min | 56 / 117 | T search only |
| GPUQ #10940 | 1 GiB, 10 min | 177 / 1024 | Cancelled |
| GPUQ #10943 | 1 GiB, 5 min | 89 / 370 | Exit comparison, exit 0 |
| GPUQ #10944 | 1 GiB, 6 min | 278 / 362 | H search only |
| RMQ #3284 | 1050 MiB, 4 min | 144.61 / 793 | Combined comparison, exit 0 |
| RMQ #3287 | 1050 MiB, 6 min | 147.28 / 789 | Three archives, isolated check, exit 0 |

Each job used one CPU, no GPU and low priority. GPUQ #10946 was the
single long H595 continuation, requested at one CPU, 5 GiB, 12 h,
low priority. `analysis/site_h595_resume.py` pins the #8450 price
plan, one-row prefix and the step-270 snapshot of row two. The mask is
`(14,−11,36)`, `p=119/200`, tilt `12661743/10000000`, cap 250,000,000.
GPUQ reported `CANCELLED` after 19,075 s, peak 5,120 MiB. The last
log line confirms the cancellation. There is no `exit.json`, and
the zero scheduler exit field does not certify success. The cause
is unknown. The previous concurrent queue has not been restored.

The [inventory](../results/followup_a100/bk_v2/cover/recovery_20261221/index.json)
lists ten files, 1,791,488,632 bytes. Its SHA-256 is
`40df894e2fc19adf3670a933e87b42b57a0b223bbac1aae4c98f014c319400a3`.
Remote and local digests matched for the log, the partial JSON and
all three binary snapshots. The three upper sums are approximately
0.9802733438766082, 0.9725046786698255 and 0.9711984280400405.
All are below 99/100 by integer comparison. The prefix retains
`complete: false, verified: false`.

* Prefix: `4ca2e773dcd6c9603bdb96febcb46a91f1438ae5f9907b6f723669759493819c`.
* Fourth row at 730/1389, 3,199,638 blocks, peak 186,975,191 logical
  slots: `6959b2e83fe879f8688c3a838067de784016fcd6a153cd1dcc29749ab8e1c741`.
* Static pair backend:
  `bde2030494398fc5aade77a30c1b1046e8788e59fd760d5266bf9ae195563dab`.

**Continuation on Пароварка.** The import test #3339 (1 CPU, 98 MiB,
6 s requested; 3.58 s, 52.8 MiB, exit 1) found no NumPy on that node.
[The worker](../analysis/site_h595_fourth.py) uses standard-library
Python and the static C++ program there. The local passes reconstruct
the rational prices and all prefix signatures and derive the fourth
input using the original driver. The first staging attempt #3344
(1 CPU, 1,280 MiB, 54 s requested; 20.25 s, 1,006 MiB, exit 1)
failed on a name collision in the CLI before launching the backend.
The corrected CLI, snapshot import, stop and restart and receipt checks
have [five offline tests](../analysis/test_site_h595_fourth.py).
RMQ #3350 (1 CPU, 1,240 MiB, 32 s requested; 23.53 s, 1,007.7 MiB,
exit 0) produced four files. The 76,107-byte input has SHA-256
`e9c6e0e70eda327e55a29dccd8240fc98d4e6008b25ea6ef2753c6ba88aa5b7e`.
With the protocol tag prepended the digest is
`52f3c248059e19219fd7ca4e4e2cd4755b98ba6aa2608c37477bf46c20a3c965`.
The worker, static executable and 533,361,016-byte snapshot were
checked against their sources. Remote #3352 (1 CPU, 3,328 MiB, 3 h,
requeue; 4,277.93 s, 2.15235 GiB peak, exit 0) resumed row 3 from
step 730. Local #3354 (1 CPU, 1,240 MiB, 35 s; 21 s, 1,006 MiB
peak, exit 0) checked the receipt and reconstructed the four inputs.
The last numerator divided by the scale reduces to
`4377575711104455/4503599627370496`. The [complete primary file](../results/followup_a100/bk_v2/cover/rmq/3352/out/priced_H595r14_long_12661743_pair.json)
has SHA-256 `d6c28bfddea90c2b4a52bca7a5ac44d851be9dd94cc6e48bb7a77b514fa2dcd1`.
Its four rows are strictly below `99/100` by integer comparison.
The first three remain available in the unchanged incomplete prefix.

**H595 and T405: remaining checks, 21 December 2026.** Local RMQ
#3392 (1 CPU, 1,220 MiB, 32 s; 24 s, 1,000 MiB peak, exit 0)
staged [the separate H integer replay](../analysis/site_h595_integer.py).
The 124, 124, 126 and 126 selectors have the same four price hashes
as the primary rows. The manifest digest is
`6da91fb50f40fb2fa6cefde4ee3992be8b81058e2725ed594bb7593714abc425`,
and the static backend digest is
`b338642f9e8a0872ee88417688189838f2d2e3f9a18c238e44bee06d8e36fe6e`.
The [H plan](../results/followup_a100/bk_v2/cover/plan_H595r14_long_12661743.json)
uses `119/200`, `(14,-11,36)`, `12661743/10000000`, with state caps
250 million (primary) and 85 million (integer). Remote RMQ #3397
on Пароварка (1 CPU, 7 GiB, 16 h, low, requeue) completed four
1,389-step rows without a restart in 34,501.25 s, peak 5.76578 GiB
and 58,317,551 states. Local #3404 (1 CPU, 1,240 MiB, 35 s; 24 s,
1,004 MiB peak) [checked the receipt](../analysis/site_h595_collect.py)
and the four directed comparisons. Both exited successfully.

For the [T plan](../results/followup_a100/bk_v2/cover/plan_T405r9_long_10817.json)
at `81/200`, `(9,-15,32)`, `10817/10000`, the [integer report from
GPUQ #8445](../results/followup_a100/8445/out/priced_T405r9_long_10817_integer.json)
has SHA-256 `b25a77371f72763e59f712ba141f27b1db721cfe0dc1dca3db7d93fc60e215c2`.
The peak was 12,825,071 states under a cap of 29 million; every row is
below `983252579/1000000000`. GPUQ #12222 on the A100 server was
cancelled after 3,434 s with 8,772 MiB peak RAM (cap 2,050,000,000,
CPU only, 1 CPU, 11 GiB, 16 h, low, requeue). There was no `exit.json`
and no completed row. The zero exit code in the scheduler listing
does not establish success for a cancelled job. No other large server
job was submitted alongside this one.

RMQ #3415 (1 CPU, 120 MiB, 4 min; 166.62 s, 74.4 MiB peak)
recovered [seven files](../results/followup_a100/bk_v2/cover/recovery_20261221_T405/index.json),
2,058,926,432 bytes. The index SHA-256 is
`31a0eb4edea91f8b43fb249e1a55dc33f61d031bed18db99f20a12f91df03384`.
The 2,058,923,592-byte primary snapshot at step 348 of 816 in row zero
has SHA-256 `65efd04f4e72e18ab1f1bfccdc93c2863a5bc43c7ada5911c76fb4edb73fa161`.
RMQ #3418 (1 CPU, 145 MiB, 80 s; 55.65 s, 107.2 MiB peak)
prepared 123 checked snapshot chunks. The [portable worker](../analysis/site_t405_pair.py)
uses the manifest digest
`cd56e46422f904c640249a279d290271ec9ca6392ef02077a2675582e34af54d`
and the backend digest
`e82a3c99816705b455f9476421950b55f2ab2a5e5af3d53e54590b74e6440e35`.
The two builds agreed on four small inputs. All 920 selector prices
matched #8445.

RMQ #3419 (remote #320 on Пароварка, 1 CPU, 11 GiB, 22 h, low,
requeue) completed all four rows in 22,277.882 s without a restart,
peak 6.56113 GiB and 1,194,521,971 logical slots. The normal transfer
supplied the transcript. A redundant log retrieval (#3562) failed after
23 s and supplied no inputs. Local #3424 (1 CPU, 180 MiB, 48 s; 22 s,
136 MiB peak) [authenticated the result](../analysis/site_t405_collect.py),
the four chained prefixes, the native inputs and the late T prices.
Both #3419 and #3424 exited with code 0. These two offline checks passed:

```powershell
python -B analysis/site_h595_collect.py 3397 --check
python -B analysis/site_t405_collect.py 3419 --check
```

### H595 and T405 plane interval

The eight finite row checks (Level A) give `0 < integer ≤ pair < 99/100`
at the original prices, with scales 2⁹⁶ and 2¹²⁸ respectively. The
selector hashes agree on all 500 H and 920 T entries. For H, #3550
and #3556 (each 1 CPU, 2,620 MiB; 63 and 61 s, 2.1 GiB peak) also
checked the 404 tube inequalities from #8408 and #3103. The offers
of #3190 and #3094 enter only after comparison with the actual rows.

| Input | SHA-256 |
|---|---|
| [H pair #3352](../results/followup_a100/bk_v2/cover/rmq/3352/out/priced_H595r14_long_12661743_pair.json) | `d6c28bfddea90c2b4a52bca7a5ac44d851be9dd94cc6e48bb7a77b514fa2dcd1` |
| [H integer #3397](../results/followup_a100/bk_v2/cover/rmq/3397/out/priced_H595r14_long_12661743_integer.json) | `eed922a143e2d5f7c8e233ff4e4398cc24170641e1e79431870a8203dcdea88c` |
| [H comparison](../results/followup_a100/bk_v2/cover/outer_H595_3397_3190.json) | `112502bb9be9e0c1477f98cb0d24e6e023714ca04cde12bfcb6bb3f063c9271b` |
| [T integer #8445](../results/followup_a100/8445/out/priced_T405r9_long_10817_integer.json) | `b25a77371f72763e59f712ba141f27b1db721cfe0dc1dca3db7d93fc60e215c2` |
| [T pair #3419](../results/followup_a100/bk_v2/cover/rmq/3419/out/priced_T405r9_long_10817_pair.json) | `d84ffb138a954c6d13a9a061833179fecbafb82b001a0847eb3679995aef303d` |
| [T comparison](../results/followup_a100/bk_v2/cover/rmq/3419/late_prices.json) | `2b1e4d56d7453333de4ef4a819dc99252728075264fde9c315a45418126b1079` |

At the initial prices the smaller macroscopic factor is
`1265670008513/1000000000000`, giving 4.244452754536. With the new
prices the maximum row sums are below 0.984388 for H and 0.998321
for T. The [price comparison](../analysis/site_price_transfer.py)
and the BK bound give

    exp(τ*) ≥ min(6337/5000, (108219/100000)³)
            = 1267390797867459/1000000000000000.

Indeed if p* ≤ 119/200 use H; if p* ≥ 119/200 use T at 81/200,
with three primitive steps in a unit of B. For each of the two
minima the [verifier](../analysis/site_h595_certificate.py) brackets
the logarithm by 32 and 33 terms of the alternating rational series
and tests both adjacent decimals for its reciprocal. This gives
the strict plane upper endpoint 4.220116245781 (Level C).

RMQ #3563 (1 CPU, 2,720 MiB, 5 min; 156 s, 2.2 GiB peak, exit 0)
checked 76 source files. It rechecked both signs and the lower endpoint
on H15/T11, including coverage of eight vectors on two tables with
1,838,608,655 states and 3,677,217,310 branches, 16 prior exit rows
and 1,952 selectors. The [result](../results/followup_a100/bk_v2/cover/precision_h595_t405_h15_t11.json)
is 73,597 bytes, SHA-256
`d4691cf31089317746f94437c7464c0e5716a8c840e567640e4ebc6c846ae84b`.

**Isolated verification.** Extract the [three earlier archives](#h596-plane-interval-and-cross-checks)
and [this fourth supplement](../results/followup_a100/bk_v2/cover/precision_h595_t405_h15_t11.zip)
into one empty directory. The latter contains 40 entries, including
`H595_T405.txt` and `H595_T405.sha256`, 486,442 bytes, SHA-256
`ed56a4a7ea969300cb315900ac33ab3df7123da9fd3765effafa8598868e6dc7`.
From the extraction root, using Python 3.11+ with assertions, NumPy
and SciPy:

```powershell
python -B -m unittest discover -s analysis -p test_site_h595_certificate.py
python -B -u analysis/site_h595_certificate.py --check results/followup_a100/bk_v2/cover/precision_h595_t405_h15_t11.json
```

RMQ #3571 (1 CPU, 2,800 MiB, 6 min; 162 s, 2.3 GiB peak, exit 0)
verified 246 distinct paths, ran 11 tests and reproduced the intervals,
coverage and JSON digest. The large integer sweeps and spectral checks
enter as saved independent reports; this isolated check repeats the
input, arithmetic and provenance checks. It does not regenerate those
tables. The separate archive below concerns a limitation of a different
T mask.

**Separate replay for Section 6.39.** Extract
[`triangular_v4_exact_selector_limit.zip`](../results/followup_a100/bk_v2/cover/triangular_v4_exact_selector_limit.zip)
into its own empty directory. It contains the argument, the two checks,
the tests and the saved inputs needed for those checks. Its 19 entries
include `README.txt` and `SHA256SUMS`; the ZIP is 443,535 bytes, SHA-256
`aa78de2bcccb19911df3d00ae0704910aabe22d4ddfa2cd8d0501613be0dbb0f`.
RMQ #3306 on Пароварка (one CPU, 94 MiB, 18 s requested; 12.20 s,
73.0 MiB peak, exit 0) checked the archive in isolation using only
standard-library Python, including all five tests, the 40 forms and
5,680 coefficients. The recorded T404 sweeps and H15/T11 spectral
bounds are inputs. This Level A replay addresses the obstruction to
one method; the four archives above supply the plane certificate.

### Reproduction

Here and below use fresh output names when repeating the search.
For #3085 and #3086 use the commands for #3071 and #3070 below with
`--inner-five` in place of `--split-envelopes`. The respective
`--occupation` and `--start` arguments are `59584/100000 125352/100000`
and `59524/100000 124755/100000`. For #3087 use the #3085 command
with `--occupation 59585/100000 --start 125368/100000`. For #3098 use
the same command with `--occupation 119171/200000 --start 125374/100000`.
Substitute the filenames above in both check commands.

For #3071 and #3070:

```powershell
$r = "results/followup_a100"
$d = "$r/bk_v2/cover"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0586_0604_h598_t404_h15_t11.json" `
  --rim-pairs --split-envelopes --reached-t --lift-h "$r/8408/out/H596_l14_w9.json" `
  --tube-pair "$r/8281/out/T402_l9.json" "$r/8343/out/T404_l9.json" `
  --occupation 59584/100000 --start 125308/100000 --out "$d/ready_3071_repeat.json"
python analysis/site_rim_certificate.py `
  --source "$d/paired_0584_0604_h599w9_t404_h15_t11.json" `
  --rim-pairs --split-envelopes --reached-t `
  --tube-pair "$r/8281/out/T402_l9.json" "$r/8343/out/T404_l9.json" `
  --occupation 5952/10000 --start 124708/100000 --out "$d/ready_3070_repeat.json"
foreach ($name in "ready_h586_h596_h598_t402_t404_h15_t11_59584", "ready_h599w9_t402_t404_h15_t11_5952") {
  python analysis/site_rim_certificate.py --check "$d/$name.json"
  python analysis/site_outer_crosscheck.py "$d/$name.json"
}
```

For #3068 and #3067 use `--rim-pairs --joint-weights --ring-t` with
the same source files and `--occupation 59589/100000 --start 1252955/1000000`
and `--occupation 5953/10000 --start 12468674/10000000` respectively.

For #3054 and #3055, with the source brackets identified by digest above:

```powershell
$r = "results/followup_a100"
$d = "$r/bk_v2/cover"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0586_0604_h598_t404_h15_t11.json" `
  --rim-ends --joint-weights --ring-t --lift-h "$r/8408/out/H596_l14_w9.json" `
  --tube-pair "$r/8281/out/T402_l9.json" "$r/8343/out/T404_l9.json" `
  --occupation 59589/100000 --start 1252887/1000000 --out "$d/tails_3054_repeat.json"
python analysis/site_rim_certificate.py `
  --source "$d/paired_0584_0604_h599w9_t404_h15_t11.json" `
  --rim-ends --joint-weights --ring-t `
  --tube-pair "$r/8281/out/T402_l9.json" "$r/8343/out/T404_l9.json" `
  --occupation 5953/10000 --start 12465/10000 --out "$d/tails_3055_repeat.json"
foreach ($name in "tails_h586_h596_h598_t402_t404_h15_t11_59589", "tails_h599w9_t402_t404_h15_t11_5953") {
  python analysis/site_rim_certificate.py --check "$d/$name.json"
  python analysis/site_outer_crosscheck.py "$d/$name.json"
}
```

For #3051 omit `--tube-pair` and both arguments in the first search,
use `--occupation 59593/100000 --start 125265/100000` and a fresh output.
For #3052 make the same omission in the second search and use
`--occupation 11911/20000 --start 124625/100000` and a fresh output.
For #3036 and #3041:

```powershell
$r = "results/followup_a100"
$d = "$r/bk_v2/cover"
python analysis/site_rim_certificate.py `
  --source "$d/paired_0584_0604_h599w9_t404_h15_t11.json" `
  --rim-ends --joint-weights --both-down --occupation 149/250 `
  --start 12443663/10000000 --out "$d/paired_3036_repeat.json"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0586_0604_h598_t404_h15_t11.json" `
  --rim-ends --joint-weights --ring-t --both-down `
  --lift-h "$r/8408/out/H596_l14_w9.json" `
  --mask-low-t "$r/8293/out/T402_s9.json" "$r/8281/out/T402_l9.json" `
  --occupation 2981/5000 --start 1252254/1000000 --out "$d/pair_3041_repeat.json"
foreach ($name in "paired_ends_h599w9_t404_h15_t11_596", "lift_h586_h596_h598_t402_t404_h15_t11_5963", "pair_lift_h586_h596_h598_t402_t404_h15_t11_5962") {
  python analysis/site_rim_certificate.py --check "$d/$name.json"
  python analysis/site_outer_crosscheck.py "$d/$name.json"
}
```

For #3045 remove `--both-down` in the first search, set `--occupation
5957/10000 --start 124560/100000` and use a new output. For #3043
replace `--joint-weights` by `--split-envelopes` in the second search,
set `--occupation 3279/5500 --start 1252425/1000000` and use a new
output. For #3037 use 5963/10000 and 1251961/1000000 in the second search.
The original #3026, #3027 and #3037 witnesses select the v1 detour
during replay. The #3041 and #3043 witnesses use v2. New searches
with `--ring-t` use Sections 6.22 and 6.23. For #3026 and #3027:

```powershell
$r = "results/followup_a100"
$d = "$r/bk_v2/cover"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0586_0604_h598_t404_h15_t11.json" `
  --rim-ends --joint-weights --ring-t --both-down `
  --mask-low-t "$r/8293/out/T402_s9.json" "$r/8281/out/T402_l9.json" `
  --occupation 11923/20000 --start 1251877/1000000 --out "$d/ring_3026_repeat.json"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0584_0604_h599w9_t401_h15_t11.json" `
  --rim-ends --joint-weights --ring-t `
  --tube-pair "$r/8281/out/T402_l9.json" "$r/8343/out/T404_l9.json" `
  --occupation 179/300 --start 1244329/1000000 --out "$d/ring_3027_repeat.json"
foreach ($name in "ring_h586_h598_t402_t404_h15_t11_59615", "ring_h599w9_t401_h15_t11_179_300") {
  python analysis/site_rim_certificate.py --check "$d/$name.json"
  python analysis/site_outer_crosscheck.py "$d/$name.json"
}
```

For the #3015 witness with the #3014 parent and for #3013:

```powershell
$r = "results/followup_a100"
$d = "$r/bk_v2/cover"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0584_0604_h599w9_t401_h14_t11.json" `
  --rim-ends --occupation 9547/16000 --start 124413/100000 `
  --tube-pair "$r/8281/out/T402_l9.json" "$r/8343/out/T404_l9.json" `
  --out "$d/ends_3015_repeat.json"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0584_0604_h598_t404_h15_t11.json" `
  --rim-ends --both-down --occupation 477/800 --start 125168/100000 `
  --mask-low-t "$r/8293/out/T402_s9.json" "$r/8281/out/T402_l9.json" `
  --out "$d/ends_3013_repeat.json"
$c = "$d/ends_h599w9_t401_h14_t11_t396_5966875.json"
python analysis/site_rim_certificate.py --check $c
python analysis/site_outer_crosscheck.py $c
```

To check #3013 substitute `ends_h598_t402_t404_h15_t11_59625.json`
in the last three lines. To check #3005 substitute
`ends_h598_t404_h15_t11_5963.json`. The single-occupation search for
#3005 omits `--mask-low-t` and uses 5963/10000 and 12516/10000.

For #3017 and #3019 start from the #3016 parent listed above:

```powershell
$r = "results/followup_a100"
$d = "$r/bk_v2/cover"
$p = "$d/branches_0586_0604_h598_t404_h15_t11.json"
python analysis/site_cover_bracket.py --check $p
python analysis/site_rim_certificate.py --source $p `
  --reuse-upper "$d/ends_h598_t402_t404_h15_t11_59625.json" `
  --out "$d/ends_3017_repeat.json"
python analysis/site_rim_certificate.py --source $p `
  --rim-ends --joint-weights --both-down --occupation 2981/5000 --start 125176/100000 `
  --mask-low-t "$r/8293/out/T402_s9.json" "$r/8281/out/T402_l9.json" `
  --out "$d/joint_3019_repeat.json"
$c = "$d/joint_h586_h598_t402_t404_h15_t11_5962.json"
python analysis/site_rim_certificate.py --check $c
python analysis/site_outer_crosscheck.py $c
```

For #2977, starting with the #2975 parent:

```powershell
$d = "results/followup_a100/bk_v2/cover"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0584_0604_h598_t404_h15_t11.json" `
  --both-down --occupation 149/250 --start 623/500 --neighbours `
  --per-contact --endpoint-bounds --hex-entropy --word-prices --inner-faces `
  --out "$d/rim_down_h598_t404_h15_t11_596.json"
python analysis/site_rim_paircheck.py "$d/rim_down_h598_t404_h15_t11_596.json"
```

For #2964 and #2965:

```powershell
$d = "results/followup_a100/bk_v2/cover"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0584_0606_r13_r8_t11_t401r9.json" `
  --occupation 2981/5000 --neighbours --per-contact --endpoint-bounds `
  --hex-entropy --word-prices --inner-faces --start 309761/250000 `
  --tube-pair results/followup_a100/8281/out/T402_l9.json results/followup_a100/8343/out/T404_l9.json `
  --out "$d/rim_faces_repeat.json"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0584_0604_r13_r9_h15_t11_t401r9.json" `
  --reuse-upper "$d/rim_faces_repeat.json" --out "$d/rim_faces_repeat_h15.json"
python analysis/site_rim_certificate.py --check "$d/rim_faces_h13_t9_h14_t11_2981.json"
python analysis/site_rim_crosscheck.py "$d/rim_faces_h13_t9_h14_t11_2981.json"
```

For #2956 and #2958, using new output names:

```powershell
$d = "results/followup_a100/bk_v2/cover"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0584_0606_r13_r8_t11_t401r9.json" `
  --occupation 4769/8000 --neighbours --per-contact --endpoint-bounds `
  --hex-entropy --word-prices --start 1239/1000 `
  --tube-pair results/followup_a100/8281/out/T402_l9.json results/followup_a100/8343/out/T404_l9.json `
  --out "$d/rim_hex_words_repeat.json"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0584_0604_r13_r9_h15_t11_t401r9.json" `
  --reuse-upper "$d/rim_hex_words_repeat.json" --out "$d/rim_hex_words_repeat_h15.json"
python analysis/site_rim_certificate.py --check "$d/rim_hex_words_h13_t9_h14_t11_4769.json"
python analysis/site_rim_crosscheck.py "$d/rim_hex_words_h13_t9_h14_t11_4769.json"
```

For #2936 and #2937:

```powershell
$d = "results/followup_a100/bk_v2/cover"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0584_0606_r13_r8_t11_t401r9.json" `
  --occupation 3279/5500 --neighbours --start 6190677/5000000 `
  --tube-pair results/followup_a100/8281/out/T402_l9.json results/followup_a100/8343/out/T404_l9.json `
  --out "$d/rim_neighbours_repeat.json"
python analysis/site_rim_certificate.py `
  --source "$d/branches_0584_0604_r13_r9_h15_t11_t401r9.json" `
  --reuse-upper "$d/rim_neighbours_h13_t9_h14_t11.json" --out "$d/rim_neighbours_repeat_h15.json"
python analysis/site_rim_certificate.py --check "$d/rim_neighbours_h13_t9_h15_t11_t396_3279.json"
```

For #2922, from the repository root:

```powershell
$d = "results/followup_a100/bk_v2/cover"
$r = "$d/rim_interpolated_h13_t9_h15_t11_t396.json"
python analysis/site_rim_certificate.py --check $r
python analysis/site_rim_crosscheck.py $r
```

Use `rim_interpolated_h13_t9_h14_t11.json` for #2924. To repeat the
search into a new file:

```powershell
python analysis/site_rim_certificate.py `
  --source "$d/branches_0584_0604_r13_r9_h15_t11_t401r9.json" `
  --occupation 2981/5000 --start 1237/1000 `
  --tube-pair results/followup_a100/8281/out/T402_l9.json results/followup_a100/8343/out/T404_l9.json `
  --out "$d/rim_interpolated_repeat.json"
```

For the five-contact comparison:

```powershell
$r = "results/followup_a100/bk_v2/cover/rim_h13_t9_h15_t11_t396.json"
python analysis/site_rim_certificate.py --check $r
python analysis/site_rim_crosscheck.py $r
```

For #2918 use the same two commands with `rim_h13_t9_h14_t11.json`.
For the earlier two-bit comparison #2900:

```powershell
$g = "results/followup_a100/bk_v2/cover/gates_0597194_h13_t9_h14_t11.json"
python analysis/site_gate_certificate.py --check $g
python analysis/site_gate_crosscheck.py $g
```

Both commands load the underlying certificate using its recorded
digest. For #2912 use `gates_0597180_h13_t9_h15_t11_t396.json`.
For the #2899 version use `gates_0597194_h13_t9_h15_t11.json`.
To check the underlying #2890 certificate alone:

From the repository root, with the raw files in `results/followup_a100`:

```powershell
$c = "results/followup_a100/bk_v2/cover/power_0584_0606_r13_r8_h15_t11_t401r9.json"
python analysis/site_cover_bracket.py --check $c
python analysis/site_certificate_crosscheck.py $c
```

The second command uses only the Python standard library. In the
verification archive its entry point is `python crosscheck.py $c`.
Run without Python's `-O` option, since this check uses assertions.

For the W = 14 and W = 11 comparison in #2876, use this command to build
a new record. A new search can choose other valid multipliers. To check
the recorded witnesses directly use `--check` on the corresponding JSON.

```powershell
$r = "results/followup_a100"
python analysis/site_cover_bracket.py --branch-caps --shift-grid 1000000 `
  --cover-secants --tube-shift --balance-rates `
  --bridge "$r/8214/out/H599_i13c.json" "$r/8227/out/H599_l13.json" `
  --bridge "$r/8215/out/H584_i13c.json" "$r/8232/out/H584_l13.json" `
  --bridge "$r/8292/out/T401_s9.json" "$r/8228/out/T401_l9.json" `
  --bridge "$r/8198/out/T394_c8p.json" "$r/8226/out/T394_l8.json" `
  --cover "$r/8242/out/H14_5909_10000.json" --cover "$r/8242/out/H14_591_1000.json" `
  --cover "$r/8242/out/H14_151_250.json" --cover "$r/8266/out/T11_2043_5000.json" `
  --cover "$r/8266/out/T11_52_125.json" --cover "$r/8266/out/T11_83_200.json" `
  --cover "$r/8266/out/T11_409_1000.json" --out "$r/bk_v2/cover/branches_rebuilt_r13_r8_t11_t401r9.json"
```

For the optional full recomputation, build both C++20 programs with a
compiler supporting `unsigned __int128` and IEEE binary64 arithmetic.
The following is a single-threaded Linux example for a compute node.
Allow 14 GB of RAM for the R = 9 T exit in #2876. Preserve the
replay directory between restarts.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
c++ -O3 -std=c++20 -DSITE_COVER_GRAPH -fno-fast-math -ffp-contract=off analysis/site_cover.cpp -o site_cover
c++ -O3 -std=c++20 -DSITE_PAIR_MASSES -fno-fast-math -ffp-contract=off analysis/site_frontier.cpp -o site_frontier
python analysis/site_cover_bracket.py --check "$certificate" \
  --replay "$replay_directory" --cover-backend ./site_cover --exit-backend ./site_frontier
```

For a separate integer check, supply the selected quotient JSON files
as positional arguments, with tables from the preceding run:

```bash
c++ -O3 -std=c++20 -shared -fPIC analysis/site_cover_replay.cpp -o replay.so
python analysis/site_cover_replay.py --backend ./replay.so \
  --tables "$replay_directory/tables" --out "$replay_directory/integer.json" \
  "${covers[@]}"
```

For each matched exit/tube pair an independent integer recomputation
can instead start from the two JSON files alone. For example:

```bash
r=results/followup_a100
c++ -O3 -std=c++20 analysis/site_exit_replay.cpp -o replay_exit
python analysis/site_exit_replay.py "$r/8196/out/H599_i11p.json" "$r/8205/out/H599_l11.json" \
  --backend ./replay_exit --max-states 10000000 --out "$replay_directory/check_H599_r11.json"
python analysis/site_exit_replay.py "$r/8196/out/H599_i11p.json" "$r/8205/out/H599_l11.json" \
  --check "$r/8254/out/check_H599_r11.json"
```

`analysis/site_replay_audit.py` reads the certificate, the job index
and the list of integer reports. It requires a successful job, matching
digest and exit marker for each used file. It checks the two spectral
slacks and operator metadata for each used vector, and reconstructs
each exit protocol and directed comparison. It rejects any missing
quotient or unmatched pair. This is a check of saved results; it does
not repeat the C++ sweeps.

The two comparisons give plane bounds (Level C) under the hypotheses
above. The target values p* ≈ 0.5923 and a* ≈ 3.76 remain
extrapolations (Level E).

## Testing exits by cycles on site cylinders

This is an alternative to summing over the forks in Sections 6.37–6.38.
The [cycle test in the literature notes, §7](../research_notes/Коридоры%20и%20восстановление%20массивов%20в%20литературе/cylinders.md)
can be strengthened using breadth-first order. The following argument
is for H and T **sites**, with `W≥2`. It has finite checks below;
no improved plane interval is inferred.

**One extra lift per projection.** Use the exploration of Section 6.37
with a fixed order on the incident edges of each quotient vertex. Fix
a projection `y≠o`, and let `N_y` count distinct untested plane sites
in E projecting to y. Then `N_y≤1` on **both** graphs. The extra lift
differs from the tested lift by one turn in absolute value.

Indeed, suppose y was tested. When y is closed, all reached neighbours
of its lifts belong to a single tree avoiding y. When y is open,
remove its representative from the discovery tree. Every reached
neighbour touching an extra lift must be in the component of the root.
Otherwise its depth exceeds that of y, by at most one since it is
adjacent to y on the quotient. It would be a child of y. The child
edge already leads to the tested lift, and the covering is injective
on neighbours. This excludes an edge to another lift. The parent
that tested y also belongs to the root component.

Take any two distinct lifts touched from this component, including
the tested lift among the candidates. Their neighbours are distinct
by local injectivity. The tree path between them together with the
two edges to y projects to a simple cycle: the tree has one
representative per projection and the path avoids y. The winding is
the difference of the lift indices. A simple curve on the annulus
has winding 0 or ±1, by the Jordan curve theorem in the punctured
plane. Thus the indices are pairwise at distance one, allowing at
most two in all. The open case uses breadth-first search; the degree
of T alone would allow more contacts. The root cannot give an exit
by Section 6.37.

**A test using the other bits.** Delete y. Let C be the open root
component and `d(v)` the distance to the root in C. If y has no
neighbour in C, set both events below to false. Otherwise put
`m=min{d(v): v∈C, v adjacent to y}`. Let B be the event that a
simple cycle of nonzero winding through y has all its other sites in
C, and one of its two neighbours of y has distance m. Let B₂ require
in addition that the other neighbour have distance at most `m+2`.
Both events are independent of the bit at y. Then

```
E[N_y | all bits except y] ≤ (1−s) 1_B + s 1_{B₂}.
```

Use the parent of y and a neighbour of the extra lift in the preceding
cycle argument. The parent has distance m by breadth-first discovery.
If y is open the other neighbour has depth at most `m+2`, and its
shortest tree path avoids y. This gives the inequality by averaging
over the two states of y. In particular a factor `1+s` for T is
unnecessary. Replacing the simple path between the two neighbours by
any walk of the required winding parity in C gives an upper bound.
A double cover used for this purpose must assign the **same**
occupation to both copies of each vertex.

**Exact version.** Select each shortest path by lexicographic order
of its successive edge choices. This is the path selected by the
ordered breadth-first queue, by induction over levels. Choose the
first possible path to y via a neighbour at distance m. For each
other neighbour v in C, append `v→y` to its selected path in C and
compare the resulting lift of y with the first one. If y is closed,
a different lift suffices. If y is open, require also that the
selected path to v in C precede the path to v via y, first by length
and then by the same order. Every competing path using y has length
at least `m+2`, with equality only if it arrives at y in `m+1` steps
and then uses the edge to v. A repeated vertex in the proposed route
via y makes it strictly longer than a path avoiding y. This comparison
is exact. Count success for **any** v only once.

**Finite windows.** Choose rational `z>1`, `λ=r log z`, with `r=1`
for H and `r=3` for T. Let b be a certified upper bound on the
survival multiplier per primitive row with `bz<1`. For each root
orbit i write `C_i=W Σ_l c_il` as in Section 6.37. Count the weighted
exits `z^j N_y` for `|j|≤J` in the induced window `|j|≤L`, `L>J`.
Use the original random root and the same order restricted to this
window. Add the following two error bounds to that expectation:

```
C_i [(bz)^(J+1)/(1−bz) + (b/z)^(J+1)/(1−b/z)],
W q (Σ_{j=−J}^J z^j) · 2s C_i b^(L+1)/(1−b),
```

where q is the number of orbits per cell (2 for H, 1 for T).
For the first bound, any exit projecting to y forces `o↔y` after
opening y. This event has probability `P(o↔y)/s≤c_il b^|j|`.
For the second, the actual breadth-first decisions inside the window
are unchanged unless the open root cluster reaches an exterior site.
The quotient two-point bound and a union bound give probability at
most `2s C_i b^(L+1)/(1−b)` for this. The first factor bounds all
retained weights using `N_y≤1`. Make this comparison on the actual
exploration **before** bounding the inside expectation by the B and B₂
events. No monotonicity in the window size of a shortest-path condition
is assumed. A corrected sum below one for every i implies `τ≥λ` by
Section 6.37. Each occupation requires its own finite expectation
and certified spectral bound b.

**Finite controls (Level A).** The [enumeration](../analysis/test_site_cylinder_cycles.py)
uses all assignments with the middle-row root open, two opposite
edge orders, both states at y, and independent simple-cycle and
double-cover searches. An entry counts pairs `(configuration,y)` with
`y≠o`. The forced event connects o to the forcibly opened y on a
winding cycle. The distance test uses B for closed y and B₂ for open
y. The last column retains these distance conditions but allows walks.

| Graph, width × rows | Pairs | Forced | B | Distance test | Parity |
|---|---:|---:|---:|---:|---:|
| H, 2 × 3, orbit 0 | 22,528 | 4,384 | 4,096 | 3,856 | 3,878 |
| H, 2 × 3, orbit 1 | 22,528 | 4,384 | 4,096 | 3,856 | 3,878 |
| T, 2 × 5 | 4,608 | 2,152 | 2,152 | 2,152 | 2,152 |
| T, 3 × 4 | 22,528 | 4,784 | 4,784 | 4,304 | 4,304 |

All 72,192 pairs passed the multiplicity and event-inclusion checks
and both orders agreed with the exact deleted-graph rule. These
unweighted counts give no estimate of the cost or gain at H15/T11.

### Truncation at the target rate on H15 and T11

The tail bounds can be checked at the two complementary **trial**
occupations `5923/10000` and `4077/10000`. No assumption on the
location of the plane crossing is needed. Write `a₀=3.665644514600`
for the certified lower endpoint. The rows below use `r log z >
1/(a₀+1/10)` and `bz<1`. The last two columns bound the omitted sum
and the change of the retained sum at the boundary, respectively.
These are dimensionless errors in the exit test.

| Quotient | b per row | z | J | L | Sites in window | Outside | Boundary |
|---|---:|---:|---:|---:|---:|---:|---:|
| H15, either root | 1529/2000 | 8151/6250 | 5000 | 5020 | 301,230 | 0.004714122264 | 0.000032304295 |
| T11 | 913/1000 | 13657/12500 | 5500 | 5600 | 123,211 | 0.004808857452 | 0.000001488038 |

For H use the two upper bounds `b₀,b₁` on the same quotient at
`s₀=1183/2000,s₁=603/1000` from #8276/#8353. Take `θ=8/115`,
`s=(1−θ)s₀+θs₁`. For an assignment in a primitive row with k open
sites put `w_k(u)=u^k (1−u)^(30−k)`. The required inequalities are

```
w_k(s)^115 b₀^107 b₁^8 < b^115 w_k(s₀)^107 w_k(s₁)^8,   0≤k≤30.
```

Indeed, bound each row likelihood by its geometric interpolation
times the largest likelihood ratio. Multiply along a path, sum over
surviving paths by Hölder and take roots in the number of rows.
The log ratio is affine in k, so the two extreme values suffice.
For T use monotonicity up to `2043/5000` and the upper multiplier
**per B** from #8266/#8317, which is less than `(913/1000)³`.

The [producer](../analysis/site_cycle_window.py) bounds the log by
the odd series through degree 13 in `(z−1)/(z+1)`. It extends the
lower endpoint in the retained weight sum to minus infinity and
rounds both errors up on a grid of step `10⁻¹²`. The [separate
check](../analysis/site_cycle_window_check.py) tests all 31 likelihood
ratios, compares exponentials using a Taylor upper bound, and rounds
up at each row on a `2⁻¹²⁸` grid, visiting every retained weight.
Both use the spectral inputs of the H596 certificate. Neither
recomputes its large transfers.

**What remains.** If the expected weighted exit sum in the finite
window, restricted to `|j|≤J`, is at most `99/100` for **each** of
the two H roots and the T root, the corrected sums are below one.
This would imply `τ* ≥ min(log z_H,3 log z_T) > 1/(a₀+1/10)` and
hence an interval of width below 0.1. No such interior expectation
has been evaluated on these windows. The test may fail even for
exact interior expectations.

**Level A, arithmetic only.** RMQ #3324 (`bk2-cycle-tails`, one CPU,
39 MiB, 4 s requested; 1.06 s, 48.2 MiB peak, above request) produced
the [record](../results/followup_a100/bk_v2/cover/cycle_window_h15_t11_p5923.json).
RMQ #3333 (`bk2-cycle-tails-replay`, one CPU, 59 MiB, 3 s requested;
1.03 s, 47.0 MiB peak) checked it. Both ended with code zero. SHA-256:
`641cf7a2696f8231d0a8e7c81e2e7281c940a2809aa75d9fef40f4f12d1eeca9`.
RMQ #3338 (one CPU, 60 MiB, 3 s requested; 1.02 s, 48.1 MiB peak,
exit 0) repeated `--check` on the retained file with the same digest.
The record still has `interior_expectations_evaluated: 0`.
With the three H596 archives extracted together, also supply the two
scripts, [tests](../analysis/test_site_cycle_window.py), the record and
`analysis/site_quotient_unordered.py`. Run from that root:

```powershell
$file = "results/followup_a100/bk_v2/cover/cycle_window_h15_t11_p5923.json"
python analysis/site_cycle_window.py --check $file
python analysis/site_cycle_window_check.py $file
python -m unittest discover -s analysis -p test_site_cycle_window.py
```
