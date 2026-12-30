# Identical neighbourhood counts and different percolation thresholds

This is a working proof for the triangle–hexagon mosaics. It uses the
coordinates of [the corridor note](../paper/rare_corridors_journal.md).
The endpoint example in Section 1 is independent of the estimates of
p* and a*. Section 2 supplies the crossing argument for intermediate
thresholds, including the site matching case. Section 3 applies it to
arrays with the same local statistics. Section 4 gives a construction
where the common observation radius stays proportional to the period
even for a continuum of limiting thresholds. Section 5 treats the
half-period construction. Sections 6–8 summarize the stronger results
in Sections 10.6–10.21 of the paper, including the distinction between
two prescribed limits and one observation allowing a whole interval.

## 1. An extremal pair

Write t and h for the thresholds of the triangular lattice T and the
honeycomb lattice H, respectively, in either bond or site percolation.
Every graph below contains H and is contained in T, so t ≤ p_c ≤ h.
Delete only vertices of colour zero in a proper three-colouring of T.
Each deletion replaces six unit triangles by one regular hexagon.
The deleted sites are pairwise nonadjacent. The result is a tiling of
the entire plane. Use A = e₁ + e₂, B = −e₁ + 2e₂ as the coordinate basis;
the colour-zero sites have integer coordinates.

**Claim.** There are two sequences of doubly periodic tilings, with a
common period cell of side N in these coordinates, whose rooted balls
have exactly the same multiplicities for every radius r ≤ ⌊N/32⌋.
This holds even with the orientation and all relative vertex positions
retained. Both sequences have local weak limit T under a uniform vertex
of the period cell. Their thresholds tend to t and h, respectively,
simultaneously for the site and bond models.

**Construction.** Take n divisible by four, N = 2n and
W = ⌈(log n)²⌉. Take n large enough that W ≤ n/8. Subdivide the plane
into cells indexed by (i,j) ∈ ℤ², of side n. In each cell keep the
colour-zero sites in [b,b+n−W)² relative to its lower left corner,
b = ⌊W/2⌋. Delete all others. The resulting gaps have width W.

On a selected side restore the deleted colour-zero sites across the
gap on the middle half of the side. For example the right side of
cell (i,j) has the following rectangle:

    (i+1)n − ⌈W/2⌉ ≤ x < (i+1)n + ⌊W/2⌋,
    jn + n/4 ≤ y < jn + 3n/4.

Use the transposed rectangle for an upper side. Select sides as follows:

| Array | Right side of (i,j) | Upper side of (i,j) |
|---|---|---|
| Grid | j even | i even |
| Blocks | i even | j even |

The grid has through connections along each even row and column.
In the block array the restored sides connect only cells in the same
two-by-two block.

**Exact counts.** Count first in the ambient T, including a special
symbol for a missing root. Every step changes either coordinate by at
most 2/3. The rectangles for distinct sides, including translates
across the period seam, are separated in the coordinate maximum norm
by at least n/4 − ⌈W/2⌉ > 2⌊n/16⌋ for large n. An ambient ball of radius
⌊n/16⌋ can therefore see at most one modification. For a given orientation
the change in the histogram from restoring a rectangle is independent
of its position: the original tiling has periods nA and nB. These
changes add because the affected root sets are disjoint. Each array
has two restorations of each orientation per period. Discard the
missing roots. An induced graph ball is a deterministic function of
the marked ambient ball of the same radius. This proves the assertion
for all the radii at once. For any fixed r the fraction of roots that
can see a deletion is O((W+r+1)/n), proving local convergence.

**Threshold of the grid.** The cells in each even row contain a
continuous strip of T through their middle third, with a fixed lattice
margin to spare. The same holds for even columns. At fixed p > t,
longitudinal crossings of rectangles of length O(n) and width c n in
these strips have failure probability O(n² exp(−c′n)): a failure gives
a transverse subcritical crossing of closed dual bonds or closed
triangular sites. Take a square about each strip intersection, extend
the rectangles between consecutive squares across both end squares,
and require both directions inside each square. The transverse and
longitudinal crossings meet by planarity. These local events have
bounded dependence range in the square grid of intersections and
probability tending to one. [Liggett–Schonmann–Stacey](https://doi.org/10.1214/aop/1024404279)
gives percolation for large n. Thus the threshold tends to t.

**Threshold of the blocks.** Every seam between two-by-two blocks
retains a full gap of width W. Enlarge a block by W/8 on all sides.
The annular region between its two boundaries, with a fixed lattice
margin, lies in H. For fixed p < h, an open crossing of this region
has probability at most C n² exp(−cW) by subcritical exponential decay.
An infinite self-avoiding open path visits infinitely many blocks,
each with such a crossing. Among any ℓ distinct blocks at least ℓ/9
have indices in one residue class modulo three in both coordinates;
their crossing events are independent. The union bound over at most
8^ℓ nearest or diagonal block paths from a fixed block excludes an
infinite path for large n. Hence the threshold tends to h. ∎

For bonds the limiting difference is 1 − 4 sin(π/18). For sites it is
p_c^site(H) − 1/2. Both are the largest differences allowed by
H ⊂ G ⊂ T. The same argument for a prediction rule that reads the
common histogram gives worst-case absolute error at least half this
difference in the limit, by the triangle inequality.

## 2. Local crossings at logarithmic width

The following details make the independent-window step of the
[corridor proof](../paper/rare_corridors_journal.md#5-lower-bound-percolation-when-a-tau_lp1)
explicit. The dyadic construction comes from the
[earlier proof](../paper/rare_corridors.md). Write q for the occupation
in the graph being explored. Its background L is subcritical. In the
direct site problem L = H and the islands are T. In the site matching
problem L = T and the islands are Hᵐ.

**The matching case.** The planar mosaics contain H and add vertices
adjacent to their six face corners. They are one-ended, two-connected,
amenable and quasi-transitive with periodic duals. The site matching
identity follows from [Grimmett–Li, Theorem 1.1(a) and Remark 1.4](https://arxiv.org/html/2203.00981).
Represent a matching clique in a hexagon by restoring its centre
as a deterministically open vertex of T. A step in the clique can be
replaced by two steps through the centre, and a visit to the centre
can be contracted. Centres are pairwise nonadjacent. This preserves
connectivity among occupied original vertices and existence of an
infinite cluster. In an Hᵐ island all the centres are open and the
remaining vertices have independent occupation q. The closed sites
there form ordinary H percolation with parameter 1−q < p_c^site(H).
The triangular crossing alternative therefore gives the required
exponential bound on failure of island crossings. The open crossings
can be glued in this planar representation before contracting the
centres. In a direct T island the closed sites instead form subcritical
T. For bonds in triangular islands the obstruction is a closed dual
crossing. These statements use the specified island geometries.

**Bridge.** Let d/log n → a ∈ (0,∞) and a τ_L(q) < 1. Choose ε > 0
with a(τ_L(q)+ε) < 1. The normal period D = 2B−A has height 2.
By reflection, convexity and subadditivity, a sufficiently large
fixed k gives a connection from o to o+kD with probability at least
exp(−2k(τ_L(q)+ε/4)). Enlarge a fixed finite box until the probability
for paths inside it is at least exp(−2k(τ_L(q)+ε/2)). Translate by kD
and concatenate ⌊d/(2k)⌋−O(1) such boxes wholly in the pure corridor.
Two bounded end paths reach prescribed island terminals. The
always-present H supplies these paths in the site and direct bond
models. In the dual bond case a bounded line segment across the
interface meets only boundedly many faces. The FKG lower bound is
c exp(−(τ_L(q)+ε)d). The tangential displacement and support are O(d).
This uses the actual period D, avoiding any assumption that half of D
is a lattice period. For d = o(log n) a deterministic O(d+1) path
alone gives n^(−o(1)).

**Independent events.** At each end take the inward coordinate u from
the island boundary and tangential coordinate v from the terminal.
Choose a large fixed d₀ and dyadic r = 2ᴶd₀ ∈ [K log n,2K log n).
For t′ = d₀, 2d₀, …, r require inward crossings of

    [t′,4t′] × [−t′,t′].

For consecutive scales join them with a transverse crossing of
[5t′/2,7t′/2] × [−3t′,3t′]. Connect the first crossing to the terminal
by opening a fixed finite patch. These rectangles have overlap with
room for a fixed discretization margin. The sum of failure probabilities
of all rectangle crossings is bounded by
Σ C(2ʲd₀)² exp(−c 2ʲd₀) < 1/2 for sufficiently large d₀.
By FKG, the terminal connection has probability bounded below by a
positive constant independent of r. The final crossing goes through
the *entire* band at depths [2r,3r].

A window asks for the bridge and the two local terminal connections.
It makes no test of a common frame. Space windows by C(r+d+1);
on a central side segment of length c n there are Ω(n/log n)
disjoint trials. The probability all fail is at most exp(−n^δ) for
some δ > 0 and large n. Separately require four long crossings in
the bands at depths [2r,3r], extending through their corner overlaps.
Failure costs at most C n² exp(−c r), smaller than n^(−M) for any
prescribed M by choosing K. Whenever the frame exists, the two local
paths meet the corresponding frame crossings. A union bound combines
frame and window failures, without conditioning on the frame.

For the complementary inequality, make the islands and their bounded
interface layers deterministically connected and open. The remaining
variables are pure background variables. Two successive transitions
along a simple path now have disjoint random witnesses even for sites.
The half-plane estimate and BK give a bound s⁽ˡ⁾ on a chain of ℓ
transitions, where s ≤ C n exp(−(τ_L(q)−ε)d) for a regular array:
there are O(n) starting positions and a further coordinate distance
of at least n(j−1)−O(1) to the j-th ring of 8j islands. Thus percolation
is excluded when a τ_L(q) > 1. The background alone is subcritical.
The endpoints in the threshold limit use p_c(T) ≤ p_c(G) ≤ p_c(H),
which follows from graph inclusion. These arguments require no claim
at equality a τ_L(q) = 1.

## 3. Tuning the threshold while holding the histogram fixed

Use m by m cells of side n, N = mn, with 2 ≤ m ≤ (log n)² + 2.
Choose widths 0 ≤ d₀ ≤ … ≤ dₘ₋₁ = W ≤ n/8. In the middle half of
each side leave a gap of the assigned width d, restoring the rest of
the width-W rectangle. The retained gap around a seam coordinate x₀
is [x₀−⌈d/2⌉, x₀+⌊d/2⌋). The centring convention makes these intervals
nested. On the remaining part of each side leave width W unchanged.

For each k = 0,…,m−1 use every rank exactly m times in each orientation.
The right-side ranks obey two conditions:

* on row j = 0 modulo m they are at most k;
* on the boundary i = m−1 modulo m they are at least k.

For k < m−1 put rank k throughout row zero, then place the remaining
ranks, each repeated m times, in descending order down columns starting
with column m−1, omitting row zero. For k = m−1 use rank i in column i.
Use the transposed assignment for upper sides. The argument in Section 1
gives identical patch counts up to radius ⌊n/16⌋ for all k, since each
orientation and width has the same multiplicity.

Let W = o(n) and dₖ/log n → a; the selected k may vary with n.
The direct array has the same limiting threshold as a uniform array
at coefficient a:

* Every outer seam keeps at least dₖ layers. Filling the interior of
  each m by m block up to that gap only increases connectivity and
  gives the regular array of period N with width dₖ. Here log N/log n → 1.
  This proves the lower bound on the threshold. For a = ∞ the annulus
  estimate of Section 1 suffices; for a = 0 use inclusion in T.
* Row zero and column zero in each block contain a grid of sides with
  gap at most dₖ. Reduce these middle segments to identical width dₖ
  by deleting any excess restored sites. In the middle third of the
  segments there is room for the disjoint trials of Section 2. If W
  exceeds r, the terminal paths must also cross the restored extension
  into the main island. To do this, use one tangential crossing of the
  [2r,3r] band measured from the tip of the extension, spanning the
  middle third, and one inward crossing of width n/12 down its centre
  to the main island frame. Extend the inward crossing from depth r
  at the tip to depth 4r in the main island. It intersects both bands.
  Its failure costs at most C n² exp(−c n/12) by a transverse closed
  crossing. The same construction works for W ≤ r. Restrict trials to
  the middle quarter to leave a margin. All these common crossings
  are tested separately from the trials. At a fixed supercritical
  island parameter with a τ_L(q) < 1 the failure probability per side
  is O(n^(−3)). A union bound over O(m²) sides and frames per block
  still tends to zero. Intersections of the grid are linked by chains
  of m such sides. The block events have uniformly bounded dependence
  range, so the same domination argument proves percolation.

Consequently for each fixed p ∈ (t,h), taking a = 1/τ_H(p) gives limit
p, by strict monotonicity on either side. One can choose **one list**
of widths for all targets: take m = ⌈(log n)²⌉+1 and dⱼ = j.
Then k = ⌊a log n⌋ works eventually, and the extreme ranks give t and h.
The common tested radius grows as N/(16(log N)²) asymptotically.
For any two specified targets one can instead take m = 2 with their
two widths, obtaining radius ⌊N/32⌋. In both cases each fixed-radius
local limit is T.

The same histogram argument works on complementing the set of
colour-zero deletions in every array, now with local limit H. For
sites pass to the matching representation in Section 2: the triangular
island regions in the direct construction become regions of deterministic
centres, with subcritical T between them. Enlarging such a region
increases connectivity at q. The same proof gives the complementary
threshold curve of the corridor note at 1−q. The site rate comparison
uses the common B unit, hence the primitive T rate carries factor three.

**Finite checks.** `analysis/test_corridor_locality.py` enumerates
marked ambient balls with orientation and root colour retained. It
checks the two assignments for widths (0,4) and (1,3), all three for
(0,1,4), and all four for (1,2,3,4), as well as their complements
at n = 32, r = 2. These are Level A checks of the finite construction.
The limiting statements above use the analytic argument.

```powershell
$env:PYTHONPATH = 'analysis;run'
python -m unittest -v test_corridor_locality
```

## 4. A linear radius for the entire family

[Theorem 3](../paper/rare_corridors_journal.md#101-all-limiting-thresholds-at-the-same-observation-radius)
uses M = 2b+m parallel strips of pitch D = ⌊L/M⌋ between squares of
side L = ⌊2N/3⌋. Here W = ⌈(log N)²⌉, m = W+1 and b = m².
The second cuts on the middle m strips have widths 0 through W.
Filling exactly one of their first cuts selects a width k.
The local count argument compares each modification with the common
array before filling. A root whose ball sees the modification can see
many neighbouring strips. The pattern of first cuts in its entire ball
is translation equivalent for every allowed selection, since only the
second cuts encode the different widths. The full support of a ball
meeting a restoration lies within 4r/3 of the rectangle. Placing the
cuts at L+2W and N−2W leaves a longitudinal margin N−L−5W between
them. The transverse margin to the ends of the strip array is at least
bD. Both margins divided by N converge to 1/3, so both exceed 4r/3
for every fixed c < 1/4 and r ≤ ⌊cN⌋ once N is sufficiently large.
The support may enter the adjacent large square, where all colour-zero
sites are present. For a horizontal restoration its second coordinate
stays in [0,MD), so it cannot meet a vertical restoration or cut.

The period in this assertion is intrinsic. The hexagon centres force
periods to be integer vectors in the given coordinates. The rows with
at most 2W deleted centres per period are exactly the band intervals
in I. Their cyclic pattern has one longest gap, ending at zero.
The same holds for columns. Thus both components of every translation
are multiples of N, including for an oblique translation. For either
model the finite sets of thresholds converge in Hausdorff distance to
the full interval, by approximating any fixed finite net point by point.

For the lower bound on the threshold, fill the unused second cuts and
attach each remaining strip segment to the square at its end. Perpendicular
strips near a corner attach to the same square. All other pairs of
segments from different squares have a gap of at least k in some
coordinate. An inner square in a corner has margin W. There are O(MN)
possible starting sites for a jump through H, so at a fixed subcritical
background occupation the extra factor M costs only O(log log N) in
the logarithm. For the upper bound on the threshold one selected strip
in each orientation supplies Ω(D/log N) trials. Its width also suffices
for the long connections: N² exp(−c D) tends to zero for every c > 0.
Only a bounded number of macroscopic connections per period are needed.

RMQ #3008 passed six tests (one CPU, 165 MB, 18 s requested; 8 s,
132 MB peak). `test_parallel_band_patch_counts` compares all choices
for (N,W,r) = (91,1,16), (131,2,24), (279,3,56). These small examples
use the indicated W in place of the asymptotic formula. Exact oriented
square words of the colour-zero field, including missing centres,
determine the triangular balls at all three possible root offsets and
on both masks. `test_triangular_balls_across_band_seams` also enumerates
all ambient triangular balls in the first example, for the direct and
complemented masks. `test_one_cut_per_band_separates_different_cores`
checks all pairs of rectangles in the enlarged regions. The tests
include the eight neighbouring periods. `test_bands_have_no_shorter_translation`
checks every cyclic shift of the row and column signatures in all three
examples. These are exact finite checks
(Level A); the argument in the paper treats arbitrary sufficiently large N.

**Context.** [Grimmett, Theorems 1–3 (1981)](https://www.statslab.cam.ac.uk/~grg1000/papers/aap13-314.pdf)
gives the logarithmic crossing criterion on the square lattice. At
fixed subcritical occupation the estimate of [Damron–Lam, Proposition
2.5](https://arxiv.org/pdf/2502.18235v2#page=13) puts any fixed crossing
probability level for a single homogeneous rectangle within `O(1)`
of `ξ log n` in width. The infinite network in Section 2 requires
connections between different crossings through the islands.
[Beringer–Pete–Timár, Example 3.7](https://arxiv.org/html/1609.07043v3#S3.Thmtetel7)
gives a failure of locality for periodically connected boxes: a
uniform vertex has local limit `ℤ²`, while a two-edge connection
between adjacent boxes gives the lower bound `1/√2` on the bond
threshold. Here a single observation at each N can allow a finite
set of thresholds approaching a whole interval.
[Easo–Hutchcroft, Theorem 1.1](https://arxiv.org/abs/2310.10983)
concerns vertex-transitive graphs. Here the number of vertex orbits
is unbounded. The comparison above concerns a uniform root in a
period cell and exact multiplicities at each finite period. This note
makes no priority claim.

## 5. One varying direction and a larger common radius

[Theorem 4](../paper/rare_corridors_journal.md#103-a-common-radius-asymptotic-to-half-the-period-parameter)
uses a different arrangement to give `r_N/N → 1/2` for every sufficiently
large integer period. The normalization matters: `NA,NB` have Euclidean
length `√3 N` and triangular graph length `2N`. Both the direct and
complemented families retain the exact oriented counts through `r_N`.
Section 10.5 of the paper gives a matching asymptotic upper bound on
the common radius for this family.

The difference between the selected horizontal bands is concentrated
near the midpoints of the horizontal periods. The changes selecting a
band are near the centres of the hexagonal period cells. Any ball
seeing a restoration stays in the region where the unmodified band
pattern repeats exactly. This uses the triangular graph norm on the
whole support of the ball. Trimming singleton intervals and keeping
one isolated centre per cell detects the full translation lattice.

Only the horizontal crossings involve a prescribed logarithmic
width. A vertical connection can be much rarer: the proof gives it
probability at least exp(−C(log N)⁸) per period. Over exp((log N)⁹)
columns one succeeds with high probability. The horizontal crossing
failure over this entire length still tends to zero. The dependence
range stays bounded when measured on the resulting rectangular blocks.
This separates the two connection estimates and preserves the very
same limiting functions of `k/log N` as in Section 4.

The finite controls in `analysis/test_corridor_locality.py` use small
values of `(N,W,D,r)` in place of the asymptotic formulas:
`(61,1,4,20)`, `(148,2,6,48)` and `(277,2,7,111)`.
They compare the background on the doubled ambient balls, check
that the marker is unique and compare all close pairs across the
period seams after filling the unused second cuts. The first example
also compares every rooted ambient ball for the two arrays and their
complements. These are finite checks; the proof for general N and
the percolation limits are in the paper. RMQ #3075 ran all nine
tests without skips (one CPU, 195 MB, 24 s requested; 14 s, 144 MB).
RMQ #3093 passed all ten tests, including a check over the entire
vertical linking column in every example and every choice of band
(one CPU, 180 MB, 22 s requested; 14 s, 130 MB peak). The check
locates the change of cell, counts the exceptional rows and verifies
both ends of each selected band. It tests finite geometry (Level A).

**Recovery at radius `⌊N/2⌋`.** Let `C=⌊N/2⌋`. A prescribed path with
steps `e₁ (e₁ e₂)^(C−1) e₂` joins two positions displaced by `CA`. If
the first is deleted, all internal positions survive. A ball rooted at
the midpoint therefore detects a pair of deleted sites by the presence
of the interior and the absence of both endpoints. The count drops by
`(D−W)(2k−𝟙{N odd and k>0})` from its value at `k=0`, on either array.
This detects the choice of band from the uncoloured oriented graph balls.
The common radius in this family is thus asymptotically a quarter of
the shortest translation in the ambient graph. Other families attain
larger radii for graph balls, as detailed below.

RMQ #3104 passed all twelve tests without skips (one CPU, 193 MB,
26 s requested; 15 s, 133 MB peak). The two added Level A checks use
actual breadth-first graph balls for `N=4,…,8` and count displaced
pairs for every band in each of the three larger examples, including
their complements.

## 6. What is held fixed?

The period lattice is exactly `Nℤ²` in the `A,B` coordinates. The
shortest translation has length `2N` in the triangular graph. All
fractions below multiply **N**. The observations are exact counts
over one period with orientation retained. A missing centre is
visible in a graph ball via a surviving neighbour; there is no
extra colour label on the root. In the joint observation the two
histograms are given separately, with no correspondence between
their roots. A marked ambient patch instead gives the deletion
bits on the triangular lattice, including sites no longer present.

At known N an exact normalized graph-ball law of radius at least one
recovers all counts. For `M` missing centres and `V=3N²−M` surviving
vertices the degree deficit at a uniform root has mean `d₀=6M/V`:
the missing centres are pairwise nonadjacent. Thus `V=18N²/(6+d₀)`.
This applies separately to the two laws and uses no root colours.
`test_radius_one_law_recovers_mass` checks every one of the 512 masks
at `N=3` using rational frequencies. Rounded frequencies can lose
the denominator.

There are two different requirements at each sufficiently large N.

* **A whole interval.** One observation must be shared by a family
  whose finite set of thresholds converges in Hausdorff distance to
  `[t,h]`. In particular its cardinality must diverge. A dense set
  of subsequential limits obtained by varying a single graph with N
  would not suffice.
* **Two limits.** For any chosen pair in `[t,h]` one may design the
  shared observation for that pair. In particular the two endpoints
  suffice for the minimax lower bound `(h−t)/2` for expected absolute
  error, even allowing a randomized estimate.

Here are the leading coefficients of the common radius. The first
column of results is sharp over **all** integer periods. The last
column gives the lower construction over all sufficiently large
periods and the recovery bound along sequences where the least prime
divisor of N tends to infinity. Lower constructions incur a loss `o(N)`;
the recovery bounds have an additive `o(N)` on those sequences.

| Observation | Whole interval | Two limits: construction / recovery |
|---|---:|---:|
| One oriented graph histogram | 2/3 | 4/5 / 4/5 |
| Two separate graph histograms | 7/12 | 21/29 / 14/19 |
| One or both, with local limit T for an observed graph | 1/2 | 2/3 / 2/3 |
| Marked ambient triangular patches | 1/2 | 2/3 / 2/3 |

**Lower constructions.** Theorems 5 and 6 use winding lanes, first on
a subsequence and then at every sufficiently large period. Changing
which lane is joined changes the effective gap. The direct family
converges locally to T and the complement to H. Their common graph
radii are asymptotic to `N/2` and `2N/3`, respectively, with detection
of the lane at the corresponding scale. The uniform curves of
Section 10.2 also locate the first crossing for these families.

For two prescribed limits, Theorem 7 compares modifications at
`0,X,X+Y` and `0,Y,X+Y`. The single contributions and pair contributions
to each count agree by translation and the displacement multiset.
The third mixed difference vanishes whenever no root in the common
upper graph sees all three supports. The order of the operations
chooses which gap controls percolation. This gives `3N/5−o(N)` in the
direct graph and `4N/5−o(N)` in its complement. Changing the slope in
Theorem 9 gives `2N/3−o(N)` for marked patches and both graphs at once.

Without a prescribed local limit, alternating dense and sparse lanes
slow travel in both graphs. A uniform **vertex** has limiting law
`(3/5)T+(2/5)H` in either graph: equal areas have three and two
vertices per cell. Theorem 10 gives `7N/10−o(N)` for two limits.
Theorem 12 moves the three modifications away from the diagonal.
The successive displacement approaches `(5/29,27/116)N`. For
`u=5/29, v=27/116`, the three competing travel costs satisfy

    3u/2+2v = 7(1−u)/8 = 1−v−u/4 = 21/29.

This gives the larger common joint radius in the table. The remaining
gap to recovery is `7N/551+o(N)`. For the whole interval the two
modifications of Section 10.13 instead approach `0,(N/3,N/3)`, with
slopes tending to infinity through `5,8,11,…` by increasing the period
cutoffs. The three nearest lifts give `7N/12−o(N)` in both histograms.

## 7. Why recovery differs for two limits and a whole interval

**Bounded number of arrays (Theorem 11).** Fix δ > 0. For every
displacement observe all ordered pairs of square words of radius
`⌊δN⌋`. The number of arrays modulo translation is bounded by a
constant depending only on δ. After decreasing δ if needed, take
`L=⌊δN/100⌋`, `R=100L`, `b=12L` and `C=⌈N/L⌉²`. For `L≥1` the
proof gives `C^(C+C²)`. A word occurring at most C times can serve
as an anchor. Otherwise every R-word has a nonzero period of maximum
norm at most L. Two independent local periods give a unique periodic
continuation on the smaller square. All centres with only one period
direction have parallel directions. The possible strip shifts satisfy
pairwise compatible congruences in a cyclic group, so the Chinese
remainder theorem gives one shift. Equality propagates to the doubly
periodic regions. The proof uses the full pair data, including offsets.

At any radius a fixed fraction above the first column, a small
positive δ suffices to read these pairs. In the joint case a prescribed
word includes the visits to colour zero along a path between the
centres. If j of y visits are missing, the other graph has y−j missing.
Choose the graph with the smaller count and use its midpoint as root.
This costs at most `⌈7N/12⌉+4⌊δN⌋+1`. A nonconstant word includes
an actual absence, fixing the root colour. Recover the two constant
counts by subtraction and sum out the path bits. This uses a
deterministic choice for each word, requiring no matching of roots.
Only bounded ambiguity is proved here. It rules out approximating an
interval with vanishing mesh and still permits distinct limits.

**Uniqueness via triples (Theorems 8, 9 and 13).** For prime N the
ordered point triple counts determine the binary array up to translation
by Fourier inversion. The support is closed under nonzero multiples;
the phase ratio on a supported basis determines it throughout the
support. The nontrivial geometric step is reading all these counts.
For one graph the covering radius `2N/5` for triples in the K norm
gives `2⌈2N/5⌉+1` graph steps. For marked ambient patches the bound
is `⌈2N/3⌉+2`. For a graph with M deletions and `N≥7`, the latter
bound costs at most `5⌈√M⌉` additional steps. It is sublinear in N
when the local limit is T.

For two separate histograms use three walks starting at the **same**
surviving neighbour of the junction, followed by bypasses chosen by
the word. For each arm, the two lengths add to `H₀+d`, where
`H₀=2 max(|x|,|y|,|x+y|)` and `d=max(|x−y|,|2x+y|,|x+2y|)`.
The longest pair of arms may change between the graphs. The two
inequalities (10.1) bound the sum of both diameters in either case.
This recovers all point triples at `⌈14N/19⌉+2` for every N. The
example with two successive displacements `(4/19,4/19)` shows that
the constant is sharp for (10.1). The best joint observation radius
for two limits remains open.

## 8. Arithmetic of the period and finite checks

The point triple argument need not work over a composite period.
Section 10.11 gives an example at N = 9 and uses larger letters to
recover arrays at odd prime powers. Section 10.19 reduces the extra
radius from `2⌊2N/(3p)⌋` to `2⌈⌊2N/(3p)⌋/2⌉` by using a hexagonal
set of offsets. Only the original three neighbour distances are
subject to the detour condition. Here and below p denotes the least prime
divisor, independently of the percolation occupation.

Let `D₃` be the minimum square radius for unique recovery of **all**
binary arrays from the ordered triples of square words at all relative
offsets; `D₃⁰` restricts to trivial translation stabilizer. Either
radius vanishes for prime N. Sections 10.16–10.18 prove for every
composite `N≥6`:

    ⌈N/(8p)⌉ ≤ D₃⁰(N) ≤ D₃(N) ≤ min(⌊N/2⌋,100⌈2N/(p−1)⌉).

The upper proofs allow arbitrary finite alphabets.
The data are the combinatorial three-deck of the colouring by
oriented square words ([Simon, Definitions 1.1–1.2](https://publications.rwth-aachen.de/record/698365/files/698365.pdf);
[journal article](https://doi.org/10.1007/s00373-018-1939-z)).
The shifts of the three centres are known; the common origin is
forgotten. On a p-group one word of multiplicity coprime to p on
the stabilizer quotient suffices by Simon's Theorem 2.31, with the
groups of order one and two immediate. The universal problem also
includes arrays for which all quotient word counts are divisible by p.
For the odd cyclic phase rule see [Keleti–Kolountzakis, Lemma 2.11](https://arxiv.org/html/math/0603415v1#S2.Thmtheorem11).

Theorem 14 first gives `O(N/√p)` by using a word with fewer than p
occurrences or extending periodic lines. Theorem 16 uses a word with
fewer than `p²/4` occurrences. At most one prime divisor of N can
divide its count, so only one primary component needs a separate
phase argument. The remaining periodic case uses the number of lines
containing a given word. This improves the radius to `O(N/p)` for all
composite periods. A square of radius R around each tested point costs
at most `4R` extra graph steps. Thus the recovery bounds in Section 7
extend to all sequences with p tending to infinity.

Theorem 15 uses separated marked points or three classes of columns
with different periodicities. It gives full-period arrays with
identical ordered triples for all `R<N/(8p)`. Hence a sublinear R
suffices for universal reconstruction by this procedure exactly when
p tends to infinity. The examples establish neither equality of full
graph-ball histograms nor a difference of percolation thresholds.
For bounded p the corresponding sharp recovery question for full
histograms remains open.

**Exact radius at odd prime powers.** Theorem 17 gives, for `N=pᵃ`
and `m=N/p`,

    D₃⁰(N) = D₃(N) = ⌈⌊m/2⌋/2⌉ = ⌊(m+1)/4⌋.

For example the radii for `N=9,27,81,125` are `1,2,7,6`.
The upper proof only needs a shape `E` whose differences cover
every residue modulo `m` in both coordinates. After quotienting by
the translation stabilizer, one translate of the shape can meet any
two cosets of the subgroup killed by p. A pair of letters from two
cosets with different directions of variation supplies the missing
third frequency direction. After translation, agreement on primitive
frequencies forces agreement on every pair with a nonconstant entry
on its coset. This determines the letters even on constant cosets.
At most five prescribed entries across three patches suffice.
The left, top and bottom sides of the square already suffice:
these `6R+1` offsets realize every displacement in `B_{2R}`.
The proof and an application to the minimum order are in
[Section 11.2](../paper/rare_corridors_journal.md#112-root-laws-and-triples-of-words).

The lower construction uses two sets of marks, one with period
`(0,m)` and the other with period `(m,m)`. Shifting the first one
preserves all point triple counts. The diagonal period prevents a
global translation between the two arrays. Below the stated radius
each square sees at most one mark, so its words retain this ambiguity.
The lower argument works whenever `p²` divides `N`, including `p=2`;
the equality above uses odd prime powers.

At `N=4` the two sets coincide with those of [Ball, pp. 4–5,
preprint](https://doi.org/10.5281/zenodo.25204215) after swapping both
axes and translating the two sets separately. In our coordinates
`(2,0)` exchanges each set with its complement. By Simon's Corollary
3.4 equality of pairs gives equality of triples. Scaling the marked
points by t into the torus of side `4t` preserves the triple counts
on the image subgroup; all off-subgroup marked displacements have
zero count. Since distinct marks are at least t apart, this also
gives the lower bound `⌈N/8⌉` for `4|N`.

[Cluff et al., Section 3.2](https://doi.org/10.3390/jcs10030119)
tested triples on the largest classes sharing directed pair counts
at a given size and density. On the four-by-four torus all three
ambiguous classes have size two, while the maximum at the same density
is four, up to translations and half-turns. The six-by-six pair in
[Section 11.2](../paper/rare_corridors_journal.md#112-root-laws-and-triples-of-words)
also lies in a class of size two below the maximum. Its two lifts have
different deterministic connectivity on the square grid. The graph
histogram results require separate arguments.

For binary arrays of side four, [Section 11.2](../paper/rare_corridors_journal.md#112-root-laws-and-triples-of-words)
lists a minimum supplement to the full directed triple table. Four
fixed four-point counts recover the translation class. The square
and the staircase recover it up to translation and a half-turn.
Counting occupied two-by-two squares alone in addition to triples
decides whether the periodic lift has an infinite occupied component
under nearest-neighbour adjacency. These minima concern the number
of individual counts, with no linear combinations or adaptive choices.

**Exact number of prescribed entries.** In Section 10.20, Theorem 18
gives `min(a+2,5)` for `N=pᵃ`, with `p` an odd prime. This number is
the same for the unrestricted cumulative set deck, for binary arrays
of full period and for prescribed letters from a finite alphabet.
It suffices to use three translates of the minimum square of Theorem
17, with at most two prescribed entries per translate. At a prime
square one pair and two singles suffice. Here the extra step in the
proof is to control the frequencies divisible by p. If primitive
singles lie in just two directions modulo p, at least one direction
must contain two different cyclic subgroups in the free rank-two
case. Their sums supply the missing frequencies.

For the lower bound at `p³`, assign three distinct residue classes
to a horizontal test, a vertical test and a diagonal congruence.
Move the diagonal by one residue in the middle digit. Any product
through order four involving the diagonal uses at most one of the
horizontal tests or at most one of the vertical tests. Summing away
that single test hides the move. Two horizontal, two vertical and
one diagonal test can detect it. Dilation gives the same conclusion
for all larger powers. The argument concerns full-period subsets
in rank two. The unrestricted upper bound of five for prime powers
already follows from the multiset problem. The placement of tests
inside the smallest three squares requires a separate argument.

**Powers of two and higher rank.** Theorem 19 (§10.21) determines
the unrestricted order on the square of side `N=2ᵃ`: two for `N=2`,
four for `N=4`, five for `N≥8`. On the binary full-period class only
the first value changes, to one: every such set on the four-element
torus is a singleton or its complement. For `N≥4` the radius bounds
are `⌈N/8⌉ ≤ D₃⁰(N) ≤ D₃(N) ≤ N/4`. The proof with four arbitrary
positions uses a Fourier product which need not be available at
the smaller radius. For instance no two of the four points of
`(N/2)Λ` fit in a square of radius `N/8` when `N≥8`.

For an abelian p-group of rank `r≥2`, at most `2r+1` prescribed
letters at unrestricted positions suffice. For `p=2`, the four
frequencies `jξ,ξ,ξ,−(j+2)ξ` with odd j give the ratios on all odd
multiples and the order condition. In the dual of the quotient by
the stabilizer, choose supported generators forming a basis modulo p.
In every relation the coefficients are divisible by p, so each can
be written as the sum of two units. The ratios therefore respect
all relations using at most `2r` entries. One further entry compares
an arbitrary supported frequency with its expansion.

On `∏ᵢ ℤ/p^{aᵢ}ℤ` with all `aᵢ≥2` and `∏ᵢ p^(aᵢ−2)≥r+1`, binary
arrays of full period already attain `2r+1`. In distinct residue
classes the construction uses r coordinate tests and one diagonal
test. A product of at most `2r` factors involving the diagonal
misses one of the coordinate tests or uses it only once. Summation
over that coordinate hides the change of diagonal. This covers
`(ℤ/pᵃℤ)ʳ` for every `a≥3`. For `(ℤ/p²ℤ)ʳ` the coordinate unit
vectors of the letters force an additional primitive frequency off
the coordinate axes. This reduces the upper bound to `2r`; there
are matching examples for `p≥r+1` and for `p=r=2`.

**Scalar weights.** [Pebody (2004)](https://doi.org/10.1017/S0963548303005807)
covers multisets on finite abelian groups; [Pebody (2017), §1](https://arxiv.org/pdf/1607.05675v2#page=2)
distinguishes subsets. The general [Casper–Orozco bound](https://arxiv.org/abs/2503.21022v2)
can be sharpened on p-groups. [Section 11.3](../paper/rare_corridors_journal.md#113-the-unrestricted-bound-for-scalar-weights)
derives `r+rank(pP)+1` independently for scalar correlations through
a given order, allowing repeated offsets, for `r≥2`. On `(ℤ/p²ℤ)ʳ`
this is `2r+1`. For `(ℤ/4ℤ)²` the two signals in that section have
matching scalar moments through order four and fifth moments 432
and 420; a prescribed pair of letters already distinguishes them.
The unrestricted bound `2r` for colours on `(ℤ/4ℤ)ʳ` also follows
from [Alon–Caro–Krasikov–Roditty, Theorem 2.1](https://web.math.princeton.edu/~nalon/PDFS/Publications2/Combinatorial%20reconstruction%20problems.pdf#page=3)
and Simon, with a short parity argument given in the
[comparison for subsets](../research_notes/Коридоры%20и%20восстановление%20массивов%20в%20литературе/sets.md).
The full text of Pebody (2004) was unavailable for comparison.

**Checks.** The finite controls in `analysis/test_corridor_*.py` are
Level A evidence for their stated objects. In the geometric covering
proofs the tests verify integer inequalities on all cells and the
manuscript supplies the reduction from real points. The K and d
arguments use 625 and 729 cells. The joint tree proof covers 11,022
products, of which 126 use the exceptional region, with 16 additional
vertex tests for its clipped box. `test_corridor_patch_pairs.py`
also reads prescribed words from separate uncoloured histograms.
`test_corridor_patch_triples.py` checks root sums and periodic lines.
`test_corridor_patch_obstruction.py` compares actual square words and
stabilizers; RMQ #3280 passed its seven tests in 12.77 s, peak 0.1233
GiB (1 CPU, 285 MiB, 12 s requested). The seven tests in
`test_corridor_patch_radius.py` check phase projections, heavy lines,
mixed frequencies, slope relations and the line budget.
`test_corridor_patch_exact.py` checks the diagonal period, all marked
point triples in selected examples, literal words on small tori,
a separating triple of vertical pairs at the stated radius, difference
covers for the square, its three sides and the hexagon, and the
identification with Ball's sets, including all 256 offset pairs.
`test_corridor_microstructures.py` covers all 65,536 four-by-four
arrays with and without identifying half-turns, then all 122 translation
classes of four-point samples. At side six it checks all 1,296 triple entries of the displayed
pair, its full periods, the edge cuts and a repeating path. The class
size check uses 2,380 anchored five-point sets on `C₃ × C₆`.
`test_corridor_patch_order.py`
compares all fourth correlations at `N=27` with 81 marks in each
field. There are 266,085 rows after interchanging the first two
offsets, each with 729 integer counts. Each digit in base 256 is
bounded by 81. The code checks this representation against literal
counts at `N=4` and checks explicit distinguishing patterns of
orders three, four and five. `test_corridor_patch_rank.py` tests all
four-colour arrays at `N=2`, the dyadic examples at `N=4,8`, unequal
exponents, a distinguishing seven-point pattern in rank three, the
prime-square slices, the scalar example and the short frequency expansions. There are
24 marks per set at `N=8`; all fourth correlations agree, while
`(0,0),(1,0),(2,2),(3,2),(0,1)` occurs once in just one set.
These finite controls do not replace the all-period or percolation proofs.

## 9. From local observations to one effective coefficient

Two companion manuscripts concern a continuous periodic cell problem
with two strictly positive scalar conductivities and prescribed phase
fraction. They use the same binary image model but different data.

* [Correlation precision](../paper/conductivity_precision_ru.md)
  ([PDF](conductivity_precision_ru.pdf)) concerns an entire statistical
  report. In three dimensions, for parallel planes with known depths
  and one common unknown transverse translation, the law of a uniform
  sample of three different planes determines the image up to translation
  for all sufficiently large admissible periods. For a sample of size
  m the smallest total variation distance between laws with distinct
  effective conductivities is `C(m,3)/C(N,3)` (Theorem П).
* [A single sample](../paper/conductivity_snapshot_ru.md)
  ([PDF](conductivity_snapshot_ru.pdf)) concerns the observed planes
  themselves. Even `floor(N^0.99)` uniformly sampled planes leave a
  nonvanishing worst-case prediction error. For freely chosen full
  sections, a budget of `ceil(log N)` permits consistent estimation
  of the coefficient of order j in exactly j rounds, for each fixed
  `j >= 2`. For one and two rounds the exact criteria are
  `m/(log N)^b -> infinity`, with `b = floor(log2 j)` and
  `b = floor(log2(j+1))-1`, respectively. These statements allow
  known independent flips bounded away from probability one half.

The distinction matters for comparison with [Goel](https://doi.org/10.5281/zenodo.25324716),
who already studies conductivity at matched finite correlation order,
and [Canonne and Gur](https://doi.org/10.1007/s00037-018-0168-4),
who prove a hierarchy of adaptivity for property testing. Here the
coefficients are those of a single physical functional. The two-round
proof uses one subset of terms to estimate transverse differences
along a nested sequence of cubes. The accompanying [finite tests](../analysis/test_conductivity_snapshot.py)
check the algebra of the estimators. Independent mathematical review
of the asymptotic bounds is pending.

With cumulative limits the [single-sample manuscript](../paper/conductivity_snapshot_ru.md)
compares schedules on binary trees and on ordered trees of unrestricted
arity. At budget `ceil((log N)^1.5)` the largest accessible orders
in one through six rounds are 3, 6, 10, 13, 15 and 21. The asymptotic
comparison in Theorem 23 takes the limit in N first, for fixed order
and round count. Theorems 24–33 give exact periods and recovery costs
for specified profiles. For instance, lowering steps 2, 3 and 4 of
four costs 6, 14 and 25 extra preliminary rounds for orders 28, 32
and 47 respectively. The initial cumulative limit stays fixed.
The [finite recursions](../analysis/section_schedules.py) check the
combinatorial part. Equality for arbitrary repeated exponents is open.

The [site plane certificate](site_crossover_certificate.md#h595-and-t405-plane-interval)
is independent of these conductivity arguments. RMQ #3563 and the
isolated replay #3571 give `0.585053 < p* < 0.601971` and
`3.665644514600 < a* < 4.220116245781` (Level C). The width for a*
is 0.554471731181. The replay uses saved independent integer reports.
