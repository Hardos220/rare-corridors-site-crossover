# Rare corridors and logarithmic thresholds

## A publication-ready core theorem

### Abstract

We study independent bond and site percolation on periodic triangle--hexagon
mosaics whose period is \(n\) and whose pure phases are separated by corridors
of width \(w\). When \(w\) is proportional to \(\log n\), a crossing between
neighbouring islands has probability of order
\(\exp[-\tau w]\), while a period contains order \(n\) possible crossing
locations. We prove that the critical probability is therefore determined by
the equation
\[
        a\,\tau_L(p)=1,\qquad w/\log n\longrightarrow a,
\]
where \(\tau_L\) is the inverse correlation length of the pure background.
The theorem includes the two endpoint regimes, the unique crossover between
the honeycomb-background and triangular-background mosaics, and the matching
graph formulation for site percolation.

We also prove a quantitative one-sided transverse-quotient estimate. If
\(U_W\) is the decay rate on the quotient by a transverse period \(W\), then
\[
        0\le U_W-\tau\le C\,W^3\mathrm e^{-\tau W}.
\]
This is sufficient for quantitative control of finite-cylinder calculations.
The proof records the finite tilted-measure argument that removes an
otherwise spurious polynomial factor from the upper crossing estimate.

The main corridor theorem uses the pure-plane bridge estimate and
coarse-graining directly. A matching lower bound for the cylinder error and an
asymptotic equivalent with a width-independent prefactor are separate
technical problems. The first equal-width crossing is localized here to
\(O(\log\log n)\).

## 1. Model and statement

Let \(T\) be the unit triangular lattice and let \(H\) be the honeycomb
subgraph obtained by deleting one colour class from a proper three-colouring
of \(T\). Write
\[
        A=e_1+e_2,\qquad B=-e_1+2e_2,
\]
where \(e_1=(1,0)\) and \(e_2=(1/2,\sqrt3/2)\). Coordinates in the
\((A,B)\)-basis are denoted by \((x,y)\).

For \(n\ge 1\), tile the plane by the cells
\[
        [0,n)^2+nz,\qquad z\in\mathbb Z^2.
\]
Put \(b=\lfloor w/2\rfloor\) and call
\[
        I_{n,w}(z)=[b,b+n-w)^2+nz
\]
the island in cell \(z\). The infinite periodic mosaic with triangular
islands and honeycomb background is denoted by \(G^H_{n,w}\). The complementary
mosaic with honeycomb islands and triangular background is denoted by
\(G^T_{n,w}\). All boundary conventions change the graphs inside a uniformly
bounded strip and have no effect on the statements below.

For a periodic pure graph \(L\), let
\[
 \phi_{L,p}(u,v)=\mathbb P_p^L(u\longleftrightarrow v)
\]
be the two-point function. For a translation vector \(z\), define
\[
 \xi_{L,p}(z)
 =
 -\lim_{m\to\infty}\frac1m
       \log \phi_{L,p}(o,o+mz).
\]
The height coordinate is \(y\). The longitudinal rate is
\[
        \tau_L(p)=\inf\{\xi_{L,p}(z):y(z)=1\}.
\]
For the triangular primitive coordinates used below, one primitive step raises
the macroscopic \(B\)-height by \(1/3\). All triangular rates are multiplied
by \(3\) when they are compared with honeycomb rates in the common
macroscopic coordinate.

Let \(p_I<p_L\) be the critical probabilities of the island and background
phases. For \(p\in(p_I,p_L)\), the island is supercritical and the background
is subcritical. Define
\[
 F_L(a)=
 \begin{cases}
 p_I,& a\,\tau_L(p_I)\le 1,\\[2mm]
 \text{the unique }p\in(p_I,p_L)
       \text{ satisfying }a\,\tau_L(p)=1,
       &a\,\tau_L(p_I)>1.
 \end{cases}
 \tag{1.1}
\]
The value at the first endpoint is understood by monotonicity.

### Theorem 1 (logarithmic corridor limit)

Assume \(w_n<n\) and
\[
        \frac{w_n}{\log n}\longrightarrow a\in(0,\infty).
\]
For either of the two bond mosaics,
\[
 \begin{aligned}
 p_c(G^H_{n,w_n})&\longrightarrow F_H(a),\\
 p_c(G^T_{n,w_n})&\longrightarrow 1-F_{T^*}(a),
 \end{aligned}
 \tag{1.2}
\]
where \(T^*\) is the honeycomb graph in the periodic dual of the
triangular-background mosaic, with the rate expressed in the same
macroscopic height unit.

For site percolation, put
\[
        t_s=p_c^{\rm site}(T)=\frac12,
        \qquad h_s=p_c^{\rm site}(H).
\]
Then
\[
 \begin{aligned}
 p_c^{\rm site}(G^H_{n,w_n})
   &\longrightarrow F^s_H(a),\\
 p_c^{\rm site}(G^T_{n,w_n})
   &\longrightarrow 1-F^s_{T,m}(a),
 \end{aligned}
 \tag{1.3}
\]
where
\[
 F^s_H(a)=
 \begin{cases}
 t_s,&a\tau_H^s(t_s)\le 1,\\
 \text{the unique }p\in(t_s,h_s)
       \text{ with }a\tau_H^s(p)=1,&a\tau_H^s(t_s)>1,
 \end{cases}
 \tag{1.4}
\]
and
\[
 F^s_{T,m}(a)=
 \begin{cases}
 1-h_s,&a\tau_T^s(1-h_s)\le 1,\\
 \text{the unique }q\in(1-h_s,t_s)
       \text{ with }a\tau_T^s(q)=1,&a\tau_T^s(1-h_s)>1.
 \end{cases}
 \tag{1.5}
\]

There is a unique \(p_*\in(p_I,p_L)\) in the bond comparison satisfying
\[
        \tau_H(p_*)=\tau_{T^*}(1-p_*),
 \qquad
        a_*=\frac1{\tau_H(p_*)}.
 \tag{1.6}
\]
There is a unique \(p_*^s\in(t_s,h_s)\) in the site comparison satisfying
\[
        \tau_H^s(p_*^s)=\tau_T^s(1-p_*^s),
 \qquad
        a_*^s=\frac1{\tau_H^s(p_*^s)}.
 \tag{1.7}
\]
The two limiting threshold curves meet only at \(a_*\), respectively
\(a_*^s\). If \(w_*(n)\) is the first integer width at which the threshold of
the honeycomb-background mosaic is at least the threshold of the
triangular-background mosaic, then
\[
        \frac{w_*(n)}{\log n}\longrightarrow a_*,
 \qquad
        \frac{w_*^s(n)}{\log n}\longrightarrow a_*^s.
 \tag{1.8}
\]

The proof uses only finite-range exponential decay in the pure background,
supercritical crossing estimates in the islands, and the deterministic
geometry in Lemma 3.1 below.

## 2. Pure-graph input

The following lemma is used for \(H,T\), and for the periodic dual or matching
graphs that occur below. It is a standard subcritical consequence of
sharpness, BK, FKG, and finite-range periodicity; see
Aizenman--Barsky, Campanino--Chayes--Chayes, and Grimmett.

### Lemma 2.1 (rate, slices, and monotonicity)

Fix a finite-range, finite-type, periodic plane graph \(L\), and let
\(0<p<p_c(L)\).

1. The limit defining \(\xi_{L,p}\) exists. It extends to a positive,
   finite, convex, homogeneous norm on the translation space. For all
   vertex types there is \(C=C(p)<\infty\) such that
   \[
        \phi_{L,p}(u,v)
        \le C\exp[-\xi_{L,p}(v-u)].
        \tag{2.1}
   \]

2. If \(K\) is the hexagonal norm in the \((A,B)\)-coordinates,
   \[
        K(x,h)=\max\{|x|,|h|,|x+h|\},
   \]
   then
   \[
        \phi_{L,p}(u,v)\le C\exp[-\tau_L(p)K(v-u)].
        \tag{2.2}
   \]
   The constant absorbs the finite list of vertex types.

3. For every \(\varepsilon>0\),
   \[
 \mathbb P_p^L\!\left(
 u\longleftrightarrow\{v:y(v-u)\ge r\}\right)
 \le C_\varepsilon\exp[-(\tau_L(p)-\varepsilon)r].
 \tag{2.3}
   \]
   The same estimate holds with any of the three lattice-symmetric height
   forms in place of \(y\).

4. The map \(p\mapsto\tau_L(p)\) is continuous and strictly decreasing on
   \((0,p_c(L))\), and tends to zero as \(p\uparrow p_c(L)\).

5. If \(L_1,L_2\) are the two transverse forms whose zero sectors point
   towards the two sides of a corridor, then
   \[
        \sup_{a,b}\sum_z
        e^{L_1(z-a)}\phi_{L,p}(a,z)\,
        e^{L_2(z-b)}\phi_{L,p}(b,z)
        <\infty.
        \tag{2.4}
   \]
   The bound is uniform over the translation points \(a,b\).

#### Proof

For a fixed translation orbit, FKG gives
\[
 \phi(o,o+(m+k)z)\ge
 \phi(o,o+mz)\phi(o,o+kz),
\]
after conditioning on the common endpoint when it is a site. Thus
the negative logarithms are subadditive, and Fekete's lemma gives the
limit. Bounded paths between vertex types transfer the estimate to all
types.

The definition of \(\tau\), lattice symmetry, convexity, and homogeneity
give \(\xi(z)\ge\tau K(z)\). The number of vertices with \(K(z)\in[j,j+1)\)
is \(O(j)\), so (2.2) implies (2.3).

For the slice lower bound used below, let \(L_0\) be a linear form supporting
the inverse-correlation norm at the relevant normal direction. Consider the
first edge by which a path from a root crosses \(L_0=l\). If the weighted
sum of these first exits were smaller than one for every root type, the
finite-domain weighted maximum argument would remain valid with
\((1+\eta)L_0\) for some \(\eta>0\). Exhaustion would then give a decay rate
strictly larger than \(L_0\), contradicting the definition of the support
function. Consequently, for every attained level \(l\),
\[
 \sum_{L_0(z)=l}e^{L_0(z)}\phi(o,z)\ge c.
 \tag{2.5}
\]
The upper slice estimate follows from (2.2). This proves the first-moment
bounds needed in the corridor argument.

For \(t\ge1\) and every increasing event \(E\) depending on finitely many
independent bits,
\[
        \mathbb P_{p^t}(E)\le \mathbb P_p(E)^t.
 \tag{2.6}
\]
To verify this, condition on one bit. If \(a\le b\) are the two section
probabilities, induction and the \(L^t\)-triangle inequality give
\[
 \big((1-p^t)a^t+p^t b^t\big)^{1/t}
 \le (1-p)a+pb.
\]
Exhaustion gives (2.6) for a two-point connection. If \(0<u<v<p_c(L)\),
take \(t=\log u/\log v>1\). Then
\[
 \tau_L(u)\ge t\,\tau_L(v).
 \tag{2.7}
\]
This gives strict decrease. Continuity from the right follows by thinning
the \(v\)-configuration to density \(u\), using the exponential cluster-size
tail uniformly on compact subintervals. Continuity from the left follows
from monotonicity and the same estimate. The limit at criticality is zero
by sharpness.

It remains to prove (2.4). Put
\[
        f_i(z)=e^{L_i(z)}\phi(o,z).
\]
The supporting inequalities give \(f_i\le1\). Strictness at the two
hexagon corners gives, for some \(c_0>0\),
\[
 2\xi(z)-|L_1(z)|-|L_2(z)|\ge c_0K(z).
 \tag{2.8}
\]
For a finite set \(F\), tilt two independent connection measures by the
weights \(e^{L_i}\) and stop each measure at a sufficiently distant
attained level. Let \(Y\) count common visits in \(F\). The first moment is
bounded below by
\[
        \mathbb E Y\ge c\sum_{z\in F}f_1(z-a)f_2(z-b).
 \]
The four-point tree bound gives a uniform second-moment estimate. A tree
connecting four labelled sites is reduced to one of finitely many pairings
and two branch vertices; BK is applied to the disjoint path interiors. For
two visits in the order \(z,z'\), the branch displacements \(u,v\) produce
the bound
\[
 C\sum_{u,v}e^{-c_0(K(u)+K(v))}
 f_i(z+u-a)f_i(z'-z+v-u).
 \tag{2.9}
\]
The other pairing gives
\[
 C\sum_u e^{-c_0(K(u)+K(z'-z))}
 f_i(z+u-a).
 \tag{2.10}
\]
After multiplying the bounds for the two tilted measures, (2.8) makes the
remaining sum over \(z'-z\) exponentially summable. The offset sums in
(2.9)--(2.10) are also summable. Hence
\[
        \mathbb E Y^2\le C\,
        \sup_{a',b'}\sum_{z\in F}
        f_1(z-a')f_2(z-b').
\]
Cauchy--Schwarz gives \(M_F^2\le CM_F\), where \(M_F\) is the finite
supremum. Letting \(F\) increase proves (2.4). ∎

All constants in the slice, tree, and overlap estimates can be chosen
uniformly when \(p\) ranges over a compact subinterval of
\((0,p_c(L))\). This follows from the uniform subcritical exponential tail,
the finite list of vertex types, and the positive minimum of
\(\tau_L(p)\) on that interval.

### Lemma 2.2 (four-point tree bound)

For four specified vertices \(x_1,\ldots,x_4\) in a finite-type
independent site or bond model,
\[
 \mathbb P(x_1,x_2,x_3,x_4
 \text{ lie in one open cluster})
 \le C\sum_{\mathcal T,b,c}
       \prod_{\{u,v\}\in E(\mathcal T)}
       \phi(u,v),
 \tag{2.11}
\]
where the sum runs over the three pairings of the labels, the two branch
vertices \(b,c\), and the corresponding five-edge trees. The same estimate
holds on every transverse quotient.

#### Proof

Choose a finite connecting tree in the open cluster, suppress unlabelled
degree-two vertices, and resolve higher-degree vertices by finitely many
tree shapes. Condition on the finitely many labels and branch vertices.
The interiors of the five resulting paths have disjoint witnesses. BK
bounds their joint occurrence by the product of the two-point functions.
Removing the conditioning costs a fixed power of the occupation
probability. The finite list of types is absorbed in \(C\). ∎

The same proof with three labels gives the form used in the bridge
second moment:
\[
 \mathbb P(x\longleftrightarrow y,\ x\longleftrightarrow z)
 \le C\sum_b
       \phi(x,b)\phi(b,y)\phi(b,z).
 \tag{2.12}
\]
The sum includes all vertex types of the branch point. This is a finite-type
tree estimate, rather than an independence assertion about the two arms.

### Lemma 2.3 (uniform supercritical crossings)

Let \(I\) be one of the triangular or matching-island phases and let
\(J\Subset(p_c(I),1]\). For rectangles whose aspect ratios lie in a fixed
compact subset of \((0,\infty)\), there are \(c,C>0\), uniform in
\(p\in J\), such that
\[
 \mathbb P_p(\text{the required crossing fails})
 \le C\,(\ell+1)^2e^{-c\ell},
 \tag{2.13}
\]
where \(\ell\) is the smaller side length. The same estimate holds for the
finite collection of crossings used to make a square frame.

#### Proof

In the bond triangular phase, a failed occupied crossing produces a
transverse closed-bond crossing in the dual honeycomb phase. In the site
triangular phase, the corresponding alternative is a closed-site crossing
in the self-matching triangular lattice. In the star representation of a
matching honeycomb island, the same argument uses closed original vertices
on \(H\). On a compact supercritical interval the dual or closed model is
uniformly subcritical, so its two-point function has a uniform exponential
bound. Sum over the possible starting points of the transverse crossing.
The bounded discretization and interface changes only alter the constant.
∎

## 3. Deterministic geometry

### Lemma 3.1 (corridor geometry)

There are constants \(c_0,C_0\) such that, whenever \(w\) is sufficiently
large and \(w=o(n)\), the following hold.

1. Outside a strip of width \(C_0\) around an interface, the mosaic is a
   translate of its pure background.

2. A background path from island \(z\) to island \(z'\), with no visit to an
   intervening island, has a displacement whose absolute value in at least
   one coordinate is at least
   \[
        w+n(\|z-z'\|_\infty-1)-C_0.
        \tag{3.1}
   \]

3. For every \(r\) with \(w\le r\le n/C_0\), each common side of two
   neighbouring islands contains at least \(c_0n/r\) windows of tangential
   diameter at most \(C_0r\). Windows separated by \(C_0r\) have disjoint
   \(C_0r\)-neighbourhoods.

4. A bridge of normal length \(w+O(1)\), supplied by Lemma 4.1 below, can
   be placed in each window. The terminal positions can be moved by at most
   \(C_0\) lattice steps.

#### Proof

The island boundaries are axis-parallel in the \((A,B)\)-coordinates. For
two different cells, subtract the side length \(n-w\) and the bounded
interface offsets from the cell displacement \(n(z-z')\); this gives (3.1).
Place normal rectangles of tangential diameter \(O(r)\) at intervals of
order \(r\) along the middle part of each side. The remaining adjustment
uses only faces in a fixed-radius disc, so its length is uniformly bounded.
The same construction in the periodic dual uses the bounded face diameter
and bounded face degree. ∎

## 4. The bridge estimate

The next statement is the quantitative form of the rare-corridor input.

### Lemma 4.1 (many-start bridge)

Fix a compact interval \(J\subset(p_I,p_L)\) and a pure background \(L\).
There are constants \(c,C,\rho>0\), uniform in \(p\in J\), with the
following properties.

Let two parallel boundary windows be separated by normal distance \(w+O(1)\).
Let \(b\ge b_0\) starting sites lie on the first window, with mutual
distance at least a fixed constant. Let \(X_u\) count the target sites on
the second window that connect to \(u\) through the rectangle, including
fixed terminal events inside the supercritical islands. If
\[
        b\,e^{-\tau_L(p)w}\le\rho,
\]
then
\[
 \mathbb P_p\!\left(\sum_u{\bf1}_{\{X_u>0\}}>0\right)
 \ge c\,b\,e^{-\tau_L(p)w}.
 \tag{4.1}
\]
For every \(0<\eta<\inf_{p\in J}\tau_L(p)\), there is \(C_\eta<\infty\)
such that, for every pair of islands, the probability of any background
connection between them that avoids all intervening islands is at most
\[
         C_\eta n\,e^{-(\tau_L(p)-\eta)
         [w+n(\|z-z'\|_\infty-1)]}.
 \tag{4.2}
\]

The statement applies to sites and bonds. In the site model, a fixed
finite set of terminal sites is included in the event; its probability is
absorbed into \(c\).

#### Proof

Choose two rows in the central part of the corridor at normal separation
\(d=w+O(1)\). The slice lower bound (2.5), after removing paths that leave a
box of tangential diameter \(K_0w\), gives
\[
        \mathbb E X_u\ge c\,e^{-\tau d}.
 \]
The loss outside the box is bounded by BK and (2.2), and is made smaller
than half the lower bound by choosing \(K_0\) once.

Apply Lemma 2.2 to two targets joined to the same start. Summing the branch
heights gives
\[
        \mathbb E X_u^2\le C e^{-\tau d}.
 \]
Thus \(\mathbb P(X_u>0)\ge c e^{-\tau d}\).

For two different starts, split the contribution according to whether the
background witnesses are disjoint. BK gives \(Ce^{-2\tau d}\) in the first
case. If the witnesses meet, the three-point part of the tree estimate gives
\(Ce^{-\tau d}\) after summing the second start and its target. Therefore,
for \(Y=\sum_u{\bf1}_{\{X_u>0\}}\),
\[
 \mathbb E Y\ge cb e^{-\tau d},\qquad
 \mathbb E Y^2\le C\bigl(be^{-\tau d}+b^2e^{-2\tau d}\bigr).
 \]
Cauchy--Schwarz proves (4.1).

For (4.2), apply (2.3) with \(\varepsilon=\eta\), sum over the \(O(n)\)
possible starting vertices on the first island, and use the separation
estimate (3.1). The constants are uniform on the compact interval \(J\). ∎

### Lemma 4.2 (supercritical terminal construction)

Fix \(J\Subset(p_I,p_L)\). There are \(K,d_0,c>0\) such that, with
\[
        r_n=2^jd_0\in[K\log n,2K\log n),
 \tag{4.3}
\]
each island has a frame at depth between \(2r_n\) and \(3r_n\) with
probability at least \(1-Cn^2e^{-cr_n}\). Conditional on the frame,
the terminal events in a window of tangential size \(O(r_n)\) have
probability at least \(c\), uniformly in \(n\).

#### Proof

Apply Lemma 2.3 to the four long frame crossings and sum over their
\(O(n)\) possible locations. This gives the frame estimate.

Inside a window, require crossings of
\[
[d,4d]\times[-d,d],\qquad d=d_0,2d_0,\ldots,r_n,
\]
and transverse crossings joining successive scales. The total failure
probability is bounded by
\[
 \sum_{j\ge0}C(2^jd_0)^2e^{-c2^jd_0}.
\]
Choose \(d_0\) so that this sum is below \(1/2\). A fixed terminal patch
and FKG give a positive lower bound independent of \(r_n\). ∎

## 5. Proof of the logarithmic corridor theorem

We first prove the abstract statement for a mosaic with background \(L\),
island \(I\), and critical points \(p_I<p_L\). The two concrete mosaics
are obtained in Section 6.

### 5.1. The upper side

Fix \(p\in(p_I,p_L)\) and suppose
\[
        a\,\tau_L(p)>1.
\]
Choose \(\eta>0\) with
\[
        a(\tau_L(p)-\eta)>1.
\]
Enlarge each island by a fixed number of layers and declare the enlarged
island open. Contract it to one deterministic vertex. This only increases
connectivity, and the remaining random variables are background variables.

Let \(E(z,z')\) be the event that a background connection joins the two
contracted islands while avoiding all intervening islands. By Lemma 4.1,
\[
 \sum_{z'\ne z}\mathbb P_p(E(z,z'))
 \le Cn e^{-(\tau_L(p)-\eta)w}.
 \tag{5.1}
\]
Since \(w/\log n\to a\), the right side tends to zero.

A simple infinite path in the contracted graph has successive transitions
with disjoint background witnesses. BK and (5.1) therefore give
\[
 \mathbb P_p(\text{a transition chain of length }m\text{ from }z)
 \le s_n^m,\qquad s_n\to0.
 \tag{5.2}
\]
The pure background is subcritical, so the original mosaic has no infinite
cluster. This proves
\[
        \liminf_{n\to\infty}p_c(M_{n,w_n})\ge F_L(a)
\]
whenever \(F_L(a)\in(p_I,p_L)\). The endpoint \(p_I\) follows from the
monotone inclusion of the mosaic in the island phase.

### 5.2. The lower side

Fix \(p\in(p_I,p_L)\) with
\[
        a\,\tau_L(p)<1.
\]
Choose \(\eta>0\) so that
\[
        a(\tau_L(p)+\eta)<1.
\]
Take \(r_n\) from (4.3), so \(r_n\ge w_n\) for large \(n\). Call an island
good when its frame exists and every side has a successful window.

On one side choose \(b=\lfloor\log n\rfloor\) starting sites in every
window. Since \(b e^{-\tau w_n}\to0\), Lemma 4.1 and Lemma 4.2 give
\[
 \mathbb P_p(\text{a specified window succeeds})
 \ge c(\log n)e^{-(\tau_L(p)+\eta)w_n}.
 \tag{5.3}
\]
There are \(\Omega(n/\log n)\) disjoint windows. Hence
\[
 \mathbb P_p(\text{a fixed side has no successful window})
 \le
 \exp\!\left[-c n
 e^{-(\tau_L(p)+\eta)w_n}\right]
 \longrightarrow0.
 \tag{5.4}
\]
The frame failure is \(o(1)\) by Lemma 4.2. Good-island events have a
dependence range bounded independently of \(n\), because their support has
diameter \(O(\log n)\) while the cell side is \(n\). The
Liggett--Schonmann--Stacey theorem therefore gives domination of a
supercritical independent site process on the square lattice of islands.
Every infinite coarse path lifts to an open path in the mosaic. Thus
\[
        \limsup_{n\to\infty}p_c(M_{n,w_n})\le F_L(a).
\]
Together with the upper side this proves the abstract corridor limit.

### 5.3. Endpoint regimes

If \(a\tau_L(p_I)\le1\), choose \(p>p_I\) arbitrarily close to \(p_I\).
The lower-side argument applies to \(p\), and monotonicity gives the limit
\(p_I\). If \(a\tau_L(p_I)>1\), the unique interior solution in (1.1)
is used. The other endpoint follows from the inclusion of the mosaic in
the full supercritical phase.

## 6. The two mosaics and the site matching construction

For bond percolation, \(G^H_{n,w}\) has honeycomb background and triangular
islands. The abstract theorem gives
\[
        p_c(G^H_{n,w_n})\to F_H(a).
 \tag{6.1}
\]
The periodic planar dual of \(G^T_{n,w}\) has triangular islands in a
honeycomb background \(T^*\). Bond duality on the infinite periodic plane
gives
\[
        p_c(G^T_{n,w})+
        p_c((G^T_{n,w})^*)=1,
 \]
and therefore
\[
        p_c(G^T_{n,w_n})\to1-F_{T^*}(a).
 \tag{6.2}
\]

For site percolation, let \(G^m\) be the matching graph: it has the same
vertices as \(G\), and all vertices on one face are joined. For the periodic
amenable graphs used here,
\[
        p_c^{\rm site}(G)+p_c^{\rm site}(G^m)=1.
 \tag{6.3}
\]
The triangular lattice is self-matching. Write \(H_m=H^m\), so
\[
        p_c^{\rm site}(H_m)=1-h_s.
\tag{6.4}
\]
Moreover \(h_s>1/2\). One way to see the strict inequality is to expose a
self-avoiding honeycomb path in blocks of five steps: after the first edge,
at most \(31\) of the \(32\) non-backtracking five-step continuations avoid
the already exposed hexagon. Hence
\[
        h_s\ge 31^{-1/5}>1/2.
\]
Consequently \(1-h_s<t_s\), as required for the matching corridor.

The matching graph of a honeycomb phase admits a planar star
representation: put a deterministic centre in each hexagonal face and
connect it to the six boundary vertices. Replacing a matching edge by the
two corresponding star edges preserves connectivity among the original
vertices. The centres from distinct faces are nonadjacent. Consequently the
matching island has the same finite-range crossing estimates as the
corresponding planar star system. Closed original vertices in an occupied
matching island form ordinary site percolation on \(H\) at parameter
\(1-q\). This gives the terminal construction required by Lemma 4.2.

For \(G^H_{n,w}\), the background is \(H\) and the island is \(T\), so
\[
        p_c^{\rm site}(G^H_{n,w_n})\to F_H^s(a).
 \tag{6.5}
\]
For \(G^T_{n,w}\), apply the theorem to its matching graph at occupation
\(q=1-p\). The background is \(T\), the island is \(H_m\), and the matching
threshold is \(F^s_{T,m}(a)\). Applying (6.3) gives (1.3).

The scale conversion on the triangular branch is essential. One primitive
triangular height step advances the common \(B\)-coordinate by \(1/3\);
therefore the primitive triangular rate is multiplied by \(3\) in (1.6)
and (1.7).

## 7. The unique crossover

By Lemma 2.1, the function
\[
        g(p)=\tau_H(p)-\tau_{T^*}(1-p)
\]
is continuous and strictly decreasing. At the two endpoints,
\[
        g(p_I)>0,\qquad g(p_L)<0.
\]
The intermediate value theorem gives one and only one zero \(p_*\).
The same argument with \(\tau_H^s(p)-\tau_T^s(1-p)\) gives \(p_*^s\).

The limiting threshold curves are monotone in \(a\). Their equality forces
the two rates to equal \(1/a\), so equality occurs precisely at \(a_*\),
respectively \(a_*^s\). If \(a_-<a_*<a_+\), the two limiting threshold
differences have opposite signs at \(a_-\) and \(a_+\). Applying Theorem 1
at the widths \(\lfloor a_\pm\log n\rfloor\) and using monotonicity in \(w\)
proves (1.8).

## 8. Quantitative convergence of transverse quotients

This section records a rigorous finite-width estimate used to interpret
transfer matrices. It applies to site percolation on \(H,T\), to bond
percolation on \(H,T^*\), and to the star representation of the site
matching branch.

Let \(C_W(L)\) be the quotient of \(L\) by the transverse translation
\(WA\). Let \(U_W(p)\) be the exponential survival rate of a wired
longitudinal cut, measured in the same macroscopic height units as
\(\tau_L(p)\).

### Theorem 8.1 (transverse quotient upper bound)

For every compact \(J\subset(0,p_c(L))\), there is \(C<\infty\), depending
only on \(J\) and \(L\), such that for \(p\in J\) and all \(W\ge2\),
\[
  0\le U_W(p)-\tau_L(p)
 \le C W^3e^{-\tau_L(p)W}.
\tag{8.1}
\]
The constants are uniform on \(J\).

### 8.1. The lower inequality \(U_W\ge\tau_L\)

Explore the quotient cluster from a wired cut. Give each initial vertex a
fixed representative in the plane. Whenever a quotient vertex is first
tested, lift the discovery edge from the previously chosen representative.
The endpoint has a new projection and hence an independent occupation bit.
Record this bit once. The discovery forest has exactly the quotient law and
lifts every quotient discovery path to a plane path.

Survival to height \(r\) in the quotient therefore implies a plane
connection from one of finitely many initial representatives to height
\(r-O_W(1)\). Lemma 2.1 and \(r\to\infty\) yield
\[
        U_W(p)\ge\tau_L(p).
 \tag{8.4}
\]

### 8.2. Duplicate lifts and the upper bound

Assume \(U_W\ge\tau+\delta\), where \(\tau=\tau_L(p)\). In the lifted
exploration, let \(D\) be the set of reached representatives. Let \(E\)
contain a plane neighbour \(v\) of a reached representative whose
projection was tested earlier at a different lift. After the last visit to
\(D\), a plane path uses only untested bits.

For \(0<\lambda<U_W\), the weighted maximum argument gives
\[
        M_\lambda
 \le \mathbb E\!\sum_{v\in D}e^{\lambda h(v)}
   + J_W(\lambda)M_\lambda,
 \tag{8.5}
\]
where \(J_W(\lambda)\) is the expected weighted number of duplicate exits.
If \(J_W(\lambda)<1\), the plane rate is at least \(\lambda\).

Take a duplicate exit \(v\), a reached parent of \(v\), and the parent that
first tested the other lift \(v'\). The two discovery paths have a last
common vertex. BK separates the trunk and the two arms. Splitting repeated
quotient projections into independent copies can only increase the
probability of one arm, so the two arm probabilities are bounded by plane
two-point functions. If the winding is \(k\ne0\), the two arm displacement
cost is
\[
 D(x,h;kW)
 =
 K(x,h)+K(x+kW,h)-h.
 \tag{8.6}
\]
For fixed \(h\), the sum over \(x\) is bounded by
\[
 C\bigl(|k|W+|h|+1\bigr)e^{-\tau\max(|k|W,|h|)}.
 \tag{8.7}
\]
The trunk sum is bounded by
\[
        C W\left(1+\frac1\delta\right)
\tag{8.8}
\]
because its quotient decay is at least \(\tau+\delta\). Summing (8.7) over
all heights and windings gives
\[
 J_W(\tau)
 \le
 C W\left(1+\frac1\delta\right)
      W^2\frac{e^{-\tau W}}{(1-e^{-\tau W})^3}.
 \tag{8.9}
\]
The same expression is a summable majorant for
\(\lambda\in[\tau,\tau+\delta/2]\) after increasing \(C\).

Choose
\[
        \delta=C_1W^3e^{-\tau W}
\]
with \(C_1\) large enough. Then (8.9) is below one for all sufficiently
large \(W\). Taking \(\lambda=\tau+\delta/2\) in (8.5) contradicts the
definition of \(\tau\). This proves (8.1).

### 8.3. The sharp lower bound is a separate problem

The tilted-measure overlap estimate (2.4) supplies the main analytic input
for a possible lower bound. A candidate construction takes two separated
branches with horizontal gap \(W-O(1)\), forces a bounded contact pattern,
and uses the two tips to expose a fresh continuation edge. Repeating the
construction at separated lower cuts would give a lower estimate of the form
\[
        U_W-\tau\ge cW^{-M}e^{-\tau W}.
\tag{8.10}
\]
For this statement every seam case, every orbit type, and every closure in
the exploration transcript must be verified in one fixed coupling. The
finite H/T checks in the repository validate representative local patterns;
they do not constitute the general proof. We therefore keep (8.10) outside
Theorem 8.1 and outside the main corridor theorem.

## 9. Consequences for finite-cylinder crossings

Let \(p_{W,V}\) solve
\[
        U_W^H(p_{W,V})
        =
        U_V^{T^*}(1-p_{W,V})
\tag{9.1}
\]
in the bond comparison, or the corresponding site equation. Let
\(m=\min(W,V)\). On a compact neighbourhood of the crossover, Lemma 2.1
and the thinning argument give constants \(0<\ell\le D<\infty\) such that
\[
 \ell(v-u)\le R(u)-R(v)\le D(v-u)
\tag{9.2}
\]
for every plane or cylinder rate \(R\), every width at least two, and all
occupations \(u<v\) in that neighbourhood.

At \(p_*\), Theorem 8.1 gives
\[
 \left|U_W^H(p_*)-\tau_*\right|
 +\left|U_V^{T^*}(1-p_*)-\tau_*\right|
 \le C m^3e^{-\tau_*m}.
\]
The same estimate at nearby occupations and (9.2) imply
\[
 |p_{W,V}-p_*|
 \le C m^3e^{-\tau_*m},
\tag{9.3}
\]
and
\[
 \left|\frac1{U_W^H(p_{W,V})}-a_*\right|
 +\left|\frac1{U_V^{T^*}(1-p_{W,V})}-a_*\right|
 \le C m^3e^{-\tau_*m}.
\tag{9.4}
\]
The site statements use \(p_*^s,\tau_*^s,a_*^s\).

The first equal-width crossing of the original mosaics satisfies the
fully proved bound
\[
        w_*(n)=a_*\log n+O(\log\log n),
\tag{9.5}
\]
and likewise for \(w_*^s(n)\). To see this, the bridge and no-bridge
estimates give, uniformly for \(w/\log n\) in a compact interval,
\[
 |p_c(M_{n,w})-F_L(w/\log n)|\le\frac C{\log n}.
\tag{9.6}
\]
Indeed, on every compact subinterval of \((0,p_c(L))\), (2.7) gives a
uniform lower Lipschitz bound for the rate. Move the occupation by
\(D/\log n\) on either side of
\(F_L(w/\log n)\). This lower bound, together with the upper
thinning bound on compact occupation intervals, changes
\(\log n-\tau_L(p)w\) by a quantity bounded below by a fixed multiple of
\(D\). Choose \(D\) so that the no-bridge estimate is subcritical on one
side and the many-window estimate dominates the coarse-graining threshold
on the other. The two tests trap the finite threshold between the two
occupations, proving (9.6).
The two limiting curves have opposite nonzero slopes at \(a_*\), by
(2.7). At
\[
        w=a_*\log n\pm K\log\log n
\]
their separation is of order \(K\log\log n/\log n\), which dominates the
error in (9.6) when \(K\) is large. Monotonicity in \(w\) gives (9.5).

The arguments above leave the sign of the equal-width finite correction
undetermined. A statement of the form
\[
        U_W-\tau\sim c\,e^{-\tau W}
\]
would determine that sign after a separate analysis of the leading
amplitudes. It is an additional problem.

## 10. Numerical interpretation

The theorem identifies the constants through pure-plane rates. Finite
transfer matrices provide rigorous intervals for fixed widths; Theorem 8.1
controls their transverse truncation with an explicit polynomial-exponential
bound. The current independent site certificates give
\[
        0.585053<p_*^s<0.601971,
\qquad
        3.665644514600<a_*^s<4.220116245781.
\]
These are strict plane intervals obtained from open-strip upper bounds and
finite-box lower bounds. The numerical interval and the theorem use
different ingredients: a finite transfer interval becomes a plane statement
only after the lift or open-strip comparison has been checked.

The T405 joint check is a finite local verification. It checks 424
three-step alternative paths and obtains
\[
        \alpha_3(81/200)
        =\frac{(81/200)^3}{1+(81/200)^2}
        =\frac{531441}{9312200}.
\]
The machine record is
`results/followup_a100/bk_v2/cover/t405_joint_microcheck_20261226.json`.
It verifies a local inequality used by the certificate construction and
contains no assertion about an infinite-plane rate.

## 11. Scope of the theorem

The proved theorem includes:

* the logarithmic corridor limits for bond and site mosaics;
* uniqueness of the bond and site crossover;
* the matching-graph reduction for the site branch;
* the many-start bridge estimate needed for the threshold limit;
* a polynomial-exponential transverse quotient bound;
* the quantitative finite-cylinder estimates (9.3)--(9.6).

The following sharper statements require further work:

* a width-independent prefactor in \(U_W-\tau\);
* a fixed-width sign rule for unequal cylinders based only on the width
  difference;
* an \(O(1)\) bound for the first equal-width crossing.

The numerical certificates support the location of the site crossover. They
do not replace the plane arguments in Theorem 1.

## 12. References

* M. Aizenman and D. J. Barsky, *Sharpness of the phase transition in
  percolation models*, Commun. Math. Phys. **108** (1987), 489--526.
  [doi:10.1007/BF01212322](https://doi.org/10.1007/BF01212322).
* M. Campanino, J. T. Chayes, and L. Chayes, *Gaussian fluctuations of
  connectivities in the subcritical regime of percolation*, Probab. Theory
  Relat. Fields **88** (1991), 269--341.
  [doi:10.1007/BF01418864](https://doi.org/10.1007/BF01418864).
* G. Grimmett and A. Stacey, *Critical probabilities for site and bond
  percolation models*, Ann. Probab. **26** (1998), 1788--1812.
  [doi:10.1214/aop/1022855883](https://doi.org/10.1214/aop/1022855883).
* G. Grimmett and Z. Li, *Percolation critical probabilities of matching
  lattice-pairs*, Random Struct. Algorithms **65** (2024), 832--856.
  [doi:10.1002/rsa.21226](https://doi.org/10.1002/rsa.21226).
* T. M. Liggett, R. H. Schonmann, and A. M. Stacey, *Domination by product
  measures*, Ann. Probab. **25** (1997), 71--95.
  [doi:10.1214/aop/1024404279](https://doi.org/10.1214/aop/1024404279).
* G. Grimmett, *Percolation*, 2nd ed., Springer, 1999.
* H. Kesten, *Percolation Theory for Mathematicians*, Birkhäuser, 1982.

