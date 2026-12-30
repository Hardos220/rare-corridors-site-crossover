"""Finite checks of the registered-image constructions in §§15–19 and Appendices А, В.

Counting and rational tests are exact. Floating point kernel comparisons are
diagnostics; the proofs of the continuum estimates are in the manuscript.
"""
import cmath
import math
import unittest
from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, pairwise, permutations, product
from operator import and_


def grid(n, d):
    return product(range(n), repeat=d)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def alignments(n, q, r, left, right):
    """Bit i in the result permits the i-th transverse shift of this section."""
    transverse = list(grid(n, r))
    rows = {}
    cache = {}
    for x in grid(n, q):
        a, b = (tuple(field(x, y) for y in transverse) for field in (left, right))
        if (a, b) not in cache:
            allowed = 0
            for index, step in enumerate(transverse):
                if all(left(x, tuple((v+s) % n for v, s in zip(y, step, strict=True))) == value
                       for y, value in zip(transverse, b, strict=True)):
                    allowed |= 1 << index
            cache[a, b] = allowed
        rows[x] = cache[a, b]
    return rows


def incompatible(n, q, size, rows):
    """Conditional laws are uniform on orbits. Count disjoint orbits directly."""
    count = 0
    for x in grid(n, q):
        moves = -1
        for t in grid(size, q):
            moves &= rows[tuple((i+j) % n for i, j in zip(x, t, strict=True))]
        count += not moves
    return count


def diagonal_pair(n, q, r):
    k = r+1
    active = {(i*n//k,)*q: i for i in range(k)}
    background = [x for x in grid(n, q) if x not in active]
    common = {x: i < len(background)//2 for i, x in enumerate(background)}

    def value(x, y, flip):
        if x not in active:
            if len(background) % 2 and x == background[-1]:
                return y[0] % 2
            return common[x]
        signs = [t//2 % 2 for t in y]
        i = active[x]
        return signs[i] if i < r else (sum(signs)+flip) % 2

    return lambda x, y: value(x, y, 0), lambda x, y: value(x, y, 1)


def phase_pair(n, q, prime, vectors, width, mass):
    """Implement (63) with integer cutoffs, including the last partial row."""
    r = len(vectors)
    k = r+1
    vectors = [*vectors, tuple(-sum(col) for col in zip(*vectors, strict=True))]
    g = math.lcm(*(math.gcd(n, *v) for v in vectors))
    lengths = [n//(g*k)*g]*r
    lengths.append(n-sum(lengths))
    active = {tuple(i*n//k+z for z in x): i for i in range(k) for x in grid(width, q)}
    bg = sorted((x for x in grid(n, q) if x not in active), key=lambda x: abs(x[0]-n//(2*k)))
    rows = {x: j for j, x in enumerate(bg)}
    target = mass*n**(q+r)-width**q*n**r
    stride = n//prime
    if target % prime**r or not 0 <= target <= len(bg)*n**r or min(lengths) == 0:
        raise ValueError("inadmissible background")
    orbits = {y: j for j, y in enumerate(grid(stride, r))}

    def field(x, y, change):
        if x in active:
            i = active[x]
            shift = change*(i == r)*stride*((prime+3)//4)
            return (dot(vectors[i], y)+i*i+shift) % n < lengths[i]
        orbit = orbits[tuple(z % stride for z in y)]
        return rows[x]*n**r+orbit*prime**r < target

    return (lambda x, y: field(x, y, 0)), (lambda x, y: field(x, y, 1)), active


class RegisteredSections(unittest.TestCase):
    def test_phase_balance_and_proper_subsets(self):
        for n, q, prime, basis, width, mass in [
            (15, 1, 3, [(5, 0), (1, 1)], 1, Q(7, 25)),
            (9, 1, 3, [(1, 0), (0, 1)], 2, Q(4, 9)),
            (15, 2, 3, [(5,)], 2, Q(2, 9)),
            (8, 2, 2, [(3,)], 1, Q(21, 64)),
            (7, 1, 7, [(2,)], 1, Q(3, 7)),
        ]:
            r = len(basis)
            left, right, active = phase_pair(n, q, prime, basis, width, mass)
            for field in (left, right):
                self.assertEqual(sum(field(x, y) for x in grid(n, q) for y in grid(n, r)),
                                 mass*n**(q+r))
                self.assertEqual(sum(field(x, y) for x in active for y in grid(n, r)),
                                 width**q*n**r)
            masks = alignments(n, q, r, left, right)
            self.assertFalse(reduce(and_, masks.values()))
            subgroup = sum(1 << idx for idx, y in enumerate(grid(n, r))
                           if all(z % (n//prime) == 0 for z in y))
            for i in range(r+1):
                good = [mask for x, mask in masks.items() if active.get(x) != i]
                self.assertTrue(reduce(and_, good, subgroup))

    def test_one_pair_all_rectangles_and_mixed_sizes(self):
        n = 7
        x, y, _ = phase_pair(n, 2, 7, [(1,)], 1, Q(3, 7))
        rows = alignments(n, 2, 1, x, y)
        actual = predicted = Q()
        for a, b in product(range(1, n+1), repeat=2):
            bad = sum(not reduce(and_, (rows[(i+s) % n, (j+t) % n]
                                         for s in range(a) for t in range(b)))
                      for i, j in grid(n, 2))
            count = max(0, 2*a-n)*max(0, 2*b-n)
            self.assertEqual(bad, count)
            # A law supported on a non-product family of sizes.
            if a+b == n+2:
                actual += Q(bad, (n-1)*n**2)
                predicted += Q(count, (n-1)*n**2)
        self.assertEqual(actual, predicted)
        self.assertGreater(actual, 0)

    def test_all_registered_subset_sizes(self):
        for n, prime, vectors, p in [
            (7, 7, [(1,)], Q(3, 7)), (9, 3, [(1, 0), (0, 1)], Q(4, 9)),
            (8, 2, [(1, 0, 0), (0, 1, 0), (0, 0, 1)], Q(1, 2)),
        ]:
            k = len(vectors)+1
            left, right, active = phase_pair(n, 1, prime, vectors, 1, p)
            rows = alignments(n, 1, k-1, left, right)
            for m in range(1, n+1):
                count = 0
                for sample in combinations(rows, m):
                    bad = not reduce(and_, (rows[z] for z in sample))
                    self.assertEqual(bad, set(active) <= set(sample))
                    count += bad
                self.assertEqual(Q(count, math.comb(n, m)), Q(math.comb(m, k), math.comb(n, k)))

    def test_two_different_prime_frequencies_and_triple_collisions(self):
        # Six constrained sections in C_15^3. Each group only reacts to
        # its own prime in (73); incompatible iff it occurs in full.
        n, basis = 15, [(1, 0), (0, 1), (-1, -1)]
        groups = [(3, 5), (5, 6)]

        def pixel(x, y, flip):
            if x[0] >= 6:
                return 0
            j, i = divmod(x[0], 3)
            p, freq = groups[j]
            return (freq*dot(basis[i], y)+flip*(i == 2)*(n//p)*((p+3)//4)) % n < n//3

        rows = alignments(n, 1, 2, lambda x, y: pixel(x, y, 0), lambda x, y: pixel(x, y, 1))
        for m in range(1, n+1):
            count = sum(not reduce(and_, sample) for sample in combinations(rows.values(), m))
            expected = 2*math.comb(n-3, n-m)-math.comb(n-6, n-m)
            self.assertEqual(count, expected)
        self.assertEqual(max(sum(bool(mask & (1 << i)) for mask in rows.values())
                             for i in range(n**2)), n-2)

    def test_nonincreasing_occupancy_functions(self):
        for m in range(3, 8):
            weights = (1, 2, 3, 1)
            marginals, joint = [Q() for _ in range(3)], Q()
            for counts in product(range(m+1), repeat=3):
                if sum(counts) > m:
                    continue
                all_counts = (*counts, m-sum(counts))
                ways = math.factorial(m)//math.prod(math.factorial(j) for j in all_counts)
                prob = Q(ways*math.prod(w**c for w, c in zip(weights, all_counts, strict=True)),
                         sum(weights)**m)
                f = [Q(2, 3)**(j//2) for j in counts]
                joint += prob*math.prod(f)
                for j in range(3):
                    marginals[j] += prob*f[j]
            self.assertLess(joint, math.prod(marginals))

    def test_prime_component_small_basis(self):
        # All nonempty cosets of subgroups of C_4^2. Check the small
        # intersection property directly and count three-way obstructions.
        points = list(grid(4, 2))
        cosets = {sum(1 << i for i, x in enumerate(points) if dot(a, x) % 4 == b)
                  for a in points for b in range(4)} - {0}
        cosets |= {s & t for s, t in product(cosets, repeat=2) if s & t}
        counts = Counter()
        for a, b, c in combinations(cosets, 3):
            pairs = (a & b, b & c, c & a)
            if a & b & c:
                self.assertIn(a & b & c, pairs)
            elif all(pairs):
                counts["minimal"] += 1
        self.assertGreater(counts["minimal"], 0)

    def test_six_cube_all_origins_and_free_translations(self):
        def sign(x, y):
            a, b = [1 if t < 3 else -1 for t in y]
            return (a, a*b, b)[x[0]//2]

        rows = alignments(6, 1, 2, sign, lambda x, y: -sign(x, y))
        self.assertTrue(all(a & b for a, b in product(rows.values(), repeat=2)))
        self.assertEqual([incompatible(6, 1, l, rows) for l in range(1, 7)], [0, 0, 0, 3, 6, 6])
        cube = {(x, y, z): sign((x,), (y, z)) for x, y, z in grid(6, 3)}
        self.assertEqual(sum(cube.values()), 0)
        differences = [sum(v == cube[(x+i) % 6, (y+j) % 6, (z+k) % 6]
                           for (x, y, z), v in cube.items()) for i, j, k in grid(6, 3)]
        self.assertEqual(min(differences), 72)

    def test_sharp_distance_even_for_unequal_projected_gaps(self):
        for n, q, r in [(8, 1, 1), (8, 2, 1), (8, 1, 2), (8, 2, 2), (8, 1, 3), (12, 1, 2)]:
            x, y = diagonal_pair(n, q, r)
            for field in (x, y):
                self.assertEqual(sum(field(z, w) for z in grid(n, q) for w in grid(n, r)),
                                 n**(q+r)//2)
            rows = alignments(n, q, r, x, y)
            for subset in combinations(set(rows.values()), r):
                moves = -1
                for mask in subset:
                    moves &= mask
                self.assertTrue(moves)
            for side in range(1, n+1):
                self.assertEqual(incompatible(n, q, side, rows),
                                 max(0, n-(r+1)*(n-side))**q, (n, q, r, side))

    def test_half_period_orbits_reuse_the_same_copies(self):
        for r in range(1, 6):
            vectors = [[int(i == j) for j in range(r)] for i in range(r)]
            if r > 1:
                vectors[0][1] = 8
            vectors.append([-sum(col) for col in zip(*vectors, strict=True)])
            changes = [tuple(dot(v, t) % 2 for v in vectors) for t in grid(2, r)]
            self.assertEqual(set(changes), {t for t in grid(2, r+1) if sum(t) % 2 == 0})
            for omit in range(r+1):
                self.assertEqual({t[:omit]+t[omit+1:] for t in changes}, set(grid(2, r)))
            for values in zip(*changes, strict=True):
                for s in (Q(1, 4), Q(3, 4), Q(1, 7)):
                    bits = [int((s+Q(i, 2)+Q(1, 4)) % 1 < Q(1, 2)) for i in values]
                    self.assertEqual(sum(bits), len(bits)//2)
                    for i, j in combinations(range(len(bits)), 2):
                        self.assertEqual(bits[i] == bits[j], values[i] == values[j])

    def test_crt_different_prime_powers_and_fractional_background(self):
        # Both primes are repeated in N. A shift by N/P is zero mod P,
        # so the pattern must use the full prime power as in §19.1.
        n = 36
        active = {0: (2, 4, 0), 18: (2, 4, 1), 9: (3, 9, 0), 27: (3, 9, 1)}

        def value(x, y, flip):
            if x[0] not in active:
                return y[0] % 6 < 2
            p, power, side = active[x[0]]
            return (y[0]+side*flip*(power//p)*math.ceil(p/4)) % power < power//2

        rows = alignments(n, 1, 1, lambda x, y: value(x, y, 0), lambda x, y: value(x, y, 1))
        self.assertEqual(incompatible(n, 1, 18, rows), 0)
        self.assertGreater(incompatible(n, 1, 19, rows), 0)
        for r in (1, 2, 3):
            primes = (2, 3, 5)
            c = math.prod(primes)
            sizes = [c**r//p for p in primes]
            self.assertEqual({dot(counts, sizes) % c**r for counts in product(*map(range, primes))},
                             set(range(0, c**r, c**(r-1))))

    def test_cosine_phase_on_odd_period(self):
        # With P=3 the relative phase is 1/3, not a half turn.
        n, p = 9, 3
        active = {(0,): (1, 0), (3,): (0, 1), (6,): (-1, -1)}

        def value(x, y, flip):
            if x not in active:
                return x[0] % 2
            phase = Q(dot(active[x], y), n) + Q(flip*(x == (6,)), p)
            return phase % 1 < Q(1, 3)

        a, b = (lambda x, y: value(x, y, 0)), (lambda x, y: value(x, y, 1))
        rows = alignments(n, 1, 2, a, b)
        self.assertEqual(incompatible(n, 1, 6, rows), 0)
        self.assertEqual(incompatible(n, 1, 7, rows), 3)
        self.assertTrue(all(i & j for i, j in product(rows.values(), repeat=2)))

    def test_excluded_intervals_and_box_factorization(self):
        for n in range(4, 9):
            for size in range(1, n+1):
                for points in combinations(range(n), 3):
                    omitted = {(a+j) % n for a in points for j in range(1, n-size+1)}
                    allowed = {t for t in range(n) if all((a-t) % n < size for a in points)}
                    self.assertEqual(allowed, set(range(n))-omitted)
                    self.assertGreaterEqual(len(allowed), n-3*(n-size))
                    if not allowed:
                        self.assertLessEqual(max(b-a for a, b in pairwise((*points, n+points[0]))), n-size)
                    pairs = list(zip(points, reversed(points), strict=True))
                    actual = sum(all((a-x) % n < size and (b-y) % n < size for a, b in pairs)
                                 for x, y in grid(n, 2))
                    self.assertEqual(actual, len(allowed)**2)

    def test_random_edge_multiplier_and_first_occurrence(self):
        # Exact constant term in the phase integral. Terms of order >k
        # in the density cannot contribute to this moment.
        for k in range(1, 12):
            terms = {0: 1, **{j: Q(2, 5**abs(j)) for j in range(-k, k+1) if j}}
            self.assertEqual(Q(5**k, 2)*terms[-k], 1)
            self.assertLess(sum(abs(c) for j, c in terms.items() if j), 1)
        edges = [(0, 2), (1, 3), (0, 3)]
        for path in grid(4, 5):
            remaining = True
            for a, b in edges:
                contributions = sum(path[i] == a and path[j] == b and
                                    a not in path[:i] and b not in path[:j]
                                    for i in range(5) for j in range(5) if i != j)
                self.assertEqual(contributions, int(a in path and b in path))
                remaining &= not contributions
            self.assertEqual(remaining, all(not {i, j} <= set(path) for i, j in edges))

    def test_expansion_before_translation_of_bad_rectangles(self):
        # All rectangles on a small torus, including those crossing both seams.
        n = 7
        bad = {(i, j) for i, j in grid(n, 2) if (i-j) % n < 2 or (i+j) % n == 4}

        def enlarge(s):
            return {(i+a) % n for i in s for a in range(-len(s), len(s)+1)}

        arcs = [{(i+a) % n for a in range(length)} for i in range(n) for length in range(1, n+1)]
        union = set(bad)
        for axis in range(2):
            old = set(union)
            for x in range(n):
                def row(y, x=x, axis=axis):
                    return (x, y) if axis else (y, x)
                for arc in arcs:
                    if set(map(row, arc)) <= old:
                        union.update(map(row, enlarge(arc)))
            self.assertLessEqual(len(union), 3*len(old))
        for a, b in product(arcs, repeat=2):
            if set(product(a, b)) <= bad:
                self.assertTrue(set(product(enlarge(a), enlarge(b))) <= union)


class ConductivityInteractions(unittest.TestCase):
    def test_explicit_contrast_gap_with_outward_rationals(self):
        def series(x):
            return sum(x**i/math.factorial(i) for i in range(10))

        # 25/8 < pi < 22/7 via alternating arctangents in Machin's identity.
        def atan(q, terms):
            return sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(terms))

        self.assertGreater(16*atan(5, 2)-4*atan(239, 1), Q(25, 8))
        self.assertLess(16*atan(5, 3)-4*atan(239, 2), Q(22, 7))
        x = Q(44, 21)
        self.assertLess(series(x)+x**10/math.factorial(10)/(1-x/11), Q(500, 61))
        self.assertGreater(series(Q(25, 12)), 8)
        p2 = Q(3, 2)/Q(25, 8)
        p3 = 8*Q(7, 11)**4*Q(61, 1500)*Q(7, 16)**2
        self.assertGreater(p3, Q(1, 100))
        self.assertLess(Q(25, 24), Q(49, 48)**2)
        self.assertGreater(4*Q(5, 4)*Q(1, 5)**2*Q(1, 10)*(p3-p2/96), Q(1, 10000))

    def test_green_columns_and_chebyshev_resolvent(self):
        for j in (1, 2, 5):
            k = 2*math.pi*j
            for x in (.05, .22, .51, .93):
                g = math.fsum(math.exp(-k*abs(x+i)) for i in range(-12, 13))/(2*k)
                dg = -sum(math.copysign(math.exp(-k*abs(x+i)), x+i) for i in range(-12, 13))/2
                front = math.exp(-k*x)/(2*k*(1-math.exp(-k)))
                back = math.exp(-k*(1-x))/(2*k*(1-math.exp(-k)))
                self.assertAlmostEqual(g, front+back, places=14)
                self.assertAlmostEqual(dg, k*(back-front), places=14)
                self.assertLessEqual(abs(dg), k*g*(1+1e-14))
        for t in (-1, -.72, 0, .39, 1):
            z = .2/(1+math.sqrt(.96))
            val = sum(z**j*math.cos(j*math.acos(t)) for j in range(1, 19))
            self.assertAlmostEqual((1+2*val)/math.sqrt(.96), 1/(1-.2*t), places=14)

    def test_anisotropic_kernel_sign_for_every_permutation(self):
        # Normalize (40) by its first diagonal entry; use D_0 between links.
        for d in range(2, 7):
            r = d-1
            f, a = 1.25, 2.5
            v = [[int(i == j) for j in range(r)] for i in range(r)]
            if r > 1:
                v[0][1] = 32
            v.append([-sum(t) for t in zip(*v, strict=True)])
            for perm in permutations(range(d)):
                row = [1., 0.]
                for i, (j, h) in enumerate(pairwise(perm)):
                    m = [-sum(v[t][l] for t in perm[:i+1]) for l in range(r)]
                    k = 2*math.pi*math.sqrt(a*dot(m, m)/f)
                    ratio = 2*math.pi*m[0]/k
                    off = 1j*ratio*math.tanh(k*(((j-h)/d % 1)-.5))
                    row = [row[0]+row[1]*off, -a/f*(row[0]*off-row[1]*ratio**2)]
                self.assertGreater(row[0].real, .5)
                self.assertEqual(row[0].imag, 0)

    def test_phase_extraction_and_smoothing_exponents(self):
        for n in (8, 12, 20):
            g = [1 if (i+n//4) % n < n//2 else -1 for i in range(n)]
            harmonic = sum(v*cmath.exp(-2j*math.pi*i/n) for i, v in enumerate(g))/n
            self.assertAlmostEqual(abs(harmonic), 2/(n*math.sin(math.pi/n)), places=14)
            for i in range(n):
                val = sum(g[(i+j) % n]*cmath.exp(-2j*math.pi*j/n) for j in range(n))/n
                self.assertAlmostEqual(abs(val-harmonic*cmath.exp(2j*math.pi*i/n)), 0, places=14)
        for d in range(2, 16):
            power = (2*d+2)*(d+2)+d+2
            self.assertGreater(power-(2*d+2)*(d+2), d)
            self.assertGreater(Q(1, 8)-Q(d+2, 16*(d+2)), Q(1, 32*(d+2)))

    def test_single_pixel_compression_at_fixed_transverse_frequency(self):
        # q=1. The lost longitudinal zero mode and the transverse diagonal
        # have total weight O(1/N) for a compressor of width one pixel.
        for m in (1, 3, 7):
            prev = 1.
            for n in (24, 96, 384):
                weight = [math.sin(math.pi*i/n)**2/(math.pi*i/n)**2 for i in range(1, 12*n)]
                yy = (1+2*math.fsum(v*m*m/(m*m+i*i) for i, v in enumerate(weight, 1)))/n
                # By Parseval the longitudinal diagonal is exactly 1 - yy
                # when the remaining tail is included. Bound the tail here.
                tail = 2*n*m*m/(3*math.pi**2*(12*n-1)**3)
                self.assertLess(yy+tail, prev)
                self.assertLessEqual(yy+tail, (1+math.pi*m)/n)
                prev = yy

    def test_two_endpoint_factors_layered_green_kernel(self):
        # (66) at alpha=1, beta=2, p=1/2, with both points in the middle
        # of weak layers. Compute the solution and flux from exact ODE steps.
        def mul(a, b):
            return tuple(tuple(dot(r, c) for c in zip(*b, strict=True)) for r in a)

        def power(a, count):
            if not count:
                return ((1., 0.), (0., 1.))
            half = power(mul(a, a), count//2)
            return mul(a, half) if count % 2 else half

        freq = 2*math.pi
        def step(a, dx):
            c, s = math.cosh(freq*dx), math.sinh(freq*dx)
            return ((c, s/(freq*a)), (s*freq*a, c))

        harm, avg = 4/3, 3/2
        decay = freq*math.sqrt(avg/harm)
        g = math.cosh(decay/4)/(2*harm*decay*math.sinh(decay/2))
        dg = -math.sinh(decay/4)/(2*harm*math.sinh(decay/2))
        target = ((g, -harm*dg), (harm*dg, -harm**2*decay**2*g))
        prev = 1.
        for n in (16, 64, 256):
            weak = step(1, 1/(4*n))
            period = mul(weak, mul(step(2, 1/(2*n)), weak))
            (a, b), (c, d) = power(period, n)
            det = (1-a)*(1-d)-b*c
            jumps = ((-b/det, (1-d)/det), ((a-1)/det, c/det))
            actual = mul(power(period, n//4), jumps)
            err = max(abs(actual[i][j]/target[i][j]-1) for i, j in product(range(2), repeat=2))
            self.assertLess(err, prev/10)
            prev = err
        self.assertLess(prev, .0001)

    def test_harmonic_extraction_for_three_shifted_strips(self):
        # (65) with a separate discrete phase on every strip, including the
        # last-strip translation. The test sums before Fourier extraction.
        n = 9
        gamma = 3
        root = cmath.exp(-2j*math.pi/n)
        c = sum(root**k for k in range(n//3))/n
        v = ((1, 0), (1, 1), (-2, -1))
        for coords in (((1, 2), (2, 3), (3, 4)), ((0, 0), (5, 1), (3, 7))):
            base = [dot(a, b) % n for a, b in zip(v, coords, strict=True)]
            value = 0j
            for phase in product(range(n), repeat=3):
                a, b, last = [(x+t) % n for x, t in zip(base, phase, strict=True)]
                if max(a, b) < n//3:
                    diff = int(last < n//3)-int((last+gamma) % n < n//3)
                    value += diff*root**sum(phase)
            expected = (1-root**(-gamma))*c**3*root**(-sum(base))
            self.assertAlmostEqual(abs(value/n**3-expected), 0, places=13)

    def test_distinct_exponents_recover_unsigned_path(self):
        # Formal independent lengths, indexed by cuts modulo complements (§19.4).
        for k in (3, 4, 5):
            groups = {}
            for path in permutations(range(k)):
                for signs in product((-1, 1), repeat=k-1):
                    slopes = [[] for _ in range(k)]
                    for i, (a, b) in enumerate(pairwise(path)):
                        side = set(path[:i+1])
                        if k-1 in side:
                            side = set(range(k))-side
                        cut = sum(1 << j for j in side)
                        slopes[a].append(signs[i]*cut)
                        slopes[b].append(-signs[i]*cut)
                    key = tuple(tuple(sorted(row)) for row in slopes)
                    groups.setdefault(key, []).append((path, signs))
            for (p, s), (q, t) in groups.values():
                self.assertEqual(q, p[::-1])
                self.assertEqual(t, tuple(-x for x in s[::-1]))

    def test_shortest_weighted_paths_and_positive_products(self):
        for k in range(3, 8):
            totals = []
            for path in permutations(range(k)):
                steps = [min((x-y) % k, (y-x) % k) for x, y in pairwise(path)]
                sets = []
                for j in range(1, k):
                    subset = set(path[:j])
                    sets.append(set(range(k))-subset if k-1 in subset else subset)
                length = math.fsum(t*math.sqrt(len(s)) for t, s in zip(steps, sets, strict=True))
                totals.append((length, steps, sets, path.index(k-1)))
            best = min(item[0] for item in totals)
            for length, steps, sets, center in totals:
                if length == best:
                    self.assertEqual(set(steps), {1})
                    self.assertLessEqual(abs(2*center+1-k), 1)
                    for a, b in pairwise(sets):
                        self.assertLess(len(a & b)**2, len(a)*len(b))


if __name__ == "__main__":
    unittest.main()
