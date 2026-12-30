"""Finite checks for the two conductivity thresholds, not an asymptotic proof."""
import cmath
import math
import unittest
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, pairwise, product

from test_corridor_microstructures import FIRST, SECOND, six


def windows(mask, n, side):
    return Counter(tuple(((x+i) % n, (y+j) % n) in mask
                         for i, j in product(range(side), repeat=2))
                   for x, y in product(range(n), repeat=2))


def triples(mask, n):
    """Count translations by intersections of bitsets, retaining both axes."""
    shifts = [sum(1 << ((x+i) % n + n*((y+j) % n)) for x, y in mask)
              for i, j in product(range(n), repeat=2)]
    return [(shifts[0] & a & b).bit_count() for a in shifts for b in shifts]


def cross(mask):
    return {(3*x+i, 3*y+j) for x, y in mask for i, j in product(range(3), repeat=2)
            if i == 1 or j == 1}


def shift_law(points, s, axis):
    """Exact law at one scale: a 3x3 stripe prototype, 2 copies per axis."""
    period = 3 << s
    groups = {}
    for i, (x, y) in enumerate(points):
        groups.setdefault((x//(2*period), y//(2*period)), []).append(i)
    counts = Counter({0: 1})
    for indices in groups.values():
        local = Counter(sum(1 << i for i in indices
                            if (points[i][axis]+offset) % period < (1 << s))
                        for offset in range(period))
        counts = Counter({x | y: a*b for x, a in counts.items() for y, b in local.items()})
    return counts, len(groups)


def swapped(law, npoints, n0, exchanges):
    """Hypergeometric transition on the observed bits in a larger cube."""
    total = sum(law.values())
    result = Counter()
    for before, count in law.items():
        for after in range(1 << npoints):
            prob = Q(count, total)
            for bits, size in ((before, n0//3), ((1 << npoints)-1-before, 2*n0//3)):
                needed = ((after ^ before) & bits).bit_count()
                if needed > exchanges:
                    prob = Q()
                    break
                prob *= Q(math.comb(size-bits.bit_count(), exchanges-needed), math.comb(size, exchanges))
            result[after] += prob
    return result


class ConductivityPrecision(unittest.TestCase):
    def test_rare_clean_pair_at_the_first_scale(self):
        # Two adjacent cells: one orientation never changes. In the other
        # direction the probability of (1,0) is exactly 1/(3*2**s).
        for levels in (2, 5, 9):
            a = b = Q()
            for s in range(levels):
                for axis in (0, 1):
                    raw, _ = shift_law([(0, 0), (1, 0)], s, axis)
                    value = Q(raw[1], sum(raw.values()))
                    self.assertEqual(value, Q(1-axis, 3 << s))
                    a += value/levels
                    b += Q(2*(s+1), levels*(levels+1))*value
            self.assertGreaterEqual(a*levels, Q(1, 3))
            self.assertLess(b*levels**2, Q(8, 3))

    def test_weighted_scales_and_adaptive_leaves(self):
        sites = [(0, 0), (1, 0), (0, 6), (13, 4), (46, 20)]
        levels = 7
        for axis in (0, 1):
            whole, branches = Counter(), Counter()
            for s in range(levels):
                weight = Q(2*(s+1), levels*(levels+1))
                raw, _ = shift_law(sites, s, axis)
                for bits, count in raw.items():
                    first = bits & 1
                    second = (bits >> (1+first)) & 1
                    third = (bits >> (3+second)) & 1
                    whole[first, second, third] += weight*Q(count, sum(raw.values()))
                for first, second, third in product(range(2), repeat=3):
                    points = [sites[0], sites[1+first], sites[3+second]]
                    raw, _ = shift_law(points, s, axis)
                    prob = Q(raw[first+2*second+4*third], sum(raw.values()))
                    branches[first, second, third] += weight*prob
            self.assertEqual(whole, branches)
            self.assertEqual(sum(whole.values()), 1)

    def test_all_partial_assignments_multiple_scales(self):
        # Non-dyadic B=6, and a plateau with b_s=1, including s large
        # enough that the crossing bound is strictly less than one.
        points = [(0, 0), (0, 1), (1, 1), (1, 5), (4, 2)]
        n0 = (6 << 5)**2
        rho = Q(2, 3)+Q(3, 144)
        for s in range(6):
            laws = []
            for axis in (0, 1):
                raw, _ = shift_law(points, s, axis)
                dist = swapped(raw, len(points), n0, n0//144)
                self.assertEqual(sum(dist.values()), 1)
                laws.append(dist)
            for pattern in product((-1, 0, 1), repeat=len(points)):
                ones = sum(1 << i for i, v in enumerate(pattern) if v == 1)
                use = sum(1 << i for i, v in enumerate(pattern) if v != -1)
                a, b = [sum(p for x, p in law.items() if x & use == ones) for law in laws]
                self.assertLessEqual(max(a, b), rho if use else 1)
                self.assertLessEqual(abs(a-b), rho*min(1, Q(12, 1 << s)))

        for s in range(3):
            sites = [(0, 0), (1, 1), (6, 2), (14, 6), (22, 14)]
            law, occupied = shift_law(sites, s, 0)
            self.assertEqual(occupied, (4, 3, 1)[s])
            self.assertLessEqual(max(swapped(law, 5, n0, n0//144).values()), rho**occupied)

    def test_parity_product_and_harmonic_gap(self):
        for k in range(1, 10):
            z = [(Q(i+1, i+4), Q(i+2, i+7)) for i in range(k)]
            diff = [Q(), Q()]
            for word in product(range(2), repeat=k):
                sign = (-1)**sum(word)
                diff[0] += sign*math.prod(row[v] for row, v in zip(z, word, strict=True))
                diff[1] += sign*k/sum(Q(1+2*v, 6) for v in word)
            self.assertEqual(diff[0], math.prod(a-b for a, b in z))
            # sum (-1)^r binom(k,r)/(z+r) = k! / (z ... (z+k)).
            reference = 3*k*math.factorial(k)/math.prod(Q(k, 2)+i for i in range(k+1))
            self.assertEqual(diff[1], reference)
            self.assertGreater(diff[1], 0)

    def test_balanced_strip_lists_and_two_variational_costs(self):
        for k in range(1, 6):
            words = list(range(1 << k))
            even = [x for x in words if not x.bit_count() % 2]
            f = {x: Q(6*k, k+2*x.bit_count()) for x in words}
            plus = sum(f[x] for x in even)/len(even)
            mid = sum(f.values())/len(words)
            minus = 2*mid-plus
            for xi in words:
                for rows, mean in [(even*2, (plus, minus)[xi.bit_count() % 2]), (words, mid)]:
                    partial = Q()
                    for h in rows*3:
                        partial += f[xi ^ h]-mean
                        self.assertLessEqual(abs(partial), 4*len(words))
                    self.assertEqual(partial, 0)

            serial = 2/(1/plus+1/minus)
            loss = (plus-minus)**2/(4*mid)
            self.assertEqual(mid-serial, loss)
            for frame in (Q(0), Q(1, 7), Q(1, 4)):
                field = current = Q()
                for sign in (plus, minus):
                    for mass, mu in [(1-frame, sign), (frame, mid)]:
                        field += mass*(serial/sign)**2*mu/2
                        current += mass*sign**2/(2*mu)
                self.assertEqual(2*mid-current, mid-frame*loss)
                self.assertEqual(field, mid-(1-2*frame)*loss)
                self.assertEqual(2*mid-current-field, (1-3*frame)*loss)

    def test_repeated_bits_are_invisible_below_order_twice_k(self):
        # Each independent cube yields a fair pair: equal or opposite, as
        # selected by a bit of the common word and a fixed even-row shift.
        for k in (1, 2, 3):
            words = range(1 << k)
            shifts = [x for x in words if not x.bit_count() % 2]*2
            laws = (Counter(), Counter())
            indices = [*range(k), 0]
            for word, coins in product(words, range(1 << len(indices))):
                outcome = 0
                for j, bit in enumerate(indices):
                    a = (coins >> j) & 1
                    b = a ^ (((word ^ shifts[j]) >> bit) & 1)
                    outcome |= (a+2*b) << (2*j)
                laws[word.bit_count() % 2][outcome] += 1
            first = None
            for size in range(1, 2*k+1):
                for positions in combinations(range(2*len(indices)), size):
                    mask = sum(1 << i for i in positions)
                    counts = []
                    for law in laws:
                        restricted = Counter()
                        for x, n in law.items():
                            restricted[x & mask] += n
                        counts.append(restricted)
                    if counts[0] != counts[1]:
                        first = size
                        break
                if first is not None:
                    break
            self.assertEqual(first, 2*k)

    def test_window_counts_under_tile_permutation(self):
        # Four different interiors, one repeated collar, and a non-aligned remainder.
        n, side, margin = 25, 11, 3
        base = {(x, y) for x, y in product(range(n), repeat=2)
                if max(x, y) >= 2*side and (x+3*y) % 5 < 2}

        def layout(swap, gap):
            mask = base.copy()
            for x, y in product(range(2*side), repeat=2):
                a, i = divmod(x, side)
                b, j = divmod(y, side)
                inside = min(i, j, side-1-i, side-1-j) >= gap
                kind = 2*b+a if swap else 2*a+b
                if ((i+2*j+kind) % 5 <= kind if inside else (i*j) % 3 == 1):
                    mask.add((x, y))
            return mask

        x, y = (layout(flag, margin) for flag in (0, 1))
        self.assertNotEqual(x, y)
        for r in range(1, margin+1):
            self.assertEqual(windows(x, n, r), windows(y, n, r))
        self.assertNotEqual(windows(layout(0, 0), n, margin), windows(layout(1, 0), n, margin))

    def test_log_filter_on_fourier_modes(self):
        # Identity (6) also holds for the Gaussian profile; integrate
        # independently in log coordinates with both signs of anisotropy.
        length = 7
        for j in ((0, 2), (3, 0), (3, 4), (4, 2, 1), (1, 3, 5, 7)):
            axial, lateral = j[0]**2, sum(x*x for x in j[1:])
            a = length**2*axial+lateral
            b = axial+length**2*lateral
            m = axial/(axial+lateral)
            expected = math.log((1+48*(1-m))/(1+48*m))/2
            val = math.fsum(math.exp(-a*t)-math.exp(-b*t)
                            for t in (math.exp(i/50) for i in range(-2000, 501)))/100
            self.assertAlmostEqual(val, expected, places=11)

    def test_interpolation_after_taking_powers(self):
        # Continuous Fourier coefficients of the piecewise linear interpolant
        # evaluated by interval quadrature vs the aliased discrete spectrum.
        row = [1, 0, 1, 0, 0]
        n = len(row)
        pairs = [sum(v*row[(i+j) % n] for i, v in enumerate(row))/n for j in range(n)]
        self.assertNotEqual((pairs[0]**3+pairs[1]**3)/2, ((pairs[0]+pairs[1])/2)**3)
        steps = 180
        for k in (1, 2, 3, 7):
            samples = [v**k for v in pairs]
            for m in range(12):
                w = 2*math.pi*m/n
                dft = sum(x*math.cos(w*i) for i, x in enumerate(samples))/n
                self.assertGreaterEqual(dft, -1e-13)
                predicted = dft*(math.sin(w/2)/(w/2))**2 if w else dft
                actual = math.fsum((2 if j % 2 == 0 else 4)*math.cos(w*(i+j/steps))*
                                   (a+(b-a)*j/steps)
                                   for i, (a, b) in enumerate(pairwise(samples+samples[:1]))
                                   for j in range(steps))/(3*steps*n)
                self.assertAlmostEqual(actual, predicted, delta=2e-9)

    def test_majority_response_and_binary_sensor(self):
        for j in range(10):
            m = 2*j+1
            for mu in (Q(-1, 9), Q(0), Q(1, 12)):
                p = (1+mu)/2
                deriv = sum(math.comb(m, k)*p**k*(1-p)**(m-k)*(k/p-(m-k)/(1-p))
                            for k in range(j+1, m+1))
                self.assertEqual(deriv, m*math.comb(2*j, j)*((1-mu**2)/4)**j)
                for flip in (Q(1, 8), Q(2, 5)):
                    q = flip+(1-2*flip)*p
                    self.assertEqual((q*(1-flip)-(1-q)*flip)/(1-2*flip), p)

    def test_bounded_gaussian_sine_response(self):
        # Integrate against the standard normal, independently of the
        # characteristic-function identity in section 7.2.
        for p, noise, freq in product((0., .125, .75), (.2, 1.7, 3.), (.1, .45)):
            integral = math.fsum(math.sin(freq*(p+noise*z))*math.exp(-z*z/2)
                                 for z in (i/40 for i in range(-400, 401)))
            avg = integral*math.exp((freq*noise)**2/2)/(40*math.sqrt(2*math.pi))
            self.assertAlmostEqual(avg, math.sin(freq*p), places=13)

    def test_four_squares_repeated_background_and_exact_windows(self):
        # Includes odd N, unequal A, B, and a region in the second half
        # which is one complete AB repeat longer than in the first.
        for m, left, right, w in [(1, 3, 2, 2), (2, 2, 1, 1), (1, 2, 2, 1)]:
            gap = left+right
            a = m*gap+left
            n = 2*a+gap
            self.assertEqual(n, (2*m+3)*left+(2*m+1)*right)

            def chi(x, n=n, a=a, gap=gap):
                x %= n
                return (x if x < a else x-a) % gap

            self.assertEqual(Counter(map(chi, range(n))),
                             Counter({x: 2*m+1+2*(x < left) for x in range(gap)}))
            for z in range(-a, a):
                self.assertEqual(chi(z), chi(a+z))
            background = {(x, y) for x, y in product(range(n), repeat=2)
                          if (chi(x)*3+chi(y)+chi(x)*chi(y)) % 5 < 2}
            samples = []
            for transpose in (False, True):
                sheet = background.copy()
                for x, y in product((0, a), repeat=2):
                    code = (1 if x else 0)+2*bool(y)
                    if transpose:
                        code = code//2+2*(code % 2)
                    for u, v in product(range(w), repeat=2):
                        sheet.discard((x+u, y+v))
                        if (u+v*w+code) % 4 < 2:
                            sheet.add((x+u, y+v))
                samples.append(sheet)
            x, y = samples
            self.assertNotEqual(x, y)
            for side in (1, 2, a-w, a-w+1):
                self.assertEqual(windows(x, n, side), windows(y, n, side))

    def test_layered_block_two_axes(self):
        # Tensor costs for the two laminations in (27), including transverse flux.
        for k in range(1, 6):
            a, b = (Q(7), Q(2)), (Q(3), Q(8))
            words = list(product(range(2), repeat=k))
            for parity in (0, 1, None):
                group = [v for v in words if parity is None or sum(v) % 2 == parity]
                f = {v: k/sum(1/a[i] for i in v) for v in group}
                h = {v: sum(b[i] for i in v)/k for v in group}
                f0 = sum(f.values())/len(group)
                r0 = len(group)/sum(1/x for x in h.values())
                field = current = Q()
                for v in group:
                    for i in v:
                        field += a[i]*(2*f[v]/a[i])**2+b[i]*(3*r0/h[v])**2
                        current += (2*f[v]/f0)**2/a[i]+(3*b[i]/h[v])**2/b[i]
                self.assertEqual(field/(len(group)*k), 4*f0+9*r0)
                self.assertEqual(current/(len(group)*k), 4/f0+9/r0)

            transverse = {v: sum(a[1-i] for i in v)/k for v in words}
            longitudinal = {v: k/sum(1/a[i] for i in v) for v in words}
            self.assertEqual({transverse[v]*longitudinal[v] for v in words}, {a[0]*a[1]})
            self.assertEqual(sum(longitudinal.values())/sum(1/x for x in transverse.values()), a[0]*a[1])

    def test_four_squares_interaction_sign(self):
        # Check the two Fourier energies by direct complex coefficients
        # and by the difference formula at several finite cutoffs.
        for s, width in ((.375, .096), (.49, .012), (.455, .044)):
            for f, r in ((2., 2.), (2., 7.), (6., 1.5)):
                indices = range(-100, 101)
                weights = {}
                for i in indices:
                    w = width if not i else math.sin(i*math.pi*width)/(math.pi*i)
                    phase = complex(math.cos(2*math.pi*i*s), math.sin(2*math.pi*i*s))
                    weights[i] = (abs(w*(1+phase))**2, abs(w*(1-phase))**2, w*w, phase.real)
                direct, expanded = [], []
                for i, j in product(indices, repeat=2):
                    if not i:
                        continue
                    scale = i*i/(f*i*i+r*j*j)
                    p, q, v, c = weights[i]
                    u, z, w, h = weights[j]
                    direct.append(scale*(q*u-p*z))
                    expanded.append(8*scale*v*w*(h-c))
                self.assertAlmostEqual(math.fsum(direct), math.fsum(expanded), delta=1e-16)
                self.assertGreater(math.fsum(direct), 0)

    def test_disjoint_patches_interaction_lower_bound(self):
        # For the finite nearest-neighbour Laplacian the 1D heat kernel is
        # positive too. Its zero transverse frequency gives exactly 8 vol^4/f.
        for n, a, width in ((19, 8, 3), (22, 10, 1), (32, 12, 7)):
            phase = [cmath.exp(2j*math.pi*i/n) for i in range(n)]
            coeff = [abs(sum(z**x for x in range(width))/n)**2 for z in phase]
            c = [(z**a).real for z in phase]
            modes = [abs(1-z)**2 for z in phase]
            self.assertAlmostEqual(sum(x*y for x, y in zip(c, coeff, strict=True)), 0, places=14)
            for f, r in ((1., 5.), (4., 4.), (2.5, .35)):
                kernel = [[u/(f*u+r*v) if u else 0. for v in modes] for u in modes]
                along = [math.fsum(kernel[i][j]*c[j]*coeff[j] for j in range(n)) for i in range(n)]
                across = [math.fsum(kernel[i][j]*c[i]*coeff[i] for i in range(n)) for j in range(n)]
                self.assertGreaterEqual(min(along), -1e-14)
                self.assertLessEqual(max(across), 1e-14)
                self.assertAlmostEqual(across[0], -(width/n)**2/f, places=14)
                gap = 8*math.fsum(w*(x-y) for w, x, y in zip(coeff, along, across, strict=True))
                self.assertGreaterEqual(gap, 8*(width/n)**4/f-1e-14)

    def test_vector_parity_distance_and_rare_events(self):
        for k in range(1, 6):
            rows = [[(Q(1, 2), Q(1, 3), Q(1, 6)),
                     (Q(1, 2+j), Q(1, 2), Q(1, 2)-Q(1, 2+j))] for j in range(k)]
            expected = math.prod(sum(abs(a-b) for a, b in zip(*row, strict=True))/2 for row in rows)
            norms = Q()
            for answer in product(range(3), repeat=k):
                masses = [Q(), Q()]
                for vector in product(range(2), repeat=k):
                    masses[sum(vector) % 2] += math.prod(row[i][v] for row, i, v in
                                                          zip(rows, vector, answer, strict=True))
                norms += abs(masses[0]-masses[1])
            self.assertEqual(norms/(2**k), expected)
        for mean in (.001, .125, .8, 1., 300.):
            for observed in (0., .02, 1., 5., 30., 300.):
                rate = mean-observed
                if observed:
                    rate += observed*math.log(observed/mean)
                self.assertGreaterEqual(rate+1e-12, (math.sqrt(observed)-math.sqrt(mean))**2)

    def test_two_balanced_square_motifs(self):
        g, step, count = 8, 10, 64
        band = set(range(7, 57))
        cells = {(i, j) for i, j in product(range(count), repeat=2) if j in band}
        self.assertEqual(cells, {(count-1-i, count-1-j) for i, j in cells})
        self.assertEqual(len(cells)*g*g*2, (step*count)**2)
        self.assertNotEqual(cells, {(j, i) for i, j in cells})
        for edge, p, ratio in [(8, Q(1, 2), Q(1018, 1000)), (50_000, Q(50_000, 50_002)**2/2, 60)]:
            r = Q(edge, edge+2)
            self.assertTrue(p < r**2 and 2*r > 1+p)
            for contrast in (Q(1001, 1000), Q(2), Q(1000)):
                a = 1+p*(contrast-1)/(1+(1-r)*(contrast-1))
                b = 1+p*(contrast-1)/(1+(r-p)*(contrast-1))
                self.assertGreater(a, b)
                self.assertEqual(a, 1-p/r+(p/r)/(1-r+r/contrast))
                self.assertEqual(b, 1/(1-p/r+(p/r)/(1-r+r*contrast)))
                if contrast == 1000:
                    self.assertGreater((a+b)**2/(4*a*b), ratio)

    def test_balanced_motif_spectrum_and_shifted_queries(self):
        # Two centrally symmetric motifs on a 4x4 lattice, fractions 1/2.
        # Compare continuous Fourier coefficients via equal pixel integrals,
        # then compare assignment frequencies by conditioning on the residue.
        m, n = 4, 5
        a = {(x, y) for x, y in product(range(m), repeat=2) if y in (1, 2)}
        b = {(y, x) for x, y in a}
        z = {(x, y) for x, y in product(range(n), repeat=2) if (x*y+x-y) % 5 < 3}
        mosaic = {(m*x+i, m*y+j) for x, y in product(range(n), repeat=2)
                  for i, j in (a if (x, y) in z else b)}
        for axis in (0, 1):
            self.assertEqual(sum(p[axis] for p in a), sum(p[axis] for p in b))

        def coeff(points, length, u, v):
            return sum(cmath.exp(-2j*math.pi*(u*x+v*y)/length) for x, y in points)/length**2

        for i, j in product(range(-6, 7), repeat=2):
            aa, bb = (coeff(mask, m, i/n, j/n) for mask in (a, b))
            expected = (bb if i % n == j % n == 0 else 0)+(aa-bb)*coeff(z, n, i, j)
            self.assertLess(abs(expected-coeff(mosaic, n*m, i, j)), 1e-14)
        self.assertAlmostEqual(sum(abs(coeff(z, n, i, j))**2 for i, j in product(range(n), repeat=2)),
                               len(z)/n**2, places=14)
        for offsets in [[(0, 0), (11, 6), (15, 17)], [(2, 1), (2, 0), (21, 2), (0, 22)]]:
            observed = Counter(tuple(((x+i) % (n*m), (y+j) % (n*m)) in mosaic for i, j in offsets)
                               for x, y in product(range(n*m), repeat=2))
            predicted = Counter()
            for rx, ry in product(range(m), repeat=2):
                tiles = [((rx+i)//m, (ry+j)//m, ((rx+i) % m, (ry+j) % m)) for i, j in offsets]
                for x, y in product(range(n), repeat=2):
                    out = tuple(p in (a if ((x+i) % n, (y+j) % n) in z else b) for i, j, p in tiles)
                    predicted[out] += 1
            self.assertEqual(observed, predicted)

    def test_multiscale_tree_coupling(self):
        # The shift law is computed directly at each level. Collapsing all
        # queried bits to a representative in each cube is the common law.
        sites = [(0, 0), (1, 1), (5, 2), (6, 1), (15, 7), (37, 44), (77, 1)]
        for seq in (sites, sites[::-1]):
            vertices = list(range(len(seq)))
            edges = []
            for s in range(8):
                boxes = [(x//(6 << s), y//(6 << s)) for x, y in seq]
                roots = {}
                for i in vertices:
                    a = roots.setdefault(boxes[i], i)
                    if a != i:
                        edges.append((s, a, i))
                vertices = list(roots.values())
                self.assertEqual(len(edges)+len(vertices), len(seq))
                reductions = []
                for axis in (0, 1):
                    counts, size = shift_law(seq, s, axis)
                    self.assertEqual(size, len(roots))
                    total = sum(counts.values())
                    reduced = Counter()
                    disagreement = 0
                    for word, count in counts.items():
                        common = sum(((word >> roots[b]) & 1) << j for j, b in enumerate(boxes))
                        reduced[common] += Q(count, total)
                        disagreement += count*(common != word)
                    reductions.append(reduced)
                    different_edges = 0
                    for level, i, j in edges:
                        mis = sum(v for w, v in counts.items() if ((w >> i) ^ (w >> j)) & 1)
                        self.assertLessEqual(Q(mis, total), Q(2, 3)*min(1, Q(12, 1 << (s-level))))
                        different_edges += mis
                    self.assertLessEqual(disagreement, different_edges)
                self.assertEqual(reductions[0], reductions[1])
            self.assertEqual(len(edges), len(seq)-1)

    def test_budget_noisy_list_comparison(self):
        # Exact coin tails, including ties, and sampling without replacement.
        for nu, affinity in ((Q(0), Q(0)), (Q(1, 10), Q(3, 5)), (Q(1, 5), Q(4, 5))):
            self.assertEqual(affinity**2, 4*nu*(1-nu))
            for j in range(14):
                err = sum(math.comb(j, k)*nu**k*(1-nu)**(j-k) for k in range((j+1)//2, j+1))
                self.assertLessEqual(err, affinity**j)
            for n in (7, 12):
                for l, disagree in product(range(n+1), repeat=2):
                    mgf = sum(math.comb(disagree, j)*math.comb(n-disagree, l-j)*affinity**j
                              for j in range(l+1))/math.comb(n, l)
                    self.assertLessEqual(mgf, (1-(1-affinity)*Q(disagree, n))**l)

    def test_budget_hilbert_fourth_moment(self):
        # Exact integration of a fourth power uses any grid avoiding aliasing.
        for slope in (math.sqrt(2), -math.sqrt(5), math.pi/8):
            waves = [(1, 0, 1.), (1, -1, -.9), (-2, 1, .2), (1, 2, 1.3), (0, -1, .75)]
            fourth, cross_terms = [], []
            for x, y in product(range(13), repeat=2):
                g = h = 0.
                for i, j, a in waves:
                    angle = 2*math.pi*(i*x+j*y)/13
                    g += a*math.cos(angle)
                    h += a*math.sin(angle)*math.copysign(1, i+j*slope)
                fourth.append(g**4+h**4)
                cross_terms.append(6*g*g*h*h)
            self.assertAlmostEqual(math.fsum(fourth)/169, math.fsum(cross_terms)/169, places=12)

    def test_sparse_tile_interaction(self):
        # Check (36) with its nonzero common background. The two separate
        # energies include a much larger term than the difference for small rho.
        a, b = Q(11, 2), Q(3)
        n, offset, width = 29, 13, 4
        coeff = []
        for i in range(n):
            z = cmath.exp(2j*math.pi*i/n)
            w = sum(z**j for j in range(width))/n
            coeff.append((w*(1+z**offset), w*(1-z**offset), abs(1-z)**2))
        for m in (2, 5, 19, 101):
            rho = Q(1, m)
            plus = (1-rho)*a+rho*b
            minus = 1/((1-rho)/a+rho/b)
            self.assertEqual(plus-minus, rho*(1-rho)*(a-b)**2/((1-rho)*b+rho*a))
            self.assertEqual(a*b/minus, (1-rho)*b+rho*a)
            shift, delta = float((plus+minus)/2-a), float((plus-minus)/2)
            exact_difference, signed_difference = [], []
            for (p, q, i), (u, v, j) in product(coeff, repeat=2):
                if i == 0:
                    continue
                weight = i/(float(a)*i+float(b)*j)
                background = shift*p*u
                x, y = delta*p*v, delta*q*u
                exact_difference.append(weight*(abs(background+y)**2-abs(background+x)**2))
                signed_difference.append(weight*(abs(y)**2-abs(x)**2))
            self.assertAlmostEqual(math.fsum(exact_difference), math.fsum(signed_difference), delta=1e-16)
            self.assertGreater(math.fsum(exact_difference), delta**2*8*(width/n)**4/float(a))

    def test_sparse_response_list_and_total_variation(self):
        for l in (1, 4, 9, 63, 300):
            for j in (1, 2, 7, 20, 60):
                size = sum(math.comb(l, i) for i in range(min(j, l)+1))
                self.assertLessEqual(size, (math.e*(1+l/j))**j)
        n, side = 29, 3
        base = {(x, y) for x, y in product(range(27), repeat=2) if y % side == 1}
        turns = {(0, 1), (1, 3), (4, 0), (3, 5)}
        changed = {(x, y) for x, y in product(range(27), repeat=2)
                   if (x//side, y//side) in turns and (x % side == 1) != (y % side == 1)}
        sample = base ^ changed
        offsets = [(0, 0), (1, 2), (3, 6), (5, 8), (11, 5), (25, 14), (3, 9)]
        totals = Counter()
        for x, y in product(range(n), repeat=2):
            probes = [((x+i) % n, (y+j) % n) for i, j in offsets]
            errors = sum((p in base) != (p in sample) for p in probes)
            totals[errors] += 1
        self.assertEqual(sum(e*v for e, v in totals.items()), len(changed)*len(offsets))
        for j in range(4):
            self.assertLessEqual((j+1)*sum(v for e, v in totals.items() if e > j),
                                 len(turns)*side**2*len(offsets))

    def test_smoothed_projection_correlation_expansion(self):
        # Discrete analogue on a small odd torus. Sums over displacements
        # are compared with applying the heat-smoothed multiplier twice.
        n = 3
        sites = list(product(range(n), repeat=2))
        modes = list(product(range(-1, 2), repeat=2))
        modes.remove((0, 0))
        field = {v: 1 if v in ((0, 1), (2, 1), (1, 0), (2, 2)) else -1 for v in sites}

        def sub(x, y):
            return ((x[0]-y[0]) % n, (x[1]-y[1]) % n)

        def phase(m, x):
            return 2*math.pi*(m[0]*x[0]+m[1]*x[1])/n

        def mult(m, i, j):
            r = m[0]**2+m[1]**2
            return m[i]*m[j]*math.exp(-0.2*r)/r

        kernel = {(x, i, j): sum(math.cos(phase(m, x))*mult(m, i, j) for m in modes)/n**2
                  for x, i, j in product(sites, range(2), range(2))}
        v = {(x, i): int(i == 0) for x, i in product(sites, range(2))}
        for _ in range(2):
            v = {(x, i): math.fsum(mult(m, i, j)*math.cos(phase(m, sub(x, y)))*field[y]*v[y, j]
                                   for m, y, j in product(modes, sites, range(2)))/n**2
                 for x, i in product(sites, range(2))}
        direct = sum(field[x]*v[x, 0] for x in sites)/n**2
        terms = []
        for a, b in product(sites, repeat=2):
            weight = sum(kernel[a, 0, i]*kernel[b, i, 0] for i in range(2))
            moment = sum(field[x]*field[sub(x, a)]*field[sub(sub(x, a), b)] for x in sites)/n**2
            terms.append(weight*moment)
        self.assertAlmostEqual(direct, math.fsum(terms), places=14)
        self.assertGreater(abs(direct), 1e-5)

    def test_wrap_classes_and_mixed_rectangles(self):
        n, step, pieces = 37, 4, 4
        positions = list(product(range(0, n, 3), range(0, n, 4)))
        for r0, r1 in [(0, 1), (2, 3)]:
            xs, ys = range(r0, n, step), range(r1, n, step)
            for a, b in product(range(2), repeat=2):
                candidates = [(i, j) for i, j in positions if (r0+i-n*a) % step in (1, 2)
                              and (r1+j-n*b) % step in (1, 2)]
                xx, yy = xs[::1 if a else -1], ys[::1 if b else -1]
                active = {(x, y): {(i, j) for i, j in candidates if (x+i)//n == a and (y+j)//n == b}
                          for x, y in product(xx, yy)}
                for (x, u), (y, v) in product(pairwise(xx), pairwise(yy)):
                    self.assertLessEqual(active[x, y], active[u, v])
                rects = []
                for i, j in product(range(pieces), repeat=2):
                    vx = xx[i*len(xx)//pieces:(i+1)*len(xx)//pieces]
                    vy = yy[j*len(yy)//pieces:(j+1)*len(yy)//pieces]
                    counts = [len(active[x, y]) for x, y in product(vx, vy)]
                    rects.append((min(counts), max(counts)))
                for k in range(1, 20):
                    self.assertLessEqual(sum(lo < k <= hi for lo, hi in rects), 2*pieces)

    def test_normalized_network_cut_and_unit_flow(self):
        low, high = six(FIRST), six(SECOND)
        self.assertEqual(triples(low, 6), triples(high, 6))
        table = ("521012", "111112", "121111")
        for mask in (low, high):
            for i, j in product(range(6), repeat=2):
                value = sum(((x+i) % 6, (y+j) % 6) in mask for x, y in mask)
                self.assertEqual(value, 9+(-1)**i*(2*int(table[i % 3][j])-1))
        cut = [((x, 5), (x, 0)) for x in range(6)]
        self.assertTrue(all(not {a, b} <= low for a, b in cut))
        self.assertEqual(Q(6**2*len(cut), 6**2), 6)
        self.assertEqual(len(set(PATH[:-1])), 8)
        self.assertEqual((PATH[-1][0]-PATH[0][0], PATH[-1][1]-PATH[0][1]), (0, 6))
        self.assertTrue(all((x % 6, y % 6) in high for x, y in PATH))
        self.assertEqual(Q(6**2, 6**2*(len(PATH)-1)), Q(1, 8))

    def test_square_pixel_continuum_cut_and_tube(self):
        low, high = cross(six(FIRST)), cross(six(SECOND))
        self.assertEqual(len(low), 90)
        self.assertEqual(triples(low, 18), triples(high, 18))
        # A seam between y=-1 and 1 has a unit jump region [a(x), a(x)+1].
        levels = []
        for j in range(6):
            x = 3*j+1
            self.assertNotEqual((x, 0) in low, (x, 17) in low)
            levels.append(-int((x, 0) in low))
            for i in (x-1, x+1):
                self.assertNotIn((i, 0), low)
                self.assertNotIn((i, 17), low)
        cost = 18+sum(Q((a-b)**2, 2) for a, b in pairwise(levels+[levels[0]]))
        self.assertEqual(cost, 19)
        tube = []
        for (x, y), (u, v) in pairwise(PATH):
            self.assertEqual(abs(x-u)+abs(y-v), 1)
            tube.extend((3*x+1+i*(u-x), (3*y+1+i*(v-y)) % 18) for i in range(3))
        self.assertEqual(len(tube), 24)
        self.assertEqual(len(set(tube)), len(tube))
        self.assertTrue(set(tube) <= high)
        self.assertEqual(Q(1, len(tube)*cost), Q(1, 456))


PATH = [(4, 0), (3, 0), (3, 1), (3, 2), (4, 2), (4, 3), (4, 4), (4, 5), (4, 6)]


if __name__ == "__main__":
    unittest.main()
