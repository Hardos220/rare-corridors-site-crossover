"""Finite algebra and sampling checks for the single-snapshot manuscript.

The rational matrix models below test identities, not continuum error bounds.
"""
import math
import unittest
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, pairwise, permutations, product

from section_schedules import (
    PreliminaryLaw,
    compensation_cost,
    compensation_endpoints,
    first_lost_order,
    first_ordered_obstructions,
    increasing_costs,
    increasing_first_jump,
    increasing_period,
    increasing_replacement,
    ordered_schedule,
    preliminary_law,
    recovery_cost,
    sparse_staircase_costs,
    staircase_cost,
    staircase_period,
    staircase_replacement,
    staircase_threshold,
    staircase_weight,
    staircase_witness,
    two_final_costs,
    two_final_period,
    two_level_costs,
)

SIGNS = (-1, 1)


def signs(size):
    return product(SIGNS, repeat=size)


def chain(field, matrix, order):
    """The scalar analogue of P_j with one unknown per site."""
    v = list(field)
    for _ in range(order-1):
        v = [f*sum(a*b for a, b in zip(row, v, strict=True))
             for f, row in zip(field, matrix, strict=True)]
    return sum(v, Q()) / len(v)


def monomials(mat, group, j):
    terms = Counter()
    for path in product(range(len(mat)), repeat=j):
        coefficient = Q(1, len(mat))
        for a, b in pairwise(path):
            coefficient *= mat[a][b]
        odds = tuple(i for i, n in sorted(Counter(path).items()) if n % 2)
        sections = tuple(sorted({group[i] for i in path}))
        terms[sections, odds] += coefficient
    return terms


def reduced(terms, z, field):
    return sum(c * math.prod(z[i] for i in sections) * math.prod(field[x] for x in odds)
               for (sections, odds), c in terms.items())


def mixture(j, t):
    return {x: (1+t*math.prod(x))*Q(1, 2**j) for x in signs(j)}


def channel(x, copies, nu):
    for answers in signs(copies):
        yield answers, math.prod(nu if y != x else 1-nu for y in answers)


def output_law(counts, t, nu):
    result = Counter()
    for x, weight in mixture(len(counts), t).items():
        outcomes = (channel(y, n, nu) for y, n in zip(x, counts, strict=True))
        for sample in product(*outcomes):
            labels, probs = zip(*sample, strict=True)
            result[labels] += weight*math.prod(probs)
    return result


class SnapshotEstimator(unittest.TestCase):
    def test_repeated_pixels_and_repeated_sections(self):
        # Projection onto the mean-zero vectors; the two left pixels
        # are different labels of the same section.
        mat = [[int(i == j)-Q(1, 3) for j in range(3)] for i in range(3)]
        groups = (0, 0, 1)
        rho, nu = Q(2, 5), Q(1, 6)
        for order in (2, 3, 4, 5):
            terms = monomials(mat, groups, order)
            for field in signs(3):
                true = chain(field, mat, order)
                self.assertEqual(reduced(terms, (1, 1), field), true)
                mean = Q()
                for delta in product(range(2), repeat=2):
                    z = [k/rho for k in delta]
                    prob = math.prod(rho if k else 1-rho for k in delta)
                    for error in signs(3):
                        obs = [f*r/(1-2*nu) for f, r in zip(field, error, strict=True)]
                        value = reduced(terms, z, obs)
                        redacted = [x if delta[g] else None for g, x in zip(groups, obs, strict=True)]
                        supported = {k: c for k, c in terms.items() if all(delta[g] for g in k[0])}
                        self.assertEqual(value, reduced(supported, z, redacted))
                        mean += prob*value*math.prod(nu if k == -1 else 1-nu for k in error)
                self.assertEqual(mean, true)

    def test_nonconjugated_moments(self):
        # Laurent coefficients of the density, including the constant.
        for a in (Q(1), Q(2), Q(37, 4)):
            radius = 4*a
            for odd, even in ((a, a), (a, 1), (0, 0), (-a, 1)):
                moments = {k: odd if k % 2 else even for k in range(1, 19)}
                density = {0: Q(1)}
                for k, value in moments.items():
                    density[k] = density[-k] = value/radius**k
                self.assertLess(sum(abs(v) for k, v in density.items() if k), 1)
                for k, value in moments.items():
                    self.assertEqual(radius**k*density[-k], value)

    def test_multilinear_variance_rescaling(self):
        rho = Q(1, 4)
        coeffs = {(): -3, (0,): 4, (0, 2): -5, (0, 1, 2): 2}
        for prob in (rho, Q(1, 2)):
            second = Q()
            for delta in product(range(2), repeat=3):
                z = [i/prob-1 for i in delta]
                val = sum(a*math.prod(z[i] for i in ix) for ix, a in coeffs.items())
                second += val**2*math.prod(prob if i else 1-prob for i in delta)
            predicted = sum(a*a*((1-prob)/prob)**len(ix) for ix, a in coeffs.items())
            self.assertEqual(second, predicted)
            self.assertLessEqual(second, prob**-3*sum(a*a for a in coeffs.values()))

    def test_fixed_size_thinning(self):
        for size, count in ((5, 3), (8, 4), (6, 6)):
            rho = Q(count, 2*size)
            for k in range(count+1):
                ways = Counter(t for a in combinations(range(size), count) for t in combinations(a, k))
                mass = math.comb(size, k)*rho**k*(1-rho)**(size-k)
                self.assertEqual(len(ways), math.comb(size, k))
                for number in ways.values():
                    self.assertEqual(mass*Q(number, ways.total()), rho**k*(1-rho)**(size-k))

    def test_poisson_hit_inversion(self):
        for rate in (0.001, 0.125, 1):
            lo, hi = (-math.expm1(-rate*a/5) for a in (1, 4))
            for h, target in ((lo, -1), (hi, 1)):
                values = [-1+2*(k-lo)/(hi-lo) for k in (0, 1)]
                self.assertAlmostEqual((1-h)*values[0]+h*values[1], target, places=12)
                self.assertLess(rate*h*(1-h)*(values[1]-values[0])**2, 20)


class SnapshotLowerBounds(unittest.TestCase):
    def test_adaptive_parity_prefix_and_one_more_pixel(self):
        # Two independent groups. Each of their signs occurs at two sites.
        tau, tilt, j = Q(1, 8), Q(2, 3), 3

        @cache
        def mass(history, bias):
            return sum(weight*math.prod((1+tau*x[i]*s)/2 for i, s in history)
                       for x, weight in mixture(j, bias).items())

        def ratio(history):
            means = []
            for i in range(j):
                row = [s for a, s in history if a == i]
                means.append(tau*sum(row)/(1+(len(row)-1)*tau**2))
            return 1+tilt*math.prod(means)

        pending = [((), ())]
        leaves = Q()
        changed = 0
        while pending:
            pair = pending.pop()
            length = sum(map(len, pair))
            likelihood = math.prod(mass(row, tilt)/mass(row, 0) for row in pair)
            self.assertEqual(likelihood, math.prod(map(ratio, pair)))
            if length == 7 or (length >= 4 and pair[0][-1][1] == pair[1][-1][1] == 1):
                leaves += math.prod(mass(row, tilt) for row in pair)
                continue
            group = length if length < 2 else int(pair[length % 2][-1][1] > 0)
            if len(pair[group]) == 2*j:
                group ^= 1
            row = pair[group]
            index = len(row) % j
            chi = Q()
            for y in SIGNS:
                new = row+((index, y),)
                p0, pt = (mass(new, t)/mass(row, t) for t in (0, tilt))
                self.assertEqual(pt/p0, ratio(new)/ratio(row))
                chi += (pt-p0)**2/p0
                pending.append((new, pair[1]) if group == 0 else (pair[0], new))
            self.assertLessEqual(chi, 16*tilt**2*(2*tau)**(2*j))
            changed += bool(chi)
        self.assertEqual(leaves, 1)
        self.assertGreater(changed, 0)

    def test_random_layer_phases_on_adaptive_paths(self):
        # (49a) With mass 1/3 every path loses its linear term in
        # the difference of the two likelihoods, even with early stops.
        paths = [()]
        seen = Counter()
        while paths:
            path = paths.pop()
            if len(path) < 5 and not (len(path) == 3 and path[-1][1] < 0):
                free = [z for z in product(range(3), repeat=2) if z not in dict(path)]
                z = free[0 if not path or path[-1][1] > 0 else -1]
                paths.extend(path+((z, y),) for y in SIGNS)
                continue
            coeffs = []
            for axis in range(2):
                row = Counter()
                for phase in range(3):
                    for k in range(len(path)+1):
                        row[k] += sum(Q(math.prod(y*(2*(z[axis] == phase)-1) for z, y in sub),
                                        3*2**len(path)) for sub in combinations(path, k))
                coeffs.append(row)
                seen[axis] += row[0]
                self.assertEqual(row[1], -row[0]*sum(y for _, y in path)/3)
            seen[2] += abs(coeffs[0][2]-coeffs[1][2])
        self.assertEqual(seen[0], 1)
        self.assertEqual(seen[1], 1)
        self.assertGreater(seen[2], 0)

    def test_mass_correction_coupled_until_first_hit(self):
        # The changed set is sampled before the experiment. Querying
        # adaptively on the original mask detects the same first discrepancy.
        for ones in (2, 5, 7):
            bits = tuple(int((4*i) % 9 < ones) for i in range(9))
            size = sum(bits)
            excess = int(size > 4)
            pool = tuple(i for i, bit in enumerate(bits) if bit == excess)

            def trajectory(mask):
                query = [0]
                for _ in range(3):
                    allowed = [i for i in range(9) if i not in query]
                    query.append(allowed[-1 if mask[query[-1]] else 0])
                return tuple((i, mask[i]) for i in query)

            original = trajectory(bits)
            hits = total = 0
            for changed in combinations(pool, abs(size-4)):
                repaired = tuple(v ^ (i in changed) for i, v in enumerate(bits))
                self.assertEqual(sum(repaired), 4)
                exposed = any(i in changed for i, _ in original)
                self.assertEqual(trajectory(repaired) != original, exposed)
                hits += exposed
                total += 1
            self.assertLessEqual(Q(hits, total), Q(len(original)*abs(size-4), len(pool)))

    def test_parity_variation_with_one_and_two_copies(self):
        for nu in (Q(0), Q(1, 7), Q(49, 100)):
            for counts in ((1, 1), (1, 2), (2, 2, 1), (2, 0, 2), (1, 1, 2, 1)):
                plus, minus = (output_law(counts, t, nu) for t in SIGNS)
                self.assertEqual(plus.total(), 1)
                tv = sum(abs(plus[y]-minus[y]) for y in plus)/2
                self.assertEqual(tv, (1-2*nu)**len(counts) if min(counts) else 0)

    def test_likelihood_product_and_information(self):
        t, nu = Q(3, 5), Q(1, 5)
        tau = 1-2*nu
        for counts in ((0, 1, 1), (1, 1), (2, 1), (1, 2, 2)):
            base = output_law(counts, 0, nu)
            biased = output_law(counts, t, nu)
            chi2 = Q()
            for y, prob in base.items():
                means = [0 if not row else tau*sum(row)/(1+(len(row)-1)*tau**2) for row in y]
                self.assertEqual(biased[y]/prob, 1+t*math.prod(means))
                chi2 += (biased[y]-prob)**2/prob
            factors = [0 if not n else n*tau**2/(1+(n-1)*tau**2) for n in counts]
            self.assertEqual(chi2, t*t*math.prod(factors))

    def test_coverage_under_both_sampling_designs(self):
        size, j = 10, 3
        for m in range(1, size+1):
            for width in (1, 2):
                pairs = [set(range(i*width, i*width+width)) for i in range(j)]
                bad = sum(all(a.intersection(sample) for a in pairs)
                          for sample in combinations(range(size), m))
                self.assertLessEqual(Q(bad, math.comb(size, m)), (width*Q(m, size))**j)
        # Drawing with replacement; all pair probabilities agree.
        for n in range(1, 6):
            p = Q(1, 8)
            hit = sum((-1)**i*math.comb(j, i)*(1-i*p)**n for i in range(j+1))
            self.assertGreaterEqual(hit, 0)
            self.assertLessEqual(hit, (n*p)**j)

    def test_saturated_parity_coefficient_in_repeated_groups(self):
        # Two copies of the same four signs. At degree four only
        # monomials with all four different signs contribute to the bias.
        j = 4
        mat = [[Q(1, 7+abs(a-b)) for a in range(8)] for b in range(8)]
        exact = sum(math.prod(mat[i][l] for i, l in pairwise(path))
                    for path in product(range(8), repeat=j) if len({i % j for i in path}) == j)/8
        for degree in range(1, j+1):
            values = {x: chain(x*2, mat, degree) for x in signs(j)}
            for t in (Q(-1), Q(1, 3), Q(1)):
                change = sum((w-Q(1, 16))*values[x] for x, w in mixture(j, t).items())
                self.assertEqual(change, t*exact if degree == j else 0)

    def test_resummed_return_paths_on_axial_sites(self):
        # Positive axial component of (15), scalar local model. Check by
        # solving the entire linear system including all return paths.
        for j in (2, 3, 4, 5):
            kernel = [[Q(1, 24*abs(i-k)**2) if i != k else Q() for k in range(j)]
                      for i in range(j)]
            for local in (Q(1, 5), Q(3, 2)):
                weights = {}
                for x in signs(j):
                    on = [a for a in range(j) if x[a] == 1]
                    a = [[Q(i == k)/local-kernel[i][k] for k in on]+[Q(1)] for i in on]
                    for i in range(len(a)):
                        a[i] = [v/a[i][i] for v in a[i]]
                        for k in range(len(a)):
                            if i != k:
                                a[k] = [u-a[k][i]*v for u, v in zip(a[k], a[i], strict=True)]
                    weights[x] = sum(row[-1] for row in a)
                diff = sum(math.prod(x)*v for x, v in weights.items())*Q(2, 2**j)
                simple = sum(math.prod(kernel[i][k] for i, k in pairwise(p))
                             for p in permutations(range(j)))*local**j*Q(2, 2**j)
                self.assertGreater(diff, simple)
                self.assertGreater(simple, local**j * Q(1, 48)**(j-1))

    def test_two_posterior_completions(self):
        for revealed in ((0, 1), (1, 3, 4), (0, 1, 2, 3, 4)):
            f = {bits: 3*math.prod(bits[:3])-2*math.prod(bits[3:])+bits[0]*bits[3]
                 for bits in signs(6)}
            hist = Counter(f[x]-f[y] for x, y in product(f, repeat=2)
                           if all(x[i] == y[i] for i in revealed))
            weights = [(3, (0, 1, 2)), (-2, (3, 4, 5)), (1, (0, 3))]
            missing = sum(c*c for c, indexes in weights if not set(indexes) <= set(revealed))
            square = Q(sum(y*y*n for y, n in hist.items()), hist.total())
            mean = Q(sum(abs(y)*n for y, n in hist.items()), hist.total())
            self.assertEqual(square, 2*missing)
            self.assertGreaterEqual(mean**2 * 3**6, square)


def stripes(eta, coin):
    """The two words of (23), with zero-based column indices."""
    return ((coin, 1, eta*coin, 1), (-coin, 1, -eta*coin, 1))


class NearlyComplete(unittest.TestCase):
    def test_conditioned_thinning_and_hidden_pair_count(self):
        for size in (8, 12, 16):
            for k in range(1, size//4+1):
                loss = Q(2*k, size)
                tail = sum(math.comb(size, a)*loss**a*(1-loss)**(size-a) for a in range(k, size+1))
                self.assertGreaterEqual(tail, Q(1, 6))
        # Pair the missing positions *after* drawing a globally balanced mask.
        # Positions 0..2 are first sites, 3..5 are alternative sites.
        masks = [set(t) for t in combinations(range(6), 3)]
        for pairing in (((0, 4), (1, 3), (2, 5)), ((0, 1), (2, 3), (4, 5))):
            by_revelation = {}
            for on in masks:
                hidden = [(x, y) for x, y in pairing if x < 3 <= y and (x in on) != (y in on)]
                fixed = frozenset(on.difference(*hidden))
                by_revelation.setdefault((tuple(hidden), fixed), []).append(tuple(x in on for x, _ in hidden))
            for (hidden, _), values in by_revelation.items():
                self.assertCountEqual(values, product((False, True), repeat=len(hidden)))
        for k in range(2, 7):
            total = sum(sum((x < 3) != (y < 3) for x, y in zip(seq[::2], seq[1::2], strict=False))
                        for seq in permutations(range(6), k))
            self.assertEqual(Q(total, math.perm(6, k)), (k//2)*Q(3, 5))

    def test_single_unknown_error_on_a_mixed_pair(self):
        for nu in (Q(1, 2000), Q(1, 4)):
            for x in SIGNS:
                obs = Counter()
                for a, b in signs(2):
                    if a != b:
                        obs[x*a, -x*b] += nu*(1-nu)
                self.assertEqual(obs, {(-1, -1): nu*(1-nu), (1, 1): nu*(1-nu)})
                self.assertEqual(obs.total(), 2*nu*(1-nu))

    def test_inward_polynomial_derivatives(self):
        mat = [[int(i == j)-Q(1, 4) for j in range(4)] for i in range(4)]
        for j in (2, 3, 4):
            terms = monomials(mat, range(4), j)
            for field in signs(4):
                base = chain(field, mat, j)
                changes = [chain(field[:i]+(-x,)+field[i+1:], mat, j)-base for i, x in enumerate(field)]
                for direction in SIGNS:
                    subset = {i for i, val in enumerate(changes) if val*direction > 0}
                    derivative = sum(-2*len(subset.intersection(odd))*c*math.prod(field[i] for i in odd)
                                     for (_, odd), c in terms.items())
                    self.assertEqual(derivative, sum(changes[i] for i in subset))


class ContrastRisk(unittest.TestCase):
    """Finite checks for (5r)–(5v), including the two threshold ties."""

    def test_point_counts_and_posterior_product(self):
        # A spatial point reports its pair number, followed by its side.
        # Integrate out the bit *once* for all hits of the same pair.
        n, j, sites = 5, 3, 16
        for theta in (Q(1, 9), Q(2, 5)):
            pair = Q(2, sites)/(1+theta/4)
            hit = [pair]*j+[1-j*pair]
            second = []
            for a in range(n+1):
                val = Q()
                for obs in signs(a):
                    minus, plus = [math.prod((1+theta*x*y)/2 for y in obs) for x in SIGNS]
                    h = Q()
                    for y in obs:
                        h = (h+y*theta)/(1+y*theta*h)
                    self.assertEqual(h, Q(plus-minus, plus+minus))
                    val += (plus+minus)*h*h/2
                self.assertLessEqual(val, a*(theta/(1-theta))**2)
                second.append(val)
            expected_hits = info = Q()
            for indices in product(range(j+1), repeat=n):
                prob = math.prod(hit[i] for i in indices)
                counts = [indices.count(i) for i in range(j)]
                expected_hits += prob*math.prod(counts)
                info += prob*math.prod(second[a] for a in counts)
            self.assertEqual(expected_hits, math.perm(n, j)*pair**j)
            self.assertGreater(info, 0)
            self.assertLessEqual(info, expected_hits*(theta/(1-theta))**(2*j))

    def test_degree_of_the_mean_in_the_parity_parameter(self):
        # Three independent groups; with only one group, an accidental
        # linear dependence on the tilt would survive at every degree.
        j = 2
        vector = (1, 2, 3, 4, 5, -15)
        norm = sum(v*v for v in vector)
        proj = [[Q(x*y, norm) for x in vector] for y in vector]
        for order in range(1, 8):
            coeff = Counter()
            for bits in signs(6):
                value = chain(bits, proj, order)/64
                parity = [math.prod(bits[k:k+j]) for k in range(0, len(bits), j)]
                for r in range(len(parity)+1):
                    coeff[r] += value*sum(math.prod(a) for a in combinations(parity, r))
            self.assertTrue(all(not val for r, val in coeff.items() if r*j > order))
            if order in (2, 4, 6):
                self.assertNotEqual(coeff[order//j], 0)

    def test_small_contrast_and_tilt_in_a_resolvent(self):
        # Rank one gives the complete series by a geometric sum. Signs
        # have opposite copies at the unused sites to fix the total mass.
        vec = (1, 2, 3, -6, 0, 0, 0, 0)
        norm = sum(k*k for k in vec)
        for theta in (Q(1, 32), Q(1, 512)):
            for tilt in (Q(1), Q(1, 127)):
                total = cubic = Q()
                for x in signs(3):
                    y = x+(1,)+tuple(-b for b in x)+(-1,)
                    pair = Q(sum(a*b for a, b in zip(vec, y, strict=True))**2, norm*len(y))
                    ratio = Q(sum(a*a*b for a, b in zip(vec, y, strict=True)), norm)
                    dp = tilt*math.prod(x)/4
                    total -= dp*theta**2*pair/(1+theta*ratio)
                    cubic += dp*theta**3*pair*ratio
                self.assertNotEqual(cubic, 0)
                self.assertLessEqual(abs(total-cubic), 4*tilt*theta**4)
                self.assertGreater(abs(total), abs(cubic)/2)

    def test_maximum_occurs_at_a_transition_or_two(self):
        # Square the rates to keep the comparison rational.
        for x, w, theta in product((4, 125, 4096), (Q(1, 2), Q(1, 3), Q(1, 9)),
                                   (Q(1, 4), Q(1, 3), Q(1, 2), Q(4, 5))):
            bound = next(j for j in range(2, 16) if x*w**j <= 1)
            values = {j: theta**(2*j)*min(1, 1/(x*w**j)) for j in range(2, 21)}
            self.assertEqual(max(values.values()), max(values[2], values[bound],
                                                        values[max(2, bound-1)]))
            for j in range(2, bound-1):
                self.assertEqual(values[j+1]/values[j], theta**2/w)
                if theta**2 <= w:
                    self.assertEqual(values[2], max(values.values()))

    def test_point_exponent_plateau_and_its_neighbours(self):
        for k in range(1, 33):
            b = Q(k, 192)
            errors = {j: max(j*b, (1-Q(j, 6))/2) for j in range(2, 10)}
            risk = min(errors.values())
            winners = {j for j, z in errors.items() if z == risk}
            self.assertEqual(risk == Q(1, 4), 12 <= k <= 16)
            if 12 < k <= 16:
                self.assertEqual(winners, {3})
            if k == 12:
                self.assertEqual(winners, {3, 4})
            # The right endpoint is saturation of order three itself.
            if k == 16:
                self.assertEqual(3*b, (1-Q(3, 6))/2)
            self.assertEqual(min(max(j*b, Q(1, 2)) for j in errors), max(2*b, Q(1, 2)))

    def test_design_exponents_after_the_fourth_order(self):
        for k in range(1, 16):
            b = Q(k, 100)
            exponents = {j: j*b+max(Q(), (Q(5, 2)-Q(3*j, 5))/2) for j in range(2, 10)}
            exponents[2] = min(exponents[2], 2*b+Q(1, 4))
            dominant = {j for j in exponents if exponents[j] == min(exponents.values())}
            expected = {5} if k < 5 else {4} if k < 10 else {2}
            if k in (5, 10):
                expected = {4, 5} if k == 5 else {2, 4}
            self.assertEqual(dominant, expected)
        # At m=K^{3(J-2)}, the change of argument at theta=K^{-3/2}
        # covers every term of the stated geometric upper bound.
        for jmax, k in product(range(3, 13), (4, 16, 64)):
            m = k**(3*(jmax-2))
            for theta in (Q(1, k*k), Q(1, k*math.isqrt(k)), Q(1, k), Q(1, 2)):
                cap = max(theta**2/math.isqrt(m), theta**jmax)
                for j in range(3, jmax):
                    factor = math.isqrt(k) if j == 3 else k**(j-1)
                    self.assertLessEqual(theta**j*factor/math.isqrt(m), cap)

    def test_unobserved_bits_after_adaptive_selection(self):
        # The last unknown site is deliberately selected by previous
        # responses. Conditional resampling must only charge unseen bits.
        size = 6
        for budget in (2, 4, 5, 6):
            laws = {}
            for bits in signs(size):
                unseen = list(range(size))
                history = []
                for _ in range(budget):
                    i = unseen.pop(0 if not history or history[-1][1] > 0 else -1)
                    history.append((i, bits[i]))
                laws.setdefault(tuple(history), []).append(bits)
            for history, rows in laws.items():
                self.assertEqual(len(rows), 2**(size-budget))
                unseen = set(range(size))-dict(history).keys()

                def tail(x):
                    return Q(sum(x[i]*x[(i+1) % size]*x[(i+2) % size] for i in range(size)), size)

                mean = sum(map(tail, rows))/len(rows)
                var = sum((tail(r)-mean)**2 for r in rows)/len(rows)
                flip = sum(((tail(r)-tail(r[:i]+(-r[i],)+r[i+1:]))**2
                            for i in unseen for r in rows), Q())/(4*len(rows))
                self.assertLessEqual(var, flip)
                self.assertLessEqual(flip, Q(9*len(unseen), size**2))


class DesignedSnapshot(unittest.TestCase):
    def test_transverse_noise_with_repeated_positions(self):
        n, nu = 7, Q(1, 4)
        tau = 1-2*nu
        field = (1, -1, 1, 1, -1, -1, 1)
        for positions in ((1, 1, 3), (0, 2), (0, 1, 4), (3, 3)):
            active = {i for i, count in Counter(positions).items() if count % 2}
            sets = [{(i+x) % n for i in active} for x in range(n)]
            for support in sets:
                self.assertLessEqual(sum(bool(support & other) for other in sets), len(active)**2)
            truth = Q(sum(math.prod(field[i] for i in support) for support in sets), n)
            first, second = Q(), Q()
            for errors in signs(n):
                prob = math.prod(nu if r < 0 else 1-nu for r in errors)
                value = sum(math.prod(field[i]*errors[i] for i in support) for support in sets)
                val = value/(n*tau**len(active))
                first += prob*val
                second += prob*val**2
            self.assertEqual(first, truth)
            self.assertLessEqual(second-first**2, len(active)**2/(n*tau**(2*len(active))))

    def test_two_levels_all_transverse_copies(self):
        # Two rows of four daughters, each with its own independent coin.
        # Keep all transverse responses, including those in inactive columns.
        for visible in ((0, 1, 4, 8), (0, 2, 8, 9, 10, 12), (0, 2, 9, 10, 13, 15),
                        (0, 1, 2, 3, 4, 5, 6, 7), (0, 4, 8, 12), (1, 3, 5, 8, 10, 13)):
            marked = all({4*c, 4*c+2} <= set(visible) for c in (0, 2))
            laws = []
            for eta in SIGNS:
                law = Counter()
                for coin, *subcoins in signs(9):
                    rows = stripes(eta, coin)
                    obs = tuple(stripes(rows[y][x//4], subcoins[y*4+x//4])[z][x % 4]
                                for y, z in product(range(2), repeat=2) for x in visible)
                    law[obs] += 1
                laws.append(law)
            self.assertEqual(laws[0] == laws[1], not marked)

    def test_all_small_dyadic_mark_sets(self):
        for power in range(2, 4):
            for mask in range(1 << 12):
                leaves = [i for i in range(12) if (mask >> i) & 1]
                branches = {(i >> a, a) for i, j in pairwise(leaves) for a in [(i ^ j).bit_length()]}
                self.assertEqual(len(branches), max(0, len(leaves)-1))
                count = 0
                for scale in range(5):
                    first = {i >> (scale+power) for i in leaves if (i >> scale) % 4 == 0}
                    third = {i >> (scale+power) for i in leaves if (i >> scale) % 4 == 2}
                    hits = first & third
                    possible = {b >> (scale+power-a) for b, a in branches if scale < a <= scale+power}
                    self.assertLessEqual(hits, possible)
                    count += len(hits)
                self.assertLessEqual(count, power*len(branches))

    def test_recursive_energies_and_cutoffs(self):
        for u, v in ((Q(2), Q(3, 2)), (Q(9, 2), Q(9, 5))):
            for _ in range(4):
                next_u = (u+2*u*v/(u+v))/2
                next_v = 4*u*v/(u+3*v)
                self.assertEqual(next_u-next_v, u*(u-v)**2/(2*(u+v)*(u+3*v)))
                self.assertGreater(next_u, next_v)
                for coin, eta in signs(2):
                    words = stripes(eta, coin)
                    self.assertEqual(sum(row.count(1) for row in words), 6)
                    f = next_u if eta == 1 else next_v
                    field, flux, flux_mean = Q(), Q(), Q()
                    for word in words:
                        coeff = [u if s == 1 else v for s in word]
                        g = 4/sum(1/a for a in coeff)
                        self.assertEqual(sum(g/a-1 for a in coeff), 0)
                        flux_mean += g/(2*f)
                        field += sum(a*(g/a)**2 for a in coeff)/8
                        flux += sum((g/f)**2/a for a in coeff)/8
                    self.assertEqual((field, flux, flux_mean), (f, 1/f, 1))
                u, v = next_u, next_v
        for t in (4, 8, 16):
            side = 4*t*t
            fraction = 1-Q((side-2*t)*(side-4*t), side**2)
            self.assertLessEqual(fraction, Q(3, 2*t))

    def test_group_shifts_and_coverage(self):
        for m in (4, 5):
            shifted = Counter(((x+z) % m, (y+z) % m) for x, y, z in product(range(m), repeat=3))
            self.assertEqual(set(shifted.values()), {m})
            self.assertEqual(len(shifted), m*m)
        # Conditioning on the list, one common translation per group.
        m = 37
        required = {0, 1, 7, 8}
        lists = ((0, 1), (2, 3))
        covered = 0
        for shifts in product(range(m), repeat=len(lists)):
            hits = [{(x+s) % m for x in group} & required
                    for group, s in zip(lists, shifts, strict=True)]
            if set.union(*hits) == required:
                self.assertTrue(all(hits))
                covered += 1
        self.assertEqual(covered, 2)
        self.assertLessEqual(Q(covered, m**2), Q(len(required)*2, m)**2)


class KnownWindows(unittest.TestCase):
    def test_counted_window_law_survives_independent_column_shifts(self):
        n, side, r = 24, 12, 2
        def histogram(order, offsets):
            a = [[x % 2 for x in range(n)] for _ in range(n)]
            for i, pattern in enumerate(order):
                for j, bit in enumerate(pattern):
                    x = side*(i % 2)+4+j % 4
                    y = side*(i//2)+4+j//4+offsets[i % 2]
                    a[y][x] = bit
            self.assertEqual(sum(map(sum, a)), n*n//2)
            return Counter(tuple(a[(y+j) % n][(x+i) % n] for i, j in product(range(r), repeat=2))
                           for x, y in product(range(n), repeat=2))

        tiles = [tuple(int((x+y+k) % 4 < 2) for x, y in product(range(4), repeat=2)) for k in range(4)]
        base = histogram(tiles, (0, 0))
        for order in permutations(tiles):
            for offsets in product(range(2), repeat=2):
                self.assertEqual(histogram(order, offsets), base)

    def test_local_decoding_hypergeometric_bound(self):
        for size in (5, 9):
            for t in range(1, size+1):
                for diff in range(size+1):
                    for nu, affinity in ((Q(), Q()), (Q(1, 5), Q(4, 5))):
                        loss = Q()
                        for k in range(min(t, diff)+1):
                            prob = Q(math.comb(diff, k)*math.comb(size-diff, t-k), math.comb(size, t))
                            tie_or_win = sum(math.comb(k, a)*nu**a*(1-nu)**(k-a) for a in range((k+1)//2, k+1))
                            self.assertLessEqual(tie_or_win, affinity**k)
                            loss += prob*tie_or_win
                        self.assertLessEqual(loss, (1-(1-affinity)*diff/size)**t)

    def test_split_projection_random_long_steps(self):
        # Cyclic scalar model of (28), exact sum over the long translations.
        n = 6
        field = (1, -1, -1, 1, 1, -1)
        matrix = [[int(x == y)-Q(1, n) for y in range(n)] for x in range(n)]
        blocks = (range(2), range(2, 6))
        for j in (2, 3, 4):
            total = Q()
            for pattern in product((None, 2, 3, 4), repeat=j-1):
                mass = Q(1, 3)**sum(z is not None for z in pattern)
                values = list(field)
                for step in pattern:
                    if step is None:
                        values = [field[x]*sum(matrix[x][y % n]*values[y % n] for y in range(x-1, x+2))
                                  for x in range(n)]
                    else:
                        values = [-Q(3, n)*field[x]*values[(x-step) % n] for x in range(n)]
                total += mass*sum(Q(len(b), n)*sum(values[x] for x in b)/len(b) for b in blocks)
            self.assertEqual(total, chain(field, matrix, j))

    def test_common_part_simultaneously_for_all_sign_vectors(self):
        # Each place uses an independent sample, but the phase is shared.
        r = 4
        def law(eta, points, shift):
            out = Counter()
            for scale in range(r):
                period = 2 << scale
                for phase in range(period):
                    answer = tuple(((y+shift if eta == 1 else x)+phase) % period < period//2 for x, y in points)
                    out[answer] += Q(1, r*period)
            return out
        places = (((1, 1), (1, 2)), ((0, 3), (1, 3)), ((2, 1), (2, 1)))
        laws = {sig: Counter() for sig in signs(len(places))}
        common = Counter()
        for shift in range(4):
            parts = [{s: law(s, place, shift) for s in SIGNS} for place in places]
            for y in product(*[set(part[-1]) | set(part[1]) for part in parts]):
                common[y] += Q(1, 4)*math.prod(min(row[-1][a], row[1][a]) for row, a in zip(parts, y, strict=True))
                for sig, dest in laws.items():
                    dest[y] += Q(1, 4)*math.prod(row[s][a] for row, a, s in zip(parts, y, sig, strict=True))
        self.assertGreater(common.total(), 0)
        for dest in laws.values():
            self.assertEqual(dest.total(), 1)
            self.assertLessEqual(common, dest)


class SensorCalibration(unittest.TestCase):
    def test_known_mean_and_independent_rereads(self):
        nu = Q(2, 9)
        tau = 1-2*nu
        for x in SIGNS:
            self.assertEqual(sum(a*b*p for (a, b), p in channel(x, 2, nu)), tau*tau)
        for n in (4, 6, 100):
            gamma = Q(2, n)
            self.assertEqual(gamma**2*n**3, 4*n)
            self.assertEqual(gamma**2*(n-1)/(Q(1, n)+Q(1, n*n)), 4*Q(n-1, n+1))

    def test_reduced_polynomial_at_wrong_calibration(self):
        mat = [[int(i == j)-Q(1, 3) for j in range(3)] for i in range(3)]
        field, nu = (-1, 1, -1), Q(1, 6)
        tau = 1-2*nu
        for j in (2, 3, 5):
            terms = monomials(mat, range(3), j)
            for t in (1, 1/tau, 2, Q(7, 3)):
                expected = Q()
                for errors in signs(3):
                    prob = math.prod(nu if a < 0 else 1-nu for a in errors)
                    obs = [t*a*x for a, x in zip(errors, field, strict=True)]
                    expected += prob*reduced(terms, (1, 1, 1), obs)
                self.assertEqual(expected, reduced(terms, (1, 1, 1), [tau*t*x for x in field]))
                if t == 1/tau:
                    self.assertEqual(expected, chain(field, mat, j))

    def test_mass_conditioned_protocol_with_adaptive_reads(self):
        # Four latent pixels, two positive, with a possible fifth noisy answer.
        truth = (1, -1, 1, -1)
        nu, delta = Q(1, 6), Q(1, 9)
        nu1 = nu+(1-2*nu)*delta
        p_bal = sum(math.comb(2, j)**2*delta**(2*j)*(1-delta)**(4-2*j) for j in range(3))
        raw, conditioned, first = Counter(), Counter(), Counter()
        for errors in signs(4):
            x = tuple(a*b for a, b in zip(truth, errors, strict=True))
            weight = math.prod(delta if a < 0 else 1-delta for a in errors)
            for obs in signs(4):
                prob = weight*math.prod(nu if a != b else 1-nu for a, b in zip(x, obs, strict=True))
                first[obs] += prob
                i = (int(obs[0] > 0)*2+int(obs[3] > 0)) % 4
                for repeat in SIGNS:
                    val = prob*(nu if repeat != x[i] else 1-nu)
                    raw[obs, repeat] += val
                    if not sum(x):
                        conditioned[obs, repeat] += val/p_bal
        self.assertEqual(conditioned.total(), 1)
        self.assertEqual(raw.total(), 1)
        for (obs, repeat), prob in raw.items():
            self.assertEqual(first[obs], math.prod(nu1 if a != b else 1-nu1 for a, b in zip(truth, obs, strict=True)))
            i = int(obs[0] > 0)*2+int(obs[3] > 0)
            posterior = []
            for j, x in enumerate(truth):
                readings = [obs[j]]+([repeat] if i == j else [])
                weights = [(1-delta if x == y else delta)*math.prod(nu if b != y else 1-nu for b in readings)
                           for y in SIGNS]
                posterior.append([w/sum(weights) for w in weights])
            after = sum(math.prod(p[int(y > 0)] for p, y in zip(posterior, latent, strict=True))
                        for latent in signs(4) if not sum(latent))
            self.assertEqual(conditioned[obs, repeat]/prob, after/p_bal)

    def test_adaptive_permutation_before_and_after_balance(self):
        # Assign four exchangeable offsets in spatial order or in order of
        # discovery. Restore the permutation before imposing the mass event.
        base = (Q(1, 4), Q(1, 2), Q(3, 4), Q(1, 2))
        offsets = (Q(-3, 20), Q(-1, 20), Q(1, 20), Q(3, 20))
        def enumerate_law(ordered):
            law = Counter()
            for u in permutations(offsets):
                for x in product(range(2), repeat=4):
                    for answers in product(range(2), repeat=2):
                        picked = (2, 0 if answers[0] else 3)
                        order = picked+tuple(i for i in range(4) if i not in picked)
                        w = u if ordered else tuple(u[i] for i in order)
                        prob = Q(1, math.factorial(4))
                        for i, noise in zip(order, w, strict=True):
                            mean = base[i]+noise
                            prob *= mean if x[i] else 1-mean
                        prob *= math.prod(Q(1 if x[i] != a else 4, 5) for i, a in zip(picked, answers, strict=True))
                        law[w, answers, sum(x) == 2] += prob
            return law
        spatial = enumerate_law(False)
        self.assertEqual(spatial, enumerate_law(True))
        self.assertEqual(spatial.total(), 1)
        self.assertEqual({sum(spatial[w, a, b] for a in product(range(2), repeat=2) for b in (True, False))
                          for w in permutations(offsets)}, {Q(1, 24)})

    def test_zero_sum_shift_matches_all_first_readings(self):
        gamma, t, tau = Q(1, 5), Q(1, 32), Q(3, 4)
        for size in (3, 5, 7):
            for m in range(1, size):
                k = size-m
                v = [-t*gamma/(1-t)]*m+[m*t*gamma/(k*(1-t))]*k
                self.assertEqual(sum(v), 0)
                self.assertEqual(sum(a*a for a in v), (t*gamma/(1-t))**2*Q(m*size, k))
                for i in range(m):
                    for z in (Q(-3, 5), Q(1, 3)):
                        alt = (1-t)*(z+v[i])+t*gamma
                        self.assertEqual((1+tau*alt)/2, (1+tau*(1-t)*z)/2)


class PixelEnergy(unittest.TestCase):
    def test_two_halves_shared_pixel_and_quadratic_variance(self):
        # In (21i), two groups give b^2 pairs but the same detector
        # error must be used every time a pixel occurs.
        tau = Q(1, 3)
        truth = (1, -1, 1, 1)
        for left, right in (((0, 1), (2, 3)), ((0, 0, 1), (0, 2, 1)), ((2, 2), (2, 2))):
            b = len(left)
            pairs = Counter(tuple(sorted(p)) for p in product(left, right))
            target = Q(sum(truth[i]*truth[j] for i, j in product(left, right)), b*b)
            linear = Counter()
            quadratic = Q()
            for (i, j), count in pairs.items():
                if i != j:
                    linear[i] += count*truth[j]
                    linear[j] += count*truth[i]
                    quadratic += count**2
            var = tau**-2-1
            predicted = (var*sum(a*a for a in linear.values())+var**2*quadratic)/b**4
            first = second = Q()
            for noise in signs(4):
                p = math.prod((1+tau*x)/2 for x in noise)
                z = [x*e/tau for x, e in zip(truth, noise, strict=True)]
                value = sum(Q(1) if i == j else z[i]*z[j] for i, j in product(left, right))/b**2
                first += p*value
                second += p*value**2
            self.assertEqual(first, target)
            self.assertEqual(second-target**2, predicted)
            if set(left).isdisjoint(right):
                self.assertEqual(quadratic, b*b)

    def test_corrected_section_gram_and_random_gates(self):
        # Hilbert-space version of (21d). Even a nonpositive corrected
        # Gram matrix must give the right integral for this snapshot.
        tau, field = Q(1, 2), (1, -1, 1, 1)
        kernel = ((Q(5, 8), Q(3, 8)), (Q(3, 8), Q(5, 8)))
        target = total = Q()
        negative = 0
        for noise in signs(4):
            z = [x*e/tau for x, e in zip(field, noise, strict=True)]
            gram = {}
            for i, j in product(range(2), repeat=2):
                gram[i, j] = (-1)**(i+j)*sum(
                    kernel[a][b]*(
                        1 if (i, a) == (j, b) else z[2*i+a]*z[2*j+b])
                    for a, b in product(range(2), repeat=2))/2
            mean = sum(gram.values())/4
            negative += any(gram[i, i] < 0 for i in range(2))
            prev = telescoped = Q()
            for n in (1, 2, 4):
                counts = [(i, n-i) for i in range(n+1)]
                law = [Q(math.comb(n, i), 2**n) for i in range(n+1)]

                def dot(c, d, n=n, gram=gram):
                    return sum(c[i]*d[j]*gram[i, j] for i, j in gram)/n**2

                gate = sum(w for c, w in zip(counts, law, strict=True) if n == 4 or dot(c, c) >= Q(1, n))
                product_mean = sum(law[i]*law[j]*dot(c, d)
                                   for i, c in enumerate(counts) for j, d in enumerate(counts))
                self.assertEqual(product_mean, mean)
                telescoped += product_mean*(gate-prev)
                prev = gate
            self.assertEqual(telescoped, mean)
            total += math.prod((1+tau*x)/2 for x in noise)*telescoped
        for a, b in product(range(2), repeat=2):
            target += (field[a]-field[2+a])*(field[b]-field[2+b])*kernel[a][b]/8
        self.assertEqual(total, target)
        self.assertGreater(negative, 0)

    def test_decoupling_off_diagonal_and_budget_rounding(self):
        z = (2, -1, 3, 4, -5)
        mat = {(i, j): Q(2*i-j, 7+i+j) for i, j in permutations(range(5), 2)}
        target = sum(a*z[i]*z[j] for (i, j), a in mat.items())
        rows = [sum(a*z[i]*z[j] for (i, j), a in mat.items() if mask[i] < mask[j])
                for mask in signs(5)]
        self.assertEqual(sum(rows)/len(rows), target/4)
        for d in (2, 4):
            tau = Q(1, 2**(2*d))
            costs = [2*(r**d) for r in (1, 2, 4, 8, 16)]
            weights = [tau**-2*Q(r)**(-d//2) for r in (1, 2, 4, 8, 16)]
            budget = 8*sum(weights)**2
            counts = [int(budget*w/(c*sum(weights))) for w, c in zip(weights, costs, strict=True)]
            self.assertGreaterEqual(min(counts), 2)
            self.assertLessEqual(sum(c*n for c, n in zip(costs, counts, strict=True)), budget)
            self.assertLessEqual(sum(w*w/c/n for w, c, n in zip(weights, costs, counts, strict=True)),
                                 2*sum(weights)**2/budget)

    def test_threshold_telescope_and_common_snapshot(self):
        # Four circular differences. A draw from either end, with its
        # respective sign, has mean (b[x]-b[x+1])/2.
        levels = (1, 2, 4, 8)
        cutoff = Q(5, 4)

        def gate(mu, n):
            if n == levels[-1]:
                return Q(1)
            return sum((math.comb(n, i)*((1+mu)/2)**i*((1-mu)/2)**(n-i)
                        for i in range(n+1) if (2*i-n)**2 >= cutoff*n), Q())

        for mu in (Q(-1), Q(-2, 3), Q(0), Q(1, 17), Q(1)):
            total = prev = Q()
            for n in levels:
                accepted = gate(mu, n)
                second = mu**2+(1-mu**2)/n
                term = mu**2*(accepted-prev)
                self.assertGreaterEqual(second**2*(accepted+prev-2*accepted*prev), term**2)
                total += term
                prev = accepted
            self.assertEqual(total, mu**2)
        tau = Q(2, 5)

        def energy(b):
            return sum(Q((x-y)**2, 16) for x, y in pairwise(b+b[:1]))

        for truth in signs(4):
            expected = Q()
            for flips in signs(4):
                p = math.prod((1+tau*x)/2 for x in flips)
                b = tuple(x*y for x, y in zip(truth, flips, strict=True))
                expected += p*(energy(b)-(1-tau**2)/2)/tau**2
            self.assertEqual(expected, energy(truth))

    def test_heat_multiplier_and_level_budgets(self):
        for x, y in ((0, 1), (2, -3), (7, 0)):
            # Integral in u=exp(-2t) is x^2 ∫_0^1 u^(x²+y²-1) du.
            pieces = (Q(0), Q(1, 8), Q(7, 8), Q(1))
            power = x*x+y*y
            multiplier = sum(Q(x*x, power)*(b**power-a**power) for a, b in pairwise(pieces))
            self.assertEqual(multiplier, Q(x*x, x*x+y*y))
        for k in (3, 8, 65, 1000, 2**40+1):
            r = (k-1).bit_length()
            for m in (8*k*(r+1), 100*k*(r+1)**2):
                counts = [m//(4*(r+1)*2**i) for i in range(r+1)]
                self.assertGreaterEqual(min(counts), 1)
                self.assertLessEqual(sum(4*n*2**i for i, n in enumerate(counts)), m)

    def test_multistage_energy_gates(self):
        # Conditional on the source, enumerate the actual stopping tree.
        def gate(mu, n, stages):
            accepted = Q()
            mean_cost = Q()

            def visit(i, mass):
                nonlocal accepted, mean_cost
                if i == len(stages):
                    accepted += mass
                    return
                size = stages[i]
                mean_cost += size*mass
                for j in range(size+1):
                    if n*(2*j-size)**2 >= size**2:
                        prob = math.comb(size, j)*((1+mu)/2)**j*((1-mu)/2)**(size-j)
                        visit(i+1, mass*prob)

            visit(0, Q(1))
            return accepted, mean_cost

        for stages in ((1,), (1, 2), (1, 2, 4)):
            for mu in (Q(), Q(-1), Q(1, 4), Q(2, 3)):
                prev = total = Q()
                for n in (1, 2, 4, 8):
                    if n == 8:
                        prob = Q(1)
                    else:
                        sizes = tuple(n*s for s in stages)
                        prob, cost = gate(mu, n, sizes)
                        probs = [gate(mu, n, (s,))[0] for s in sizes]
                        self.assertEqual(prob, math.prod(probs))
                        self.assertEqual(cost, sum(s*math.prod(probs[:i]) for i, s in enumerate(sizes)))
                    total += mu**2*(prob-prev)
                    second = (mu**2+(1-mu**2)/n)**2*(prob+prev-2*prob*prev)
                    self.assertGreaterEqual(second, (mu**2*(prob-prev))**2)
                    prev = prob
                self.assertEqual(total, mu**2)

    def test_stopped_symmetric_likelihood_and_crossing(self):
        # The half-sum M and (half-difference)*sqrt(n) are rational
        # even when 1/sqrt(n) is irrational. Stop before a whole batch.
        k = 256
        for n in (2, 4, 8, 16):
            p = Q(n, 4*k)
            norm = fourth = drift = var_m = var_d = energy_m = energy_d = Q()
            hit = False

            def visit(bits, i, mass, m, d, en_m, en_d, fourth_drift, n=n, p=p):
                nonlocal norm, fourth, drift, var_m, var_d, energy_m, energy_d, hit
                batches = (2, 1+int(sum(bits[:2]) > 0)*3, 3)
                cross = i < 3 and len(bits)+batches[i] > n*(i+1)
                if cross or i == 3:
                    direct = sum(Q(math.prod(combo), n**(len(combo)//2))
                                 for t in range(0, len(bits)+1, 2) for combo in combinations(bits, t))
                    self.assertEqual(m, direct)
                    norm += mass*(1+p*(m-1))
                    fourth += mass*sum(bits)**4
                    drift += mass*fourth_drift
                    var_m += mass*(m-1)**2
                    var_d += mass*(d-sum(bits))**2
                    energy_m += mass*en_m
                    energy_d += mass*en_d
                    hit |= cross
                    return
                for batch in signs(batches[i]):
                    a, b, z, e, f, g = m, d, sum(bits), en_m, en_d, fourth_drift
                    for x in batch:
                        e, f, g = e+(b/n)**2, f+(a-1)**2, g+6*z*z+1
                        a, b, z = a+x*b/n, b+x*a, z+x
                    visit(bits+batch, i+1, mass/2**len(batch), a, b, e, f, g)

            visit((), 0, Q(1), Q(1), Q(), Q(), Q(), Q())
            self.assertEqual((norm, fourth, var_m, var_d), (1, drift, energy_m, energy_d))
            self.assertEqual(hit, n == 2)
        for b, t in product((Q(1), Q(7, 3), Q(12)), range(65)):
            self.assertLessEqual(sum(Q(min(t, b*n)**2, n) for n in (2, 4, 8, 16)), 4*b*t)

    def test_energy_mixture_with_interleaved_sources(self):
        k, delta = 256, Q(1, 3)
        scales = (2, 4, 8, 16)

        @cache
        def density(bits, change):
            def ratio(n):
                a, b = Q(1), Q()
                for x in bits:
                    a, b = a+x*b/n, b+x*a
                return 1+(1+change)*Q(n, 4*k)*(a-1)

            return sum(map(ratio, scales))/len(scales)

        def transcript(a, b):
            # A first batch from both sources, then a batch of two
            # selected jointly, then an optional return to source 0.
            out = [(0, a[0]), (1, b[0])]
            src = int(a[0] == b[0])
            out.extend((src, x) for x in (a, b)[src][1:3])
            if out[-1][1] > 0:
                out.append((0, a[1 if src else 3]))
            return tuple(out)

        laws = []
        for change in (Q(), delta):
            paths = Counter()
            for a, b in product(signs(4), signs(3)):
                paths[transcript(a, b)] += density(a, change)*density(b, change)/128
            self.assertEqual(paths.total(), 1)
            for path, mass in paths.items():
                local = [tuple(x for j, x in path if j == i) for i in range(2)]
                ratios = [density(bits, change) for bits in local]
                self.assertEqual(mass, math.prod(ratios)/2**len(path))
                for bits, q in zip(local, ratios, strict=True):
                    self.assertEqual(q-1, (1+change)*(density(bits, Q())-1))
            laws.append(paths)
        self.assertNotEqual(*laws)
        for i, size in enumerate((4, 3)):
            fixed = Q()
            for a, b in product(signs(4), signs(3)):
                path = transcript(a, b)
                local = tuple(x for j, x in path if j == i)
                other = (b, a)[i]
                q, qp = density(local, Q()), density(local, delta)
                fixed += density(other, Q())*q*(qp/q-1)/2**(size+len(other))
            self.assertEqual(fixed, 0)


def rectangle(x, y, scale, a, eta):
    return (x >> (scale+a*(eta == 1)), y >> (scale+a*(eta == -1)))


class SequentialMeasurements(unittest.TestCase):
    def test_fixed_positions_pair_scores_with_repeated_signs(self):
        # The input to (44c) has independent cells, but the replies
        # within a cell are dependent after integrating out its sign.
        tau = Q(1, 4)
        cells = []
        for g, count in ((Q(2, 3), 2), (Q(-1, 4), 3), (Q(1, 10), 1)):
            law = []
            for replies in signs(count):
                p = {x: (1+x*g)/2*math.prod((1+tau*x*b)/2 for b in replies) for x in SIGNS}
                mass = sum(p.values())
                law.append((mass, (p[1]-p[-1])/mass-g))
            self.assertEqual(sum(p*u for p, u in law), 0)
            self.assertLessEqual(sum(p*u*u for p, u in law), 4*count*tau**2)
            cells.append(law)
        weights = {(0, 1): Q(1, 8), (1, 2): Q(-1, 8), (0, 2): Q(1, 8)}
        second = Q()
        for path in product(*cells):
            prob = math.prod(row[0] for row in path)
            value = sum(a*path[i][1]*path[j][1] for (i, j), a in weights.items())
            second += prob*value**2
        variances = [sum(p*u*u for p, u in law) for law in cells]
        self.assertEqual(second, sum(a*a*variances[i]*variances[j] for (i, j), a in weights.items()))

    def test_directed_covariance_and_charges(self):
        # Several scales, shared rows and columns, repeated visits, and
        # positions from different top-level squares. Directions may depend
        # on the whole transcript, including the last request.
        k = 4
        for a in (1, 2):
            points = [(0, 0), (0, 1), (1, 0), (1, 0), (1, 1), (2**a, 1),
                      (0, 0), (2**(2*a), 0), (0, 2**(3*a)), (0, 2**(4*a)), (1, 1)]
            for size in range(2, len(points)+1):
                visits = points[:size]
                costs = [Q(i % 4, 3)**2+Q(1, 2**24) for i in range(size)]
                delta = Counter()
                left = right = mixed = Q()
                targets = [set() for _ in visits]
                for s in range(k):
                    boxes = {}
                    for i, (x, y) in enumerate(visits):
                        boxes.setdefault((x >> (s*a), y >> (s*a)), []).append(i)
                    for u, v in combinations(sorted(boxes, key=lambda z: len(boxes[z])), 2):
                        if (u[0] >> a, u[1] >> a) != (v[0] >> a, v[1] >> a):
                            continue
                        d = int(u[1] == v[1])-int(u[0] == v[0])
                        if not d:
                            continue
                        source, target = boxes[u], boxes[v]
                        lcost, rcost = (sum(costs[i] for i in box) for box in (source, target))
                        left += lcost
                        right += rcost
                        mixed += lcost*rcost
                        for i in source:
                            self.assertTrue(targets[i].isdisjoint(target))
                            targets[i].update(target)
                            for j in target:
                                delta[i, j] += d
                for i, j in product(range(size), repeat=2):
                    exact = sum(eta for s in range(k) for eta in SIGNS
                                if rectangle(*visits[i], s*a, a, eta) == rectangle(*visits[j], s*a, a, eta))
                    self.assertEqual(delta[i, j]+delta[j, i], exact)
                degree = 2*(2**a-1)
                self.assertLessEqual(left, degree*(size.bit_length()-1)*sum(costs))
                self.assertLessEqual(right, degree*k*sum(costs))
                self.assertLessEqual(2*mixed, sum(costs)**2)

    def test_second_covariance_derivative_with_leaf_orientation(self):
        # Test (42e) before summing over leaves. Use f=∏(1+X_i)^2,
        # X_i=G_i+G_3, and evaluate polynomial expectations by Wick's rule.
        # In (42d) F contains an identity block; use only this block for L.
        z = range(3)

        def cov(i, j):
            if i < 3 and j < 3:
                return 1+int(i == j)
            return int(i % 3 == j % 3)

        @cache
        def moment(xs):
            if not xs:
                return 1
            i, rest = xs[0], xs[1:]
            return (int(i < 3)*moment(rest)
                    + sum(cov(i, j)*moment(rest[:k]+rest[k+1:]) for k, j in enumerate(rest)))

        def integral(drop, normals=()):
            terms = [0, 0, 1, 1, 2, 2]
            for i in drop:
                terms.remove(i)
            return moment(tuple(terms)+tuple(3+i for i in normals))

        derivatives = set()
        for order in permutations(z):
            edges = [(i, j, -1 if {i, j} == {0, 2} else 1) for i, j in combinations(order, 2)]
            score2 = norm = correction = second = 0
            for (i, a, d), (j, b, e) in product(edges, repeat=2):
                # U_i=2/(1+X_i), V_i=−2/(1+X_i)^2.
                score2 += 4*d*e*integral((i, j), (a, b))
                norm += 4*d*e*(a == b)*integral((i, j))
                if i == j:
                    correction -= 2*d*e*(4-2*(a == b))*integral((i, i, a, b))
                drops = (i, a, j, b)
                second += d*e*2**len(set(drops))*integral(drops)
            self.assertEqual(score2, second+norm-correction)
            self.assertNotEqual(correction, 0)
            derivatives.add(second)
        self.assertEqual(len(derivatives), 1)

        # Use both terms of the score in (42e), including a fractional
        # transfer for one edge and an untransferred edge in each direction.
        # Compare with an independent fourth derivative above.
        for order in permutations(z):
            pairs = list(combinations(order, 2))
            for fractions in ((Q(0),)*3, (Q(1), Q(1, 3), Q(0)), (Q(2, 3), Q(1, 5), Q(1, 2))):
                projected, residual = Counter(), Counter()
                for (i, a), ratio in zip(pairs, fractions, strict=True):
                    d = -1 if {i, a} == {0, 2} else 1
                    projected[i, a] = ratio*d
                    residual[i, a] = (1-ratio)*d
                score2 = norm = correction = Q()
                for (i, a), (j, b) in product(pairs, repeat=2):
                    p, q = projected[i, a], projected[j, b]
                    r, s = residual[i, a], residual[j, b]
                    score2 += 4*p*q*integral((i, j), (a, b))
                    score2 += 16*p*s*integral((i, j, b), (a,))
                    score2 += 16*r*s*integral((i, a, j, b))
                    norm += 4*p*q*(a == b)*integral((i, j))
                for i in z:
                    for a, b in product(set(z)-{i}, repeat=2):
                        # (Δ−B) applied to U in row i.
                        f = projected[i, a]+residual[i, a]+residual[a, i]
                        g = projected[i, b]+residual[i, b]+residual[b, i]
                        correction -= 8*f*g*integral((i, i, a, b))
                correction += 4*sum(integral((i, i, a, a)) for i, a in pairs)
                self.assertEqual(score2, next(iter(derivatives))+norm-correction)

    def test_square_chains_sliding_transfer_and_residual(self):
        # In a tree of depth 48 one branch can continue after a long
        # sequence of splits or stop in the middle of a moving average.
        k = 48
        ell = math.ceil(1+math.log(k))
        points = [(0, 0), (1, 1), (1 << k, 4)]
        points += [(1 << i, 0) if i % 2 else (0, 1 << i) for i in range(k)]
        points += [(1 << 22, 1 << i) for i in range(21)]
        strength = [Q((3*i) % 13-6, 5) for i in range(len(points))]
        linear = [Q((5*i) % 7-3, 7)*v for i, v in enumerate(strength)]
        partial = complete = 0
        for budget in (1, 9, 128):
            costs = [Q(budget), Q(1, 2), Q(2)]+[Q(1, 4+(i % 4)) for i in range(len(points)-3)]
            cap = 2**(math.ceil(math.log2(sum(costs)))+4)
            weight, places, rows, tails, running = {}, {}, {}, {}, {}
            charges, moved, total = Counter(), Counter(), Q()
            for h in reversed(range(k+1)):
                for i, (x, y) in enumerate(points):
                    places.setdefault((h, x >> h, y >> h), set()).add(i)
                for t in (key for key in places if key[0] == h):
                    _, x, y = t
                    mass = sum(costs[i] for i in places[t])
                    r = 0
                    while 2**(r+1)*mass <= cap:
                        r += 1
                    weight[t] = r
                    if h == k:
                        running[t], tails[t] = 0, []
                        continue
                    parent = (h+1, x >> 1, y >> 1)
                    rows[t] = {i: int(py >> h == y)-int(px >> h == x)
                               for i in places[parent]-places[t] for px, py in [points[i]]}
                    width = min(ell, math.ceil(2**(r/4)))
                    chain = (tails[parent]+[t])[-width:] if weight[parent] == r else []
                    tails[t] = chain
                    if chain:
                        partial += len(chain) < width
                        complete += len(chain) == width
                    filtered = {i: Q(v, width) for s in chain for i, v in rows[s].items() if v}
                    self.assertEqual(len(filtered), sum(bool(v) for s in chain for v in rows[s].values()))
                    for i, v in filtered.items():
                        charges[i, r] += abs(v)
                        for j in places[t]:
                            moved[i, j] += v
                    increment = (sum(v*strength[i] for i, v in rows[t].items())
                                 - sum(v*strength[i] for i, v in filtered.items()))
                    running[t] = running[parent]+increment
                    total += sum(linear[i] for i in places[t])*increment*(running[t]+running[parent])
            self.assertLessEqual(max(charges.values()), 1)
            exact = 0
            for j, (x, y) in enumerate(points):
                rem = 0
                for i, (u, v) in enumerate(points):
                    dx, dy = (u ^ x).bit_length(), (v ^ y).bit_length()
                    delta = (int(dx > dy)-int(dx < dy)) if max(dx, dy) <= k else 0
                    self.assertFalse(moved[i, j] and moved[j, i])
                    if moved[i, j]:
                        self.assertTrue(0 < delta*moved[i, j] <= 1)
                    rem += (delta-moved[i, j])*strength[i]
                self.assertEqual(running[0, x, y], rem)
                exact += linear[j]*rem**2
            self.assertEqual(total, exact)
        self.assertGreater(min(partial, complete), 0)

    def test_repeated_weak_replies_and_log_derivatives(self):
        # Integrate the single hidden sign out independently of the
        # posterior recursion, even when the next precision is adaptive.
        for g in (Q(-9, 10), Q(0), Q(1, 3)):
            pending = [((), g, Q(1), Q(1))]
            while pending:
                path, m, plus, minus = pending.pop()
                mass = ((1+g)*plus+(1-g)*minus)/2
                score = (1-g*g)*(plus-minus)/(2*mass)
                self.assertEqual(score, m-g)
                self.assertEqual(-2*g*score-score**2, g*g-m*m)
                if len(path) == 5 or path[-2:] == (1, 1):
                    continue
                precision = (Q(1, 10**18), Q(2, 3), Q(0), Q(1), Q(1, 5))[len(path)]
                if path[-1:] == (-1,):
                    precision /= 2
                mean = Q()
                for y in SIGNS:
                    prob = (1+y*precision*m)/2
                    if not prob:
                        continue
                    post = (m+y*precision)/(2*prob)
                    mean += prob*post
                    self.assertLessEqual(abs(post-m), 2*precision)
                    pending.append((path+(y,), post, plus*(1+y*precision)/2, minus*(1-y*precision)/2))
                self.assertEqual(mean, m)

    def test_online_squared_cost_with_posterior_exit(self):
        # At a given prefix, the next binary experiment can change with
        # the path. Stop on some leaves immediately after a rare reply.
        laws = {s: Counter({(): Q(1)}) for s in SIGNS}
        costs = Counter()
        leaves = set()
        pending = [((), False)]
        while pending:
            path, revealed = pending.pop()
            if len(path) == 5 or path[-2:] == (1, 1):
                leaves.add(path)
                continue
            plus, minus = (laws[s][path] for s in (1, -1))
            reveal = not revealed and (plus > 3*minus or minus > 3*plus)
            gamma = (Q(1, 10**9), Q(2, 5), Q(8, 9), Q(1, 2), Q(1))[len(path)]
            total = Q(1, 3) if path[-1:] == (-1,) else Q(1)
            for s in SIGNS:
                rare = total*(1+s*gamma)/2
                costs[s] += laws[s][path]*(1 if reveal else 0 if revealed else total*gamma**2)
                laws[s][path+(1,)] = laws[s][path]*rare
                laws[s][path+(-1,)] = laws[s][path]*(1-rare)
            for y in SIGNS:
                pending.append((path+(y,), revealed or reveal))
        h2 = 1-sum(math.sqrt(laws[1][w]*laws[-1][w]) for w in leaves)
        self.assertTrue(any(0 < len(w) < 5 for w in leaves))
        for s in SIGNS:
            self.assertEqual(sum(laws[s][w] for w in leaves), 1)
            self.assertGreater(costs[s], 0)
            self.assertLessEqual(costs[s], 32*h2)

    def test_covariance_interpolation_on_a_stopped_tree(self):
        # Two rank-one covariances, including a singular interpolant. Integrate
        # by a normal grid and differentiate leaf probabilities independently.
        a, b = (1, -1, 1, -1), (1, 1, -1, -1)
        delta = [[x*y-u*v for y, v in zip(a, b, strict=True)] for x, u in zip(a, b, strict=True)]
        grid = [(i/5, math.exp(-i*i/50)/(5*math.sqrt(2*math.pi))) for i in range(-39, 40)]

        def law(t):
            masses, derivatives = Counter(), Counter()
            for (x, px), (y, py) in product(grid, repeat=2):
                g = [math.tanh((math.sqrt(t)*x*u+math.sqrt(1-t)*y*v)/2)
                     for u, v in zip(a, b, strict=True)]

                def visit(path, scores, mass, score, g=g):
                    if len(path) == 4 or path[-2:] == (1, -1) or path == (-1, -1, -1):
                        masses[path] += mass
                        derivatives[path] += mass*score
                        return
                    available = [i for i in range(4) if i not in scores]
                    z = available[sum(path) % len(available)]
                    factor = sum(delta[z][i]*s for i, s in scores.items())
                    for reply in SIGNS:
                        u = (reply-g[z])/2
                        visit(path+(reply,), {**scores, z: u},
                              mass*(1+reply*g[z])/2, score+u*factor)

                visit((), {}, px*py, 0)
            return masses, derivatives

        t, step = 0.39, 0.0001
        p, dp = law(t)
        lo, hi = law(t-step)[0], law(t+step)[0]
        self.assertEqual({len(w) for w in p}, {2, 3, 4})
        self.assertAlmostEqual(sum(p.values()), 1, places=12)
        self.assertAlmostEqual(sum(dp.values()), 0, places=12)
        self.assertGreater(max(map(abs, dp.values())), 0.001)
        for w in p:
            self.assertAlmostEqual(dp[w], (hi[w]-lo[w])/(2*step), places=8)

    def test_common_mass_simulator_and_forced_opening(self):
        # The caller may stop while the simulated bit is still hidden.
        # Some histories are impossible at one of the two endpoints.
        mass = {e: Counter() for e in SIGNS}
        for e in SIGNS:
            weights = {x: (4+e*sum(x))*(2+x[0]*x[2]) for x in signs(4) if x[0] != e or x[1] == x[3]}
            for row, weight in weights.items():
                path = ()
                rest = list(range(4))
                while True:
                    mass[e][path] += Q(weight, sum(weights.values()))
                    if not rest or path[-2:] == (-1, 1):
                        break
                    path += (row[rest.pop(sum(path) % len(rest))],)

        def common(path):
            return min(m[path] for m in mass.values())

        for cap in (2, 3, 4):
            leaves = {w for m in mass.values() for w in m
                      if len(w) == cap or (len(w) < cap and w[-2:] == (-1, 1))}
            tv = sum(abs(mass[1][w]-mass[-1][w]) for w in leaves)/2
            for e in SIGNS:
                pending = [((), Q(1), Q(0))]
                opened = forced = Q(0)
                while pending:
                    w, hidden, known = pending.pop()
                    self.assertEqual((hidden, hidden+known), (common(w), mass[e][w]))
                    if w in leaves:
                        opened += known
                        if len(w) == cap and cap < 4 and w[-2:] != (-1, 1):
                            forced += hidden
                        continue
                    kids = [w+(v,) for v in SIGNS]
                    s = sum(common(k) for k in kids)
                    reveal = hidden*(1-s/common(w)) if hidden else 0
                    for k in kids:
                        h = hidden*common(k)/common(w) if hidden else 0
                        u = ((known+reveal)*(mass[e][k]-common(k))/(mass[e][w]-s)
                             if known+reveal else 0)
                        if h+u:
                            pending.append((k, h, u))
                self.assertEqual(opened, tv)
                self.assertLessEqual(forced*cap, sum(len(w)*mass[e][w] for w in leaves))

    def test_meeting_depths_and_first_visits(self):
        for a in (1, 2, 3):
            visited = []
            for x, y in ((3, 1), (7, 0), (0, 15), (3, 3), (8, 1), (0, 15), (12, 5)):
                changes = 0
                for s in range(6):
                    lists = []
                    for eta in SIGNS:
                        hits = [j for j, (u, v) in enumerate(visited)
                                if rectangle(u, v, s, a, eta) == rectangle(x, y, s, a, eta)]
                        predicted = [j for j, (u, v) in enumerate(visited)
                                     if max((x ^ u).bit_length()-a*(eta == 1),
                                            (y ^ v).bit_length()-a*(eta == -1)) <= s]
                        self.assertEqual(hits, predicted)
                        lists.append(hits or [len(visited)])
                    changes += lists[0][0] != lists[1][0]
                self.assertLessEqual(changes, a*len(visited))
                visited.append((x, y))

    def test_walsh_orthogonality_after_linear_projection(self):
        # A finest pair and its common parent, sampled on two sites.
        total = Counter()
        for x, y, z in signs(3):
            terms = ((x, y), (z, z), (x*z, y*z))
            for i, (u, v) in enumerate(terms):
                for j, (w, t) in enumerate(terms):
                    total[i, j] += (2*u-v)*(2*w-t)
        self.assertEqual([total[i, i] for i in range(3)], [40, 8, 40])
        self.assertTrue(all(not count for (i, j), count in total.items() if i != j))
        for size in (2, 4, 8):
            self.assertEqual(sum(sum(row)**2 for row in signs(size)), size*2**size)

    def test_delayed_sign_on_an_adaptive_tree(self):
        # One fresh tape per visit, shared between the variants until the
        # first disagreement. Compare to drawing each entire grid up front.
        cells = ((0, 0), (1, 0), (0, 1))

        def key(z, s, eta):
            return (s, *rectangle(*cells[z], s, 1, eta))

        def next_cell(path):
            if not path:
                return 0
            if len(path) == 1:
                return 1 if path[0] == 1 else 2
            if len(path) == 2 and path[-1] == 1:
                return 2 if path[0] == 1 else 0
            return None

        def positive(table, z, eta):
            return 2+sum(table[key(z, s, eta)] for s in (0, 1))

        for eta in SIGNS:
            keys = sorted({key(z, s, eta) for z in range(3) for s in (0, 1)})
            direct, delayed = Counter(), Counter()
            for tape in signs(len(keys)):
                field = dict(zip(keys, tape, strict=True))
                for coins in product(range(4), repeat=3):
                    path = ()
                    while (z := next_cell(path)) is not None:
                        path += (1 if coins[z] < positive(field, z, eta) else -1,)
                    direct[path] += Q(1, 4**3 * 2**len(keys))
            opened = Counter()
            for tape in signs(6):
                for coins in product(range(4), repeat=3):
                    path, saved, tables = (), {}, {e: {} for e in SIGNS}
                    hit = False
                    while (z := next_cell(path)) is not None:
                        if z not in saved:
                            index = len(path)
                            replies = {}
                            for e in SIGNS:
                                for s in (0, 1):
                                    tables[e].setdefault(key(z, s, e), tape[2*index+s])
                                replies[e] = 1 if coins[index] < positive(tables[e], z, e) else -1
                            hit |= replies[-1] != replies[1] or index+1 >= 3
                            saved[z] = replies[eta]
                        path += (saved[z],)
                    delayed[path] += Q(1, 4**3 * 2**6)
                    opened[hit] += 1
            self.assertEqual(direct, delayed)
            self.assertTrue(opened[True] and opened[False])

    def test_arithmetic_harmonic_tensor_pair(self):
        u, v, det = Q(3), Q(4, 3), Q(4)
        for _ in range(4):
            c = (u-v)/(u+v)
            hi, lo = (u+v)/2, 2*u*v/(u+v)
            self.assertEqual(hi-lo, (u-v)**2/(2*(u+v)))
            for eta, f in ((1, hi), (-1, lo)):
                for i in (0, 1):
                    energy = cost = mean_field = mean_flux = 0
                    for sign, a in ((1, u), (-1, v)):
                        coeff = (a, det/a)[i]
                        field = ((1, 1+c*sign) if eta > 0 else (1-c*sign, 1))[i]
                        flux = ((1+c*sign, 1) if eta > 0 else (1, 1-c*sign))[i]
                        energy += coeff*field**2
                        cost += flux**2/coeff
                        mean_field += field
                        mean_flux += flux
                    expected = (f, det/f)[i]
                    self.assertEqual((energy, cost, mean_field, mean_flux), (2*expected, 2/expected, 2, 2))
            u, v = hi, lo

    def test_interleaved_places_and_conditional_continuation(self):
        # The first two answers in a place specify the posterior on its
        # fixed word's shift. Other places can intervene and change the path.
        word = (1, -1, -1, 1, -1)

        def place(path):
            return (0 if not path else (len(path)+sum(x == 1 for x in path)) % 2)

        def position(path):
            return (len(path)+sum(path)) % len(word)

        def conditional(local):
            return [s for s in range(len(word)) if all(word[(i+s) % len(word)] == x for i, x in local)]

        for changed in (0, 1, 2):
            law = Counter()
            for shifts in product(range(len(word)), repeat=2):
                path, order, local = (), [], [[], []]
                while len(path) < 7:
                    j, i = place(path), position(path)
                    if j not in order:
                        order.append(j)
                    if len(local[j]) == 2 and order.index(j) < changed:
                        possible = conditional(local[j])
                        # Reverse order preserves the uniform conditional law.
                        new_shift = possible[-1-possible.index(shifts[j])]
                        shifts = tuple(new_shift if a == j else b for a, b in enumerate(shifts))
                    reply = word[(i+shifts[j]) % len(word)]
                    path += (reply,)
                    local[j].append((i, reply))
                law[path] += 1
            if not changed:
                original = law
            self.assertEqual(law, original)

    def test_rare_column_search_and_path_count(self):
        for r in range(2, 9):
            for budget in range(1, r+1):
                queries = sum(min(s+1, budget) for s in range(r))
                self.assertGreaterEqual(2*queries, r*budget)
        # An adaptive policy may probe a discovered column again for free
        # prediction. Only the indices of first hits are needed.
        paths = {}
        for locations in product(range(5), repeat=3):
            path, hits, known = (), (), {}
            for t in range(8):
                block = (t+sum(path)) % 3
                column = (2*t+sum(path)) % 5
                reply = int(column == locations[block])
                if reply and block not in known:
                    hits += (t,)
                    known[block] = column
                path += (reply,)
            self.assertEqual(paths.setdefault(hits, path), path)
        self.assertLessEqual(len(paths), sum(math.comb(8, j) for j in range(4)))

    def test_odd_period_four_patch_histograms(self):
        for ell, a, b in ((1, 5, 4), (2, 4, 5)):
            def axis(n, a=a, b=b):
                return [(kind, i) for kind in [a, b]*n+[a] for i in range(kind)]
            s = len(axis(ell))
            code = axis(ell)+axis(ell+1)
            n = len(code)
            self.assertEqual(n % 2, 1)
            self.assertTrue(all(code[t] == code[(s+t) % n] for t in range(-s, s)))
            for r in (2, s-3):
                hist = []
                for swap in (False, True):
                    array = [[(code[x], code[y]) for x in range(n)] for y in range(n)]
                    for i, j in product(range(2), repeat=2):
                        for dx, dy in product(range(2), repeat=2):
                            array[s*j+dy][s*i+dx] = (i if swap else j, dx, dy)
                    hist.append(Counter(tuple(array[(y+j) % n][(x+i) % n] for i, j in product(range(r), repeat=2))
                                        for x, y in product(range(n), repeat=2)))
                self.assertEqual(*hist)


class SectionSpectrum(unittest.TestCase):
    def test_noisy_spectrum_actual_probabilities_and_variance(self):
        # Fourier basis of two transverse pixels. The two eigenvalues
        # have different spatial profiles. Some corrected energies
        # are negative, although the true profiles are nonnegative.
        truth = (1, 1, 1, -1, -1, 1)
        tau = Q(2, 3)
        weights = ((Q(1, 3),)*3, (Q(4, 5), Q(1, 10), Q(1, 10)))
        floor = (Q(1, 2), Q(1, 4), Q(1, 4))

        def pair(z, i, j, t):
            return sum((weights[0][t]+(-1)**(a+b)*weights[1][t])
                       * (1 if (i, a) == (j, b) else z[2*i+a]*z[2*j+b])
                       for a, b in product(range(2), repeat=2))/4

        def full(z):
            return sum(pair(z, i, (i+t) % 3, t) for i, t in product(range(3), repeat=2))/3

        first = second = shared = extra = Q()
        clipped = set()
        for noise in signs(6):
            mass = math.prod((1+tau*x)/2 for x in noise)
            z = [x*b/tau for x, b in zip(truth, noise, strict=True)]
            mean = sq = Q()
            for i in range(3):
                u = [max(Q(), pair(z, i, i, t)) for t in range(3)]
                self.assertEqual(sum(pair(z, i, i, t) for t in range(3)), 1)
                clipped.add(sum(u) > 1)
                p = [(q+v/sum(u))/2 for q, v in zip(floor, u, strict=True)]
                self.assertEqual(sum(p), 1)
                for t, prob in enumerate(p):
                    a = pair(truth, i, i, t)
                    self.assertGreater(prob, 0)
                    self.assertLessEqual(a/prob, 2*sum(u)+2*abs(pair(z, i, i, t)-a)/floor[t])
                    value = pair(z, i, (i+t) % 3, t)/prob
                    mean += prob*value/3
                    sq += prob*value**2/3
            self.assertEqual(mean, full(z))
            first += mass*mean
            shared += mass*mean**2
            extra += mass*(sq-mean**2)
            second += mass*(sq+mean**2)/2
        self.assertEqual(clipped, {False, True})
        self.assertEqual(first, full(truth))
        self.assertEqual(second-first**2, shared-first**2+extra/2)
        self.assertGreater(shared, first**2)
        self.assertGreater(extra, 0)

    def test_far_pairs_covariance_by_shared_indices(self):
        # The indices are sampled with replacement. A coincident
        # position and a coincident draw number are different events.
        n, r = 5, 4
        field = (-1, 1, 1, -1, 1)

        def kernel(i, j):
            return Q(n*field[i]*field[j], 3) if (i-j) % n in (2, 3) else Q()

        means = [sum(kernel(i, j) for j in range(n))/n for i in range(n)]
        target = sum(means)/n
        one = sum((x-target)**2 for x in means)/n
        both = sum((kernel(i, j)-target)**2 for i, j in product(range(n), repeat=2))/n**2
        samples = [sum(kernel(i, j) for i, j in permutations(row, 2))/(r*(r-1))
                   for row in product(range(n), repeat=r)]
        self.assertEqual(sum(samples)/len(samples), target)
        self.assertEqual(sum((z-target)**2 for z in samples)/len(samples),
                         (2*both+4*(r-2)*one)/(r*(r-1)))

    def test_exponential_kernel_and_fourier_periodization(self):
        # Integrate the periodic Green function first in real space, then
        # independently in longitudinal Fourier modes with pixel averaging.
        for n in (5, 7):
            for k in (1, 3, 15):
                a = 2*math.pi*k/n
                r = math.exp(-a)
                w = [(1-r)**2*(r**(t-1)+r**(n-t-1))/(2*a*(1-r**n)) for t in range(1, n)]
                w.insert(0, 1-sum(w))
                self.assertGreater(min(w), 0)
                for t, expected in enumerate(w):
                    value = 1
                    for j in range(1, 3500):
                        x = math.pi*j/n
                        value += 2*math.cos(2*t*x)*(math.sin(x)/x)**2*k*k/(j*j+k*k)
                    self.assertAlmostEqual(value/n, expected, places=8)

    def test_adaptive_ratio_second_moment_and_one_round_split(self):
        vectors = [(1, 0), (Q(3, 5), Q(4, 5)), (0, -1), (-1, 0), (Q(4, 5), -Q(3, 5))]
        n = len(vectors)
        weights = [[Q(1, n)]*n, [Q(x, 12) for x in (6, 2, 1, 1, 2)]]
        target = estimate = second = mass = near = distant = Q()
        for i, t in product(range(n), repeat=2):
            pair = Q()
            for k in range(2):
                x, y = vectors[i][k], vectors[(i+t) % n][k]
                weight = weights[k][t]
                pair += x*y*weight
                if x:
                    prob = x*x*weight/n
                    mass += prob
                    estimate += prob*(Q(y)/x)
                    second += prob*(Q(y)/x)**2
            target += pair/n
            if min(t, n-t) <= 1:
                prob = Q(1, 2*(1+min(t, n-t)))
                near += prob*pair/prob/n
            else:
                distant += n*pair/(n*n)
        self.assertEqual(mass, 1)
        self.assertEqual(estimate, target)
        self.assertEqual(near+distant, target)
        self.assertLessEqual(second, 1)
        self.assertGreater(second, estimate**2)

    def test_row_scales_cost_at_most_one_query_per_branch(self):
        # Take a small dyadic model of (50), with repeated copies folded.
        for subset in range(1 << 11):
            xs = sorted({(11*i) % 64 for i in range(11) if (subset >> i) & 1})
            branches = {(i >> l, l) for i, j in pairwise(xs) for l in [(i ^ j).bit_length()]}
            charged = set()
            for s in (0, 2, 4):
                pairs = [(x, y) for x, y in product(xs, repeat=2)
                         if (x >> s) % 4 == 0 and (y >> s) % 4 == 2 and x >> (s+2) == y >> (s+2)]
                if pairs:
                    x, y = pairs[0]
                    l = (x ^ y).bit_length()
                    self.assertTrue(s < l <= s+2)
                    self.assertIn((x >> l, l), branches)
                    charged.add((x >> l, l))
            self.assertLessEqual(len(charged), max(0, len(xs)-1))

    def test_higher_coefficient_recursion(self):
        n = 24
        def mul(x, y):
            return [sum(x[i]*y[k-i] for i in range(k+1)) for k in range(n)]

        def div(x, y):
            out = []
            for k in range(n):
                out.append((x[k]-sum(y[k-i]*out[i] for i in range(k)))/Q(y[0]))
            return out

        u = [1, 1]+[0]*(n-2)
        v = [1, -3]+[0]*(n-2)
        uv = mul(u, v)
        hi = div(mul(u, [x+3*y for x, y in zip(u, v, strict=True)]),
                 [2*(x+y) for x, y in zip(u, v, strict=True)])
        lo = div([4*x for x in uv], [x+3*y for x, y in zip(u, v, strict=True)])
        self.assertEqual(hi[2:], [-2]*(n-2))
        self.assertEqual(lo[2:], [-3*2**k for k in range(n-2)])
        for start in (2, 4, 8, 16):
            delta = [x-y for x, y in zip(hi, lo, strict=True)]
            self.assertEqual(delta[:start], [0]*start)
            self.assertTrue(all(x > 0 for x in delta[start:]))
            # Directional derivative of the harmonic mean at the all-plus law.
            direction = div(mul(hi, delta), lo)
            self.assertEqual(direction, [x+y for x, y in zip(delta, div(mul(delta, delta), lo), strict=True)])
            self.assertTrue(all(x > 0 for x in direction[start:]))
            mean = [(x+y)/2 for x, y in zip(hi, lo, strict=True)]
            hi, lo = mean, div(mul(hi, lo), mean)

    def test_orientation_scores_before_and_after_first_test(self):
        # Two labels in the same first rectangle determine the next column,
        # so the final set of tested scales depends on those very labels.
        laws = {e: Counter() for e in SIGNS}
        early, late, posterior = Counter(), Counter(), Counter()
        for sigma in SIGNS:
            for zeta, xi, past in product(signs(2), repeat=3):
                z = sum(s*t for s, t in zip(zeta, xi, strict=True))
                prior = Q(1, 16)*math.prod(Q(4+sigma*b*z, 8) for b in past)
                x = 1 if past[0] == past[1] else 2
                tested = tuple(s for s in range(2) if x >> s)
                fresh = [s for s in tested if zeta[s] > 0]
                for s in tested:
                    posterior[sigma, xi, past, s, zeta[1-s], zeta[s]] += prior
                for new in signs(2):
                    if any(new[s] != xi[s] for s in range(2) if s not in fresh):
                        continue
                    nz = sum(s*t for s, t in zip(zeta, new, strict=True))
                    for reply in SIGNS:
                        weight = prior*Q(4+sigma*reply*nz, 8*2**len(fresh))
                        path = xi, past, tested, tuple(zeta[s] for s in tested), new, reply
                        laws[sigma][path, zeta] += weight
                        for s in tested:
                            early[sigma, s] += weight*2*zeta[s]*xi[s]*sum(Q(sigma*b, 4+sigma*b*z) for b in past)
                            late[sigma, s] += weight*2*zeta[s]*new[s]*Q(sigma*reply, 4+sigma*reply*nz)
        self.assertTrue(any(early.values()))
        self.assertTrue(all(v == 0 for v in late.values()))
        self.assertTrue(any(posterior[k] != posterior[k[:-1]+(-k[-1],)] for k in posterior))
        for sigma in SIGNS:
            self.assertEqual(sum(laws[sigma].values()), 1)
            observed = {e: Counter() for e in SIGNS}
            entropy = 0
            for (path, zeta), p in laws[sigma].items():
                xi, past, tested, _, new, reply = path
                other = tuple(t if s in tested else -t for s, t in enumerate(zeta))
                q = laws[-sigma][path, other]
                ratio = Q(1)
                for row, b in ((xi, past[0]), (xi, past[1]), (new, reply)):
                    z = sum(t*v for t, v in zip(zeta, row, strict=True))
                    d = 2*sum(zeta[s]*row[s] for s in tested)
                    ratio *= Q(4+sigma*b*z, 4+sigma*b*(z-d))
                self.assertEqual(p/q, ratio)
                observed[sigma][path] += p
                observed[-sigma][path] += q
                entropy += float(p)*math.log(ratio)
            tv = sum(abs(p-observed[-sigma][w]) for w, p in observed[sigma].items())/2
            self.assertGreater(tv, 0)
            self.assertLessEqual(tv**2, entropy)

    def test_greedy_pairs_in_the_enriched_experiment(self):
        for depth in (1, 2, 3):
            total = 0
            size = 2**(depth+1)-2
            for nodes in signs(size):
                score = 0
                for direction in SIGNS:
                    parent = 0
                    for _ in range(depth):
                        a, b = 2*parent+1, 2*parent+2
                        parent = a if direction*nodes[a-1] >= direction*nodes[b-1] else b
                        score += direction*nodes[parent-1]
                total += score
            self.assertEqual(total, depth*2**size)

    def test_series_and_parallel_strip_coefficients(self):
        def inverse(row):
            result = [Q(1)]
            for k in range(1, len(row)):
                result.append(-sum(row[i]*result[k-i] for i in range(1, k+1)))
            return result

        for gamma in (Q(-1, 3), Q(0), Q(1, 2)):
            rows = [[1, gamma, Q(-i, 10), Q(i-3, 9), Q(-1, 7)] for i in (1, 3, 4)]
            mean = [sum(c)/3 for c in zip(*rows, strict=True)]
            harmonic = inverse([sum(c)/3 for c in zip(*(inverse(r) for r in rows), strict=True)])
            self.assertEqual(harmonic[:4], mean[:4])
            self.assertEqual(mean[4]-harmonic[4], sum((r[2]-mean[2])**2 for r in rows)/3)
        # The coefficient of b^k after a shifted active fraction in §13.8.
        for k in (2, 4, 8):
            row = [Q(1)]+[math.comb(k-1, i)*Q(1, 3)**i for i in range(1, 13)]
            self.assertEqual(inverse(row), [math.comb(k+i-2, i)*Q(-1, 3)**i for i in range(13)])

    def test_posterior_factorization_with_interleaved_strips(self):
        paths = {}
        for strips in product(tuple(signs(2)), repeat=3):
            path, seen = (), set()
            prob = math.prod(Q(2+a*b, 8) for a, b in strips)
            for _ in range(5):
                options = sorted(set(product(range(3), range(2)))-seen)
                i, k = options[(len(path)+sum(path)) % len(options)]
                seen.add((i, k))
                path += (strips[i][k],)
                if path[-2:] == (-1, 1):
                    break
            paths.setdefault(path, Counter())[tuple(a*b for a, b in strips)] += prob
        self.assertEqual(sum(sum(row.values()) for row in paths.values()), 1)
        self.assertGreater(len({len(w) for w in paths}), 1)
        for row in paths.values():
            p = sum(row.values())
            means = [sum(x[i]*v for x, v in row.items())/p for i in range(3)]
            for x in signs(3):
                self.assertEqual(row[x]/p, math.prod((1+x[i]*means[i])/2 for i in range(3)))
            self.assertEqual(sum(v*(sum(x)-sum(means))**2 for x, v in row.items()),
                             p*sum(1-t*t for t in means))

    def test_orientation_flip_on_each_adaptive_path(self):
        # Different first replies lead to different final sets of tested
        # scales. Compare the actual conditional laws along each path.
        k = 4
        for x in (0, 1, 5, 13):
            for first_reply in SIGNS:
                points = (x, x ^ (1 if first_reply > 0 else 4), (x+7) % 16)
                tested = {s for s in range(k) if any(i >> (s+2) == j >> (s+2) and i >> s != j >> s
                                                      for i, j in combinations(points, 2))}
                self.assertLessEqual(len(tested), 2*(len(points)-1))
                images = set()
                for zeta in signs(k):
                    other = tuple(z if s in tested else -z for s, z in enumerate(zeta))
                    images.add(other)
                    for s in range(k):
                        def sharing(z, s=s, points=points):
                            return [i >> (s+2*(z < 0)) == j >> (s+2*(z < 0))
                                    for i, j in combinations(points, 2)]
                        self.assertEqual(sharing(zeta[s]), sharing(other[s]))
                    for xi in signs(k):
                        def reply(z, sigma, xi=xi, first_reply=first_reply):
                            zsum = sum(c*d for c, d in zip(z, xi, strict=True))
                            return Q(1, 2)+sigma*first_reply*Q(zsum, 4*k)
                        self.assertLessEqual(abs(reply(zeta, 1)-reply(other, -1)), Q(len(tested), 2*k))
                self.assertEqual(len(images), 2**k)

    def test_cubic_correlation_and_cell_averages(self):
        b, rho, mean = Q(1, 22), Q(1, 10), Q(-1, 5)
        local = {}
        for eta, coin in signs(2):
            for u in (mean, mean+rho):
                values = []
                for word in stripes(eta, coin):
                    row = [u+(2 if sign == 1 else -6)*b for sign in word]
                    values.extend((m, m-sum(row)/4) for m in row)
                var = (8 if eta > 0 else 12)*b**2
                self.assertEqual(sum(m*c for m, c in values)/8, var)
                self.assertEqual(sum(c*c for _, c in values)/8, var)
                offset = sum((m-u)*c*c for m, c in values)/8
                self.assertEqual(local.setdefault(eta, offset), offset)
                for t in (rho, -rho/2):
                    self.assertEqual(sum(m*(c+t)**2 for m, c in values)/8, u*t*t+(2*t+u)*var+offset)

        joint = Counter()
        for zeta, xi in product(signs(4), repeat=2):
            s = Q(sum(xi), 2)
            z = Q(sum(c*x for c, x in zip(zeta, xi, strict=True)), 2)
            joint[s, z] += Q(1, 256)
        self.assertEqual(sum(s*z*p for (s, z), p in joint.items()), 0)
        self.assertEqual(sum((s+z)*z*p/2 for (s, z), p in joint.items()), Q(1, 2))
        gap = sum((rho*(s+z)+mean+rho*s)*(-4*b*b)*z*p/4 for (s, z), p in joint.items())
        self.assertEqual(gap, -2*b*b*rho/2)


class TransverseChains(unittest.TestCase):
    def test_four_squares_energy_sign(self):
        # Direct Fourier sums on a discrete torus: pair each nonzero
        # frequency with its negative, retaining just one Nyquist mode.
        for n, w, s in ((31, 3, 12), (48, 5, 20), (75, 8, 30)):
            freq = range(-(n//2), (n+1)//2)
            c = {i: math.cos(2*math.pi*i*s/n) for i in freq}
            power = {i: (math.sin(math.pi*w*i/n)/(n*math.sin(math.pi*i/n)))**2 if i else (w/n)**2
                     for i in freq}
            for h, v in ((1, 1), (2, 7), (1.5, 150)):
                gap = 0
                for i, j in product(freq, repeat=2):
                    if i:
                        x = 4*(1+c[i])*(1-c[j])
                        y = 4*(1-c[i])*(1+c[j])
                        self.assertAlmostEqual(y-x, 8*(c[j]-c[i]))
                        gap += i*i*(y-x)*power[i]*power[j]/(h*i*i+v*j*j)
                # The truncated sum is a diagnostic for these instances.
                self.assertGreater(gap, 8*(w/n)**4/h)

    def test_entropy_increments_with_ancestor_weights(self):
        # (61) and the layer integral immediately below it.
        eps = 1/64
        weight = [1, 0, 2, 4, 0, 0, 0, 13]

        def phi(t):
            return (t+eps)*math.log1p(t/eps)-t

        for row in product((0, 1), repeat=8):
            upper, total, parents = sum(phi(t) for t in row), 0, [0]*8
            weighted = 0
            for size in (8, 4, 2):
                for i in range(0, 8, size):
                    end, mid = i+size, i+size//2
                    m, a, b = sum(row[i:end])/size, 2*sum(row[i:mid])/size, 2*sum(row[mid:end])/size
                    change = size*((phi(a)+phi(b))/2-phi(m))
                    mass = size*(a-m)**2/(m+eps)
                    self.assertLessEqual(mass, 4*change+1e-11)
                    total += mass
                    peak = max(parents[i], sum(weight[i:end])/size)
                    parents[i:end] = [peak]*size
                    weighted += peak*mass
            self.assertLessEqual(total, 4*(upper-8*phi(sum(row)/8))+1e-11)
            self.assertLessEqual(weighted, 4*sum(u*phi(t) for u, t in zip(parents, row, strict=True))+1e-11)

    def test_mixed_projection_symbol_from_half_lines(self):
        # Integrals of (63) on the two half-lines, including the
        # imaginary off-diagonal entries. Check all columns, not just e1.
        for k in ((-2,), (3,), (0, 1), (2, -3), (5, -2, 1)):
            norm = math.hypot(*k)
            u = [x/norm for x in k]
            for a in (-9, -1, 0, 1, 7):
                xi = (a, *k)
                for i, j in product(range(len(xi)), repeat=2):
                    value = int(i == j == 0)
                    for sign in SIGNS:
                        laplace = norm/(2*(norm+1j*sign*a))
                        if i == j == 0:
                            value -= laplace
                        elif min(i, j) == 0:
                            value += 1j*sign*u[max(i, j)-1]*laplace
                        else:
                            value += u[i-1]*u[j-1]*laplace
                    self.assertAlmostEqual(value, xi[i]*xi[j]/sum(x*x for x in xi))

    def test_group_decomposition_is_bijective(self):
        # Generate legal trees from their local offset and separation
        # constraints without sorting an input list, then compare to all lists.
        k, gap = 5, 1

        def generate(edges, floor):
            if not edges:
                yield (), 0, 0
                return
            for count in range(1, edges+1):
                for loc in combinations(range(edges), count):
                    sizes = tuple(j-i-1 for i, j in pairwise((-1, *loc, edges)))
                    for scales in product(range(floor, k), repeat=count):
                        if any(b-a > gap for a, b in pairwise(sorted(scales))):
                            continue
                        kids = (generate(size, max(scales)+gap+1) for size in sizes)
                        for choices in product(*kids):
                            result = []
                            for i, (child, _, _) in enumerate(choices):
                                result.extend(child)
                                if i < count:
                                    result.append(scales[i])
                            yield (tuple(result), 1+sum(x[1] for x in choices),
                                   count-1+sum(x[2] for x in choices))

        for size in range(1, 5):
            counts = Counter()
            for sequence, nodes, offsets in generate(size, 0):
                self.assertEqual(nodes+offsets, size)
                self.assertLessEqual(offsets+2*nodes+nodes*size, (size+1)**2-1)
                counts[sequence] += 1
            self.assertEqual(counts, Counter(product(range(k), repeat=size)))

    def test_frequency_cutoff_under_two_external_fields(self):
        # Constant term of the product: the frequency of the left
        # child is forced into the enlarged annulus, even for bilinear products.
        for width in (16, 32):
            for left, right in product(range(-2, 3), repeat=2):
                for k in range(-2*width, 2*width+1):
                    if abs(k) >= width//2:
                        original = -(k+left+right)
                        self.assertTrue(width//4 <= abs(original) <= 4*width)

    def test_weight_transport_and_local_truncation(self):
        # Two successive transverse translations and a nonsymmetric
        # averaging operator for the right child in (71).
        n = 7
        w = [Q(i*i+1, 50) for i in range(n)]
        left = [Q(i+1, n) for i in range(n)]
        middle = [Q((-1)**i, i+1) for i in range(n)]
        right = [Q(i % 3, 2) for i in range(n)]
        eps = Q(1, 31)
        for a, b in product(range(n), repeat=2):
            direct, pushed, loss = Q(), [Q()]*n, Q()
            for y in range(n):
                i, z = (y-a) % n, (y-a-b) % n
                h0 = left[y]+eps
                hc = (right[z]+2*right[(z+1) % n])/3+eps
                d0 = left[y]-left[(y+1) % n]
                dc = right[z]-right[(z+1) % n]
                u = d0*d0/h0*abs(middle[i])*hc
                v = h0*abs(middle[i])*dc*dc/hc
                true = abs(d0*middle[i]*dc)
                self.assertEqual(true*true, u*v)
                if v > 9*u:
                    self.assertLessEqual(3*true, v)
                else:
                    self.assertLessEqual(true, 3*u)
                direct += w[y]*u
                new = w[y]*d0*d0/h0*abs(middle[i])
                pushed[z] += new/3
                pushed[(z+1) % n] += 2*new/3
                loss += eps*new
            self.assertEqual(direct, loss+sum(x*y for x, y in zip(pushed, right, strict=True)))

    def test_sampling_left_child_before_parent_scale(self):
        # A root with two nontrivial children. The first scale can be
        # incompatible with every root. It keeps its unconditional law.
        def proposal(values):
            z = sum(values.values())
            return {k: (Q(1, len(values))+v/z)/2 if z else Q(1, len(values)) for k, v in values.items()}

        def target(a, t, b):
            return Q((-1)**t*(a+1)*(b+3), (t+2)*(b+1))

        k, gap = 7, 1
        ideal = {(a, t, b): target(a, t, b) for a, t, b in product(range(k), repeat=3)
                 if min(a, b) > t+gap}
        mass = value = aborted = Q()
        seen = set()
        for a, pa in proposal({i: Q(i*i) for i in range(k)}).items():
            options = {t: Q((a-2*t)**2) for t in range(a-gap)}
            if not options:
                aborted += pa
                continue
            for t, pt in proposal(options).items():
                for b, pb in proposal({i: Q((a-i)**2) for i in range(t+gap+1, k)}).items():
                    p = pa*pt*pb
                    self.assertGreaterEqual(p, Q(1, (2*k)**3))
                    seen.add((a, t, b))
                    mass += p
                    value += p*(target(a, t, b)/p)
        self.assertEqual(seen, set(ideal))
        self.assertTrue(0 < aborted < 1)
        self.assertEqual(mass+aborted, 1)
        self.assertEqual(value, sum(ideal.values()))
        self.assertNotEqual(value/mass, sum(ideal.values()))


class SectionRoundHierarchy(unittest.TestCase):
    def test_marked_interval_series(self):
        # Exact truncated power series in z. Use nonzero mean and a
        # neutral default only at level two, as in (74)-(76).
        degree = 6

        def inverse(x):
            self.assertEqual(x[0], 1)
            a = [Q(1)]
            for k in range(1, degree+1):
                a.append(-sum(x[k-i]*a[i] for i in range(k)))
            return a

        def mix(x, y, p=Q(1, 2)):
            return [(1-p)*a+p*b for a, b in zip(x, y, strict=True)]

        def harmonic(x, y, p=Q(1, 2)):
            return inverse(mix(inverse(x), inverse(y), p))

        b = Q(1, 19)
        layers = {s: [Q(1), Q(-1, 3)+2*s*b]+[Q()]*(degree-1) for s in (-1, 0, 1)}
        for groups, pi in ((1, Q(1, 9)), (2, Q(2, 17)), (5, Q(1, 23))):
            factor = sum(pi*(1-pi/2)**(groups-i)*(1-pi)**(i-1) for i in range(1, groups+1))
            f = layers
            for level in range(2, degree+1):
                new = {}
                for eta in SIGNS:
                    u = f
                    for _ in range(groups):
                        d = mix(harmonic(u[1], layers[eta]), harmonic(u[-1], layers[-eta]))
                        u = {s: harmonic(v, d, pi) for s, v in u.items()}
                    new[eta] = u[0 if level == 2 else 1]
                diff = [a-c for a, c in zip(new[1], new[-1], strict=True)]
                self.assertEqual(diff[:level], [0]*level)
                self.assertEqual(diff[level], 4*b**level*factor**(level-1))
                f = new

    def test_nested_sources_and_all_prefix_laws(self):
        # Level three: two disjoint short candidate intervals beneath
        # a long one. Level two: each two readings reveal one sign.
        # Check every prefix position set, hence also any adaptive path.
        def sources(mask):
            result = []
            for i in range(4):
                candidates = [c for c in (i//2, 2) if (mask >> c) & 1]
                simple = [c for c in candidates if (i >> (c == 2)) & 1]
                result.append((max(simple) if simple else min(candidates, default=None), bool(simple)))
            return result

        def outputs(mask, eta):
            counts = Counter()
            for coin in signs(7):
                out = 0
                for i, (c, simple) in enumerate(sources(mask)):
                    child = coin[i+3]
                    x = 1 if c is None else coin[c]
                    left, right = (eta*x, eta*x) if simple else (child, x*child)
                    out |= ((left == 1)+2*(right == 1)) << (2*i)
                counts[out] += 1
            return counts

        def information(mask, seen):
            simple, complete = set(), set()
            for i, (c, easy) in enumerate(sources(mask)):
                vis = (seen >> (2*i)) & 3
                if c is not None and easy and vis:
                    simple.add(c)
                if c is not None and not easy and vis == 3:
                    complete.add(c)
            return simple, complete

        laws = {(m, eta): outputs(m, eta) for m in range(8) for eta in SIGNS}
        nonempty = set()
        for seen in range(256):
            projections = {}
            for key, counts in laws.items():
                marginal = Counter()
                for y, weight in counts.items():
                    marginal[y & seen] += weight
                projections[key] = marginal
            for mask in range(8):
                a, b = information(mask, seen)
                if not a & b:
                    self.assertEqual(projections[mask, -1], projections[mask, 1])
                else:
                    self.assertNotEqual(projections[mask, -1], projections[mask, 1])
                for c in range(3):
                    forced = mask | (1 << c)
                    if forced == mask or c in set.union(*information(forced, seen)):
                        continue
                    for eta in SIGNS:
                        self.assertEqual(projections[forced, eta], projections[mask, eta])
                    if seen and mask:
                        nonempty.add(c)
        self.assertEqual(nonempty, {0, 1, 2})

    def test_forced_contacts_share_a_single_tree(self):
        # Include a dyadic boundary at every candidate scale. Several
        # sizes and several rounds can give the same branching point.
        for a in (1, 2, 3):
            for word in product(range(3), repeat=7):
                batches = [[i*9 for i, t in enumerate(word) if t == step] for step in range(3)]
                seen = set()
                contacts = set()
                for batch in batches:
                    for s in range(7):
                        for i in batch:
                            for x in (*batch, *seen):
                                if i >> (s+a) == x >> (s+a) and (i ^ x) >> s & 1:
                                    branch = (i ^ x).bit_length()
                                    self.assertTrue(s < branch <= s+a)
                                    contacts.add((s, i >> (s+a)))
                    seen.update(batch)
                self.assertLessEqual(len(contacts), a*(len(seen)-1))

    def test_overlap_cost_and_centered_primitive(self):
        # In a largest dyadic block, coverage at distinct x need not
        # be independent. Only different largest blocks are independent.
        p = Q(1, 13)
        mean, double, variance = Q(), Q(), Q()
        for marks in product((0, 1), repeat=7):
            prob = p**sum(marks)*(1-p)**(7-sum(marks))
            hits = [marks[0]+marks[1+i//2]+marks[3+i] for i in range(4)]
            coverage = Q(sum(x > 0 for x in hits), 4)
            mean += prob*coverage
            double += prob*Q(sum(x >= 2 for x in hits), 4)
            variance += prob*coverage**2
            a, d = Q(8, 7), Q(11, 17)
            g = 1/((1-coverage)/a+coverage/d)
            derivative = [g/(d if x else a)-1 for x in hits]
            self.assertEqual(sum(derivative), 0)
            for x, slope in zip(hits, derivative, strict=True):
                self.assertEqual(slope, g*(1/d-1/a)*((x > 0)-coverage))
        self.assertEqual(mean, 1-(1-p)**3)
        self.assertLessEqual(double, 3*p**2)
        self.assertGreater(variance-mean**2, mean*(1-mean)/4)

    def test_shared_first_displacement(self):
        # Three sections on a finite longitudinal circle. Fix the same
        # first displacement for all scales and sample the second afresh.
        # The conditional mean fluctuates, but its marginal is exact.
        field = [(Q(1), Q(-1, 2)), (Q(1, 3), Q(1)), (Q(-1), Q(1, 4))]
        n = len(field)

        def step(a, i, v):
            return [a[(i-v*(s+1)) % n][s] for s in range(2)]

        def mean_step(a, i):
            return [sum(terms)/2 for terms in zip(*(step(a, i, v) for v in SIGNS), strict=True)]

        mid = [[a*b for a, b in zip(field[i], mean_step(field, i), strict=True)] for i in range(n)]
        means = []
        for v in SIGNS:
            self.assertEqual(sum(t*t for i in range(n) for t in step(mid, i, v)),
                             sum(t*t for row in mid for t in row))
            for i in range(n):
                conditional = Q()
                for t, p in enumerate((Q(1, 5), Q(4, 5))):
                    second = (i-(t+1)*v) % n
                    for w in SIGNS:
                        value = field[i][t]*field[second][t]*step(field, second, w)[t]/p
                        conditional += p*value/2
                self.assertEqual(conditional, sum(a*b for a, b in zip(field[i], step(mid, i, v), strict=True)))
                means.append(conditional)
        direct = sum(a*b for i in range(n) for a, b in zip(field[i], mean_step(mid, i), strict=True))/n
        self.assertEqual(sum(means)/len(means), direct)
        self.assertGreater(len(set(means)), 1)

    def test_balanced_word_deficits_and_slab_dilution(self):
        for a, b in ((Q(5, 4), Q(1, 2)), (Q(8, 11), Q(7, 9))):
            w = a-b
            hi = (a+2*a*b/(a+b))/2
            lo = 4*a*b/(a+3*b)
            self.assertEqual(a-hi, w/4/(1-w/(2*a)))
            self.assertEqual(a-lo, w/4/(1-3*w/(4*a)))
            for size in (1, 2, 11, 121):
                composite = size/(1/hi+(size-1)/lo)
                self.assertEqual(composite-lo, (hi-lo)/size/(1+Q(size-1, size)*(hi-lo)/lo))

    def test_fourth_order_bilinear_mode_sampler(self):
        # Complex vector modes do not obey real-field conjugate symmetry.
        n = 5
        g = {(i, k): ((i+k*1j)/9, (k-2*i*1j)/17) for i in range(n) for k in (-1, 0, 1)}
        norm = {i: sum(abs(z)**2 for k in (-1, 0, 1) for z in g[i, k]) for i in range(n)}
        direct = estimate = second = 0
        for i, k in product(range(n), (-1, 0, 1)):
            left = g[i, -k]
            p = sum(abs(z)**2 for z in left)/norm[i]
            for t in (SIGNS if k else range(n)):
                right = g[(i-t) % n, k]
                value = -left[0]*right[0]
                if k:
                    value += left[1]*right[1]+1j*t*k*(left[0]*right[1]+left[1]*right[0])
                weight = 1/(n*(2 if k else n))
                direct += weight*value
                if p:
                    estimate += weight*p*(value/p)
                    second += weight*p*abs(value/p)**2
        self.assertAlmostEqual(estimate, direct)
        self.assertLessEqual(second, 4*max(norm.values())**2)


class DyadicSectionDesign(unittest.TestCase):
    """Small rational models of the common-grid argument and noise corrections."""

    def test_transverse_coincidences_at_the_root(self):
        # Cubes are translated relative to the pixel grid. Conditional
        # on the common cube both marked leaves are uniform inside it.
        for n in (5, 7, 8):
            for cubes in (1, 2, 4, 8, 16):
                for shift in (0, 1, cubes):
                    pairs = Counter()
                    for c in range(cubes):
                        pixels = Counter(((n*c+a+shift)//cubes) % n for a in range(n))
                        for x, y in product(pixels, repeat=2):
                            pairs[x, y] += Q(pixels[x]*pixels[y], cubes*n*n)
                    self.assertEqual(pairs.total(), 1)
                    self.assertEqual({sum(pairs[x, y] for y in range(n)) for x in range(n)}, {Q(1, n)})
                    self.assertLessEqual(max(pairs.values()), min(Q(cubes, n), 1)/n)
                    match = sum(p*p for p in pairs.values())
                    self.assertLessEqual(match, min(Q(cubes, n), 1)/n)

    def test_balanced_fork_noise_order_and_actual_probabilities(self):
        # (101j): two products with the same set of four pixels
        # need not visit them in the same order. Repeats in the
        # left energy are reduced before the common noise correction.
        truth, tau = (1, 1, -1, 1, -1), Q(1, 3)
        left = (((0, 1), (0, 2)), ((0, 1), (2, 3)))
        right = (((1, 0), (3, 4)), ((2, 3), (0, 4)))

        def polynomial(a, b):
            coeffs = Counter()
            for x, y in product(a, b):
                coeffs[tuple(sorted(set(x) ^ set(y)))] += Q(1, 4)
            return coeffs

        def evaluate(poly, z):
            return sum(c*math.prod(z[i] for i in ix) for ix, c in poly.items())

        energies = [polynomial(a, a) for a in left]
        numerators = [polynomial(a, b) for a, b in zip(left, right, strict=True)]
        self.assertEqual([max(map(len, row)) for row in energies], [2, 4])
        self.assertTrue(all(4 in set(map(len, row)) for row in numerators))
        total = Counter()
        for row in numerators:
            total.update(row)
        expanded = Counter()
        for ix, c in total.items():
            for r in range(len(ix)+1):
                for errors in combinations(ix, r):
                    expanded[errors] += c*math.prod(truth[i] for i in ix if i not in errors)
        first = second = Q()
        for noise in signs(5):
            mass = math.prod((1+tau*x)/2 for x in noise)
            z = [x*b/tau for x, b in zip(truth, noise, strict=True)]
            weights = [Q(1, 2)+min(1, max(0, evaluate(row, z))) for row in energies]
            p = [x/sum(weights) for x in weights]
            self.assertGreater(min(p), 0)
            conditional = sum(prob*(evaluate(row, z)/prob)
                              for prob, row in zip(p, numerators, strict=True))
            self.assertEqual(conditional, evaluate(total, z))
            first += mass*conditional
            second += mass*conditional**2
        self.assertEqual(first, evaluate(total, truth))
        self.assertEqual(second-first**2, sum(c*c*(tau**-2-1)**len(ix)
                                              for ix, c in expanded.items() if ix))

    @staticmethod
    def kernel(level, a, b):
        # Child indices 2*x+y. The root also acts on constants in y.
        x, y = divmod(a, 2)
        z, w = divmod(b, 2)
        detail = (1-2*y)*(1-2*w)
        return Q((2+x+z-4*x*z)*detail+(0 if level else x+z-1), 4)

    def test_all_subchain_averages_against_dense_matrix(self):
        # Restrict to each parent and use the first return to its coarsest
        # scale. This sums all ordered compositions, including repeated links.
        order = 9

        def check(x, y, side, level):
            if side == 1:
                value = Q((x+3*y+2*x*y) % 7-3, 3)
                return [value], [[Q()]], [None, value]+[Q()]*(order-1)
            h = side//2
            parts = [check(x+h*i, y+h*k, h, level+1) for i, k in product(range(2), repeat=2)]
            field = [v for child, _, _ in parts for v in child]
            block = h*h
            mat = [[self.kernel(level, i//block, j//block)/(4*block)
                    + (parts[i//block][1][i % block][j % block] if i//block == j//block else 0)
                    for j in range(4*block)] for i in range(4*block)]
            result, starts = [None], [None]
            vector = field
            for n in range(1, order+1):
                row = [part[2][n] for part in parts]
                for k in range(1, n):
                    for a in range(4):
                        row[a] += parts[a][2][k]*sum(self.kernel(level, a, b)*starts[n-k][b]
                                                    for b in range(4))/4
                starts.append(row)
                result.append(sum(row)/4)
                self.assertEqual(result[n], sum(vector)/(4*block))
                vector = [v*sum(r*t for r, t in zip(line, vector, strict=True))
                          for v, line in zip(field, mat, strict=True)]
            return field, mat, result

        values = check(0, 0, 8, 0)[2]
        self.assertTrue(all(values[i] for i in (3, 4, 5, 6, 7, 8, 9)))

    def test_largest_part_reuses_the_same_section(self):
        # 2+2 tree on a 4-by-4 grid. Integrate all random choices, including
        # the second x inside each child; the two parts need distinct coins.
        bits = [[Q(((x+1)*(y+2)) % 5-2, 2) for y in range(4)] for x in range(4)]

        def local(x, other, column):
            return sum(self.kernel(1, 2*(x % 2)+i, 2*(other % 2)+j)
                       * bits[x][2*column+i]*bits[other][2*column+j]
                       for i, j in product(range(2), repeat=2))/4

        def pair(x, coin):
            return [local(x, 2*(x//2)+coin, col) for col in range(2)]

        def outer(x, z, a, b):
            return sum(self.kernel(0, 2*(x//2)+i, 2*(z//2)+j)*a[i]*b[j]
                       for i, j in product(range(2), repeat=2))/4

        exact = []
        for base in (0, 2):
            draws = [pair(base+i, coin) for i, coin in product(range(2), repeat=2)]
            exact.append([sum(col)/4 for col in zip(*draws, strict=True)])
        target = sum(outer(2*i, 2*j, exact[i], exact[j]) for i, j in product(range(2), repeat=2))/4
        joint = sum(outer(x, z, pair(x, u), pair(z, v))
                    for x, z, u, v in product(range(4), range(4), range(2), range(2)))/64
        shared = sum(outer(x, z, pair(x, u), pair(z, u))
                     for x, z, u in product(range(4), range(4), range(2)))/32
        self.assertEqual(joint, target)
        self.assertNotEqual(shared, target)

    def test_transverse_differences_see_only_finer_additions(self):
        def average(v, depth):
            size = len(v) >> depth
            return [sum(v[i//size*size:(i//size+1)*size])/size for i in range(len(v))]

        def diff(v, i):
            top = average(v, i+1)
            if i == 0:
                return top
            return [a-b for a, b in zip(top, average(v, i), strict=True)]

        depth = 5
        rows = [[Q((j//(32 >> i)+1)**2, 31+i) for j in range(32)] for i in range(depth)]
        rows.append([Q(j % 9-4, 4) for j in range(32)])
        total = [sum(col) for col in zip(*rows, strict=True)]
        energy = Q()
        for i in range(depth):
            tail = [sum(col) for col in zip(*rows[i+1:], strict=True)]
            if i:
                self.assertEqual(diff(total, i), diff(tail, i))
            else:
                self.assertNotEqual(diff(total, i), diff(tail, i))
            energy += sum(x*x for x in diff(total, i))
        self.assertEqual(energy, sum(x*x for x in total))

    def test_common_grid_translation_kills_cross_terms(self):
        # The input and output keep the same phase shift of the grid.
        size = 8
        defect = [[Q((1+i+3*j) % 11-5, 11) for j in range(size)] for i in range(size)]
        gram = [[sum(defect[k][i]*defect[k][j] for k in range(size)) for j in range(size)]
                for i in range(size)]
        averaged = [[sum(gram[(i+t) % size][(j+t) % size] for t in range(size))/size
                     for j in range(size)] for i in range(size)]
        self.assertNotEqual(gram[0][0], gram[1][1])
        for i, j in product(range(size), repeat=2):
            self.assertEqual(averaged[i][j], averaged[0][(j-i) % size])

    def test_adjoint_weights_and_two_round_selection(self):
        # Four ancestor indices. Sum over i<k before sampling k, and
        # compare with a literal sum over all admissible pairs.
        a = [[Q((i+2*y) % 5-2, 4) for y in range(4)] for i in range(4)]
        b = [[Q((i+1)*(y+1), 19) for y in range(4)] for i in range(4)]
        w = [[Q(1+i+y, 9) for y in range(4)] for i in range(4)]
        u = [[[self.kernel(i, y, z) for z in range(4)] for y in range(4)] for i in range(4)]
        literal = sum(w[i][y]*u[i][y][z]*a[k][z]*b[k][z]
                      for i, k in combinations(range(4), 2) for y, z in product(range(4), repeat=2))
        weights = [[sum((w[i][y]*u[i][y][z] for i in range(k) for y in range(4)), Q())
                    for z in range(4)] for k in range(4)]
        totals = [sum(x*s*t for x, s, t in zip(row, left, right, strict=True))
                  for row, left, right in zip(weights, a, b, strict=True)]
        parts = [sum(abs(x)*v*v for x, v in zip(row, values, strict=True))
                 for row, values in zip(weights, a, strict=True)]
        self.assertEqual(parts[0], 0)
        self.assertGreater(sum(parts), 0)
        self.assertNotEqual(literal, 0)
        first = second = Q()
        for mass, value in zip(parts, totals, strict=True):
            if mass:
                prob = mass/sum(parts)
                first += prob*(value/prob)
                second += prob*(value/prob)**2
            else:
                self.assertEqual(value, 0)
        self.assertEqual(first, literal)
        self.assertLessEqual(second, sum(parts)*sum(abs(weights[i][y])*b[i][y]**2
                                                    for i, y in product(range(4), repeat=2)))

    def test_cost_exponents_and_number_of_forks(self):
        # Enumerate ordered root compositions, maximize over shapes by DP.
        for h in (1, 2, 3):
            a = 1 << h
            exponent, forks = [0, 0], [0, 0]
            for n in range(2, min(3*a, 12)+1):
                exp, count = 0, 0
                for cuts in product((False, True), repeat=n-1):
                    if not any(cuts):
                        continue
                    ends = [0]+[i+1 for i, flag in enumerate(cuts) if flag]+[n]
                    sizes = sorted((j-i for i, j in pairwise(ends)), reverse=True)
                    exp = max(exp, exponent[sizes[0]], 1+max(exponent[v] for v in sizes[1:]))
                    count = max(count, (sizes[1] >= a)+sum(forks[v] for v in sizes))
                exponent.append(exp)
                forks.append(count)
                self.assertEqual(exp, n.bit_length()-1)
                self.assertEqual(count, max(0, n//a-1))


class HiddenScalePairs(unittest.TestCase):
    """Finite identities in §§13.9, 14.9 and 15.6а–б."""

    def test_two_laminates_mass_and_cubic_response(self):
        # Each letter has a period of 12 pixels at p=2/3. The two
        # independent choices of small-square signs need not agree.
        c, gamma = Q(1, 6), Q(1, 3)
        for sigma in SIGNS:
            third = Q()
            for alpha, xi, chi, k0, k1 in signs(5):
                first = second = Q()
                for side, i, small, k in product(SIGNS, range(2), SIGNS, range(2)):
                    a = side*(alpha, sigma*xi)[i]
                    eta = side*(xi, chi)[i]
                    b = small*(k0, k1)[i]*eta**k
                    layer = [a]*2+[b]*2+[1]*6+[-1]*2
                    y = Q(sum(layer), len(layer))
                    self.assertEqual(y, gamma+c*(a+b))
                    first += y/16
                    da = a-side*Q(alpha+sigma*xi, 2)
                    db = b-small*(k0, k1)[i]*Q(1+eta, 2)
                    proj = c*(da+db)
                    second += proj**2/16
                    third += (y-gamma)*proj**2/(16*32)
                self.assertEqual(first, gamma)
                self.assertGreaterEqual(second, 0)
            self.assertEqual(third, sigma*c**3/4)

    @staticmethod
    def symbol(place, s, t, sigma):
        # One horizontal line through the first stripe of each scale.
        # A monomial is represented by a sign and a set of fair coins.
        field, x = place
        head = x >> (t+2)
        col = (x >> t) & 1
        if field == "A":
            if not col:
                return 1, {("alpha", head)}
            return (sigma, {("xi", head)}) if sigma else (1, {("free", head)})
        active = {("kappa", x >> (s+2))}
        if (x >> s) & 1:
            active.add(("chi" if col else "xi", head))
        return 1, active

    @classmethod
    def moment(cls, places, sigma, swap=False):
        out = Q()
        pairs = [(0, 3+int(swap)), (1, 4-int(swap))] if sigma else list(product((0, 1), (3, 4)))
        for s, t in pairs:
            weight, active = 1, set()
            for pos in places:
                sign, coins = cls.symbol(pos, s, t, sigma)
                weight *= sign
                active ^= coins
            if not active:
                out += Q(weight, len(pairs))
        return out

    def test_moments_before_first_matching_pair(self):
        places = list(product("AB", (0, 1, 2, 4, 8, 12, 16, 32, 64)))
        hits = 0
        for length in (1, 2, 3):
            for subset in combinations(places, length):
                free = self.moment(subset, 0)
                branches = {(x ^ y).bit_length() for (_, x), (_, y) in combinations(subset, 2)}
                for swap in (False, True):
                    plus = self.moment(subset, 1, swap)
                    minus = self.moment(subset, -1, swap)
                    if length < 3 or plus == free:
                        self.assertEqual((plus, minus), (free, free))
                        continue
                    hits += 1
                    self.assertEqual(plus, -minus)
                    self.assertEqual(sorted(a for a, _ in subset), list("ABB"))
                    pairs = [(0, 3+int(swap)), (1, 4-int(swap))]
                    self.assertTrue(any(branches & {s+1, s+2} and branches & {t+1, t+2}
                                        for s, t in pairs))
        self.assertGreater(hits, 0)
        self.assertEqual(self.moment([("A", 8), ("B", 0), ("B", 1)], 1), Q(1, 2))

    def test_fourth_moment_leakage_and_conditional_likelihood(self):
        # Distinct large squares preclude a cubic signal. A pair in
        # each square still detects whether the two scales are coupled.
        places = (("A", 0), ("A", 8), ("B", 64), ("B", 65))
        self.assertEqual([self.moment(places, 1), self.moment(places, -1, True),
                          self.moment(places, 0)], [Q(1, 2), 0, Q(1, 4)])

        def density(obs, sigma, swap):
            return sum(tau**n*math.prod(obs[i] for i in ix)
                       * self.moment([places[i] for i in ix], sigma, swap)
                       for n in range(len(obs)+1) for ix in combinations(range(len(obs)), n))

        for tau, swap in product((Q(1, 4), Q(1, 7)), (True, False)):
            for prefix in signs(3):
                prior = density(prefix, 0, swap)
                self.assertEqual(density(prefix, 1, swap), prior)
                chi2 = Q()
                for b in SIGNS:
                    full = prefix+(b,)
                    p = density(full, 1, swap)/(2*prior)
                    q = density(full, 0, swap)/(2*prior)
                    self.assertEqual(abs(p-q), tau**4/(8*prior))
                    chi2 += (p-q)**2/q
                self.assertGreater(chi2, 0)
                self.assertLessEqual(chi2, tau**8)

    def test_stopping_before_hidden_match(self):
        J = 6
        # The path under the reference law depends only on previous
        # responses. The hidden permutation is used solely for stopping.
        for answers in signs(3):
            path = [0]
            for i, b in enumerate(answers):
                path.append((path[-1]+(2 if b == 1 else 1)+i) % J)
            left, right = set(path[::2]), set(path[1::2])
            hit = 0
            for perm in permutations(range(J)):
                small, large = set(), set()
                for i, pos in enumerate(path):
                    (large if i % 2 else small).add(pos)
                    if any(perm[k] in large for k in small):
                        hit += 1
                        break
            prob = Q(hit, math.factorial(J))
            self.assertEqual(prob, 1-Q(math.comb(J-len(right), len(left)),
                                       math.comb(J, len(left))))
            self.assertLessEqual(prob, Q(len(left)*len(right), J))

    def test_two_groups_shared_indices_and_energy_split(self):
        # Sum exactly over the two lists, including ties and zero terms.
        high = (Q(1, 8), Q(5, 8), Q())
        low = (Q(1, 3), Q(3, 4), Q(1))
        b, size = 2, len(low)
        z = Q(1, 11)
        p = tuple((x+z)/(sum(high)+len(high)*z) for x in high)
        q = tuple((x+z)/(sum(low)+len(low)*z) for x in low)
        lam = [max(Q(), min(Q(1), 2-b*x)) for x in low]
        self.assertEqual(lam, [1, Q(1, 2), 0])
        target = {(s, t): Q((-1)**(s+t)*(1+s+2*t), 29) if t <= s else Q()
                  for s, t in product(range(len(p)), range(size))}
        h = {(s, t): size*lam[t]*v/p[s] for (s, t), v in target.items()}
        heavy = sum(q[t]*p[s]*((1-lam[t])*v/(q[t]*p[s]))
                    for (s, t), v in target.items())
        light = sum(p[s]*v/size for (s, t), v in h.items())
        self.assertEqual(heavy+light, sum(target.values()))
        self.assertNotEqual(heavy*light, 0)
        second = sum(p[s]*v*v/size for (s, t), v in h.items())
        row = sum(ps*(sum(h[s, t] for t in range(size))/size)**2 for s, ps in enumerate(p))
        col = sum(sum(ps*h[s, t] for s, ps in enumerate(p))**2 for t in range(size))/size
        literal = Q()
        for a in product(range(len(p)), repeat=b):
            for c in product(range(size), repeat=b):
                mean = sum(h[s, t] for s in a for t in c)/b**2
                literal += math.prod(p[s] for s in a)*mean**2/size**b
        predicted = (second+(b-1)*(row+col)+(b-1)**2*light**2)/b**2
        self.assertEqual(literal, predicted)
        self.assertGreater(literal, light**2+(second-light**2)/b**2)

    def test_transverse_collisions_of_degree_three_and_four(self):
        # The two pairs in the quartic weight have centres separated
        # by an independent displacement, including when sections agree.
        n = 8
        for radius in (1, 2, 4, 8):
            for offsets in ((0, 1, 0, 1), (0, 0, 0, 1), (0, 1, 3, 4)):
                coeff = Counter()
                for y, d in product(range(n), range(radius)):
                    labels = [(y+a+(d if k >= 2 else 0)) % n for k, a in enumerate(offsets)]
                    reduced = {k for k in labels if labels.count(k) % 2}
                    for degree in (3, 4):
                        for subset in combinations(sorted(reduced), degree):
                            coeff[subset] += Q(1, n*radius)
                for subset, mass in coeff.items():
                    self.assertLessEqual(mass, Q(16, n*radius))
                self.assertLessEqual(sum(x*x for x in coeff.values()), Q(80, n*radius))
        # At a subpixel shift a zero-mean difference vanishes off the
        # boundary even after reduction of repeated pixel labels.
        for width in (2, 4, 8):
            for shift in range(1, width+1):
                count = sum(y//width != ((y+shift) % (n*width))//width for y in range(n*width))
                self.assertEqual(Q(count, n*width), Q(shift, width))

    def test_subpixel_proposal_with_reserve_and_near_bands(self):
        # (72j) Use the actual proposal of the picture, also on the
        # branch that discards the estimated energies altogether.
        k0, size, limit = 6, 14, 2
        z = tuple(Q(1, (1+abs(i-k0))**2) for i in range(size))
        low = range(k0-2, size)
        weights = {t: z[t]+Q(int(t <= k0), 3) for t in low}
        p = {t: a/sum(weights.values()) for t, a in weights.items()}
        outcomes = set()
        for errors in ((Q(),)*size, (Q(3),)*size, tuple(Q(i-5, 8) for i in range(size))):
            w = tuple(a+min(limit, max(Q(), b)) for a, b in zip(z, errors, strict=True))
            reserve = sum(w) > 2*limit+10
            outcomes.add(reserve)
            raw = z if reserve else w
            q = [a/sum(raw) for a in raw]
            self.assertTrue(all(q[i] >= z[i]/(2*limit+10) for i in range(size)))
            exact = measured = Q()
            for t in low:
                for s in range(t, size):
                    val = Q((-1)**(s+t), (1+t)*2**max(0, s-k0))
                    exact += val
                    chance = p[t]*(q[s] if s >= t+4 else 1)
                    # Enumerate the distinct sampling rules for the near
                    # diagonals and for the independent second index.
                    estimate = val/p[t]
                    if s >= t+4:
                        estimate /= q[s]
                    measured += chance*estimate
            self.assertEqual(measured, exact)
        self.assertEqual(outcomes, {False, True})

    def test_one_round_two_lists_and_near_scale_subtraction(self):
        fields = ((Q(1, 3), Q(2, 3)), (Q(-1), Q(1, 5)), (Q(1), Q(2)))
        means = [sum(row)/2 for row in fields]
        expected = sum(means)**2-sum(means[1:])**2
        replica = shared = Q()
        for first, second in product(product(*fields), repeat=2):
            total = sum(first)*sum(second)-sum(first[1:])*sum(second[1:])
            direct = sum(first[s]*second[t] for s, t in product(range(3), repeat=2)
                         if min(s, t) == 0)
            self.assertEqual(total, direct)
            replica += total/64
            shared += (sum(first)**2-sum(first[1:])**2)/64
        self.assertEqual(replica, expected)
        self.assertNotEqual(shared, expected)

    def test_harmonic_gluing_through_third_order(self):
        def reciprocal(row):
            out = [Q(1)]
            for i in range(1, len(row)):
                out.append(-sum(out[i-j]*row[j] for j in range(1, i+1)))
            return out

        def avg(rows):
            return [sum(column)/len(rows) for column in zip(*rows, strict=True)]

        series = [[Q(1), Q(1, 7), Q(-a, 11), Q(a-3, 5), Q(-a, 13)] for a in (1, 3, 4)]
        h = reciprocal(avg(list(map(reciprocal, series))))
        arithmetic = avg(series)
        self.assertEqual(h[:4], arithmetic[:4])
        self.assertEqual(arithmetic[4]-h[4],
                         sum((row[2]-arithmetic[2])**2 for row in series)/len(series))
        self.assertGreater(arithmetic[4]-h[4], 0)


class AdaptiveSectionOrder(unittest.TestCase):
    """Exact finite models of the sampling rules in §§14.7–14.8 and 15.18а."""

    def test_high_pair_and_conditional_third_reading(self):
        # Haar projections replace the smooth annuli. Sample both possible
        # starting points explicitly; compare with the full trilinear sum.
        avg = SimultaneousTransverseSampling.avg
        detail = SimultaneousTransverseSampling.detail
        n, rows = 8, 5
        field = [[Q(((x+2)*(y*y+3*y+1)) % 11-5, 5) for y in range(n)]
                 for x in range(rows-1)]+[[Q(1)]*n]
        bands = {(x, i): tuple(detail(row, i, y) for y in range(n))
                 for x, row in enumerate(field) for i in range(3)}
        energy = {k: sum(z*z for z in v)/n for k, v in bands.items()}
        directed = Counter()
        for start, sign in product(range(rows), SIGNS):
            self.assertLessEqual(sum(energy[start, i] for i in range(3)), 1)
            for s in (1, 2):
                x = start if sign == 1 else (start+s) % rows
                directed[x, s] += energy[start, s]/(2*rows)
        direct = mean = second = bound = Q()
        zero_side = both_low = False
        for (x, s), mass in directed.items():
            u = (x-s) % rows
            p = (energy[x, s]+energy[u, s])/2
            self.assertEqual(mass, p/rows)
            zero_side |= p > 0 and energy[x, s]*energy[u, s] == 0
            f = [a*b for a, b in zip(bands[x, s], bands[u, s], strict=True)]
            self.assertLessEqual(sum(map(abs, f))/n, p)
            scores, targets, upper = [], [], []
            for t in range(s):
                v = bands[(x-t-1) % rows, t]
                den = [avg(list(map(abs, f)), t, y)+Q(1, 101) for y in range(n)]
                score = sum(detail(f, t, y)**2/den[y] for y in range(n))/n
                target = sum(f[y]*v[y] for y in range(n))/n
                self.assertEqual(target, sum(detail(f, t, y)*v[y] for y in range(n))/n)
                other = sum(den[y]*v[y]**2 for y in range(n))/n
                self.assertLessEqual(target**2, score*other)
                direct += target/rows
                scores.append(score)
                targets.append(target)
                upper.append(other)
            both_low |= len(scores) == 2 and all(scores) and scores[0] != scores[1]
            for score, target, other in zip(scores, targets, upper, strict=True):
                if not score:
                    self.assertEqual(target, 0)
                    continue
                q = score/sum(scores)
                answer = target/(p*q)
                mean += mass*q*answer
                second += mass*q*answer**2
                bound += sum(scores)*other/(p*rows)
        self.assertTrue(zero_side and both_low)
        self.assertNotEqual(direct, 0)
        self.assertEqual(mean, direct)
        self.assertLessEqual(second, bound)

    def test_low_frequency_first_and_weighted_square(self):
        avg = SimultaneousTransverseSampling.avg
        detail = SimultaneousTransverseSampling.detail
        n, rows, levels = 16, 5, 4
        fields = [[Q((x*x+y*y+5*x*y+2*y) % 17-8, 8) for y in range(n)]
                  for x in range(rows-1)]+[[Q(1)]*n]
        bands = {(x, i): [detail(row, i, y) for y in range(n)]
                 for x, row in enumerate(fields) for i in range(levels)}
        squares = {k: [v*v for v in row] for k, row in bands.items()}
        direct = mean = total = second = majorant = Q()
        zero = False
        for u in range(rows):
            first = [sum(squares[u, t])/n+Q(1, levels) for t in range(levels-1)]
            for t, weight in enumerate(first):
                x = (u+t+1) % rows
                scores = {}
                for s in range(t+1, levels):
                    scores[s] = sum(squares[u, t][y]*avg(squares[x, s], t, y)
                                    for y in range(n))/n
                self.assertLessEqual(sum(scores.values()), sum(squares[u, t])/n)
                eps = Q(1, levels**2)
                for s, score in scores.items():
                    prob = weight/sum(first)*(score+eps)/(sum(scores.values())+len(scores)*eps)
                    total += prob/rows
                    f = [a*b for a, b in zip(bands[x, s], bands[(x-s) % rows, s], strict=True)]
                    size = sum(detail(f, t, y)**2/(avg(squares[x, s], t, y)+eps)
                               for y in range(n))/n
                    value = sum(f[y]*bands[u, t][y] for y in range(n))/n
                    self.assertLessEqual(value**2, (score+eps)*size)
                    self.assertGreaterEqual(prob, (score+eps)/2)
                    zero |= not score and bool(prob)
                    direct += value/rows
                    mean += prob*(value/prob)/rows
                    second += prob*(value/prob)**2/rows
                    majorant += 2*size/rows
        self.assertTrue(zero)
        self.assertEqual(total, 1)
        self.assertNotEqual(direct, 0)
        self.assertEqual(mean, direct)
        self.assertLessEqual(second, majorant)

    def test_reusing_noisy_pixels_for_proposal_and_numerator(self):
        # Average over the *same* four noisy signs at the two choices
        # and in the final answer. Each monomial is reduced as a whole.
        tau = Q(1, 3)
        energy = ((0, 1), (2, 0))
        weights = (((0, 1, 1, 3), (0, 1, 2, 3)), ((2, 0, 0, 2), (2, 0, 1, 0)))
        terms = (((0, 0, 3), (0, 1, 2)), ((2, 0, 2), (2, 1, 0)))
        truth = (1, -1, 1, 1)

        def evaluate(ix, obs, scale):
            return math.prod(obs[i]/scale for i in set(ix) if ix.count(i) % 2)

        def proposal(index_sets, obs):
            scores = [Q(1, 13)+min(1, max(0, (1+evaluate(ix, obs, tau))/2))
                      for ix in index_sets]
            return tuple(x/sum(scores) for x in scores)

        target = sum(evaluate(ix, truth, Q(1)) for row in terms for ix in row)
        average = naive = Q()
        laws = set()
        for noise in signs(4):
            mass = math.prod((1+tau*s)/2 for s in noise)
            obs = tuple(x*s for x, s in zip(truth, noise, strict=True))
            first = proposal(energy, obs)
            law = []
            conditional = Q()
            for t, p in enumerate(first):
                for s, q in enumerate(proposal(weights[t], obs)):
                    prob = p*q
                    law.append(prob)
                    ix = terms[t][s]
                    conditional += prob*(evaluate(ix, obs, tau)/prob)
                    naive += mass*prob*(math.prod(obs[i]/tau for i in ix)/prob)
            laws.add(tuple(law))
            self.assertEqual(sum(law), 1)
            self.assertEqual(conditional, sum(evaluate(ix, obs, tau) for row in terms for ix in row))
            average += mass*conditional
        self.assertGreater(len(laws), 3)
        self.assertEqual(average, target)
        self.assertNotEqual(naive, target)

    def test_subtree_order_density_including_early_stop(self):
        # ((a,b),c), three dyadic levels. A pair read first can have
        # level zero and leave no possible root. A pair read last uses
        # a different interval, weight and lower limit for its level.
        n = 8

        def interval(x, level):
            h = n >> level
            return range(x//h*h, x//h*h+h)

        def law(indices, x, weight):
            scores = {i: ((x+2*weight+i*i) % 7)**2+Q(1, 113) for i in indices}
            return {i: (s/sum(scores.values())+Q(1, len(indices)))/2 for i, s in scores.items()}

        def pair(xs, start, weight):
            for first, side in product(xs, (0, 1)):
                for s, p in law(range(start, 3), first, weight+side).items():
                    pool = interval(first, s)
                    for other in pool:
                        a, b = (first, other) if not side else (other, first)
                        yield (a, b, s), p/(2*len(xs)*len(pool))

        observed, stop = Counter(), Q()
        for (a, b, s), mass in pair(range(n), 0, 1):
            if not s:
                stop += mass/2
                continue
            for i, p in law(range(s), a+b, s).items():
                xs = interval(a, i)
                for c in xs:
                    observed[a, b, c, i, s] += mass*p/(2*len(xs))
        for c in range(n):
            for i, p in law(range(2), c, 4).items():
                for (a, b, s), mass in pair(interval(c, i), i+1, c+2):
                    observed[a, b, c, i, s] += mass*p/(2*n)
        self.assertGreater(stop, 0)
        self.assertEqual(stop+observed.total(), 1)
        direct = estimated = Q()
        for i, s in combinations(range(3), 2):
            base = Q(1, n*(n >> s)*(n >> i))
            for a in range(n):
                for b, c in product(interval(a, s), interval(a, i)):
                    left = (law(range(3), a, 1)[s]+law(range(3), b, 2)[s])/2
                    right = (law(range(i+1, 3), a, c+2)[s]+law(range(i+1, 3), b, c+3)[s])/2
                    density = (left*law(range(s), a+b, s)[i]+right*law(range(2), c, 4)[i])/2
                    actual = observed[a, b, c, i, s]
                    self.assertEqual(actual, density*base)
                    value = (1+a*b+c)*(s-i)
                    estimated += actual*value/density
                    direct += base*value
        self.assertEqual(estimated, direct)
        self.assertNotEqual(estimated/observed.total(), direct)

    def test_coarse_means_suffice_for_every_lower_level(self):
        avg = SimultaneousTransverseSampling.avg
        detail = SimultaneousTransverseSampling.detail
        row = [Q((y*y+3*y+4) % 17, 16) for y in range(32)]
        for cut in range(1, 5):
            collapsed = [avg(row, cut, y) for y in range(32)]
            for i in range(cut):
                for y in range(32):
                    self.assertEqual(detail(row, i, y), detail(collapsed, i, y))
                    self.assertEqual(avg(row, i+1, y), avg(collapsed, i+1, y))
            self.assertNotEqual(collapsed, row)

    def test_local_noise_correction_on_a_shifted_cube(self):
        # A window of length 3 starts 1/4 of a pixel past a boundary.
        # Integrate three positions, allowing repeated pixels and returns.
        widths = [Q(1, 4), Q(1, 3), Q(1, 3), Q(1, 12)]
        paths = Counter()
        for i, k, l in product(range(4), repeat=3):
            odd = tuple(v for v in range(4) if (i, k, l).count(v) % 2)
            paths[odd] += widths[i]*widths[k]*widths[l]*(-1)**(i*k+k*l)
        self.assertEqual({len(ix) for ix in paths}, {1, 3})
        tau = Q(1, 5)
        for field in signs(4):
            truth = sum(c*math.prod(field[i] for i in ix) for ix, c in paths.items())
            mean = variance = Q()
            for noise in signs(4):
                weight = math.prod((1+tau*x)/2 for x in noise)
                z = [x*y/tau for x, y in zip(field, noise, strict=True)]
                est = sum(c*math.prod(z[i] for i in ix) for ix, c in paths.items())
                mean += weight*est
                variance += weight*(est-truth)**2
            self.assertEqual(mean, truth)
            exact = sum(c*d*(tau**(-2*len(set(ix) & set(iy)))-1)
                        * math.prod(field[i] for i in ix+iy)
                        for ix, c in paths.items() for iy, d in paths.items())
            self.assertEqual(variance, exact)
            self.assertLessEqual(variance, 3**2*tau**-6*max(widths))

    def test_directional_weights_and_single_pair_exception(self):
        avg = SimultaneousTransverseSampling.avg
        detail = SimultaneousTransverseSampling.detail
        n = 16
        rows = [[Q((x*x+7*x*y+3*y*y+y) % 19-9, 9) for y in range(n)] for x in range(4)]
        eps = Q(1, 113)

        def project(row, i):
            return [avg(row, i, y) for y in range(n)]

        def energy(row, i):
            return project([detail(row, i, y)**2 for y in range(n)], i)

        def pair(x, i):
            g = project([detail(rows[x], i, y)*detail(rows[x+1], i, y) for y in range(n)], i)
            mu = [z+eps for z in energy(rows[x], i)]
            rho = [z+eps for z in energy(rows[x+1], i)]
            for g0, a, b in zip(g, mu, rho, strict=True):
                self.assertLessEqual(g0*g0, a*b)
                self.assertLessEqual(g0*g0, a)
            return g, mu, rho

        for k in (2, 3):
            g, mu, rho = pair(0, k)
            for start in range(k):
                w = project([Q((y+3)**2, 57) for y in range(n)], start)
                used = sum(w[y]*z for i in range(start, k) for y, z in enumerate(energy(g, i)))
                self.assertLessEqual(used, sum(a*b for a, b in zip(w, mu, strict=True)))
            for i in range(k):
                for l in range(i+1, 4):
                    f, m, _ = pair(2, l)
                    observed = project([detail(g, i, y)*detail(f, i, y) for y in range(n)], i)
                    for cut in range(i+1, min(k, l)+1):
                        cg, cm = project(g, cut), project(mu, cut)
                        cr = [eps+u*u/v for u, v in zip(cg, cm, strict=True)]
                        for y, z in enumerate(project(rho, cut)):
                            self.assertLessEqual(cr[y], eps+z)
                        for den in (cr, [Q(1)]*n):
                            first = [a/b for a, b in zip(energy(cg, i), project(den, i), strict=True)]
                            other = [a/b for a, b in zip(energy(f, i), project(m, i), strict=True)]
                            for y, value in enumerate(observed):
                                bound = (eps+first[y]*avg(m, i, y))*(eps+other[y]*avg(den, i, y))
                                self.assertLessEqual(value**2, bound)
        self.assertNotEqual(sum(energy(g, 0)), 0)

    def test_prefix_weights_and_large_normalizations(self):
        # Integrate all longitudinal histories with counting measure.
        # Prefixes can have the same final x and different starting cubes.
        avg = SimultaneousTransverseSampling.avg
        n, eps = 8, Q(1, 211)
        aggregate, marked = Counter(), Counter()
        for i, x in product(range(3), range(n)):
            h = n >> i
            w = [Q((x+3*y+2)**2, 107) for y in range(n)]
            a = [avg(w, i, y) for y in range(n)]
            for z in range(x//h*h, x//h*h+h):
                energy = [Q((z*z+y) % 11, 5) for y in range(n)]
                q = 1+sum(u*v for u, v in zip(a, energy, strict=True))/(eps+sum(a))
                for y in range(n):
                    aggregate[z, y] += a[y]/h
                    marked[z, y] += a[y]*q**4/h
        for z in range(n):
            rhs = sum(aggregate[z, y]*(1+Q((z*z+y) % 11, 5))**4 for y in range(n))
            self.assertLessEqual(sum(marked[z, y] for y in range(n)), rhs)
        self.assertGreater(marked.total(), aggregate.total())

    def test_dyadic_proposal_exponents(self):
        # Keep (first edges, opposite edges, removed leaves, largest
        # collapsed subtree). Descendants of a fine node are all fine.
        @cache
        def profiles(n, fine):
            if n == 1:
                return {(0, 0, 0, 1)}
            result = set()
            for mask in range(1, 1 << (n-1)):
                ends = [0]+[i for i in range(1, n) if mask >> (i-1) & 1]+[n]
                sizes = [r-l for l, r in pairwise(ends)]
                if sizes[0] > sizes[-1]:
                    sizes.reverse()
                choices = [profiles(k, fine) if fine else profiles(k, False) | profiles(k, True)
                           for k in sizes]
                if fine:
                    choices[0] = {(0, 0, sizes[0]-1, sizes[0])}
                for children in product(*choices):
                    a, b, removed, largest = zip(*children, strict=True)
                    result.add((sum(a)+(not fine and sizes[0] > 1), sum(b)+(sizes[-1] > 1),
                                sum(removed), max(largest)))
            return result

        cases = set()
        for n in range(2, 11):
            for a, b, s, z in profiles(n, True) | profiles(n, False):
                cases.add((s, z))
                h = z.bit_length()-1
                self.assertLessEqual(a+b, n-s-2)
                self.assertLessEqual(h, n.bit_length()-2)
                # The single pair incurs B in variance, all other
                # nontrivial collapses incur an extra logarithm.
                self.assertLessEqual(h+a+b+(s >= 2), n-2)
                if s == 1:
                    self.assertEqual(z, 2)
        self.assertTrue({(0, 1), (1, 2), (2, 2), (3, 4)} <= cases)


class SectionRoundBudgets(unittest.TestCase):
    """Finite checks of the two types of columns and the round lists (93)-(101)."""

    def test_leaf_counts_and_shifted_exponents(self):
        sizes = {}
        for r in range(1, 8):
            sizes[r, 0] = 1
            for h in range(1, 8):
                right = (r-1, h) if r > 1 else (1, h-1)
                sizes[r, h] = sizes[r, h-1]+sizes[right]
                # Count paths that reach the left or the bottom boundary first.
                direct = sum(math.comb(r-2+i, i)*2**(h-i) for i in range(h)) if r > 1 else 2**h
                if r > 1:
                    direct += math.comb(r+h-2, h)
                self.assertEqual(sizes[r, h], direct)
                for t in range(1, r+h):
                    b = min(t, h)
                    if t < h:
                        self.assertEqual(min(t, h-1), b)
                    if t < r+h-1:
                        self.assertEqual(min(t, right[1]), b)
                    self.assertEqual(min(t-1, h-1), b-1)
                    self.assertEqual(min(t-1, right[1]), b-(t <= h))
        self.assertEqual([[sizes[r, h] for h in range(1, 5)] for r in range(1, 5)],
                         [[2, 4, 8, 16], [3, 7, 15, 31], [4, 11, 26, 57], [5, 16, 42, 99]])

    def test_all_completion_times_and_truncated_prefixes(self):
        # The first child on either side need not be the first child on
        # the other side. Check even list announcements later than reading.
        for r, h in product(range(1, 6), repeat=2):
            last = r+h-1
            for ta, tb, announced_a, announced_b in product(range(1, last+1), repeat=4):
                if ta < h or tb < last or announced_b > h:
                    # Direct charges: first prefix A, first prefix B, shifted B.
                    continue
                # On stopping at ta, late A lists can be merged at no cost.
                point_a = min(ta, announced_a)
                self.assertEqual(min(announced_a-1, h-1), min(point_a-1, h-1))
                self.assertLessEqual(max(point_a, announced_b), min(ta, tb))

    def test_new_branches_with_old_points(self):
        # A single new point can make many mixed pairs. Only *new* branch
        # points are charged to the later round, irrespective of the colours.
        def branches(xs):
            return {(u, i >> u) for i, j in combinations(xs, 2) for u in [(i ^ j).bit_length()]}

        for times in product(range(3), repeat=7):
            earlier = [i for i, t in enumerate(times) if t == 1]
            later = [i for i, t in enumerate(times) if t == 2]
            old = branches(earlier)
            new = branches(earlier+later)-old
            self.assertLessEqual(len(new), len(later))
            for i in earlier:
                for j in later:
                    u = (i ^ j).bit_length()
                    self.assertIn((u, i >> u), old | new)
        self.assertEqual(len(branches([1, 2, 4, 8, 0])-branches([1, 2, 4, 8])), 1)

    def test_overlapping_two_channel_signs_and_forced_law(self):
        # Four cells each containing A and B, columns of width 1 or 2.
        # Coin xi is shared between the two types at different locations.
        # An exposed child is represented by its assigned sign.
        def sources(mask):
            result = []
            for x, kind in product(range(4), range(2)):
                allowed = [x//2] if x % 2 == kind else []
                if x//2 == kind:
                    allowed.append(2)
                result.append(next((i for i in allowed if mask & (1 << i)), None))
            return result

        def law(assignments, eta, seen):
            return Counter(sum((1 << x) for x, key in enumerate(assignments)
                               if (seen >> x) & 1 and (
                                   key is None or coins[key]*(eta if x % 2 else 1) == 1))
                           for coins in signs(3))

        both_used = False
        for mask in range(8):
            base = sources(mask)
            for seen in range(256):
                exposed = [{c for x, c in enumerate(base) if c is not None and x % 2 == kind and (seen >> x) & 1}
                           for kind in range(2)]
                self.assertEqual(law(base, 1, seen) == law(base, -1, seen), not exposed[0] & exposed[1])
                for key in range(3):
                    forced = sources(mask | (1 << key))
                    if any(c == key and (seen >> i) & 1 for i, c in enumerate(forced)):
                        continue
                    if forced != base and seen and mask:
                        both_used = True
                    for eta in SIGNS:
                        self.assertEqual(law(base, eta, seen), law(forced, eta, seen))
        self.assertTrue(both_used)

    def test_group_mixed_derivative_is_one_sixteenth(self):
        # Exact arithmetic modulo x^2=y^2=0; x,y are the sign differences.
        # At rho=0 the derivative of (98) uses g on the initial data only.
        def add(a, b):
            return tuple(x+y for x, y in zip(a, b, strict=True))

        def mul(a, b):
            return tuple(sum(a[i]*b[i ^ m] for i in range(4) if (i & m) == i) for m in range(4))

        def inverse(a):
            c, x, y, xy = a
            return 1/c, -x/c**2, -y/c**2, 2*x*y/c**3-xy/c**2

        def mean(a, b):
            return tuple(t/2 for t in add(a, b))

        def harmonic(a, b):
            return inverse(mean(inverse(a), inverse(b)))

        def u(c, d):
            return harmonic((Q(1), Q(c, 2), Q(), Q()), (Q(1), Q(), Q(d, 2), Q()))

        for c, d in product((-1, 0, 1), repeat=2):
            g = {eta: mean(harmonic(u(1, d), u(c, eta)),
                           harmonic(u(-1, d), u(c, -eta))) for eta in SIGNS}
            gap = tuple(x-y for x, y in zip(inverse(g[-1]), inverse(g[1]), strict=True))
            self.assertEqual(mul(mul(u(c, d), u(c, d)), gap), (0, 0, 0, Q(1, 16)))

    def test_all_group_updates_at_second_order(self):
        # Represent 1+v*x+w*x^2 by (v,w). In (98) each step damps
        # the linear term by 1-pi/2 and adds pi/4 times its squared scale.
        def harmonic(a, b, p=Q(1, 2)):
            return ((1-p)*a[0]+p*b[0], (1-p)*a[1]+p*b[1]-p*(1-p)*(a[0]-b[0])**2)

        pairs = tuple(product((-1, 0, 1), repeat=2))
        for pi in (Q(1, 31), Q(3, 11)):
            data = {(eta, c, d): harmonic((c, 0), (d, 0)) for eta in SIGNS for c, d in pairs}
            for groups in range(1, 8):
                updated = {}
                for (eta, c, d), value in data.items():
                    halves = [harmonic(data[eta, coin, d], data[eta, c, eta*coin]) for coin in SIGNS]
                    updated[eta, c, d] = harmonic(value, tuple(sum(v)/2 for v in zip(*halves, strict=True)), pi)
                data = updated
                for c, d in pairs:
                    self.assertEqual(data[1, c, d][0], (1-pi/2)**groups*Q(c+d, 2))
                    self.assertEqual(data[1, c, d][1]-data[-1, c, d][1],
                                     pi/4*sum((1-pi/2)**(2*k) for k in range(groups)))

    def test_debiased_adaptive_branch_on_a_shared_snapshot(self):
        # A squared Haar difference has diagonal terms. Removing their
        # repeats *before* division is needed for both the mass and output.
        nu = Q(2, 5)
        tau = 1-2*nu
        for x in signs(4):
            true_mass = [Q(1-x[i]*x[i+1], 2) for i in range(2)]
            means = [Q(), Q()]
            mean_output = Q()
            clipped_negative = False
            for values in signs(4):
                weight = math.prod(nu if v != z else 1-nu for v, z in zip(values, x, strict=True))
                masses = [(1-values[i]*values[i+1]/tau**2)/2 for i in range(2)]
                clipped_negative |= min(masses) < 0
                weights = [max(0, t)+Q(1, 2) for t in masses]
                for i in range(2):
                    means[i] += weight*masses[i]
                    p = weights[i]/sum(weights)
                    self.assertGreater(p, 0)
                    response = masses[i]*values[3]/tau
                    mean_output += weight*p*(response/p)
            self.assertTrue(clipped_negative)
            self.assertEqual(means, true_mass)
            self.assertEqual(mean_output, sum(true_mass)*x[3])


class SimultaneousTransverseSampling(unittest.TestCase):
    """Finite dyadic tests of (102)-(113), including one common mask of sampled terms."""

    @staticmethod
    def avg(v, i, y):
        size = len(v) >> i
        start = y//size*size
        return sum(v[start:start+size], Q())/size

    @classmethod
    def detail(cls, v, i, y):
        return cls.avg(v, i+1, y)-(cls.avg(v, i, y) if i else 0)

    @staticmethod
    def subsets(probs):
        for bits in product((0, 1), repeat=len(probs)):
            weight = math.prod(p if bit else 1-p for p, bit in zip(probs, bits, strict=True))
            if weight:
                yield weight, tuple(bit/p for p, bit in zip(probs, bits, strict=True))

    def test_weighted_martingale_on_every_starting_interval(self):
        # The R_i term in (102) uses the measure mu dy. It need not be
        # a martingale under Lebesgue measure. Check both telescoping identities.
        n = 16
        mu = [Q(1+11*(y % 5 == 0), 37) for y in range(n)]
        f = [Q(y*y % 13-6, 19) for y in range(n)]
        for t in range(4):
            for start in range(0, n, n >> t):
                cells = range(start, start+(n >> t))
                energy = Q()
                entropy = 0.
                for i in range(t, 4):
                    for y in cells:
                        m, z = (self.avg(mu, j, y) for j in (i, i+1))
                        a, b = (self.avg(f, j, y) for j in (i, i+1))
                        r, s = a/m, b/z
                        self.assertEqual(b-a, z*(s-r)+r*(z-m))
                        energy += z*(s-r)**2
                        entropy += z*math.log(z)-m*math.log(m)
                m, a = self.avg(mu, t, start), self.avg(f, t, start)
                self.assertEqual(energy, sum(f[y]**2/mu[y] for y in cells)-len(cells)*a*a/m)
                self.assertAlmostEqual(entropy, sum(mu[y]*math.log(mu[y]) for y in cells)
                                       -len(cells)*m*math.log(m), places=13)

    def test_one_subset_all_scales_with_cutoffs_and_saturation(self):
        # L=3 gives the exact multiplier sqrt(1+L)=2.
        weights = [[Q(1+9*(y//2 == b), 40) for y in range(8)] for b in range(3)]
        weights.append([Q(2, 3)]*8)
        tags = [1, 2, 3, 3]
        fields = [[Q(((y >> (3-k))+2*b)**2 % 11-4, 7) for y in range(8)]
                  for b, k in enumerate(tags)]
        cross = Q()
        for y in range(8):
            probs = [min(Q(1), 2*max(self.avg(w, i, y) for i in range(3))) for w in weights]
            self.assertEqual(probs[-1], 1)
            self.assertTrue(all(0 < p < 1 for p in probs[:-1]))
            for op in (self.detail, lambda v, i, z: self.avg(v, i+1, z)):
                rows = [[op(v, i, y) if tags[b] > i else Q() for b, v in enumerate(fields)]
                        for i in range(3)]
                mean, variance = [Q()]*3, [Q()]*3
                for weight, coeff in self.subsets(probs):
                    errors = [sum(c*z for c, z in zip(coeff, row, strict=True))-sum(row) for row in rows]
                    cross += weight*errors[0]*errors[1]
                    for i, err in enumerate(errors):
                        mean[i] += weight*err
                        variance[i] += weight*err**2
                self.assertEqual(mean, [0]*3)
                for i, row in enumerate(rows):
                    exact = sum((1/p-1)*v**2 for p, v in zip(probs, row, strict=True))
                    bound = sum(v**2/(2*self.avg(w, i, y)) for w, v in zip(weights, row, strict=True))
                    self.assertEqual(variance[i], exact)
                    self.assertLessEqual(exact, bound)
        self.assertNotEqual(cross, 0)

    def test_field_expansion_and_guides_at_six_leaves(self):
        # A (2,2) part is reused in the outer (2,4) split. The unknown
        # pair is expanded by scale. Its individual terms must be projected
        # before forming the new weights (108) and the charge (109).
        def split(left, right, i):
            return [self.detail(left, i, y)*self.detail(right, i, y) for y in range(16)]

        def total(terms):
            return [sum(v[y] for v in terms) for y in range(16)]

        def values(k):
            return [Q((y*y+3*y*k+k) % 13-6, 8) for y in range(16)]

        known = [split(values(1), values(2+i), i) for i in range(4)]
        outer = [split(values(7), values(8+i), i) for i in range(4)]
        expanded = []
        full = []
        for i in range(4):
            left = total(known[i+1:])
            right = [split(values(5+i), values(5+i+k), k) for k in range(i+1, 4)]
            full.append(split(left, total(right), i))
            for k, f in enumerate(right, i+1):
                term = split(left, f, i)
                mu = [self.detail(values(5+i), k, y)**2+Q(1, 125) for y in range(16)]
                for y in range(16):
                    m = self.avg(mu, i, y)
                    guide = self.detail(left, i, y)**2*m+Q(1, 125)
                    self.assertLessEqual(term[y]**2/guide, self.detail(f, i, y)**2/m)
                expanded.append((i, term))
        targets = []
        for i in range(4):
            side = total(outer[i+1:])
            true = split(side, total(full[i+1:]), i)
            self.assertEqual(true, split(side, total([f for k, f in expanded if k > i]), i))
            targets.append(sum(true))
        self.assertNotEqual(sum(targets), 0)

    def test_transposed_weights_at_every_lower_cut(self):
        # Once the previous weight is constant on the relevant cube,
        # the transpose acts by multiplication. Split the index sequence at t.
        def series(a, b, left, right):
            return sum(math.prod(Q((2*j+3*i) % 7-2, 5)
                                 for j, i in enumerate(positions, a))
                       for positions in combinations(range(left, right), b-a))

        for end in range(1, 9):
            for t, length in product(range(end+1), range(1, 5)):
                other = sum(series(0, c, 0, t)*series(c, length, t, end) for c in range(1, length+1))
                self.assertEqual(series(0, length, t, end), series(0, length, 0, end)-other)

    def test_correlated_main_errors_and_independent_side_errors(self):
        # The second term of (113) is a sum of conditional variances, while
        # copying the main subset creates nonzero covariance across levels.
        main = [[Q(1, 4), Q(1, 2)], [Q(1, 3), Q(-1, 2)], [Q(1, 5), Q(0)]]
        probs = [Q(1, 3), Q(3, 5)]
        truth = list(map(sum, main))
        side = [Q(2, 3), Q(1, 7), Q(-1, 2)]
        noise = [Q(1, 4), Q(2, 5), Q(1, 3)]
        target = sum(a*b for a, b in zip(side, truth, strict=True))
        mean, err, shared_var, third = [Q()]*4
        for wt, weights in self.subsets(probs):
            b = [sum(v*z for v, z in zip(row, weights, strict=True)) for row in main]
            shared_var += wt*(sum(a*v for a, v in zip(side, b, strict=True))-target)**2
            for coins in signs(3):
                ans = sum((a+c*s)*v for a, c, s, v in zip(side, coins, noise, b, strict=True))
                mean += wt*ans/8
                err += wt*(ans-target)**2/8
            # In the third round choose just one term, omitting zero weights.
            denom = sum(z*z for z in b)
            if denom:
                for a, v in zip(side, b, strict=True):
                    if v:
                        p = v*v/denom
                        third += wt*p*(a*v/p)
        var = [sum((1/p-1)*v*v for p, v in zip(probs, row, strict=True)) for row in main]
        self.assertEqual(mean, target)
        self.assertEqual(third, target)
        self.assertEqual(err, shared_var+sum((z*z+s)*w*w for z, s, w in zip(truth, var, noise, strict=True)))
        self.assertNotEqual(shared_var, sum(s*a*a for s, a in zip(var, side, strict=True)))

    def test_budgets_for_all_sizes_of_the_two_largest_children(self):
        for h in range(8):
            a = 2**h
            for big in range(a, 3*a):
                for small in range(a, min(big, 4*a-1-big)+1):
                    n = big+small
                    if n < 3*a:
                        self.assertLess(big, 2*a)
                        if h:
                            self.assertLess(small, 3*(a//2))
                        else:
                            self.assertEqual(small, 1)
                    if big >= 2*a:
                        self.assertLess(big, 3*a)
                        self.assertLess(small, 2*a)
                        self.assertGreater(big+small+a, 4*a-1)
                        if n <= 4*a-2:
                            self.assertLessEqual(small, 4*(a//2)-2)
            for j in range(max(2, 2*a-1), 4*a-1):
                self.assertEqual((j+1).bit_length()-2, h)
        self.assertEqual([(j+1).bit_length()-2 for j in range(2, 16)], [0]+[1]*4+[2]*8+[3])


class GroupedSectionProfiles(unittest.TestCase):
    """Algebra and ordered tree cases in (114)-(124); no continuum limit is tested."""

    def test_two_generations_of_counts_with_shared_children(self):
        # These bounded laws match the first two Poisson moments exactly.
        # The parent can have zero output despite two nonzero refinements.
        laws = {Q(1, 2): [(0, Q(5, 8)), (1, Q(1, 4)), (2, Q(1, 8))],
                Q(2): [(0, Q(1, 3)), (3, Q(2, 3))]}
        for rate, law in laws.items():
            self.assertEqual(sum(w for n, w in law), 1)
            self.assertEqual(sum(w*n for n, w in law), rate)
            self.assertEqual(sum(w*(n-rate)**2 for n, w in law), rate)
        vectors = [(2, 3), (-2, 5)]
        for rate, family in laws.items():
            rates = [rate/2, 2*rate]
            # For one parent, the same two sampled counts feed *both* levels.
            replicas = []
            for (a, pa), (b, pb) in product(laws[Q(1, 2)], laws[Q(2)]):
                replicas.append((pa*pb, a, b))
            first, second, counts = [Q(), Q()], [[Q(), Q()], [Q(), Q()]], [Q(), Q()]
            for n, pn in family:
                for group in product(replicas, repeat=n):
                    prob = pn*math.prod(row[0] for row in group)
                    nums = [sum(row[k+1] for row in group) for k in range(2)]
                    z = [sum(nums[k]*vectors[k][i]/rates[k] for k in range(2)) for i in range(2)]
                    for i in range(2):
                        first[i] += prob*z[i]
                        counts[i] += prob*nums[i]
                        for j in range(2):
                            second[i][j] += prob*z[i]*z[j]
            self.assertEqual(first, [0, 8])
            self.assertEqual(counts, rates)
            for i, j in product(range(2), repeat=2):
                expected = first[i]*first[j]/rate+sum(v[i]*v[j]/r for v, r in zip(vectors, rates, strict=True))
                self.assertEqual(second[i][j]-first[i]*first[j], expected)

    def test_grouped_fields_with_multiple_tags_and_two_edges(self):
        avg = SimultaneousTransverseSampling.avg
        detail = SimultaneousTransverseSampling.detail
        mu = [Q(1+8*(y in (1, 6)), 37) for y in range(16)]
        fields = [[Q((y >> (4-k)) % 5-1, k+2) for y in range(16)] for k in range(5)]
        other = [Q((y*y+3*y) % 11-5, 11) for y in range(16)]
        full = [sum(vals) for vals in zip(*fields, strict=True)]
        for y in range(16):
            max_mu = max(avg(mu, i, y) for i in range(5))
            terms, first, second = [], Q(), Q()
            for i in range(4):
                tail = [sum(vals[i+1:]) for vals in zip(*fields, strict=True)]
                f = [detail(tail, i, z) for z in range(16)]
                if i:
                    self.assertEqual(f[y], detail(full, i, y))
                g = [detail(other, i, z) for z in range(16)]
                term = avg([a*b for a, b in zip(f, g, strict=True)], i, y)
                m = avg(mu, i, y)
                e = avg([z*z for z in f], i, y)/m
                p = avg([z*z for z in g], i, y)
                # Unguided (118), guided (119), and the zero-guide branch.
                self.assertLessEqual(term*term/m, e*p)
                if e:
                    self.assertLessEqual(term*term/e, m*p)
                else:
                    self.assertEqual(term, 0)
                first += e
                second += p
                terms.append(abs(term))
            self.assertLessEqual(sum(terms)**2/max_mu, first*second)

    def test_level_selection_with_a_common_random_edge(self):
        # Independent side errors are made before selection. Conditioning on
        # the common main observation leaves them unbiased, even at p=0 or 1.
        means = (Q(2, 5), Q(-3, 7), Q(3, 4))
        main = [(Q(0), Q(1, 2), Q(2)), (Q(3, 2), Q(-1, 4), Q(0))]
        noises = [Q(1, 3), Q(1, 6), Q(3, 5)]
        for b in main:
            probs = [min(Q(1), x*x) for x in b]
            truth = sum(x*y for x, y in zip(b, means, strict=True))
            mean = err = cost = Q()
            for signs_a, flags in product(signs(3), product((0, 1), repeat=3)):
                prob = math.prod(p if f else 1-p for p, f in zip(probs, flags, strict=True))/8
                if not prob:
                    continue
                z = sum(b[i]*(means[i]+signs_a[i]*noises[i])/probs[i] for i in range(3) if flags[i])
                mean += prob*z
                err += prob*(z-truth)**2
                cost += prob*sum(flags)
            self.assertEqual(mean, truth)
            self.assertEqual(cost, sum(probs))
            self.assertEqual(err, sum(x*x*((a*a+w*w)/p-a*a)
                                      for x, a, w, p in zip(b, means, noises, probs, strict=True) if p))
            self.assertLessEqual(err, sum((1+x*x)*(a*a+w*w)
                                          for x, a, w in zip(b, means, noises, strict=True)))

    def test_four_refinements_by_conditional_count_moments(self):
        # Propagate the actual mixed moments of the counts, including
        # siblings that share a random number of parents. The empty prefix
        # has one deterministic copy. Some refinements have a single child.
        rates = {"": Q(1)}
        first, second = {"": Q(1)}, {("", ""): Q(1)}
        layers = [("a", "b"), ("ax", "ay", "bx"), ("ax1", "ay1", "bx1", "bx2"),
                  ("ax1i", "ax1j", "ay1i", "bx1i", "bx2i")]
        for step, nodes in enumerate(layers):
            ratio = {b: Q(i+1, 2) if step % 2 == 0 else Q(5, i+1) for i, b in enumerate(nodes)}
            rates.update({b: rates[b[:-1]]*ratio[b] for b in nodes})
            first = {b: first[b[:-1]]*ratio[b] for b in nodes}
            second = {(a, b): second[a[:-1], b[:-1]]*ratio[a]*ratio[b]+(first[a] if a == b else 0)
                      for a, b in product(nodes, repeat=2)}
        leaves = dict(zip(layers[-1], (3, -3, 5, -7, 4), strict=True))
        mean = sum(first[a]*v/rates[a] for a, v in leaves.items())
        square = sum(second[a, b]*leaves[a]*leaves[b]/(rates[a]*rates[b])
                     for a, b in product(leaves, repeat=2))
        by_layer = sum(sum(z for key, z in leaves.items() if key.startswith(b))**2/rates[b]
                       for layer in layers for b in layer)
        self.assertEqual(mean, sum(leaves.values()))
        self.assertEqual(square-mean**2, by_layer)

    def test_shared_first_order_and_independent_continuations(self):
        # The first-stage variance must survive averaging the continuations.
        early = [(Q(1, 4), Q(-2), Q(3, 2)), (Q(3, 4), Q(5), Q(2, 3))]
        target = sum(p*x for p, x, _ in early)
        between = sum(p*(x-target)**2 for p, x, _ in early)
        within = sum(p*y*y for p, _, y in early)
        for z in (1, 2, 5):
            err = sum(p*(x+y*Q(sum(e), z)-target)**2 for p, x, y in early
                      for e in signs(z))/2**z
            self.assertEqual(err, between+within/z)

    @staticmethod
    def splits(n):
        for cut in range(1, 1 << (n-1)):
            ends = [0]+[i+1 for i in range(n-1) if cut >> i & 1]+[n]
            yield tuple(j-i for i, j in pairwise(ends))

    @staticmethod
    def capacity(profile):
        word = profile.strip("-")
        if set(word) == {"S"}:
            return len(word)
        return {"D": 3, "SG": 3, "DS": 5, "SSD": 5, "DG": 6,
                "DDS": 7, "DSD": 7, "SSDD": 7, "DGD": 9, "DDGD": 11}[word]

    def check_join(self, parts, out, main, opened, primary, others):
        # A dash means idle, opened is the first round with an explicit
        # parent index. A newly completed edge can guide only the NEXT round.
        children = [primary if i == main else others(n) for i, n in enumerate(parts)]
        for n, profile in zip(parts, children, strict=True):
            self.assertEqual(len(profile), len(out))
            self.assertLessEqual(n, self.capacity(profile))
        for t, letter in enumerate(out):
            active = [p[t] for p in children]
            if t+1 < opened:
                # (120). Only first, deterministic orders can be replicated.
                for i, word in enumerate(children):
                    if i != main and word[t] != "-":
                        self.assertEqual(word[t], "S")
                        self.assertEqual(word[:t], "-"*t)
                expensive = any(c != "-" and i != main for i, c in enumerate(active))
                cost = int(expensive or active[main] == "D")
                weight = int(active[main] == "G")
            else:
                known = any(not word[t:].strip("-") for word in (children[0], children[-1]))
                # (118) costs one power; (119) saves it when an edge is done.
                weight = int(not known)+active.count("G")
                cost = int("D" in active)
            self.assertLessEqual(weight, int(letter == "G"), (parts, children, out, t))
            self.assertLessEqual(cost, int(letter == "D"), (parts, children, out, t))

    def test_group_profiles_at_every_ordered_split(self):
        # Verify the inductive calls and both resources separately in (122).
        for n in range(2, 14):
            for p in self.splits(n):
                base = p.index(max(p))
                edge = (0, len(p)-1)
                small, big = sorted(edge, key=p.__getitem__)
                if n <= 3:
                    self.check_join(p, "SG", base, 2, "SS", lambda k: "-S")
                if sum(x >= 2 for x in p) < 2:
                    continue  # (120) with side leaves read in a D round
                if n <= 5:
                    self.check_join(p, "DS", big, 2, "D-", lambda k: "SS")
                    self.check_join(p, "SSD", small, 3, "SS-", lambda k: "--D")
                if n <= 6:
                    if p == (3, 3):
                        self.check_join(p, "DG", 0, 2, "D-", lambda k: "SG")
                    else:
                        self.check_join(p, "DG", base, 2, "DS", lambda k: "SS")
                if n <= 7:
                    self.check_join(p, "DDS", small, 2, "D--", lambda k: "-DS")
                    self.check_join(p, "DSD", small, 2, "D--", lambda k: "SSD")
                    if p[small] <= 2:
                        self.check_join(p, "SSDD", small, 3, "SS--", lambda k: "--DS")
                    else:
                        self.check_join(p, "SSDD", big, 4, "SSD-", lambda k: "---D")
                if n <= 9:
                    if max(p) <= 5:
                        self.check_join(p, "DGD", 0, 2, "DS-", lambda k: "SSD")
                    elif max(p) == 6:
                        self.check_join(p, "DGD", base, 3, "DG-", lambda k: "S--" if k == 1 else "--D")
                    else:
                        self.check_join(p, "DGD", base, 2, "DSD", lambda k: "SS-")
                if n <= 11:
                    if p[small] <= 3:
                        self.check_join(p, "DDGD", small, 2, "D---", lambda k: "-DGD" if k > 5 else "-DS-")
                    else:
                        self.check_join(p, "DDGD", big, 3, "DDS-", lambda k: "-SSD")
                if p[small] <= 3:
                    self.check_join(p, "DDDGD", small, 2, "D----",
                                    lambda k: "-DDGD" if k > 7 else ("-DDS-" if k > 5 else "-DS--"))
                else:
                    self.check_join(p, "DGDDG", big, 4, "DGD--", lambda k: "---DG" if k == 6 else "---DS")

    def test_scalar_orders_in_three_to_five_rounds(self):
        # Use separate samplers at the first fork. Only an edge can trigger
        # (123), and all preliminary side stages must have small total cost.
        counts = [0, 1]
        observed = set()
        for n in range(2, 16):
            counts.append(sum(math.prod(counts[k] for k in p) for p in self.splits(n)))
            for p in self.splits(n):
                if sum(k >= 2 for k in p) < 2:
                    continue
                small, big = sorted((0, len(p)-1), key=p.__getitem__)
                for r, limit in ((3, 10), (4, 13), (5, 15)):
                    if n > limit:
                        continue
                    if sum(k > r for k in p) <= 1:
                        self.assertLessEqual(max(p), {3: 9, 4: 11, 5: 13}[r])
                        observed.add((r, r))
                        continue
                    if r == 3:
                        i, early, side = big, "DG", "SSD"
                    elif r == 4:
                        i, early, side = (big, "DGD", "-SSD") if max(p) == 8 else (small, "DG", "SSDD")
                    else:
                        i, early, side = (small, "DG", "--DGD") if p[small] <= 6 else (big, "DGD", "-SSDD")
                    self.assertEqual(len(side), r)
                    self.assertLessEqual(set(side[:len(early)]), {"S", "-"})
                    self.assertLessEqual(p[i], self.capacity(early))
                    self.assertLessEqual(max(p[:i]+p[i+1:]), self.capacity(side))
                    observed.add((r, len(early)))
        self.assertEqual(counts[6:11], [197, 903, 4279, 20793, 103049])
        self.assertEqual(counts[15], 372693519)
        self.assertEqual(observed, {(3, 2), (3, 3), (4, 2), (4, 3), (4, 4), (5, 2), (5, 3), (5, 5)})


@cache
def binary_shapes(n):
    """Unordered children; both orientations are allowed independently in (126)."""
    if n == 1:
        return ((),)
    return tuple((a, b) for k in range(1, n//2+1) for a in binary_shapes(k)
                 for b in binary_shapes(n-k) if 2*k < n or a <= b)


@cache
def admits_slots(tree, profile):
    if not tree:
        return any(profile)
    for i in range(1, len(profile)+1):
        prefix = profile[:i]
        reduced = tuple(max(0, v-1) for v in prefix)+profile[i:]
        for a, b in (tree, tree[::-1]):
            if admits_slots(a, prefix) and admits_slots(b, reduced):
                return True
    return False


def first_schedule_obstructions(profiles, limit):
    """Return the first failures of (126) up to `limit` leaves, over all shapes.

    At equal leaf counts a smaller set of allowed profiles is harder under
    either orientation of any join. Keep only the minimal sets, encoded by
    bits in the finite family closed under both child operations. Zeros can
    be deleted since they cannot occur as leaf labels.
    """
    def cuts(profile):
        for t in range(1, len(profile)+1):
            prefix = profile[:t]
            yield prefix, tuple(i-1 for i in prefix if i > 1)+profile[t:]

    normalized = {p: tuple(x for x in p if x) for p in profiles}
    requested = set(normalized.values())
    family = {()}
    pending = list(requested)
    while pending:
        profile = pending.pop()
        if profile not in family:
            family.add(profile)
            pending.extend(child for pair in cuts(profile) for child in pair)
    bits = {p: 1 << i for i, p in enumerate(sorted(family))}
    tests = [(bits[p], [(bits[x], bits[y]) for x, y in cuts(p)]) for p in bits if p]

    def merge(a, b):
        return sum(bit for bit, pairs in tests if any(a & x and b & y or a & y and b & x for x, y in pairs))

    by_size = [[], [sum(bits.values())-bits[()]]]
    result = {(): 1} if () in requested else {}
    for n in range(2, limit+1):
        possible = {merge(a, b) for k in range(1, n//2+1) for a in by_size[k] for b in by_size[n-k]}
        minimal = [a for a in possible if not any(b != a and b & a == b for b in possible)]
        by_size.append(minimal)
        for p in requested-result.keys():
            if any(not a & bits[p] for a in minimal):
                result[p] = n
        if len(result) == len(requested):
            break
    return {p: result[q] for p, q in normalized.items() if q in result}


class SectionSchedule(unittest.TestCase):
    """A schedule is only a necessary condition in the statistical model."""

    def test_literal_leaf_labels_against_recursion(self):
        # Compute the simultaneous charges from the definition, without
        # recursing on budgets. Store the minimum profile of each layout.
        @cache
        def layouts(tree, r):
            if not tree:
                return tuple((i,) for i in range(1, r+1))
            answer = set()
            for a, b in (tree, tree[::-1]):
                for x, y in product(layouts(a, r), layouts(b, r)):
                    last = max(t % (r+1) for t in x)
                    answer.add(x+tuple(v+(r+1)*(v % (r+1) <= last) for v in y))
            return tuple(answer)

        for r in (1, 2, 3):
            for n in range(1, 6):
                for tree in binary_shapes(n):
                    required = set()
                    for row in layouts(tree, r):
                        needs = [0]*r
                        for v in row:
                            charge, t = divmod(v, r+1)
                            needs[t-1] = max(needs[t-1], charge+1)
                        required.add(tuple(needs))
                    for profile in product(range(4), repeat=r):
                        literal = any(all(u <= v for u, v in zip(req, profile, strict=True)) for req in required)
                        self.assertEqual(literal, admits_slots(tree, profile))

    def test_first_obstructions_in_binary_shapes(self):
        first = {}
        for n in range(1, 17):
            for r in (1, 2, 3, 4, 5):
                if r not in first:
                    failures = sum(not admits_slots(t, (2,)*r) for t in binary_shapes(n))
                    if failures:
                        first[r] = n, failures
        self.assertEqual(first, {1: (4, 1), 2: (7, 1), 3: (11, 2), 4: (14, 2), 5: (16, 1)})
        self.assertEqual(len(binary_shapes(14)), 2179)
        self.assertEqual(len(binary_shapes(16)), 10905)
        two = ((), ())
        seven = (((), two), (two, two))
        self.assertFalse(admits_slots(seven, (1, 1, 1, 2)))
        self.assertFalse(admits_slots((seven, seven), (2,)*4))
        self.assertTrue(admits_slots((seven, seven), (2,)*5))
        four = (two, two)
        eight = (four, four)
        self.assertFalse(admits_slots(eight, (1, 1, 1, 2, 2)))
        self.assertFalse(admits_slots((eight, eight), (2,)*5))
        self.assertTrue(admits_slots((eight, eight), (2,)*6))

    def test_one_small_first_round(self):
        for r, cutoff in ((2, 4), (3, 7), (4, 11), (5, 14)):
            profile = (1,)+(2,)*(r-1)
            self.assertTrue(all(admits_slots(t, profile) for n in range(1, cutoff)
                                for t in binary_shapes(n)))
            self.assertTrue(any(not admits_slots(t, profile) for t in binary_shapes(cutoff)))

    def test_profile_compression_against_all_small_shapes(self):
        profiles = [b for r in range(1, 5) for b in product((1, 2, 3), repeat=r)]
        profiles += [(), (0,), (0, 0), (1, 0, 2), (0, 2, 0, 1), (0, 1, 2, 0)]
        literal = {}
        for b in profiles:
            for n in range(1, 10):
                if any(not admits_slots(t, b) for t in binary_shapes(n)):
                    literal[b] = n
                    break
        self.assertEqual(first_schedule_obstructions(profiles, 9), literal)

    def test_longer_uniform_schedules_only(self):
        # These are binary obstructions; the code does not infer estimators.
        orders = (4, 7, 11, 14, 16, 22, 25, 28, 30, 38, 41, 44)
        profiles = {(2,)*r: n for r, n in enumerate(orders, 1)}
        self.assertEqual(first_schedule_obstructions(profiles, max(orders)), profiles)

    def test_charges_and_prefix_coverage_for_arbitrary_budgets(self):
        for r in range(1, 5):
            for profile in product(range(4), repeat=r):
                for t in range(1, r+1):
                    decremented = tuple(max(0, v-1) for v in profile)
                    future = decremented[:t]+profile[t:]
                    for tree in binary_shapes(4):
                        if not admits_slots(tree, decremented):
                            self.assertFalse(admits_slots(tree, decremented[:t]))
                    for i in range(r):
                        if i >= t:
                            self.assertEqual(future[i], profile[i])
                        else:
                            self.assertEqual(future[i], decremented[i])
                            self.assertGreaterEqual(future[i]+1, profile[i])

    def test_per_round_capacity_of_the_complete_tree(self):
        def capacity(depth, allowance):
            if not allowance:
                return 0
            if not depth:
                return 1
            return capacity(depth-1, allowance)+capacity(depth-1, allowance-1)

        for depth, h in product(range(10), range(1, 7)):
            self.assertEqual(capacity(depth, h), sum(math.comb(depth, i) for i in range(h)))
        for d, r, h in [(7, 15, 2), (12, 50, 3)]:
            self.assertGreater(2**d, r*capacity(d, h))


class LateSectionBudget(unittest.TestCase):
    """One large final round, (130)-(132); budgets of earlier rounds are cumulative."""

    @staticmethod
    def early(n, h):
        chunks = max(1, n // (1 << h))
        return n-(n+chunks-1)//chunks

    def test_literal_schedule_cutoffs(self):
        for h in range(4):
            for n in range(1, 11):
                k = self.early(n, h)
                profile = (1,)*k+(h+1,)
                self.assertTrue(all(admits_slots(t, profile) for t in binary_shapes(n)))
                if k:
                    self.assertTrue(any(not admits_slots(t, profile[1:]) for t in binary_shapes(n)))

    def test_extremal_number_by_all_attainable_pairs(self):
        # A shape is summarized by its least single-round allowance and
        # least prefix length. At a join either one subtree ends early,
        # or a whole subtree can fit in the reduced final allowance.
        for h in range(6):
            pairs = [set(), {(1, 0)}]
            for n in range(2, 65):
                current = set()
                for a in range(1, n//2+1):
                    b = n-a
                    for (pa, ka), (pb, kb) in product(pairs[a], pairs[b]):
                        need = min(a+kb, b+ka)
                        if pa <= h:
                            need = min(need, kb)
                        if pb <= h:
                            need = min(need, ka)
                        current.add((max(pa, pb)+int(pa == pb), need))
                pairs.append(current)
                self.assertEqual(max(k for _, k in current), self.early(n, h), (n, h))

    def test_balanced_chunks_give_actual_forbidden_trees(self):
        def join(trees):
            if len(trees) == 1:
                return trees[0]
            i = len(trees)//2
            return join(trees[:i]), join(trees[i:])

        for h in (1, 2, 3):
            a = 1 << h
            for n in range(2*a, 2*a+10):
                pieces = n//a
                trees = []
                for i in range(pieces):
                    t = join([()]*a)
                    for _ in range(n//pieces+int(i < n % pieces)-a):
                        t = (), t
                    trees.append(t)
                profile = (1,)*self.early(n, h)+(h+1,)
                tree = join(trees)
                self.assertFalse(admits_slots(tree, profile[1:]))
                self.assertTrue(admits_slots(tree, profile))

    def test_ordered_joins_and_last_index_choice(self):
        for n in range(2, 17):
            for p in GroupedSectionProfiles.splits(n):
                for h in range(1, n.bit_length()-1):
                    a = 1 << h
                    k = self.early(n, h)
                    main = p.index(max(p))
                    if sum(x >= a for x in p) < 2:
                        self.assertLessEqual(self.early(p[main], h), k)
                        self.assertTrue(all(x < a for i, x in enumerate(p) if i != main))
                        continue
                    edges = (0, len(p)-1)
                    chosen = next((i for i in edges if sum(x >= a for j, x in enumerate(p) if i != j) >= 2),
                                  min(edges, key=lambda i: p[i]-self.early(p[i], h)))
                    largest = max(x for i, x in enumerate(p) if i != chosen)
                    self.assertLessEqual(p[chosen]+self.early(largest, h), k, (p, h))
                    if n <= 3*a:
                        guide = main if max(p) == 2*a else min(edges, key=p.__getitem__)
                        self.assertIn(guide, edges)
                        self.assertLessEqual(p[guide], k)
                        self.assertTrue(all(x < 2*a for i, x in enumerate(p) if i != guide))

    def test_preliminary_round_table_and_plateaux(self):
        for h, row in ((1, [3, 3, 5, 5, 7, 7, 9, 9, 11, 11]),
                       (2, [7, 7, 7, 7, 9, 11, 11, 11, 13, 14])):
            for k, last in enumerate(row):
                self.assertLessEqual(self.early(last, h), k)
                self.assertGreater(self.early(last+1, h), k)
        for k in range(100):
            last = 3+2*(k//2)
            self.assertLessEqual(self.early(last, 1), k)
            self.assertGreater(self.early(last+1, 1), k)
        for h in range(1, 10):
            a = 1 << h
            self.assertEqual([self.early(n, h) for n in range(2*a-1, 2*a+3)], [0, a, a, a+1 if a > 2 else 4])


class TwoFinalRounds(unittest.TestCase):
    """The modular obstruction, upper joins and the exceptional cell of Theorem 17."""

    @staticmethod
    def early(n):
        return 0 if n <= 6 else n-5+int(n % 4 == 0)

    def test_modular_groups(self):
        pair = (), ()
        four = pair, pair
        seven = ((), pair), four
        self.assertFalse(admits_slots(seven, (1, 2, 2)))
        for n in range(7, 27):
            count, r = divmod(n, 4)
            groups = [four]*count
            if r == 3:
                groups[0] = seven
            else:
                for i in range(r):
                    groups[i] = (), four
            t = groups[0]
            for child in groups[1:]:
                t = t, child
            p = (1,)*self.early(n)+(2, 2)
            self.assertFalse(admits_slots(t, p[1:]))
            self.assertTrue(admits_slots(t, p))

    def test_cutoffs_and_plateaux(self):
        rows = [[3], [6, 3], [10, 6, 5], [13, 10, 7, 5], [15, 13, 11, 7, 7]]
        target = {(1,)*k+(2,)*(r-k): last+1 for r, row in enumerate(rows, 1)
                  for k, last in enumerate(row)}
        for k in range(17):
            last = 6 if k < 2 else k+5-int(k % 4 == 3)
            self.assertLessEqual(self.early(last), k)
            self.assertGreater(self.early(last+1), k)
            target[(1,)*k+(2, 2)] = last+1
        self.assertEqual(first_schedule_obstructions(target, 22), target)

    def test_all_branches_in_133_134(self):
        cases = set()
        for n in range(6, 17):
            for p in GroupedSectionProfiles.splits(n):
                small, big = sorted((0, len(p)-1), key=p.__getitem__)
                s = p[small]
                # Auxiliary S^(n-3)DS, where all remaining DS steps are parallel.
                self.assertLessEqual(s, n-3)
                self.assertTrue(all(max(0, z-3) <= n-3-s for i, z in enumerate(p) if i != small))
                if n < 8 or sum(x >= 2 for x in p) < 2:
                    continue
                if len(p) == 2 and s >= 4 and n % 4 and p[big] % 4 == 0:
                    small, big = big, small
                s = p[small]
                rest = list(p)
                rest.pop(small)
                x = max(rest)
                left = self.early(n)-s
                if self.early(x) <= left:
                    if x >= 6:
                        rest.remove(x)
                        self.assertLessEqual(sum(rest), left)
                    continue
                self.assertEqual(len(p), 2)
                self.assertIn(s, (2, 3))
                self.assertGreaterEqual(x, 8)
                self.assertEqual(x % 4, 0)
                need = x-3 if s == 2 else LateSectionBudget.early(x, 1)
                self.assertEqual(self.early(n), need)
                cases.add(s)
        self.assertEqual(cases, {2, 3})

    def test_five_rounds_two_preliminary(self):
        four = ((), ()), ((), ())
        self.assertFalse(admits_slots((four, (four, four)), (1, 1, 2, 2, 2)))
        cases = set()
        for n in range(2, 12):
            for p in GroupedSectionProfiles.splits(n):
                if sum(x >= 2 for x in p) < 2:
                    continue
                main = p.index(max(p))
                rest = p[:main]+p[main+1:]
                if max(rest) <= 3:
                    self.assertLessEqual(max(p), 9)
                    cases.add("all")
                elif max(p) == 7:
                    self.assertEqual(rest, (4,))
                    cases.add("7+4")
                elif max(p) == 6 and main not in (0, len(p)-1):
                    self.assertEqual(sorted(rest), [1, 4])
                    cases.add("inside")
                else:
                    guide = main if max(p) == 6 else 0
                    self.assertIn(guide, (0, len(p)-1))
                    self.assertLessEqual(p[guide], 6)
                    self.assertLessEqual(max(p[:guide]+p[guide+1:]), 5)
                    cases.add("guided")
        self.assertEqual(cases, {"all", "7+4", "inside", "guided"})


class CumulativeSectionBudgets(unittest.TestCase):
    """Checks of the finite trees, resource exponents and embedded active stripes."""

    def test_balanced_and_pascal_witnesses(self):
        complete = pascal = ()
        for h in range(1, 10):
            complete = complete, complete
            pascal = pascal, complete
            for b in ((h,), (h-1, h), (max(0, h-2), h-1, h)):
                self.assertFalse(admits_slots(complete, b))
            self.assertFalse(admits_slots(pascal, (h, h)))
            self.assertFalse(admits_slots(pascal, (h-1, h-1, h)))
            self.assertFalse(admits_slots((complete, complete), (h-1, h, h+1)))
            self.assertTrue(admits_slots((complete, complete), (h, h, h+1)))
            self.assertFalse(admits_slots((pascal, pascal), (h, h, h+1)))
            self.assertTrue(admits_slots((pascal, pascal), (h, h+1, h+1)))

    def test_sparse_columns_misses_and_exact_harmonic_gap(self):
        # Up to the first hit, the adaptive positions are the background transcript.
        for q in (3, 5, 7):
            period = 3*q
            active = {0, 1}
            for positions in ((1,), (1, 1, 2), (0, 3, 8, 10)):
                hits = sum(any((p-s) % period in active for p in positions) for s in range(period))
                self.assertLessEqual(Q(hits, period), Q(len(positions), q))
            gamma = Q(1, q)
            u, v, base = Q(4, 5), Q(7, 6), Q(9, 8)
            f, g = (1/(gamma/z+(1-gamma)/base) for z in (u, v))
            self.assertEqual(f-g, gamma*f*g*(u-v)/(u*v))

    def test_ordered_large_children_and_recursion(self):
        # Only sizes of large children, the two ends and the sum of all
        # other small children are used. Check every ordered split at h=1,2.
        for h in (1, 2):
            a = 1 << h
            for n in range(2*a, 4*a-1):
                for p in GroupedSectionProfiles.splits(n):
                    large = sorted((x for x in p if x >= a), reverse=True)
                    if len(large) < 2:
                        continue
                    x, y = large[:2]
                    if n <= 3*a-2:
                        self.assertLessEqual(x, 2*a-2)
                    if x < 2*a:
                        if n <= 4*a-3:
                            self.assertLessEqual(min(p[0], p[-1]), 2*a-2)
                    else:
                        self.assertEqual(len(large), 2)
                        self.assertLessEqual(x, 3*a-2)
                        self.assertLessEqual(y, 2*a-2)
                        if n <= 4*a-3:
                            self.assertGreater(h, 1)
                            self.assertLessEqual(x, 3*a-3)
                            self.assertLessEqual(y, 4*(a//2)-3)

    def test_virtual_refinements_and_copied_costs(self):
        # (v,w) are separate exponents for the mass and individual reads.
        # Orders made before the parent index opens are inherited.
        profiles = {(0, 0)}
        for h in range(1, 9):
            profiles = {(0, h), (0, h-1)} | {(v+1, w) for v, w in profiles}
            self.assertTrue(all(v+w <= h for v, w in profiles))
            self.assertIn((h, 0), profiles)
            self.assertGreater(h+h, h)
        # Assign the second list separately to each descendant; count the
        # first list once even for parents with no surviving descendants.
        for parents in ((0, 1, 2), (4, 1, 1), (0, 0)):
            orders = {(0, i) for i in range(len(parents))}
            orders |= {(1, i, j) for i, count in enumerate(parents) for j in range(count)}
            self.assertEqual(len(orders), len(parents)+sum(parents))

    def test_staircase_obstruction_at_every_deadline(self):
        hard, complete = ((), ((), ())), ((), ())
        for h in range(9):
            b = (1,)+tuple(range(1, h+2))
            self.assertFalse(admits_slots(hard, b))
            self.assertTrue(admits_slots(complete, b))
            for i in range(h+2):
                less = b[:i]+(b[i]-1,)+b[i+1:]
                self.assertFalse(admits_slots(complete, less), (h, i))
            hard, complete = (hard, hard), (complete, complete)

    def test_exact_extremal_orders_by_finite_profile_closure(self):
        targets = {}
        for h in range(1, 5):
            a = 1 << h
            targets[h, h, h+1] = 4*a-2
            targets[tuple(x for x in (h-1, h, h+1) if x)] = 2*a
            b = (1,)+tuple(range(1, h+2))
            targets[b] = 3*a
            for i in range(h+2):
                reduced = tuple(x for x in b[:i]+(b[i]-1,)+b[i+1:] if x)
                targets[reduced] = 2*a
        self.assertEqual(first_schedule_obstructions(targets, 62), targets)

    def test_staircase_joins_including_the_lower_final_cap(self):
        for h in range(1, 8):
            a = 1 << h
            # At the ordinary fork the smaller edge fits in the prefix.
            for n in range(2*a, 3*a):
                self.assertLess(n//2, 3*a//2)
                self.assertLess(n-a, 2*a)
            # At the restricted final cap, an interior large child forces
            # a small edge, possibly with further internal children.
            half = a//2
            for n in range(2*half, 4*half):
                self.assertLess(n-half, 3*half)
                for x in range(2*half, n-half+1):
                    self.assertLess(n-x, 2*half)
                    if n-x >= 2:
                        self.assertGreaterEqual(h, 2)
                        self.assertLess((n-x)//2, half)
                        self.assertLessEqual(x, 4*half-2)


class CompensationByEarlyRounds(unittest.TestCase):
    """The two thresholds (140)-(143), including the two levels of indices."""

    @staticmethod
    def profile(k, h, s=0):
        return (1,)*k+tuple(l+1-(l == s) for l in range(1, h+1))

    def test_explicit_obstructions_before_and_after_doubling(self):
        full = [()]
        pascal = [()]
        for _ in range(7):
            full.append((full[-1], full[-1]))
            pascal.append((pascal[-1], full[-1]))
        for h in range(1, 6):
            a = 1 << h
            plateau = full[h], full[h+1]
            self.assertFalse(admits_slots(full[h+1], self.profile(a+1, h-1)))
            self.assertTrue(admits_slots(full[h+1], self.profile(a+2, h-1)))
            self.assertFalse(admits_slots(plateau, self.profile(a+1, h)))
            self.assertTrue(admits_slots(plateau, self.profile(a+2, h)))
            self.assertFalse(admits_slots(plateau, self.profile(a+2, h, h)))
            self.assertFalse(admits_slots(pascal[h], tuple(range(1, h+1))+(h,)))
            for s in range(1, h+1):
                start = 2+(1 << (s-1))
                end = 2+(1 << s)
                witness = full[s+1], pascal[s-1]
                count = 3*(1 << s)-1
                for _ in range(h-s):
                    witness = witness, witness
                    count *= 2
                self.assertEqual(count, 3*a-(1 << (h-s)))
                for t, k in ((full[h+1], start), (witness, end)):
                    self.assertFalse(admits_slots(t, self.profile(k-1, h, s)))
                    self.assertTrue(admits_slots(t, self.profile(k, h, s)))

    def test_both_thresholds_by_closure_without_witnesses(self):
        for h in range(1, 5):
            a = 1 << h
            probes = [self.profile(k, h) for k in (2, a+1, a+2)]
            for s in range(1, h+1):
                for extra in (1 << (s-1), 1 << s):
                    probes.extend(self.profile(extra+i, h, s) for i in (1, 2))
            first = first_schedule_obstructions(probes, 3*a)
            for k in (2, a+1):
                self.assertEqual(first[self.profile(k, h)], 3*a)
            self.assertNotIn(self.profile(a+2, h), first)
            for s in range(1, h+1):
                extra = 1 << (s-1)
                self.assertEqual(first[self.profile(extra+1, h, s)], 2*a)
                self.assertGreater(first[self.profile(extra+2, h, s)], 2*a)
                self.assertLessEqual(first[self.profile(2*extra+1, h, s)], 3*a-(1 << (h-s)))
                self.assertEqual(first[self.profile(2*extra+2, h, s)], 3*a)

    def test_every_ordered_split_in_the_prefix_lemma(self):
        for n in range(2, 15):
            for parts in GroupedSectionProfiles.splits(n):
                s = min(parts[0], parts[-1])
                for l in range(1, 4):
                    c = 1 << l
                    if sum(z >= c for z in parts) < 2:
                        continue
                    k = n-2*c+2  # least k covered by (143)
                    if s <= k:
                        self.assertLessEqual(max(parts), k-s+2*c-2)
                    else:
                        self.assertLessEqual(s, k+c-2)
                        self.assertLess(max(parts), 2*c)

    @staticmethod
    @cache
    def forks(c, n):
        # At a fork only the sizes >= c and the presence of a small part
        # at each end matter. Enumerate the ordered large children and
        # distribute the total of the small ones, allowing several inside.
        out = set()

        def add(large, left):
            if len(large) >= 2:
                for u, v in product(range(min(left+1, c)), repeat=2):
                    if u+v <= left:
                        out.add(((u,) if u else ())+large+((v,) if v else ()))
            for x in range(c, left+1):
                add(large+(x,), left-x)

        add((), n)
        return sorted(out)

    def test_small_fork_reduction_covers_all_arities(self):
        c = 2

        def reduce_sizes(p):
            return tuple(x for i, x in enumerate(p) if i in (0, len(p)-1) or x >= c)

        for n in range(4, 12):
            literal = {reduce_sizes(p) for p in GroupedSectionProfiles.splits(n)
                       if sum(x >= c for x in p) >= 2}
            self.assertEqual(literal, set(self.forks(c, n)))

    def test_late_virtual_orders_at_nested_forks(self):
        cases = set()

        def check_orders(parts, l, outer):
            # A second-method call may have a nonzero mass exponent.
            # All the low-mass lists are inherited before this call.
            a = 1 << l
            self.assertTrue(all(y <= 4*a-2 for y in parts))
            costly = [y for y in parts if y >= 3*a]
            self.assertLessEqual(len(costly), 1)
            for v in range(l+1) if costly else [0]:
                w = l-v if costly else max(l-1, 0)
                self.assertLessEqual(outer+v+w, s-1)

        for s in (2, 3, 4):
            c = 1 << (s-1)
            for n in range(2*c, 6*c):
                for p in self.forks(c, n):
                    small = min(0, len(p)-1, key=p.__getitem__)
                    main = p.index(max(p))
                    x = p[main]
                    rest = p[:main]+p[main+1:]
                    if n <= 4*c:
                        self.assertLessEqual(p[small], c+2+c-2)
                        check_orders(p[:small]+p[small+1:], s-1, 0)
                    if x <= 4*c-2:
                        self.assertLessEqual(p[small], 2*c+2+c-2)
                        check_orders(p[:small]+p[small+1:], s-1, 0)
                        cases.add("small")
                    elif x == 4*c-1:
                        self.assertLessEqual(p[small], 2*c)
                        self.assertLessEqual(n-x-p[small], 2*c-1)
                        cases.add("prefix")
                    elif x == 4*c:
                        if main not in (0, len(p)-1):
                            self.assertLess(p[small], c)
                        self.assertLess(max(rest), 2*c)
                        cases.add("one")
                    else:
                        self.assertLessEqual(x, 5*c-1)
                        check_orders(rest, s-2, 1)
                        for q in self.forks(c, x):
                            i = q.index(max(q))
                            z = q[i]
                            self.assertLessEqual(z, 4*c-1)
                            if z < 3*c or z == 3*c and i in (0, len(q)-1):
                                guide = i if z == 3*c else min(0, len(q)-1, key=q.__getitem__)
                                self.assertLessEqual(q[guide], 3*c)
                                self.assertLess(max(q[:guide]+q[guide+1:]), 3*c)
                                cases.add("light")
                            else:
                                inside = i not in (0, len(q)-1)
                                aux = list(q[:i]+q[i+1:])
                                if inside:
                                    small_edge = min(q[0], q[-1])
                                    self.assertLess(small_edge, c)
                                    aux.remove(small_edge)
                                check_orders(rest+tuple(aux), s-2, 1)
                                cases.add("inner" if inside else "edge")
                                if max(rest) >= 3*c//2:
                                    cases.add("outside costly")
                                if aux and max(aux) >= 3*c//2:
                                    cases.add("inside costly")
        self.assertEqual(cases, {"small", "prefix", "one", "light", "inner", "edge",
                                 "outside costly", "inside costly"})


class ThreeFinalRounds(unittest.TestCase):
    """The obstruction in (144), and the sufficient rules (145)-(147)."""

    @staticmethod
    def early(n):
        if n <= 13:
            return 0 if n <= 9 else (2 if n <= 11 else 4)
        return n-8+int(n % 7 == 0)

    def test_small_witnesses_and_seven_residue_classes(self):
        two = (), ()
        four = two, two
        eight = four, four
        seven = ((), two), four
        twelve = four, eight
        groups = {7: seven, 8: eight, 12: twelve, 18: ((two, four), twelve)}
        for t in groups.values():
            self.assertFalse(admits_slots(t, (1, 2, 2)))
        self.assertFalse(admits_slots((four, seven), (1, 2, 2, 2)))
        bases = [(18,), (7, 12), (8, 12), (7, 7, 7), (7, 7, 8), (7, 8, 8), (8, 8, 8)]
        for n in (12, 14, 15, 16, *range(18, 39)):
            if n < 18:
                parts = {12: (12,), 14: (7, 7), 15: (7, 8), 16: (8, 8)}[n]
            else:
                q, rem = divmod(n-18, 7)
                parts = bases[rem]+(7,)*q
            self.assertEqual(sum(parts), n)
            self.assertEqual(all(z == 7 for z in parts), n % 7 == 0)
            tree = groups[parts[0]]
            for z in parts[1:]:
                tree = tree, groups[z]
            b = (1,)*self.early(n)+(2, 2, 2)
            self.assertFalse(admits_slots(tree, b[1:]))
            self.assertTrue(admits_slots(tree, b))

    def test_binary_boundary_and_the_scalar_exception(self):
        probes = [(1,)*k+(2, 2, 2) for k in range(29)]
        first = first_schedule_obstructions(probes, 38)
        self.assertEqual([first[p] for p in probes[:9]], [11, 11, 12, 12, 14, 14, 14, 16, 18])
        # k=8: (145) alone ends one short. The extra scalar order uses (150).
        self.assertEqual((self.early(16), self.early(17)), (8, 9))
        for k in range(9, len(probes)):
            cutoff = k+8-int(k % 7 == 6)
            self.assertEqual(first[probes[k]], cutoff+1)
            self.assertLessEqual(self.early(cutoff), k)
            self.assertGreater(self.early(cutoff+1), k)

    def test_small_joins_and_auxiliary_bounds(self):
        observed = set()
        for n in range(2, 14):
            self.assertLessEqual(LateSectionBudget.early(n, 1), max(n-2, 0))
            for p in GroupedSectionProfiles.splits(n):
                if sum(x >= 2 for x in p) < 2:
                    continue
                small, big = sorted((0, len(p)-1), key=p.__getitem__)
                s, y = p[small], p[big]
                rest = list(p)
                rest.pop(small)
                x = max(rest)
                for t in (4, 6):
                    if n <= t+1:
                        continue
                    if s <= n-t:
                        self.assertLessEqual(max(x-t, 0), n-t-s)
                    elif t == 4:
                        self.assertEqual(p, (3, 3))
                    else:
                        self.assertIn(n, (8, 9, 10))
                        self.assertLessEqual(max(p), 5)
                if n <= 9:
                    continue
                k = self.early(n)
                if s <= k:
                    if x <= 7:
                        continue
                    rest.remove(x)
                    if x <= 9:
                        self.assertLessEqual(sum(rest), 4)
                    elif s <= 2:
                        self.assertLessEqual(self.early(x), k-s)
                        self.assertLessEqual(sum(rest), 2)
                    else:
                        self.assertEqual(sorted(p), [3, 10])
                        self.assertEqual(k, x-6)
                        observed.add("3+10")
                elif y == 8:
                    self.assertEqual(s+8, n)
                    self.assertIn((k, s), ((2, 3), (4, 5)))
                    observed.add(f"{s}+8")
                else:
                    rest = list(p)
                    rest.pop(big)
                    self.assertLessEqual(y, 7)
                    if k == 2:
                        self.assertLessEqual(max(rest), 5)
                    else:
                        self.assertLessEqual(LateSectionBudget.early(y, 1), k)
                        self.assertLessEqual(max(rest), 6)
                        self.assertLessEqual(rest.count(6), 1)
        self.assertEqual(observed, {"3+8", "3+10", "5+8"})

    def test_large_joins_and_virtual_rounds(self):
        # For arity >= 3 it suffices to bound the smallest edge and
        # the largest remaining child. Check all such size pairs.
        exceptions = set()
        for n in range(14, 93):
            k = self.early(n)
            for s in range(1, n//2+1):
                for x in range(s, n-s):
                    self.assertLessEqual(s+self.early(x), k)
                    if x >= 8:
                        self.assertLessEqual(n-s-x, k-s)
                x = n-s
                if s == 1 or min(s+self.early(x), x+self.early(s)) <= k:
                    continue
                self.assertEqual(x % 7, 0)
                self.assertGreaterEqual(x, 14)
                self.assertLessEqual(s, 6)
                exceptions.add(s)
                self.assertGreaterEqual(k, x-(6 if s <= 3 else 4 if s <= 5 else 2))
        self.assertEqual(exceptions, {2, 3, 4, 5, 6})
        # The second main order and the side refinements share the same
        # round, but the latter use only weights, before the answers arrive.
        for final_main, final_side in (("S", "S"), ("-", "D")):
            second = [(0, 1), (1, 0)]
            final = int(final_main != "-"), int(final_side == "D")
            self.assertTrue(all(v+w <= 1 for v, w in [*second, final]))
            self.assertGreater(max(v for v, w in second)+max(w for v, w in second), 1)

    def test_scalar_joins_for_order_seventeen(self):
        special = set()
        seen = 0
        for p in GroupedSectionProfiles.splits(17):
            seen += 1
            if sum(n >= 2 for n in p) < 2:
                continue  # at most 16 leaves at the first fork
            if sum(n > 3 for n in p) <= 1:
                self.assertLessEqual(self.early(max(p)), 8)
                continue
            rest = list(p)
            s = rest.pop(0 if p[0] < p[-1] else -1)
            x = max(rest)
            self.assertLessEqual(s, 8)
            self.assertLessEqual(x, 13)
            if s+self.early(x) > 8:
                self.assertEqual(len(p), 2)
                special.add((s, x))
            elif x >= 8:
                rest.remove(x)
                self.assertLessEqual(sum(rest), 9-s)
        self.assertEqual(seen, 2**16-1)
        self.assertEqual(special, {(5, 12), (7, 10)})
        # The 10-leaf child has one S and three final rounds.
        cases = set()
        for p in GroupedSectionProfiles.splits(10):
            if sum(n >= 2 for n in p) < 2 or max(p) <= 5:
                continue
            rest = list(p)
            x = max(p)
            rest.remove(x)
            if x <= 7 and max(rest) <= 3:
                self.assertLessEqual(x, GroupedSectionProfiles.capacity("DDS"))
            else:
                cases.add(tuple(sorted(p)))
        self.assertEqual(cases, {(2, 8), (4, 6)})

    def test_one_cube_averaging_with_shared_random_weights(self):
        # The same initial coin affects both terminal multipliers. Enumerate
        # every point inside each parent, including cells of zero local mass.
        avg, detail = SimultaneousTransverseSampling.avg, SimultaneousTransverseSampling.detail
        n = 16
        f = [[Q((-1)**(z//2)*(z+1), 9) if z < 8 else Q() for z in range(n)],
             [Q(z*z % 11-5, 4) for z in range(n)]]
        mass = [[abs(a) for a in row] for row in f]
        laws = []
        for z in range(n):
            p, q = Q(z % 5+1, 7), Q(1+z % 3, 5)
            law = [(1-p, (0, 0)), (p*(1-q), (1/p, 0)), (p*q, (1/p, 1/(p*q)))]
            for b in (0, 1):
                self.assertEqual(sum(r*w[b] for r, w in law), 1)
            laws.append(law)
        nonzero_bias = False
        differs_from_raw = False
        for i in range(4):
            length = n >> i
            for start in range(0, n, length):
                den = [avg(v, i, start) for v in mass]
                for y in (start, start+length//2):
                    g = [detail(v, i, y) for v in f]
                    truth = sum(g)
                    energy = sum(v*v/a for v, a in zip(g, den, strict=True) if a)
                    for cap in (Q(2), Q(1000)):
                        mean = sq = uncut = loss = raw = Q()
                        for z in range(start, start+length):
                            for prob, w in laws[z]:
                                wt = prob/length
                                coeff = [w[b]*mass[b][z] for b in range(2)]
                                val = sum(coeff[b]*g[b]/den[b] for b in range(2) if den[b])
                                uncut += wt*val
                                raw += wt*sum(w[b]*g[b] for b in range(2))
                                if sum(coeff) <= cap:
                                    mean += wt*val
                                    sq += wt*val**2
                                else:
                                    loss += wt*sum(coeff)
                                differs_from_raw |= val != sum(w[b]*g[b] for b in range(2))
                        self.assertEqual(uncut, truth)
                        self.assertEqual(raw, truth)
                        self.assertLessEqual(sq, cap*energy)
                        self.assertLessEqual((mean-truth)**2, energy*loss)
                        nonzero_bias |= mean != truth
                        if cap == 1000:
                            self.assertEqual(mean, truth)
        self.assertTrue(nonzero_bias and differs_from_raw)

    def test_absolute_descendants_at_the_second_draw(self):
        avg, detail = SimultaneousTransverseSampling.avg, SimultaneousTransverseSampling.detail
        m = [Q(2+z % 3, 7) for z in range(16)]
        f = [[Q((z >> (4-k)) % 5-2, k+1) for z in range(16)] for k in range(4)]
        padded = [[abs(a)+Q(1, 1000) for a in row] for row in f]
        denom = list(map(sum, zip(*padded, strict=True)))
        eta = [[m[z]*a/denom[z] for z, a in enumerate(row)] for row in padded]
        self.assertEqual(list(map(sum, zip(*eta, strict=True))), m)
        for y in range(16):
            intensity = max(avg(m, i, y) for i in range(5))
            for i in range(4):
                g = [abs(detail(row, i, y)) if k > i else Q() for k, row in enumerate(f)]
                fine = sum(v**2/avg(w, i, y) for v, w in zip(g, eta, strict=True))
                self.assertLessEqual(sum(g)**2/intensity, fine)

    def test_absolute_guide_and_simultaneous_level_costs(self):
        # The main samples have opposite signs. A zero signed sum must
        # still allow both groups to be used in the cube reweighting.
        main = ((Q(1, 3), Q(-1, 3)), (Q(1, 5), Q(1, 4)))
        probabilities = (Q(1, 2), Q(2, 3))
        empirical = [[Q(), Q()], [Q(), Q()]]
        witnessed = False
        for wt, w in SimultaneousTransverseSampling.subsets(probabilities):
            for i, terms in enumerate(main):
                u = sum(abs(a)*k for a, k in zip(terms, w, strict=True))
                p = min(Q(1), u*u+Q(1, 100))
                self.assertLessEqual(u*u/p, 1+u*u)
                witnessed |= not u and p > 0
                for stake, side in ((Q(1, 3), 3), (Q(2, 3), 0)):
                    for b in range(2):
                        empirical[i][b] += wt*stake*p*w[b]*side/p
        self.assertTrue(witnessed)
        self.assertEqual(empirical, [[1, 1], [1, 1]])


@cache
def ordered_shapes(n):
    if n == 1:
        return ((),)
    return tuple(t for parts in GroupedSectionProfiles.splits(n)
                 for t in product(*(ordered_shapes(j) for j in parts)))


class OrderedSectionSchedules(unittest.TestCase):
    """Compare literal cuts, actual plans and the two independent finite recursions."""

    @staticmethod
    @cache
    def literal(tree, b):
        if not tree:
            return any(b)
        last = len(tree)-1
        for e, w, t in product((0, last), range(last+1), range(1, len(b)+1)):
            if w == last-e:
                continue
            allowed = True
            for i, child in enumerate(tree):
                profile = tuple(max(0, x-int(i != w and s <= t))
                                for s, x in enumerate(b, 1) if i != e or s <= t)
                if not OrderedSectionSchedules.literal(child, profile):
                    allowed = False
                    break
            if allowed:
                return True
        return False

    def test_literal_ordered_forms_and_forests(self):
        self.assertEqual([len(ordered_shapes(i)) for i in range(1, 8)], [1, 1, 3, 11, 45, 197, 903])
        ps = [b for r in range(4) for b in product(range(4), repeat=r)]
        ps += [(0, 2, 0, 2), (1, 0, 0, 2, 1), (1, 0, 1, 0, 1, 1)]
        expected = {}
        for b in ps:
            for n in range(1, 8):
                if any(not self.literal(tree, b) for tree in ordered_shapes(n)):
                    expected[b] = n
                    break
        self.assertEqual(first_ordered_obstructions(ps, 7), expected)
        self.assertEqual(first_ordered_obstructions(ps, 7, binary=True), first_schedule_obstructions(ps, 7))
        self.assertEqual(first_ordered_obstructions([(), (1,)], 0), {})
        with self.assertRaises(ValueError):
            first_ordered_obstructions([(-1, 3)], 3)

    def test_executable_plans_with_mixed_budgets(self):
        @cache
        def size(tree):
            return sum(map(size, tree)) if tree else 1

        def check(plan, tree, b, copies):
            if not tree:
                self.assertTrue(1 <= plan.end <= len(b))
                self.assertGreater(b[plan.end-1], 0)
                return Counter({plan.end: copies[plan.end-1]})
            self.assertEqual(len(tree), len(plan.children))
            self.assertIn(plan.guide, (0, len(tree)-1))
            self.assertNotEqual(plan.main, len(tree)-1-plan.guide)
            self.assertEqual(plan.end, max(c.end for c in plan.children))
            t = plan.children[plan.guide].end
            counts = Counter()
            for i, (c, v) in enumerate(zip(plan.children, tree, strict=True)):
                prefix = t if i != plan.main else 0
                cost = tuple(z*(7 if s <= prefix else 1) for s, z in enumerate(copies, 1))
                p = tuple(max(0, z-(s <= prefix)) for s, z in enumerate(b, 1))
                counts.update(check(c, v, p, cost))
            return counts

        seen = set()
        for b in ((2,), (1, 1, 0, 2), (2, 2), (0, 3, 1), (1, 2, 3)):
            for tree in ordered_shapes(6):
                plan = ordered_schedule(tree, b)
                self.assertEqual(plan is not None, self.literal(tree, b))
                if plan is not None:
                    cost = check(plan, tree, b, (1,)*len(b))
                    seen.add(plan.main == plan.guide)
                    self.assertEqual(plan.orders(7), tuple(cost[t] for t in range(1, plan.end+1)))
                    for t, k in enumerate(b, 1):
                        self.assertLessEqual(cost[t], size(tree)*7**(k-1) if k else 0)
        self.assertEqual(seen, {True, False})
        with self.assertRaises(ValueError):
            ordered_schedule(((),), (1,))

    def test_cutoffs_and_actual_witnesses(self):
        orders = (4, 7, 11, 14, 16, 22, 25, 28, 30, 38, 41, 44)
        ps = {(2,)*r: n for r, n in enumerate(orders, 1)}
        ps.update({(1,)*k+(2,)*(6-k): n for k, n in enumerate((22, 16, 14, 12, 10, 8))})
        ps.update({(1,)*8+(2,)*3: 18, (3,)*3: 26, (3,)*4: 32})
        self.assertEqual(first_ordered_obstructions(ps, 44), ps)
        self.assertEqual(first_ordered_obstructions(ps, 44, binary=True), ps)
        self.assertEqual(first_schedule_obstructions(ps, 44), ps)
        two = ((), ())
        four = (two, two)
        eight = (four, four)
        for tree, b in [((eight, ((two, four), eight)), (2,)*6), ((eight, eight), (1,)+(2,)*5)]:
            self.assertFalse(admits_slots(tree, b))
            self.assertIsNone(ordered_schedule(tree, b))
            self.assertIsNotNone(ordered_schedule(tree, b+(2,)))

    def test_arbitrary_refinements_do_not_decide_one_ordered_form(self):
        b = (1,)*4+(2,)*2
        x = ((), ((), ((), ((), ()))))
        z = (((), ()), ((), ()))
        self.assertFalse(self.literal((x, z, x), b))
        self.assertIsNone(ordered_schedule((x, z, x), b))
        for a, c, d in permutations((x, x, z)):
            self.assertTrue(admits_slots((a, (c, d)), b))
        self.assertEqual(first_ordered_obstructions([b], 14), {b: 10})
        self.assertEqual(first_schedule_obstructions([b], 14), {b: 10})

    def test_selected_term_mass_on_cubes(self):
        # Each child term is constant on its own cell (pairs of sites).
        # Its mass is concentrated at one location in that cell. The
        # preliminary estimator must recover the *cube* average after losses.
        avg = SimultaneousTransverseSampling.avg
        fields = [(2, 2, -1, -1, 0, 0, 0, 0), (2, 2, 1, 1, 2, 2, 4, 4),
                  (1, 1, -3, -3, 2, 2, -2, -2)]
        absolute = [tuple(map(abs, v)) for v in fields]
        lost = ((Q(0),)*3, (Q(1, 2), Q(1, 3), Q(1, 5)))
        zero = mixed = clipped = False
        for i, start in ((0, 0), (1, 0), (1, 4)):
            cells = range(start, start+(8 >> i))
            den = [avg(v, i, start) for v in absolute]
            signal = [abs(avg(f, i+1, start)-(avg(f, i, start) if i and k != 1 else 0))
                      for k, f in enumerate(fields)]
            a = math.prod(signal)
            c = [v/m if m else Q() for v, m in zip(signal, den, strict=True)]
            for losses in lost:
                mean = cut_mean = pointwise = Q()
                for points in product(cells, repeat=3):
                    weights = [2*(1-losses[k])*v[z] if z % 2 == 0 else Q()
                               for k, (v, z) in enumerate(zip(absolute, points, strict=True))]
                    u, v, w = (t*x for t, x in zip(c, weights, strict=True))
                    p = u*u/(1+u*u)  # The other level has unit squared guide.
                    if not p:
                        zero = True
                        self.assertEqual(a*math.prod(weights), 0)
                        continue
                    ans = a*math.prod(x/m for x, m in zip(weights, den, strict=True))/p
                    self.assertLessEqual(p*ans**2, (1+u*u)*v*v*w*w)
                    mean += p*ans/len(cells)**3
                    if ans <= 3:
                        cut_mean += p*ans/len(cells)**3
                    if len(set(points)) == 1:
                        pointwise += p*ans/len(cells)
                self.assertEqual(mean, a*math.prod(1-z for z in losses))
                self.assertLessEqual(cut_mean, mean)
                self.assertTrue(0 <= a-mean <= a*sum(losses))
                mixed |= pointwise != mean
                clipped |= cut_mean < mean
        self.assertTrue(zero and mixed and clipped)

    def test_two_stage_truncation_and_zero_denominators(self):
        avg, detail = SimultaneousTransverseSampling.avg, SimultaneousTransverseSampling.detail
        rows = [(2, 2, 0, 0, -3, -3, 2, 2), (0, 0, 0, 0, 1, 1, 1, 1)]
        second = energy = cost = mass_loss = energy_loss = Q()
        bound, cap = Q(6), Q(5)
        for row in rows:
            abs_row = tuple(map(abs, row))
            for z in range(8):
                p = Q(1, 2)
                x = 2*abs_row[z]/p if z % 2 == 0 else Q()
                sq = Q()
                for i in (0, 1):
                    m = avg(abs_row, i, z)
                    g2 = avg(tuple(detail(row, i, y)**2 for y in range(8)), i, z)
                    if not m:
                        self.assertEqual(g2, 0)
                        continue
                    energy += g2/m
                    sq += x**2*g2/m**2
                second += p*x*x
                if x > bound:
                    mass_loss += p*x
                else:
                    cost += p*sq
                    if sq > cap:
                        energy_loss += p*x
        self.assertTrue(0 < mass_loss <= second/bound)
        self.assertLessEqual(cost, bound*energy)
        self.assertTrue(0 < energy_loss <= bound*cost/cap)

    def test_branch_weight_and_integral_bound(self):
        # (166) at the two kinds of split; (168) in exact arithmetic.
        for eta in (0.1, 0.03, 0.01):
            p = 1-eta
            rho = 2**p-1
            for k in range(1, 99):
                q = k/100
                u = (1-q) if q <= .5 else (1-q)/2
                self.assertLessEqual(rho*u**p+q**p, 1+1e-14)
            self.assertGreater(rho*.6**p+.6**p, 1)
        for k in range(1, 7):
            for z in range(1, 113):
                w = Q(z, 3)
                s = sum(((w-2*a)/2)**(k-1) for a in range(1, math.ceil(w/2)))
                self.assertGreaterEqual(k*s, max(Q(), w/2-1)**k)

    def test_first_word_recursion_on_every_small_subtree(self):
        # Maximal number of selected typical words in a fixed prefix.
        # Right-only continuation is free; branching charges the right child.
        for d in (4, 7, 10):
            for excess in (1, 2):
                words = set()
                for w in product((0, 1), repeat=d):
                    run = best = 0
                    for bit in w:
                        run = max(0, run+1-2*bit)
                        best = max(best, run)
                    if best <= 2*excess:
                        words.add(w)

                @cache
                def maximum(prefix, k, words=words, d=d):
                    if len(prefix) == d:
                        return int(prefix in words)
                    best = max(maximum(prefix+(bit,), k) for bit in (0, 1))
                    if k:
                        best = max(best, maximum(prefix+(0,), k)+maximum(prefix+(1,), k-1))
                    return best

                for k in range(4):
                    count = maximum((), k)
                    self.assertLessEqual(count*2**k*math.factorial(k), (d+4*k*excess)**k)
                    self.assertLessEqual(count, sum(math.comb(d, j) for j in range(k+1)))
                self.assertLess(len(words), 2**d) if d > 2*excess else self.assertEqual(len(words), 2**d)


class PreliminaryRounds(unittest.TestCase):
    """Check the savings laws against literal schedules and the general cut recursion."""

    @staticmethod
    def cut_costs(tail, limit, binary, max_k=None):
        profiles = [(1,)*k+tail for k in range(limit if max_k is None else max_k+1)]
        first = first_ordered_obstructions(profiles, limit, binary=binary)
        if max_k is not None and profiles[-1] in first:
            raise AssertionError("the longest prefix still fails")
        # Failure persists on adding leaves, so count the infeasible prefixes.
        return [sum(n >= size for size in first.values()) for n in range(limit+1)]

    def test_small_ordered_costs_by_shape(self):
        for v in range(4):
            tail = (2,)*v
            expected = [0]
            for n in range(1, 8):
                costs = [next(k for k in range(n+1)
                              if OrderedSectionSchedules.literal(t, (1,)*k+tail))
                         for t in ordered_shapes(n)]
                expected.append(max(costs))
                if v == 0 and n == 3:
                    self.assertEqual(set(costs), {2, 3})
            self.assertEqual(two_level_costs(v, 7), expected)

    def test_second_maximum_clipping_and_pruned_splits(self):
        for v in (0, 1, 3, 4, 6):
            for binary in (False, True):
                self.assertEqual(two_level_costs(v, 26, binary=binary),
                                 self.cut_costs((2,)*v, 26, binary))

    def test_period_table_and_first_complete_block(self):
        rows = (
            ((2,), 7, 4, 2, (4, 6), 0),
            ((2,)*2, 16, 7, 4, (8, 12), 1),
            ((2,)*3, 32, 11, 7, (14, 21), 9),
            ((2,)*4, 50, 14, 10, (14, 16, 22, 24, 28, 30), 24),
            ((2,)*5, 128, 16, 12, (16, 24, 32), 98),
            ((2,)*6, 60, 22, 16, (24, 28, 30, 32, 36, 38, 40, 42, 44, 46, 48), 18),
            ((2, 3), 35, 8, 6, (8, 12, 16), 16),
            ((3, 3), 72, 15, 8, (16, 24), 46),
        )
        for tail, limit, first, saving, sizes, onset in rows:
            law = preliminary_law(tail, limit)
            self.assertIsInstance(law, PreliminaryLaw)
            self.assertEqual((law.tail, law.first, law.saving, law.critical_sizes, len(law.initial)),
                             (tail, first, saving, sizes, onset))
            period = math.gcd(*sizes)
            self.assertEqual(law.period, period)
            if onset:
                top = onset+saving
                self.assertGreater(law.last_order(onset-1), top-(top % period == 0))
            for k in range(onset, onset+2*sizes[0]):
                self.assertEqual(law.last_order(k+sizes[0]), law.last_order(k)+sizes[0])
            if tail == (2,)*4:
                self.assertEqual(law.initial, (13, 13, 13, 13, 15, 15, 18, 18, 20, 20, 21, 21,
                                               23, 23, 25, 26, 27, 27, 29, 29, 31, 31, 33, 34))
            if tail == (2,)*5:
                self.assertEqual((law.last_order(5), law.last_order(97)), (19, 111))
            if len(tail) == 2:
                self.assertEqual(two_final_period(*tail), (saving, period, onset))
                costs = two_final_costs(*tail, limit)
                self.assertEqual([law.last_order(k) for k in range(costs[-1])],
                                 [next(i for i, x in enumerate(costs) if x > k)-1
                                  for k in range(costs[-1])])

    def test_insufficient_limits_and_invalid_parameters(self):
        for tail, limit, reason in [((2,), 1, "leaf limit"), ((2,), 5, "minimum"),
                                    ((2,)*3, 20, "gcd"), ((2,)*3, 30, "full block")]:
            with self.assertRaisesRegex(ValueError, reason):
                preliminary_law(tail, limit)
        for tail in ((), (1,), (3, 2), (1, 2)):
            with self.assertRaises(ValueError):
                preliminary_law(tail, 10)
        for function, args in ((two_level_costs, (-1, 4)), (two_level_costs, (1, 0)),
                               (two_final_costs, (2, 3, -1)), (two_final_costs, (3, 2, 1)),
                               (two_final_period, (1, 2)), (increasing_period, ((2, 2),)),
                               (increasing_period, ((3,),)), (staircase_cost, (-1, 4)),
                               (staircase_cost, (3, -1)), (compensation_cost, (4, 5, 32)),
                               (compensation_cost, (4, 1, 31)), (compensation_cost, (4, 2, 48)),
                               (preliminary_law((2,), 7).last_order, (-1,))):
            with self.assertRaises(ValueError):
                function(*args)

    def test_two_final_rounds_before_the_period(self):
        for tail in ((2, 2), (2, 3), (2, 4), (3, 3), (3, 4), (4, 4)):
            computed = two_final_costs(*tail, 38)
            for binary in (False, True):
                self.assertEqual(computed, self.cut_costs(tail, 38, binary))
            self.assertEqual(two_final_costs(*tail, 0), [0])
        self.assertEqual(two_final_costs(3, 4, 24)[23:], [5, 12])

    def test_last_exception_and_divisibility(self):
        for first, last in ((2, 2), (2, 3), (3, 3), (2, 4), (3, 4), (4, 4), (4, 5)):
            saving, g, onset = two_final_period(first, last)
            limit = onset+saving+3*g
            costs = two_final_costs(first, last, limit)
            for k in range(onset-1, onset+2*g):
                top = k+saving+1
                estimate = top-(top % g == 0)
                actual = next(n for n, f in enumerate(costs) if f > k)-1
                self.assertEqual(actual > estimate, k == onset-1)
                self.assertGreaterEqual(actual, estimate)
            if first < last:
                for n in range(2*g, limit+1):
                    b, t = divmod(n, g)
                    self.assertEqual(n-costs[n] == saving, t == 0)
                    self.assertEqual(n-costs[n] <= saving+1, 2*t <= b)

    def test_strictly_increasing_tail(self):
        self.assertEqual(increasing_period((2, 3, 4)), (14, 8, 96))
        for tail in ((2, 3, 4), (2, 4, 5), (3, 4, 5)):
            saving, g, onset = increasing_period(tail)
            self.assertEqual(onset+saving+2, 2*g*(g-1))
            costs = self.cut_costs(tail, 3*g+5, True)
            for n in range(2*g, len(costs)):
                b, t = divmod(n, g)
                self.assertEqual(n-costs[n] == saving, t == 0)
                self.assertEqual(n-costs[n] <= saving+1, 2*t <= b)

    def test_staircase_all_remainders(self):
        self.assertEqual(staircase_cost(0, 13), 13)
        for h, limit in ((1, 16), (2, 34), (3, 55), (4, 65)):
            want = [staircase_cost(h, n) for n in range(limit+1)]
            tail = tuple(range(2, h+2))
            for binary in (True, False):
                self.assertEqual(want, self.cut_costs(tail, limit, binary, want[-1]))
        for h in range(1, 9):
            g = 1 << h
            k, period, onset = ((g, g, 0) if h == 1 else increasing_period(range(2, h+2)))
            self.assertEqual((period, k), (g, 2*g-2))
            if h > 1:
                n = onset+k+1
                self.assertEqual(staircase_cost(h, n), onset-1)
                self.assertEqual(staircase_cost(h, n+1), onset+2)

    def test_explicit_staircase_witnesses_and_full_minors(self):
        @cache
        def stats(tree):
            if not tree:
                return 1, 1
            (x, a), (y, b) = map(stats, tree)
            return x+y, max(a, b, 2*min(a, b))

        for args in ((0, 6), (3, 15)):
            with self.assertRaises(ValueError):
                staircase_witness(*args)
        for h in range(1, 5):
            g = 1 << h
            tail = tuple(range(2, h+2))
            for n in range(2*g, 6*g+1):
                tree = staircase_witness(h, n)
                size, minor = stats(tree)
                self.assertEqual(size, n)
                self.assertGreaterEqual(minor, 4*g if n >= 4*g else 2*g)
                k = staircase_cost(h, n)
                self.assertFalse(admits_slots(tree, (1,)*(k-1)+tail))
                self.assertTrue(admits_slots(tree, (1,)*k+tail))

    def test_all_intermediate_compensation_orders(self):
        for h in range(1, 5):
            a = 1 << h
            for s in range(1, h+1):
                profiles = [CompensationByEarlyRounds.profile(k, h, s) for k in range(2, 3+(1 << s))]
                prices = [compensation_cost(h, s, j) for j in range(2*a, 3*a)]
                self.assertEqual((prices[0], prices[-1]), (1 << (s-1), 1 << s))
                self.assertEqual(prices, sorted(prices))
                expected = {p: 2*a+sum(v <= i for v in prices) for i, p in enumerate(profiles)}
                for binary in (True, False):
                    self.assertEqual(first_ordered_obstructions(profiles, 3*a, binary=binary), expected)
        self.assertEqual(Counter(compensation_cost(6, 4, j) for j in range(128, 192)),
                         {8: 16, 9: 16, 12: 16, 13: 12, 16: 4})

    def test_rank_recursion_with_gaps(self):
        for tail in ((2,), (2, 4), (2, 3, 5), (2, 4, 5), (3, 4, 5), (2, 3, 4, 5)):
            limit = 38
            actual = increasing_costs(tail, limit)
            for binary in (False, True):
                self.assertEqual(actual, self.cut_costs(tail, limit, binary, actual[-1]))
        for a, b in ((2, 5), (3, 5), (4, 6)):
            self.assertEqual(increasing_costs((a, b), 135), two_final_costs(a, b, 135))
        for h in range(1, 6):
            self.assertEqual(increasing_costs(range(2, h+2), 105),
                             [staircase_cost(h, n) for n in range(106)])
        self.assertEqual(increasing_costs((), 4), [0, 1, 2, 3, 4])
        self.assertEqual(increasing_costs((3,), 0), [0])
        for tail in ((1, 2), (3, 3), (5, 3)):
            with self.assertRaises(ValueError):
                increasing_costs(tail, 5)
        with self.assertRaises(ValueError):
            increasing_replacement(((),))

    def test_last_round_gap_by_binary_schedules(self):
        def cost(tree, n, tail):
            return next(k for k in range(n+1) if admits_slots(tree, (1,)*k+tail))

        for n in range(4, 13):
            for tree in binary_shapes(n):
                for tail in ((2,), (3,), (2, 3)):
                    k = cost(tree, n, tail)
                    if k:
                        self.assertGreaterEqual(cost(tree, n, tail[:-1])-k, 1 << (tail[-1]-1))

    def test_first_jump_at_all_final_runs(self):
        for width in range(1, 6):
            for tail in combinations(range(2, 7), width):
                g = 1 << (tail[-1]-1)
                k, jump = increasing_first_jump(tail)
                rows = increasing_costs(tail, 2*g+jump)
                self.assertEqual(rows[:2*g], [0]*(2*g))
                self.assertEqual(rows[2*g:-1], [k]*jump)
                self.assertGreater(rows[-1], k)
        for tail in ((), (1, 2), (2, 2)):
            with self.assertRaises(ValueError):
                increasing_first_jump(tail)
        for tail, order in [((2, 3, 5), 31), ((2, 4, 5), 39), ((3, 4, 5), 47)]:
            profile = (1,)*6+tail
            self.assertEqual(first_ordered_obstructions([profile], 48), {profile: order+1})

    def test_increasing_construction_cannot_just_be_reused_for_repetitions(self):
        a = ()
        b = (a, a)
        d = (b, b)
        x, z, y = (a, (a, (a, b))), ((a, b), d), (a, d)
        tree = (x, z, y)
        profile = (1,)*4+(2,)*3
        self.assertEqual(increasing_replacement(tree), ((x, z), y))
        self.assertTrue(admits_slots(increasing_replacement(tree), profile))
        self.assertFalse(OrderedSectionSchedules.literal(tree, profile))
        self.assertFalse(admits_slots(((x, y), z), profile))

    def test_simultaneous_binary_replacement(self):
        @cache
        def count(tree):
            return sum(map(count, tree)) if tree else 1

        def check(tree, tails):
            replacement = increasing_replacement(tree)
            n = count(tree)
            self.assertEqual(count(replacement), n)
            for tail in tails:
                # The first success for the new tree must already work on
                # the old tree. Use different implementations on the two.
                lo, hi = -1, n
                while hi-lo > 1:
                    k = (lo+hi)//2
                    if admits_slots(replacement, (1,)*k+tail):
                        hi = k
                    else:
                        lo = k
                b = (1,)*hi+tail
                self.assertTrue(admits_slots(replacement, b))
                self.assertTrue(OrderedSectionSchedules.literal(tree, b))

        for n in range(1, 8):
            for tree in ordered_shapes(n):
                check(tree, ((), (2,), (3,), (2, 3)))
        leaf = ()
        a = (leaf, leaf)
        b = (a, a)
        c = (b, b)
        d = (c, c)
        # Interior maximum with less than two, exactly two and more
        # than two full blocks outside it; ties and a maximum at an edge.
        for tree in ((b, c, a), (b, d, b), (c, d, a, c, b), (c, d, d, a),
                     (b, b, c, c), (d, c, b, a), ((a, d, c), (b, c, a), b),
                     ((leaf, b), d, (leaf, b)), (leaf, c, d, b, c, b, a)):
            check(tree, ((), (2,), (3,), (4,), (2, 3), (2, 4), (3, 4),
                         (2, 3, 4), (2, 3, 5), (2, 4, 5)))


class LoweredSteps(unittest.TestCase):
    @staticmethod
    def profile(h, mask):
        return tuple(i+2-((mask >> i) & 1) for i in range(h))

    def test_label_against_literal_binary_schedules(self):
        # A missing position, the original exponent, or the lowered one.
        profiles = {tuple(x for x in p if x)
                    for p in product(*[(0, i, i+1) for i in range(5)])}
        thresholds = {b: staircase_threshold(b) for b in profiles}
        for n in range(1, 12):
            for tree in binary_shapes(n):
                label = staircase_weight(tree)
                self.assertLessEqual(label, n)
                for tail, cutoff in thresholds.items():
                    self.assertEqual(label < cutoff, admits_slots(tree, tail), (tree, tail))
        a = ((), ())
        full = (a, a)
        almost = (full, (a, ()))
        self.assertEqual((staircase_weight(full), staircase_weight(almost)), (4, 7))
        self.assertEqual(staircase_threshold((2, 2)), 7)
        self.assertTrue(admits_slots(full, (2, 2)))
        self.assertFalse(admits_slots(almost, (2, 2)))

    def test_cutoffs_and_simultaneous_prefix_costs(self):
        for tail in ((1, 1, 2), (2, 2, 3), (1, 3, 3), (2, 2, 4), (2, 2, 4, 4),
                     (3, 3, 4), (2, 4, 4), (2, 3, 3, 4), (3, 3, 5)):
            n = min(38, staircase_threshold(tail)+9)
            costs = sparse_staircase_costs(tail, n)
            profiles = [(1,)*k+tail for k in range(costs[-1]+1)]
            for binary in (True, False):
                first = first_ordered_obstructions(profiles, n, binary=binary)
                self.assertEqual(first[tail], staircase_threshold(tail))
                self.assertEqual([sum(v <= i for v in first.values()) for i in range(n+1)], costs)
        for tail in ((2, 4), (2, 4, 5), (3, 5, 6), (2, 3, 4)):
            self.assertEqual(sparse_staircase_costs(tail, 84), increasing_costs(tail, 84))

    def test_replacement_including_unique_interior_maxima(self):
        def check(tree, tails):
            binary = staircase_replacement(tree)
            self.assertEqual(count(tree), count(binary))
            for tail in tails:
                lo, hi = -1, count(tree)
                while hi-lo > 1:
                    k = (lo+hi)//2
                    if admits_slots(binary, (1,)*k+tail):
                        hi = k
                    else:
                        lo = k
                self.assertTrue(OrderedSectionSchedules.literal(tree, (1,)*hi+tail), (tree, tail))

        @cache
        def count(t):
            return sum(map(count, t)) if t else 1

        for n in range(1, 8):
            for tree in ordered_shapes(n):
                check(tree, ((1, 1), (2, 2), (1, 1, 2)))
        b = ((), ())
        c = (b, b)
        u = (c, (b, ()))
        a = (c, c)
        z = (a, a)
        for tree in ((u, a, ()), (u, z, ()), (u, z, b), (u, z, c, b), (u, z, u),
                     (c, z, u, b, c), (u, a, z, a, c), (b, u, c), (c, u, u, ()),
                     ((b, u, c), z, (u, a, ())), ((u, u), (z, z), ())):
            check(tree, ((2, 2), (2, 2, 3), (1, 1, 2, 3), (3, 3), (1, 3, 3),
                         (2, 2, 4), (2, 2, 4, 4), (3, 3, 4), (2, 3, 3, 4)))

    def test_prices_for_every_subset(self):
        for h in range(1, 6):
            a = 1 << h
            for mask in range(a):
                tail = self.profile(h, mask)
                costs = sparse_staircase_costs(tail, 3*a-1)
                pair = compensation_endpoints(h, mask)
                self.assertEqual((costs[2*a]-2, costs[-1]-2), pair, (h, mask))
                if mask:
                    first_lost = next(i for i, v in enumerate(costs) if v > 2)
                    self.assertEqual(first_lost_order(h, mask), (first_lost, costs[first_lost]-2))
                if h <= 3 or (h == 4 and mask >= 12):
                    profiles = [(1,)*(k+2)+tail for k in {pair[0]-1, pair[0], pair[1]-1, pair[1]}]
                    for binary in (True, False):
                        first = first_ordered_obstructions(profiles, 3*a-1, binary=binary)
                        for j, price in zip((2*a, 3*a-1), pair, strict=True):
                            self.assertLessEqual(first[(1,)*(price+1)+tail], j)
                            self.assertGreater(first.get((1,)*(price+2)+tail, 3*a), j)
        self.assertEqual([compensation_endpoints(4, m)[1] for m in range(8, 16)],
                         [16, 17, 18, 19, 21, 22, 25, 27])
        for h in range(1, 11):
            for s in range(1, h+1):
                self.assertEqual(compensation_endpoints(h, 1 << (s-1)), (1 << (s-1), 1 << s))

    def test_slot_restriction(self):
        for bad in ((2, 2, 2), (2, 2, 3, 3), (3, 2), (0,), (1, 1, 1)):
            with self.assertRaises(ValueError):
                staircase_threshold(bad)
        with self.assertRaises(ValueError):
            compensation_endpoints(4, 16)
        with self.assertRaises(ValueError):
            first_lost_order(4, 0)
        with self.assertRaises(ValueError):
            staircase_replacement(((),))

    def test_refined_strahler_numbers_do_not_decide_schedules(self):
        # Proposition 2.1 of Addario-Berry et al., maximized over child swaps.
        def refined(t):
            if not t:
                return 0
            x, y = sorted(map(refined, t))
            return max(y, 2*x+1+(x < y))

        two = ((), ())
        four, three = (two, two), (two, ())
        eight, seven, six = (four, four), (four, three), (three, three)
        trees = ((eight, six), ((seven, six), ()))
        self.assertEqual([refined(t) for t in trees], [12, 12])
        self.assertEqual([staircase_weight(t) for t in trees], [14, 12])
        self.assertEqual([admits_slots(t, (2, 2, 3)) for t in trees], [False, True])

    def test_period_and_last_exception_with_repetitions(self):
        for tail in ((2,), (2, 2), (3,), (3, 3), (2, 2, 3), (2, 3, 3),
                     (2, 2, 4), (2, 2, 3, 4), (2, 3, 3, 4), (2, 2, 4, 4)):
            k, g, onset = staircase_period(tail)
            costs = sparse_staircase_costs(tail, onset+k+2*g+2)
            exceptions = []
            for i in range(costs[-1]):
                cap = i+k+1
                actual = next(j for j, value in enumerate(costs) if value > i)-1
                if actual != cap-int(cap % g == 0):
                    exceptions.append(i)
            self.assertEqual(max(exceptions, default=-1)+1, onset, tail)
            for n in range(staircase_threshold(tail), len(costs)):
                self.assertEqual(n-costs[n] == k, n % g == 0, (tail, n))
        for tail in ((2, 4, 6), (3, 5), (2, 3, 4, 5)):
            self.assertEqual(staircase_period(tail), increasing_period(tail))
        for tail in ((), (1, 2), (2, 2, 2)):
            with self.assertRaises(ValueError):
                staircase_period(tail)

    def test_minor_cost_against_all_small_shapes(self):
        def strahler(tree):
            if not tree:
                return 1
            x, y = map(strahler, tree)
            return max(x, y)+(x == y)

        for tail in ((), (1,), (2,), (2, 2), (1, 3), (2, 3)):
            for power in (1, 2, 4, 8, 16):
                costs = sparse_staircase_costs(tail, 10, full_minor=power)
                for n in range(1, 11):
                    literal = [next(k for k in range(n+1) if admits_slots(t, (1,)*k+tail))
                               for t in binary_shapes(n) if strahler(t) >= power.bit_length()]
                    self.assertEqual(costs[n], max(literal, default=None), (tail, power, n))
        with self.assertRaises(ValueError):
            sparse_staircase_costs((2, 2), 10, full_minor=3)

    def test_recovery_at_every_order_and_every_subset(self):
        for h in range(1, 7):
            for mask in range(1 << h):
                costs = sparse_staircase_costs(self.profile(h, mask), (3 << h)-1)
                actual = [recovery_cost(h, mask, j) for j in range(1, 3 << h)]
                self.assertEqual(actual, [max(0, x-2) for x in costs[1:]], (h, mask))
        for h, mask, j in ((4, 16, 1), (4, -1, 30), (4, 15, 48), (1, 0, 0)):
            with self.assertRaises(ValueError):
                recovery_cost(h, mask, j)

    def test_closed_prices_on_long_intervals(self):
        for h in (1, 2, 5, 8, 12, 30):
            a = 1 << h
            for step in range(1, h+1):
                mask = 1 << (step-1)
                for j in (2*a, 2*a+1, 5*a//2, 3*a-2, 3*a-1):
                    self.assertEqual(recovery_cost(h, mask, j), compensation_cost(h, step, j))
        # No table of this size is used. The nontrivial prefixes differ
        # by the weight of their cuts throughout both short and long bands.
        h, last = 50, 24
        a, d = 1 << h, 1 << (h-last-1)
        block = a-(1 << last)
        for j in (2*a-d+2, 2*a-1, 2*a, 2*a+123, 3*a-d-1, 3*a-1):
            self.assertEqual(recovery_cost(h, block+13, j)-recovery_cost(h, block+2, j), 11)


if __name__ == "__main__":
    unittest.main()
