"""Finite checks for near-complete images, Theorems 2а through 2е.

The rank-one gradient space is an exact Galerkin model. It exercises the
resolvent algebra and the observation channel, not continuum regularity.
"""

import cmath
import math
import unittest
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from random import Random

from conductivity_extrapolation import _extra_rates, _fill, estimate, extrapolated_masks


def subsets(items):
    for length in range(len(items)+1):
        for group in combinations(items, length):
            yield frozenset(group)


def dot(x, y):
    return sum((u*v for u, v in zip(x, y, strict=True)), Q())


def mul(x, y):
    return tuple(u*v for u, v in zip(x, y, strict=True))


def sub(x, y):
    return tuple(u-v for u, v in zip(x, y, strict=True))


def scale(a, x):
    return tuple(a*v for v in x)


def total(rows, n):
    return tuple(map(sum, zip(*rows, strict=True))) if rows else (Q(),)*n


class Cell:
    """Gradients span one mean-zero vector; the field has mean one."""

    def __init__(self, mode, bits, contrast=3):
        assert sum(mode) == 0 and len(mode) == len(bits)
        self.mode = mode
        self.bits = bits
        self.n = len(bits)
        self.sites = range(self.n)
        self.sets = list(subsets(self.sites))
        self.phase = Q(1, contrast), Q(contrast)
        self.ones = (Q(1),)*self.n
        self.base = self.coeff(set())
        self.field = self.solve(self.base)

    def coeff(self, changed):
        return tuple(self.phase[x ^ (i in changed)] for i, x in enumerate(self.bits))

    def projected(self, a, v):
        return scale(dot(self.mode, v)/dot(self.mode, mul(a, self.mode)), self.mode)

    def solve(self, a):
        return sub(self.ones, self.projected(a, a))

    def value(self, changed):
        a = self.coeff(changed)
        v = self.solve(a)
        return dot(mul(a, v), v)/self.n

    def response(self, changed, v):
        a = self.coeff(changed)
        b = sub(a, self.base)
        return mul(b, sub(v, self.projected(a, mul(b, v))))

    def differences(self, v):
        data = {s: self.response(s, v) for s in self.sets}
        for i in self.sites:
            for s, value in data.items():
                if i in s:
                    data[s] = sub(value, data[s-{i}])
        return data


class EnergyInversion(unittest.TestCase):
    def setUp(self):
        self.cell = Cell((1, -2, 4, -3), (1, 0, 0, 1))

    def test_local_responses_and_subset_recursion(self):
        c = self.cell
        for v in (c.field, (Q(-1), Q(), Q(3), Q(1, 5))):
            differences = c.differences(v)
            for s, u in differences.items():
                projected = c.projected(c.base, u)
                delta = sub(c.coeff(s), c.base)
                lhs = sub(u, scale(-1, mul(delta, projected)))
                rhs = list(mul(delta, v)) if len(s) == 1 else [Q()]*c.n
                for i in s:
                    rhs[i] -= delta[i]*c.projected(c.base, differences[s-{i}])[i]
                self.assertEqual(lhs, tuple(rhs))
                self.assertFalse(any(u[i] for i in c.sites if i not in s))
                self.assertEqual(c.value(s)-c.value(set()),
                                 dot(c.field, c.response(s, c.field))/c.n)
        # Sum the disjoint squared norms in the recurrence in both orders.
        for j in range(2, c.n+1):
            def summand(s, i):
                return (c.projected(c.base, differences[s])[i]
                        * (c.coeff({i})[i]-c.base[i]))**2

            direct = sum(summand(s-{i}, i) for s in c.sets if len(s) == j for i in s)
            regrouped = sum(summand(w, i) for w in c.sets if len(w) == j-1
                            for i in c.sites if i not in w)
            self.assertEqual(direct, regrouped)
            self.assertGreater(direct, 0)

    def test_attribution_to_larger_endpoint_including_ties(self):
        for c in (self.cell, Cell((1, 1, -1, -1), (1, 0, 1, 0))):
            mass = [x*x/c.n for x in c.field]
            d = [c.differences(tuple(x if k == i else Q() for k, x in enumerate(c.field)))
                 for i in c.sites]
            for s in c.sets[1:]:
                parts = [Q()]*c.n
                for i, h in product(s, repeat=2):
                    x = c.field[h]*d[i][s][h]/c.n
                    self.assertEqual(x, c.field[i]*d[h][s][i]/c.n)
                    large, small = sorted((i, h), key=lambda a: (-mass[a], a))
                    parts[large] += x
                    self.assertLessEqual(x*x, mass[large]*d[large][s][small]**2/c.n)
                independently = sum((-1)**(len(s)-len(t))*c.value(t) for t in subsets(s))
                self.assertEqual(sum(parts), independently)
                for i in c.sites:
                    self.assertLessEqual(parts[i]**2, 4*len(s)*mass[i]*dot(d[i][s], d[i][s])/c.n)

    def test_channel_inversion_with_omissions_and_flips(self):
        c = self.cell
        rho, nu = Q(13, 16), Q(1, 17)
        tau = 1-2*nu
        table = {tuple(x ^ (i in s) for i, x in enumerate(c.bits)): c.value(s)
                 for s in c.sets}
        d = {s: dot(c.field, v)/c.n for s, v in c.differences(c.field).items()}
        mean = square = Q()
        for row in product((None, 0, 1), repeat=c.n):
            prob = math.prod(1-rho if y is None else rho*(1-nu if y == x else nu)
                             for x, y in zip(c.bits, row, strict=True))
            z = [Q() if y is None else (y-nu)/(rho*tau) for y in row]
            eta = [(1-2*x)*(v-x) for v, x in zip(z, c.bits, strict=True)]
            direct = sum(val*math.prod(v if y else 1-v for v, y in zip(z, bits, strict=True))
                         for bits, val in table.items())
            error = sum(coef*math.prod(eta[i] for i in s) for s, coef in d.items())
            self.assertEqual(direct-table[c.bits], error)
            mean += prob*direct
            square += prob*error**2
        var = [nu*(1-nu)/(rho*tau**2)+(1-rho)*x/rho for x in c.bits]
        self.assertEqual(mean, table[c.bits])
        self.assertEqual(square, sum(val*val*math.prod(var[i] for i in s)
                                     for s, val in d.items()))

    def test_dual_bound_for_a_mass_preserving_swap(self):
        for bits in product((0, 1), repeat=4):
            c = Cell(self.cell.mode, bits)
            for i, j in permutations(c.sites, 2):
                if bits[i] or not bits[j]:
                    continue
                a, b = c.base, c.coeff({i, j})
                flux = mul(a, c.field)
                price = sum((u-u*u/v)*e*e for u, v, e in zip(a, b, c.field, strict=True))/c.n
                gap = c.value({i, j})-c.value(set())-price
                diff = sub(c.solve(b), tuple(w/t for w, t in zip(flux, b, strict=True)))
                self.assertEqual(gap, dot(mul(b, diff), diff)/c.n)
                self.assertGreaterEqual(gap, 0)


class HiddenEnergy(unittest.TestCase):
    def test_mass_tilt_and_posterior_orientations(self):
        for h in (1, 2, 4):
            z = Q(1, 9)
            laws = defaultdict(dict)
            left = right = Q()
            for plus in combinations(range(2*h), h):
                a = tuple(int(i in plus) for i in range(h))
                b = tuple(int(i+h in plus) for i in range(h))
                s = sum(a)
                weight = z**s
                left += s*s*weight
                right += z*(h-s)**2*weight
                sums = tuple(x+y for x, y in zip(a, b, strict=True))
                laws[sums][tuple(v for t, v in zip(sums, a, strict=True) if t == 1)] = weight
            self.assertEqual(left, right)
            for sums, choices in laws.items():
                self.assertEqual(len(choices), 2**sums.count(1))
                for word, weight in choices.items():
                    self.assertEqual(weight/sum(choices.values()), z**sum(word)/(1+z)**len(word))

    def test_clipped_covariance_by_successive_revelation(self):
        # A small clipping level makes the nonlinear branches visible.
        p = Q(1, 5)
        size = 4
        rows = {}
        for bits in product((0, 1), repeat=size):
            c = Cell((1, 3, -2, 5, 1, -1, -3, -4), bits+tuple(1-x for x in bits))
            score = (sum(bits)-size*p)/2
            g = min(Q(1), max(-Q(1), score))
            rows[bits] = p**sum(bits)*(1-p)**(size-sum(bits)), c.value(set()), g

        def average(prefix, column):
            terms = [v for key, v in rows.items() if key[:len(prefix)] == prefix]
            return sum(r[0]*r[column] for r in terms)/sum(r[0] for r in terms)

        cov = sum(w*f*g for w, f, g in rows.values())-average((), 1)*average((), 2)
        total_cov = Q()
        clipped = False
        for i in range(size):
            for prefix in product((0, 1), repeat=i):
                prob = p**sum(prefix)*(1-p)**(i-sum(prefix))
                df, dg = [average(prefix+(1,), col)-average(prefix+(0,), col) for col in (1, 2)]
                self.assertLessEqual(0, dg)
                self.assertLessEqual(dg, Q(1, 2))
                clipped |= dg < Q(1, 2)
                total_cov += p*(1-p)*prob*df*dg
        self.assertTrue(clipped)
        self.assertNotEqual(cov, 0)
        self.assertEqual(cov, total_cov)

    def test_pair_selection_after_erasures_or_one_flip(self):
        for n, h in ((8, 2), (10, 4)):
            for k in range(2, n):
                pairs = defaultdict(Q)
                expected = Q()
                for missing in combinations(range(n), k):
                    options = [(i, j) for i in missing if i < h for j in missing if h <= j < 2*h]
                    expected += Q(len(options), math.comb(n, k))
                    for pair in options:
                        pairs[pair] += Q(1, len(options)*math.comb(n, k))
                self.assertEqual(expected, Q(k*(k-1)*h*h, n*(n-1)))
                self.assertEqual(len(pairs), h*h)
                self.assertEqual(len(set(pairs.values())), 1)
        for nu in (Q(1, 9), Q(1, 3)):
            for bit in (0, 1):
                hidden = {}
                for i in (0, 1):
                    shown = (bit ^ i, (1-bit) ^ (1-i))
                    hidden[shown] = nu*(1-nu)
                self.assertEqual(hidden, {(0, 0): nu*(1-nu), (1, 1): nu*(1-nu)})

    def test_two_splits_and_critical_exponent(self):
        for ell in (Q(3, 2), Q(2), Q(3), Q(5)):
            p = 2*ell/(ell-1)
            for a in (Q(9, 8), Q(5, 4), Q(7, 5)):
                f = (ell-1)/(ell*a-1)
                g = (ell-a)/(a*(ell-1))
                self.assertEqual((1-f)/ell+f*a, 1)
                self.assertEqual((1-g)/ell+g, 1/a)
                self.assertEqual(f*g, (ell-a)/(a*(ell*a-1)))
                self.assertEqual(f*g*(ell-1/a)/((1/a)*(ell/a-1)), 1)
                self.assertEqual((ell/(ell+1))/ell+ell/(ell+1), 1)
            self.assertEqual(-1/(ell-1)-1-ell/(ell-1), -p)
            self.assertEqual(1-2/p, 1/ell)
            self.assertEqual(p < 4, ell**2 > 4)
            for power in (12, 24, 48, 96):
                # A constant step size would accumulate unbounded log error.
                delta = 1/math.sqrt(1+power)
                a = math.exp(delta)
                steps = math.ceil(power/(float(p)*delta))
                log_h = math.log((float(ell)-a)/(a*(float(ell)*a-1)))
                self.assertLess(abs(steps*log_h+power), 7)
                self.assertLess(abs(steps*delta-power/float(p)), delta+1e-12)


class InterfaceEstimates(unittest.TestCase):
    def test_calibration_for_gradient_and_flux(self):
        # Nonparallel rational examples, using pairs with |G +/- J| integral.
        for a, b in ((5, 1), (3, 3), (5, 7), (1, 5)):
            plus = (Q(3*a, 5), Q(4*a, 5), Q())
            minus = (Q(), Q(), Q(b))
            field = scale(Q(1, 2), sub(plus, scale(-1, minus)))
            flux = scale(Q(1, 2), sub(plus, minus))
            big, small = Q(a+b, 2), Q(a-b, 2)
            self.assertEqual(dot(field, flux), big*small)
            for r in (Q(1, 2), Q(1), Q(3), Q(6)):
                value = dot(field, flux)-max(Q(), big-r)*(small-r)
                if dot(field, field) <= r*r:
                    self.assertGreaterEqual(value, dot(field, flux))
                for z in (scale(r/a, plus), scale(r/b, minus)):
                    self.assertEqual(dot(z, z), r*r)
                    self.assertGreaterEqual(value, dot(z, plus)-dot(z, z))
                if big > r:
                    self.assertEqual(value, r*a-r*r)

    def test_transmission_tent_in_all_tangential_directions(self):
        def distortion(field, flux):
            plus = sub(field, scale(-1, flux))
            minus = sub(field, flux)
            return dot(minus, minus)-lam**2*dot(plus, plus)

        for ell in (Q(5, 4), Q(2), Q(7, 2)):
            lam = (ell-1)/(ell+1)
            for current, tangent in ((Q(2), (0,)), (Q(), (3, 4)), (Q(2), (1, -2, 3))):
                n = (Q(1),)+(Q(),)*len(tangent)
                fields = [(current/a,)+tangent for a in (ell, 1/ell)]
                fluxes = [scale(a, x) for a, x in zip((ell, 1/ell), fields, strict=True)]
                dg, dj = sub(*fields), sub(*fluxes)
                self.assertEqual(dot(dg, dj), 0)
                self.assertEqual(dg, scale(dg[0], n))
                self.assertEqual(dot(n, dj), 0)
                expected = -(1-lam**2)*(dot(dg, dg)+dot(dj, dj))/4
                self.assertLess(expected, 0)
                for i, sign in enumerate((-1, 1)):
                    self.assertEqual(distortion(fields[i], fluxes[i]), 0)
                    for slope in (Q(), Q(1, 100), Q(-1, 100)):
                        grad = (Q(sign), slope)+(Q(),)*(len(tangent)-1)
                        rotated = sub(scale(dot(n, grad), dj), scale(dot(dj, grad), n))
                        self.assertEqual(dot(grad, rotated), 0)
                        field = sub(fields[i], scale(-dg[0]/2, grad))
                        flux = sub(fluxes[i], scale(Q(-1, 2), rotated))
                        self.assertLess(distortion(field, flux), 0)
                        if not slope:
                            self.assertEqual(distortion(field, flux), expected)

    def test_tail_identity_and_critical_power(self):
        for ell in (Q(7, 6), Q(2), Q(5)):
            exponent = 2*ell/(ell-1)
            gamma = 1/ell
            self.assertEqual(4/exponent-1, 1-2*gamma)
            self.assertEqual((1-gamma)*(2-exponent/2), 1-2*gamma)
            for r in (Q(0), Q(1), Q(5, 3), Q(8)):
                for big, small in ((Q(5, 2), Q(4, 3)), (Q(4), Q(1)), (Q(3), Q(-1))):
                    w = max(0, big-r)
                    residual = small-big/ell
                    self.assertEqual(ell*w*(small-r), w*w-(ell-1)*r*w+ell*w*residual)
                    self.assertEqual((exponent-2)*(ell-1), 2)

    def test_uniform_transition_integral_and_level_sums(self):
        for h in (-0.8, -1e-9, 0, 1e-9, 0.7):
            for levels in (3, 8, 17, 51):
                log_b = levels*math.log(2)
                integral = math.expm1(h*log_b)/h if h else log_b
                dyadic = sum(2**(j*h) for j in range(levels))
                self.assertLessEqual(dyadic/2, integral/math.log(2))
                self.assertLessEqual(integral/math.log(2), 2*dyadic)
                if abs(h) <= 1e-9:
                    self.assertAlmostEqual(integral/log_b, 1, places=6)


class PilotAndAlternatives(unittest.TestCase):
    def test_thinning_and_conditional_pilot_distribution(self):
        n, k = 6, 1
        u = Q(k, n)
        read = 1-4*u
        posterior = Q(1, 2)/(1-2*u)
        success = 1-(1-2*u)**n
        mass = Q()
        for row in product("IMR", repeat=n):  # pilot, missing, other read
            pilots, missed, other = map(row.count, "IMR")
            joint = Q(1, 2)**n*(1-read)**missed*read**other
            if missed < k:
                continue
            # Sum the probabilities over compatible original omissions.
            count = Q(math.comb(n, missed))*(2*u)**missed*(1-2*u)**(n-missed)/success
            thinned = Q(math.comb(missed, k), math.comb(n, k)*math.comb(n-k, missed-k))
            conditional = count*thinned*posterior**pilots*(1-posterior)**other
            self.assertEqual(conditional, joint/success)
            mass += conditional
        self.assertEqual(mass, 1)

    def test_pilot_channel_reuses_a_noisy_neighbour(self):
        c = Cell((2, -1, -1), (0, 0, 1))
        rho, nu = Q(4, 5), Q(1, 12)
        tau = 1-2*nu
        d = {s: dot(c.field, v)/c.n for s, v in c.differences(c.field).items()}
        # Index zero is the common pilot. Fix its value before taking variances.
        err = Q()
        for pilot in (0, 1):
            pilot_error = (pilot-nu)/tau
            expected = d[frozenset({0})]*pilot_error
            coeffs = {s: d[s]+pilot_error*d[s | {0}] for s in subsets((1, 2)) if s}
            variances = {i: nu*(1-nu)/(rho*tau*tau)+(1-rho)/rho*(c.bits[i]-pilot)**2
                         for i in (1, 2)}
            first = second = Q()
            for row in product((None, 0, 1), repeat=2):
                weight = Q(1)
                eta = [pilot_error]
                for i, y in enumerate(row, 1):
                    truth = c.bits[i]
                    weight *= 1-rho if y is None else rho*(1-nu if y == truth else nu)
                    value = pilot if y is None else pilot+((y-nu)/tau-pilot)/rho
                    eta.append((1-2*truth)*(value-truth))
                change = sum(v*math.prod(eta[i] for i in s) for s, v in d.items())
                first += weight*change
                second += weight*(change-expected)**2
            self.assertEqual(first, expected)
            self.assertEqual(second, sum(v*v*math.prod(variances[i] for i in s)
                                         for s, v in coeffs.items()))
            err += first*(nu if pilot else 1-nu)
        self.assertEqual(err, 0)

    def test_sparse_swaps_likelihood_second_moment(self):
        nu = Q(1, 10)
        lam = 1+(1-2*nu)**2/(nu*(1-nu))
        bits = (0, 0, 1, 1, 1)
        swaps = {}
        probs = (Q(1, 4), Q(1, 6))
        for s in subsets(range(2)):
            weight = math.prod(p if i in s else 1-p for i, p in enumerate(probs))
            for b in combinations(range(2, 5), len(s)):
                swaps[s.union(b)] = weight/math.comb(3, len(s))
        self.assertEqual(sum(swaps.values()), 1)
        for u in swaps:
            self.assertEqual(sum(x ^ (i in u) for i, x in enumerate(bits)), sum(bits))

        def likelihood(sample, changed):
            return math.prod(1-nu if y == (bits[i] ^ (i in changed)) else nu
                             for i, y in enumerate(sample))

        direct = Q()
        for sample in product((0, 1), repeat=5):
            mix = sum(p*likelihood(sample, u) for u, p in swaps.items())
            direct += mix**2/likelihood(sample, set())
        self.assertEqual(direct, sum(p*q*lam**len(u & v) for u, p in swaps.items()
                                     for v, q in swaps.items()))
        self.assertGreater(direct, 1)

    def test_fixed_size_overlap_bound_and_rare_head(self):
        for nu in (Q(1, 5), Q(1, 8)):
            lam = 1+(1-2*nu)**2/(nu*(1-nu))
            for n in range(2, 9):
                for a, b in product(range(n+1), repeat=2):
                    fixed = set(range(a))
                    actual = sum(lam**len(fixed.intersection(s))
                                 for s in combinations(range(n), b))/math.comb(n, b)
                    self.assertLessEqual(actual, (1+(lam-1)*b/n)**a)
            for size in range(1, math.ceil(1/nu)+1):
                null = nu*(1-nu)**(size-1)
                weighted = nu/2*(1-nu)**size
                self.assertLessEqual(size*nu/2, 1)
                self.assertGreaterEqual(min(null, weighted), nu/8)


class ContrastTail(unittest.TestCase):
    def test_rotated_tail_minorant_across_both_thresholds(self):
        # Pointwise inequality (20r1), including both kinks in y.
        def calibration(x, y, r):
            return max(Q(), x+y-2*r)*(x-y-2*r)/4

        for lam, r in product((Q(1, 5), Q(1, 3), Q(3, 4)), (Q(1), Q(5, 3))):
            h = 2*r*lam/(1+lam)
            for x in (Q(), Q(1), 2*r/(1+lam), Q(2), Q(8)):
                for y in (Q(), lam*x, h, max(Q(), 2*r-x), Q(1), Q(4)):
                    correction = max(0, (lam*x)**2-h**2)-max(0, y**2-h**2)
                    lower = calibration(x, lam*x, r)+correction/4
                    self.assertGreaterEqual(calibration(x, y, r), lower)
                    if y == lam*x:
                        self.assertEqual(calibration(x, y, r), lower)

    def test_complex_midpoint_and_angular_loss(self):
        for radius in (0.3, 0.6, 0.8):
            real_q = radius/(1+math.sqrt(1-radius**2))
            for step in range(16):
                angle = math.pi*step/8
                zeta = radius*cmath.exp(1j*angle)
                q = zeta/(1+cmath.sqrt(1-zeta*zeta))
                plus = (1+zeta)/cmath.sqrt(1-zeta*zeta)
                # The cross terms between z/2 and z^3/8 already suffice.
                gap = real_q**2-abs(q)**2
                self.assertGreaterEqual(gap+1e-14, radius**4*math.sin(angle)**2/4)
                current, tangent = 2-1j, 3+4j
                for a, sign in ((plus, 1), (1/plus, -1)):
                    for g, flux in ((current/a, current), (tangent, a*tangent)):
                        self.assertAlmostEqual(abs(g-flux+q*sign*(g+flux)), 0)
                avg = (plus+1/plus)/2
                for g, flux, sign in ((avg*current, current, 1), (tangent, avg*tangent, -1)):
                    self.assertAlmostEqual(abs(g-flux-q*q*sign*(g+flux)), 0)

    def test_logarithmic_derivative_and_dual_weights(self):
        def exponent(theta, s):
            r = float(theta)*math.exp(s)
            return 1-math.sqrt((1-r)/(1+r))

        for ell in (Q(3, 2), Q(2), Q(3), Q(5)):
            kappa = ell*ell
            theta = (kappa-1)/(kappa+1)
            sigma = theta/((1-theta**2)*ell)
            self.assertEqual(sigma, (kappa**2-1)/(4*ell**3))
            if kappa == 4:
                self.assertEqual(sigma, Q(15, 32))
            power = 1-1/ell
            dual = 1/(1-power)
            self.assertEqual(1-2/dual, 2*power-1)
            # Differentiate the real exponent independently on a log scale.
            estimate_slope = (exponent(theta, 1e-6)-exponent(theta, -1e-6))/2e-6
            self.assertAlmostEqual(estimate_slope, float(sigma), places=7)

    def test_cauchy_cutoff_in_the_galerkin_model(self):
        c = Cell((1, -2, 4, -3), (1, 0, 0, 1))
        signs = tuple(2*x-1 for x in c.bits)
        theta = Q(3, 5)
        direction = c.ones
        prefix = Q(1)
        for j in range(1, 7):
            prefix += (-1)**(j-1)*theta**j*dot(signs, direction)/c.n
            direction = c.projected(c.ones, mul(signs, direction))
        # Recompute the field at the target contrast.
        a = tuple(1+theta*y for y in signs)
        full = dot(a, c.solve(a))/c.n
        self.assertNotEqual(prefix, full)
        for radius in (0.5, 0.72):
            answer = 0j
            for i in range(256):
                z = radius*cmath.exp(2j*math.pi*i/256)
                a = tuple(1+z*y for y in signs)
                response = dot(a, c.solve(a))/c.n
                ratio = theta/z
                kernel = (1-ratio**7)/(1-ratio) if radius < theta else ratio**7/(1-ratio)
                answer += response*kernel/256
            goal = prefix if radius < theta else full-prefix
            self.assertLess(abs(answer-float(goal)), 1e-12)

    def test_integrated_calibration_at_the_fourth_moment(self):
        for x, y in product(map(Q, range(10)), repeat=2):
            big, small = (x+y)/2, (x-y)/2
            # Integrate r (big-r) (small-r) up to big.
            integral = big*small*big**2/2-(big+small)*big**3/3+big**4/4
            self.assertEqual(192*integral, (x+y)**3*(x-3*y))
            self.assertLessEqual(x**4-81*y**4, Q(27, 16)*192*integral)
            if x == 3*y:
                self.assertEqual(integral, 0)

    def test_cayley_reflection_with_the_constant_mode(self):
        mode = (1, -2, 1)
        for bits in product((0, 1), repeat=3):
            c = Cell(mode, bits)
            signs = tuple(2*x-1 for x in bits)
            for q in (Q(-1, 4), Q(1, 3), Q(2, 5)):
                theta = 2*q/(1+q*q)
                coeff = tuple((1+q*y)/(1-q*y) for y in signs)
                self.assertEqual(coeff, tuple((1+theta*y)*(1+q*q)/(1-q*q) for y in signs))
                field = c.solve(coeff)
                current = mul(coeff, field)
                w, h = sub(field, scale(-1, current)), sub(field, current)
                reflected = sub(scale(2, c.projected(c.ones, h)), h)
                self.assertEqual(h, scale(-q, mul(signs, w)))
                self.assertEqual(w, sub(scale(2, c.ones), scale(-1, reflected)))
                self.assertEqual(theta < Q(3, 5), q < Q(1, 3))

    def test_sparse_levels_for_the_critical_tail(self):
        # z=2**(16*l); the range [sqrt(z),z**(3/4)] contains 4*l+1 levels.
        for ell in (1, 3, 8):
            z = 2**(16*ell)
            levels = range(8*ell, 12*ell+1)
            self.assertEqual(len(levels), 4*ell+1)
            for power in levels:
                b = 2**power
                self.assertTrue(z <= b*b and b**4 <= z**3)
                # (b**(3/8)/sqrt(b))**16 <= 1/z.
                self.assertLessEqual(Q(1, b*b), Q(1, z))
                # A fixed fraction of the prescribed pixels cannot all have
                # fourth moment above b**(3/2) at the smaller contrast.
                self.assertLessEqual(Q(1, b**3), Q(1, b**2*2**(8*ell)))


class FreeOrders(unittest.TestCase):
    def test_transfer_of_intervals_across_the_critical_ratio(self):
        # Finite series: put all remaining mass of the geometric law on
        # the last endpoint. Verify both Abel identities coefficientwise.
        end = 12
        for r in (Q(2, 3), Q(19, 20), Q(21, 20), Q(4, 3)):
            for j in range(2, end):
                if r < 1:
                    weights = {n: (1-r)*r**n for n in range(j+1, end)}
                    weights[end] = r**end
                    self.assertEqual(sum(weights.values()), r**(j+1))
                    for h in range(2, end+1):
                        self.assertEqual(sum(w for n, w in weights.items() if j < h <= n),
                                         r**h if j < h else 0)
                    mean = sum(w*(n-j) for n, w in weights.items())/sum(weights.values())
                    self.assertLessEqual(mean, 1/(1-r))
                else:
                    weights = {1: r**2, **{l: (r-1)*r**l for l in range(2, j)}}
                    self.assertEqual(sum(weights.values()), r**j)
                    for h in range(2, end+1):
                        self.assertEqual(sum(w for l, w in weights.items() if l < h <= j),
                                         r**h if h <= j else 0)
                    mean = sum(w*(j-l) for l, w in weights.items())/sum(weights.values())
                    self.assertLessEqual(mean, 1/(1-1/r))

    def test_uniform_level_ranges_and_mass_ratio(self):
        for t in (128, 512, 2048):
            for delta in (-0.01, -1/t, 0, 1/t, 1/(2*math.sqrt(t))):
                w = min(t, 1/abs(delta)) if delta else t
                q = t if delta > 0 else w
                self.assertGreaterEqual(w, math.sqrt(q))
                logs = [m*math.log(2) for m in range(math.ceil(q/math.log(2))+1)
                        if q-2*w/3 <= m*math.log(2) <= q-w/3]
                self.assertLessEqual(abs(len(logs)-w/(3*math.log(2))), 1)
                for x in logs:
                    # Compare the mass and the maximum energy to the scale
                    # common to all levels without evaluating exp(t).
                    self.assertLessEqual(abs(delta*x-max(delta, 0)*t), 2/3+1e-12)
                    self.assertLessEqual((x-t)/2, -w/6+1e-12)
                for centre in (0, q/3, q/2, 3*q):
                    step = math.log(2)/math.sqrt(q)
                    total_weight = sum(math.exp(-abs(x-centre)/math.sqrt(q)) for x in logs)
                    self.assertLessEqual(total_weight, 2/(-math.expm1(-step)))

    def test_condition_before_switching_an_energy_level(self):
        # A simultaneous change on level 2 is charged to its own input
        # field. Reusing the unperturbed field would give different prices.
        c = Cell((1, 2, -4, 1), (0, 0, 0, 1))
        p = (Q(1, 5), Q(1, 7), Q(1, 11))
        means = []
        for i_changed in (False, True):
            previous = {0} if i_changed else set()
            field = c.solve(c.coeff(previous))
            actual = Q()
            for chosen in subsets([1, 2]):
                weight = math.prod(p[i] if i in chosen else 1-p[i] for i in (1, 2))
                actual += weight*abs(c.value(previous | chosen)-c.value(previous))
            # Only strengthen the coefficient, so the old primal field
            # supplies an upper bound for each subset, including both sites.
            prices = [(c.phase[1]-c.phase[0])*field[i]**2/c.n for i in (1, 2)]
            cap = dot(p[1:], prices)
            self.assertTrue(0 < actual <= cap <= max(p[1:])*sum(prices))
            means.append(cap)
        self.assertNotEqual(*means)

    def test_two_step_cauchy_kernel_at_both_saddles(self):
        for s in (-0.1, 0.0, 0.1):
            for step in range(33):
                phi = math.pi*step/16
                z = cmath.exp(-s-1j*phi)
                self.assertAlmostEqual(abs(z*z-1)**2,
                                       math.expm1(-2*s)**2+4*math.exp(-2*s)*math.sin(phi)**2)
        self.assertEqual(abs((-1)**2-1), 0)
        self.assertEqual(abs((-1)-1), 2)

    def test_same_parity_block_telescopes_in_actual_coefficients(self):
        c = Cell((1, 2, -4, 1), (1, 1, 0, 0))
        signs = tuple(2*x-1 for x in c.bits)
        for theta in (Q(2, 3), Q(4, 5)):
            coeff = {}
            v = c.ones
            for j in range(1, 34):
                coeff[j] = (-1)**(j-1)*theta**j*dot(signs, v)/c.n
                v = c.projected(c.ones, mul(signs, v))
            self.assertNotEqual(coeff[3], 0)
            for r in (1, 2, 3, 8):
                for start in range(2, 35-2*r, 2*r):
                    error = sum(coeff[j] for j in range(start, start+2*r))
                    error -= r*(coeff[start]+coeff[start+1])
                    diffs = [(r-1-i, coeff[j+2]-coeff[j]) for i in range(r-1)
                             for j in (start+2*i, start+2*i+1)]
                    self.assertEqual(error, sum(w*d for w, d in diffs))
                    self.assertLessEqual(abs(error), (r-1)*sum(abs(d) for _, d in diffs))

    def test_packing_and_common_blocks_at_noninteger_centres(self):
        for t in (100, 400, 900):
            k = [6+0.01*i for i in range(151)]+[12, 17]
            def sigma(x):
                return (x*x-1)/(4*x**1.5)
            separated = []
            for x in k:
                if not separated or x-separated[-1] >= 1/math.sqrt(t):
                    separated.append(x)
            for x in k:
                self.assertLess(min(abs(x-y) for y in separated), 1/math.sqrt(t)+1e-12)
                self.assertLessEqual(min(abs(sigma(x)-sigma(y)) for y in separated),
                                     1/math.sqrt(t))
            for r in (1, math.isqrt(t)):
                retained = set()
                for x in k:
                    centre = t*sigma(x)
                    bounds = centre-2*math.sqrt(t), centre+2*math.sqrt(t)
                    retained.update(2+(j-2)//(2*r)*2*r for j in
                                    range(max(2, math.ceil(bounds[0])), math.floor(bounds[1])+1))
                self.assertLessEqual(len(retained), len(separated)*(2+3*math.sqrt(t)/r))
                for start in retained:
                    self.assertTrue(any(abs(j-t*sigma(x)) <= 2*math.sqrt(t) for x in k
                                        for j in range(start, start+2*r)))


class FilledImageExtrapolation(unittest.TestCase):
    def test_two_solve_and_higher_order_weights(self):
        bits = (0, 1, 1, 0)*4
        readings = (None,)+bits[1:-1]+(None,)
        for n in (2, 3, 4):
            rows = list(extrapolated_masks(readings, 4, 2, 8, Q(1, 16), rng=Random(97), n=n))
            self.assertEqual(len(rows), n)
            self.assertTrue(all(len(row) == 16 and set(row) <= {0, 1} for _, row in rows))
            weights = [w for w, _ in rows]
            self.assertEqual(sum(map(abs, weights)), 2**n-1)
            for j in range(n):
                self.assertEqual(sum(w*l**j for l, w in enumerate(weights, 1)), int(j == 0))
            if n == 2:
                self.assertEqual(weights, [2, -1])
            calls = []

            def solve(mask, log=calls):
                log.append(mask)
                return Q(sum(mask), 16)

            got = estimate(readings, 4, 2, 8, Q(1, 16), solve, rng=Random(97), n=n)
            self.assertEqual(calls, [row for _, row in rows])
            self.assertEqual(got, sum(w*Q(sum(row), 16) for w, row in rows))

    def test_exact_mass_at_one_omission_and_invalid_inputs(self):
        for i in range(9):
            bits = (1, 0, 0)*3
            image = (*bits[:i], None, *bits[i+1:])
            self.assertEqual(list(extrapolated_masks(image, 3, 2, 3, 0, rng=Random(1))), [(1, bits)])
        bad = (None, 1, 1, 1)
        self.assertEqual(list(extrapolated_masks(bad, 2, 2, 2, Q(1, 8), rng=Random(1))),
                         [(1, (0, 1, 1, 1))])
        for sample, nu in (((None,)*4, 0), ((0, 1, 0, 1), Q(2, 5)), ((0, 1, 2, 1), 0)):
            with self.assertRaises(ValueError):
                list(extrapolated_masks(sample, 2, 2, 2, nu, rng=Random(1)))

    def test_block_completion_and_per_pixel_composition(self):
        self.assertEqual(_fill((None, 1, None, None, 1), 2), (1,)*5)
        self.assertEqual(_fill((0, None, 1, None, None, None), 2), (0, 0, 1, 1, 0, 0))
        for n in (2, 3, 4):
            for length in range(n, 3*n+1):
                for bit in (0, 1):
                    image = [bit]*length
                    for i in range(length):
                        self.assertEqual(_fill(image[:i]+[None]+image[i+1:], n), tuple(image))
        u, nu = Q(1, 13), Q(2, 23)
        for level in range(1, 6):
            erase, flip = _extra_rates(u, nu, level)
            self.assertEqual(2*u+(1-2*u)*erase, level*2*u)
            self.assertEqual(nu*(1-flip)+(1-nu)*flip, level*nu)

    def test_cancellation_of_first_variation_with_filling(self):
        # Enumerate the law as a polynomial in the common noise multiplier.
        bits = (0, 1, 1, 0)
        c = Cell((1, 3, -2, -2), bits)
        coef = [Q() for _ in range(9)]
        u, nu = Q(1, 13), Q(1, 11)
        for row in product((None, 0, 1), repeat=4):
            poly = [Q(1)]
            for x, y in zip(bits, row, strict=True):
                if y is None:
                    factor = (0, 2*u)
                elif y == x:
                    factor = (1, -2*u-nu, 2*u*nu)
                else:
                    factor = (0, nu, -2*u*nu)
                updated = [Q()]*(len(poly)+len(factor)-1)
                for i, a in enumerate(poly):
                    for j, b in enumerate(factor):
                        updated[i+j] += a*b
                poly = updated
            value = c.value({i for i, bit in enumerate(_fill(row, 2)) if bit != bits[i]})
            for i, a in enumerate(poly):
                coef[i] += a*value
        self.assertEqual(coef[0], c.value(set()))
        self.assertNotEqual(coef[1], 0)
        for n in (2, 3):
            corrected = [a*sum((-1)**(l-1)*math.comb(n, l)*l**i for l in range(1, n+1))
                         for i, a in enumerate(coef)]
            self.assertEqual(corrected[:n], [coef[0]]+[0]*(n-1))
            self.assertNotEqual(corrected[n], 0)

    def test_restored_block_martingale_identity(self):
        bits = (0, 1, 1, 0)
        c = Cell((1, 2, -4, 1), bits)
        dist = defaultdict(Q)
        for row in product((None, 0, 1), repeat=4):
            w = math.prod(Q(1, 5) if y is None else Q(7 if y == x else 1, 10)
                          for x, y in zip(bits, row, strict=True))
            dist[_fill(row, 2)] += w
        self.assertEqual(sum(dist.values()), 1)
        values = {row: c.value({i for i, x in enumerate(row) if x != bits[i]}) for row in dist}

        def mean(prefix, table):
            items = [(w, table[row]) for row, w in dist.items() if row[:len(prefix)] == prefix]
            return sum(w*f for w, f in items)/sum(w for w, _ in items)

        increments = defaultdict(Q)
        for start in (0, 2):
            diff = {row: f-values[row[:start]+bits[start:start+2]+row[start+2:]]
                    for row, f in values.items()}
            for row in values:
                increments[row] += mean(row[:start+2], diff)-mean(row[:start], diff)
        for row, f in values.items():
            self.assertEqual(increments[row], f-mean((), values))


if __name__ == "__main__":
    unittest.main()
