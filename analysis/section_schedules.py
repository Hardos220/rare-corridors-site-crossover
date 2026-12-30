"""Exact finite recursions for conductivity trees (Theorems 22-33).

Profiles are nonnegative integer tuples. A zero disallows observations in a
round. Counts are numbers of leaves; none of these tests simulate the PDE.
"""
from dataclasses import dataclass
from functools import cache, lru_cache
from itertools import pairwise
from math import gcd


def cuts(profile):
    """(full prefix, discounted profile, discounted prefix) at each deadline."""
    for t in range(1, len(profile)+1):
        early = tuple(x-1 for x in profile[:t] if x > 1)
        yield profile[:t], early+profile[t:], early


@dataclass(frozen=True)
class Schedule:
    """One-based round, zero-based guide and main child; leaves only use `end`."""

    end: int
    guide: int | None = None
    main: int | None = None
    children: tuple["Schedule", ...] = ()

    def orders(self, levels):
        """Worst-case list lengths before reusing coincident sections, by round."""
        if levels < 1:
            raise ValueError("a positive number of levels is required")
        if not self.children:
            return (0,) * (self.end-1) + (1,)
        sizes = [0] * self.end
        deadline = self.children[self.guide].end
        for i, child in enumerate(self.children):
            for t, n in enumerate(child.orders(levels), 1):
                sizes[t-1] += n * (levels if i != self.main and t <= deadline else 1)
        return tuple(sizes)


def ordered_schedule(tree, profile):
    """Construct a schedule of Theorem 22, or return None.

    A leaf is (), an internal node is a tuple of at least two children.
    Keep zero slots here: a returned plan refers to the original rounds.
    The first completed guide is always optimal for each fixed pair of
    roles, since delaying it only removes options for the other children.
    """
    if any(x < 0 for x in profile):
        raise ValueError("negative profile")

    @cache
    def find(node, budget):
        if not node:
            return next((Schedule(i) for i, x in enumerate(budget, 1) if x), None)
        if len(node) == 1:
            raise ValueError("unary node")
        best = None
        for e in (0, len(node)-1):
            for w in (e, *range(1, len(node)-1)):
                discounted = tuple(max(0, k-1) for k in budget)
                guide = find(node[e], budget if w == e else discounted)
                if guide is None:
                    continue
                t = guide.end
                side = discounted[:t]+budget[t:]
                children = tuple(guide if i == e else find(v, budget if i == w else side)
                                 for i, v in enumerate(node))
                if None not in children:
                    end = max(v.end for v in children)
                    if best is None or end < best.end:
                        best = Schedule(end, e, w, children)
        return best

    return find(tree, tuple(profile))


def first_ordered_obstructions(profiles, limit, *, binary=False):
    """First infeasible size per profile, omitting answers above ``limit``.

    A tree stores the set of profiles it accepts. A forest of interior
    children stores profiles accepted by all, and by all except at most one.
    Only inclusion-minimal sets (or pairs of sets) of each size are needed.
    """
    initial = {p: tuple(i for i in p if i) for p in profiles}
    if any(i < 0 for p in initial for i in p):
        raise ValueError("negative profile")
    if limit < 1:
        return {}
    targets = set(initial.values())
    pending = list(targets)
    closure = {()}
    while pending:
        p = pending.pop()
        if p not in closure:
            closure.add(p)
            pending.extend(q for triple in cuts(p) for q in triple)
    bits = {p: 1 << i for i, p in enumerate(sorted(closure))}
    full = sum(bits.values())
    # Keep one bit per cut, grouped in a contiguous block per output profile.
    inputs = [{}, {}, {}, {}]
    blocks = []
    index = 0
    for p, key in bits.items():
        start = index
        for left, right, guide in cuts(p):
            for column, item in zip(inputs, (left, right, guide, p), strict=True):
                bit = bits[item]
                column[bit] = column.get(bit, 0) | (1 << index)
            index += 1
        if p:
            blocks.append((key, ((1 << len(p))-1) << start))

    @cache
    def expand(mask, column):
        # Each cut has precisely one input bit in this column. Grouping
        # repeated inputs avoids scanning a long prefix of ones per tree.
        return sum(positions for bit, positions in inputs[column].items() if mask & bit)

    @cache
    def edges(x, y):
        a, b = expand(x, 1), expand(y, 1)
        return (expand(x, 0) & b | expand(y, 0) & a,
                expand(x, 2) & b | expand(y, 2) & a)

    @cache
    def merge(x, y, every, except_one):
        edge, inside = edges(x, y)
        valid = edge & expand(every, 1)
        if not binary:
            valid |= inside & expand(every, 3) & expand(except_one, 1)
        return sum(key for key, block in blocks if valid & block)

    forests = [[(full, full)]]
    trees = [[], [full ^ bits[()]]]
    found = {(): 1}
    for n in range(2, limit+1):
        if not binary and n > 2:
            # The largest interior forest needed has n-2 leaves.
            pairs = {(a & x, a | (b & x)) for j in range(1, n-1)
                     for x in trees[j] for a, b in forests[n-2-j]}
            minimal = []
            for a, b in sorted(pairs, key=lambda ab: ab[0].bit_count()+ab[1].bit_count()):
                if not any(c & a == c and d & b == d for c, d in minimal):
                    minimal.append((a, b))
            forests.append(minimal)
        possible = {merge(x, y, a, b)
                    for i in range(1, n//2+1)
                    for j in range(n-i if binary else i, n-i+1)
                    for x in trees[i] for y in trees[j] for a, b in forests[n-i-j]}
        trees.append([x for x in possible if not any(y != x and y & x == y for y in possible)])
        for p in targets-found.keys():
            if any(not x & bits[p] for x in trees[-1]):
                found[p] = n
        if targets <= found.keys():
            break
    return {p: found[q] for p, q in initial.items() if q in found}


@dataclass(frozen=True)
class PreliminaryLaw:
    """Certificate for every prefix of ones, for a fixed nonempty tail."""

    tail: tuple[int, ...]
    first: int
    saving: int
    critical_sizes: tuple[int, ...]
    initial: tuple[int, ...]

    @property
    def period(self):
        return gcd(*self.critical_sizes)

    def last_order(self, k):
        """Return both J_o(1^k,tail)-1 and J_2(1^k,tail)-1."""
        if k < 0:
            raise ValueError("negative number of preliminary rounds")
        if k < len(self.initial):
            return self.initial[k]
        top = k+self.saving+1
        return top-int(top % self.period == 0)


def preliminary_law(tail, limit):
    """Prove equality for all prefixes via the finite test in §15.50.

    ``limit`` bounds the number of leaves in the two enumerations. We
    need the small critical sizes and a block of consecutive exact
    cutoffs. Failing to find a block within the limit is inconclusive.
    """
    tail = tuple(tail)
    if not tail or any(i < 2 for i in tail) or tuple(sorted(tail)) != tail:
        raise ValueError("need a nondecreasing nonempty tail with entries >= 2")
    if limit < 2:
        raise ValueError("insufficient leaf limit")
    if tail[-1] == 2:
        binary = two_level_costs(len(tail), limit, binary=True)
        ordered = two_level_costs(len(tail), limit)
    else:
        profiles = [(1,)*k+tail for k in range(limit)]

        def costs(binary):
            first = first_ordered_obstructions(profiles, limit, binary=binary)
            # k=n-1 suffices on n leaves as the tail is nonempty.
            return [sum(n <= size for n in first.values()) for size in range(limit+1)]

        binary, ordered = costs(True), costs(False)
    if ordered != binary:
        n = next(i for i in range(1, limit+1) if ordered[i] != binary[i])
        raise ValueError(f"different minimum prefixes on {n} leaves: {ordered[n]} vs {binary[n]}")
    a = next((i for i, cost in enumerate(binary) if cost), None)
    if a is None or limit < 2*a-2:
        raise ValueError("insufficient leaf limit for the minimum")
    savings = {n: n-binary[n] for n in range(a, limit+1)}
    minimum = min(savings[n] for n in range(a, 2*a-1))
    if limit < 3*minimum:
        raise ValueError("insufficient leaf limit for the gcd")
    sizes = tuple(n for n, s in savings.items() if n <= 3*minimum and s == minimum)
    period = gcd(*sizes)
    exact = []
    streak = 0
    first = a
    for k in range(binary[-1]):
        while binary[first] <= k:
            first += 1
        actual = first-1
        exact.append(actual)
        top = k+minimum+1
        predicted = top-int(top % period == 0)
        if actual < predicted:
            raise AssertionError("cutoff below the arithmetic lower bound")
        streak = streak+1 if actual == predicted else 0
        if streak == sizes[0]:
            # Attach the smallest critical binary tree to propagate this
            # block. Ordered trees only enter the lower bound.
            return PreliminaryLaw(tail, a, minimum, sizes, tuple(exact[:-streak]))
    raise ValueError("insufficient leaf limit for a full block")


def two_level_costs(rounds, limit, *, binary=False):
    """Maximum number of preliminary rounds needed at each size, indices 0..limit.

    The t-th coordinate is the least number of ones before t twos for
    this tree. An interior list records the two largest costs at every
    coordinate; these can be attained by different children for each t.
    """
    if rounds < 0 or limit < 1:
        raise ValueError("need nonnegative rounds and a positive leaf limit")
    width = rounds+1
    zero = (0,)*width
    caps = tuple(range(width, 0, -1))

    def maximal(candidates):
        kept = []
        for x in sorted(candidates, key=sum, reverse=True):
            if not any(all(a >= b for a, b in zip(y, x)) for y in kept):
                kept.append(x)
        return kept

    def append(state, tree):
        top = tuple(map(max, state[:width], tree))
        # Only comparisons to l <= rounds-i use the second largest cost.
        second = tuple(map(max, state[width:], map(min, state[:width], tree, caps)))
        return top+second

    def join(x, y, state):
        # End the guide during the prefix, or at the l-th final round.
        top, second = state[:width], state[width:]
        answer = [min(x[0]+max(y[t], top[t]), y[0]+max(x[t], top[t])) for t in range(width)]
        for t in range(1, width):
            for l in range(t, 0, -1):
                i = t-l
                if y[i] <= l:
                    if top[i] <= l:
                        answer[t] = min(answer[t], x[l])
                    if x[0] <= l and second[i] <= l:
                        answer[t] = min(answer[t], top[t])
                if x[i] <= l:
                    if top[i] <= l:
                        answer[t] = min(answer[t], y[l])
                    if y[0] <= l and second[i] <= l:
                        answer[t] = min(answer[t], top[t])
        return tuple(answer)

    forests = [[zero+zero]]
    trees = [[], [(1,)+(0,)*rounds]]
    for n in range(2, limit+1):
        possible = {join(x, y, forests[0][0]) for i in range(1, n//2+1)
                    for x in trees[i] for y in trees[n-i]}
        if not binary and n > 2:
            forests.append(maximal({append(f, x) for i in range(1, n-1)
                                    for x in trees[i] for f in forests[n-2-i]}))
            lower = max(cost[-1] for cost in possible)
            # Run the smaller edge on ones, then run all remaining children
            # concurrently. If even that bound is dominated, skip the split.
            possible.update(join(x, y, f) for i in range(1, n//2+1)
                            for j in range(i, n-i) if i+max(j, n-i-j) > lower
                            for x in trees[i] for y in trees[j] for f in forests[n-i-j])
        trees.append(maximal(possible))
    return [0]+[max(x[-1] for x in group) for group in trees[1:]]


def _one_saving(block, n):
    """Minimum saving with one final round, block = 2**(exponent-1)."""
    groups = max(1, n//block)
    return (n+groups-1)//groups


def two_final_costs(first, last, limit):
    """Exact number of ones needed on n leaves before (first,last), 0 <= n <= limit.

    Theorem 26. In the unequal case each state keeps two savings *of the
    same tree*, for the first final round alone and for both final rounds.
    The two minima need not be attained by the same tree.
    """
    if not 2 <= first <= last or limit < 0:
        raise ValueError("need ordered exponents >= 2 and nonnegative size")
    a, d = 1 << (first-1), 1 << (last-1)
    if first == last:
        return [0 if n < 4*a-1 else n-min(3*a-1, _one_saving(2*a, n))
                for n in range(limit+1)]

    states = [[]]+[[(_one_saving(a, n), n)] for n in range(1, min(limit+1, 2*d))]
    costs = [0]*len(states)
    for n in range(2*d, limit+1):
        by_first = {}
        for i in range(1, n//2+1):
            j = n-i
            for x, u in states[i]:
                for y, v in states[j]:
                    one = y+i if i < a else max(x, y)
                    if i < d:
                        both = v+i
                    else:
                        both = max(u, v, x+j if j < 2*d else 0, y+i if i < 2*d else 0)
                    if both < n:
                        by_first[one] = min(by_first.get(one, n), both)
        # The pair with the smallest second coordinate determines this
        # cutoff. Other nondominated pairs can matter to a larger parent.
        frontier = []
        best = n
        for one, both in sorted(by_first.items()):
            if both < best:
                frontier.append((one, both))
                best = both
        if not frontier:
            raise AssertionError("missing binary obstruction")
        states.append(frontier)
        costs.append(n-best)
    return costs


def two_final_period(first, last):
    """Return K, least period g and exact onset k0, without enumerating trees."""
    if not 2 <= first <= last:
        raise ValueError("need ordered exponents >= 2")
    if first == last:
        g = 1 << first
        return g, g, 1 if g == 4 else g*(g-2)-2
    return increasing_period((first, last))


def increasing_period(tail):
    """K, g and first stable k for strictly increasing tails of length >= 2."""
    tail = tuple(tail)
    if len(tail) < 2 or tail[0] < 2 or any(x >= y for x, y in pairwise(tail)):
        raise ValueError("need at least two strictly increasing exponents >= 2")
    k = sum(1 << (x-1) for x in tail)
    g = 1 << (tail[-1]-1)
    return k, g, 2*g*(g-1)-k-2


def increasing_first_jump(tail):
    """(First useful prefix of ones, number of new orders), Theorem 29."""
    tail = tuple(tail)
    if not tail or tail[0] < 2 or any(x >= y for x, y in pairwise(tail)):
        raise ValueError("need a nonempty strictly increasing tail starting at 2 or higher")
    length = 1
    while length < len(tail) and tail[-length-1]+1 == tail[-length]:
        length += 1
    ones = (1 << tail[-1])-sum(1 << (x-1) for x in tail)
    return ones, 1 << (length+int(length < len(tail)))


def staircase_cost(height, leaves):
    """Least k for (1^k, 2, 3, ..., height+1), including the empty tail."""
    if height < 0 or leaves < 0:
        raise ValueError("need nonnegative height and leaf count")
    if height == 0:
        return leaves
    g = 1 << height
    b, t = divmod(leaves, g)
    if b < 2:
        return 0
    excess = t if b == 2 else min(g//2, (2*t+b-1)//b)
    return leaves-(2*g-2)-excess


def staircase_witness(height, leaves):
    """A binary tree attaining staircase_cost, with a full 4g minor for b >= 4."""
    required = staircase_cost(height, leaves)
    if not required or not height:
        raise ValueError("need a nonempty tail and at least 2g leaves")

    @cache
    def balanced(n):
        return () if n == 1 else (balanced(n//2), balanced(n-n//2))

    def extend(tree, n):
        return (tree, balanced(n)) if n else tree

    g = 1 << height
    b, t = divmod(leaves, g)
    z = leaves-required-(2*g-2)
    base = balanced(g)
    if b == 2:
        return extend((base, base), t)
    if b == 3 and t >= g//2 and z == g//2:
        return (((base, base), balanced(g//2)), extend(base, t-g//2))

    groups = []
    if b % 2:
        extra = min(t, 3*z//2)
        pair = min(z, extra)
        groups.append(((extend(base, pair//2), extend(base, pair-pair//2)), extend(base, extra-pair)))
        t -= extra
        b -= 3
    for _ in range(b//2):
        extra = min(t, z)
        groups.append(extend((base, base), extra))
        t -= extra
    assert not t
    return _join_many(groups)


def compensation_cost(height, step, order):
    """Extra rounds beyond the first two for a lost order, Theorem 28."""
    if not 1 <= step <= height:
        raise ValueError("step must be between 1 and height")
    a = 1 << height
    if not 2*a <= order < 3*a:
        raise ValueError("order must lie in the lost range")
    c = 1 << (step-1)
    reduced = order >> (height-step)
    if reduced == 6*c-1:
        return 2*c
    if step == 1:
        return 1
    return staircase_cost(step-2, reduced//2)-2


def _join_many(trees):
    """Combine a nonempty list by binary nodes, keeping small recursion depth."""
    while len(trees) > 1:
        trees = [(trees[i], trees[i+1]) for i in range(0, len(trees)-1, 2)] + (
            trees[-1:] if len(trees) % 2 else [])
    return trees[0]


def increasing_replacement(tree):
    """One binary replacement valid for *all* prefixes of ones and strict tails.

    A tuple denotes an ordered node; () is a leaf. The exceptional case may
    rebuild everything outside the largest-rank child. The output need not
    refine the input. See §15.60.
    """
    @cache
    def balanced(n):
        return () if n == 1 else (balanced(n//2), balanced(n-n//2))

    @cache
    def rank(node):
        if not node:
            return 1
        a, b = map(rank, node)
        return max(a, b)+int(a == b)

    @cache
    def visit(node):
        if not node:
            return (), 1
        if len(node) == 1:
            raise ValueError("unary node")
        children, sizes = zip(*(visit(child) for child in node), strict=True)
        ranks = tuple(map(rank, children))
        n, last = sum(sizes), len(node)-1
        a, b = sorted(range(len(node)), key=ranks.__getitem__, reverse=True)[:2]
        h = ranks[b]
        if a not in (0, last) and ranks[a] > h:
            g = 1 << (h-1)
            q, t = divmod(n-sizes[a], g)
            rest = _join_many([balanced(g)]*q)
            if t:
                rest = rest, balanced(t)
            return (children[a], rest), n

        # Split both the two edges and the two highest ranks across the root.
        left = {0}
        if a == last or b == 0:
            a, b = b, a
        left.add(a)
        return tuple(_join_many([child for i, child in enumerate(children) if (i in left) == side])
                     for side in (True, False)), n

    return visit(tree)[0]


def increasing_costs(tail, limit):
    """Minimum preliminary rounds for every order up to limit, Theorem 29.

    Retain the Strahler number and simultaneous costs of all nonempty
    prefixes. On binary trees a strictly increasing list without the
    preliminary ones works exactly when its last entry covers the rank.
    """
    tail = tuple(tail)
    if limit < 0 or any(x < 2 for x in tail) or any(x >= y for x, y in pairwise(tail)):
        raise ValueError("need strictly increasing exponents >= 2 and a nonnegative size")
    if not tail:
        return list(range(limit+1))
    if limit.bit_length() <= tail[-1]:
        return [0]*(limit+1)

    def join(i, x, j, y):
        a, b = x[0], y[0]
        out = [max(a, b)+int(a == b)]
        for t, h in enumerate(tail, 1):
            # If one rank is < h, its sibling can keep the entire profile.
            if a < h or b < h:
                out.append(max(x[t], y[t]))
                continue
            k = min(i+y[t], j+x[t])
            if b == h:
                k = min(k, x[t-1] if t > 1 else i)
            if a == h:
                k = min(k, y[t-1] if t > 1 else j)
            out.append(k)
        return tuple(out)

    states = [[], [(1,)+(0,)*len(tail)]]
    costs = [0, 0]
    for n in range(2, limit+1):
        choices = {join(i, x, n-i, y) for i in range(1, n//2+1)
                   for x in states[i] for y in states[n-i]}
        kept = []
        for z in sorted(choices, key=sum, reverse=True):
            if not any(all(a >= b for a, b in zip(w, z, strict=True)) for w in kept):
                kept.append(z)
        states.append(kept)
        costs.append(max(z[-1] for z in kept))
    return costs


def _join_weight(x, y):
    """Combine the two integer labels in §15.62 (leaf = 1)."""
    x, y = sorted((x, y))
    gap = y.bit_length()-x.bit_length()
    if gap == 0:
        return 2*x
    if gap == 1:
        return max(y, (1 << (y.bit_length()-1))+x)
    return y


def staircase_weight(tree):
    """Integer label of a binary tree. Its bit length is the Strahler number."""
    if not tree:
        return 1
    if len(tree) != 2:
        raise ValueError("expected a binary tree")
    return _join_weight(*map(staircase_weight, tree))


def _staircase_specs(tail):
    """For each nonempty prefix: (block size a, deficit d, length of c0).

    Slots start at zero for the label test. A repeated initial 1 is allowed.
    The latest consecutive run either starts with a double or has no double.
    """
    slot = -1
    double = None
    specs = []
    for i, h in enumerate(tail):
        slot = max(slot+1, h-1)
        if h < 1 or slot > h or (i and h < tail[i-1]):
            raise ValueError("profile cannot be embedded in the staircase")
        if i and h == tail[i-1]:
            double = i-1
        elif i and h > tail[i-1]+1:
            double = None
        if double is None:
            specs.append((1 << (h-1), 0, i))
        else:
            specs.append((1 << h, 1 << (h-tail[double]), double))
    return specs


def staircase_threshold(tail):
    """First forbidden size without preliminary rounds; also a binary label cutoff."""
    specs = _staircase_specs(tuple(tail))
    if not specs:
        return 1
    a, d, _ = specs[-1]
    return 2*a-d


def sparse_staircase_costs(tail, limit, *, full_minor=1):
    """Minimum preliminary rounds, allowing omitted and lowered steps (Theorem 30).

    Keep all prefix costs of the same tree together. The integer label replaces
    the entire list of Boolean tests for the discounted profiles. Optionally
    maximize only over trees containing the indicated complete binary minor
    (Theorem 33); entries below its size are then None.
    """
    if limit < 0 or full_minor < 1 or full_minor & (full_minor-1):
        raise ValueError("need a nonnegative limit and a power-of-two minor")
    tail = tuple(tail)
    specs = _staircase_specs(tail)
    start = [None]*min(full_minor, limit+1) if full_minor > 1 else [0]
    if not tail:
        return start+list(range(full_minor, limit+1))
    if 2*specs[-1][0]-specs[-1][1] > limit:
        return start+[0]*(limit+1-full_minor)

    def join(i, x, j, y):
        # Coordinates: weight, empty-prefix cost, costs of successive prefixes.
        u, v = x[0], y[0]
        out = [_join_weight(u, v), i+j]
        for t, (a, d, start) in enumerate(specs, 2):
            if min(u, v) < a-d:
                out.append(max(x[t], y[t]))
                continue
            k = min(i+y[t], j+x[t])
            if v < 2*a-d:
                k = min(k, x[start+1])
            if u < 2*a-d:
                k = min(k, y[start+1])
            if d and v < a:
                k = min(k, x[t-1])
            if d and u < a:
                k = min(k, y[t-1])
            out.append(k)
        return tuple(out)

    states = [[], [(1, 1)+(0,)*len(tail)]]
    answer = [0, 0] if full_minor == 1 else [None, None]
    for n in range(2, limit+1):
        possible = {join(i, x, n-i, y) for i in range(1, n//2+1)
                    for x in states[i] for y in states[n-i]}
        keep = []
        for z in sorted(possible, key=sum, reverse=True):
            if not any(all(a >= b for a, b in zip(w, z, strict=True)) for w in keep):
                keep.append(z)
        states.append(keep)
        answer.append(max((z[-1] for z in keep if z[0] >= full_minor), default=None))
    return answer


def staircase_replacement(tree):
    """One binary replacement for all omitted and lowered steps and all initial budgets."""
    @cache
    def balanced(n):
        return () if n == 1 else (balanced(n//2), balanced(n-n//2))

    def extend(base, extra):
        return (base, balanced(extra)) if extra else base

    def remainder(m, size):
        g = 1 << (m.bit_length()-1)
        if size < 2*g:
            # m = 2g - d: double the (2g/d - 1)-leaf obstruction log2(d) times.
            d = 2*g-m
            base = ()
            for j in range(1, (g//d).bit_length()):
                base = balanced(1 << j), base
            for _ in range(d.bit_length()-1):
                base = base, base
            return extend(base, size-m)
        blocks, extra = divmod(size, 2*g)
        power = 1 << (blocks.bit_length()-1)
        base = balanced(2*g*power)
        if blocks > power:
            base = base, _join_many([balanced(2*g)]*(blocks-power))
        if extra >= g:
            return base, extend(balanced(g), extra-g)
        return extend(base, extra)

    @cache
    def visit(node):
        if not node:
            return (), 1
        if len(node) == 1:
            raise ValueError("unary node")
        children, sizes = zip(*(visit(child) for child in node), strict=True)
        weights = tuple(map(staircase_weight, children))
        total, last = sum(sizes), len(node)-1
        a, b = sorted(range(len(node)), key=weights.__getitem__, reverse=True)[:2]
        if a not in (0, last) and weights[a] > weights[b]:
            return (children[a], remainder(weights[b], total-sizes[a])), total
        if a == last or b == 0:
            a, b = b, a
        left = {0, a}
        groups = tuple(_join_many([child for i, child in enumerate(children) if (i in left) == side])
                       for side in (True, False))
        return groups, total

    return visit(tree)[0]


def compensation_endpoints(height, mask):
    """Extra early rounds for orders 2a and 3a-1 with a = 2**height (Theorem 31).

    Bit s-1 marks the reduction at step s. No tree enumeration is required.
    """
    if height < 1 or mask < 0 or mask.bit_length() > height:
        raise ValueError("invalid reductions")
    if not mask:
        return 0, 0
    a = 1 << mask.bit_length()
    last_intact = (a-1-mask).bit_length()
    if not last_intact:
        return mask, staircase_cost(mask.bit_length()-1, 3*a-1)-3
    d = a >> (last_intact+1)
    return mask, mask+a//2+d-1


def first_lost_order(height, mask):
    """First order lost at k=2, and extra rounds to regain it (Theorem 31)."""
    if height < 1 or mask <= 0 or mask.bit_length() > height:
        raise ValueError("need a nonempty subset of steps")
    a = 1 << height
    if mask <= a//2:
        return 2*a, mask
    last_intact = (a-1-mask).bit_length()
    return 2*a-(a >> (last_intact+1)), mask-a//2


def staircase_period(tail):
    """Saving, least period, and exact onset for Theorem 30 tails without ones."""
    tail = tuple(tail)
    if not tail or tail[0] < 2:
        raise ValueError("need a nonempty profile starting at two or higher")
    g, _, before = _staircase_specs(tail)[-1]
    saving = sum(1 << (h-1) for h in tail)
    if tail == (2, 2):
        return 4, 4, 1
    multiplier = 2 if before else 1
    return saving, g, max(0, multiplier*g*(g-1)-saving-2)


@lru_cache(maxsize=4)
def _minor_table(tail, power):
    """Reuse the prefix computation for adjacent orders in the same band."""
    return sparse_staircase_costs(tail, 3*power//2-1, full_minor=power)


def _prefix_with_minor(length, mask, power, size):
    """Maximal prefix cost with a full power-leaf minor, power <= size < 3*power/2."""
    if not mask:
        return staircase_cost(length, size)
    if mask == (1 << length)-1:
        return staircase_cost(length-1, size)-1
    g = 1 << length
    if size % g == 0 or power >= 2*g*(g-1):
        return size-(2*g-2-mask)-int(size % g != 0)
    tail = tuple(i+2-((mask >> i) & 1) for i in range(length))
    return _minor_table(tail, power)[size]


def recovery_cost(height, mask, order):
    """Additional preliminary rounds for any original order (Theorem 33).

    Only the steps before the last intact step preceding the final reduction
    can need a finite recursion. A single interval of cuts, or a sufficiently
    long final run of cuts, uses integer arithmetic alone.
    """
    if height < 1 or mask < 0 or mask.bit_length() > height or not 1 <= order < (3 << height):
        raise ValueError("invalid reductions or order outside the original range")
    if not mask:
        return 0
    s = mask.bit_length()
    if s < height and order < (2 << height):
        return 0
    n = order >> (height-s)
    a = 1 << s
    last_intact = (a-1-mask).bit_length()
    if last_intact == 0:
        return max(0, staircase_cost(s-1, n)-3)
    d = a >> (last_intact+1)
    if n < 2*a-d:
        return 0
    if n >= 3*a-d:
        return n-3*a+mask+a//2+d
    if n < 2*a:
        power, size = a//2, (n-a+d)//2
    else:
        power, size = a, n//2
    length = last_intact-1
    prefix = mask & ((1 << length)-1)
    return max(0, _prefix_with_minor(length, prefix, power, size)-2)
