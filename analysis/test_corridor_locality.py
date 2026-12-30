"""Finite checks for the equal-neighbourhood construction in the certificate notes.

Compare exact patches in the ambient triangular lattice. Relative positions
are retained, so equality also implies equality after forgetting orientation
or taking the induced graph-distance ball about the root.
"""
import unittest
from collections import Counter
from fractions import Fraction
from itertools import product

from make_followup import REPS
from make_log_corridors import mask


def ranks(m, k):
    """Labels on rightward edges of the m by m array; transpose for upward."""
    if not 0 <= k < m:
        raise ValueError("invalid rank")
    if k == m-1:
        return {(i, j): i for i, j in product(range(m), repeat=2)}
    labels = {(i, 0): k for i in range(m)}
    remaining = (t for t in reversed(range(m)) if t != k for _ in range(m))
    for i in reversed(range(m)):
        for j in range(1, m):
            labels[i, j] = next(remaining)
    return labels


def deletions(n, widths, k):
    """Leave the prescribed gap in the middle half of each side."""
    m = len(widths)
    period = m*n
    labels = ranks(m, k)
    wide = widths[-1]
    if n % 4 or not 0 <= widths[0] <= wide <= n//8 or sorted(widths) != list(widths):
        raise ValueError("invalid side or widths")
    base = mask(n, wide, "hex")
    missing = {(i*n+x, j*n+y) for i, j in labels for x, y, _ in base}
    for (i, j), rank in labels.items():
        gap = widths[rank]
        for a in range(wide):
            dx = a-(wide+1)//2
            if -((gap+1)//2) <= dx < gap//2:
                continue
            for b in range(n//4, 3*n//4):
                x, y = ((i+1)*n+dx) % period, j*n+b
                missing.remove((x, y))
                missing.remove((y, x))
    return missing


def patches(period, radius, missing):
    """Enumerate all possible roots, including those at period seams."""
    hist = Counter()
    offsets = [(i, j) for i, j in product(range(-radius, radius+1), repeat=2)
               if max(abs(i), abs(j), abs(i+j)) <= radius]
    for u, v in REPS:
        # Only colour-zero sites can be deleted. The inverse of (A,B)
        # converts the displacement from the cell origin to their indices.
        candidates = [(1 << b, (2*(i+u)+j+v)//3, (j+v-i-u)//3)
                      for b, (i, j) in enumerate(offsets) if (i+u-j-v) % 3 == 0]
        for x, y in product(range(period), repeat=2):
            if (u, v) != (0, 0) or (x, y) not in missing:
                word = sum(bit for bit, dx, dy in candidates
                           if ((x+dx) % period, (y+dy) % period) in missing)
                hist[u, v, word] += 1
    return hist


def parallel_bands(n, gaps, rank, *, fill=False):
    """Colour-zero rectangles in one period, labelled by their attached core.

    fill=True keeps just one transverse cut of width >= gaps[rank] per band.
    The other cuts can only reduce connectivity.
    """
    m, w = len(gaps), gaps[-1]
    length, margin, count = 2*n//3, m*m, 2*m*m+m
    pitch = length//count
    if (not 0 <= rank < m or list(gaps) != sorted(gaps) or not 0 <= gaps[0] <= w < pitch
            or n-length <= 5*w):
        raise ValueError("bad parallel band geometry")
    start, end = length+2*w, n-2*w
    yield (0, 0), (0, length), (0, length)
    yield None, (length+w, n-w), (length+w, n-w)
    for j in range(count):
        selected = j == margin+rank
        first = 0 if selected else w
        second = gaps[j-margin] if margin <= j < margin+m else w
        if fill and not selected:
            second = 0
        tangential = j*pitch, (j+1)*pitch-w
        pieces = [(length, start), (start+first, end), (end+second, n)]
        for i, segment in enumerate(pieces):
            side = int(i == 2 or i == 1 and not selected)
            yield (side, 0), segment, tangential
            yield (0, side), tangential, segment


def band_deletions(n, gaps, rank):
    missing = set(product(range(n), repeat=2))
    for _, a, b in parallel_bands(n, gaps, rank):
        for point in product(range(*a), range(*b)):
            missing.remove(point)
    return missing


def square_patches(n, radius, missing):
    """Exact oriented words of the colour-zero field, including deleted centres.

    Store one integer per row. Each word determines all three rooted
    ambient balls inside it, on the original mask and its complement.
    """
    offset = max(max(abs(2*u+v), abs(v-u)) for u, v in REPS)
    side = (2*radius+offset)//3
    width = 2*side+1
    assert width <= n
    lines = [0]*n
    for x, y in missing:
        lines[y] |= 1 << x
    mask_bits = (1 << width)-1
    hist = Counter()
    for x in range(n):
        column = [((row | (row << n)) >> x) & mask_bits for row in lines]
        doubled = column+column
        hist.update(tuple(doubled[y:y+width]) for y in range(n))
    return hist


BANDS = ((91, (0, 1), 16), (131, (0, 1, 2), 24), (279, (0, 1, 2, 3), 56))


def ambient(x, y):
    """Triangular graph distance in colour-zero coordinates."""
    return max(abs(x-y), abs(x+2*y), abs(2*x+y))


def lanes(n, w, pitch, rank=None, *, fill=False):
    """Retained centres with labels for the separated regions in Section 10.3.

    The default is the common array before restoring one first cut.
    The label at each representative is translated along with the site.
    """
    length = (w+1)*pitch
    assert w >= 1 and pitch-w >= 2 and 3*length < n and n//2 > 2*w
    assert rank is None or 0 <= rank <= w
    sites = {}

    def add(x, y, label, i=0):
        point = x % n, y % n
        assert point not in sites
        sites[point] = (label, i-x//n, -(y//n))

    for y in range(-2*n//3, 2*n//3+1):
        j, t = divmod(y, pitch)
        if t >= pitch-w:
            continue
        if 0 <= j <= w:
            second = 0 if fill and j != rank else j
            for x in range(n):
                if (x < w and j != rank) or n//2 <= x < n//2+second:
                    continue
                # After filling, only the selected lane has its cut at n//2.
                add(x, y, j, int(j == rank and x >= n//2))
        else:
            row = {x for x in range(-2*n//3, 2*n//3+1)
                   if ambient(x, y) <= n-3*w and not 0 <= x < w}
            for x in row:
                if x+1 in row or x-1 in row:
                    add(x, y, "cell")
    add(0, n//2, "marker")
    return sites


LANES = ((61, 1, 4, 20), (148, 2, 6, 48), (277, 2, 7, 111))


def visible_pair_count(n, missing):
    """Read the word of Section 10.5 from actual uncoloured graph balls."""
    c = n//2
    path = [(0, 0)]
    for dx, dy in [(1, 0)] + [(1, 0), (0, 1)]*(c-1) + [(0, 1)]:
        x, y = path[-1]
        path.append((x+dx, y+dy))
    word = [(x-path[c][0], y-path[c][1]) for x, y in path]

    def present(x, y):
        return (x-y) % 3 != 0 or ((2*x+y)//3 % n, (y-x)//3 % n) not in missing

    count = 0
    for (u, v), i, j in product(REPS, range(n), range(n)):
        x, y = u+i-j, v+i+2*j
        if not present(x, y):
            continue
        seen = frontier = {(0, 0)}
        for _ in range(c):
            step = {(a+dx, b+dy) for a, b in frontier
                    for dx, dy in ((0, 1), (1, 0), (1, -1), (0, -1), (-1, 0), (-1, 1))
                    if present(x+a+dx, y+b+dy)}
            frontier = step-seen
            seen = seen | frontier
        count += word[0] not in seen and word[-1] not in seen and set(word[1:-1]) <= seen
    return count


class LocalityTests(unittest.TestCase):
    def test_radius_one_law_recovers_mass(self):
        # Forget the three-colouring and compute the degree deficit from
        # the normalized frequency of the missing-neighbour pattern alone.
        n = 3
        centres = list(product(range(n), repeat=2))
        for mask_bits in range(1 << len(centres)):
            missing = {z for i, z in enumerate(centres) if mask_bits >> i & 1}
            hist = Counter()
            for (_, _, word), count in patches(n, 1, missing).items():
                hist[word] += count
            prob = {w: Fraction(k, hist.total()) for w, k in hist.items()}
            deficit = sum(w.bit_count()*q for w, q in prob.items())
            mass = 18*n*n/(6+deficit)
            self.assertEqual(3*n*n-mass, len(missing))
            self.assertEqual({w: mass*q for w, q in prob.items()}, hist)

    def test_pairs_visible_without_root_colours(self):
        for n in (4, 5, 6, 7, 8):
            plane = set(product(range(n), repeat=2))
            field = {(x, y) for x, y in plane if (3*x+y*y) % 7 < 4}
            for missing in (field, plane-field, plane, set()):
                expected = sum(((x+n//2) % n, y) in missing for x, y in missing)
                self.assertEqual(visible_pair_count(n, missing), expected)

    def test_pair_counts_recover_the_selected_lane(self):
        for n, w, pitch, _ in LANES:
            plane = set(product(range(n), repeat=2))
            counts = [[], []]
            for k in range(w+1):
                kept = set(lanes(n, w, pitch, k))
                for series, missing in zip(counts, (plane-kept, kept), strict=True):
                    series.append(sum(((x+n//2) % n, y) in missing for x, y in missing))
                    loss = (pitch-w)*(2*k-int(n % 2 and k > 0))
                    self.assertEqual(series[0]-series[-1], loss)
            for series in counts:
                self.assertEqual(len(set(series)), w+1)

    def test_hexagon_lane_oriented_counts(self):
        n, w, pitch, radius = LANES[0]
        plane = set(product(range(n), repeat=2))
        a, b = (set(lanes(n, w, pitch, k)) for k in (0, 1))
        self.assertNotEqual(a, b)
        for left, right in ((a, b), (plane-a, plane-b)):
            self.assertEqual(patches(n, radius, left), patches(n, radius, right))

    def test_lane_background_on_doubled_balls(self):
        for n, w, pitch, radius in LANES:
            self.assertGreater(radius, n/4)
            base = set(lanes(n, w, pitch))
            area = {(x, y) for x in range(w) for y in range(pitch-w)}
            enlarged = {(x, y) for x in range(-n, n) for y in range(-n, n)
                        if any(ambient(x-a, y-b) <= 2*radius for a, b in area)}
            for k in range(w+1):
                restored = set(lanes(n, w, pitch, k))
                self.assertEqual(restored-base, {(x, y+k*pitch) for x, y in area})
                self.assertFalse(base-restored)
                self.assertFalse(any(((x % n, y % n) in base) != ((x % n, (y+k*pitch) % n) in base)
                                     for x, y in enlarged))
                isolated = {(x, y) for x, y in restored
                            if ((x+1) % n, y) not in restored and ((x-1) % n, y) not in restored}
                self.assertEqual(isolated, {(0, n//2)})

    def test_lane_separation_including_period_seams(self):
        for n, w, pitch, _ in LANES:
            for k in range(1, w+1):
                labels = lanes(n, w, pitch, k, fill=True)
                self.assertTrue(lanes(n, w, pitch, k).keys() <= labels.keys())
                for (x, y), label in labels.items():
                    for dx, dy in product(range(-k+1, k), repeat=2):
                        i, u = divmod(x+dx, n)
                        j, v = divmod(y+dy, n)
                        if (u, v) in labels:
                            key, a, b = labels[u, v]
                            self.assertEqual(label, (key, a+i, b+j))

    def test_vertical_link_column(self):
        """Check the full column and both ends through a change of cell row."""
        for n, w, pitch, _ in LANES:
            xs = range(n//8-w, n//8+w+1)
            self.assertLess(w, min(xs))
            self.assertLess(max(xs)+1, n//2)
            for k in range(w+1):
                kept = lanes(n, w, pitch, k)
                first, last = k*pitch, n+(k+1)*pitch-w
                bad = []
                for y in range(first, last):
                    side = any(abs(x+2*y-n) < 3*w for x in xs)
                    for x in xs:
                        t = y if x+2*y <= n else y-n
                        self.assertLessEqual(4*max(abs(x-t), abs(2*x+t)), 3*n)
                        if not side:
                            self.assertEqual((x, y % n) in kept, t % pitch < pitch-w)
                    if side or any((x, y % n) not in kept for x in xs):
                        bad.append(y)
                self.assertLessEqual(len(bad), w*(n//pitch+10))
                for y in (first, first+pitch-w-1, first+n, last-1):
                    self.assertTrue(all((x, y % n) in kept for x in xs))

    def test_parallel_band_patch_counts(self):
        for n, gaps, radius in BANDS:
            m = len(gaps)
            pitch = (2*n//3)//(2*m*m+m)
            self.assertLess(4*radius, 3*min(n-2*n//3-5*gaps[-1], m*m*pitch))
            first = band_deletions(n, gaps, 0)
            hist = square_patches(n, radius, first)
            self.assertEqual(sum(hist.values()), n*n)
            for rank in range(1, m):
                other = band_deletions(n, gaps, rank)
                self.assertNotEqual(first, other)
                self.assertEqual(hist, square_patches(n, radius, other))

    def test_triangular_balls_across_band_seams(self):
        n, gaps, radius = BANDS[0]
        plane = set(product(range(n), repeat=2))
        a, b = (band_deletions(n, gaps, k) for k in (0, 1))
        for left, right in ((a, b), (plane-a, plane-b)):
            hist = patches(n, radius, left)
            self.assertEqual(sum(hist.values()), 3*n*n-len(left))
            self.assertEqual(hist, patches(n, radius, right))

    def test_bands_have_no_shorter_translation(self):
        for n, gaps, _ in BANDS:
            count = 2*len(gaps)**2+len(gaps)
            pitch, w = (2*n//3)//count, gaps[-1]
            expected = {j*pitch+i for j in range(count) for i in range(pitch-w)}
            for rank in range(len(gaps)):
                missing = band_deletions(n, gaps, rank)
                for axis in (0, 1):
                    counts = Counter(v[axis] for v in missing)
                    high = {j for j in range(n) if counts[j] <= 2*w}
                    self.assertEqual(high, expected)
                    self.assertFalse(any({(j+s) % n for j in high} == high for s in range(1, n)))

    def test_one_cut_per_band_separates_different_cores(self):
        for n, gaps, _ in BANDS:
            for k, gap in enumerate(gaps):
                boxes = list(parallel_bands(n, gaps, k, fill=True))
                for (label, a, b), (other, u, v) in product(boxes, repeat=2):
                    for i, j in product((-1, 0, 1), repeat=2):
                        if other is None:
                            if label is None and i == j == 0:
                                continue
                        elif label == (other[0]+i, other[1]+j):
                            continue
                        dx = max(u[0]+n*i-a[1], a[0]-n*i-u[1])
                        dy = max(v[0]+n*j-b[1], b[0]-n*j-v[1])
                        self.assertGreaterEqual(max(dx, dy), gap)

    def test_rank_counts_and_separating_lines(self):
        for m in range(2, 9):
            for k in range(m):
                labels = ranks(m, k)
                self.assertEqual(Counter(labels.values()), {t: m for t in range(m)})
                self.assertTrue(all(labels[m-1, j] >= k for j in range(m)))
                self.assertTrue(all(labels[i, 0] <= k for i in range(m)))

    def test_equal_oriented_patch_counts(self):
        n = 32
        for widths in [(0, 4), (1, 3), (0, 1, 4), (1, 2, 3, 4)]:
            m = len(widths)
            period = m*n
            ref = deletions(n, widths, 0)
            expected = m*m*(n*n-(n-widths[-1])**2) - m*n*sum(widths[-1]-d for d in widths)
            all_centres = set(product(range(period), repeat=2))
            for complement in (False, True):
                first = patches(period, n//16, all_centres-ref if complement else ref)
                for k in range(1, m):
                    other = deletions(n, widths, k)
                    self.assertNotEqual(other, ref)
                    self.assertEqual(len(other), expected)
                    removed = all_centres-other if complement else other
                    self.assertEqual(first, patches(period, n//16, removed))
                    self.assertEqual(sum(first.values()), 3*period**2-len(removed))


if __name__ == "__main__":
    unittest.main()
