// Independently label a supplied transition table and check both Collatz
// inequalities on a 2^-62 grid. No floating-point operations or hash table.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <limits>

#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif

using U = std::uint64_t;
using I = std::uint32_t;
using Wide = unsigned __int128;
static_assert(std::endian::native == std::endian::little);
constexpr I dead = UINT32_MAX;
constexpr int closed = 31;

// Label 0 denotes the wired block. Every other open component is named
// after the position of its first member plus one, leaving gaps in labels.
// Use explicit relabelling of components, then count surviving members.
static Wide advance(Wide key, int n, const I* incoming, int degree,
                    const I* keep, int m, I cliques, bool occupied) {
    int block[26];
    for (int i = 0; i < n; ++i) {
        block[i] = int(key & 31);
        key >>= 5;
    }
    block[n] = occupied ? n+1 : closed;
    if (occupied) {
        for (int i = 0; i < degree; ++i) {
            int a = block[incoming[i]], b = block[n];
            if (a == closed || a == b) continue;
            for (int j = 0; j <= n; ++j)
                if (block[j] == std::max(a,b)) block[j] = std::min(a,b);
        }
    }
    int count[32]{}, first[32]{};
    for (int i = 0; i < m; ++i) {
        int g = block[keep[i]];
        if (++count[g] == 1) first[g] = i+1;
    }
    if (!count[0]) return ~Wide(0);
    Wide result = 0;
    for (int i = 0; i < m; ++i) {
        int g = block[keep[i]];
        if (g == 0) continue;
        if (g == closed || (count[g] == 1 && (cliques & (1u << i)))) g = closed;
        else g = first[g];
        result |= Wide(g) << (5*i);
    }
    return result;
}

// The caller supplies a checked phase geometry and two disjoint arrays of
// 128-bit keys. Verify both branches of each edge, starting from the wired
// state. A target index may be discovered only once, in prefix order.
EXPORT std::int64_t check_edges(const U* source, const I* edges, I rows, U* dest,
                               I known, I capacity, const I* spec) {
    int n = int(spec[0]), m = int(spec[1]), degree = int(spec[2]);
    I cliques = spec[3];
    const I* incoming = spec+4;
    const I* keep = incoming+degree;
    for (I i = 0; i < rows; ++i) {
        Wide key = Wide(source[2*i]) | (Wide(source[2*i+1]) << 64);
        for (int j = 0; j < 2; ++j) {
            Wide image = advance(key, n, incoming, degree, keep, m, cliques, j);
            I target = edges[2*i+j];
            if (image == ~Wide(0)) {
                if (target != dead) return -1;
            } else {
                if (target > known || target >= capacity) return -2;
                U lo = U(image), hi = U(image >> 64);
                if (target == known) {
                    dest[2*known] = lo;
                    dest[2*known+1] = hi;
                    ++known;
                } else if (dest[2*target] != lo || dest[2*target+1] != hi) return -3;
            }
        }
    }
    return known;
}

// Independent encoding of a graph on future vertices. Column j of the
// triangle contains the edges from 0,...,j-1 and, on its diagonal, a
// link to the wire. Unpack into a symmetric bit matrix, eliminate vertex
// zero and project back to the triangle. The producer packs by rows.
static bool bit(const U* words, int k) {
    return (words[k/64] >> (k%64)) & 1u;
}
static void setbit(U* words, int k) {
    words[k/64] |= U(1) << (k%64);
}

template<unsigned words>
static std::int64_t relabel(const U* source, const I* edges, I rows, U* dest,
                            I known, I capacity, const I* spec) {
    const int n = int(spec[0]), m = int(spec[1]);
    constexpr int limit = words == 5 ? 24 : 22;
    if (n < 1 || n > limit || m < 1 || m > limit) return -4;
    const I* map = spec+2;
    const I neighbours = map[n-1];
    const I* physical = map+n;
    for (int i = 0; i < n-1; ++i)
        if (map[i] >= I(m) || (i && map[i-1] >= map[i])) return -4;
    for (I r = 0; r < rows; ++r) {
        const U* src = source+std::size_t(words)*r;
        I links[limit]{}, wire = 0, star = neighbours;
        const bool connected = bit(src, 0);
        for (int j = 1; j < n; ++j) {
            int start = j*(j+1)/2;
            int b = int(map[j-1]);
            if (bit(src, start)) star |= 1u << b;
            if (bit(src, start+j)) wire |= 1u << b;
            for (int i = 1; i < j; ++i) {
                if (!bit(src, start+i)) continue;
                int a = int(map[i-1]);
                links[a] |= 1u << b;
                links[b] |= 1u << a;
            }
        }
        for (int open = 0; open < 2; ++open) {
            I target = edges[2*r+open];
            if (open) {
                if (connected) wire |= star;
                for (int j = 0; j < m; ++j)
                    if ((star >> j) & 1u) links[j] |= star;
            }
            if (!wire) {
                if (target != dead) return -1;
                continue;
            }
            if (target > known || target >= capacity) return -2;
            U key[words]{};
            for (int j = 0; j < m; ++j) {
                int start = j*(j+1)/2;
                I left = links[j] & ((1u << j)-1);
                if ((wire >> j) & 1u) {
                    left &= ~wire;
                    setbit(key, start+j);
                }
                for (; left; left &= left-1) {
                    int i = std::countr_zero(left);
                    if (!((physical[i] >> j) & 1u)) setbit(key, start+i);
                }
            }
            U* saved = dest+std::size_t(words)*target;
            if (target == known) {
                std::copy_n(key, words, saved);
                ++known;
            } else if (!std::equal(key, key+words, saved)) return -3;
        }
    }
    return known;
}

EXPORT std::int64_t check_future(const U* source, const I* edges, I rows, U* dest,
                                I known, I capacity, const I* spec) {
    return relabel<4>(source, edges, rows, dest, known, capacity, spec);
}

EXPORT std::int64_t check_future_wide(const U* source, const I* edges, I rows, U* dest,
                                     I known, I capacity, const I* spec) {
    return relabel<5>(source, edges, rows, dest, known, capacity, spec);
}

// Given a pair of vectors bounding the old image, propagate one phase.
// p=a/b, all entries <= 2^62. The numerator, even after adding b-1,
// fits in unsigned 128 bits for any positive 64-bit denominator.
EXPORT int integer_phase(const U* src, I size, const I* edges, I rows,
                         U* dst, U a, U b) {
    if (a == 0 || a >= b) return 1;
    for (I i = 0; i < rows; ++i) {
        I x = edges[2*i], y = edges[2*i+1];
        if ((x != dead && x >= size) || (y != dead && y >= size)) return 2;
        for (int j = 0; j < 2; ++j) {
            U u = x == dead ? 0 : src[2*x+j];
            U v = y == dead ? 0 : src[2*y+j];
            Wide t = Wide(b-a)*u + Wide(a)*v;
            dst[2*i+j] = U((t + (j ? b-1 : 0))/b);
        }
    }
    return 0;
}
