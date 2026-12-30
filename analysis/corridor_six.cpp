// Exhaust the masks with a fixed 3 by 3 table of counts modulo 3.
// Input: nine digits, x varying fastest. Output: translation orbit count,
// total mask count, and all nonsingleton fibres of the directed triple table.
// A mask has bit x+6*y at (x,y). No floating point or probabilistic equality.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Mask = std::uint64_t;
using Pattern = std::pair<int, int>;
using Table = std::array<std::uint8_t, 221>;
using Entry = std::pair<Table, Mask>;

static int sub(int i, int j, int n) {
    return (i % n - j % n + n) % n + n * ((i / n - j / n + n) % n);
}

// Retain one choice of origin and ordering per translated set of 1..3 points.
static std::vector<Pattern> patterns() {
    std::vector<Pattern> result;
    for (int v = 0; v < 36; ++v) {
        if (v <= sub(0, v, 6)) result.emplace_back(0, v);
        for (int u = 1; u < v; ++u) {
            auto from = [](int a, int b, int origin) {
                int i = sub(a, origin, 6), j = sub(b, origin, 6);
                return Pattern(std::min(i, j), std::max(i, j));
            };
            Pattern p(u, v);
            if (p <= from(0, v, u) && p <= from(0, u, v)) result.push_back(p);
        }
    }
    if (result.size() != Table{}.size()) throw std::logic_error("coverage");
    return result;
}

static void translates(Mask m, std::array<Mask, 36>& out) {
    constexpr Mask all = (Mask(1) << 36) - 1;
    constexpr Mask left = all / 63;
    // At bit (x,y) read the site at (x+dx,y+dy).
    for (int y = 0; y < 36; y += 6) {
        Mask row = (m >> y) | ((m << (36 - y)) & all);
        for (int x = 0; x < 6; ++x) {
            out[x + y] = row;
            row = ((row & ~left) >> 1) | ((row & left) << 5);
        }
    }
}

struct Census {
    std::array<std::vector<Mask>, 9> choices;
    std::vector<int> shifts;
    std::vector<Pattern> offsets = patterns();
    std::vector<Entry> rows;
    std::uint64_t masks = 0, expected = 1;

    explicit Census(const std::string& h) {
        if (h.size() != 9 || h.find_first_not_of("01234") != std::string::npos)
            throw std::invalid_argument("expected nine occupancies in 0..4");
        for (int i = 0; i < 9; ++i) {
            for (unsigned b = 0; b < 16; ++b) {
                if (std::popcount(b) != h[i] - '0') continue;
                Mask value = 0;
                for (int j = 0; j < 4; ++j)
                    if (b & (1u << j))
                        value |= Mask(1) << (i % 3 + 6*(i/3) + 3*(j%2) + 18*(j/2));
                choices[i].push_back(value);
            }
            expected *= choices[i].size();
        }
        for (int t = 0; t < 36; ++t) {
            int q = t%3 + 3*((t/6)%3);
            bool keep = true;
            for (int i = 0; i < 9; ++i) keep &= h[sub(i, q, 3)] == h[i];
            if (keep) shifts.push_back(t);
        }
        // A nonidentity shift fixes at most 2^9, 6^3 or 2^3 masks
        // according as its order is 2, 3 or 6. Avoid a late reallocation.
        rows.reserve(expected / shifts.size() + 900);
    }

    void visit(int i, Mask m) {
        if (i < 9) {
            for (Mask value : choices[i]) visit(i+1, m | value);
            return;
        }
        ++masks;
        std::array<Mask, 36> tr;
        translates(m, tr);
        for (int t : shifts) if (tr[t] < m) return;
        auto& [counts, field] = rows.emplace_back();
        field = m;
        int k = 0;
        for (auto [a, b] : offsets) counts[k++] = std::popcount(m & tr[a] & tr[b]);
    }

    void run() {
        visit(0, 0);
        if (masks != expected) throw std::logic_error("mask count");
        std::sort(rows.begin(), rows.end());
        std::cout << masks << ' ' << rows.size() << '\n';
        for (size_t i = 0; i < rows.size();) {
            size_t j = i+1;
            while (j < rows.size() && rows[i].first == rows[j].first) ++j;
            if (j > i+1) {
                for (size_t k = i; k < j; ++k) std::cout << rows[k].second << ' ';
                std::cout << '\n';
            }
            i = j;
        }
    }
};

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    Census(argv[1]).run();
    return std::cout ? 0 : 1;
}
