// Given profiles covering a projected pair table up to translation and
// inversion, count physical pair multiplicities. The last line of output
// exhibits one largest class within the given profiles (not a global maximum).
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Word = std::uint64_t;
using Key = std::array<unsigned char, 19>;
using Entry = std::pair<Key, Word>;
static Word perm[72][9][16];
static std::vector<int> offsets;

static void prepare() {
    for (int t = 0; t < 72; ++t) {
        int sign = t < 36 ? 1 : -1;
        int u = t%6, v = t/6%6;
        if (t > 0 && t < 36 && t <= (6-u)%6+6*((6-v)%6)) offsets.push_back(t);
        for (int i = 0; i < 9; ++i) for (int b = 0; b < 16; ++b) {
            for (int j = 0; j < 4; ++j) if (b & (1 << j)) {
                int x = (u+sign*(i%3+3*(j%2))+6)%6;
                int y = (v+sign*(i/3+3*(j/2))+6)%6;
                perm[t][i][b] |= Word(1) << (x+6*y);
            }
        }
    }
    if (offsets.size() != 19) throw std::logic_error("pair directions");
}

static Key key(Word field) {
    Key k;
    for (size_t i = 0; i < offsets.size(); ++i) {
        int s = offsets[i], y = s/6*6, x = s%6;
        constexpr Word all = (Word(1)<<36)-1;
        Word below = ((Word(1)<<x)-1)*(all/63);
        Word rows = ((field << y) & all) | (field >> (36-y));
        Word other = ((rows << x) & ~below & all) | ((rows >> (6-x)) & below);
        k[i] = std::popcount(field & other);
    }
    return k;
}

struct Profile {
    std::array<std::vector<int>, 9> options;
    std::array<int, 9> digits{};
    std::vector<int> stabilizer;
    std::uint64_t masks = 0, expected = 1;
    std::vector<Entry>& entries;

    Profile(const std::string& h, std::vector<Entry>& out): entries(out) {
        if (h.size() != 9 || h.find_first_not_of("01234") != std::string::npos)
            throw std::invalid_argument("profile");
        for (int i = 0; i < 9; ++i) {
            for (unsigned b = 0; b < 16; ++b)
                if (std::popcount(b) == h[i]-'0') options[i].push_back(b);
            expected *= options[i].size();
        }
        for (int t = 1; t < 72; ++t) {
            bool keep = true;
            for (int i = 0; i < 9; ++i) {
                int j = std::countr_zero(perm[t][i][1]);
                if (h[i] != h[j%3 + 3*((j/6)%3)]) keep = false;
            }
            if (keep) stabilizer.push_back(t);
        }
    }

    void visit(int pos, Word m) {
        if (pos < 9) {
            for (int b : options[pos]) {
                digits[pos] = b;
                visit(pos+1, m | perm[0][pos][b]);
            }
            return;
        }
        ++masks;
        for (int t : stabilizer) {
            Word v = 0;
            for (int i = 0; i < 9; ++i) v |= perm[t][i][digits[i]];
            if (v < m) return;
        }
        entries.emplace_back(key(m), m);
    }
};

int main(int argc, char** argv) {
    if (argc < 2) return 2;
    prepare();
    std::vector<Entry> entries;
    for (int i = 1; i < argc; ++i) {
        Profile p(argv[i], entries);
        size_t start = entries.size();
        p.visit(0, 0);
        if (p.expected != p.masks) throw std::logic_error("mask total");
        std::cout << argv[i] << ' ' << p.masks << ' ' << entries.size()-start << '\n';
    }
    std::sort(entries.begin(), entries.end());
    Word m;
    while (std::cin >> m) {
        auto k = key(m);
        auto first = std::lower_bound(entries.begin(), entries.end(), Entry(k, 0));
        auto last = std::upper_bound(entries.begin(), entries.end(), Entry(k, ~Word(0)));
        std::cout << m << ' ' << (last-first) << '\n';
    }
    if (!std::cin.eof()) return 2;
    size_t best = 0, length = 0;
    for (size_t i = 0; i < entries.size();) {
        size_t j = i+1;
        while (j < entries.size() && entries[j].first == entries[i].first) ++j;
        if (j-i > length) {
            best = i;
            length = j-i;
        }
        i = j;
    }
    for (size_t i = best; i < best+length; ++i) std::cout << entries[i].second << ' ';
    std::cout << '\n';
    return std::cout ? 0 : 1;
}
