// Independent checks of the profile reduction and completeness of the
// six-by-six triple coincidences. Pass one profile (9 digits) on the command
// line, or no argument to list all representative profiles and multiplicities.
// This version uses xor translations inside nine binary fibres
// and evaluates all ordered offsets. Output masks use the original x+6*y.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Word = std::uint64_t;
using Profile = std::array<int, 9>;
using Key = std::array<unsigned char, 1296>;
using Record = std::pair<Word, Word>;

static void check(bool condition) {
    if (!condition) throw std::logic_error("six verification failed");
}

// Check every one of the 5^9 profiles, directly counting nonzero lines.
static bool candidate(const Profile& h) {
    int parity = 0, count = 0;
    for (int n : h) parity |= 1 << (n % 2);
    for (int d = 0; d < 4; ++d) {
        int sums[3]{};
        for (int i = 0; i < 9; ++i) {
            int r = d == 3 ? i/3 : (i + d*(i/3)) % 3;
            sums[r] += h[i];
        }
        count += sums[1] != sums[0] || sums[2] != sums[0];
    }
    return parity != 3 || count <= 2;
}

static std::set<Profile> orbit(const Profile& h) {
    std::set<Profile> out;
    // Three arbitrary noncollinear images of the origin and basis points.
    for (int o = 0; o < 9; ++o) for (int u = 0; u < 9; ++u) for (int v = 0; v < 9; ++v) {
        const int a = u%3-o%3, b = v%3-o%3, c = u/3-o/3, d = v/3-o/3;
        if ((a*d-b*c) % 3 == 0) continue;
        Profile t;
        for (int j = 0; j < 9; ++j) {
            int x = (o%3 + a*(j%3) + b*(j/3) + 9) % 3;
            int y = (o/3 + c*(j%3) + d*(j/3) + 9) % 3;
            t[x+3*y] = h[j];
        }
        out.insert(t);
        for (int& n : t) n = 4-n;
        out.insert(t);
    }
    return out;
}

// Bit 4*q+p for the CRT coordinates (p,q), p in F2^2, q in F3^2.
static Word moves[36][9][16], physical[9][16];

static void prepare() {
    for (int q = 0; q < 9; ++q) for (int b = 1; b < 16; ++b)
        for (int p = 0; p < 4; ++p) if (b & (1 << p)) {
            int x = (4*(q%3) + 3*(p%2)) % 6, y = (4*(q/3) + 3*(p/2)) % 6;
            physical[q][b] |= Word(1) << (x+6*y);
            for (int t = 0; t < 36; ++t) {
                int r = t/4;
                int z = (q+r) % 3 + 3*((q/3+r/3) % 3);
                moves[t][q][b] |= Word(1) << (4*z+(p^(t%4)));
            }
        }
}

static Word shift(Word m, int t) {
    Word z = 0;
    for (int i = 0; i < 9; ++i) z |= moves[t][i][(m >> (4*i)) & 15];
    return z;
}

static Word original(Word m) {
    Word z = 0;
    for (int i = 0; i < 9; ++i) z |= physical[i][(m >> (4*i)) & 15];
    return z;
}

static Key table(Word m) {
    Word tr[36];
    for (int i = 0; i < 36; ++i) tr[i] = shift(m, i);
    Key key;
    for (int i = 0; i < 36; ++i) for (int j = 0; j < 36; ++j)
        key[36*i+j] = std::popcount(m & tr[i] & tr[j]);
    return key;
}

struct Check {
    std::vector<int> shifts;
    std::array<std::vector<int>, 9> values;
    std::vector<Record> rows;

    Check(const Profile& h) {
        for (int i = 0; i < 9; ++i) for (unsigned b = 0; b < 16; ++b)
            if (std::popcount(b) == h[i]) values[i].push_back(b);
        for (int t = 1; t < 36; ++t) {
            bool ok = true;
            for (int i = 0; i < 9; ++i) {
                int j = std::countr_zero(moves[t][i][1])/4;
                if (h[i] != h[j]) ok = false;
            }
            if (ok) shifts.push_back(t);
        }
    }

    void visit(int pos, Word m) {
        if (pos >= 0) {
            for (int b : values[pos]) visit(pos-1, (m << 4) | b);
            return;
        }
        for (int t : shifts) if (shift(m, t) < m) return;
        // Group first by ten exact samples. Equal tables must have the
        // same samples. Compare every unsplit bucket on the entire table.
        Word k = 0;
        for (int i = 1; i <= 10; ++i) {
            int j = (i*13+3) % 36;
            k = (k << 6) | std::popcount(m & shift(m, i) & shift(m, j));
        }
        rows.emplace_back(k, m);
    }

    void run() {
        visit(8, 0);
        std::sort(rows.begin(), rows.end());
        std::cout << rows.size() << '\n';
        for (size_t i = 0; i < rows.size();) {
            size_t j = i+1;
            while (j < rows.size() && rows[i].first == rows[j].first) ++j;
            if (j > i+1) {
                std::vector<std::pair<Key, Word>> block;
                for (size_t k = i; k < j; ++k)
                    block.emplace_back(table(rows[k].second), original(rows[k].second));
                std::sort(block.begin(), block.end());
                for (size_t k = 0; k < block.size();) {
                    size_t l = k+1;
                    while (l < block.size() && block[k].first == block[l].first) ++l;
                    if (l > k+1) {
                        for (size_t t = k; t < l; ++t) std::cout << block[t].second << ' ';
                        std::cout << '\n';
                    }
                    k = l;
                }
            }
            i = j;
        }
    }
};

int main(int argc, char** argv) {
    if (argc > 2) return 2;
    prepare();
    if (argc == 2) {
        std::string s(argv[1]);
        check(s.size() == 9 && s.find_first_not_of("01234") == std::string::npos);
        Profile h;
        for (int i = 0; i < 9; ++i) h[i] = s[i]-'0';
        Check(h).run();
    } else {
        std::set<Profile> remaining;
        for (int i = 0; i < 1953125; ++i) {
            int m = i;
            Profile h;
            for (int& v : h) {
                v = m%5;
                m /= 5;
            }
            if (candidate(h)) remaining.insert(h);
        }
        while (!remaining.empty()) {
            const auto h = *remaining.begin();
            const auto images = orbit(h);
            for (auto t : images) check(remaining.erase(t) == 1);
            for (int v : h) std::cout << v;
            std::cout << ' ' << images.size() << '\n';
        }
    }
    return std::cout ? 0 : 1;
}
