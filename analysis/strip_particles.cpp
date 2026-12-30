// Sequential Monte Carlo for the survival transfer on a periodic cylinder.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <vector>

using Index = std::uint16_t;
using Word = std::uint64_t;

struct Random {
    Word state;

    Word next() {
        Word z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    std::size_t index(std::size_t size) {
        const Word rejection = (Word{0} - size) % size;
        Word value;
        do {
            value = next();
        } while (value < rejection);
        return value % size;
    }
};

Index find(std::vector<Index>& parents, Index x) {
    while (parents[x] != x) {
        parents[x] = parents[parents[x]];
        x = parents[x];
    }
    return x;
}

struct Bond {
    Index u, v;
};

int main() {
    std::ios::sync_with_stdio(false);
    std::size_t frontier, vertices, n_bonds, count, burnin, periods, blocks;
    Word p, seed;
    if (!(std::cin >> frontier >> vertices >> n_bonds >> p >> count >> burnin >> periods
                   >> blocks >> seed) || !frontier || count < 2 || !blocks
        || periods % blocks || vertices >= 65535) {
        return 1;
    }
    std::vector<Index> start(frontier), end(frontier);
    std::vector<Bond> bonds(n_bonds);
    for (auto& x : start) std::cin >> x;
    for (auto& x : end) std::cin >> x;
    for (auto& [u, v] : bonds) std::cin >> u >> v;
    if (!std::cin) return 1;

    const Index mark = vertices;
    std::vector<Index> identity(vertices + 1), parents(vertices + 1), labels(vertices + 1);
    std::iota(identity.begin(), identity.end(), 0);
    std::vector<Index> current(count * frontier), following(count * frontier);
    std::vector<std::size_t> live, dead;
    live.reserve(count);
    dead.reserve(count);
    std::vector<double> sums(blocks);
    const std::size_t block_length = periods / blocks;
    const char* stop = std::getenv("RMQ_STOP_FILE");
    Random random{seed};
    for (std::size_t step = 0; step < burnin + periods; ++step) {
        if (stop && step % 8 == 0 && std::filesystem::exists(stop)) return 2;
        live.clear();
        dead.clear();
        for (std::size_t i = 0; i < count; ++i) {
            const Index* old = current.data() + i * frontier;
            Index* state = following.data() + i * frontier;
            std::copy(identity.begin(), identity.end(), parents.begin());
            for (std::size_t j = 0; j < frontier; ++j) {
                parents[start[j]] = old[j] ? start[old[j] - 1] : mark;
            }
            for (auto [u, v] : bonds) {
                if (random.next() < p) {
                    parents[find(parents, u)] = find(parents, v);
                }
            }
            const Index source = find(parents, mark);
            for (std::size_t j = 0; j < frontier; ++j) {
                state[j] = find(parents, end[j]);
            }
            if (std::find(state, state + frontier, source) == state + frontier) {
                dead.push_back(i);
                continue;
            }
            std::fill(labels.begin(), labels.end(), std::numeric_limits<Index>::max());
            labels[source] = 0;
            for (std::size_t j = 0; j < frontier; ++j) {
                Index& label = labels[state[j]];
                if (label == std::numeric_limits<Index>::max()) label = j + 1;
                state[j] = label;
            }
            live.push_back(i);
        }
        if (live.empty()) return 3;
        if (step >= burnin) {
            sums[(step - burnin) / block_length] -=
                std::log(static_cast<double>(live.size()) / static_cast<double>(count));
        }
        // Residual resampling: keep each survivor and replace only the dead.
        for (const auto i : dead) {
            const auto j = live[random.index(live.size())];
            std::copy_n(following.data() + j * frontier, frontier, following.data() + i * frontier);
        }
        current.swap(following);
    }
    std::cout << std::setprecision(17);
    for (const auto sum : sums) std::cout << sum / block_length << '\n';
}
