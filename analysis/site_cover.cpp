// Unpruned wired site transfer for site_cover.py. Fuse the addition,
// occupation, incident edges and projection of one vertex into one step.
// Input describes a CylinderStrip; the two output columns are closed/open.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;
using Key = unsigned __int128;
using Index = std::uint32_t;
using Pair = std::array<Index, 2>;
constexpr Index death = UINT32_MAX;
constexpr int closed = 31, fresh = 30;
constexpr Key dead_key = ~Key{0};

struct Hash {
    std::size_t operator()(Key key) const noexcept {
        auto x = std::uint64_t(key) ^ std::rotl(std::uint64_t(key >> 64), 33);
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 27;
        x *= 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
};

struct Step {
    int length;
    std::vector<int> incoming, keep;
    unsigned cliques = 0;

    Key successor(Key key, bool occupied) const {
        auto label = [key](int i) { return int(key >> (5*i) & 31); };
        // All open sites incident to the newly opened vertex are joined.
        // The distinguished component has label 0, so takes priority.
        unsigned joined = 0;
        if (occupied)
            for (int pos : incoming) joined |= 1u << label(pos);
        joined &= ~(1u << closed);
        int added = !occupied ? closed : (joined ? std::countr_zero(joined) : fresh);
        // An unmarked block with just one active member can be forgotten
        // when all its future neighbours are adjacent to one another.
        // Canonicalize AFTER identifying such blocks, retaining both edges.
        unsigned once = 0, repeated = 0;
        if (cliques) {
            for (int pos : keep) {
                int a = pos == length ? added : label(pos);
                if (joined & (1u << a)) a = added;
                repeated |= once & (1u << a);
                once |= 1u << a;
            }
        }
        int names[32]{}, count = 0;
        bool marked = false;
        Key result = 0;
        int shift = 0;
        for (int pos : keep) {
            int a = pos == length ? added : label(pos);
            if (joined & (1u << a)) a = added;
            if (a == 0) marked = true;
            else if (a != closed) {
                if ((cliques & (1u << (shift/5))) && !(repeated & (1u << a))) a = closed;
                else {
                    if (!names[a]) names[a] = ++count;
                    a = names[a];
                }
            }
            result |= Key(a) << shift;
            shift += 5;
        }
        return marked ? result : dead_key;
    }
};

struct Phase {
    // Indices, rather than another copy of every key in allocated nodes.
    std::vector<Index> index;
    std::vector<Key> keys;
    std::vector<Pair> edges;
    std::size_t find(Key key) const {
        auto mask = index.size()-1;
        auto pos = Hash{}(key) & mask;
        while (index[pos] && keys[index[pos]-1] != key) pos = (pos+1) & mask;
        return pos;
    }
    bool contains(Key key) const {
        return !index.empty() && index[find(key)];
    }
    void rebuild() {
        std::size_t n = 16;
        while (3*(keys.size()+1) > 2*n) n *= 2;
        index.assign(n, 0);
        for (Index i = 0; i < keys.size(); ++i) {
            auto& id = index[find(keys[i])];
            if (id) throw std::runtime_error("duplicate cover state");
            id = i+1;
        }
    }
    Index enter(Key key) {
        if (key == dead_key) return death;
        if (3*(keys.size()+1) > 2*index.size()) rebuild();
        auto& id = index[find(key)];
        if (!id) {
            keys.push_back(key);
            id = Index(keys.size());
        }
        return id-1;
    }
};

template <class T>
void write_vector(std::ofstream& f, const std::vector<T>& values) {
    auto n = Index(values.size());
    f.write(reinterpret_cast<const char*>(&n), sizeof(n));
    f.write(reinterpret_cast<const char*>(values.data()), std::size_t(n)*sizeof(T));
}

template <class T>
void read_vector(std::ifstream& f, std::vector<T>& values, Index cap) {
    Index n;
    f.read(reinterpret_cast<char*>(&n), sizeof(n));
    if (n > cap) throw std::runtime_error("invalid cover checkpoint size");
    values.resize(n);
    f.read(reinterpret_cast<char*>(values.data()), std::size_t(n)*sizeof(T));
}

// The driver names the cache by a hash of the full operation list and
// compiler source. A phase's processed prefix is exactly its edges vector.
void save(const std::string& path, const std::vector<Phase>& phases, bool complete) {
    std::ofstream f(path + ".tmp", std::ios::binary);
    f.exceptions(std::ios::badbit | std::ios::failbit);
    for (auto& phase : phases) {
        if (!complete) write_vector(f, phase.keys);
        write_vector(f, phase.edges);
    }
    f.close();
    fs::rename(path + ".tmp", path);
}

#ifdef SITE_COVER_GRAPH
#include "site_cover_graph.hpp"
#endif

int main(int argc, char** argv) {
    static_assert(std::endian::native == std::endian::little && sizeof(Pair) == 8);
#ifdef SITE_COVER_GRAPH
    if (argc == 3 && std::string(argv[2]) == "--graph") return graph_cover::compile(argv[1]);
#endif
    bool cliques = argc == 3 && std::string(argv[2]) == "--cliques";
    if (argc != 2 && !cliques) return 3;
    std::string path = argv[1], resume = path + ".partial";
    std::cin.exceptions(std::ios::failbit | std::ios::badbit);
    int n;
    Index cap;
    std::cin >> n >> cap;
    if (n < 2 || n > 1000 || cap < 1 || cap >= INT32_MAX) return 3;
    std::vector<Step> steps(n);
    for (auto& s : steps) {
        std::cin >> s.length;
        if (s.length < 1 || s.length > 24) return 3;
        for (auto* positions : {&s.incoming, &s.keep}) {
            int count;
            std::cin >> count;
            if (count < 0 || count > 25) return 3;
            positions->resize(count);
            for (auto& p : *positions) {
                std::cin >> p;
                if (p < 0 || p >= s.length + int(positions == &s.keep)) return 3;
            }
        }
        if (cliques) {
            std::cin >> s.cliques;
            if (s.cliques >> s.keep.size()) return 3;
        }
    }
    for (int i = 0; i < n; ++i)
        if (int(steps[i].keep.size()) != steps[(i+1)%n].length) return 3;

    std::vector<Phase> phases(n);
    std::size_t total = 0;
    if (fs::exists(resume)) {
        std::ifstream f(resume, std::ios::binary);
        f.exceptions(std::ios::failbit | std::ios::badbit);
        for (auto& phase : phases) {
            read_vector(f, phase.keys, cap);
            read_vector(f, phase.edges, cap);
            if (phase.edges.size() > phase.keys.size()) return 3;
            phase.rebuild();
            total += phase.keys.size();
        }
        if (phases[0].keys.empty() || phases[0].keys[0] != 0 || total > cap) return 3;
    } else {
        phases[0].enter(0); // all initial sites connected to the wired set
        total = 1;
    }
    using Clock = std::chrono::steady_clock;
    auto saved = Clock::now();
    const char* stop = std::getenv("RMQ_STOP_FILE");
    for (int i = 0; ; i = (i+1)%n) {
        auto& phase = phases[i];
        auto& next = phases[(i+1)%n];
        if (phase.edges.size() == phase.keys.size()) {
            if (std::all_of(phases.begin(), phases.end(), [](const Phase& p) {
                return p.edges.size() == p.keys.size();
            })) break;
            continue;
        }
        while (phase.edges.size() < phase.keys.size()) {
            Key key = phase.keys[phase.edges.size()];
            auto before = next.keys.size();
            auto left = steps[i].successor(key, false);
            auto right = steps[i].successor(key, true);
            if (total + 2 > cap) {
                int needed = int(left != dead_key && !next.contains(left))
                           + int(right != left && right != dead_key && !next.contains(right));
                if (total + needed > cap) {
                    save(resume, phases, false);
                    std::cerr << "cover state cap reached\n";
                    return 1;
                }
            }
            phase.edges.push_back({next.enter(left), next.enter(right)});
            total += next.keys.size() - before;
        }
        bool halt = stop && fs::exists(stop);
        if (halt || Clock::now() - saved >= std::chrono::seconds(60)) {
            save(resume, phases, false);
            saved = Clock::now();
            if (halt) return 2;
        }
        if (i == n-1) std::cerr << "cover: " << total << " reachable states\n";
    }
    save(path, phases, true);
    if (fs::exists(resume)) fs::remove(resume);
}
