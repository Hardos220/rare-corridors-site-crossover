// Independent finite site calculation. The state is a graph on untested
// sites and at most two permanent marks. No past partition is retained.
// Build: c++ -std=c++20 -O3 site_exit_replay.cpp -o site_exit_replay
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;
using U = std::uint64_t;
using Mask = std::uint32_t;
using Mass = unsigned __int128;
constexpr Mass unit = Mass(1) << 96;
constexpr int max_sites = 23;
constexpr int queries = 4;

static void require(bool test, const char* what) {
    if (!test) throw std::runtime_error(what);
}

static Mass plus(Mass a, Mass b) {
    require(a+b >= a, "sum overflow");
    return a+b;
}

static Mass times(Mass a, Mass b) {
    Mass product;
    require(!__builtin_mul_overflow(a, b, &product), "product overflow");
    return product;
}

// The selector is on a 2^-64 grid, masses on a 2^-96 grid. Split both
// unsigned integers so that even a tilt above one never wraps a product.
static Mass weighted(Mass x, Mass w, bool upper) {
    Mass low = Mass(U(x))*U(w);
    Mass high = plus(times(x >> 64, w), Mass(U(x)) * (w >> 64));
    return plus(high, (low >> 64) + (upper && U(low) != 0));
}

static U mix(U x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct Step {
    bool root;
    int slot;
    Mask forward, keep, set;
    std::array<Mask, max_sites> physical{};
    // Precompute the conditional charge for each pending occupancy mask.
    std::array<Mass, 1 << queries> weight{};
};

template<int Words>
struct Key {
    std::array<U, Words> data{};
    bool operator==(const Key&) const = default;
    U hash() const {
        U h = data[0];
        for (int i = 1; i < Words; ++i)
            h ^= std::rotl(data[i]*0x9e3779b97f4a7c15ULL, i*13);
        return mix(h);
    }
    bool has(int k) const { return (data[k/64] >> (k%64)) & 1; }
    void insert(int k) { data[k/64] |= U(1) << (k%64); }
    void remove(int k) { data[k/64] &= ~(U(1) << (k%64)); }
};

// Keep addresses stable and avoid copying an entire layer on vector growth.
template<int Words>
class Layer {
    struct Entry {
        Key<Words> key;
        Mass mass;
    };
    static constexpr unsigned shift = 13, block = 1u << shift;
    std::vector<std::unique_ptr<Entry[]>> chunks;
    std::vector<Mask> index;
    Mask size_ = 0;

    std::size_t locate(const Key<Words>& key) const {
        std::size_t mask = index.size()-1, i = key.hash() & mask;
        while (index[i] && (*this)[index[i]-1].key != key) i = (i+1) & mask;
        return i;
    }
public:
    Mask size() const { return size_; }
    const Entry& operator[](Mask i) const { return chunks[i >> shift][i & (block-1)]; }
    void clear() {
        size_ = 0;
        std::fill(index.begin(), index.end(), 0);
    }
    void add(const Key<Words>& key, Mass mass, Mask cap) {
        if (!mass) return;
        if (3ULL*(size_+1) > 2*index.size()) {
            index.assign(std::max<std::size_t>(16, 2*index.size()), 0);
            for (Mask i = 0; i < size_; ++i) index[locate((*this)[i].key)] = i+1;
        }
        auto& id = index[locate(key)];
        if (id) {
            Mask i = id-1;
            auto& value = chunks[i >> shift][i & (block-1)].mass;
            value = plus(value, mass);
            return;
        }
        require(size_ < cap, "StateLimit: future exit graph");
        if (size_ == block*chunks.size()) chunks.emplace_back(new Entry[block]);
        chunks[size_ >> shift][size_ & (block-1)] = {key, mass};
        id = ++size_;
    }
};

// The two bit sets name future neighbours of marks. Before processing
// the root there can only be a terminal. Later, a single mark is the
// root. With two marks only their eventual connection matters.
template<int Words>
struct Sweep {
    using G = Key<Words>;
    int n;
    Mask mask, cap;
    bool upper;
    U num, den;
    Mass answer = 0;
    Layer<Words> current, next;
    int edges[max_sites][max_sites]{};

    Sweep(int sites, Mask limit, bool up, U a, U b)
        : n(sites), mask((1u << sites)-1), cap(limit), upper(up), num(a), den(b) {
        int k = 2*n+queries;
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < j; ++i) edges[i][j] = edges[j][i] = k++;
        require(k <= Words*64, "graph does not fit");
    }

    void put(G g, Mask a, Mask b, Mask flags, Mass mass) {
        if (a < b) std::swap(a, b);
        g.data[0] |= U(a) | (U(b) << n) | (U(flags) << (2*n));
        next.add(g, mass, cap);
    }

    void unfill(G& g, Mask mark, Mask changed) const {
        // Only pairs with at least one new wire neighbour can have
        // become redundant since the preceding cut.
        for (; changed; changed &= changed-1) {
            int i = std::countr_zero(changed);
            mark &= ~(1u << i);
            for (Mask rest = mark; rest; rest &= rest-1)
                g.remove(edges[i][std::countr_zero(rest)]);
        }
    }

    void advance(G g, Mass mass, const Step& step, bool rooted) {
        Mask a = g.data[0] & mask, b = (g.data[0] >> n) & mask;
        Mask query = (g.data[0] >> (2*n)) & ((1u << queries)-1);
        g.data[0] &= ~((U(1) << (2*n+queries))-1);
        const Mask bit = step.slot < 0 ? 0 : 1u << step.slot;
        const bool hit_a = a & bit, hit_b = b & bit;
        Mask join = step.forward;
        if (bit) {
            a &= ~bit;
            b &= ~bit;
            for (int i = 0; i < n; ++i) {
                if (i == step.slot) continue;
                int k = edges[step.slot][i];
                if (g.has(k)) {
                    join |= 1u << i;
                    g.remove(k);
                }
            }
        }
        // Branch probabilities are exact rationals. A complementary
        // quotient gives both directed results using just one division.
        require(mass <= ~Mass(0)/num, "branch overflow");
        const Mass x = mass*num, floor = x/den;
        const bool extra = x != floor*den;
        const Mask flags = query & step.keep;
        if (!step.root && (!hit_a || a) && (!hit_b || b))
            put(g, a, b, flags, mass-floor-(!upper && extra));
        mass = floor + (upper && extra);
        if (!mass) return;

        const bool had_terminal = rooted ? (b || hit_b) : (a || hit_a);
        if (hit_a && (hit_b || step.root)) {
            answer = plus(answer, mass);
            return;
        }
        if (hit_a) {
            if (!(a | join)) {
                if (!had_terminal && step.weight[query])
                    answer = plus(answer, weighted(mass, step.weight[query], upper));
                return;
            }
            unfill(g, a | join, join & ~a);
            a |= join;
        } else if (hit_b) {
            if (!(b | join)) return;
            unfill(g, b | join, join & ~b);
            b |= join;
        }
        const Mask open_flags = flags | step.set;
        if (!had_terminal && step.weight[query]) {
            const Mass selected = weighted(mass, step.weight[query], upper);
            if (step.root || hit_a) answer = plus(answer, selected);
            else if (join) {
                G other = g;
                unfill(other, join, join);
                put(other, a, join, open_flags, selected);
            }
        }
        if (step.root) {
            if (join) {
                unfill(g, join, join);
                put(g, a, join, open_flags, mass);
            }
            return;
        }
        if (!hit_a && !hit_b) {
            for (Mask rest = join; rest; rest &= rest-1) {
                int i = std::countr_zero(rest);
                Mask targets = (rest & (rest-1)) & ~step.physical[i];
                if ((a >> i) & 1u) targets &= ~a;
                if ((b >> i) & 1u) targets &= ~b;
                for (; targets; targets &= targets-1)
                    g.insert(edges[i][std::countr_zero(targets)]);
            }
        }
        put(g, a, b, open_flags, mass);
    }

    int run(const std::vector<Step>& steps, const std::string& signature, const std::string& path) {
        using Clock = std::chrono::steady_clock;
        auto saved = Clock::now();
        auto stop = std::getenv("RMQ_STOP_FILE");
        auto progress = std::getenv("RMQ_PROGRESS_FILE");
        Mask done = 0, peak = 1;
        bool rooted = false;
        // Checkpoint includes the exact protocol and backend digest in
        // its signature. Store no compiler-dependent struct padding.
        auto snapshot = [&](bool write) {
            if (path.empty()) return;
            auto tmp = path+".tmp";
            std::fstream f;
            f.exceptions(std::ios::badbit | std::ios::failbit);
            f.open(write ? tmp : path, std::ios::binary |
                   (write ? std::ios::out | std::ios::trunc : std::ios::in));
            auto io = [&](auto& value) {
                if (write) f.write(reinterpret_cast<const char*>(&value), sizeof(value));
                else f.read(reinterpret_cast<char*>(&value), sizeof(value));
            };
            std::array<char, 64> id{};
            if (write) std::copy(signature.begin(), signature.end(), id.begin());
            io(id);
            require(std::equal(id.begin(), id.end(), signature.begin()), "wrong exit snapshot");
            Mask count = current.size();
            io(done); io(peak); io(count); io(answer);
            require(done <= steps.size() && count <= peak && peak <= cap, "bad snapshot counts");
            U check = mix(done ^ U(answer)) ^ mix(U(answer >> 64)) ^ mix(peak);
            for (Mask j = 0; j < count; ++j) {
                G key{};
                Mass mass = 0;
                if (write) { key = current[j].key; mass = current[j].mass; }
                io(key); io(mass);
                check = mix(check ^ key.hash() ^ U(mass)) ^ mix(U(mass >> 64));
                if (!write) current.add(key, mass, cap);
            }
            U stored = check;
            io(stored);
            require(check == stored && count == current.size(), "damaged exit snapshot");
            f.close();
            if (write) fs::rename(tmp, path);
        };
        if (!path.empty() && fs::exists(path)) snapshot(false);
        else current.add(G{}, unit, cap);
        for (Mask i = 0; i < steps.size(); ++i) {
            const Step& v = steps[i];
            if (i < done) { rooted |= v.root; continue; }
            if (stop && fs::exists(stop)) { snapshot(true); return 2; }
            next.clear();
            for (Mask j = 0; j < current.size(); ++j)
                advance(current[j].key, current[j].mass, v, rooted);
            std::swap(current, next);
            peak = std::max(peak, current.size());
            done = i+1;
            rooted |= v.root;
            if (progress) std::ofstream(progress) << done << "/" << steps.size()
                                                   << " exit states " << current.size();
            if (Clock::now()-saved >= std::chrono::seconds(90)) {
                snapshot(true);
                std::cerr << done << "/" << steps.size() << " states " << current.size()
                          << " peak " << peak << "\n";
                saved = Clock::now();
            }
        }
        require(rooted && !current.size(), "unfinished future exit graph");
        std::cout << U(answer >> 64) << ' ' << U(answer) << ' ' << peak << '\n';
        return 0;
    }
};

int main(int argc, char** argv) try {
    require(argc == 2 && std::string(argv[1]).size() == 64, "expected input digest");
    const char* checkpoint = std::getenv("SITE_SWEEP_CHECKPOINT");
    std::string path = checkpoint ? checkpoint : "";
    int n, count, upper;
    Mask cap;
    U a, b;
    std::cin.exceptions(std::ios::badbit | std::ios::failbit);
    std::cin >> n >> count >> upper >> a >> b >> cap;
    require(n > 0 && n <= max_sites && count > 0 && count <= 1000000 && a && a < b
            && cap && cap < INT32_MAX && (upper == 0 || upper == 1), "invalid exit inputs");
    std::vector<Step> steps(count);
    int roots = 0;
    for (auto& s : steps) {
        int terms;
        std::cin >> s.root >> s.slot >> s.forward >> s.keep >> s.set >> terms;
        roots += s.root;
        require(-1 <= s.slot && s.slot < n && !(s.forward >> n) && terms >= 0
                && !((s.keep | s.set) >> queries) && !(s.keep & s.set), "invalid exit step");
        for (int i = 0; i < terms; ++i) {
            Mask forbidden;
            U hi, lo;
            std::cin >> forbidden >> hi >> lo;
            require(!(forbidden >> queries), "invalid occupancy query");
            for (Mask j = 0; j < s.weight.size(); ++j)
                if (!(j & forbidden)) s.weight[j] = plus(s.weight[j], (Mass(hi) << 64) | lo);
        }
        for (int i = 0; i < n; ++i) {
            std::cin >> s.physical[i];
            require(!(s.physical[i] >> n), "invalid physical links");
        }
    }
    require(roots == 1, "expected one root");
    const int bits = n*(n+3)/2+queries;
    if (bits <= 128) return Sweep<2>(n, cap, upper, a, b).run(steps, argv[1], path);
    if (bits <= 192) return Sweep<3>(n, cap, upper, a, b).run(steps, argv[1], path);
    if (bits <= 256) return Sweep<4>(n, cap, upper, a, b).run(steps, argv[1], path);
    return Sweep<5>(n, cap, upper, a, b).run(steps, argv[1], path);
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 3;
}
