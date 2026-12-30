// Packed site frontier for site_strip_certify.py.
// Build with g++ -O3 -std=c++20 -fno-fast-math -ffp-contract=off.

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Word = std::uint64_t;
using State = unsigned __int128;
constexpr int label_bits = 5;
constexpr int closed_label = 31;
constexpr int max_labels = 25;
constexpr State empty_key = ~static_cast<State>(0);
constexpr std::size_t load_numerator = 9;
constexpr std::size_t load_denominator = 10;
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == sizeof(Word));

struct StateHash {
    size_t operator()(State state) const {
        Word x = static_cast<Word>(state) ^ std::rotl(static_cast<Word>(state >> 64), 23);
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 27;
        x *= 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
};

class Masses {
public:
    Masses() = default;

    Masses(const Masses&) = delete;
    Masses& operator=(const Masses&) = delete;

    double& operator[](State state) {
        ensure_capacity(used_.size() + 1);
        const std::size_t slot = find_slot(state);
        if (keys_[slot] == empty_key) {
            keys_[slot] = state;
            values_[slot] = 0;
            used_.push_back(static_cast<std::uint32_t>(slot));
        }
        return values_[slot];
    }

    void reserve(std::size_t expected) {
        if (expected <= capacity_ * load_numerator / load_denominator) return;
        std::size_t wanted = 16;
        while (wanted * load_numerator / load_denominator < expected)
            wanted <<= 1;
        rehash(wanted);
    }

    void clear() {
        for (std::uint32_t slot : used_) keys_[slot] = empty_key;
        used_.clear();
    }

    void swap(Masses& other) noexcept {
        std::swap(capacity_, other.capacity_);
        std::swap(mask_, other.mask_);
        keys_.swap(other.keys_);
        values_.swap(other.values_);
        used_.swap(other.used_);
    }

    std::size_t size() const { return used_.size(); }
    const std::vector<std::uint32_t>& slots() const { return used_; }
    State key(std::size_t slot) const { return keys_[slot]; }
    double value(std::size_t slot) const { return values_[slot]; }

private:
    std::size_t capacity_ = 0;
    std::size_t mask_ = 0;
    std::vector<State> keys_;
    std::vector<double> values_;
    std::vector<std::uint32_t> used_;

    std::size_t hash(State state) const {
        return StateHash{}(state);
    }

    std::size_t find_slot(State state) const {
        std::size_t slot = hash(state) & mask_;
        while (keys_[slot] != empty_key && keys_[slot] != state)
            slot = (slot + 1) & mask_;
        return slot;
    }

    void ensure_capacity(std::size_t expected) {
        if (capacity_ != 0
            && expected <= capacity_ * load_numerator / load_denominator)
            return;
        rehash(capacity_ == 0 ? 16 : capacity_ << 1);
    }

    void rehash(std::size_t wanted) {
        std::size_t capacity = 16;
        while (capacity < wanted) capacity <<= 1;
        std::vector<State> old_keys = std::move(keys_);
        std::vector<double> old_values = std::move(values_);
        std::vector<std::uint32_t> old_used = std::move(used_);

        capacity_ = capacity;
        mask_ = capacity - 1;
        keys_.assign(capacity_, empty_key);
        values_.assign(capacity_, 0);
        used_.clear();
        used_.reserve(old_used.size());
        for (std::uint32_t old_slot : old_used) {
            const State state = old_keys[old_slot];
            const std::size_t slot = find_slot(state);
            keys_[slot] = state;
            values_[slot] = old_values[old_slot];
            used_.push_back(static_cast<std::uint32_t>(slot));
        }
    }
};

int label(State state, int position) {
    return (state >> (position * label_bits)) & 31;
}

State put(int value, int position) {
    return static_cast<State>(value) << (position * label_bits);
}

State canonical(State state, int length) {
    std::array<int, 32> names;
    names.fill(-1);
    names[0] = 0;
    names[1] = 1;
    int count = 2;
    State next = 0;
    for (int i = 0; i < length; ++i) {
        int value = label(state, i);
        if (value == closed_label) {
            next |= put(closed_label, i);
        } else {
            if (names[value] < 0) names[value] = count++;
            next |= put(names[value], i);
        }
    }
    return next;
}

int new_label(State state, int length) {
    int largest = 1;
    for (int i = 0; i < length; ++i) {
        int value = label(state, i);
        if (value >= 2 && value < closed_label) largest = std::max(largest, value);
    }
    return largest + 1;
}

bool live(State state, int length, int tag) {
    for (int i = 0; i < length; ++i)
        if (label(state, i) == tag) return true;
    return false;
}

bool noncrossing(State state, int length) {
    for (int a = 0; a < length; ++a) {
        int first = label(state, a);
        if (first == closed_label) continue;
        for (int b = a + 1; b < length; ++b) {
            int second = label(state, b);
            if (second == closed_label || second == first) continue;
            for (int c = b + 1; c < length; ++c) {
                if (label(state, c) != first) continue;
                for (int d = c + 1; d < length; ++d)
                    if (label(state, d) == second) return false;
            }
        }
    }
    return true;
}

State merge(State state, int length, int left, int right, bool& success) {
    int a = label(state, left), b = label(state, right);
    if (a == closed_label || b == closed_label || a == b) return state;
    if ((a == 0 && b == 1) || (a == 1 && b == 0)) {
        success = true;
        return state;
    }
    if (a > b) std::swap(a, b);
    State next = 0;
    for (int i = 0; i < length; ++i) {
        int value = label(state, i);
        if (value == b) value = a;
        next |= put(value, i);
    }
    return canonical(next, length);
}

State mark(State state, int length, int position, int tag, bool& success) {
    int old = label(state, position);
    if (old == closed_label) return state;
    if (old == tag) return state;
    if ((old == 0 && tag == 1) || (old == 1 && tag == 0)) {
        success = true;
        return state;
    }
    State next = 0;
    for (int i = 0; i < length; ++i) {
        int value = label(state, i);
        if (value == old) value = tag;
        next |= put(value, i);
    }
    return canonical(next, length);
}

template <bool upper>
double outward(double value) {
    Word bits = std::bit_cast<Word>(value);
    if constexpr (upper) return std::bit_cast<double>(bits + 1);
    return bits ? std::bit_cast<double>(bits - 1) : 0;
}

template <bool upper>
double product(double a, double b) {
    return a && b ? outward<upper>(a * b) : 0;
}

template <bool upper>
void add(double& a, double b) {
    if (b) a = a ? outward<upper>(a + b) : b;
}

struct Vertex {
    bool root;
    double weight;
    std::vector<int> incoming;
    std::vector<int> keep;
    // Extra terminal weight when an earlier neighbour is closed.
    std::vector<std::pair<int, double>> if_closed;
    unsigned cliques = 0;
};

// The name is derived by the driver from the full input, including the root
// and the directed probability bounds. Save in iteration order so that a
// resumed sum uses the same order of additions.
struct Snapshot {
    std::size_t step = 0, peak = 1, count = 0;
    double answer = 0;
};

void save(const std::string& path, Snapshot progress, const Masses& table) {
    if (path.empty()) return;
    progress.count = table.size();
    std::ofstream f(path + ".tmp", std::ios::binary);
    f.exceptions(std::ios::failbit | std::ios::badbit);
    f.write(reinterpret_cast<const char*>(&progress), sizeof(progress));
    for (auto slot : table.slots()) {
        State state = table.key(slot);
        double mass = table.value(slot);
        f.write(reinterpret_cast<const char*>(&state), sizeof(state));
        f.write(reinterpret_cast<const char*>(&mass), sizeof(mass));
    }
    f.close();
    std::filesystem::rename(path + ".tmp", path);
}

// Fused no-pruning sweep: introduce the site, merge all its open neighbours,
// optionally select it as the terminal, and project before the hash lookup.
// A state with a terminal never selects a second one.
int upper_sweep(const std::vector<Vertex>& vertices, double open, double closed,
                std::size_t cap) {
    const char* stop = std::getenv("RMQ_STOP_FILE");
    const char* checkpoint = std::getenv("SITE_SWEEP_CHECKPOINT");
    const std::string path = checkpoint ? checkpoint : "";
    const char* progress = std::getenv("RMQ_PROGRESS_FILE");
    using Clock = std::chrono::steady_clock;
    auto saved_at = Clock::now();
    Snapshot run;
    Masses values, next;
    if (!path.empty() && std::filesystem::exists(path)) {
        std::ifstream f(path, std::ios::binary);
        f.exceptions(std::ios::failbit | std::ios::badbit);
        f.read(reinterpret_cast<char*>(&run), sizeof(run));
        if (run.step > vertices.size() || run.count > run.peak || run.peak > cap
                || !std::isfinite(run.answer) || run.answer < 0) return 3;
        values.reserve(run.count);
        for (std::size_t i = 0; i < run.count; ++i) {
            State state;
            double mass;
            f.read(reinterpret_cast<char*>(&state), sizeof(state));
            f.read(reinterpret_cast<char*>(&mass), sizeof(mass));
            if (state == empty_key || !std::isfinite(mass) || mass <= 0) return 3;
            values[state] = mass;
        }
        if (values.size() != run.count) return 3;
    } else {
        values[0] = 1;
    }
    bool root_seen = false;
    int length = 0;
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        const Vertex& v = vertices[i];
        root_seen |= v.root;
        const int added = length;
        length = static_cast<int>(v.keep.size());
        if (i < run.step) continue;
        if (added >= max_labels) return 3;
        if (stop && std::filesystem::exists(stop)) {
            save(path, run, values);
            return 2;
        }
        next.clear();
        next.reserve(values.size());
        for (auto slot : values.slots()) {
            const State state = values.key(slot);
            const double mass = values.value(slot);
            const bool terminal = live(state, added, 1);
            // Labels 0 and 1 are reserved. At most 24 previous sites are
            // live; 30 is a fresh temporary label and 31 means closed.
            for (int occupied = v.root ? 1 : 0; occupied <= 1; ++occupied) {
                const double part = product<true>(mass, occupied ? open : closed);
                unsigned joined = 0;
                int component = closed_label;
                if (occupied) {
                    joined = v.root ? 1u : 0u;
                    for (int pos : v.incoming) joined |= 1u << label(state, pos);
                    joined &= ~(1u << closed_label);
                    if ((joined & 3u) == 3u) {
                        add<true>(run.answer, part);
                        continue;
                    }
                    component = joined ? std::countr_zero(joined) : 30;
                }
                // Canonicalize only the retained labels. Keep the image of
                // the new component for the weighted terminal branch.
                std::array<int, 32> names{};
                int fresh = 2;
                unsigned seen = 0;
                State projected = 0;
                for (int j = 0; j < length; ++j) {
                    int pos = v.keep[j];
                    int a = pos == added ? component : label(state, pos);
                    if (joined & (1u << a)) a = component;
                    seen |= 1u << a;
                    if (a > 1 && a != closed_label) {
                        if (!names[a]) names[a] = fresh++;
                        a = names[a];
                    }
                    projected |= put(a, j);
                }
                if (occupied && !terminal && (v.weight || !v.if_closed.empty())) {
                    double weight = v.weight;
                    for (auto [pos, extra] : v.if_closed)
                        if (label(state, pos) == closed_label) add<true>(weight, extra);
                    if (weight) {
                        const double selected = product<true>(part, weight);
                        if (component == 0) add<true>(run.answer, selected);
                        else if (names[component] && (!root_seen || (seen & 1u))) {
                            int pos = 0;
                            while (label(projected, pos) != names[component]) ++pos;
                            bool success = false;
                            State marked = mark(projected, length, pos, 1, success);
                            add<true>(next[marked], selected);
                        }
                    }
                }
                if (root_seen && !(seen & 1u)) continue;
                if (terminal && !(seen & 2u)) continue;
                add<true>(next[projected], part);
            }
        }
        values.swap(next);
        run.step = i + 1;
        run.peak = std::max(run.peak, values.size());
        if (run.peak > cap) return 1;
        if (progress) std::ofstream(progress) << run.step << "/" << vertices.size()
                                            << " site sweep, states " << values.size();
        if (Clock::now() - saved_at >= std::chrono::seconds(90)) {
            save(path, run, values);
            saved_at = Clock::now();
        }
    }
    if (!std::isfinite(run.answer)) return 3;
    std::cout << std::bit_cast<Word>(run.answer) << ' ' << run.peak << '\n';
    return 0;
}

template <bool upper, bool planar>
int sweep(const std::vector<Vertex>& vertices, double open, double closed,
          std::size_t cap) {
    const char* stop = std::getenv("RMQ_STOP_FILE");
    Masses values, next;
    values.reserve(4);
    values[0] = 1;
    int length = 0;
    double answer = 0;
    std::size_t peak = 1;
    bool root_seen = false;

    for (const auto& vertex : vertices) {
        if (stop && std::filesystem::exists(stop)) return 2;
        if (length >= max_labels) {
            std::cerr << "frontier exceeds packed state capacity\n";
            return 3;
        }

        const int added = length++;
        next.clear();
        // The two branches can at most double the number of entries, but
        // reserving that upper bound up front creates a large unused table
        // and a second table during rehashing.  Let Masses grow on demand;
        // this changes storage only, not the exact outward-rounded sum.
        next.reserve(values.size());
        for (std::size_t slot : values.slots()) {
            const State state = values.key(slot);
            const double mass = values.value(slot);
            add<upper>(next[state | put(closed_label, added)],
                       product<upper>(mass, closed));
            add<upper>(next[state | put(new_label(state, added), added)],
                       product<upper>(mass, open));
        }
        values.swap(next);

        for (int old : vertex.incoming) {
            next.clear();
            next.reserve(values.size());
            for (std::size_t slot : values.slots()) {
                const State state = values.key(slot);
                const double mass = values.value(slot);
                bool success = false;
                State target = merge(state, length, old, added, success);
                if (success) add<upper>(answer, mass);
                else add<upper>(next[target], mass);
            }
            values.swap(next);
        }

        if (vertex.root) {
            root_seen = true;
            next.clear();
            next.reserve(values.size());
            for (std::size_t slot : values.slots()) {
                const State state = values.key(slot);
                const double mass = values.value(slot);
                bool success = false;
                State target = mark(state, length, added, 0, success);
                if (success) add<upper>(answer, mass);
                else if (label(state, added) != closed_label)
                    add<upper>(next[target], mass);
            }
            values.swap(next);
        }

        if (vertex.weight) {
            next.clear();
            next.reserve(values.size());
            for (std::size_t slot : values.slots()) {
                const State state = values.key(slot);
                const double mass = values.value(slot);
                if (live(state, length, 1)) {
                    add<upper>(next[state], mass);
                    continue;
                }
                if (label(state, added) != closed_label) {
                    bool success = false;
                    State target = mark(state, length, added, 1, success);
                    double selected = product<upper>(mass, vertex.weight);
                    if (success) add<upper>(answer, selected);
                    else add<upper>(next[target], selected);
                }
                add<upper>(next[state], mass);
            }
            values.swap(next);
        }

        if (vertex.keep.size() < static_cast<std::size_t>(length)) {
            next.clear();
            next.reserve(values.size());
            for (std::size_t slot : values.slots()) {
                const State state = values.key(slot);
                const double mass = values.value(slot);
                State target = 0;
                for (int i = 0; i < static_cast<int>(vertex.keep.size()); ++i)
                    target |= put(label(state, vertex.keep[i]), i);
                target = canonical(target, static_cast<int>(vertex.keep.size()));
                if ((root_seen && !live(target, static_cast<int>(vertex.keep.size()), 0)) ||
                    (live(state, length, 1) &&
                     !live(target, static_cast<int>(vertex.keep.size()), 1))) {
                    continue;
                }
                if constexpr (planar) {
                    if (!noncrossing(target,
                                     static_cast<int>(vertex.keep.size())))
                        continue;
                }
                add<upper>(next[target], mass);
            }
            values.swap(next);
            length = static_cast<int>(vertex.keep.size());
        }

        peak = std::max(peak, values.size());
        if (peak > cap) return 1;
    }
    std::cout << std::bit_cast<Word>(answer) << ' ' << peak << '\n';
    return 0;
}

#ifdef SITE_PAIR_MASSES
#include "site_pair_masses.hpp"
#endif

int main(int argc, char** argv) {
    const bool cliques = argc == 3 && std::string(argv[2]) == "--cliques";
    const bool pairs = (argc == 2 || cliques) && std::string(argv[1]) == "--pair-masses";
    if (argc != 1 && !pairs) return 3;
    int mode;
    Word open_bits, closed_bits;
    int count;
    std::size_t cap;
    if (!(std::cin >> mode >> open_bits >> closed_bits >> count >> cap)) return 3;
    double open = std::bit_cast<double>(open_bits);
    double closed = std::bit_cast<double>(closed_bits);
    std::vector<Vertex> vertices;
    vertices.reserve(count);
    for (int i = 0; i < count; ++i) {
        int root, degree, keep_count;
        Word weight_bits;
        std::cin >> root >> weight_bits >> degree;
        Vertex vertex{root != 0, std::bit_cast<double>(weight_bits), {}, {}, {}};
        vertex.incoming.resize(degree);
        for (int& x : vertex.incoming) std::cin >> x;
        std::cin >> keep_count;
        vertex.keep.resize(keep_count);
        for (int& x : vertex.keep) std::cin >> x;
        if (mode == 4) {
            int n;
            std::cin >> n;
            for (int j = 0; j < n; ++j) {
                int pos;
                Word bits;
                std::cin >> pos >> bits;
                if (std::find(vertex.incoming.begin(), vertex.incoming.end(), pos)
                        == vertex.incoming.end()) return 3;
                vertex.if_closed.emplace_back(pos, std::bit_cast<double>(bits));
            }
        }
        if (cliques) std::cin >> vertex.cliques;
        if (!std::cin) return 3;
        if (keep_count > max_labels) {
            std::cerr << "frontier exceeds packed state capacity\n";
            return 3;
        }
        if (vertex.cliques >> keep_count) return 3;
        vertices.push_back(std::move(vertex));
    }
    if (pairs) {
#ifdef SITE_PAIR_MASSES
        if (mode == 3 || mode == 4)
            return pair_sweep(vertices, open, closed, cap, cliques);
#endif
        std::cerr << "pair masses require an unpruned upper sweep and -DSITE_PAIR_MASSES\n";
        return 3;
    }
    if (mode == 0) return sweep<false, false>(vertices, open, closed, cap);
    if (mode == 1) return sweep<true, true>(vertices, open, closed, cap);
    if (mode == 3 || mode == 4) return upper_sweep(vertices, open, closed, cap);
    return 3;
}
