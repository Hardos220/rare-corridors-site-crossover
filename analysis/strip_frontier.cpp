// Packed frontier for strip_certify.py. Build with clang++ -O3 -std=c++20
// -fno-fast-math -ffp-contract=off. Input and output probabilities are IEEE bits.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <limits>
#include <unordered_map>
#include <vector>

using Word = std::uint64_t;
using State = unsigned __int128;
constexpr int label_bits = 5;
constexpr int max_labels = 25;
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

using Masses = std::unordered_map<State, double, StateHash>;

int label(State state, int position) {
    return (state >> (position * label_bits)) & 31;
}

State put(int value, int position) {
    return static_cast<State>(value) << (position * label_bits);
}

State join(State state, int length, int left, int right) {
    const int a = std::min(left, right);
    const int b = std::max(left, right);
    State next = 0;
    for (int i = 0; i < length; ++i) {
        const int v = label(state, i);
        next |= put(v == b ? a : v - (v > b), i);
    }
    return next;
}

State restrict_state(State state, const std::vector<int>& keep,
                     std::array<int, max_labels>& rename) {
    rename.fill(-1);
    State next = 0;
    int count = 0;
    for (int i = 0; i < static_cast<int>(keep.size()); ++i) {
        const int old = label(state, keep[i]);
        if (rename[old] < 0) {
            rename[old] = count++;
        }
        next |= put(rename[old], i);
    }
    return next;
}

State restrict_state(State state, const std::vector<int>& keep) {
    std::array<int, max_labels> rename;
    return restrict_state(state, keep, rename);
}

int new_label(State state, int end) {
    int largest = 1;
    for (int i = 2; i < end; ++i) {
        largest = std::max(largest, label(state, i));
    }
    return largest + 1;
}

bool live(State state, int length, int tag) {
    for (int i = 2; i < length; ++i) {
        if (label(state, i) == tag) {
            return true;
        }
    }
    return false;
}

// All operands are nonnegative. An extra ULP encloses the exact operation
// even at subnormal results. Zeros can be bypassed when the result is exact.
template <bool upper>
double outward(double value) {
    Word bits = std::bit_cast<Word>(value);
    if constexpr (upper) {
        return std::bit_cast<double>(bits + 1);
    }
    return bits ? std::bit_cast<double>(bits - 1) : 0;
}

template <bool upper>
double product(double a, double b) {
    return a && b ? outward<upper>(a * b) : 0;
}

template <bool upper>
void add(double& a, double b) {
    if (b) {
        a = a ? outward<upper>(a + b) : b;
    }
}

struct Vertex {
    bool root;
    double weight;
    std::vector<int> incoming;
    std::vector<int> keep;
};

template <bool upper>
int sweep(const std::vector<Vertex>& vertices, double open, double closed,
          double prune, std::size_t cap) {
    const char* stop = std::getenv("RMQ_STOP_FILE");
    std::vector<double> remaining(vertices.size() + 1);
    for (std::size_t i = vertices.size(); i-- > 0;) {
        remaining[i] = remaining[i + 1];
        add<upper>(remaining[i], vertices[i].weight);
    }
    Masses values{{put(1, 1), 1}}, next;
    int length = 2;
    double answer = 0;
    std::size_t peak = 1;
    bool root_seen = false;
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        if (stop && std::filesystem::exists(stop)) {
            return 2;
        }
        const auto& v = vertices[i];
        const int added = length++;
        if (length > max_labels) {
            return 1;
        }
        next.clear();
        next.reserve(values.size());
        for (auto [state, mass] : values) {
            next.emplace(state | put(new_label(state, added), added), mass);
        }
        values.swap(next);

        for (int old : v.incoming) {
            next.clear();
            next.reserve(values.size());
            for (auto [state, mass] : values) {
                const int a = label(state, old), b = label(state, added);
                if (a == b) {
                    add<upper>(next[state], mass);
                    continue;
                }
                const double absent = product<upper>(mass, closed);
                const double present = product<upper>(mass, open);
                if (absent) {
                    add<upper>(next[state], absent);
                }
                if (present && a + b == 1) {
                    add<upper>(answer, present);
                } else if (present) {
                    add<upper>(next[join(state, length, a, b)], present);
                }
            }
            values.swap(next);
            peak = std::max(peak, values.size());
            if (peak > cap) {
                std::cerr << peak << " states\n";
                return 1;
            }
        }

        if (v.root) {
            root_seen = true;
            next.clear();
            next.reserve(values.size());
            for (auto [state, mass] : values) {
                const int b = label(state, added);
                if (b == 1) {
                    add<upper>(answer, mass);
                } else {
                    add<upper>(next[b ? join(state, length, 0, b) : state], mass);
                }
            }
            values.swap(next);
        }

        if (v.weight) {
            // A state with tag 1 live has already chosen a terminal bond;
            // only states without that tag can add a new weighted branch.
            next.clear();
            for (auto [state, mass] : values) {
                if (!live(state, length, 1)) {
                    const double selected = product<upper>(mass, v.weight);
                    if (selected) {
                        const int b = label(state, added);
                        if (b == 0) {
                            add<upper>(answer, selected);
                        } else {
                            add<upper>(next[join(state, length, 1, b)], selected);
                        }
                    }
                }
            }
            for (auto [state, mass] : next) {
                add<upper>(values[state], mass);
            }
            peak = std::max(peak, values.size());
            if (peak > cap) {
                std::cerr << peak << " states\n";
                return 1;
            }
        }

        if (v.keep.size() < static_cast<std::size_t>(length)) {
            next.clear();
            next.reserve(values.size());
            for (auto [state, mass] : values) {
                const State target = restrict_state(state, v.keep);
                if ((root_seen && !live(target, v.keep.size(), 0)) ||
                    (live(state, length, 1) && !live(target, v.keep.size(), 1))) {
                    continue;
                }
                add<upper>(next[target], mass);
            }
            values.swap(next);
            length = v.keep.size();
        }

        if (prune > 0) {
            double plain = 0, tagged = 0;
            for (auto it = values.begin(); it != values.end();) {
                if (it->second < prune) {
                    if constexpr (upper) {
                        auto& dropped = live(it->first, length, 1) ? tagged : plain;
                        add<upper>(dropped, it->second);
                    }
                    it = values.erase(it);
                } else {
                    ++it;
                }
            }
            if constexpr (upper) {
                add<upper>(answer, tagged);
                add<upper>(answer, product<upper>(plain, remaining[i + 1]));
            }
        }
    }
    std::cout << std::bit_cast<Word>(answer) << ' ' << peak << '\n';
    return 0;
}

struct Reward {
    double mass = 0;
    std::array<double, max_labels> moment{};
};

using Moments = std::unordered_map<State, Reward, StateHash>;

// For a partition state, keep the ordinary probability and the first moment
// of the reward carried by each component. Credit a reward on its first join
// to the root. This computes the same weighted sum without a second marked
// component for each possible position of the terminal bond.
void move_reward(Reward& target, const Reward& from, int components,
                 double factor, int a, int b, double& answer) {
    const auto scale = [factor](double x) {
        return factor == 1 ? x : product<true>(x, factor);
    };
    add<true>(target.mass, scale(from.mass));
    for (int c = 2; c < components; ++c) {
        if (!from.moment[c]) {
            continue;
        }
        const int to = c == b ? a : c - (c > b);
        if (to == 0) {
            add<true>(answer, scale(from.moment[c]));
        } else {
            add<true>(target.moment[to], scale(from.moment[c]));
        }
    }
}

int sweep_moments(const std::vector<Vertex>& vertices, double open, double closed,
                  double prune, std::size_t cap) {
    const char* stop = std::getenv("RMQ_STOP_FILE");
    std::vector<double> remaining(vertices.size() + 1);
    for (std::size_t i = vertices.size(); i-- > 0;) {
        remaining[i] = remaining[i + 1];
        add<true>(remaining[i], vertices[i].weight);
    }
    Moments values, next;
    values[put(1, 1)].mass = 1;
    int length = 2;
    double answer = 0;
    std::size_t peak = 1;
    bool root_seen = false;
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        if (stop && std::filesystem::exists(stop)) {
            return 2;
        }
        const auto& v = vertices[i];
        const int added = length++;
        if (length > max_labels) {
            return 1;
        }
        next.clear();
        next.reserve(values.size());
        while (!values.empty()) {
            auto item = values.extract(values.begin());
            item.key() |= put(new_label(item.key(), added), added);
            next.insert(std::move(item));
        }
        values.swap(next);
        for (int old : v.incoming) {
            next.clear();
            next.reserve(values.size());
            for (const auto& [state, entry] : values) {
                const int a = label(state, old), b = label(state, added);
                const int components = new_label(state, length);
                if (a == b) {
                    move_reward(next[state], entry, components, 1, 0, max_labels, answer);
                    continue;
                }
                move_reward(next[state], entry, components, closed, 0, max_labels, answer);
                const auto joined = join(state, length, a, b);
                move_reward(next[joined], entry, components, open,
                            std::min(a, b), std::max(a, b), answer);
            }
            values.swap(next);
            peak = std::max(peak, values.size());
            if (peak > cap) {
                std::cerr << peak << " states\n";
                return 1;
            }
        }

        if (v.root) {
            root_seen = true;
            next.clear();
            next.reserve(values.size());
            for (const auto& [state, entry] : values) {
                const int b = label(state, added);
                const State joined = join(state, length, 0, b);
                move_reward(next[joined], entry, new_label(state, length), 1, 0, b, answer);
            }
            values.swap(next);
        }
        if (v.weight) {
            for (auto& [state, entry] : values) {
                const int c = label(state, added);
                add<true>(c == 0 ? answer : entry.moment[c], product<true>(v.weight, entry.mass));
            }
        }

        if (v.keep.size() < static_cast<std::size_t>(length)) {
            next.clear();
            next.reserve(values.size());
            for (const auto& [state, entry] : values) {
                std::array<int, max_labels> rename;
                const State target = restrict_state(state, v.keep, rename);
                if (root_seen && !live(target, v.keep.size(), 0)) {
                    continue;
                }
                auto& to = next[target];
                add<true>(to.mass, entry.mass);
                for (int c = 2; c < length; ++c) {
                    if (rename[c] >= 2) {
                        add<true>(to.moment[rename[c]], entry.moment[c]);
                    }
                }
            }
            values.swap(next);
            length = v.keep.size();
        }

        if (prune > 0) {
            double dropped_mass = 0, dropped_reward = 0;
            for (auto it = values.begin(); it != values.end();) {
                const auto& entry = it->second;
                if (entry.mass < prune) {
                    add<true>(dropped_mass, entry.mass);
                    for (int c = 2; c < length; ++c) {
                        add<true>(dropped_reward, entry.moment[c]);
                    }
                    it = values.erase(it);
                } else {
                    ++it;
                }
            }
            add<true>(answer, dropped_reward);
            add<true>(answer, product<true>(dropped_mass, remaining[i + 1]));
        }
    }
    std::cout << std::bit_cast<Word>(answer) << ' ' << peak << '\n';
    return 0;
}

int main() {
    std::ios::sync_with_stdio(false);
    Word op, cl, cutoff;
    int mode;
    std::size_t count, cap;
    if (!(std::cin >> mode >> op >> cl >> cutoff >> count >> cap)) {
        return 3;
    }
    std::vector<Vertex> vertices(count);
    for (auto& v : vertices) {
        Word weight;
        std::size_t size;
        std::cin >> v.root >> weight >> size;
        v.weight = std::bit_cast<double>(weight);
        v.incoming.resize(size);
        for (auto& j : v.incoming) std::cin >> j;
        std::cin >> size;
        v.keep.resize(size);
        for (auto& j : v.keep) std::cin >> j;
    }
    if (!std::cin) {
        return 3;
    }
    const double p = std::bit_cast<double>(op), q = std::bit_cast<double>(cl);
    const double prune = std::bit_cast<double>(cutoff);
    if (mode == 2) {
        return sweep_moments(vertices, p, q, prune, cap);
    }
    return mode == 1 ? sweep<true>(vertices, p, q, prune, cap)
                     : sweep<false>(vertices, p, q, prune, cap);
}
