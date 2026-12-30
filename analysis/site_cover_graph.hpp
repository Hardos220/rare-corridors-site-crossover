// Future boundary graph: the wire is joined to a subset of unprocessed
// vertices. A non-physical edge records an open path through the past.
// The inputs and output table format are described in site_cover.py.
namespace graph_cover {
using Word = std::uint64_t;
using Mask = std::uint32_t;
constexpr int limit = 24; // 24 wire bits + 276 undirected edge bits

template<int words>
struct Graph {
    std::array<Word, words> bits{};
    bool operator==(const Graph&) const = default;

    Mask read(int pos, int length) const {
        if (!length) return 0;
        int k = pos/64, shift = pos%64;
        Word value = bits[k] >> shift;
        if (shift + length > 64) value |= bits[k+1] << (64-shift);
        return Mask(value) & ((1u << length)-1);
    }
    void write(int pos, int length, Mask value) {
        if (!value) return;
        int k = pos/64, shift = pos%64;
        bits[k] |= Word(value) << shift;
        if (shift + length > 64) bits[k+1] |= Word(value) >> (64-shift);
    }
    std::size_t hash() const {
        Word x = bits[0];
        for (int k = 1; k < words; ++k) x ^= std::rotl(bits[k]*0x9e3779b97f4a7c15ULL, 13*k);
        return Hash{}(x);
    }
};

struct Eliminate {
    int n, m;
    Mask position[limit]{}, physical[limit]{}, adjacent = 0;

    void read() {
        std::cin >> n >> m;
        if (n < 1 || n > limit || m < 1 || m > limit)
            throw std::runtime_error("unsupported graph boundary size");
        int last = -1;
        for (int i = 1; i < n; ++i) {
            int j;
            std::cin >> j;
            if (j <= last || j >= m) throw std::runtime_error("invalid boundary map");
            last = j;
            position[i] = 1u << j;
        }
        std::cin >> adjacent;
        if (adjacent >> m) throw std::runtime_error("invalid current edge");
        for (int i = 0; i < m; ++i) {
            std::cin >> physical[i];
            if ((physical[i] >> m) || (physical[i] & ((1u << (i+1))-1)))
                throw std::runtime_error("invalid future edge");
        }
    }
    Mask remap(Mask x) const {
        Mask result = 0;
        for (x &= ~1u; x; x &= x-1) result |= position[std::countr_zero(x)];
        return result;
    }

    template<int words>
    std::array<Graph<words>, 2> images(const Graph<words>& graph) const {
        const Mask old = graph.read(0, n);
        const Mask wire = remap(old);
        const Mask join = adjacent | remap(graph.read(n, n-1) << 1);
        const Mask marked = (old & 1u) ? wire | join : wire;
        std::array<Graph<words>, 2> out{};
        out[0].write(0, m, wire);
        out[1].write(0, m, marked);
        Mask rows[limit]{};
        int offset = 2*n-1;
        for (int i = 1; i+1 < n; ++i) {
            const Mask targets = graph.read(offset, n-i-1);
            if (targets) rows[std::countr_zero(position[i])] = remap(targets << (i+1));
            offset += n-i-1;
        }
        offset = m;
        for (int i = 0; i+1 < m; ++i) {
            Mask edges = rows[i];
            out[0].write(offset, m-i-1, edges >> (i+1));
            // Open: bypass the processed vertex between any two neighbours.
            // No edge is needed between two neighbours of the wire, since
            // paths between them can already go through the wire.
            if ((join >> i) & 1u) edges |= join & ~physical[i];
            if ((marked >> i) & 1u) edges &= ~marked;
            out[1].write(offset, m-i-1, edges >> (i+1));
            offset += m-i-1;
        }
        return out;
    }
};

// Keep only the destination phase and its exact-key index in memory.
// Previous key and edge prefixes on disk are immutable. The manifest
// commits both append lengths together, so an interrupted append is ignored.
void trim(const fs::path& file, std::uintmax_t size) {
    if (!fs::exists(file)) {
        if (size) throw std::runtime_error("missing graph prefix");
        std::ofstream(file, std::ios::binary).close();
    }
    if (fs::file_size(file) < size) throw std::runtime_error("short graph prefix");
    if (fs::file_size(file) > size) fs::resize_file(file, size);
}

// The 24-site cut has up to 300 bits, most zero. On disk store a bitmap
// of the nonzero bytes followed by their values. In memory the full key
// is always used, including for equality and hashing. Narrower cuts keep
// their fixed-size representation.
template<int words>
struct KeyFile {
    using G = Graph<words>;
    static_assert(sizeof(G) == 8*words);
    static Word append(std::ostream& out, const G* keys, Index n) {
        if constexpr (words < 5) {
            out.write(reinterpret_cast<const char*>(keys), sizeof(G)*n);
            return sizeof(G)*n;
        }
        Word total = 0;
        for (Index j = 0; j < n; ++j) {
            const auto* p = reinterpret_cast<const unsigned char*>(&keys[j]);
            char packet[words+sizeof(G)];
            Word flags = 0;
            int length = words;
            for (unsigned i = 0; i < sizeof(G); ++i) {
                if (!p[i]) continue;
                flags |= Word(1) << i;
                packet[length++] = static_cast<char>(p[i]);
            }
            std::copy_n(reinterpret_cast<const char*>(&flags), words, packet);
            out.write(packet, length);
            total += length;
        }
        return total;
    }
    static Word read(std::istream& in, G* keys, Index n) {
        if constexpr (words < 5) {
            in.read(reinterpret_cast<char*>(keys), sizeof(G)*n);
            return sizeof(G)*n;
        }
        Word total = 0;
        for (Index j = 0; j < n; ++j) {
            Word flags = 0;
            in.read(reinterpret_cast<char*>(&flags), words);
            char data[sizeof(G)];
            const auto count = std::popcount(flags);
            in.read(data, count);
            keys[j] = G{};
            auto* p = reinterpret_cast<char*>(&keys[j]);
            for (int i = 0; i < count; ++i, flags &= flags-1)
                p[std::countr_zero(flags)] = data[i];
            total += words+count;
        }
        return total;
    }
};

template<int words>
struct Dictionary {
    using G = Graph<words>;
    std::vector<Index> slots;
    std::vector<G> keys;
    std::size_t find(const G& key) const {
        const auto mask = slots.size()-1;
        auto i = key.hash() & mask;
        while (slots[i] && keys[slots[i]-1] != key) i = (i+1) & mask;
        return i;
    }
    void rebuild() {
        std::size_t n = 16;
        while (3*(keys.size()+1) > 2*n) n *= 2;
        slots.assign(n, 0);
        for (Index i = 0; i < keys.size(); ++i) {
            auto& id = slots[find(keys[i])];
            if (id) throw std::runtime_error("duplicate graph key");
            id = i+1;
        }
    }
    Index enter(const G& key, int m) {
        if (!key.read(0, m)) return death;
        if (3*(keys.size()+1) > 2*slots.size()) rebuild();
        auto& id = slots[find(key)];
        if (!id) {
            keys.push_back(key);
            id = Index(keys.size());
        }
        return id-1;
    }
};

template<int words>
int build(const std::string& path, const std::vector<Eliminate>& steps, Index cap) {
    using G = Graph<words>;
    using File = KeyFile<words>;
    const int n = int(steps.size());
    const std::string work = path+".build";
    fs::create_directories(work);
    auto file = [&](int i, const std::string& suffix) { return work+"/"+std::to_string(i)+suffix; };
    const auto manifest = work+"/prefix";
    std::vector<Index> seen(n), done(n);
    std::vector<Word> written(n), consumed(n);
    auto commit = [&]() {
        std::ofstream out(manifest+".tmp");
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << words << " " << n << "\n";
        for (int i = 0; i < n; ++i) {
            out << seen[i] << " " << done[i];
            if constexpr (words == 5) out << " " << written[i] << " " << consumed[i];
            out << "\n";
        }
        out.close();
        fs::rename(manifest+".tmp", manifest);
    };
    if (fs::exists(manifest)) {
        std::ifstream in(manifest);
        in.exceptions(std::ios::badbit | std::ios::failbit);
        int w, phases;
        in >> w >> phases;
        if (w != words || phases != n) throw std::runtime_error("wrong graph checkpoint");
        for (int i = 0; i < n; ++i) {
            in >> seen[i] >> done[i];
            if constexpr (words == 5) {
                in >> written[i] >> consumed[i];
                auto valid = [](Word bytes, Word count) {
                    return words*count <= bytes && bytes <= (words+sizeof(G))*count;
                };
                if (!valid(written[i], seen[i]) || !valid(consumed[i], done[i])
                    || consumed[i] > written[i] || (seen[i] == done[i] && consumed[i] != written[i]))
                    throw std::runtime_error("bad graph checkpoint offsets");
            } else {
                written[i] = sizeof(G)*seen[i];
                consumed[i] = sizeof(G)*done[i];
            }
        }
        if (!seen[0]) throw std::runtime_error("missing wired start");
    } else {
        G wired{};
        wired.write(0, steps[0].n, (1u << steps[0].n)-1);
        std::ofstream start(file(0, ".keys"), std::ios::binary);
        start.exceptions(std::ios::badbit | std::ios::failbit);
        written[0] = File::append(start, &wired, 1);
        start.close();
        seen[0] = 1;
        commit();
    }
    std::size_t total = 0;
    for (int i = 0; i < n; ++i) {
        total += seen[i];
        if (done[i] > seen[i] || total > cap) throw std::runtime_error("invalid graph prefix");
        trim(file(i, ".keys"), written[i]);
        trim(file(i, ".edges"), sizeof(Pair)*done[i]);
    }
    const char* stop = std::getenv("RMQ_STOP_FILE");
    const char* progress = std::getenv("RMQ_PROGRESS_FILE");
    while (seen != done) {
        for (int i = 0; i < n; ++i) {
            if (seen[i] == done[i]) continue;
            const int j = (i+1)%n;
            Dictionary<words> target;
            target.keys.reserve(seen[j] + std::min<std::size_t>(cap-total, 2ULL*(seen[i]-done[i])));
            if (seen[j]) {
                target.keys.resize(seen[j]);
                std::ifstream in(file(j, ".keys"), std::ios::binary);
                in.exceptions(std::ios::badbit | std::ios::failbit);
                if (File::read(in, target.keys.data(), seen[j]) != written[j])
                    throw std::runtime_error("inconsistent key prefix length");
                target.rebuild();
            }
            std::ifstream src(file(i, ".keys"), std::ios::binary);
            std::ofstream dst(file(j, ".keys"), std::ios::binary | std::ios::app);
            std::ofstream edges(file(i, ".edges"), std::ios::binary | std::ios::app);
            src.exceptions(std::ios::badbit | std::ios::failbit);
            dst.exceptions(std::ios::badbit | std::ios::failbit);
            edges.exceptions(std::ios::badbit | std::ios::failbit);
            src.seekg(consumed[i]);
            Index stored = seen[j];
            while (done[i] < seen[i]) {
                G input;
                consumed[i] += File::read(src, &input, 1);
                auto images = steps[i].images(input);
                Pair ids{target.enter(images[0], steps[i].m), target.enter(images[1], steps[i].m)};
                if (target.keys.size()-stored > cap-total) {
                    std::cerr << "graph state cap reached; resume with higher cap\n";
                    return 1;
                }
                edges.write(reinterpret_cast<const char*>(&ids), sizeof(ids));
                ++done[i];
                if (done[i] == seen[i] || done[i] % 2000000 == 0) {
                    seen[j] = Index(target.keys.size());
                    if (consumed[i] > written[i] || (done[i] == seen[i] && consumed[i] != written[i]))
                        throw std::runtime_error("inconsistent graph cursor");
                    if (seen[j] > stored)
                        written[j] += File::append(dst, target.keys.data()+stored, seen[j]-stored);
                    total += seen[j]-stored;
                    stored = seen[j];
                    dst.flush();
                    edges.flush();
                    commit();
                    if (stop && fs::exists(stop)) return 2;
                    if (progress) std::ofstream(progress) << total << "/" << cap << " graph states";
                }
            }
        }
        std::cerr << "cover graph: " << total << " reachable states\n";
    }
    std::ofstream table(path+".tmp", std::ios::binary);
    table.exceptions(std::ios::badbit | std::ios::failbit);
    for (int i = 0; i < n; ++i) {
        std::ifstream edges(file(i, ".edges"), std::ios::binary);
        if (!seen[i] || fs::file_size(file(i, ".edges")) != sizeof(Pair)*seen[i])
            throw std::runtime_error("wrong graph output size");
        table.write(reinterpret_cast<const char*>(&seen[i]), sizeof(Index));
        table << edges.rdbuf();
    }
    table.close();
    fs::rename(path+".tmp", path);
    return 0;
}

int compile(const std::string& path) {
    std::cin.exceptions(std::ios::failbit | std::ios::badbit);
    int n;
    Index cap;
    std::cin >> n >> cap;
    if (n < 2 || n > 1000 || !cap || cap >= INT32_MAX) return 3;
    std::vector<Eliminate> steps(n);
    int width = 0;
    for (auto& step : steps) {
        step.read();
        width = std::max(width, step.n);
    }
    for (int i = 0; i < n; ++i)
        if (steps[i].m != steps[(i+1)%n].n) return 3;
    if (width <= 15) return build<2>(path, steps, cap);
    if (width <= 19) return build<3>(path, steps, cap);
    if (width <= 22) return build<4>(path, steps, cap);
    return build<5>(path, steps, cap);
}
} // namespace graph_cover
