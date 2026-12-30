// Optional layout for the no-pruning upper sweep in site_frontier.cpp.
// Store the partition only once, with a separate mass for every possible
// location of the tags. Before the root: 0 = no terminal, i = terminal i.
// After the root: (0,i) = root i alone, (i,j) = two distinct marked blocks.
// For two tags only their merger matters, so either order uses the same slot.
namespace pair_masses {
using Index = std::uint32_t;

int slot(int i, int j) {
    if (i > j) std::swap(i, j);
    return j*(j-1)/2 + i;
}

struct Block {
    State key;
    std::size_t offset; // dense offset before the root; list head afterwards
    int groups;
    unsigned optional; // singleton labels representing possible tag positions
};

// After the root most tag placements have exactly zero mass. Use a list
// per partition, with 1-based indices into a paged arena. Blocks are still
// inserted in their original order, even when all of their slots are zero.
// The cap and reported peak count logical slots, as in the dense layout.
struct Pairs {
    struct Entry { double value; Index pos, next; };
    static constexpr unsigned shift = 16, page = 1u << shift;
    std::vector<std::unique_ptr<Entry[]>> pages;
    Index size = 0;

    Entry& at(Index id) const {
        return pages[(id-1) >> shift][(id-1) & (page-1)];
    }
    void accumulate(Block& b, Index pos, double value) {
        if (!value) return;
        for (Index id = Index(b.offset); id; ) {
            Entry& entry = at(id);
            if (entry.pos == pos) {
                add<true>(entry.value, value);
                return;
            }
            id = entry.next;
        }
        if (size == UINT32_MAX) throw std::overflow_error("sparse pair table");
        if (size == page*pages.size()) pages.emplace_back(new Entry[page]);
        at(++size) = {value, pos, Index(b.offset)};
        b.offset = size;
    }
    void unpack(const Block& b, double* dst) const {
        std::fill_n(dst, slot(0, b.groups+1), 0.);
        for (Index id = Index(b.offset); id; ) {
            const Entry& e = at(id);
            dst[e.pos] = e.value;
            id = e.next;
        }
    }
};

struct Table {
    std::vector<Index> index;
    std::vector<Block> blocks;
    std::vector<double> masses;
    Pairs pairs;
    std::size_t slots = 0;

    void clear(bool rooted) {
        std::fill(index.begin(), index.end(), 0);
        blocks.clear();
        if (rooted && masses.capacity()) std::vector<double>().swap(masses);
        else masses.clear();
        pairs.size = 0;
        slots = 0;
    }

    std::size_t find(State key) const {
        const auto mask = index.size()-1;
        auto pos = StateHash{}(key) & mask;
        while (index[pos] && blocks[index[pos]-1].key != key)
            pos = (pos+1) & mask;
        return pos;
    }

    Block* enter(State key, int k, bool rooted, unsigned optional = 0) {
        if (rooted && !k) return nullptr;
        if (3*(blocks.size()+1) > 2*index.size()) {
            index.assign(std::max<std::size_t>(16, 2*index.size()), 0);
            for (std::size_t i = 0; i < blocks.size(); ++i)
                index[find(blocks[i].key)] = Index(i+1);
        }
        auto& id = index[find(key)];
        if (!id) {
            if (blocks.size() >= UINT32_MAX) throw std::overflow_error("pair table");
            blocks.push_back({key, rooted ? 0 : masses.size(), k, optional});
            id = Index(blocks.size());
            slots += rooted ? slot(0, k+1) : k+1;
            if (!rooted) masses.resize(slots);
        }
        return &blocks[id-1];
    }
};

// Include the layout in the checkpoint key on the Python side as well.
constexpr Word magic = 0x5041495253575031ULL;
constexpr Word clique_magic = 0x5041495253575032ULL;
constexpr Word sparse_flag = 1ULL << 63;
constexpr int positions = max_labels*(max_labels+1)/2;
void save_table(const std::string& path, Snapshot s, const Table& table, Word format, bool rooted) {
    if (path.empty()) return;
    std::ofstream f(path+".tmp", std::ios::binary);
    f.exceptions(std::ios::failbit | std::ios::badbit);
    s.count = table.blocks.size();
    if (rooted) format |= sparse_flag;
    f.write(reinterpret_cast<const char*>(&format), sizeof(format));
    f.write(reinterpret_cast<const char*>(&s), sizeof(s));
    for (const auto& b : table.blocks) {
        f.write(reinterpret_cast<const char*>(&b.key), sizeof(b.key));
        f.write(reinterpret_cast<const char*>(&b.groups), sizeof(b.groups));
    }
    if (rooted) {
        // Write a count followed by exact (slot, binary64) pairs per block.
        // Keep the old dense prefix readable for restarts across this change.
        for (const auto& b : table.blocks) {
            std::uint16_t count = 0;
            char buffer[2+10*positions];
            for (Index id = Index(b.offset); id; ) {
                const auto& e = table.pairs.at(id);
                std::uint16_t pos = std::uint16_t(e.pos);
                std::memcpy(buffer+2+10*count, &pos, 2);
                std::memcpy(buffer+4+10*count, &e.value, 8);
                ++count;
                id = e.next;
            }
            std::memcpy(buffer, &count, 2);
            f.write(buffer, 2+10*count);
        }
    } else {
        f.write(reinterpret_cast<const char*>(table.masses.data()), table.masses.size()*sizeof(double));
    }
    f.close();
    std::filesystem::rename(path+".tmp", path);
}

// A selector at the new vertex has the same weight for every placement
// of the existing marks in a fixed partition.
void branch(const Block& b, const double* src, const Vertex& v, int added,
            bool rooted, bool occupied, double probability, Table& next, double& answer) {
    unsigned joined = 0;
    double weight = 0;
    if (occupied) {
        for (int pos : v.incoming) joined |= 1u << label(b.key, pos);
        joined &= ~(1u << closed_label);
        weight = v.weight;
        for (auto [pos, extra] : v.if_closed) {
            if (b.optional & (1u << label(b.key, pos)))
                throw std::logic_error("forgot a queried site");
            if (label(b.key, pos) == closed_label) add<true>(weight, extra);
        }
    }
    // Optional singletons carry only marks. A new site incident to one
    // receives its mark. Its other future neighbours are adjacent to the
    // new site, so the old singleton need not act as a connector.
    const unsigned merged = joined & ~b.optional;
    const int site = !occupied ? closed_label : merged ? std::countr_zero(merged) : 30;
    int image[32]{}, k = 0;
    unsigned optional = 0;
    State key = 0;
    int position = 0;
    for (int pos : v.keep) {
        int g = pos == added ? site : label(b.key, pos);
        if ((merged >> g) & 1u) g = site;
        const bool eligible = (v.cliques >> position) & 1u;
        if (g != closed_label) {
            if (!image[g]) {
                image[g] = ++k;
                if (eligible) optional |= 1u << k;
            } else optional &= ~(1u << image[g]);
            g = image[g];
        } else if (eligible) {
            // Closed and unmarked singleton histories have identical
            // continuations. Reserve a slot for marked histories as well.
            g = ++k;
            optional |= 1u << g;
        }
        key |= put(g, position++);
    }
    int target = image[site]; // zero means the new block does not survive
    for (unsigned mask = joined; mask; mask &= mask-1)
        image[std::countr_zero(mask)] = target;
    Block* dest = next.enter(key, k, rooted || v.root, optional);
    auto emit = [&](int index, double mass) {
        next.pairs.accumulate(*dest, Index(index), mass);
    };
    if (!rooted) {
        double* dst = v.root ? nullptr : next.masses.data()+dest->offset;
        double mass = product<true>(src[0], probability);
        if (v.root) {
            if (target) emit(slot(0, target), mass);
            if (weight) add<true>(answer, product<true>(mass, weight));
        } else {
            add<true>(dst[0], mass);
            if (weight && target) add<true>(dst[target], product<true>(mass, weight));
        }
        for (int i = 1; i <= b.groups; ++i) {
            if (!src[i]) continue;
            const double part = product<true>(src[i], probability);
            if (!v.root) {
                if (image[i]) add<true>(dst[image[i]], part);
            } else if ((joined >> i) & 1u) add<true>(answer, part);
            else if (image[i] && target) emit(slot(image[i], target), part);
        }
        return;
    }

    for (int j = 1; j <= b.groups; ++j) {
        const int start = slot(0, j);
        const bool hit = (joined >> j) & 1u;
        if (src[start]) {
            const double part = product<true>(src[start], probability);
            if (image[j]) emit(slot(0, image[j]), part);
            if (weight) {
                if (hit) add<true>(answer, product<true>(part, weight));
                else if (target && image[j])
                    emit(slot(target, image[j]), product<true>(part, weight));
            }
        }
        for (int i = 1; i < j; ++i) {
            const double both = src[start+i];
            if (!both) continue;
            // Check for a merger before forgetting dead components.
            if (hit && ((joined >> i) & 1u)) add<true>(answer, product<true>(both, probability));
            else if (image[i] && image[j])
                emit(slot(image[i], image[j]), product<true>(both, probability));
        }
    }
}
} // namespace pair_masses

int pair_sweep(const std::vector<Vertex>& vertices, double open, double closed,
               std::size_t cap, bool cliques) {
    using namespace pair_masses;
    using Clock = std::chrono::steady_clock;
    auto saved = Clock::now();
    const char* checkpoint = std::getenv("SITE_SWEEP_CHECKPOINT");
    const char* progress = std::getenv("RMQ_PROGRESS_FILE");
    const char* stop = std::getenv("RMQ_STOP_FILE");
    const std::string path = checkpoint ? checkpoint : "";
    const Word format = cliques ? clique_magic : magic;
    Snapshot run;
    Table current, next;
    bool rooted = false;
    int length = 0;
    if (!path.empty() && std::filesystem::exists(path)) {
        std::ifstream f(path, std::ios::binary);
        f.exceptions(std::ios::failbit | std::ios::badbit);
        Word header;
        f.read(reinterpret_cast<char*>(&header), sizeof(header));
        f.read(reinterpret_cast<char*>(&run), sizeof(run));
        if ((header & ~sparse_flag) != format || run.step > vertices.size() || run.count > run.peak
                || run.peak > cap || !std::isfinite(run.answer) || run.answer < 0) return 3;
        for (std::size_t i = 0; i < run.step; ++i) {
            rooted |= vertices[i].root;
            length = int(vertices[i].keep.size());
        }
        for (std::size_t i = 0; i < run.count; ++i) {
            State key;
            int k;
            f.read(reinterpret_cast<char*>(&key), sizeof(key));
            f.read(reinterpret_cast<char*>(&k), sizeof(k));
            if (k < 0 || k > length || (key >> (5*length))) return 3;
            int seen = 0;
            unsigned mask = run.step ? vertices[run.step-1].cliques : 0;
            unsigned optional = 0;
            for (int pos = 0; pos < length; ++pos) {
                int g = label(key, pos);
                if (g == closed_label && ((mask >> pos) & 1u)) return 3;
                if (g == closed_label) continue;
                if (g == 0 || g > seen+1) return 3;
                if (g > seen && ((mask >> pos) & 1u)) optional |= 1u << g;
                else optional &= ~(1u << g);
                seen = std::max(seen, g);
            }
            if (seen != k || !current.enter(key, k, rooted, optional)
                    || current.slots > run.peak) return 3;
        }
        if (current.blocks.size() != run.count) return 3;
        if (!rooted) {
            if (header & sparse_flag) return 3;
            f.read(reinterpret_cast<char*>(current.masses.data()), current.masses.size()*sizeof(double));
            for (double mass : current.masses)
                if (!std::isfinite(mass) || mass < 0) return 3;
        } else {
            for (auto& b : current.blocks) {
                const int n = slot(0, b.groups+1);
                double values[positions];
                if (header & sparse_flag) {
                    std::uint16_t count;
                    f.read(reinterpret_cast<char*>(&count), 2);
                    if (count > n) return 3;
                    char buffer[10*positions];
                    f.read(buffer, 10*count);
                    std::fill_n(values, n, 0.);
                    for (int i = 0; i < count; ++i) {
                        std::uint16_t pos;
                        std::memcpy(&pos, buffer+10*i, 2);
                        if (pos >= n || values[pos]) return 3;
                        std::memcpy(&values[pos], buffer+10*i+2, 8);
                        if (!values[pos]) return 3;
                    }
                } else {
                    f.read(reinterpret_cast<char*>(values), n*sizeof(double));
                }
                for (int j = 0; j < n; ++j) {
                    if (!std::isfinite(values[j]) || values[j] < 0) return 3;
                    current.pairs.accumulate(b, j, values[j]);
                }
            }
        }
        if (f.peek() != std::char_traits<char>::eof()) return 3;
    } else {
        current.enter(0, 0, false);
        current.masses[0] = 1;
    }
    double unpacked[positions];
    for (std::size_t i = run.step; i < vertices.size(); ++i) {
        const auto& v = vertices[i];
        if (length >= max_labels || (v.root && rooted)) return 3;
        if (stop && std::filesystem::exists(stop)) {
            save_table(path, run, current, format, rooted);
            return 2;
        }
        next.clear(rooted || v.root);
        const double prior_answer = run.answer;
        for (const auto& b : current.blocks) {
            if (rooted) current.pairs.unpack(b, unpacked);
            const double* src = rooted ? unpacked : current.masses.data() + b.offset;
            if (!v.root) branch(b, src, v, length, rooted, false, closed, next, run.answer);
            branch(b, src, v, length, rooted, true, open, next, run.answer);
            if (next.slots > cap) {
                // The unfinished step may already have paid some mergers.
                // Resume at its start, with the corresponding old subtotal.
                run.answer = prior_answer;
                save_table(path, run, current, format, rooted);
                std::cerr << "StateLimit: step " << i+1 << "/" << vertices.size()
                          << " exceeds " << cap << " slots; previous peak " << run.peak << '\n';
                return 1;
            }
        }
        rooted |= v.root;
        length = int(v.keep.size());
        std::swap(current, next);
        run.step = i+1;
        run.peak = std::max(run.peak, current.slots);
        if (progress) std::ofstream(progress) << run.step << "/" << vertices.size()
                                             << " site sweep, slots " << current.slots;
        if (Clock::now()-saved >= std::chrono::seconds(90)) {
            save_table(path, run, current, format, rooted);
            std::cerr << run.step << "/" << vertices.size() << " slots " << current.slots
                      << " stored " << current.pairs.size + current.masses.size()
                      << " peak " << run.peak << '\n';
            saved = Clock::now();
        }
    }
    if (!rooted || !std::isfinite(run.answer)) return 3;
    std::cout << std::bit_cast<Word>(run.answer) << ' ' << run.peak << '\n';
    return 0;
}
