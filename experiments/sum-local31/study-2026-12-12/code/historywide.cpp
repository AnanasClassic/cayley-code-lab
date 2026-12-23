#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <time.h>

double timestamp() {
    timespec t{};
    clock_gettime(CLOCK_MONOTONIC, &t);
    return double(t.tv_sec) + double(t.tv_nsec) * 1e-9;
}

template<int Words>
struct Bits {
    std::array<uint64_t, Words> blocks{};

    bool test(int i) const {
        return blocks[i / 64] >> (i % 64) & 1;
    }

    void set(int i) {
        blocks[i / 64] |= uint64_t(1) << (i % 64);
    }

    Bits& operator^=(const Bits& other) {
        for (int i = 0; i < Words; ++i) blocks[i] ^= other.blocks[i];
        return *this;
    }

    Bits operator^(const Bits& other) const {
        Bits result = *this;
        return result ^= other;
    }

    int weight() const {
        int result = 0;
        for (uint64_t block : blocks) result += __builtin_popcountll(block);
        return result;
    }

    bool odd_overlap(const Bits& other) const {
        uint64_t parity = 0;
        for (int i = 0; i < Words; ++i) parity ^= blocks[i] & other.blocks[i];
        return __builtin_popcountll(parity) % 2;
    }
};

enum class Mode { pair1, pair4, pair12, delta, triple0, triple1, stern, sparse, hybrid, hybrid2, dumer, dumer4, dumer16, dumer64, stern4, stern_near3, stern_near7, stern_near7_probes, stern11, stern12, stern_near7_w14, stern_near7_w15, packed12, packed14, shift5_4, shift5_8, adaptive5, adaptive5_block, exact };

Mode parse_mode(const std::string& value) {
    if (value == "native-pair1") return Mode::pair1;
    if (value == "native-pair4") return Mode::pair4;
    if (value == "native-pair12") return Mode::pair12;
    if (value == "delta") return Mode::delta;
    if (value == "triple0") return Mode::triple0;
    if (value == "triple1") return Mode::triple1;
    if (value == "stern") return Mode::stern;
    if (value == "sparse") return Mode::sparse;
    if (value == "hybrid") return Mode::hybrid;
    if (value == "hybrid2") return Mode::hybrid2;
    if (value == "dumer") return Mode::dumer;
    if (value == "dumer4") return Mode::dumer4;
    if (value == "dumer16") return Mode::dumer16;
    if (value == "dumer64") return Mode::dumer64;
    if (value == "stern4") return Mode::stern4;
    if (value == "stern-near3") return Mode::stern_near3;
    if (value == "stern-near7") return Mode::stern_near7;
    if (value == "stern-near7-probes") return Mode::stern_near7_probes;
    if (value == "stern11") return Mode::stern11;
    if (value == "stern12") return Mode::stern12;
    if (value == "stern-near7-w14") return Mode::stern_near7_w14;
    if (value == "stern-near7-w15") return Mode::stern_near7_w15;
    if (value == "packed12") return Mode::packed12;
    if (value == "packed14") return Mode::packed14;
    if (value == "shift5-4") return Mode::shift5_4;
    if (value == "shift5-8") return Mode::shift5_8;
    if (value == "adaptive5") return Mode::adaptive5;
    if (value == "adaptive5-block") return Mode::adaptive5_block;
    if (value == "exact") return Mode::exact;
    throw std::runtime_error("unknown method: " + value);
}

// Bit i represents an occupied key with the same high bits and suffix i.
template<int Bits>
constexpr std::array<uint64_t, 64> radius_masks() {
    std::array<uint64_t, 64> masks{};
    for (int i = 0; i < 64; ++i) {
        masks[i] = uint64_t(1) << i;
        for (int j = 0; j < Bits; ++j) masks[i] |= uint64_t(1) << (i ^ (1 << j));
    }
    return masks;
}

template<int Suffix, class Visitor>
void nearby_buckets(const std::vector<uint64_t>& occupied, int key, Visitor&& visit) {
    static_assert(Suffix == 3 || Suffix == 7);
    constexpr auto masks = radius_masks<std::min(Suffix, 6)>();
    const int block = key >> 6;
    const int suffix = key & 63;
    uint64_t candidates = occupied[block] & masks[suffix];
    while (candidates) {
        const int position = __builtin_ctzll(candidates);
        visit((block << 6) | position);
        candidates &= candidates - 1;
    }
    if constexpr (Suffix == 7) {
        // The extra flip crosses to the other word in the same 128-bit block.
        const int sibling = block ^ 1;
        if (sibling < int(occupied.size()) && (occupied[sibling] >> suffix & 1))
            visit(key ^ 64);
    }
}

// Bit i of the result is bit (i XOR shift) of the input.
uint64_t xor_permute(uint64_t word, unsigned shift) {
    constexpr std::array<uint64_t,6> masks{
        0x5555555555555555ULL, 0x3333333333333333ULL, 0x0f0f0f0f0f0f0f0fULL,
        0x00ff00ff00ff00ffULL, 0x0000ffff0000ffffULL, 0x00000000ffffffffULL
    };
    while (shift) {
        const unsigned bit = __builtin_ctz(shift);
        const unsigned distance = 1u << bit;
        const uint64_t mask = masks[bit];
        word = ((word & mask) << distance) | ((word >> distance) & mask);
        shift &= shift - 1;
    }
    return word;
}

template<class Visit>
void matching_keys(const std::vector<uint64_t>& left, const std::vector<uint64_t>& right,
                   unsigned shift, Visit&& visit) {
    const unsigned high = shift >> 6;
    const unsigned low = shift & 63;
    for (unsigned block = 0; block < left.size(); ++block) {
        if (!left[block]) continue;
        const uint64_t right_word = right[block ^ high];
        if (!right_word) continue;
        uint64_t common = left[block] & xor_permute(right_word, low);
        while (common) {
            const unsigned key = (block << 6) | __builtin_ctzll(common);
            visit(key, key ^ shift);
            common &= common - 1;
        }
    }
}

template<int Words>
class Search {
    using Word = Bits<Words>;
    struct Pair { int first, second, next; };
    int n, best;
    bool quiet, sparse_matrix;
    Mode mode;
    double start, budget;
    std::mt19937_64 rng, windows;
    std::vector<Word> matrix, basis;
    std::vector<int> free_cols, pivots, columns, degrees, priority, changed, unchanged;
    std::vector<int> heads, order, projection_cols, keys;
    std::vector<Pair> pairs;
    std::vector<uint64_t> occupied;
    std::vector<int> right_heads;
    std::vector<Pair> right_pairs;
    std::vector<uint64_t> left_occupied, right_occupied;
    int64_t bases = 0, swaps = 0, evaluations = 0, pair_evals = 0, collisions = 0;
    int64_t old_pairs_skipped = 0, changed_rows = 0, window_steps = 0;
    int64_t pair_records = 0, triple_records = 0, quad_records = 0;
    int order_found = 0;

    bool expired() const { return timestamp() - start >= budget; }

    void score(const Word& word, int order = 0) {
        ++evaluations;
        int weight = word.weight();
        if (weight == 0 || weight >= best) return;
        for (const Word& row : matrix)
            if (word.odd_overlap(row)) throw std::logic_error("nonzero syndrome");
        double t = timestamp() - start;
        if (t >= budget) return;
        best = weight;
        order_found = order;
        if (order == 2) ++pair_records;
        if (order == 3) ++triple_records;
        if (order == 4) ++quad_records;
        if (quiet) return;
        std::cout << "W " << t << ' ' << best;
        for (int i = 0; i < n; ++i)
            if (word.test(i)) std::cout << ' ' << i + 1;
        std::cout << '\n' << "U " << t << ' ' << best << ' ' << order << ' '
                  << bases << ' ' << pair_evals << ' ' << window_steps << std::endl;
    }

    void restart(bool biased) {
        std::iota(columns.begin(), columns.end(), 0);
        std::shuffle(columns.begin(), columns.end(), rng);
        if (biased) {
            for (int i : columns) priority[i] = degrees[i] + int(rng() % 5);
            std::stable_sort(columns.begin(), columns.end(), [&](int a, int b) {
                return priority[a] < priority[b];
            });
        }
        auto rows = matrix;
        free_cols.clear();
        pivots.clear();
        for (int col : columns) {
            int rank = int(pivots.size());
            int pivot = rank;
            while (pivot < int(rows.size()) && !rows[pivot].test(col)) ++pivot;
            if (pivot == int(rows.size())) {
                free_cols.push_back(col);
                continue;
            }
            std::swap(rows[rank], rows[pivot]);
            for (int i = 0; i < int(rows.size()); ++i)
                if (i != rank && rows[i].test(col)) rows[i] ^= rows[rank];
            pivots.push_back(col);
        }
        basis.clear();
        for (int col : free_cols) {
            Word word;
            word.set(col);
            for (int i = 0; i < int(pivots.size()); ++i)
                if (rows[i].test(col)) word.set(pivots[i]);
            basis.push_back(word);
        }
        if (basis.empty()) throw std::runtime_error("code has dimension zero");
    }

    void score_pair(int i, int j) {
        ++pair_evals;
        score(basis[i] ^ basis[j], 2);
    }

    void all_pairs() {
        for (const Word& word : basis) score(word, 1);
        for (int i = 1; i < int(basis.size()); ++i)
            for (int j = 0; j < i; ++j) score_pair(i, j);
    }

    // Same pivot random stream for the pair1 and delta controls.
    void exchange(bool delta) {
        if (pivots.empty()) return;
        int f = int(rng() % basis.size());
        int j = int(rng() % pivots.size());
        int p = -1;
        for (int round = 0; round < 8; ++round) {
            if (basis[f].test(pivots[j])) {
                p = pivots[j];
                break;
            }
            f = int(rng() % basis.size());
            j = int(rng() % pivots.size());
        }
        if (p < 0) {
            for (size_t t = 0; t < pivots.size(); ++t) {
                j = (j + 1) % int(pivots.size());
                if (basis[f].test(pivots[j])) {
                    p = pivots[j];
                    break;
                }
            }
        }
        if (p < 0) return;
        ++swaps;
        changed.clear();
        unchanged.clear();
        for (int i = 0; i < int(basis.size()); ++i) {
            if (i == f) continue;
            if (basis[i].test(p)) {
                basis[i] ^= basis[f];
                if (delta) changed.push_back(i);
            } else if (delta) {
                unchanged.push_back(i);
            }
        }
        std::swap(free_cols[f], pivots[j]);
        if (!delta) return;
        changed_rows += changed.size();
        old_pairs_skipped += int64_t(basis.size()) * (basis.size() - 1) / 2 -
            int64_t(changed.size()) * unchanged.size();
        for (int i : changed) score(basis[i], 1);
        for (int i : changed)
            for (int j : unchanged) score_pair(i, j);
    }

    int project(const Word& word) const {
        int key = 0;
        for (int i = 0; i < int(projection_cols.size()); ++i)
            key |= int(word.test(projection_cols[i])) << i;
        return key;
    }

    void prepare_window(int width) {
        projection_cols = pivots;
        std::shuffle(projection_cols.begin(), projection_cols.end(), windows);
        projection_cols.resize(std::min<int>(width, projection_cols.size()));
        heads.assign(1 << projection_cols.size(), -1);
        pairs.clear();
        keys.clear();
        for (const Word& word : basis) keys.push_back(project(word));
        ++window_steps;
    }

    void add_pair(int i, int j) {
        int key = keys[i] ^ keys[j];
        int previous = heads[key];
        heads[key] = int(pairs.size());
        pairs.push_back({i, j, previous});
    }

    // Canonical decomposition a < b < c: the table grows as a decreases.
    void triples(int width, bool allow_one) {
        prepare_window(width);
        for (int a = int(basis.size()) - 3; a >= 0; --a) {
            for (int c = a + 2; c < int(basis.size()); ++c) add_pair(a + 1, c);
            int options = allow_one ? int(projection_cols.size()) + 1 : 1;
            for (int error = 0; error < options; ++error) {
                int key = keys[a] ^ (error == 0 ? 0 : 1 << (error - 1));
                for (int index = heads[key]; index != -1; index = pairs[index].next) {
                    const Pair& pair = pairs[index];
                    ++collisions;
                    score(basis[a] ^ basis[pair.first] ^ basis[pair.second], 3);
                }
            }
            if ((a & 15) == 0 && expired()) return;
        }
    }

    template<int Tolerance = 0, bool IndividualProbes = false, int FixedWidth = 0>
    void stern(bool augment = false) {
        const int k = int(basis.size());
        const int fixed_width = FixedWidth ? FixedWidth : Tolerance == 3 ? 12 : Tolerance == 7 ? 13 : 10;
        const int width = augment ? std::clamp(int(std::log2(double(k)*k / 8)), 7, 13) : fixed_width;
        prepare_window(width);
        // Promoted pivot coordinates contribute to the residual checks. The
        // witness is the XOR of the original full basis words only.
        if (augment)
            for (int j = 0; j < int(projection_cols.size()); ++j) keys.push_back(1 << j);
        order.resize(keys.size());
        std::iota(order.begin(), order.end(), 0);
        std::shuffle(order.begin(), order.end(), windows);
        int middle = int(order.size()) / 2;
        if constexpr (Tolerance > 0 && !IndividualProbes)
            occupied.assign((heads.size() + 63) / 64, 0);
        for (int i = 0; i < middle; ++i) {
            for (int j = 0; j < i; ++j) {
                add_pair(order[i], order[j]);
                if constexpr (Tolerance > 0 && !IndividualProbes) {
                    const int key = keys[order[i]] ^ keys[order[j]];
                    occupied[key >> 6] |= uint64_t(1) << (key & 63);
                }
            }
        }
        for (int i = middle; i < int(order.size()); ++i) {
            for (int j = middle; j < i; ++j) {
                int key = keys[order[i]] ^ keys[order[j]];
                int a = order[i], b = order[j];
                Word word;
                if (a < k) word ^= basis[a];
                if (b < k) word ^= basis[b];
                auto join = [&](int bucket) {
                    for (int index = heads[bucket]; index != -1; index = pairs[index].next) {
                        const Pair& pair = pairs[index];
                        ++collisions;
                        int p = (a < k) + (b < k) + (pair.first < k) + (pair.second < k);
                        if (p <= 2) continue;
                        Word result = word;
                        if (pair.first < k) result ^= basis[pair.first];
                        if (pair.second < k) result ^= basis[pair.second];
                        score(result, p);
                    }
                };
                if constexpr (Tolerance == 0) {
                    join(key);
                } else if constexpr (IndividualProbes) {
                    join(key);
                    for (int bit = 0; bit < std::min<int>(Tolerance, projection_cols.size()); ++bit)
                        join(key ^ (1 << bit));
                } else {
                    nearby_buckets<Tolerance>(occupied, key, join);
                }
            }
            if ((i & 15) == 0 && expired()) return;
        }
    }

    void packed_search(int width, int shifts) {
        prepare_window(width);
        order.resize(basis.size());
        std::iota(order.begin(), order.end(), 0);
        std::shuffle(order.begin(), order.end(), windows);

        right_heads.assign(heads.size(), -1);
        right_pairs.clear();
        const int blocks_count = (heads.size() + 63) / 64;
        left_occupied.assign(blocks_count, 0);
        right_occupied.assign(blocks_count, 0);
        const int middle = int(order.size()) / 2;
        for (int i = 0; i < middle; ++i) {
            for (int j = 0; j < i; ++j) {
                add_pair(order[i], order[j]);
                const unsigned key = keys[order[i]] ^ keys[order[j]];
                left_occupied[key >> 6] |= uint64_t(1) << (key & 63);
            }
        }
        for (int i = middle; i < int(order.size()); ++i) {
            for (int j = middle; j < i; ++j) {
                const int a = order[i], b = order[j];
                const unsigned key = keys[a] ^ keys[b];
                const int previous = right_heads[key];
                right_heads[key] = int(right_pairs.size());
                right_pairs.push_back({a, b, previous});
                right_occupied[key >> 6] |= uint64_t(1) << (key & 63);
            }
        }

        auto pass = [&](int fifth) {
            const unsigned shift = fifth < 0 ? 0 : keys[fifth];
            const int arity = fifth < 0 ? 4 : 5;
            if (expired()) return;
            matching_keys(left_occupied, right_occupied, shift, [&](unsigned lk, unsigned rk) {
                for (int j = right_heads[rk]; j >= 0; j = right_pairs[j].next) {
                    const Pair& b = right_pairs[j];
                    if (b.first == fifth || b.second == fifth) continue;
                    Word partial = basis[b.first] ^ basis[b.second];
                    if (fifth >= 0) partial ^= basis[fifth];
                    for (int i = heads[lk]; i >= 0; i = pairs[i].next) {
                        const Pair& a = pairs[i];
                        if (a.first == fifth || a.second == fifth) continue;
                        ++collisions;
                        score(partial ^ basis[a.first] ^ basis[a.second], arity);
                    }
                }
            });
        };
        pass(-1);
        // Sample an equal number from both halves, using the existing random
        // split. Each pass searches actual five-element supports.
        const int half = std::min(shifts / 2, middle);
        for (int i = 0; i < half; ++i) {
            pass(order[i]);
            pass(order[middle+i]);
        }
    }

    static double choose(int count, int take) {
        if (take < 0 || take > count) return 0.;
        take = std::min(take, count - take);
        double value = 1.;
        for (int j = 1; j <= take; ++j) value *= double(count - take + j) / j;
        return value;
    }

    struct SearchModes {
        static constexpr std::array<int,3> widths{12,14,14};
        static constexpr std::array<int,3> shifts{0,4,8};
        std::array<std::vector<double>,3> estimates;
        std::array<double,3> relative_cost{}, elapsed{};
        std::array<int64_t,3> samples{}, timed_samples{};
        int active = 0;
        int preferred = 0;
        int previous_best = -1;

        void prepare(int n, int k, int r) {
            const int a = k / 2, b = k - a;
            for (int arm = 0; arm < 3; ++arm) {
                const int width = std::min(widths[arm], r);
                const int half = std::min(shifts[arm] / 2, a);
                const double hit_left = 1. - choose(a-3,half) / choose(a,half);
                const double hit_right = 1. - choose(b-3,half) / choose(b,half);
                const double four = choose(a,2) * choose(b,2);
                const double five = half ? choose(a,3)*choose(b,2)*hit_left +
                    choose(a,2)*choose(b,3)*hit_right : 0.;
                estimates[arm].resize(n+1);
                for (int weight = 1; weight <= n; ++weight)
                    estimates[arm][weight] = four*choose(r-width,weight-4) +
                        five*choose(r-width,weight-5);
            }
        }

        int best_arm(int current, int n) const {
            const int target = std::min(n,current-1);
            int result = 0;
            for (int mode = 1; mode < 3; ++mode)
                if (estimates[mode][target]/relative_cost[mode] >
                    estimates[result][target]/relative_cost[result])
                    result = mode;
            return result;
        }

        int select(int64_t basis_id, int current, int n, bool blocked) {
            if (blocked) {
                if ((basis_id-1)%32 != 0) return active;
                const int64_t block_id = (basis_id-1)/32;
                if (block_id < 3) active = int(block_id);
                else if (block_id%64 == 0) active = int((block_id/64)%3);
                else active = best_arm(current,n);
                return active;
            }
            if (basis_id <= 30) return int((basis_id-1)%3);
            if (current != previous_best || basis_id%128==0) {
                previous_best = current;
                preferred = best_arm(current,n);
            }
            if (basis_id%64==0) return int((basis_id/64)%3);
            return preferred;
        }

        void observe(int arm, double seconds, bool sample_for_price) {
            ++samples[arm];
            elapsed[arm] += seconds;
            if (!sample_for_price) return;
            const double cost = std::max(1e-8, seconds);
            if (++timed_samples[arm]==1) relative_cost[arm] = cost;
            else relative_cost[arm] += 0.02*(cost-relative_cost[arm]);
        }

        void report() const {
            std::cout << "A";
            for (int i = 0; i < 3; ++i) std::cout << ' ' << samples[i] << ' ' << elapsed[i];
            std::cout << std::endl;
        }
    };

    int exhaustive() {
        if (basis.size() > 24) throw std::runtime_error("exhaustive search supports k <= 24");
        Word word;
        uint64_t stop = uint64_t(1) << basis.size();
        for (uint64_t i = 1; i < stop && !expired(); ++i)
            score(word ^= basis[__builtin_ctzll(i)]);
        return best;
    }

public:
    Search(const std::vector<std::string>& text, Mode method, uint64_t seed,
           double started, double seconds, bool silent = false)
        : n(int(text.front().size())), best(n + 1), quiet(silent), sparse_matrix(false), mode(method),
          start(started), budget(seconds), rng(seed), windows(seed ^ 0x9186edfeULL),
          columns(n), degrees(n), priority(n) {
        for (const std::string& line : text) {
            Word row;
            for (int i = 0; i < n; ++i) {
                if (line[i] != '1') continue;
                row.set(i);
                ++degrees[i];
            }
            matrix.push_back(row);
        }
        sparse_matrix = 10 * std::accumulate(degrees.begin(), degrees.end(), 0LL) <
            int64_t(text.size()) * n;
    }

    int run(int64_t rounds = std::numeric_limits<int64_t>::max()) {
        restart(false);
        if (mode == Mode::exact) return exhaustive();
        int dumer_period = 0;
        switch (mode) {
        case Mode::dumer: dumer_period = 1; break;
        case Mode::dumer4: dumer_period = 4; break;
        case Mode::dumer16: dumer_period = 16; break;
        case Mode::dumer64: dumer_period = 64; break;
        default: break;
        }
        const bool mixed = dumer_period > 0 || mode == Mode::stern4 ||
            mode == Mode::pair4 || mode == Mode::pair12;
        const bool delta = !mixed && mode != Mode::pair1;
        const bool blocked = mode == Mode::adaptive5_block;
        const bool adaptive = mode == Mode::adaptive5 || blocked;
        SearchModes modes;
        if (adaptive) modes.prepare(n, int(basis.size()), int(pivots.size()));
        all_pairs();
        for (bases = 1; best > 1 && bases < rounds && !expired(); ++bases) {
            const double iteration_start = adaptive ? timestamp() : 0.;
            const int arm = adaptive ? modes.select(bases, best, n, blocked) : 0;
            if (bases % 512 == 0) {
                bool biased = mode == Mode::sparse && sparse_matrix && bases % 1024 == 512;
                restart(biased);
                all_pairs();
            } else if (mixed) {
                int moves = mode == Mode::pair12 ? 12 : 4;
                for (int i = 0; i < moves; ++i) exchange(false);
                all_pairs();
            } else {
                exchange(delta);
                if (!delta) all_pairs();
            }
            if (mode == Mode::triple0 || (mode == Mode::hybrid && bases % 4 == 0)) triples(9, false);
            if (mode == Mode::triple1 || (mode == Mode::hybrid2 && bases % 4 == 0)) triples(13, true);
            if (mode == Mode::stern) stern();
            if (mode == Mode::stern_near3) stern<3>();
            if (mode == Mode::stern_near7) stern<7>();
            if (mode == Mode::stern_near7_probes) stern<7, true>();
            if (mode == Mode::stern11) stern<0, false, 11>();
            if (mode == Mode::stern12) stern<0, false, 12>();
            if (mode == Mode::packed12) packed_search(12, 0);
            if (mode == Mode::packed14) packed_search(14, 0);
            if (mode == Mode::shift5_4) packed_search(14, 4);
            if (mode == Mode::shift5_8) packed_search(14, 8);
            if (adaptive) {
                packed_search(SearchModes::widths[arm], SearchModes::shifts[arm]);
                modes.observe(arm, timestamp()-iteration_start, !blocked || (bases-1)%32 >= 8);
            }
            if (mode == Mode::stern_near7_w14) stern<7, false, 14>();
            if (mode == Mode::stern_near7_w15) stern<7, false, 15>();
            if (mode == Mode::stern4 && bases % 4 == 0) stern();
            if (dumer_period > 0 && bases % dumer_period == 0) stern(true);
        }
        if (!quiet) {
            std::cout << "D " << bases << ' ' << swaps << ' ' << evaluations << ' ' << pair_evals
                      << ' ' << collisions << ' ' << old_pairs_skipped << ' ' << changed_rows
                      << ' ' << window_steps << ' ' << pair_records << ' ' << triple_records
                      << ' ' << quad_records << ' ' << order_found << std::endl;
            if (adaptive) modes.report();
        }
        return best;
    }
};

int main(int argc, char** argv) {
    double start = timestamp();
    if (argc != 6 && argc != 7) return 2;
    try {
        start = std::stod(argv[5]);
        double budget = std::stod(argv[4]);
        auto mode = parse_mode(argv[2]);
        auto seed = std::stoull(argv[3]);
        auto rounds = argc == 7 ? std::stoll(argv[6]) : std::numeric_limits<int64_t>::max();
        std::ifstream input(argv[1]);
        std::vector<std::string> rows;
        std::string line;
        while (input >> line) {
            if (line.size() > 1024 || (!rows.empty() && line.size() != rows.front().size()) ||
                line.find_first_not_of("01") != std::string::npos)
                throw std::runtime_error("expected a binary matrix of width at most 1024");
            rows.push_back(line);
        }
        if (rows.empty() || !(budget > 0) || rounds < 1)
            throw std::runtime_error("empty matrix or invalid budget");
        std::cout << std::setprecision(12);
        int count = (rows.front().size() + 63) / 64;
        switch (count) {
        case 1: Search<1>(rows, mode, seed, start, budget).run(rounds); break;
        case 2: Search<2>(rows, mode, seed, start, budget).run(rounds); break;
        case 3: Search<3>(rows, mode, seed, start, budget).run(rounds); break;
        case 4: Search<4>(rows, mode, seed, start, budget).run(rounds); break;
        case 5: Search<5>(rows, mode, seed, start, budget).run(rounds); break;
        case 6: Search<6>(rows, mode, seed, start, budget).run(rounds); break;
        case 7: Search<7>(rows, mode, seed, start, budget).run(rounds); break;
        case 8: Search<8>(rows, mode, seed, start, budget).run(rounds); break;
        case 9: case 10: case 11: case 12: case 13: case 14: case 15: case 16: Search<16>(rows, mode, seed, start, budget).run(rounds); break;
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
