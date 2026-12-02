#include <algorithm>
#include <bit>
#include <cstdint>
#include <iostream>
#include <vector>

using Bits = std::uint64_t;
struct Reduced { Bits remainder = 0; Bits preimage = 0; };

Reduced reduce(Bits x, Bits u, const std::vector<Reduced>& pivots) {
    for (int i = int(pivots.size()) - 1; i >= 0; --i) {
        if ((x >> i & 1) && pivots[i].remainder) {
            x ^= pivots[i].remainder;
            u ^= pivots[i].preimage;
        }
    }
    return {x, u};
}

template <typename Visit>
void subsets(const std::vector<Reduced>& moves, int first, int left, Bits mask,
             Reduced accum, const Visit& visit) {
    if (left == 0) {
        visit(mask, accum);
        return;
    }
    for (int i = first; i <= int(moves.size()) - left; ++i) {
        subsets(moves, i + 1, left - 1, mask | (Bits{1} << i),
                {accum.remainder ^ moves[i].remainder, accum.preimage ^ moves[i].preimage}, visit);
    }
}

Bits count_subsets(int n, int upto) {
    Bits total = 1, choose = 1;
    for (int i = 1; i <= std::min(n, upto); ++i) {
        choose = choose * (n - i + 1) / i;
        total += choose;
    }
    return total;
}

int main() {
    int rows, free;
    if (!(std::cin >> rows >> free) || rows < 4 || rows > 48 || free < 2 || free > 48) return 1;
    std::vector<Reduced> moves(free), pivots(rows);
    std::vector<Bits> kernel;
    for (int i = 0; i < free; ++i) {
        if (!(std::cin >> moves[i].remainder) || moves[i].remainder >= (Bits{1} << rows)) return 1;
        const auto col = reduce(moves[i].remainder, Bits{1} << i, pivots);
        if (col.remainder) pivots[std::bit_width(col.remainder) - 1] = col;
        else kernel.push_back(col.preimage);
    }

    const int unknown = rows + free + 1;
    std::vector<int> weights(free, unknown);
    int cutoff = rows + free;
    const auto record = [&](Bits p, Bits u) {
        const int weight = std::popcount(p) + std::popcount(u);
        if (weight > cutoff) return;
        for (; u; u &= u - 1) {
            const auto i = std::countr_zero(u);
            weights[i] = std::min(weights[i], weight);
        }
    };

    if (free <= 22) {
        // Successive Gray-code values toggle exactly one information bit.
        Bits u = 0, p = 0;
        for (Bits i = 1; i < (Bits{1} << free); ++i) {
            const int bit = std::countr_zero(i);
            u ^= Bits{1} << bit;
            p ^= moves[bit].remainder;
            record(p, u);
        }
    } else {
        const Bits offsets_count = Bits{1} << kernel.size();
        constexpr Bits budget = 100000000;
        int half = 6;
        while (half && (count_subsets(rows, half) > budget / (offsets_count + 1) ||
                         count_subsets(free, half) + count_subsets(rows, half) * (offsets_count + 1) > budget)) {
            --half;
        }
        const bool check_both_halves = half > 0;
        if (!check_both_halves) half = 6;
        cutoff = check_both_halves ? 2 * half + 1 : half;

        for (int size = 1; size <= half; ++size) {
            subsets(moves, 0, size, 0, {}, [&](Bits u, Reduced state) { record(state.remainder, u); });
        }
        if (check_both_halves) {
            std::vector<Bits> offsets{0};
            for (Bits x : kernel) {
                const auto count = offsets.size();
                for (std::size_t i = 0; i < count; ++i) offsets.push_back(offsets[i] ^ x);
            }
            std::vector<Reduced> units(rows);
            for (int i = 0; i < rows; ++i) units[i] = reduce(Bits{1} << i, 0, pivots);
            for (int size = 0; size <= half; ++size) {
                subsets(units, 0, size, 0, {}, [&](Bits p, Reduced state) {
                    if (state.remainder) return;
                    for (Bits offset : offsets) {
                        const Bits u = state.preimage ^ offset;
                        if (std::popcount(u) > half) record(p, u);
                    }
                });
            }
        }
    }

    const int best = *std::min_element(weights.begin(), weights.end());
    std::cout << "{\"cutoff\":" << cutoff << ",\"lower_bound\":" << (best == unknown ? cutoff + 1 : best)
              << ",\"global_minimum\":";
    if (best == unknown) std::cout << "null";
    else std::cout << best;
    std::cout << ",\"weights\":[";
    for (int i = 0; i < free; ++i) {
        if (i) std::cout << ',';
        if (weights[i] == unknown) std::cout << "null";
        else std::cout << weights[i];
    }
    std::cout << "]}\n";
}
