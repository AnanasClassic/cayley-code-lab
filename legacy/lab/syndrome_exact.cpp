#include <bit>
#include <cstdint>
#include <iostream>
#include <vector>

int main() {
    int rows, free, count;
    if (!(std::cin >> rows >> free >> count) || rows < 1 || rows > 48 ||
        free < 1 || free > 22 || count < 1 || count > 100) return 1;
    const std::uint64_t combinations = std::uint64_t{1} << free;
    if (combinations * count > 20000000) return 1;
    std::vector<std::uint64_t> columns(free), syndromes(count);
    const auto limit = std::uint64_t{1} << rows;
    for (auto& column : columns) if (!(std::cin >> column) || column >= limit) return 1;
    for (auto& syndrome : syndromes) if (!(std::cin >> syndrome) || syndrome >= limit) return 1;
    std::vector<int> best(count);
    for (int j = 0; j < count; ++j) best[j] = std::popcount(syndromes[j]);
    std::uint64_t left = 0, right = 0;
    for (std::uint64_t step = 1; step < combinations; ++step) {
        const int changed = std::countr_zero(step);
        left ^= columns[changed];
        right ^= std::uint64_t{1} << changed;
        const int right_weight = std::popcount(right);
        for (int j = 0; j < count; ++j) {
            const int weight = right_weight + std::popcount(left ^ syndromes[j]);
            if (weight < best[j]) best[j] = weight;
        }
    }
    std::cout << "{\"combinations\":" << combinations << ",\"weights\":[";
    for (int j = 0; j < count; ++j) {
        if (j) std::cout << ',';
        std::cout << best[j];
    }
    std::cout << "]}\n";
}
