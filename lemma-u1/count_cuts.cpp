#include <array>
#include <bit>
#include <cstdint>
#include <iostream>

int main() {
    constexpr unsigned vertices = 27;
    constexpr unsigned unanchored = vertices - 1;
    std::array<std::uint32_t, vertices> neighbors{};
    const auto index = [](int x, int y, int z) {
        return ((x + 3) % 3) + 3 * ((y + 3) % 3) + 9 * ((z + 3) % 3);
    };
    for (int z = 0; z < 3; ++z) {
        for (int y = 0; y < 3; ++y) {
            for (int x = 0; x < 3; ++x) {
                auto& mask = neighbors[index(x, y, z)];
                for (int step : {-1, 1}) {
                    mask |= 1u << index(x + step, y, z);
                    mask |= 1u << index(x, y + step, z);
                    mask |= 1u << index(x, y, z + step);
                }
            }
        }
    }

    // Vertex 26 stays outside every cut. Consecutive Gray codes flip one bit.
    std::array<std::uint64_t, 82> counts{};
    std::uint32_t subset = 0;
    int boundary = 0;
    for (std::uint32_t i = 1; i < (1u << unanchored); ++i) {
        const auto vertex = std::countr_zero(i);
        const std::uint32_t bit = 1u << vertex;
        const int inside = std::popcount(subset & neighbors[vertex]);
        const int change = 6 - 2 * inside;
        boundary += (subset & bit) ? -change : change;
        subset ^= bit;
        if (boundary <= 0 || boundary >= static_cast<int>(counts.size())) {
            return 1;
        }
        ++counts[boundary];
    }
    for (unsigned k = 0; k < counts.size(); ++k) {
        if (counts[k]) {
            std::cout << k << ' ' << counts[k] << '\n';
        }
    }
}
