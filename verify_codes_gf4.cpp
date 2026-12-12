// Standalone zero-dependency C++20 exhaustive direct u*G odometer verifier for Release 122:
// Verifies [205, 10, 136]_4 (parent), [210, 10, 139]_4 (RECORD), and [211, 10, 140]_4 (RECORD)
// by directly multiplying ALL 349,525 projective (= 1,048,575 nonzero) messages u in GF(4)^10
// against the explicit generator matrices loaded from codes/*_G.txt (zero LFSR shortcuts!).
// Compile & run: g++ -O3 -std=c++20 verify_codes_gf4.cpp -o verify_codes_gf4 && ./verify_codes_gf4
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

static constexpr uint8_t MUL4[4][4] = {
    {0, 0, 0, 0},
    {0, 1, 2, 3},
    {0, 2, 3, 1},
    {0, 3, 1, 2},
};

struct Target {
    const char* path;
    int n;
    int expected_d;
    uint64_t expected_Ad_nonzero;
};

static std::vector<std::vector<uint8_t>> load_G(const char* path, int k, int n) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error(std::string("Failed to open ") + path);
    std::vector<std::vector<uint8_t>> G(k, std::vector<uint8_t>(n, 0));
    std::string line;
    for (int r = 0; r < k; ++r) {
        if (!std::getline(in, line)) throw std::runtime_error("Unexpected EOF");
        std::istringstream iss(line);
        for (int c = 0; c < n; ++c) {
            int val = -1;
            if (!(iss >> val) || val < 0 || val > 3) throw std::runtime_error("Invalid GF(4) entry");
            G[r][c] = static_cast<uint8_t>(val);
        }
    }
    return G;
}

static void verify_one(const Target& T) {
    constexpr int K = 10;
    auto G = load_G(T.path, K, T.n);
    // Bit-sliced representation: pack up to 256 columns into 4 x uint64_t words for low/high bits
    std::array<std::array<uint64_t, 4>, K> g0{}, g1{};
    for (int r = 0; r < K; ++r) {
        for (int c = 0; c < T.n; ++c) {
            if (G[r][c] & 1) g0[r][c >> 6] |= (1ULL << (c & 63));
            if (G[r][c] & 2) g1[r][c >> 6] |= (1ULL << (c & 63));
        }
    }
    // Precompute scalar multiples a * row_r for a in {0,1,2,3}
    std::array<std::array<std::array<uint64_t, 4>, 4>, K> r0{}, r1{};
    for (int r = 0; r < K; ++r) {
        for (int a = 0; a < 4; ++a) {
            for (int c = 0; c < T.n; ++c) {
                uint8_t prod = MUL4[a][G[r][c]];
                if (prod & 1) r0[r][a][c >> 6] |= (1ULL << (c & 63));
                if (prod & 2) r1[r][a][c >> 6] |= (1ULL << (c & 63));
            }
        }
    }

    int min_d = T.n + 1;
    uint64_t min_proj = 0;
    uint64_t checked_proj = 0;

    // Enumerate all 349,525 projective messages u in GF(4)^10 (first nonzero coordinate == 1)
    for (int lead = 0; lead < K; ++lead) {
        int rem = K - 1 - lead;
        uint64_t total = 1ULL << (2 * rem);
        for (uint64_t idx = 0; idx < total; ++idx) {
            uint64_t c0_0 = g0[lead][0], c0_1 = g0[lead][1], c0_2 = g0[lead][2], c0_3 = g0[lead][3];
            uint64_t c1_0 = g1[lead][0], c1_1 = g1[lead][1], c1_2 = g1[lead][2], c1_3 = g1[lead][3];
            uint64_t tmp = idx;
            for (int r = K - 1; r > lead; --r) {
                uint8_t a = static_cast<uint8_t>(tmp & 3);
                tmp >>= 2;
                if (a) {
                    c0_0 ^= r0[r][a][0]; c0_1 ^= r0[r][a][1]; c0_2 ^= r0[r][a][2]; c0_3 ^= r0[r][a][3];
                    c1_0 ^= r1[r][a][0]; c1_1 ^= r1[r][a][1]; c1_2 ^= r1[r][a][2]; c1_3 ^= r1[r][a][3];
                }
            }
            int wt = __builtin_popcountll(c0_0 | c1_0)
                   + __builtin_popcountll(c0_1 | c1_1)
                   + __builtin_popcountll(c0_2 | c1_2)
                   + __builtin_popcountll(c0_3 | c1_3);
            if (wt < min_d) { min_d = wt; min_proj = 1; }
            else if (wt == min_d) { ++min_proj; }
            ++checked_proj;
        }
    }

    if (checked_proj != 349525ULL) throw std::runtime_error("Projective count mismatch");
    uint64_t Ad_nz = min_proj * 3ULL;
    std::cout << "[C++20 EXHAUSTIVE DIRECT u*G] [" << T.n << ", 10, " << min_d << "]_4: "
              << "checked " << (checked_proj * 3ULL) << " nonzero codewords, "
              << "A_" << min_d << " = " << Ad_nz << "\n";
    if (min_d != T.expected_d || Ad_nz != T.expected_Ad_nonzero) {
        throw std::runtime_error("Mismatch vs claimed (d, A_d)!");
    }
}

int main() {
    const Target targets[] = {
        {"codes/gf4_n205_k10_d136_parent_G.txt", 205, 136, 2706ULL},
        {"codes/gf4_n210_k10_d139_G.txt",        210, 139, 1140ULL},
        {"codes/gf4_n211_k10_d140_G.txt",        211, 140, 2352ULL},
    };
    for (const auto& t : targets) verify_one(t);
    std::cout << "[VERIFY PASS] All 3 GF(4) [n, 10, d]_4 codes independently verified over all 1,048,575 nonzero codewords.\n";
    return 0;
}
