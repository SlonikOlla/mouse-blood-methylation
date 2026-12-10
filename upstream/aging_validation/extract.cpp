#include <array>
#include <cstring>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>
#include <zlib.h>

struct Call { float beta; uint32_t coverage; };

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    std::ifstream ids(argv[1]);
    std::unordered_map<std::string, size_t> indices;
    std::string line;
    while (std::getline(ids, line)) {
        if (!indices.emplace(line, indices.size()).second) return 3;
    }
    if (indices.empty()) return 4;
    std::vector<Call> calls(indices.size());
    gzFile input = gzopen(argv[2], "rb");
    if (!input) return 5;
    gzbuffer(input, 1 << 20);
    std::array<char, 8192> bytes{};
    if (!gzgets(input, bytes.data(), bytes.size())) return 6;
    std::string lookup;
    size_t matched = 0;
    while (gzgets(input, bytes.data(), bytes.size())) {
        const char *tab = std::strchr(bytes.data(), '\t');
        if (!tab) return 7;
        lookup.assign(bytes.data(), tab - bytes.data());
        const auto site = indices.find(lookup);
        if (site == indices.end()) continue;
        char *end;
        const float beta = std::strtof(tab + 1, &end) / 100.0f;
        if (*end != '\t' || !(beta >= 0 && beta <= 1)) return 8;
        const unsigned long coverage = std::strtoul(end + 1, &end, 10);
        if (!coverage || coverage > UINT32_MAX || calls[site->second].coverage) return 9;
        calls[site->second] = {beta, static_cast<uint32_t>(coverage)};
        ++matched;
    }
    int error;
    gzerror(input, &error);
    if (!gzeof(input) || (error != Z_OK && error != Z_STREAM_END) || gzclose(input) != Z_OK) return 10;
    std::ofstream out(argv[3], std::ios::binary);
    out.write(reinterpret_cast<const char*>(calls.data()), sizeof(Call) * calls.size());
    std::cout << matched << '\n';
    return out.good() && matched > 0 ? 0 : 11;
}
