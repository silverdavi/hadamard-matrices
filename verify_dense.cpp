// Exact integer verification of both H H^T = n I and H^T H = n I.
// Accepts any uncompressed ASCII +/- matrix file with LF line endings.
// Compile: c++ -O3 -std=c++17 verify_dense.cpp -o verify_dense
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <H_file.txt>\n";
        return 1;
    }
    std::ifstream in(argv[1]);
    if (!in) {
        std::cerr << "Cannot open " << argv[1] << '\n';
        return 1;
    }
    std::string line;
    if (!std::getline(in, line) || line.empty()) {
        std::cerr << "Empty input\n";
        return 1;
    }
    const std::size_t n = line.size();
    std::vector<int8_t> a(n * n);
    auto fill_row = [&](std::size_t i, const std::string &row) -> bool {
        if (row.size() != n) {
            std::cerr << "Incorrect length at row " << i << '\n';
            return false;
        }
        int8_t *dst = &a[i * n];
        for (std::size_t j = 0; j < n; ++j) {
            if (row[j] == '+') dst[j] = 1;
            else if (row[j] == '-') dst[j] = -1;
            else {
                std::cerr << "Invalid sign at (" << i << ", " << j << ")\n";
                return false;
            }
        }
        return true;
    };

    if (!fill_row(0, line)) return 1;
    for (std::size_t i = 1; i < n; ++i) {
        if (!std::getline(in, line) || !fill_row(i, line)) return 1;
    }
    if (std::getline(in, line)) {
        std::cerr << "Unexpected extra row after " << n << '\n';
        return 1;
    }

    for (int pass = 0; pass < 2; ++pass) {
        for (std::size_t i = 0; i < n; ++i) {
            const int8_t *ri = &a[i * n];
            for (std::size_t j = 0; j <= i; ++j) {
                const int8_t *rj = &a[j * n];
                int32_t dot = 0;
                for (std::size_t k = 0; k < n; ++k) {
                    dot += static_cast<int32_t>(ri[k]) * static_cast<int32_t>(rj[k]);
                }
                const int32_t want = (i == j) ? static_cast<int32_t>(n) : 0;
                if (dot != want) {
                    std::cerr << "Mismatch at (" << i << ", " << j << "): got " << dot << ", want " << want << '\n';
                    return 1;
                }
            }
        }
        std::cout << (pass ? "H^T H" : "H H^T") << " = " << n << " I, exact integer check passed." << std::endl;
        if (!pass) {
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < i; ++j) {
                    std::swap(a[i * n + j], a[j * n + i]);
                }
            }
        }
    }
    return 0;
}
