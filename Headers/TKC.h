#pragma once

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace tkc {
using Vertex = std::uint64_t;
using Result = std::vector<Vertex>;

struct Record {
    Vertex id = 0;
    double weight = -1;
};

constexpr double H0 = 1e-3;
constexpr double tau0 = 6367653.942160414;

struct Parameters {
    double beta = 1e-5;
    double tau = tau0;

    void validate() const {
        if (!(beta > 0 && beta < 1 && tau > 0))
            throw std::invalid_argument("Expected 0 < beta < 1 and tau > 0");
    }

    double inversePhi(double t) const {
        double value = std::exp2(t / tau);
        if (!std::isnormal(value)) throw std::overflow_error("Invalid time scale");
        return value;
    }

    double delta(double W_u, double t) const {
        double value = static_cast<long double>(beta) * (inversePhi(t) + static_cast<long double>(W_u));
        if (!std::isfinite(value)) throw std::overflow_error("Invalid weight increment");
        return value;
    }

    double T_H(double H, double t) const {
        if (!(H > 0) || !std::isfinite(H)) throw std::invalid_argument("Expected finite H > 0");
        return H * inversePhi(t);
    }
};

inline std::uint64_t mix64(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
}
