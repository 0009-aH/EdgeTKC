#pragma once

#include "TKC.h"
#include <cstddef>

class EdgeTKC {
public:
    using Vertex = tkc::Vertex;
    using Record = tkc::Record;
    enum class Mode { EdgeTKC, PURE, CC, PR, CC_PR };

    EdgeTKC(std::size_t w_a = 256, std::size_t d = 4, std::size_t L = 16,
            Mode mode = Mode::EdgeTKC, std::uint64_t seed = 7101, tkc::Parameters params = {});

    void Update(Vertex u, Vertex v, double t);
    double Query(Vertex v) const;
    double Estimate(Vertex v, double t) const;
    tkc::Result Detect(double H, double t) const;

private:
    std::size_t w_a, d, L;
    Mode mode;
    tkc::Parameters params;
    std::uint64_t seed1, seed2, state;
    std::vector<Record> A1, A2;

    std::size_t h1(Vertex v) const;
    std::size_t h2(Vertex v) const;
    bool replace(double incoming, double minimum);
};
