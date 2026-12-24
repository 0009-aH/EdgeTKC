#pragma once

#include "TKC.h"
#include <array>
#include <type_traits>
#include <vector>

enum class Method { TAS_TKC, ATAS_TKC, TAS_PFAH };

template<Method method>
class Baseline {
public:
    using Vertex = tkc::Vertex;
    explicit Baseline(std::size_t M = 32768, std::uint64_t seed = 7101, tkc::Parameters params = {});
    void Update(Vertex u, Vertex v, double t);
    double Query(Vertex v) const;
    double Estimate(Vertex id, double t) const;
    tkc::Result Detect(double H, double t) const;

private:
    static constexpr bool indexed = method != Method::TAS_TKC;
    static constexpr bool signedCounts = method == Method::TAS_PFAH;
    struct Record { Vertex id; double weight, oldWeight; };
    using Item = std::conditional_t<signedCounts, Record, tkc::Record>;
    static constexpr int d = 4;
    int w, capacity;
    std::uint64_t seed;
    tkc::Parameters params;
    std::array<std::vector<double>, d> counters;
    std::vector<Item> heap;
    std::vector<int> head, next;

    int column(Vertex id, int row) const;
    double sign(Vertex id, int row) const;
    double counterEstimate(Vertex id) const;
    void add(Vertex id, double delta);
    int find(Vertex id) const;
    void link(int i);
    void unlink(int i);
    void swapItems(int i, int j);
    void updateCandidate(int i, Item item);
};

using TAS_TKC = Baseline<Method::TAS_TKC>;
using ATAS_TKC = Baseline<Method::ATAS_TKC>;
using TAS_PFAH = Baseline<Method::TAS_PFAH>;
