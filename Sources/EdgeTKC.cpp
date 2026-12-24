#include "EdgeTKC.h"

#include <algorithm>

EdgeTKC::EdgeTKC(std::size_t w_a, std::size_t d, std::size_t L, Mode mode,
                 std::uint64_t seed, tkc::Parameters params)
    : w_a(w_a), d(d), L(L), mode(mode), params(params) {
    static_assert(sizeof(Record) == 16);
    params.validate();
    if (!w_a || !d || w_a > A1.max_size() / d)
        throw std::invalid_argument("Invalid table dimensions");
    A1.resize(w_a * d);
    A2.resize(w_a * d);
    seed1 = tkc::mix64(seed ^ 0xCAFEBABE11223344ULL);
    seed2 = tkc::mix64(seed ^ 0x44332211DEADBEEFULL);
    state = tkc::mix64(seed ^ 0xA5A5A5A5F0F0F0F0ULL);
}

std::size_t EdgeTKC::h1(Vertex v) const {
    return tkc::mix64(v ^ seed1) % w_a;
}

std::size_t EdgeTKC::h2(Vertex v) const {
    return tkc::mix64(v ^ seed2) % w_a;
}

double EdgeTKC::Query(Vertex v) const {
    for (const auto* B : {A1.data() + d * h1(v), A2.data() + d * h2(v)})
        for (std::size_t i = 0; i < d; ++i)
            if (B[i].weight >= 0 && B[i].id == v) return B[i].weight;
    return 0;
}

double EdgeTKC::Estimate(Vertex v, double t) const {
    return Query(v) / params.inversePhi(t);
}

tkc::Result EdgeTKC::Detect(double H, double t) const {
    tkc::Result R;
    const double T_H = params.T_H(H, t);
    for (const auto* A : {&A1, &A2})
        for (const auto& r : *A)
            if (r.weight > T_H) R.push_back(r.id);
    return R;
}

bool EdgeTKC::replace(double incoming, double minimum) {
    state = tkc::mix64(state + 0x9e3779b97f4a7c15ULL);
    const double rnd = static_cast<double>(state >> 11) * 0x1.0p-53;
    if (incoming == 0) return false;
    const double sum = incoming + minimum;
    const double p = std::isfinite(sum) ? incoming / sum : 1 / (1 + minimum / incoming);
    return rnd < p;
}

void EdgeTKC::Update(Vertex u, Vertex v, double t) {
    const double delta = params.delta(Query(u), t);
    Record* B1 = A1.data() + d * h1(v);
    Record* B2 = A2.data() + d * h2(v);
    Record* empty = nullptr;
    Record* s = B1;
    bool inA1 = true;
    for (auto* B : {B1, B2}) {
        for (std::size_t i = 0; i < d; ++i) {
            auto& r = B[i];
            if (r.weight < 0) {
                if (!empty) empty = &r;
            } else if (r.id == v) {
                double sum = r.weight + delta;
                if (!std::isfinite(sum)) throw std::overflow_error("Weight overflow");
                r.weight = sum;
                return;
            } else if (r.weight < s->weight) {
                s = &r;
                inA1 = B == B1;
            }
        }
    }

    Record r{v, delta};
    if (empty) {
        *empty = r;
        return;
    }
    if (mode == Mode::PURE) return;
    if (mode == Mode::PR) {
        if (replace(r.weight, s->weight)) *s = r;
        return;
    }

    for (std::size_t k = 0; k < L; ++k) {
        if (mode == Mode::EdgeTKC || (mode == Mode::CC_PR && k == 0)) {
            if (!replace(r.weight, s->weight)) return;
        }
        std::swap(r, *s);
        Record* B = inA1 ? A2.data() + d * h2(r.id) : A1.data() + d * h1(r.id);
        inA1 = !inA1;
        s = B;
        for (std::size_t i = 0; i < d; ++i) {
            if (B[i].weight < 0) {
                B[i] = r;
                return;
            }
            if (B[i].weight < s->weight) s = &B[i];
        }
    }
}
