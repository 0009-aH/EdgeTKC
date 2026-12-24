#include "Baselines.h"

#include <algorithm>

template<Method method>
Baseline<method>::Baseline(std::size_t M, std::uint64_t seed, tkc::Parameters params)
    : seed(seed), params(params) {
    params.validate();
    if (M < 128 || M > std::numeric_limits<int>::max())
        throw std::invalid_argument("Invalid storage budget");
    w = (M * 2 / 3) / (d * sizeof(double));
    capacity = (M / 3) / (sizeof(Item) + (indexed ? 8 : 0));
    for (auto& row : counters) row.resize(w);
    static_assert(sizeof(int) == 4);
    heap.reserve(capacity);
    if constexpr (indexed) {
        head.assign(capacity, -1);
        next.assign(capacity, -1);
    }
}

template<Method method>
int Baseline<method>::column(Vertex id, int row) const {
    return tkc::mix64(id ^ tkc::mix64(seed + row)) % w;
}

template<Method method>
double Baseline<method>::sign(Vertex id, int row) const {
    if constexpr (!signedCounts) return 1;
    auto salt = tkc::mix64((seed + row) ^ 0xd6e8feb86659fd93ULL);
    return (tkc::mix64(id ^ salt) & 1) ? 1 : -1;
}

template<Method method>
double Baseline<method>::counterEstimate(Vertex id) const {
    std::array<double, d> values;
    for (int r = 0; r < d; ++r)
        values[r] = sign(id, r) * counters[r][column(id, r)];
    if constexpr (!signedCounts) return *std::min_element(values.begin(), values.end());
    std::sort(values.begin(), values.end());
    const double sum = values[1] + values[2];
    return std::isfinite(sum) ? sum / 2 : values[1] / 2 + values[2] / 2;
}

template<Method method>
void Baseline<method>::add(Vertex id, double delta) {
    std::array<double, d> values;
    for (int r = 0; r < d; ++r) {
        values[r] = counters[r][column(id, r)] + sign(id, r) * delta;
        if (!std::isfinite(values[r])) throw std::overflow_error("Counter overflow");
    }
    for (int r = 0; r < d; ++r) counters[r][column(id, r)] = values[r];
}

template<Method method>
int Baseline<method>::find(Vertex id) const {
    if constexpr (indexed) {
        for (int i = head[tkc::mix64(id) % capacity]; i >= 0; i = next[i])
            if (heap[i].id == id) return i;
    } else {
        for (int i = 0; i < static_cast<int>(heap.size()); ++i)
            if (heap[i].id == id) return i;
    }
    return -1;
}

template<Method method>
void Baseline<method>::link(int i) {
    if constexpr (indexed) {
        auto& first = head[tkc::mix64(heap[i].id) % capacity];
        next[i] = first;
        first = i;
    }
}

template<Method method>
void Baseline<method>::unlink(int i) {
    if constexpr (indexed) {
        int* pos = &head[tkc::mix64(heap[i].id) % capacity];
        while (*pos != i) pos = &next[*pos];
        *pos = next[i];
    }
}

template<Method method>
void Baseline<method>::swapItems(int i, int j) {
    unlink(i);
    unlink(j);
    std::swap(heap[i], heap[j]);
    link(i);
    link(j);
}

template<Method method>
void Baseline<method>::updateCandidate(int i, Item item) {
    if (!std::isfinite(item.weight)) throw std::overflow_error("Weight overflow");
    if (i >= 0) {
        heap[i].weight = item.weight;
    } else if (static_cast<int>(heap.size()) < capacity) {
        i = static_cast<int>(heap.size());
        heap.push_back(item);
        link(i);
    } else {
        if (item.weight <= heap.front().weight) return;
        i = 0;
        unlink(i);
        heap[i] = item;
        link(i);
    }

    auto weaker = [&](int a, int b) {
        return heap[a].weight == heap[b].weight ? heap[a].id > heap[b].id
                                              : heap[a].weight < heap[b].weight;
    };
    while (i > 0 && weaker(i, (i - 1) / 2)) {
        swapItems(i, (i - 1) / 2);
        i = (i - 1) / 2;
    }
    int n = static_cast<int>(heap.size());
    while (2 * i + 1 < n) {
        int child = 2 * i + 1;
        if (child + 1 < n && weaker(child + 1, child)) ++child;
        if (!weaker(child, i)) break;
        swapItems(i, child);
        i = child;
    }
}

template<Method method>
double Baseline<method>::Query(Vertex id) const {
    if constexpr (indexed) {
        int i = find(id);
        if (i >= 0) return heap[i].weight;
    }
    return counterEstimate(id);
}

template<Method method>
void Baseline<method>::Update(Vertex u, Vertex v, double t) {
    double delta = params.delta(Query(u), t);
    int i = find(v);
    if constexpr (method == Method::TAS_TKC) {
        double weight = counterEstimate(v) + delta;
        add(v, delta);
        updateCandidate(i, {v, weight});
    } else {
        Item item{};
        item.id = v;
        if (i >= 0 || static_cast<int>(heap.size()) < capacity) {
            item.weight = i >= 0 ? heap[i].weight + delta : delta;
            updateCandidate(i, item);
            return;
        }
        add(v, delta);
        item.weight = counterEstimate(v);
        const auto& victim = heap.front();
        if (item.weight <= victim.weight) return;
        if constexpr (signedCounts) {
            add(victim.id, victim.weight - victim.oldWeight);
            item.oldWeight = item.weight;
        } else {
            for (int r = 0; r < d; ++r) {
                auto& counter = counters[r][column(victim.id, r)];
                counter = std::max(counter, victim.weight);
            }
        }
        updateCandidate(-1, item);
    }
}

template<Method method>
double Baseline<method>::Estimate(Vertex id, double t) const {
    return Query(id) / params.inversePhi(t);
}

template<Method method>
tkc::Result Baseline<method>::Detect(double H, double t) const {
    tkc::Result R;
    const double T_H = params.T_H(H, t);
    for (const auto& r : heap) {
        const double W = indexed ? r.weight : counterEstimate(r.id);
        if (W > T_H) R.push_back(r.id);
    }
    return R;
}

template class Baseline<Method::TAS_TKC>;
template class Baseline<Method::ATAS_TKC>;
template class Baseline<Method::TAS_PFAH>;
