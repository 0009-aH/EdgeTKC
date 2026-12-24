## EdgeTKC

### Introduction

EdgeTKC detects vertices with high temporal Katz centrality (TKC) in a
directed edge stream. It keeps one normalized weight per resident vertex
and makes a probabilistic replacement decision at each full-bucket step.

### About this repo

[EdgeTKC](Sources/EdgeTKC.cpp) implements Algorithms 1 and 2.
[Baselines](Sources/Baselines.cpp) implements TAS-TKC, ATAS-TKC and TAS-PFAH.
C++ identifiers use underscores in place of hyphens.

- `Update(u, v, t)` processes one edge using the source weight before the update.
- `Query(v)` returns the estimated normalized weight. EdgeTKC returns zero for an absent vertex.
- `Estimate(v, t)` returns the TKC estimate at time t.
- `Detect(H, t)` returns vertex IDs whose estimated weights strictly exceed H / Φ(t).

### Requirements

C++17, CMake 3.10 or later and Bash.

### Dataset

Use one directed edge per line with unsigned 64-bit vertex IDs and
nondecreasing timestamps in seconds. Ties follow input order.
The driver takes the first timestamp as the time origin.

```text
<source> <destination> <timestamp>
```

### How to build

```sh
./main.sh
```

This runs [Figure 1](data/demo.txt) with β = 0.5, τ = 1 s and H = 0.3.
At t = 2, only vertex 3 qualifies. Each method prints `3 0.8125`.

### High-TKC vertex detection

```sh
./build/EdgeTKC input.txt EdgeTKC
./build/EdgeTKC input.txt TAS-TKC
./build/EdgeTKC input.txt ATAS-TKC
./build/EdgeTKC input.txt TAS-PFAH
./build/EdgeTKC input.txt 'EdgeTKC(CC_PR)' --M 64 --d 4 --L 16
```

The driver prints an ID and its TKC estimate for each detection at the
final timestamp. An empty result produces no lines. The ablations in Table 6
are `EdgeTKC(PURE)`, `EdgeTKC(CC)`, `EdgeTKC(PR)` and `EdgeTKC(CC_PR)`.

| Option | Default | Meaning |
| --- | --- | --- |
| `--beta` | 1e-5 | Propagation decay β |
| `--tau` | ≈ 6.3677 × 10⁶ | Half-life τ in seconds, Φ(t) = 2^(−t/τ) |
| `--H` | 1e-3 | Detection threshold H |
| `--M` | 32 | Storage budget M in KB (1,024 bytes), powers of two through 1,024 |
| `--d` | 4 | Slots per EdgeTKC bucket |
| `--L` | 16 | Maximum number of cuckoo steps |
| `--seed` | 7101 | Seed for one run. Use 7101, 7102 and 7103 for three runs. |

Each of A₁ and A₂ has wₐ buckets. At 32 KB, wₐ = 256 and Q = 2wₐd = 2,048
slots of 16 bytes each. The baselines allocate two thirds of M to counters
and one third to candidates and their indexes, rounding down to fit.
At 32 KB the Count-Min Sketch (TAS-TKC, ATAS-TKC) and Count Sketch
(TAS-PFAH) have 682 columns and 4 rows. Detection scans the maintained
candidates. TAS-TKC reads their current Count-Min estimates.
