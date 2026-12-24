#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
mkdir -p build
(cd build && cmake -DCMAKE_BUILD_TYPE=Release ..)
cmake --build build
for method in EdgeTKC TAS-TKC ATAS-TKC TAS-PFAH; do
    echo "$method"
    ./build/EdgeTKC data/demo.txt "$method" --beta 0.5 --tau 1 --H 0.3
done
