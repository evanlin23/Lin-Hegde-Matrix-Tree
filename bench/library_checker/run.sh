#!/usr/bin/env bash
# Benchmark on Library Checker's "Range Affine Range Sum" with its official tests.
#
# Fetches the problem's generators and reference solution
# (github.com/yosupo06/library-checker-problems) and the AtCoder Library
# (github.com/atcoder/ac-library) into .cache/, builds the generators, the
# reference and our three solutions, generates the 19 official tests (seeds as
# listed in the problem's info.toml), checks every solution against the
# reference, then times the large tests pinned to one CPU core.
#
# Usage: bench/library_checker/run.sh        (REPS=15 by default; CPU=2 to pick the core)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
CACHE="$HERE/.cache"
mkdir -p "$CACHE"
cd "$CACHE"
if [ ! -d lcp ]; then
  git clone -q --depth 1 --filter=blob:none --sparse https://github.com/yosupo06/library-checker-problems lcp
  git -C lcp sparse-checkout set data_structure/range_affine_range_sum common
fi
[ -d acl ] || git clone -q --depth 1 https://github.com/atcoder/ac-library acl
P="$CACHE/lcp/data_structure/range_affine_range_sum"
# The problem's build script normally generates params.h from info.toml.
printf '#pragma once\nconstexpr int N_AND_Q_MAX = 500000;\nconstexpr int MOD = 998244353;\n' > "$P/params.h"
mkdir -p build tests
for g in small_random small random max_random; do
  g++ -O2 -std=c++17 -I"$CACHE/lcp/common" -o "build/gen_$g" "$P/gen/$g.cpp"
done
g++ -O2 -std=c++17 -o build/correct "$P/sol/correct.cpp"
g++ -O2 -std=c++17 -I"$CACHE/acl" -o build/acl_sum "$HERE/acl_sum.cpp"
g++ -O2 -std=c++17 -o build/seg_sum "$HERE/seg_sum.cpp"
g++ -O2 -std=c++17 -o build/lh_sum "$HERE/lh_sum.cpp"

cp "$P/gen/example_00.in" tests/example_00.in
for i in 0 1; do build/gen_small_random $i > tests/small_random_0$i.in; done
for i in $(seq 0 9); do build/gen_small $i > tests/small_0$i.in; done
for i in 0 1 2; do build/gen_random $i > tests/random_0$i.in; build/gen_max_random $i > tests/max_random_0$i.in; done

fail=0
for f in tests/*.in; do
  build/correct < "$f" > "${f%.in}.ans"
  for s in acl_sum seg_sum lh_sum; do
    build/$s < "$f" 2>/dev/null | cmp -s - "${f%.in}.ans" || { echo "WRONG: $s on $f"; fail=1; }
  done
done
[ $fail = 0 ] && echo "all 3 solutions match the reference on all $(ls tests/*.in | wc -l) official tests"
[ $fail = 0 ] || exit 1

cd build
python3 "$HERE/timeit.py" ../tests/random_0{0,1,2}.in ../tests/max_random_0{0,1,2}.in
