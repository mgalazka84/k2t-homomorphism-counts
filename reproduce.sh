#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tempdir=$(mktemp -d)
trap 'rm -rf "$tempdir"' EXIT
for stem in audit check_counts; do
  g++ -std=c++17 -O3 -Wall -Wextra -Werror "$stem.cpp" -o "$tempdir/$stem"
done
"$tempdir/audit" >"$tempdir/results.txt"
"$tempdir/check_counts" >"$tempdir/counts.txt"
python3 check_cut.py >"$tempdir/cut.txt"
python3 check_figures.py >"$tempdir/figures.txt"
python3 paths.py >"$tempdir/paths.txt"
for t in 3 4; do
  python3 make_targets.py "$t" "$tempdir/examples"
  for name in A B; do
    file=$(printf '%s_%s.col' "$name" "$t")
    diff -u "examples/$file" "$tempdir/examples/$file"
  done
done
python3 check_examples.py "$tempdir/examples" >"$tempdir/targets.txt"
for result in results counts cut figures paths targets; do
  diff -u "$result.txt" "$tempdir/$result.txt"
done
printf '%s\n' 'All checks passed. All outputs and four graph files agree.'
