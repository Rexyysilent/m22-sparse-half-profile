#!/bin/sh
# Compare both executables against the recorded outputs in a fresh directory.
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d "${TMPDIR:-/tmp}/m22.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
trap 'exit 1' HUP INT TERM

echo 'Checking the design, witnesses, lower bounds and equality cases...'
python3 verify_m22.py > "$work/python.txt"
diff -u results/python.txt "$work/python.txt"
echo 'Python output matches.'

echo 'Building the separate count over all 22 stars...'
if [ "${OPENMP:-0}" = 1 ]; then
    "${CXX:-g++}" -std=c++17 -O3 -fopenmp count_m22.cpp -o "$work/count_m22"
else
    "${CXX:-g++}" -std=c++17 -O3 count_m22.cpp -o "$work/count_m22"
fi
"$work/count_m22" > "$work/cpp.txt"
diff -u results/cpp.txt "$work/cpp.txt"
cat "$work/cpp.txt"
echo 'Both outputs match.'
