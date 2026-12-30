#!/bin/bash
# Run from repository root. Use unchanged M217 refinements in a temporary directory.
set -eu
src=scripts/tightened_bounds
tmp=$(mktemp -d)
trap 'rm -f "$tmp"/{linked,audit,linked.cpp,audit.cpp,baseline.csv} && rmdir "$tmp"' EXIT
sed 's/D=1000000, step=500, last=16/D=2000000, step=100, last=6/' "$src/linked.cpp" > "$tmp/linked.cpp"
sed 's/units = 1000000, step = 500, end = 16/units = 2000000, step = 100, end = 6/;s/15\*units/5*units/' "$src/audit_linked.cpp" > "$tmp/audit.cpp"
g++ -O3 "$tmp/linked.cpp" -o "$tmp/linked"
g++ -O3 "$tmp/audit.cpp" -o "$tmp/audit"
"$tmp/linked" > "$tmp/baseline.csv"
cmp "$tmp/baseline.csv" data/processed/sharp-asymptotics/linked.csv
"$tmp/audit" < "$tmp/baseline.csv"
# Out-of-sample recurrence vs chain bracket. No baseline is modified.
sed 's/D=1000000, step=500, last=16/D=100000, step=25, last=10/;s/n<=1024/n<=16384/' "$src/linked.cpp" > "$tmp/linked.cpp"
g++ -O3 "$tmp/linked.cpp" -o "$tmp/linked"
"$tmp/linked" > "$tmp/baseline.csv"
awk -F, 'NR==1 || $1==2048 || $1==4096 || $1==8192 || $1==16384' "$tmp/baseline.csv" > data/processed/evaluation-ambiguity-review/linked_holdout.csv
