#!/usr/bin/env bash
# From the repository root. Never overwrite a supplied certificate.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
scratch=$(mktemp -d)
trap 'python3 -c "import shutil,sys;shutil.rmtree(sys.argv[1])" "$scratch"' EXIT
cp -R scripts data figures "$scratch/"
cd "$scratch"
mkdir tmp
export TMPDIR="$PWD/tmp"
s=scripts/sharp_asymptotics
t=scripts/tightened_bounds
r=scripts/evaluation_ambiguity_review
d=data/processed
echo "Checking the one-audit value function, including slopes 3/4 and 1"
# Instrument the M217 forward run without changing its arithmetic.
sed '/cout<<n<<","<<a/i\        cerr<<n<<","<<lo[3*D/(4*step)]<<","<<hi[3*D/(4*step)]<<","<<lo[D/step]<<","<<hi[D/step]<<"\\n";' "$t/linked.cpp" > tmp/grid.cpp
cp tmp/grid.cpp "$t/linked.cpp"
cp "$d/evaluation-ambiguity-review/linked_intervals.csv" tmp/reference.csv
bash "$r/linked_base.sh" 2>tmp/support.log || { tail tmp/support.log; exit 1; }
grep -E '^[0-9]+,[0-9]+,[0-9]+,[0-9]+,[0-9]+$' tmp/support.log | head -n 1023 > tmp/check.csv || test "$(wc -l <tmp/check.csv)" = 1023
python3 scripts/m221/decisions.py tmp tmp/check.csv
python3 scripts/m221/frontier.py
for f in support decision; do cmp tmp/$f.csv "$d/m221/$f.csv"; done
python3 "$r/linked.py"
cmp tmp/reference.csv "$d/evaluation-ambiguity-review/linked_intervals.csv"
python3 "$r/audit_constant.py"
python3 "$r/joint_check.py"
echo "Checking price and ladder certificates"
for f in slack wins bonus; do g++ -O3 "$s/audit_$f.cpp" -o "tmp/$f"; done
tmp/slack
tmp/wins < "$d/sharp-asymptotics/win.csv"
tmp/bonus | PYTHONPATH="$s" python3 -c '
import sys,b_upper
assert [tuple(map(int,row.split())) for row in sys.stdin]==list(enumerate(b_upper.sequence()))[1:]
print("Verified 9000 bonus prices")'
python3 "$s/audit_separate.py"
python3 "$s/audit_rare.py"
PYTHONPATH="$t" python3 -c 'import audit_extra;print("Rotations",audit_extra.rotate())'
g++ -O3 "$t/audit_prices.cpp" -o tmp/prices
tmp/prices < "$d/tightened-bounds/prices.csv"
echo "Checking the 5000-step anchors"
g++ -O3 scripts/m153_finite.cpp -o tmp/finite
tmp/finite 5000 100 100 100 1275 1 13 5000 100 500 131 500 1 3 >tmp/computed.csv
sed -n '1p;5p;7p' "$d/multiple-harms/m153-tables/finite-prices.csv" >tmp/expected.csv
cmp tmp/expected.csv tmp/computed.csv
python3 scripts/m153_price_law.py --out tmp/finite-laws.csv
cmp tmp/finite-laws.csv "$d/multiple-harms/m153-tables/finite-laws.csv"
python3 -u scripts/m221/endpoints.py
echo "All numerical checks passed."
