#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
rustc --edition=2021 --test "$root/study/finite-filtration/main.rs" -o "$tmp/test"
"$tmp/test"
rustc --edition=2021 -O "$root/study/finite-filtration/main.rs" -o "$tmp/finite-filtration"
cd "$tmp"
fixture="$root/study/finite-filtration/fixtures/delayed-triangle.txt"
sphere="$root/study/finite-filtration/fixtures/sphere.txt"
test "$(./finite-filtration rank 0 0 0 < "$fixture")" = 4
test "$(./finite-filtration rank 0 0 3 < "$fixture")" = 1
test "$(./finite-filtration rank 1 2 3 < "$fixture")" = 1
test "$(./finite-filtration rank 1 2 4 < "$fixture")" = 0
printf 'birth\tdeath\tmultiplicity\n-1\tinf\t1\n0\t1\t2\n0\t3\t1\n' > expected
./finite-filtration barcode 0 < "$fixture" > actual
cmp expected actual
printf 'birth\tdeath\tmultiplicity\n2\t4\t1\n' > expected
./finite-filtration barcode 1 < "$fixture" > actual
cmp expected actual
printf 'birth\tdeath\tmultiplicity\n3\tinf\t1\n' > expected
./finite-filtration barcode 2 < "$sphere" > actual
cmp expected actual
./finite-filtration table 1 < "$fixture" > table.tsv
python3 - <<'PY'
import csv
with open("table.tsv") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
assert len(rows) == 21
for row in rows:
    s,t,r = map(int,(row["source"],row["target"],row["rank"]))
    assert r == int(2 <= s <= t < 4)
PY
if printf '0 1 2\n' | ./finite-filtration barcode 1 > invalid 2>/dev/null; then
    exit 1
fi
test ! -s invalid
if ./finite-filtration rank 1 4 2 < "$fixture" > invalid 2>/dev/null; then
    exit 1
fi
test ! -s invalid
echo "verified native standalone filtration CLI, full rank table, three barcodes, invalid input isolation"
