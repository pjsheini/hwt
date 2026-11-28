#!/usr/bin/env bash
# Smoke tests: builds synthetic data, runs hwt and linscan, and checks that
#  - every hit reported by hwt is confirmed by the exact linscan result
#  - both tools agree exactly at radius 0 (exact matches)
#  - hwt gives identical results with 1 and 2 threads
#  - the original 10-query experiment still gives the original counts
# Usage: tests/run_tests.sh [BUILD_DIR]   (default: build)
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
bin="$(cd "${1:-$here/../build}" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

python3 "$here/make_test_data.py" "$tmp"
cd "$tmp"
gzip -k db/sampleB.fa

common=(-Q -d db/sampleA.fa -d db/sampleB.fa.gz -q genome.fa -n 4000 -r 6)
"$bin/hwt" "${common[@]}" -t 1 -o hwt1.tsv -p hwt1.per.tsv
"$bin/hwt" "${common[@]}" -t 2 -o hwt2.tsv -p hwt2.per.tsv
"$bin/linscan" "${common[@]}" -o lin.tsv -p lin.per.tsv

python3 - <<'EOF'
import csv, sys
def rows(p): return list(csv.DictReader(open(p), delimiter="\t"))
def table(p): return [l.split("\t") for l in open(p) if l[0].isdigit()]
h1, h2, l = rows("hwt1.per.tsv"), rows("hwt2.per.tsv"), rows("lin.per.tsv")
ok = True
if [r["min_radius"] for r in h1] != [r["min_radius"] for r in h2]:
    print("FAIL: hwt results differ between 1 and 2 threads"); ok = False
bad = sum(1 for a, b in zip(h1, l) if int(a["min_radius"]) >= 0
          and not 0 <= int(b["min_radius"]) <= int(a["min_radius"]))
if bad:
    print(f"FAIL: {bad} hwt hits not confirmed by linscan"); ok = False
th, tl = table("hwt1.tsv"), table("lin.tsv")
if th[0][1] != tl[0][1]:
    print(f"FAIL: exact-match counts differ (hwt {th[0][1]}, linscan {tl[0][1]})"); ok = False
print("radius\thwt\tlinscan")
for a, b in zip(th, tl): print(f"{a[0]}\t{a[1]}\t{b[1]}")
sys.exit(0 if ok else 1)
EOF

# Regression: the first 10 query k-mers of the original experiment
# (first read pair, forward + reverse complement, skipping base 0).
python3 - <<'EOF'
l1 = open("q_1.fq").read().split("\n")[1]; l2 = open("q_2.fq").read().split("\n")[1]
frag = l1 + l2; rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
out, i = [], 1
while len(out) < 10:
    s = frag[i:i + 32]
    if set(s) <= set("ACGT"): out += [s, rc(s)]
    i += 1
open("orig_queries.fa", "w").write("".join(f">q{j}\n{s}\n" for j, s in enumerate(out[:10])))
EOF
got=$("$bin/hwt" -Q -d db/sampleA.fa -d db/sampleB.fa -q orig_queries.fa -r 9 | awk 'NR>2{printf "%s ", $2}')
want="0 0 0 3 3 6 6 6 6 6 "
if [[ "$got" != "$want" ]]; then
    echo "FAIL: original experiment gave '$got', expected '$want'"; exit 1
fi
echo "All tests passed."
