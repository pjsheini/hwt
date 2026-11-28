#!/usr/bin/env bash
# Smoke tests: builds synthetic data, runs hwt and linscan, and checks that
#  - hwt gives exactly the linscan answer for every query k-mer, for k=32 and k=16
#  - in --approx mode every hwt hit is confirmed by linscan
#  - hwt gives identical results with 1 and 2 threads
#  - --approx on the original 10-query experiment gives the original counts
# Usage: tests/run_tests.sh [BUILD_DIR]   (default: build)
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
bin="$(cd "${1:-$here/../build}" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

python3 "$here/make_test_data.py" "$tmp"
cd "$tmp"
gzip -k db/sampleB.fa

common=(-Q -d db/sampleA.fa -d db/sampleB.fa.gz -q genome.fa -n 2000 -r 3)
"$bin/hwt" "${common[@]}" -t 1 -o hwt1.tsv -p hwt1.per.tsv
"$bin/hwt" "${common[@]}" -t 2 -o hwt2.tsv -p hwt2.per.tsv
"$bin/hwt" "${common[@]}" -a -o hwta.tsv -p hwta.per.tsv
"$bin/linscan" "${common[@]}" -o lin.tsv -p lin.per.tsv
"$bin/hwt" "${common[@]}" -k 16 -p hwt16.per.tsv >/dev/null
"$bin/linscan" "${common[@]}" -k 16 -p lin16.per.tsv >/dev/null

python3 - <<'EOF'
import csv, sys
def rows(p): return list(csv.DictReader(open(p), delimiter="\t"))
def table(p): return [l.split("\t") for l in open(p) if l[0].isdigit()]
mr = lambda rs: [r["min_radius"] for r in rs]
h1, h2, ha, l = rows("hwt1.per.tsv"), rows("hwt2.per.tsv"), rows("hwta.per.tsv"), rows("lin.per.tsv")
ok = True
if mr(h1) != mr(h2):
    print("FAIL: hwt results differ between 1 and 2 threads"); ok = False
for name, a, b in [("k=32", h1, l), ("k=16", rows("hwt16.per.tsv"), rows("lin16.per.tsv"))]:
    diff = sum(x != y for x, y in zip(mr(a), mr(b)))
    if diff or len(a) != len(b):
        print(f"FAIL: hwt differs from linscan on {diff} k-mers ({name})"); ok = False
bad = sum(1 for a, b in zip(ha, l) if int(a["min_radius"]) >= 0
          and not 0 <= int(b["min_radius"]) <= int(a["min_radius"]))
if bad:
    print(f"FAIL: {bad} --approx hits not confirmed by linscan"); ok = False
th, ta, tl = table("hwt1.tsv"), table("hwta.tsv"), table("lin.tsv")
print("radius\thwt\thwt-approx\tlinscan")
for a, b, c in zip(th, ta, tl): print(f"{a[0]}\t{a[1]}\t{b[1]}\t{c[1]}")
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
got=$("$bin/hwt" -Q -a -d db/sampleA.fa -d db/sampleB.fa -q orig_queries.fa -r 9 | awk 'NR>2{printf "%s ", $2}')
want="0 0 0 3 3 6 6 6 6 6 "
if [[ "$got" != "$want" ]]; then
    echo "FAIL: original experiment gave '$got', expected '$want'"; exit 1
fi
echo "All tests passed."
