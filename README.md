# hwt: Hamming Weight Tree k-mer search for pathogen surveillance

CU project on genomic sequencing. `hwt` checks which k-mers of a query
sequence (for example a coronavirus genome such as RaTG13) occur, exactly or
with a few mismatches, in a large set of sequencing reads (for example the
unmapped reads of a bat faecal metagenome). It indexes the reads' k-mers in a
Hamming Weight Tree so that each query only has to be compared with a small
part of the database.

`linscan` is a brute-force baseline with the same inputs and outputs. It
compares every query k-mer with every database k-mer and gives the exact answer,
so it can be used to measure the tree's speed-up and recall.

## Build

Requirements: a C++17 compiler, CMake ≥ 3.10, OpenMP, and zlib.

```sh
# Debian/Ubuntu: sudo apt install build-essential cmake zlib1g-dev
cmake -S . -B build
cmake --build build -j
# binaries: build/hwt and build/linscan  (optional: cmake --install build)
```

## Usage

```sh
build/hwt -d bat_sample1.fa -d bat_sample2.fq.gz -q RaTG13.fa -r 9 \
          -o hwt_summary.tsv -p hwt_per_kmer.tsv

build/linscan -d bat_sample1.fa -d bat_sample2.fq.gz -q RaTG13.fa -r 9 \
              -o linscan_summary.tsv -p linscan_per_kmer.tsv
```

| Option | Meaning | Default |
|---|---|---|
| `-d, --db FILE` | database reads/sequences; repeat for several files | required |
| `-q, --query FILE` | query sequences; repeat for several files | required |
| `-k, --kmer INT` | k-mer length: 8, 16 or 32 | 32 |
| `-r, --max-radius INT` | largest radius (mismatching bases) to search | 9 |
| `-n, --max-queries INT` | only use the first INT query k-mers | all |
| `-t, --threads INT` | worker threads | all cores |
| `-c, --capacity INT` | *(hwt)* leaf size that triggers a split | 5 |
| `-L, --max-depth INT` | *(hwt)* maximum tree depth (capped at log2(4k)+1) | 10 |
| `-o, --out FILE` | summary table | stdout |
| `-p, --per-kmer FILE` | one row per query k-mer | off |
| `-Q, --quiet` | no progress messages | |

Inputs can be FASTA (single- or multi-line) or FASTQ, plain or gzip-compressed.
Lower-case bases are accepted. Every k-mer that contains a character other than
A/C/G/T is skipped. The database holds every k-mer of every read plus its
reverse complement, with duplicates removed. Queries use every forward-strand
k-mer of every query record; the reverse strand is already in the database.

### Output

The summary (`-o`) gives, for each radius, how many query k-mers were found
within that radius. The counts are cumulative:

```
# method=hwt k=32 db_kmers=394608 query_kmers=19969 search_seconds=6.010
radius	kmers_found	kmers_total	fraction_found
0	4556	19969	0.228154
1	7857	19969	0.393460
...
```

The per-k-mer table (`-p`) lists `record`, `pos` (0-based), `kmer`, and
`min_radius`, which is the smallest radius at which the k-mer was found, or -1.
For `hwt` it also gives the number of code comparisons. The rows line up between
the two tools, so they can be compared directly.

## How it works

* **Encoding:** each base becomes 4 one-hot bits (A=1000, C=0100, T=0010,
  G=0001), so a 32-mer is a 128-bit code. Every mismatching base changes exactly
  2 bits.
* **Tree** (`src/node.cpp`): codes are inserted in sorted order. A node at depth
  *d* groups codes by the weights of their 2^*d* chunks. A leaf that reaches
  `capacity` codes splits into children at the next level, until `max-depth`.
* **Search** (`include/SearchNode.h`): for radius 0, 1, 2, … it visits the
  nodes whose lower-bound distance to the query equals that radius. In each
  visited leaf it checks the closest code. A query counts as found at radius *r*
  if that code has at most *r* mismatching bases. Each query stops at the first
  radius with a hit. This gives the same per-radius counts as the original
  experiment, which ran a separate search for every radius.

### Accuracy note

On the synthetic test data, every hit reported by `hwt` is a real match.
However, `hwt` finds fewer k-mers than `linscan` at radius ≥ 1. It agrees
exactly at radius 0. Two likely causes:

1. The chunk weights are position-weighted (`weight()` in `include/bitops.h`
   scores bits 1–4 instead of counting them). The r-solution enumeration in
   `check_r_solution` assumes plain popcounts, with even/odd parity.
2. A leaf is scanned only once, at the radius equal to its lower bound. A code in
   that leaf with more mismatches than that radius is never counted.

Use `linscan` and `tests/run_tests.sh` to measure recall when changing these.

## Tests

```sh
tests/run_tests.sh build
```

The script generates synthetic data (`tests/make_test_data.py`) and runs both
tools. It checks four things:

* every `hwt` hit is confirmed by `linscan`;
* the two tools agree at radius 0;
* results are identical with 1 and 2 threads;
* the original 10-query experiment reproduces its original counts.

## Notes on history

The original version (`main` before this change) had its data paths, k, radius
and query genome hard-coded in `interface/hwt_interface.cpp`. It linked HDF5 and
libpmemobj++ (Intel Optane persistent memory), but never called them; everything
ran in DRAM. Its `linscan` target referenced a missing
`interface/linscan_interface.cpp`. The original preprocessing code
(`src/Preprocessing.cpp`, with the alternative encodings that were explored) and
the HDF5 helpers (`src/loadVar.cpp`, `src/saveRes.cpp`) are kept for reference
but are no longer built.
