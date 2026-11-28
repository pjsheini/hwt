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
| `-r, --max-radius INT` | largest radius (mismatching bases) to search; hwt allows up to 16 | 9 |
| `-n, --max-queries INT` | only use the first INT query k-mers | all |
| `-t, --threads INT` | worker threads | all cores |
| `-c, --capacity INT` | *(hwt)* leaf size that triggers a split | 5 |
| `-L, --max-depth INT` | *(hwt)* maximum tree depth (capped at log2(4k)+1) | 10 |
| `-a, --approx` | *(hwt)* faster original search rule; may miss matches | off |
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
* **Search** (`include/SearchNode.h`): a node's lower bound is the L1 distance
  between its chunk weights and the query's. Nodes are processed in order of
  lower bound. Each visited node is expanded once, and each child is filed under
  its own lower bound. In each leaf, the true number of mismatching bases is
  computed for every code.
* **Exactness:** chunk weights are position-weighted: `weight()` scores a set bit
  1–4. So one mismatching base changes the lower bound by 0–3. A match with *m*
  mismatches is therefore always reached by tree radius 3*m*. Each query stops
  once its closest match so far is provably the closest. The result is exact, the
  same as `linscan`, which the tests check k-mer by k-mer.

### Speed and `--approx`

Exact search pays for the 3× radius. Against `linscan` on synthetic data, with
4,000 query 32-mers on 2 threads:

| database k-mers | radius 1 | radius 2 | radius 3 |
|---|---|---|---|
| 0.4 M | 3.3× faster | about equal | 2.4× slower |
| 5.2 M | 7.8× faster | 1.6× faster | |

The tree's lead grows with database size, because `linscan` time grows linearly
with it. For large metagenomes at small radii, use `hwt`. For large radii on
small databases, `linscan` can be quicker.

`--approx` keeps the original search rule. It searches only to tree radius *r*,
using the r-solution child enumeration, and stops at the first radius where a
leaf holds a code with at most that many mismatches. It is several times faster
than exact mode. Every hit it reports is real, but it misses many matches at
radius ≥ 1: on the test genome at radius 6 it found 92% of them, and at radius 1
only 68%. It reproduces the original experiment's numbers.

Two bugs in the original search were found and fixed along the way:

* After dropping a leaf from a radius list, the loop stopped processing that
  list, skipping the other nodes waiting at that radius.
* A leaf counted as a hit only if the code had at most *radius* mismatches. A
  leaf is scanned only once, at its lower-bound radius, so a closer-looking leaf
  holding a match with more mismatches than that was never counted. This was the
  main cause of the missed matches.

## Tests

```sh
tests/run_tests.sh build
```

The script generates synthetic data (`tests/make_test_data.py`) and runs both
tools. It checks four things:

* `hwt` gives the same answer as `linscan` for every query k-mer, at k = 32 and
  k = 16;
* every `--approx` hit is confirmed by `linscan`;
* results are identical with 1 and 2 threads;
* `--approx` on the original 10-query experiment reproduces its original counts.

## Notes on history

The original version (`main` before this change) had its data paths, k, radius
and query genome hard-coded in `interface/hwt_interface.cpp`. It linked HDF5 and
libpmemobj++ (Intel Optane persistent memory), but never called them; everything
ran in DRAM. Its `linscan` target referenced a missing
`interface/linscan_interface.cpp`. The original preprocessing code
(`src/Preprocessing.cpp`, with the alternative encodings that were explored) and
the HDF5 helpers (`src/loadVar.cpp`, `src/saveRes.cpp`) are kept for reference
but are no longer built.
