// linscan: brute-force baseline for hwt. Compares every query k-mer with every
// database k-mer and reports the exact smallest number of mismatching bases.
//
// Example:
//   linscan -d bat_sample1.fa -q RaTG13.fa -r 9 -o linscan_summary.tsv
//
// Takes the same options and writes the same tables as hwt, so per-k-mer
// outputs can be joined to measure the tree's recall and speed-up.

#include <omp.h>

#include <algorithm>
#include <cstdio>
#include <vector>

#include "types.h"
#include "linscan.h"
#include "tool_common.h"

int main(int argc, char** argv) {
    Options opt = parse_options(argc, argv, "linscan", false);
    Inputs in = load_inputs(opt);

    const int B = 4 * opt.k;
    const int B_over_8 = B / 8;
    const uint64_t N = in.n_db;
    if (N > 0x7fffffffULL) {
        fprintf(stderr, "error: database too large for linscan (%llu k-mers)\n", (unsigned long long)N);
        return 1;
    }

    // linscan_query walks the database through a linked list of indices.
    std::vector<linked_list> order(N);
    for (uint64_t i = 0; i < N; i++) {
        order[i].index = i;
        order[i].next = i + 1 < N ? &order[i + 1] : nullptr;
    }

    const size_t nq = in.query_kmers.size();
    std::vector<int> found(nq, -1);
    if (!opt.quiet)
        fprintf(stderr, "Scanning %zu queries x %llu database k-mers\n", nq, (unsigned long long)N);
    double t0 = now_seconds();
    const size_t chunk = 64;
#pragma omp parallel
    {
        std::vector<UINT32> counter((B + 1) * chunk);
        std::vector<UINT32> res(chunk);
#pragma omp for schedule(dynamic, 1)
        for (size_t start = 0; start < nq; start += chunk) {
            UINT32 n = (UINT32)std::min(chunk, nq - start);
            linscan_query(counter.data(), res.data(), in.db.data(),
                          in.query_codes.data() + start * B_over_8, (int)N, n, B, 1, B_over_8,
                          B_over_8, order.data());
            for (UINT32 q = 0; q < n; q++) {
                const UINT32* hist = counter.data() + (size_t)q * (B + 1);
                int h = 0;
                while (h <= B && hist[h] == 0) h++;
                // Each mismatching base flips exactly 2 bits of the one-hot code.
                int mismatches = h / 2;
                found[start + q] = mismatches <= opt.max_radius ? mismatches : -1;
            }
        }
    }
    double search_s = now_seconds() - t0;
    if (!opt.quiet)
        fprintf(stderr, "  %.2fs, %llu code comparisons, peak memory %.1f MB\n", search_s,
                (unsigned long long)(N * nq), peak_rss_mb());

    write_results(opt, in, found, "linscan", search_s);
    return 0;
}
