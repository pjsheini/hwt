#ifndef TOOL_COMMON_H_
#define TOOL_COMMON_H_

#include <cstdint>
#include <string>
#include <vector>

#include "kmer_io.h"

struct Options {
    std::vector<std::string> db_files;
    std::vector<std::string> query_files;
    int k = 32;
    int max_radius = 9;
    uint64_t max_queries = 0;  // 0 = all
    int threads = 0;           // 0 = OpenMP default
    std::string out_file;      // summary TSV, "" = stdout
    std::string per_kmer_file; // optional per-k-mer TSV
    bool quiet = false;
    // HWT-only
    int capacity = 5;
    int max_depth = 10;
    bool approx = false;
};

// Parses argv. `hwt` enables the tree-specific options. Exits on bad input.
Options parse_options(int argc, char** argv, const char* prog, bool hwt);

double now_seconds();
double peak_rss_mb();

// Loaded inputs shared by both tools.
struct Inputs {
    std::vector<uint8_t> db;  // N * code_bytes(k)
    uint64_t n_db = 0;
    std::vector<SeqRecord> query_records;
    std::vector<QueryKmer> query_kmers;
    std::vector<uint8_t> query_codes;
};

Inputs load_inputs(const Options& opt);

// Writes the summary table (cumulative hits per radius) and, if requested,
// the per-k-mer table. found_radius[i] is -1 when k-mer i was not found.
void write_results(const Options& opt, const Inputs& in, const std::vector<int>& found_radius,
                   const char* method, double search_seconds,
                   const std::vector<uint64_t>* comparisons = nullptr);

#endif
