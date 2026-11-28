#include "tool_common.h"

#include <getopt.h>
#include <omp.h>
#include <sys/resource.h>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace {

void usage(const char* prog, bool hwt, FILE* out) {
    fprintf(out,
            "Usage: %s -d DB.fa [-d DB2.fq ...] -q QUERY.fa [-q ...] [options]\n"
            "\n"
            "%s\n"
            "\n"
            "Input (FASTA or FASTQ, plain or .gz; -d and -q can be repeated):\n"
            "  -d, --db FILE           reads/sequences to search in (e.g. a metagenome)\n"
            "  -q, --query FILE        sequences to look for (e.g. a pathogen genome or its reads)\n"
            "\n"
            "Search:\n"
            "  -k, --kmer INT          k-mer length: 8, 16 or 32 [32]\n"
            "  -r, --max-radius INT    largest radius (mismatching bases) to search [9]\n"
            "  -n, --max-queries INT   only use the first INT query k-mers [all]\n"
            "  -t, --threads INT       worker threads [all cores]\n",
            prog,
            hwt ? "Finds which query k-mers occur in the database within a given number of\n"
                  "mismatches, using a Hamming Weight Tree index."
                : "Brute-force baseline: compares every query k-mer with every database k-mer.\n"
                  "Same inputs and outputs as hwt, so the two can be compared directly.");
    if (hwt)
        fprintf(out,
                "  -c, --capacity INT      leaf size that triggers a split [5]\n"
                "  -L, --max-depth INT     maximum tree depth [10]\n"
                "  -a, --approx            faster, original search rule; may miss matches\n"
                "                          (every reported hit is still real)\n");
    fprintf(out,
            "\n"
            "Output:\n"
            "  -o, --out FILE          summary table (TSV) [stdout]\n"
            "  -p, --per-kmer FILE     also write one row per query k-mer (TSV)\n"
            "  -Q, --quiet             no progress messages on stderr\n"
            "  -h, --help              show this help\n");
}

long parse_int(const char* s, const char* what) {
    char* end;
    long v = strtol(s, &end, 10);
    if (*s == '\0' || *end != '\0' || v < 0) {
        fprintf(stderr, "error: %s must be a non-negative integer, got '%s'\n", what, s);
        exit(1);
    }
    return v;
}

}  // namespace

Options parse_options(int argc, char** argv, const char* prog, bool hwt) {
    Options o;
    static const struct option longopts[] = {
        {"db", required_argument, 0, 'd'},       {"query", required_argument, 0, 'q'},
        {"kmer", required_argument, 0, 'k'},     {"max-radius", required_argument, 0, 'r'},
        {"max-queries", required_argument, 0, 'n'}, {"threads", required_argument, 0, 't'},
        {"capacity", required_argument, 0, 'c'}, {"max-depth", required_argument, 0, 'L'},
        {"out", required_argument, 0, 'o'},      {"per-kmer", required_argument, 0, 'p'},
        {"quiet", no_argument, 0, 'Q'},          {"approx", no_argument, 0, 'a'},          {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}};
    const char* shortopts = hwt ? "d:q:k:r:n:t:c:L:o:p:aQh" : "d:q:k:r:n:t:o:p:Qh";
    int c;
    while ((c = getopt_long(argc, argv, shortopts, longopts, nullptr)) != -1) {
        switch (c) {
            case 'd': o.db_files.push_back(optarg); break;
            case 'q': o.query_files.push_back(optarg); break;
            case 'k': o.k = (int)parse_int(optarg, "-k"); break;
            case 'r': o.max_radius = (int)parse_int(optarg, "-r"); break;
            case 'n': o.max_queries = (uint64_t)parse_int(optarg, "-n"); break;
            case 't': o.threads = (int)parse_int(optarg, "-t"); break;
            case 'c':
                if (!hwt) goto bad;
                o.capacity = (int)parse_int(optarg, "-c");
                break;
            case 'L':
                if (!hwt) goto bad;
                o.max_depth = (int)parse_int(optarg, "-L");
                break;
            case 'a':
                if (!hwt) goto bad;
                o.approx = true;
                break;
            case 'o': o.out_file = optarg; break;
            case 'p': o.per_kmer_file = optarg; break;
            case 'Q': o.quiet = true; break;
            case 'h': usage(prog, hwt, stdout); exit(0);
            default:
            bad:
                usage(prog, hwt, stderr);
                exit(1);
        }
    }
    if (optind < argc) {
        fprintf(stderr, "error: unexpected argument '%s'\n", argv[optind]);
        exit(1);
    }
    if (o.db_files.empty() || o.query_files.empty()) {
        usage(prog, hwt, stderr);
        fprintf(stderr, "\nerror: at least one -d and one -q file are required\n");
        exit(1);
    }
    // The tree needs the code length in bytes to be a power of two (chunking),
    // and per-node weights must fit in 8 bits.
    if (o.k != 8 && o.k != 16 && o.k != 32) {
        fprintf(stderr, "error: -k must be 8, 16 or 32\n");
        exit(1);
    }
    if (o.max_radius > o.k) o.max_radius = o.k;
    if (hwt) {
        if (o.capacity < 1) { fprintf(stderr, "error: -c must be at least 1\n"); exit(1); }
        if (o.max_depth < 1) { fprintf(stderr, "error: -L must be at least 1\n"); exit(1); }
        // The tree searches to 3x the radius in its own units, and its internal
        // tables support up to 49 of those.
        if (o.max_radius > 16) {
            fprintf(stderr, "note: hwt supports -r up to 16; using 16\n");
            o.max_radius = 16;
        }
    }
    if (o.threads > 0) omp_set_num_threads(o.threads);
    return o;
}

double now_seconds() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

double peak_rss_mb() {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_maxrss / 1024.0;  // Linux reports KiB
}

Inputs load_inputs(const Options& opt) {
    Inputs in;
    double t0 = now_seconds();
    if (!opt.quiet) fprintf(stderr, "Reading database (k=%d)\n", opt.k);
    uint64_t n_records = 0;
    in.db = build_database(opt.db_files, opt.k, in.n_db, n_records, !opt.quiet);
    if (!opt.quiet)
        fprintf(stderr, "  %llu distinct k-mers (both strands) from %llu records, %.2fs\n",
                (unsigned long long)in.n_db, (unsigned long long)n_records, now_seconds() - t0);
    if (in.n_db == 0) {
        fprintf(stderr, "error: no valid %d-mers in the database files\n", opt.k);
        exit(1);
    }
    for (const auto& path : opt.query_files) {
        auto recs = read_sequences(path);
        in.query_records.insert(in.query_records.end(), recs.begin(), recs.end());
    }
    collect_queries(in.query_records, opt.k, opt.max_queries, in.query_kmers, in.query_codes);
    if (!opt.quiet)
        fprintf(stderr, "Queries: %zu k-mers from %zu records\n", in.query_kmers.size(),
                in.query_records.size());
    if (in.query_kmers.empty()) {
        fprintf(stderr, "error: no valid %d-mers in the query files\n", opt.k);
        exit(1);
    }
    return in;
}

void write_results(const Options& opt, const Inputs& in, const std::vector<int>& found_radius,
                   const char* method, double search_seconds,
                   const std::vector<uint64_t>* comparisons) {
    const size_t nq = in.query_kmers.size();
    std::vector<uint64_t> at(opt.max_radius + 1, 0);
    for (int r : found_radius)
        if (r >= 0 && r <= opt.max_radius) at[r]++;

    FILE* out = stdout;
    if (!opt.out_file.empty()) {
        out = fopen(opt.out_file.c_str(), "w");
        if (!out) { perror(opt.out_file.c_str()); exit(1); }
    }
    fprintf(out, "# method=%s k=%d db_kmers=%llu query_kmers=%zu search_seconds=%.3f\n", method,
            opt.k, (unsigned long long)in.n_db, nq, search_seconds);
    fprintf(out, "radius\tkmers_found\tkmers_total\tfraction_found\n");
    uint64_t cum = 0;
    for (int r = 0; r <= opt.max_radius; r++) {
        cum += at[r];
        fprintf(out, "%d\t%llu\t%zu\t%.6f\n", r, (unsigned long long)cum, nq, (double)cum / nq);
    }
    if (out != stdout) fclose(out);

    if (!opt.per_kmer_file.empty()) {
        FILE* pk = fopen(opt.per_kmer_file.c_str(), "w");
        if (!pk) { perror(opt.per_kmer_file.c_str()); exit(1); }
        fprintf(pk, "record\tpos\tkmer\tmin_radius%s\n", comparisons ? "\tcomparisons" : "");
        for (size_t i = 0; i < nq; i++) {
            const QueryKmer& q = in.query_kmers[i];
            const SeqRecord& rec = in.query_records[q.record];
            fprintf(pk, "%s\t%u\t%.*s\t%d", rec.name.c_str(), q.pos, opt.k,
                    rec.seq.data() + q.pos, found_radius[i]);
            if (comparisons) fprintf(pk, "\t%llu", (unsigned long long)(*comparisons)[i]);
            fputc('\n', pk);
        }
        fclose(pk);
    }
}
