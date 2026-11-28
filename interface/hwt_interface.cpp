// hwt: find query k-mers in a database of reads using a Hamming Weight Tree.
//
// Example:
//   hwt -d bat_sample1.fa -d bat_sample2.fq.gz -q RaTG13.fa -r 9 -o summary.tsv
//
// The tree-building and search logic is the original research code
// (node.cpp, SearchNode.h); this file adds input handling and reporting.

#include <omp.h>

#include <cstdio>
#include <vector>

#include "SearchNode.h"
#include "bitops.h"
#include "node.h"
#include "tool_common.h"

int Node::B_over_8;
uint8_t* Node::dbcode;

int main(int argc, char** argv) {
    Options opt = parse_options(argc, argv, "hwt", true);
    Inputs in = load_inputs(opt);

    const int B = 4 * opt.k;  // bits per code
    const int B_over_8 = B / 8;
    // Expanding a node at depth d splits its code into 2^(d+1) chunks, which
    // must not be smaller than one bit.
    int log2B = 0;
    while ((1 << (log2B + 1)) <= B) log2B++;
    int max_lvl = opt.max_depth;
    if (max_lvl > log2B + 1) max_lvl = log2B + 1;

    // ---- build the tree (same procedure as the original) ----
    double t0 = now_seconds();
    if (!opt.quiet) fprintf(stderr, "Building tree (capacity %d, max depth %d)\n", opt.capacity, max_lvl);
    uint8_t* codes_db = in.db.data();
    Node* root_node = new Node(-1, NULL);
    root_node->isleaf = false;
    Node::B_over_8 = B_over_8;
    Node::dbcode = codes_db;
    int max_tree_lvl = 0;
    uint64_t expansions = 0;
    std::vector<uint8_t> subnorms(pow2(max_lvl + 1));
    for (uint64_t i = 0; i < in.n_db; i++) {
        int tree_lvl = 0;
        uint8_t* ccode = codes_db + i * B_over_8;
        Node* curr_node = root_node;
        while (true) {
            if (curr_node->isleaf) {
                curr_node->push_to_node(ccode, i);
                if (curr_node->size == opt.capacity && tree_lvl < max_lvl) {
                    curr_node->expand();
                    expansions++;
                }
                break;
            }
            norm_chunks(subnorms.data(), tree_lvl, ccode, B_over_8);
            curr_node = curr_node->find_the_child(ccode, subnorms.data());
            tree_lvl++;
        }
        if (tree_lvl > max_tree_lvl) max_tree_lvl = tree_lvl;
    }
    double build_s = now_seconds() - t0;
    if (!opt.quiet)
        fprintf(stderr, "  depth %d, %llu splits, %.2fs, peak memory %.1f MB\n", max_tree_lvl,
                (unsigned long long)expansions, build_s, peak_rss_mb());

    // ---- search ----
    // Each query stops as soon as its closest match is known exactly, so one
    // pass gives the smallest number of mismatches for every query k-mer.
    const size_t nq = in.query_kmers.size();
    std::vector<int> found(nq, -1);
    std::vector<uint64_t> comparisons(nq, 0);
    if (!opt.quiet) fprintf(stderr, "Searching %zu k-mers up to radius %d\n", nq, opt.max_radius);
    t0 = now_seconds();
#pragma omp parallel
    {
        // Each thread has its own search state; the tree is only read.
        // Tree radii are in weighted-norm units: to be sure of every match with
        // up to max_radius mismatching bases we search to MAX_WEIGHT_STEP times that.
        // (--approx keeps the original, faster rule of searching only to max_radius.)
        int levels = (opt.approx ? 1 : MAX_WEIGHT_STEP) * opt.max_radius + 1;
        SearchNode* sn = new SearchNode(codes_db, B_over_8, max_tree_lvl, levels, 10, root_node, 1);
        sn->max_mismatch = opt.max_radius;
        sn->approx = opt.approx;
        sn->expand_all = !opt.approx;  // fastest strategy for each mode (measured)
#pragma omp for schedule(dynamic, 16)
        for (size_t i = 0; i < nq; i++) {
            sn->setQuery(in.query_codes.data() + i * B_over_8);
            sn->HNN_search();
            found[i] = sn->found_radius;
            comparisons[i] = sn->num_compare;
        }
        delete sn;
    }
    double search_s = now_seconds() - t0;
    uint64_t total_cmp = 0;
    for (auto c : comparisons) total_cmp += c;
    if (!opt.quiet)
        fprintf(stderr, "  %.2fs, %llu code comparisons (%.1f per query), peak memory %.1f MB\n",
                search_s, (unsigned long long)total_cmp, (double)total_cmp / nq, peak_rss_mb());

    write_results(opt, in, found, opt.approx ? "hwt-approx" : "hwt", search_s, &comparisons);
    delete root_node;
    return 0;
}
