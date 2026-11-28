#ifndef KMER_IO_H_
#define KMER_IO_H_

#include <cstdint>
#include <string>
#include <vector>

// A sequence record read from a FASTA or FASTQ file.
struct SeqRecord {
    std::string name;
    std::string seq;  // upper-cased; may contain non-ACGT characters
};

// One query k-mer: where it came from and its binary code.
struct QueryKmer {
    uint32_t record;  // index into the query record list
    uint32_t pos;     // 0-based start position in the record
};

// Reads every record of a FASTA (multi-line allowed) or FASTQ file.
// Plain text or gzip-compressed (.gz). Exits with a message on error.
std::vector<SeqRecord> read_sequences(const std::string& path);

// Number of bytes in the binary code of a k-mer (4 bits per base).
inline int code_bytes(int k) { return k / 2; }

// One-hot encodes a k-mer (A=1000, C=0100, T=0010, G=0001, read left to right)
// into `out` (code_bytes(k) bytes). The bit layout is identical to the original
// OHEncoding + boost::to_block_range pipeline. Returns false if the k-mer
// contains a character other than A, C, G or T.
bool encode_kmer(const char* s, int k, uint8_t* out);

void reverse_complement(const char* s, int k, char* out);

// Builds the reference database: every valid k-mer of every record in `paths`
// plus its reverse complement, de-duplicated and sorted (memcmp order).
// Returns a flat array of N * code_bytes(k) bytes and sets n_codes.
std::vector<uint8_t> build_database(const std::vector<std::string>& paths, int k,
                                    uint64_t& n_codes, uint64_t& n_records,
                                    bool verbose = true);

// Collects the valid k-mers of the query records (forward strand only; the
// database already holds both strands). Stops after max_queries if > 0.
void collect_queries(const std::vector<SeqRecord>& records, int k, uint64_t max_queries,
                     std::vector<QueryKmer>& kmers, std::vector<uint8_t>& codes);

#endif
