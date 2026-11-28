#include "kmer_io.h"

#include <zlib.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <omp.h>

namespace {

[[noreturn]] void die(const std::string& msg) {
    fprintf(stderr, "error: %s\n", msg.c_str());
    exit(1);
}

// Reads one line (without the trailing \n or \r) from a gz/plain file.
bool read_line(gzFile f, std::string& line) {
    line.clear();
    char buf[1 << 16];
    while (true) {
        if (gzgets(f, buf, sizeof(buf)) == nullptr) return !line.empty();
        size_t len = strlen(buf);
        bool complete = len > 0 && buf[len - 1] == '\n';
        line.append(buf, complete ? len - 1 : len);
        if (complete) break;
    }
    if (!line.empty() && line.back() == '\r') line.pop_back();
    return true;
}

void to_upper(std::string& s) {
    for (char& c : s) c = (char)toupper((unsigned char)c);
}

int nib(char c) {  // position of the set bit inside the 4-bit group
    switch (c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'T': return 2;
        case 'G': return 3;
        default: return -1;
    }
}

template <int NB>
struct Code {
    uint8_t b[NB];
    bool operator<(const Code& o) const { return memcmp(b, o.b, NB) < 0; }
    bool operator==(const Code& o) const { return memcmp(b, o.b, NB) == 0; }
};

template <int NB>
void sort_unique(std::vector<uint8_t>& flat) {
    Code<NB>* begin = reinterpret_cast<Code<NB>*>(flat.data());
    Code<NB>* end = begin + flat.size() / NB;
    std::sort(begin, end);
    Code<NB>* last = std::unique(begin, end);
    flat.resize((size_t)(last - begin) * NB);
}

}  // namespace

std::vector<SeqRecord> read_sequences(const std::string& path) {
    gzFile f = gzopen(path.c_str(), "rb");
    if (!f) die("cannot open '" + path + "'");
    gzbuffer(f, 1 << 20);

    std::vector<SeqRecord> recs;
    std::string line;
    // skip leading blank lines and detect the format
    while (read_line(f, line) && line.empty()) {}
    if (line.empty()) { gzclose(f); return recs; }
    if (line[0] == '>') {
        recs.push_back({line.substr(1), ""});
        while (read_line(f, line)) {
            if (line.empty()) continue;
            if (line[0] == '>') recs.push_back({line.substr(1), ""});
            else recs.back().seq += line;
        }
    } else if (line[0] == '@') {
        std::string seq, plus, qual;
        do {
            if (line.empty()) continue;
            if (line[0] != '@') die("malformed FASTQ record in '" + path + "'");
            if (!read_line(f, seq) || !read_line(f, plus) || !read_line(f, qual))
                die("truncated FASTQ record in '" + path + "'");
            recs.push_back({line.substr(1), seq});
        } while (read_line(f, line));
    } else {
        die("'" + path + "' does not look like FASTA ('>') or FASTQ ('@')");
    }
    gzclose(f);
    for (auto& r : recs) {
        to_upper(r.seq);
        size_t sp = r.name.find_first_of(" \t");
        if (sp != std::string::npos) r.name.resize(sp);
    }
    return recs;
}

bool encode_kmer(const char* s, int k, uint8_t* out) {
    const int nb = code_bytes(k);
    memset(out, 0, nb);
    const int nbits = 4 * k;
    for (int p = 0; p < k; p++) {
        int j = nib(s[p]);
        if (j < 0) return false;
        int i = 4 * p + j;        // index in the original bit string
        int b = nbits - 1 - i;    // the original pushed the string in reverse
        out[b >> 3] |= (uint8_t)(1u << (b & 7));
    }
    return true;
}

void reverse_complement(const char* s, int k, char* out) {
    for (int i = 0; i < k; i++) {
        char c = s[k - 1 - i];
        out[i] = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : c;
    }
}

std::vector<uint8_t> build_database(const std::vector<std::string>& paths, int k,
                                    uint64_t& n_codes, uint64_t& n_records,
                                    bool verbose) {
    const int nb = code_bytes(k);
    std::vector<uint8_t> flat;
    n_records = 0;
    for (const auto& path : paths) {
        std::vector<SeqRecord> recs = read_sequences(path);
        n_records += recs.size();
        if (verbose) fprintf(stderr, "  %s: %zu records\n", path.c_str(), recs.size());
        int nthreads = omp_get_max_threads();
        std::vector<std::vector<uint8_t>> local(nthreads);
#pragma omp parallel
        {
            std::vector<uint8_t>& mine = local[omp_get_thread_num()];
            std::vector<char> rc(k);
            uint8_t code[64];
#pragma omp for schedule(dynamic, 64)
            for (size_t r = 0; r < recs.size(); r++) {
                const std::string& s = recs[r].seq;
                for (size_t p = 0; p + k <= s.size(); p++) {
                    if (!encode_kmer(s.data() + p, k, code)) continue;
                    mine.insert(mine.end(), code, code + nb);
                    reverse_complement(s.data() + p, k, rc.data());
                    encode_kmer(rc.data(), k, code);
                    mine.insert(mine.end(), code, code + nb);
                }
            }
        }
        for (auto& v : local) {
            flat.insert(flat.end(), v.begin(), v.end());
            std::vector<uint8_t>().swap(v);
        }
        // de-duplicate as we go to keep memory down across files
        switch (nb) {
            case 4: sort_unique<4>(flat); break;
            case 8: sort_unique<8>(flat); break;
            case 16: sort_unique<16>(flat); break;
            default: die("unsupported k");
        }
    }
    flat.shrink_to_fit();
    n_codes = flat.size() / nb;
    return flat;
}

void collect_queries(const std::vector<SeqRecord>& records, int k, uint64_t max_queries,
                     std::vector<QueryKmer>& kmers, std::vector<uint8_t>& codes) {
    const int nb = code_bytes(k);
    uint8_t code[64];
    for (size_t r = 0; r < records.size(); r++) {
        const std::string& s = records[r].seq;
        for (size_t p = 0; p + k <= s.size(); p++) {
            if (max_queries && kmers.size() >= max_queries) return;
            if (!encode_kmer(s.data() + p, k, code)) continue;
            kmers.push_back({(uint32_t)r, (uint32_t)p});
            codes.insert(codes.end(), code, code + nb);
        }
    }
}
