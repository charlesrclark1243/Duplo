// parent_ani.cpp
// All-pairs founder ANI (unbounded edlib), OpenMP-parallel.
//
// Similarity = 1 - editDistance/max(len)  (indel-aware edit-distance identity),
// taken straight from edlib's editDistance -- no CIGAR / alignment-path parsing,
// and DISTANCE mode skips the traceback (~2.6x faster than PATH). editDistance
// includes indels, so partial-overlap "threading" no longer scores ~1.0.
// Each result is freed immediately, so there is no leak and no need to recycle
// processes (unlike the Python/edlib binding). Sequences are shared across
// threads; per-thread histograms + bounded "lowest pairs" heaps are merged at end.
//
// Outputs:
//   <prefix>_hist.tsv          bin_left <tab> count   (full ANI distribution)
//   <prefix>_lowest_pairs.tsv  founder_a ftype_a founder_b ftype_b ani (ascending)
// With -M <matrix.tsv>, instead writes the full lower-triangular matrix (row i = ANI to
// founders 0..i-1) plus <matrix.tsv>.ids -- the input to build_u8_matrix.py.
//
// Build:  make            (in this directory; uses the vendored edlib in cpp/vendor)
// Run:    ./parent_ani -f founders.fa -t founders.tsv -p 20 -o founder_ani
//         ./parent_ani -f founders.fa -t founders.tsv -p 20 -o founder_ani -M $DATA/founder_ani_matrix.tsv

#include <edlib.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cctype>
#include <string>
#include <vector>
#include <queue>
#include <algorithm>
#include <unordered_map>
#include <fstream>
#include <sstream>
#include <getopt.h>
#include <omp.h>

struct Pair { float ani; int i; int j; };
// max-heap by ani: top() is the LARGEST retained -> pop it to keep the smallest
struct PairLess { bool operator()(const Pair& a, const Pair& b) const { return a.ani < b.ani; } };
using MinKeepHeap = std::priority_queue<Pair, std::vector<Pair>, PairLess>;

static EdlibAlignConfig CFG;

// Edit-distance identity (indel-aware). No CIGAR / alignment-path parsing: we use
// edlib's editDistance directly. editDistance = mismatches + insertions + deletions,
// so indels ARE in the numerator here (unlike matches/(matches+mismatches)), and the
// max-length denominator penalizes length disparity. DISTANCE mode skips the
// traceback -> ~2.6x faster than PATH mode.
static inline double ani_of(const std::string& a, const std::string& b) {
    EdlibAlignResult r = edlibAlign(a.data(), (int)a.size(),
                                    b.data(), (int)b.size(), CFG);
    double id = 0.0;
    if (r.status == EDLIB_STATUS_OK && r.editDistance >= 0) {
        size_t L = a.size() > b.size() ? a.size() : b.size();
        if (L) {
            id = 1.0 - (double)r.editDistance / (double)L;
            if (id < 0.0) id = 0.0;   // defensive only: NW edit distance <= max(len)
        }
    }
    edlibFreeAlignResult(r);
    return id;
}

// An unreadable input must fail the run, not produce a "successful" empty matrix.
static void die(const char* fmt, const std::string& arg) {
    fprintf(stderr, "error: "); fprintf(stderr, fmt, arg.c_str()); fprintf(stderr, "\n");
    exit(1);
}

static void load_founders(const std::string& fa, const std::string& tsv,
                          std::vector<std::string>& ids,
                          std::vector<std::string>& seqs,
                          std::vector<std::string>& ftype) {
    std::ifstream f(fa);
    if (!f) die("cannot open founders FASTA %s", fa);
    std::string line, cur, buf;
    size_t dropped = 0;
    // Uppercase (fixes soft-masking/case-sensitivity) and drop >50% N founders
    // (all-N garbage that otherwise piles at the bottom of the distribution).
    auto flush = [&](const std::string& id, std::string s) {
        if (id.empty()) return;
        for (char& c : s) c = (char)std::toupper((unsigned char)c);
        size_t nN = 0; for (char c : s) if (c == 'N') ++nN;
        if (!s.empty() && (double)nN / s.size() > 0.5) { ++dropped; return; }
        ids.push_back(id); seqs.push_back(std::move(s));
    };
    while (std::getline(f, line)) {
        if (!line.empty() && line[0] == '>') {
            flush(cur, buf);
            std::istringstream iss(line.substr(1)); iss >> cur; buf.clear();
        } else {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            buf += line;
        }
    }
    flush(cur, buf);
    fprintf(stderr, "loaded %zu founders (dropped %zu >50%%-N founders; sequences uppercased)\n",
            ids.size(), dropped);
    if (ids.size() < 2) die("fewer than 2 usable founders in %s", fa);

    std::unordered_map<std::string, std::string> ft;
    if (!tsv.empty()) {
        std::ifstream t(tsv);
        if (!t) die("cannot open founder TSV %s", tsv);
        std::string hdr; std::getline(t, hdr);
        // find founder_id / ftype columns
        std::vector<std::string> cols; std::stringstream hs(hdr); std::string c;
        while (std::getline(hs, c, '\t')) cols.push_back(c);
        int fi = -1, ti = -1;
        for (int k = 0; k < (int)cols.size(); ++k) {
            if (cols[k] == "founder_id") fi = k;
            else if (cols[k] == "ftype") ti = k;
        }
        if (fi < 0 || ti < 0) die("%s lacks a founder_id or ftype column", tsv);
        while (std::getline(t, line)) {
            std::stringstream ls(line); std::vector<std::string> v; std::string x;
            while (std::getline(ls, x, '\t')) v.push_back(x);
            if (fi >= 0 && ti >= 0 && fi < (int)v.size() && ti < (int)v.size())
                ft[v[fi]] = v[ti];
        }
    }
    ftype.resize(ids.size());
    for (size_t k = 0; k < ids.size(); ++k) {
        auto it = ft.find(ids[k]);
        ftype[k] = (it != ft.end()) ? it->second : "?";
    }
}

int main(int argc, char** argv) {
    std::string fa, tsv, prefix = "founder_ani", matrix_out;
    int nbins = 200, threads = 0, decimals = 3;
    long keep = 200000;

    static struct option opts[] = {
        {"founders",    required_argument, 0, 'f'},
        {"founder-tsv", required_argument, 0, 't'},
        {"bins",        required_argument, 0, 'b'},
        {"keep-lowest", required_argument, 0, 'k'},
        {"threads",     required_argument, 0, 'p'},
        {"out-prefix",  required_argument, 0, 'o'},
        {"matrix-out",  required_argument, 0, 'M'},   // write full lower-triangular ANI matrix TSV (+ .ids)
        {"decimals",    required_argument, 0, 'd'},   // ANI decimal places in the matrix (default 3)
        {0, 0, 0, 0}
    };
    int opt;
    while ((opt = getopt_long(argc, argv, "f:t:b:k:p:o:M:d:", opts, 0)) != -1) {
        switch (opt) {
            case 'f': fa = optarg; break;
            case 't': tsv = optarg; break;
            case 'b': nbins = atoi(optarg); break;
            case 'k': keep = atol(optarg); break;
            case 'p': threads = atoi(optarg); break;
            case 'o': prefix = optarg; break;
            case 'M': matrix_out = optarg; break;
            case 'd': decimals = atoi(optarg); break;
            default: fprintf(stderr, "usage: %s -f founders.fa -t founders.tsv "
                             "[-b bins] [-k keep-lowest] [-p threads] "
                             "[-M matrix.tsv -d decimals] -o prefix\n", argv[0]);
                     return 1;
        }
    }
    if (fa.empty()) { fprintf(stderr, "error: --founders required\n"); return 1; }
    // keep=0 used to read top() of an empty heap (segfault); there is no use for it.
    if (keep < 1) { fprintf(stderr, "error: --keep-lowest must be >= 1\n"); return 1; }
    if (nbins < 1) { fprintf(stderr, "error: --bins must be >= 1\n"); return 1; }
    if (threads > 0) omp_set_num_threads(threads);
    CFG = edlibNewAlignConfig(-1, EDLIB_MODE_NW, EDLIB_TASK_DISTANCE, nullptr, 0);

    std::vector<std::string> ids, seqs, ftype;
    load_founders(fa, tsv, ids, seqs, ftype);
    const long long n = (long long)ids.size();
    const long long total_pairs = n * (n - 1) / 2;
    const int nth = omp_get_max_threads();
    fprintf(stderr, "%lld founders -> %lld pairs | %d threads | keep-lowest=%ld | bins=%d\n",
            n, total_pairs, nth, keep, nbins);

    // ---- full lower-triangular ANI matrix mode ----
    // Row-sequential (row i = ANI to founders 0..i-1), j-loop parallel so output stays
    // ordered. Row indices map to founders via <matrix_out>.ids (one founder id per line).
    if (!matrix_out.empty()) {
        { std::ofstream idf(matrix_out + ".ids");
          for (const auto& id : ids) idf << id << "\n"; }
        std::ofstream mout(matrix_out);
        std::vector<double> H(nbins, 0);
        std::vector<float> row(n);
        char fmt[8]; snprintf(fmt, sizeof(fmt), "%%.%df", decimals);
        double t0 = omp_get_wtime();
        for (long long i = 1; i < n; ++i) {
            const std::string& a = seqs[i];
            #pragma omp parallel for schedule(dynamic, 64)
            for (long long j = 0; j < i; ++j) row[j] = (float)ani_of(a, seqs[j]);
            std::string line; line.reserve((size_t)i * (decimals + 3));
            char buf[24];
            for (long long j = 0; j < i; ++j) {
                int bi = (int)(row[j] * nbins); if (bi >= nbins) bi = nbins - 1; if (bi < 0) bi = 0;
                ++H[bi];
                if (j) line.push_back('\t');
                snprintf(buf, sizeof(buf), fmt, row[j]); line += buf;
            }
            line.push_back('\n'); mout << line;
            if (i % 2000 == 0) {
                double el = omp_get_wtime() - t0, frac = (double)(i*(i+1)/2) / (double)total_pairs;
                fprintf(stderr, "  row %lld/%lld  %.1f%% pairs  %.1f min  ETA ~%.2f h\n",
                        i, n, 100*frac, el/60, frac>0 ? el/frac/3600 : 0.0);
            }
        }
        mout.close();
        std::ofstream fh(prefix + "_hist.tsv"); fh << "bin_left\tcount\n";
        for (int b = 0; b < nbins; ++b) fh << (double)b/nbins << "\t" << (long long)H[b] << "\n";
        fprintf(stderr, "wrote matrix %s (+ .ids, %lld founders) and %s_hist.tsv in %.2f h\n",
                matrix_out.c_str(), n, prefix.c_str(), (omp_get_wtime()-t0)/3600);
        return 0;
    }

    std::vector<std::vector<long long>> hist(nth, std::vector<long long>(nbins, 0));
    std::vector<MinKeepHeap> heaps(nth);

    double t0 = omp_get_wtime();
    long long pairs_done = 0;

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        std::vector<long long>& H = hist[tid];
        MinKeepHeap& PQ = heaps[tid];
        #pragma omp for schedule(dynamic, 4)
        for (long long i = 0; i < n - 1; ++i) {
            const std::string& a = seqs[i];
            for (long long j = i + 1; j < n; ++j) {
                double v = ani_of(a, seqs[j]);
                int bi = (int)(v * nbins);
                if (bi >= nbins) bi = nbins - 1;
                if (bi < 0) bi = 0;
                ++H[bi];
                if ((long)PQ.size() < keep) PQ.push({(float)v, (int)i, (int)j});
                else if (v < PQ.top().ani) { PQ.pop(); PQ.push({(float)v, (int)i, (int)j}); }
            }
            long long pd;
            #pragma omp atomic capture
            { pairs_done += (n - 1 - i); pd = pairs_done; }
            if (tid == 0 && (i % 500 == 0)) {
                double el = omp_get_wtime() - t0;
                double frac = (double)pd / (double)total_pairs;
                if (frac > 0)
                    fprintf(stderr, "  %.1f%% pairs  %.1f min  ETA ~%.2f h\n",
                            frac * 100, el / 60, el / frac / 3600);
            }
        }
    }
    fprintf(stderr, "done in %.2f h\n", (omp_get_wtime() - t0) / 3600);

    // ---- merge histograms ----
    std::vector<long long> H(nbins, 0);
    for (int t = 0; t < nth; ++t)
        for (int b = 0; b < nbins; ++b) H[b] += hist[t][b];

    std::ofstream fh(prefix + "_hist.tsv");
    fh << "bin_left\tcount\n";
    for (int b = 0; b < nbins; ++b)
        fh << (double)b / nbins << "\t" << H[b] << "\n";

    long long cum = 0;
    for (double thr : {0.90, 0.95, 0.99}) {
        cum = 0; int start = (int)(thr * nbins);
        for (int b = start; b < nbins; ++b) cum += H[b];
        fprintf(stderr, "  pairs ANI>=%.2f: %lld (%.2f%%)\n",
                thr, cum, 100.0 * cum / total_pairs);
    }

    // ---- merge lowest pairs ----
    std::vector<Pair> all;
    for (int t = 0; t < nth; ++t)
        while (!heaps[t].empty()) { all.push_back(heaps[t].top()); heaps[t].pop(); }
    std::sort(all.begin(), all.end(), [](const Pair& a, const Pair& b){ return a.ani < b.ani; });
    if ((long)all.size() > keep) all.resize(keep);

    std::ofstream fl(prefix + "_lowest_pairs.tsv");
    fl << "founder_a\tftype_a\tfounder_b\tftype_b\tani\n";
    for (const Pair& p : all)
        fl << ids[p.i] << "\t" << ftype[p.i] << "\t"
           << ids[p.j] << "\t" << ftype[p.j] << "\t"
           << p.ani << "\n";
    fprintf(stderr, "wrote %s_hist.tsv and %s_lowest_pairs.tsv (%zu pairs)\n",
            prefix.c_str(), prefix.c_str(), all.size());
    return 0;
}
