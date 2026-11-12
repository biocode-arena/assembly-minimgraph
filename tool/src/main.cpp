#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <mutex>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace fs = std::filesystem;

static double now_sec() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

static inline uint8_t char_to_base(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

static const char BASE_CHARS[4] = {'A', 'C', 'G', 'T'};

static inline uint64_t revcomp64(uint64_t x) {
    x = ~x;
    x = ((x & 0x3333333333333333ULL) << 2) | ((x >> 2) & 0x3333333333333333ULL);
    x = ((x & 0x0F0F0F0F0F0F0F0FULL) << 4) | ((x >> 4) & 0x0F0F0F0F0F0F0F0FULL);
    return __builtin_bswap64(x);
}

// ============================================================================
// Multi-word K-mer Template (NW = 1..4) with Fast Bitwise Reverse-Complement
// ============================================================================
template <int NW>
struct Kmer {
    uint64_t w[NW];

    inline void clear() {
        for (int i = 0; i < NW; ++i) w[i] = 0;
    }

    inline bool operator==(const Kmer& o) const {
        for (int i = 0; i < NW; ++i) {
            if (w[i] != o.w[i]) return false;
        }
        return true;
    }

    inline bool operator!=(const Kmer& o) const { return !(*this == o); }

    inline bool operator<(const Kmer& o) const {
        for (int i = NW - 1; i >= 0; --i) {
            if (w[i] != o.w[i]) return w[i] < o.w[i];
        }
        return false;
    }

    inline uint64_t hash() const {
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < NW; ++i) {
            uint64_t x = w[i];
            x ^= x >> 30;
            x *= 0xbf58476d1ce4e5b9ULL;
            x ^= x >> 27;
            x *= 0x94d049bb133111ebULL;
            x ^= x >> 31;
            h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        }
        return h;
    }

    inline uint8_t get_base(int pos, int k) const {
        int bit = 2 * (k - 1 - pos);
        int word = bit >> 6;
        int shift = bit & 63;
        return (uint8_t)((w[word] >> shift) & 3ULL);
    }

    inline void set_base(int pos, int k, uint8_t b) {
        int bit = 2 * (k - 1 - pos);
        int word = bit >> 6;
        int shift = bit & 63;
        w[word] = (w[word] & ~(3ULL << shift)) | ((uint64_t)(b & 3) << shift);
    }

    inline Kmer shift_fwd(uint8_t next_b, int k) const {
        Kmer res;
        uint64_t carry = next_b & 3;
        for (int i = 0; i < NW; ++i) {
            uint64_t next_carry = w[i] >> 62;
            res.w[i] = (w[i] << 2) | carry;
            carry = next_carry;
        }
        int top_bits = 2 * k;
        int top_word = (top_bits - 1) >> 6;
        int rem_bits = top_bits & 63;
        if (rem_bits != 0) {
            res.w[top_word] &= (1ULL << rem_bits) - 1ULL;
        }
        for (int i = top_word + 1; i < NW; ++i) res.w[i] = 0;
        return res;
    }

    inline Kmer shift_bwd(uint8_t prev_b, int k) const {
        Kmer res;
        uint64_t carry = 0;
        for (int i = NW - 1; i >= 0; --i) {
            uint64_t next_carry = (w[i] & 3ULL) << 62;
            res.w[i] = (w[i] >> 2) | carry;
            carry = next_carry;
        }
        int high_bit = 2 * (k - 1);
        int word = high_bit >> 6;
        int shift = high_bit & 63;
        res.w[word] |= ((uint64_t)(prev_b & 3)) << shift;
        return res;
    }

    inline Kmer revcomp(int k) const {
        if constexpr (NW == 1) {
            Kmer res;
            res.w[0] = revcomp64(w[0]) >> (64 - 2 * k);
            return res;
        } else {
            uint64_t tmp[NW];
            for (int i = 0; i < NW; ++i) {
                tmp[i] = revcomp64(w[NW - 1 - i]);
            }
            int total_pad = 64 * NW - 2 * k;
            int wshift = total_pad >> 6;
            int bshift = total_pad & 63;
            Kmer res;
            res.clear();
            for (int i = 0; i < NW - wshift; ++i) {
                uint64_t lo = tmp[i + wshift] >> bshift;
                uint64_t hi = (bshift > 0 && (i + wshift + 1 < NW)) ? (tmp[i + wshift + 1] << (64 - bshift)) : 0ULL;
                res.w[i] = lo | hi;
            }
            return res;
        }
    }

    inline std::string to_string(int k) const {
        std::string s(k, 'A');
        for (int i = 0; i < k; ++i) {
            s[i] = BASE_CHARS[get_base(i, k)];
        }
        return s;
    }
};

// ============================================================================
// Compact In-Memory Read Store + Paired-End Overlap Merger & Adapter Trimmer
// ============================================================================
struct ReadStore {
    std::vector<uint8_t> data;
    std::vector<uint64_t> offsets;

    size_t num_reads() const { return offsets.empty() ? 0 : offsets.size() - 1; }
    const uint8_t* read_ptr(size_t idx) const { return data.data() + offsets[idx]; }
    uint8_t* read_ptr(size_t idx) { return data.data() + offsets[idx]; }
    uint32_t read_len(size_t idx) const { return (uint32_t)(offsets[idx + 1] - offsets[idx]); }

    inline void append_encoded(const std::string& seq, const std::string& qual, const std::vector<uint8_t>* ovl_hq = nullptr) {
        if (offsets.empty()) offsets.push_back(0);
        size_t L = seq.size();
        if (L == 0) return;
        size_t cur_off = data.size();
        data.resize(cur_off + L);
        uint8_t* dst = data.data() + cur_off;
        for (size_t i = 0; i < L; ++i) {
            uint8_t b = char_to_base(seq[i]);
            uint8_t q = (i < qual.size() && qual[i] >= 33) ? (uint8_t)(qual[i] - 33) : 25;
            uint8_t enc = (b < 4) ? b : 4;
            if (q >= 20) enc |= 8;
            if (q >= 30) enc |= 16;
            if (ovl_hq && i < ovl_hq->size() && (*ovl_hq)[i]) enc |= 32;
            dst[i] = enc;
        }
        offsets.push_back(data.size());
    }
};

static FILE* open_fastq_stream(const std::string& path, bool& is_pipe) {
    is_pipe = false;
    if (path.size() >= 3 && path.substr(path.size() - 3) == ".gz") {
        is_pipe = true;
        std::string cmd = "unpigz -c -p 2 '" + path + "' 2>/dev/null || gzip -dc '" + path + "'";
        return popen(cmd.c_str(), "r");
    }
    return fopen(path.c_str(), "r");
}

static void close_fastq_stream(FILE* fp, bool is_pipe) {
    if (!fp) return;
    if (is_pipe) pclose(fp);
    else fclose(fp);
}

static bool read_one_fastq_record(FILE* fp, std::string& seq, std::string& qual) {
    char* line = nullptr;
    size_t cap = 0;
    ssize_t len;
    while ((len = getline(&line, &cap, fp)) != -1) {
        while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) len--;
        if (len > 0 && (line[0] == '@' || line[0] == '>')) {
            bool is_fastq = (line[0] == '@');
            if ((len = getline(&line, &cap, fp)) == -1) break;
            while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) len--;
            seq.assign(line, len);
            if (is_fastq) {
                if ((len = getline(&line, &cap, fp)) == -1) break;
                if ((len = getline(&line, &cap, fp)) == -1) break;
                while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) len--;
                qual.assign(line, len);
            } else {
                qual.assign(seq.size(), 'I');
            }
            free(line);
            return true;
        }
    }
    if (line) free(line);
    return false;
}

static void trim_adapter_single(std::string& s, std::string& q) {
    // Check for Illumina TruSeq / Nextera adapter prefixes
    static const char* ADAPTERS[] = {
        "AGATCGGAAGAGC",
        "CTGTCTCTTATAC",
        "TGGAATTCTCGGG"
    };
    for (const char* ad : ADAPTERS) {
        size_t pos = s.find(ad);
        if (pos != std::string::npos) {
            s.resize(pos);
            if (q.size() > pos) q.resize(pos);
        }
    }
    // Also check 3' partial match of >= 8 bp to AGATCGGAAGAGC
    const char* a = "AGATCGGAAGAGC";
    int L = (int)s.size();
    for (int m = 12; m >= 8; --m) {
        if (L >= m) {
            bool match = true;
            for (int i = 0; i < m; ++i) {
                if (std::toupper(s[L - m + i]) != a[i]) { match = false; break; }
            }
            if (match) {
                s.resize(L - m);
                if ((int)q.size() > L - m) q.resize(L - m);
                break;
            }
        }
    }
}

static void load_paired_fastq(const std::string& path1, const std::string& path2, ReadStore& store) {
    bool pipe1 = false, pipe2 = false;
    FILE* fp1 = open_fastq_stream(path1, pipe1);
    FILE* fp2 = open_fastq_stream(path2, pipe2);
    if (!fp1 || !fp2) {
        std::cerr << "Error opening paired FASTQ files\n";
        std::exit(1);
    }
    std::vector<char> buf1(4 * 1024 * 1024), buf2(4 * 1024 * 1024);
    setvbuf(fp1, buf1.data(), _IOFBF, buf1.size());
    setvbuf(fp2, buf2.data(), _IOFBF, buf2.size());

    std::string s1, q1, s2, q2, rc_s2, rc_q2;
    std::vector<uint8_t> ovl_hq;
    size_t merged_cnt = 0, adapter_trimmed_cnt = 0, unmerged_cnt = 0;

    while (read_one_fastq_record(fp1, s1, q1) && read_one_fastq_record(fp2, s2, q2)) {
        int L1 = (int)s1.size();
        int L2 = (int)s2.size();
        if (L1 < 25 || L2 < 25) continue;

        rc_s2.resize(L2);
        rc_q2.resize(L2);
        for (int i = 0; i < L2; ++i) {
            uint8_t b = char_to_base(s2[L2 - 1 - i]);
            rc_s2[i] = (b < 4) ? BASE_CHARS[3 ^ b] : 'N';
            rc_q2[i] = (L2 - 1 - i < (int)q2.size()) ? q2[L2 - 1 - i] : 'I';
        }

        // 1. Check for short-insert read-through (`offset <= 0`, i.e., s1[0..ovl] aligns with rc_s2[L2-ovl..L2])
        // Test candidate offsets using 10-mer seeds at s1[0..9] and s1[10..19]
        int best_offset = INT32_MAX;
        for (int seed_pos : {0, 10}) {
            if (seed_pos + 10 > L1) continue;
            std::string_view sv(s1.data() + seed_pos, 10);
            size_t p = std::string_view(rc_s2).find(sv);
            while (p != std::string_view::npos) {
                int off = seed_pos - (int)p; // <= 0 when p >= seed_pos
                if (off <= 0) {
                    int ovl = std::min(L1, L2 + off);
                    if (ovl >= 21) {
                        int mm = 0;
                        int max_mm = std::max(2, ovl / 12);
                        for (int i = 0; i < ovl; ++i) {
                            if (s1[i] != rc_s2[i - off]) {
                                if (++mm > max_mm) break;
                            }
                        }
                        if (mm <= max_mm) {
                            best_offset = off;
                            break;
                        }
                    }
                }
                p = std::string_view(rc_s2).find(sv, p + 1);
            }
            if (best_offset != INT32_MAX) break;
        }

        if (best_offset != INT32_MAX) {
            // Short insert (< L2 bp): consensus of overlap `0..ovl`, adapter tails stripped!
            int ovl = std::min(L1, L2 + best_offset);
            std::string m_seq(ovl, 'A');
            std::string m_qual(ovl, 'I');
            ovl_hq.assign(ovl, 0);
            for (int i = 0; i < ovl; ++i) {
                char c1 = s1[i], c2 = rc_s2[i - best_offset];
                char qu1 = q1[i], qu2 = rc_q2[i - best_offset];
                if (c1 == c2) {
                    m_seq[i] = c1;
                    m_qual[i] = std::max(qu1, qu2);
                    if ((qu1 - 33) >= 20 && (qu2 - 33) >= 20) ovl_hq[i] = 1;
                } else {
                    m_seq[i] = (qu1 >= qu2) ? c1 : c2;
                    m_qual[i] = (qu1 >= qu2) ? qu1 : qu2;
                }
            }
            trim_adapter_single(m_seq, m_qual);
            if (m_seq.size() >= 25) store.append_encoded(m_seq, m_qual, &ovl_hq);
            adapter_trimmed_cnt++;
            continue;
        }

        // 2. Check for standard overlap (`offset > 0`, where suffix of s1 overlaps prefix of rc_s2 by ovl >= 14 bp)
        for (int seed_pos : {0, 8, 16}) {
            if (seed_pos + 10 > L2) continue;
            std::string_view sv(rc_s2.data() + seed_pos, 10);
            size_t p = std::string_view(s1).find(sv);
            while (p != std::string_view::npos) {
                int off = (int)p - seed_pos;
                if (off > 0 && off <= L1 - 14) {
                    int ovl = std::min(L1 - off, L2);
                    if (ovl >= 14) {
                        int mm = 0;
                        int max_mm = std::max(1, ovl / 12);
                        for (int i = 0; i < ovl; ++i) {
                            if (s1[off + i] != rc_s2[i]) {
                                if (++mm > max_mm) break;
                            }
                        }
                        if (mm <= max_mm) {
                            best_offset = off;
                            break;
                        }
                    }
                }
                p = std::string_view(s1).find(sv, p + 1);
            }
            if (best_offset != INT32_MAX) break;
        }

        if (best_offset != INT32_MAX) {
            int total_len = best_offset + L2;
            std::string m_seq(total_len, 'A');
            std::string m_qual(total_len, 'I');
            ovl_hq.assign(total_len, 0);
            for (int i = 0; i < best_offset; ++i) {
                m_seq[i] = s1[i];
                m_qual[i] = q1[i];
            }
            int ovl = std::min(L1 - best_offset, L2);
            for (int i = 0; i < ovl; ++i) {
                char c1 = s1[best_offset + i], c2 = rc_s2[i];
                char qu1 = q1[best_offset + i], qu2 = rc_q2[i];
                if (c1 == c2) {
                    m_seq[best_offset + i] = c1;
                    m_qual[best_offset + i] = std::max(qu1, qu2);
                    if ((qu1 - 33) >= 20 && (qu2 - 33) >= 20) ovl_hq[best_offset + i] = 1;
                } else {
                    m_seq[best_offset + i] = (qu1 >= qu2) ? c1 : c2;
                    m_qual[best_offset + i] = (qu1 >= qu2) ? qu1 : qu2;
                }
            }
            for (int i = ovl; i < L2; ++i) {
                m_seq[best_offset + i] = rc_s2[i];
                m_qual[best_offset + i] = rc_q2[i];
            }
            trim_adapter_single(m_seq, m_qual);
            if (m_seq.size() >= 25) store.append_encoded(m_seq, m_qual, &ovl_hq);
            merged_cnt++;
            continue;
        }

        // 3. Unmerged pair: trim any adapter sequence and store both
        trim_adapter_single(s1, q1);
        trim_adapter_single(s2, q2);
        if (s1.size() >= 25) store.append_encoded(s1, q1);
        if (s2.size() >= 25) store.append_encoded(s2, q2);
        unmerged_cnt++;
    }

    close_fastq_stream(fp1, pipe1);
    close_fastq_stream(fp2, pipe2);
    std::cerr << "[LoadPE] Merged: " << merged_cnt
              << ", Short-insert adapter-stripped: " << adapter_trimmed_cnt
              << ", Unmerged pairs: " << unmerged_cnt << "\n";
}

static void load_single_fastq(const std::string& path, ReadStore& store) {
    bool is_pipe = false;
    FILE* fp = open_fastq_stream(path, is_pipe);
    if (!fp) {
        std::cerr << "Error opening FASTQ file: " << path << "\n";
        std::exit(1);
    }
    std::vector<char> vbuf(4 * 1024 * 1024);
    setvbuf(fp, vbuf.data(), _IOFBF, vbuf.size());
    std::string seq, qual;
    while (read_one_fastq_record(fp, seq, qual)) {
        trim_adapter_single(seq, qual);
        if (seq.size() >= 25) store.append_encoded(seq, qual);
    }
    close_fastq_stream(fp, is_pipe);
}

// ============================================================================
// Atomic 2-bit Counting Bloom Filter
// ============================================================================
struct CountingBloom {
    std::vector<std::atomic<uint8_t>> table;
    uint64_t mask_counters;

    CountingBloom(size_t num_counters_pow2) {
        mask_counters = num_counters_pow2 - 1;
        size_t num_bytes = num_counters_pow2 >> 2;
        table = std::vector<std::atomic<uint8_t>>(num_bytes);
        for (size_t i = 0; i < num_bytes; ++i) {
            table[i].store(0, std::memory_order_relaxed);
        }
    }

    inline uint8_t inc_and_get_prev(uint64_t h1) {
        uint64_t h2 = (h1 >> 32) ^ (h1 * 0x9e3779b97f4a7c15ULL);
        uint8_t p1 = inc_slot(h1 & mask_counters);
        uint8_t p2 = inc_slot(h2 & mask_counters);
        return std::min(p1, p2);
    }

    inline uint8_t inc_slot(uint64_t idx) {
        size_t byte_idx = idx >> 2;
        uint32_t shift = (idx & 3) << 1;
        uint8_t cur = table[byte_idx].load(std::memory_order_relaxed);
        while (true) {
            uint8_t val = (cur >> shift) & 3;
            if (val == 3) return 3;
            uint8_t next = (cur & ~(3U << shift)) | ((val + 1) << shift);
            if (table[byte_idx].compare_exchange_weak(cur, next, std::memory_order_relaxed)) {
                return val;
            }
        }
    }
};

// ============================================================================
// Solid K-mer Graph Table with Incremental Adjacency Maintenance
// ============================================================================
template <int NW>
struct KmerNode {
    Kmer<NW> key;
    uint16_t count;
    uint8_t adj[2];
    uint8_t flags; // bit 0: deleted, bit 1: visited, bit 2: from_prev_only
};

template <int NW>
struct KmerGraph {
    int k;
    std::vector<KmerNode<NW>> nodes;
    static constexpr int NSHARDS = 256;
    struct Shard {
        std::vector<uint32_t> slots;
        uint64_t mask = 0;
    };
    Shard shards[NSHARDS];

    KmerGraph(int k_) : k(k_) {}

    inline int shard_of(uint64_t h) const { return (int)(h & (NSHARDS - 1)); }

    void index_nodes(int num_threads) {
        std::vector<size_t> counts(NSHARDS, 0);
        for (const auto& nd : nodes) {
            counts[shard_of(nd.key.hash())]++;
        }
        for (int s = 0; s < NSHARDS; ++s) {
            size_t cap = 16;
            while (cap < counts[s] * 2 + 8) cap <<= 1;
            shards[s].slots.assign(cap, UINT32_MAX);
            shards[s].mask = cap - 1;
        }
        auto worker = [&](int tid) {
            for (size_t i = 0; i < nodes.size(); ++i) {
                uint64_t h = nodes[i].key.hash();
                int s = shard_of(h);
                if ((s % num_threads) != tid) continue;
                auto& sh = shards[s];
                uint64_t pos = (h >> 8) & sh.mask;
                while (sh.slots[pos] != UINT32_MAX) {
                    pos = (pos + 1) & sh.mask;
                }
                sh.slots[pos] = (uint32_t)i;
            }
        };
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(worker, t);
        for (auto& th : threads) th.join();
    }

    inline uint32_t find_node(const Kmer<NW>& key) const {
        uint64_t h = key.hash();
        const auto& sh = shards[shard_of(h)];
        if (sh.slots.empty()) return UINT32_MAX;
        uint64_t pos = (h >> 8) & sh.mask;
        while (true) {
            uint32_t idx = sh.slots[pos];
            if (idx == UINT32_MAX) return UINT32_MAX;
            if (nodes[idx].key == key) return idx;
            pos = (pos + 1) & sh.mask;
        }
    }

    struct DirState {
        uint32_t id;
        uint8_t dir;
        bool operator==(const DirState& o) const { return id == o.id && dir == o.dir; }
        bool operator!=(const DirState& o) const { return !(*this == o); }
    };

    inline DirState flip(DirState s) const { return {s.id, (uint8_t)(1 ^ s.dir)}; }

    inline int out_deg(DirState s) const {
        return __builtin_popcount(nodes[s.id].adj[s.dir]);
    }
    inline int in_deg(DirState s) const {
        return __builtin_popcount(nodes[s.id].adj[1 ^ s.dir]);
    }

    inline DirState step_forward(DirState s, uint8_t b) const {
        Kmer<NW> seq = (s.dir == 0) ? nodes[s.id].key : nodes[s.id].key.revcomp(k);
        Kmer<NW> next_seq = seq.shift_fwd(b, k);
        Kmer<NW> next_rc = next_seq.revcomp(k);
        bool is_canon = (next_seq < next_rc);
        const Kmer<NW>& canon = is_canon ? next_seq : next_rc;
        uint32_t next_id = find_node(canon);
        if (next_id == UINT32_MAX || (nodes[next_id].flags & 1)) {
            return {UINT32_MAX, 0};
        }
        return {next_id, (uint8_t)(is_canon ? 0 : 1)};
    }

    void compute_adjacency(int num_threads) {
        auto worker = [&](int tid) {
            size_t n = nodes.size();
            size_t chunk = (n + num_threads - 1) / num_threads;
            size_t beg = std::min(n, tid * chunk);
            size_t end = std::min(n, beg + chunk);
            for (size_t i = beg; i < end; ++i) {
                if (nodes[i].flags & 1) {
                    nodes[i].adj[0] = 0;
                    nodes[i].adj[1] = 0;
                    continue;
                }
                Kmer<NW> fw = nodes[i].key;
                Kmer<NW> rc = fw.revcomp(k);
                uint8_t m0 = 0, m1 = 0;
                for (uint8_t b = 0; b < 4; ++b) {
                    Kmer<NW> nf = fw.shift_fwd(b, k);
                    Kmer<NW> nfrc = rc.shift_bwd(3 ^ b, k);
                    const Kmer<NW>& c0 = (nf < nfrc) ? nf : nfrc;
                    uint32_t id0 = find_node(c0);
                    if (id0 != UINT32_MAX && !(nodes[id0].flags & 1)) m0 |= (1U << b);

                    Kmer<NW> nr = rc.shift_fwd(b, k);
                    Kmer<NW> nrrc = fw.shift_bwd(3 ^ b, k);
                    const Kmer<NW>& c1 = (nr < nrrc) ? nr : nrrc;
                    uint32_t id1 = find_node(c1);
                    if (id1 != UINT32_MAX && !(nodes[id1].flags & 1)) m1 |= (1U << b);
                }
                nodes[i].adj[0] = m0;
                nodes[i].adj[1] = m1;
            }
        };
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(worker, t);
        for (auto& th : threads) th.join();
    }

    // Fast incremental update for newly deleted node IDs
    void update_deleted_neighbors(const std::vector<uint32_t>& deleted_ids) {
        std::vector<uint32_t> affected;
        affected.reserve(deleted_ids.size() * 2);
        for (uint32_t id : deleted_ids) {
            nodes[id].flags |= 1;
            Kmer<NW> fw = nodes[id].key;
            Kmer<NW> rc = fw.revcomp(k);
            for (int d = 0; d < 2; ++d) {
                uint8_t mask = nodes[id].adj[d];
                const Kmer<NW>& s_fw = (d == 0) ? fw : rc;
                const Kmer<NW>& s_rc = (d == 0) ? rc : fw;
                for (uint8_t b = 0; b < 4; ++b) {
                    if (!((mask >> b) & 1)) continue;
                    Kmer<NW> nf = s_fw.shift_fwd(b, k);
                    Kmer<NW> nfrc = s_rc.shift_bwd(3 ^ b, k);
                    const Kmer<NW>& c = (nf < nfrc) ? nf : nfrc;
                    uint32_t nid = find_node(c);
                    if (nid != UINT32_MAX && !(nodes[nid].flags & 1)) {
                        affected.push_back(nid);
                    }
                }
            }
            nodes[id].adj[0] = 0;
            nodes[id].adj[1] = 0;
        }
        std::sort(affected.begin(), affected.end());
        affected.erase(std::unique(affected.begin(), affected.end()), affected.end());
        for (uint32_t i : affected) {
            if (nodes[i].flags & 1) continue;
            Kmer<NW> fw = nodes[i].key;
            Kmer<NW> rc = fw.revcomp(k);
            uint8_t m0 = 0, m1 = 0;
            for (uint8_t b = 0; b < 4; ++b) {
                if ((nodes[i].adj[0] >> b) & 1) {
                    Kmer<NW> nf = fw.shift_fwd(b, k);
                    Kmer<NW> nfrc = rc.shift_bwd(3 ^ b, k);
                    uint32_t id0 = find_node((nf < nfrc) ? nf : nfrc);
                    if (id0 != UINT32_MAX && !(nodes[id0].flags & 1)) m0 |= (1U << b);
                }
                if ((nodes[i].adj[1] >> b) & 1) {
                    Kmer<NW> nr = rc.shift_fwd(b, k);
                    Kmer<NW> nrrc = fw.shift_bwd(3 ^ b, k);
                    uint32_t id1 = find_node((nr < nrrc) ? nr : nrrc);
                    if (id1 != UINT32_MAX && !(nodes[id1].flags & 1)) m1 |= (1U << b);
                }
            }
            nodes[i].adj[0] = m0;
            nodes[i].adj[1] = m1;
        }
    }
};

// ============================================================================
// Step 0: Solid 21-mer Spectral Read Error Correction
// ============================================================================
static void error_correct_reads(ReadStore& store, int num_threads) {
    const int K = 21;
    double t0 = now_sec();
    size_t total_bases = store.data.size();
    size_t bloom_pow2 = 1ULL << 28;
    if (total_bases > 500000000ULL) bloom_pow2 = 1ULL << 30;
    CountingBloom bloom(bloom_pow2);

    constexpr int NSHARDS = 256;
    std::vector<std::mutex> shard_mutex(NSHARDS);
    std::vector<std::vector<uint64_t>> shard_kmers(NSHARDS);

    auto pass1_worker = [&](int tid) {
        std::vector<std::vector<uint64_t>> local_buf(NSHARDS);
        for (int s = 0; s < NSHARDS; ++s) local_buf[s].reserve(4096);

        size_t nreads = store.num_reads();
        size_t chunk = (nreads + num_threads - 1) / num_threads;
        size_t beg = std::min(nreads, tid * chunk);
        size_t end = std::min(nreads, beg + chunk);

        const uint64_t mask = (1ULL << (2 * K)) - 1ULL;
        for (size_t r = beg; r < end; ++r) {
            const uint8_t* ptr = store.read_ptr(r);
            uint32_t L = store.read_len(r);
            if (L < K) continue;
            uint64_t fw = 0, rc = 0;
            int valid_len = 0;
            for (uint32_t i = 0; i < L; ++i) {
                uint8_t b = ptr[i] & 7;
                if (b >= 4) { valid_len = 0; fw = rc = 0; continue; }
                fw = ((fw << 2) | b) & mask;
                rc = (rc >> 2) | ((uint64_t)(3 ^ b) << (2 * (K - 1)));
                valid_len++;
                if (valid_len >= K) {
                    uint64_t canon = (fw < rc) ? fw : rc;
                    uint64_t h = canon;
                    h ^= h >> 30; h *= 0xbf58476d1ce4e5b9ULL;
                    h ^= h >> 27; h *= 0x94d049bb133111ebULL;
                    h ^= h >> 31;
                    uint8_t prev = bloom.inc_and_get_prev(h);
                    if (prev >= 1) {
                        int s = (int)(h & (NSHARDS - 1));
                        local_buf[s].push_back(canon);
                        if (local_buf[s].size() >= 4096) {
                            std::lock_guard<std::mutex> lk(shard_mutex[s]);
                            shard_kmers[s].insert(shard_kmers[s].end(), local_buf[s].begin(), local_buf[s].end());
                            local_buf[s].clear();
                        }
                    }
                }
            }
        }
        for (int s = 0; s < NSHARDS; ++s) {
            if (!local_buf[s].empty()) {
                std::lock_guard<std::mutex> lk(shard_mutex[s]);
                shard_kmers[s].insert(shard_kmers[s].end(), local_buf[s].begin(), local_buf[s].end());
            }
        }
    };
    {
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(pass1_worker, t);
        for (auto& th : threads) th.join();
    }

    struct Entry21 {
        uint64_t key;
        uint16_t count;
    };
    std::vector<std::vector<Entry21>> tables(NSHARDS);
    std::vector<uint64_t> table_masks(NSHARDS, 0);

    auto shard_worker = [&](int tid) {
        for (int s = tid; s < NSHARDS; s += num_threads) {
            auto& vec = shard_kmers[s];
            std::sort(vec.begin(), vec.end());
            size_t unique_cnt = 0;
            for (size_t i = 0; i < vec.size(); ) {
                size_t j = i + 1;
                while (j < vec.size() && vec[j] == vec[i]) j++;
                unique_cnt++;
                i = j;
            }
            size_t cap = 16;
            while (cap < unique_cnt * 2 + 8) cap <<= 1;
            tables[s].assign(cap, {UINT64_MAX, 0});
            uint64_t smask = cap - 1;
            table_masks[s] = smask;
            for (size_t i = 0; i < vec.size(); ) {
                size_t j = i + 1;
                while (j < vec.size() && vec[j] == vec[i]) j++;
                uint64_t key = vec[i];
                uint32_t cnt = (uint32_t)std::min<size_t>(65535, (j - i) + 1);
                uint64_t h = key;
                h ^= h >> 30; h *= 0xbf58476d1ce4e5b9ULL;
                h ^= h >> 27; h *= 0x94d049bb133111ebULL;
                h ^= h >> 31;
                uint64_t pos = (h >> 8) & smask;
                while (tables[s][pos].key != UINT64_MAX) pos = (pos + 1) & smask;
                tables[s][pos] = {key, (uint16_t)cnt};
                i = j;
            }
            std::vector<uint64_t>().swap(vec);
        }
    };
    {
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(shard_worker, t);
        for (auto& th : threads) th.join();
    }

    auto query_count = [&](uint64_t canon) -> uint16_t {
        uint64_t h = canon;
        h ^= h >> 30; h *= 0xbf58476d1ce4e5b9ULL;
        h ^= h >> 27; h *= 0x94d049bb133111ebULL;
        h ^= h >> 31;
        int s = (int)(h & (NSHARDS - 1));
        uint64_t smask = table_masks[s];
        const auto& tab = tables[s];
        uint64_t pos = (h >> 8) & smask;
        while (true) {
            uint64_t k = tab[pos].key;
            if (k == UINT64_MAX) return 0;
            if (k == canon) return tab[pos].count;
            pos = (pos + 1) & smask;
        }
    };

    std::atomic<size_t> corrected_bases{0};
    auto corr_worker = [&](int tid) {
        size_t nreads = store.num_reads();
        size_t chunk = (nreads + num_threads - 1) / num_threads;
        size_t beg = std::min(nreads, tid * chunk);
        size_t end = std::min(nreads, beg + chunk);
        const uint64_t mask = (1ULL << (2 * K)) - 1ULL;
        const uint64_t mask12 = (1ULL << 24) - 1ULL;
        size_t local_corr = 0;

        std::vector<uint16_t> counts;
        std::vector<uint32_t> fw12_vec, rc12_vec;
        for (size_t r = beg; r < end; ++r) {
            uint8_t* ptr = store.read_ptr(r);
            uint32_t L = store.read_len(r);
            if (L < K + 2) continue;

            uint32_t n_kmers = L - K + 1;
            counts.assign(n_kmers, 0);
            uint64_t fw = 0, rc = 0;
            int valid_len = 0;
            for (uint32_t i = 0; i < L; ++i) {
                uint8_t b = ptr[i] & 7;
                if (b >= 4) { valid_len = 0; fw = rc = 0; continue; }
                fw = ((fw << 2) | b) & mask;
                rc = (rc >> 2) | ((uint64_t)(3 ^ b) << (2 * (K - 1)));
                valid_len++;
                if (valid_len >= K) {
                    counts[i - K + 1] = query_count((fw < rc) ? fw : rc);
                }
            }

            // 1. Spectral error correction
            for (uint32_t kpos = 1; kpos < n_kmers; ++kpos) {
                uint16_t prev_c = counts[kpos - 1];
                uint16_t cur_c = counts[kpos];
                if (prev_c >= 3 && (cur_c == 0 || (prev_c >= 12 && cur_c <= prev_c / 8))) {
                    uint32_t err_pos = kpos + K - 1;
                    uint8_t orig_byte = ptr[err_pos];
                    uint8_t orig_b = orig_byte & 7;
                    if (orig_b >= 4) continue;
                    uint32_t check_end = std::min(n_kmers - 1, kpos + 3);
                    int best_alt = -1;
                    uint32_t best_min_c = 0;
                    int valid_alts = 0;
                    uint16_t min_req = std::max<uint16_t>(2, prev_c / 4);

                    for (int alt = 0; alt < 4; ++alt) {
                        if (alt == orig_b) continue;
                        ptr[err_pos] = (uint8_t)alt;
                        uint32_t min_c = UINT32_MAX;
                        bool ok = true;
                        for (uint32_t kp = kpos; kp <= check_end; ++kp) {
                            uint64_t cfw = 0, crc = 0;
                            for (int j = 0; j < K; ++j) {
                                uint8_t b = ptr[kp + j] & 7;
                                if (b >= 4) { ok = false; break; }
                                cfw = (cfw << 2) | b;
                                crc = (crc >> 2) | ((uint64_t)(3 ^ b) << (2 * (K - 1)));
                            }
                            if (!ok) break;
                            uint16_t c = query_count((cfw < crc) ? cfw : crc);
                            if (c < min_req) { ok = false; break; }
                            min_c = std::min<uint32_t>(min_c, c);
                        }
                        if (ok) {
                            valid_alts++;
                            if (min_c > best_min_c) {
                                best_min_c = min_c;
                                best_alt = alt;
                            }
                        }
                    }
                    if (valid_alts == 1 && best_alt != -1) {
                        ptr[err_pos] = (uint8_t)(best_alt | 8 | (orig_byte & 32));
                        local_corr++;
                        for (uint32_t kp = kpos; kp < std::min(n_kmers, err_pos + 1); ++kp) {
                            uint64_t cfw = 0, crc = 0;
                            bool ok = true;
                            for (int j = 0; j < K; ++j) {
                                uint8_t b = ptr[kp + j] & 7;
                                if (b >= 4) { ok = false; break; }
                                cfw = (cfw << 2) | b;
                                crc = (crc >> 2) | ((uint64_t)(3 ^ b) << (2 * (K - 1)));
                            }
                            counts[kp] = ok ? query_count((cfw < crc) ? cfw : crc) : 0;
                        }
                    } else {
                        ptr[err_pos] = orig_byte;
                    }
                }
            }

            // 2. Keep overlap-promotion (bit 5 = 32) only on genuine low-coverage (2..5x) non-hairpin bacterial reads
            uint16_t max_pair_c = 0;
            uint32_t solid_cnt = 0;
            for (uint32_t kp = 0; kp < n_kmers; ++kp) {
                if (counts[kp] > max_pair_c) max_pair_c = counts[kp];
                if (counts[kp] >= 2) solid_cnt++;
            }
            bool allow_ovl_promote = (solid_cnt * 2 >= n_kmers && max_pair_c >= 2 && max_pair_c <= 5);
            if (allow_ovl_promote && L >= 28) {
                uint32_t n12 = L - 12 + 1;
                fw12_vec.assign(n12, UINT32_MAX);
                rc12_vec.assign(n12, UINT32_MAX);
                uint64_t f12 = 0, r12 = 0;
                int v12 = 0;
                for (uint32_t i = 0; i < L; ++i) {
                    uint8_t b = ptr[i] & 7;
                    if (b >= 4) { v12 = 0; f12 = r12 = 0; continue; }
                    f12 = ((f12 << 2) | b) & mask12;
                    r12 = (r12 >> 2) | ((uint64_t)(3 ^ b) << 22);
                    v12++;
                    if (v12 >= 12) {
                        fw12_vec[i - 11] = (uint32_t)f12;
                        rc12_vec[i - 11] = (uint32_t)r12;
                    }
                }
                for (uint32_t p1 = 0; p1 + 1 < n12 && allow_ovl_promote; ++p1) {
                    if (fw12_vec[p1] == UINT32_MAX) continue;
                    for (uint32_t p2 = p1 + 1; p2 < n12; ++p2) {
                        if (fw12_vec[p1] == rc12_vec[p2]) {
                            allow_ovl_promote = false;
                            break;
                        }
                    }
                }
            }
            if (!allow_ovl_promote) {
                for (uint32_t x = 0; x < L; ++x) ptr[x] &= ~32;
            }
        }
        corrected_bases.fetch_add(local_corr, std::memory_order_relaxed);
    };
    {
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(corr_worker, t);
        for (auto& th : threads) th.join();
    }
    std::cerr << "[ErrorCorr] Corrected " << corrected_bases.load() << " bases in " << (now_sec() - t0) << "s\n";
}

// ============================================================================
// Unitig Structure, Hairpin Trimmer & Iterative Multi-k Step
// ============================================================================
struct Unitig {
    std::string seq;
    float cov;
};

static bool trim_single_hairpin(std::string& s, int min_keep_len) {
    bool modified = false;
    const int WIN = 260;

    // 1. Check Left End (0 .. min(L, WIN))
    {
        int L = (int)s.size();
        int w = std::min(L, WIN);
        int cut = 0;
        // Pass A: any 14-mer matching its reverse-complement in the terminal window
        const int K1 = 14;
        const uint64_t mask1 = (1ULL << (2 * K1)) - 1ULL;
        if (w >= 2 * K1) {
            int nk = w - K1 + 1;
            uint64_t fw = 0, rc = 0;
            std::vector<uint64_t> fws(nk), rcs(nk);
            for (int i = 0; i < w; ++i) {
                uint8_t b = char_to_base(s[i]);
                if (b >= 4) b = 0;
                fw = ((fw << 2) | b) & mask1;
                rc = (rc >> 2) | ((uint64_t)(3 ^ b) << (2 * (K1 - 1)));
                if (i >= K1 - 1) {
                    fws[i - K1 + 1] = fw;
                    rcs[i - K1 + 1] = rc;
                }
            }
            for (int p1 = 0; p1 <= std::min(30, nk - 1); ++p1) {
                for (int p2 = p1 + 1; p2 < nk; ++p2) {
                    if (fws[p1] == rcs[p2]) {
                        int axis = p1 + (p2 + K1 - p1) / 2;
                        cut = std::max(cut, axis);
                    }
                }
            }
        }
        // Pass B: 11-mer at the very tip (p1 <= 12) matching its reverse-complement at distance [35..200]
        const int K2 = 11;
        const uint64_t mask2 = (1ULL << (2 * K2)) - 1ULL;
        if (cut == 0 && w >= 50) {
            int nk = w - K2 + 1;
            uint64_t fw = 0, rc = 0;
            std::vector<uint64_t> fws(nk), rcs(nk);
            for (int i = 0; i < w; ++i) {
                uint8_t b = char_to_base(s[i]);
                if (b >= 4) b = 0;
                fw = ((fw << 2) | b) & mask2;
                rc = (rc >> 2) | ((uint64_t)(3 ^ b) << (2 * (K2 - 1)));
                if (i >= K2 - 1) {
                    fws[i - K2 + 1] = fw;
                    rcs[i - K2 + 1] = rc;
                }
            }
            for (int p1 = 0; p1 <= std::min(12, nk - 1); ++p1) {
                for (int p2 = p1 + 35; p2 < std::min(nk, 200); ++p2) {
                    if (fws[p1] == rcs[p2]) {
                        int axis = p1 + (p2 + K2 - p1) / 2;
                        cut = std::max(cut, axis);
                    }
                }
            }
        }
        if (cut > 0 && L - cut >= min_keep_len) {
            s.erase(0, cut);
            modified = true;
        }
    }

    // 2. Check Right End (max(0, L - WIN) .. L)
    {
        int L = (int)s.size();
        int w = std::min(L, WIN);
        int off = L - w;
        int cut_pos = L;
        const int K1 = 14;
        const uint64_t mask1 = (1ULL << (2 * K1)) - 1ULL;
        if (w >= 2 * K1) {
            int nk = w - K1 + 1;
            uint64_t fw = 0, rc = 0;
            std::vector<uint64_t> fws(nk), rcs(nk);
            for (int i = 0; i < w; ++i) {
                uint8_t b = char_to_base(s[off + i]);
                if (b >= 4) b = 0;
                fw = ((fw << 2) | b) & mask1;
                rc = (rc >> 2) | ((uint64_t)(3 ^ b) << (2 * (K1 - 1)));
                if (i >= K1 - 1) {
                    fws[i - K1 + 1] = fw;
                    rcs[i - K1 + 1] = rc;
                }
            }
            for (int p2 = std::max(0, nk - 31); p2 < nk; ++p2) {
                for (int p1 = 0; p1 < p2; ++p1) {
                    if (fws[p1] == rcs[p2]) {
                        int axis = off + p1 + (p2 + K1 - p1) / 2;
                        cut_pos = std::min(cut_pos, axis);
                    }
                }
            }
        }
        const int K2 = 11;
        const uint64_t mask2 = (1ULL << (2 * K2)) - 1ULL;
        if (cut_pos == L && w >= 50) {
            int nk = w - K2 + 1;
            uint64_t fw = 0, rc = 0;
            std::vector<uint64_t> fws(nk), rcs(nk);
            for (int i = 0; i < w; ++i) {
                uint8_t b = char_to_base(s[off + i]);
                if (b >= 4) b = 0;
                fw = ((fw << 2) | b) & mask2;
                rc = (rc >> 2) | ((uint64_t)(3 ^ b) << (2 * (K2 - 1)));
                if (i >= K2 - 1) {
                    fws[i - K2 + 1] = fw;
                    rcs[i - K2 + 1] = rc;
                }
            }
            for (int p2 = std::max(0, nk - 13); p2 < nk; ++p2) {
                for (int p1 = std::max(0, p2 - 200); p1 <= p2 - 35; ++p1) {
                    if (fws[p1] == rcs[p2]) {
                        int axis = off + p1 + (p2 + K2 - p1) / 2;
                        cut_pos = std::min(cut_pos, axis);
                    }
                }
            }
        }
        if (cut_pos < L && cut_pos >= min_keep_len) {
            s.resize(cut_pos);
            modified = true;
        }
    }
    return modified;
}

template <int NW>
static std::vector<Unitig> run_k_step(
    int k,
    const ReadStore& store,
    const std::vector<Unitig>& prev_unitigs,
    int num_threads,
    bool enable_mercy,
    bool is_final_step
) {
    double t0 = now_sec();
    size_t total_bases = store.data.size();
    size_t bloom_pow2 = 1ULL << 28;
    if (total_bases > 500000000ULL) bloom_pow2 = 1ULL << 30;
    CountingBloom bloom(bloom_pow2);

    constexpr int NSHARDS = 256;
    std::vector<std::mutex> shard_mutex(NSHARDS);
    std::vector<std::vector<std::pair<Kmer<NW>, uint16_t>>> shard_items(NSHARDS);

    // 1. Seed shards with k-mers from `prev_unitigs` (without polluting read CountingBloom)
    auto prev_worker = [&](int tid) {
        std::vector<std::vector<std::pair<Kmer<NW>, uint16_t>>> local_buf(NSHARDS);
        size_t nu = prev_unitigs.size();
        size_t chunk = (nu + num_threads - 1) / num_threads;
        size_t beg = std::min(nu, tid * chunk);
        size_t end = std::min(nu, beg + chunk);

        for (size_t u = beg; u < end; ++u) {
            const std::string& seq = prev_unitigs[u].seq;
            if ((int)seq.size() < k) continue;
            uint16_t w_cov = (uint16_t)std::clamp<int>((int)std::round(prev_unitigs[u].cov), 2, 1000);
            Kmer<NW> fw, rc;
            fw.clear(); rc.clear();
            int valid_len = 0;
            for (size_t i = 0; i < seq.size(); ++i) {
                uint8_t b = char_to_base(seq[i]);
                if (b >= 4) { valid_len = 0; fw.clear(); rc.clear(); continue; }
                fw = fw.shift_fwd(b, k);
                rc = rc.shift_bwd(3 ^ b, k);
                valid_len++;
                if (valid_len >= k) {
                    const Kmer<NW>& canon = (fw < rc) ? fw : rc;
                    uint64_t h = canon.hash();
                    int s = (int)(h & (NSHARDS - 1));
                    local_buf[s].push_back({canon, (uint16_t)(0x8000U | std::min<uint16_t>(w_cov, 0x7FFFU))});
                }
            }
        }
        for (int s = 0; s < NSHARDS; ++s) {
            if (!local_buf[s].empty()) {
                std::lock_guard<std::mutex> lk(shard_mutex[s]);
                shard_items[s].insert(shard_items[s].end(), local_buf[s].begin(), local_buf[s].end());
            }
        }
    };
    if (!prev_unitigs.empty()) {
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(prev_worker, t);
        for (auto& th : threads) th.join();
    }

    // 2. Scan reads using CountingBloom to collect solid k-mers with count >= 2 in reads
    auto read_worker = [&](int tid) {
        std::vector<std::vector<std::pair<Kmer<NW>, uint16_t>>> local_buf(NSHARDS);
        for (int s = 0; s < NSHARDS; ++s) local_buf[s].reserve(2048);

        size_t nreads = store.num_reads();
        size_t chunk = (nreads + num_threads - 1) / num_threads;
        size_t beg = std::min(nreads, tid * chunk);
        size_t end = std::min(nreads, beg + chunk);

        for (size_t r = beg; r < end; ++r) {
            const uint8_t* ptr = store.read_ptr(r);
            uint32_t L = store.read_len(r);
            if ((int)L < k) continue;
            Kmer<NW> fw, rc;
            fw.clear(); rc.clear();
            int valid_len = 0;
            for (uint32_t i = 0; i < L; ++i) {
                uint8_t byte = ptr[i];
                uint8_t b = byte & 7;
                if (b >= 4) { valid_len = 0; fw.clear(); rc.clear(); continue; }
                fw = fw.shift_fwd(b, k);
                rc = rc.shift_bwd(3 ^ b, k);
                valid_len++;
                if (valid_len >= k) {
                    const Kmer<NW>& canon = (fw < rc) ? fw : rc;
                    uint64_t h = canon.hash();
                    int s = (int)(h & (NSHARDS - 1));
                    uint8_t prev = bloom.inc_and_get_prev(h);
                    if (prev >= 1) {
                        local_buf[s].push_back({canon, 1});
                        if (local_buf[s].size() >= 2048) {
                            std::lock_guard<std::mutex> lk(shard_mutex[s]);
                            shard_items[s].insert(shard_items[s].end(), local_buf[s].begin(), local_buf[s].end());
                            local_buf[s].clear();
                        }
                    }
                }
            }
        }
        for (int s = 0; s < NSHARDS; ++s) {
            if (!local_buf[s].empty()) {
                std::lock_guard<std::mutex> lk(shard_mutex[s]);
                shard_items[s].insert(shard_items[s].end(), local_buf[s].begin(), local_buf[s].end());
            }
        }
    };
    {
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(read_worker, t);
        for (auto& th : threads) th.join();
    }

    // 3. Deduplicate and aggregate each shard in parallel
    std::vector<std::vector<KmerNode<NW>>> shard_nodes(NSHARDS);
    auto agg_worker = [&](int tid) {
        for (int s = tid; s < NSHARDS; s += num_threads) {
            auto& vec = shard_items[s];
            std::sort(vec.begin(), vec.end(), [](const auto& a, const auto& b) {
                return a.first < b.first;
            });
            auto& out = shard_nodes[s];
            out.reserve(vec.size() / 2 + 16);
            for (size_t i = 0; i < vec.size(); ) {
                size_t j = i;
                uint32_t read_obs = 0;
                uint16_t prev_cov = 0;
                while (j < vec.size() && vec[j].first == vec[i].first) {
                    uint16_t c = vec[j].second;
                    if (c & 0x8000U) {
                        prev_cov = std::max<uint16_t>(prev_cov, c & 0x7FFFU);
                    } else {
                        read_obs += c;
                    }
                    j++;
                }
                uint32_t total_cnt = 0;
                uint8_t fl = 0;
                if (prev_cov == 0) {
                    if (read_obs > 0) total_cnt = read_obs + 1;
                } else {
                    if (read_obs > 0) {
                        total_cnt = std::max<uint32_t>(read_obs + 1, prev_cov);
                    } else {
                        total_cnt = prev_cov;
                        fl = 4; // bit 2 = from_prev_only (less than 2x direct read support at this k)
                    }
                }
                if (total_cnt >= 2) {
                    out.push_back({vec[i].first, (uint16_t)std::min<uint32_t>(65535, total_cnt), {0, 0}, fl});
                }
                i = j;
            }
            std::vector<std::pair<Kmer<NW>, uint16_t>>().swap(vec);
        }
    };
    {
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(agg_worker, t);
        for (auto& th : threads) th.join();
    }

    KmerGraph<NW> graph(k);
    size_t total_nodes = 0;
    for (int s = 0; s < NSHARDS; ++s) total_nodes += shard_nodes[s].size();
    graph.nodes.reserve(total_nodes + (enable_mercy ? total_nodes / 5 : 0));
    for (int s = 0; s < NSHARDS; ++s) {
        graph.nodes.insert(graph.nodes.end(), shard_nodes[s].begin(), shard_nodes[s].end());
        std::vector<KmerNode<NW>>().swap(shard_nodes[s]);
    }
    graph.index_nodes(num_threads);
    graph.compute_adjacency(num_threads);

    // 4. Mercy k-mer discovery: require >= 6 bp true sequence overlap between solid dead-end k-mers
    if (enable_mercy) {
        int max_mercy_run = std::max(4, k - 7);
        std::vector<std::vector<Kmer<NW>>> mercy_shards(NSHARDS);
        auto mercy_worker = [&](int tid) {
            std::vector<std::vector<Kmer<NW>>> local_mercy(NSHARDS);
            size_t nreads = store.num_reads();
            size_t chunk = (nreads + num_threads - 1) / num_threads;
            size_t beg = std::min(nreads, tid * chunk);
            size_t end = std::min(nreads, beg + chunk);

            struct ReadKmer {
                Kmer<NW> canon;
                uint32_t node_id;
                uint8_t dir;
                bool high_qual;
            };
            std::vector<ReadKmer> rk;

            for (size_t r = beg; r < end; ++r) {
                const uint8_t* ptr = store.read_ptr(r);
                uint32_t L = store.read_len(r);
                if ((int)L < k + 6) continue;
                uint32_t nk = L - k + 1;
                rk.resize(nk);
                Kmer<NW> fw, rc;
                fw.clear(); rc.clear();
                bool has_n = false;
                int low_q_window = 0;
                for (uint32_t i = 0; i < L; ++i) {
                    uint8_t byte = ptr[i];
                    uint8_t b = byte & 7;
                    if (b >= 4) { has_n = true; break; }
                    if (!(byte & 8)) low_q_window++;
                    if ((int)i >= k && !(ptr[i - k] & 8)) low_q_window--;
                    fw = fw.shift_fwd(b, k);
                    rc = rc.shift_bwd(3 ^ b, k);
                    if ((int)i >= k - 1) {
                        uint32_t kp = i - (k - 1);
                        bool is_c = (fw < rc);
                        const Kmer<NW>& c = is_c ? fw : rc;
                        uint32_t nid = graph.find_node(c);
                        uint8_t dir = (nid != UINT32_MAX) ? (is_c ? 0 : 1) : 0;
                        rk[kp] = {c, nid, dir, (low_q_window == 0)};
                    }
                }
                if (has_n) continue;

                for (uint32_t i = 0; i + 1 < nk; ++i) {
                    if (rk[i].node_id != UINT32_MAX && rk[i + 1].node_id == UINT32_MAX) {
                        if (graph.out_deg({rk[i].node_id, rk[i].dir}) != 0) continue;
                        uint32_t j = i + 1;
                        bool all_hq = true;
                        while (j < nk && rk[j].node_id == UINT32_MAX) {
                            if (!rk[j].high_qual) all_hq = false;
                            j++;
                        }
                        if (all_hq && j < nk && (int)(j - i - 1) <= max_mercy_run) {
                            if (graph.in_deg({rk[j].node_id, rk[j].dir}) == 0) {
                                uint16_t cu = graph.nodes[rk[i].node_id].count;
                                uint16_t cv = graph.nodes[rk[j].node_id].count;
                                if (cu <= 8 && cv <= 8) {
                                    for (uint32_t m = i + 1; m < j; ++m) {
                                        uint64_t h = rk[m].canon.hash();
                                        local_mercy[h & (NSHARDS - 1)].push_back(rk[m].canon);
                                    }
                                }
                            }
                        }
                        i = j - 1;
                    }
                }
            }
            for (int s = 0; s < NSHARDS; ++s) {
                if (!local_mercy[s].empty()) {
                    std::lock_guard<std::mutex> lk(shard_mutex[s]);
                    mercy_shards[s].insert(mercy_shards[s].end(), local_mercy[s].begin(), local_mercy[s].end());
                }
            }
        };
        {
            std::vector<std::thread> threads;
            for (int t = 0; t < num_threads; ++t) threads.emplace_back(mercy_worker, t);
            for (auto& th : threads) th.join();
        }
        size_t added_mercy = 0;
        for (int s = 0; s < NSHARDS; ++s) {
            auto& mv = mercy_shards[s];
            std::sort(mv.begin(), mv.end());
            mv.erase(std::unique(mv.begin(), mv.end()), mv.end());
            for (const auto& mk : mv) {
                if (graph.find_node(mk) == UINT32_MAX) {
                    graph.nodes.push_back({mk, 2, {0, 0}, 0});
                    added_mercy++;
                }
            }
        }
        if (added_mercy > 0) {
            graph.index_nodes(num_threads);
            graph.compute_adjacency(num_threads);
        }
        std::cerr << "[k=" << k << "] Solid k-mers: " << total_nodes << ", mercy k-mers: " << added_mercy << "\n";
    } else {
        std::cerr << "[k=" << k << "] Solid k-mers: " << total_nodes << "\n";
    }

    // 5. Conservative Graph Simplification (remove prev_unitig overhang stubs and low-cov error tips without touching ~3.5x species)
    using DirState = typename KmerGraph<NW>::DirState;

    auto clip_tips_and_bridges = [&](int max_tip_len) -> size_t {
        std::vector<std::vector<uint32_t>> thread_deleted(num_threads);
        auto worker = [&](int tid) {
            size_t n = graph.nodes.size();
            size_t chunk = (n + num_threads - 1) / num_threads;
            size_t beg = std::min(n, tid * chunk);
            size_t end = std::min(n, beg + chunk);
            auto& del = thread_deleted[tid];

            std::vector<uint32_t> chain;
            for (size_t i = beg; i < end; ++i) {
                if (graph.nodes[i].flags & 1) continue;
                for (uint8_t d = 0; d < 2; ++d) {
                    DirState s{(uint32_t)i, d};
                    if (graph.in_deg(s) == 0 && graph.out_deg(s) <= 1) {
                        chain.clear();
                        DirState cur = s;
                        uint64_t cov_sum = 0;
                        bool any_from_prev_only = false;
                        bool connects_to_branch = false;
                        DirState branch_target{UINT32_MAX, 0};

                        while (true) {
                            chain.push_back(cur.id);
                            cov_sum += graph.nodes[cur.id].count;
                            if (graph.nodes[cur.id].flags & 4) any_from_prev_only = true;
                            if ((int)chain.size() > max_tip_len) break;
                            int odeg = graph.out_deg(cur);
                            if (odeg != 1) break;
                            uint8_t b = (uint8_t)__builtin_ctz(graph.nodes[cur.id].adj[cur.dir]);
                            DirState nxt = graph.step_forward(cur, b);
                            if (nxt.id == UINT32_MAX) break;
                            if (graph.in_deg(nxt) > 1) {
                                connects_to_branch = true;
                                branch_target = nxt;
                                break;
                            }
                            cur = nxt;
                        }
                        if (connects_to_branch && (int)chain.size() <= max_tip_len) {
                            float tip_cov = (float)cov_sum / chain.size();
                            DirState rc_target = graph.flip(branch_target);
                            uint8_t in_mask = graph.nodes[rc_target.id].adj[rc_target.dir];
                            bool should_clip = false;
                            for (uint8_t b = 0; b < 4; ++b) {
                                if (!((in_mask >> b) & 1)) continue;
                                DirState alt = graph.step_forward(rc_target, b);
                                if (alt.id == UINT32_MAX || alt.id == chain.back()) continue;
                                DirState acur = alt;
                                int alen = 1;
                                uint64_t acov = graph.nodes[acur.id].count;
                                bool alt_any_prev_only = (graph.nodes[acur.id].flags & 4) != 0;
                                while (alen <= (int)chain.size() + 8 && graph.out_deg(acur) == 1) {
                                    uint8_t ab = (uint8_t)__builtin_ctz(graph.nodes[acur.id].adj[acur.dir]);
                                    DirState anxt = graph.step_forward(acur, ab);
                                    if (anxt.id == UINT32_MAX) break;
                                    acur = anxt;
                                    acov += graph.nodes[acur.id].count;
                                    if (graph.nodes[acur.id].flags & 4) alt_any_prev_only = true;
                                    alen++;
                                }
                                float alt_avg = (float)acov / alen;
                                if (any_from_prev_only) {
                                    // Dead-end stub with missing read support at step k: clip if alternative branch is longer, solid, or higher coverage
                                    if (!alt_any_prev_only || alen > (int)chain.size() || alt_avg >= tip_cov) {
                                        should_clip = true;
                                        break;
                                    }
                                } else {
                                    // Solid read-supported tip at step k: only clip short sequencing error tips, never ~3.5x species branches!
                                    if ((int)chain.size() <= k + 5 &&
                                        ((tip_cov <= 2.3f && alt_avg >= tip_cov * 2.0f) ||
                                         (tip_cov <= alt_avg * 0.22f && alt_avg >= tip_cov * 4.0f && (int)chain.size() <= k))) {
                                        should_clip = true;
                                        break;
                                    }
                                }
                            }
                            if (should_clip) {
                                del.insert(del.end(), chain.begin(), chain.end());
                            }
                        }
                    }
                }
            }
        };
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(worker, t);
        for (auto& th : threads) th.join();

        std::vector<uint32_t> all_del;
        for (int t = 0; t < num_threads; ++t) {
            all_del.insert(all_del.end(), thread_deleted[t].begin(), thread_deleted[t].end());
        }
        if (!all_del.empty()) {
            graph.update_deleted_neighbors(all_del);
        }
        return all_del.size();
    };

    auto pop_bubbles_and_chimeric = [&]() -> size_t {
        std::vector<std::vector<uint32_t>> thread_deleted(num_threads);
        int max_bubble_len = 2 * k + 20;
        auto worker = [&](int tid) {
            size_t n = graph.nodes.size();
            size_t chunk = (n + num_threads - 1) / num_threads;
            size_t beg = std::min(n, tid * chunk);
            size_t end = std::min(n, beg + chunk);
            auto& del = thread_deleted[tid];

            struct BranchPath {
                std::vector<uint32_t> internal_nodes;
                DirState end_state;
                float avg_cov;
                bool any_prev_only;
                std::string seq;
            };

            for (size_t i = beg; i < end; ++i) {
                if (graph.nodes[i].flags & 1) continue;
                for (uint8_t d = 0; d < 2; ++d) {
                    DirState u{(uint32_t)i, d};
                    int odeg = graph.out_deg(u);
                    if (odeg < 2) continue;

                    uint8_t mask = graph.nodes[u.id].adj[u.dir];
                    std::vector<BranchPath> paths;
                    for (uint8_t b = 0; b < 4; ++b) {
                        if (!((mask >> b) & 1)) continue;
                        DirState cur = graph.step_forward(u, b);
                        if (cur.id == UINT32_MAX || graph.in_deg(cur) != 1) continue;
                        BranchPath bp;
                        uint64_t cov_sum = 0;
                        bp.any_prev_only = false;
                        bp.seq.push_back(BASE_CHARS[b]);
                        bool converged = false;
                        while ((int)bp.internal_nodes.size() <= max_bubble_len) {
                            bp.internal_nodes.push_back(cur.id);
                            cov_sum += graph.nodes[cur.id].count;
                            if (graph.nodes[cur.id].flags & 4) bp.any_prev_only = true;
                            if (graph.out_deg(cur) != 1) break;
                            uint8_t nb = (uint8_t)__builtin_ctz(graph.nodes[cur.id].adj[cur.dir]);
                            DirState nxt = graph.step_forward(cur, nb);
                            if (nxt.id == UINT32_MAX) break;
                            bp.seq.push_back(BASE_CHARS[nb]);
                            if (graph.in_deg(nxt) > 1) {
                                bp.end_state = nxt;
                                converged = true;
                                break;
                            }
                            if (graph.out_deg(nxt) != 1) break;
                            cur = nxt;
                        }
                        if (converged && !bp.internal_nodes.empty()) {
                            bp.avg_cov = (float)cov_sum / bp.internal_nodes.size();
                            paths.push_back(std::move(bp));
                        }
                    }

                    // 1) Low-coverage chimeric bridge removal between two high-coverage branching junctions
                    for (const auto& bp : paths) {
                        float end_cov = (float)graph.nodes[bp.end_state.id].count;
                        float u_cov = (float)graph.nodes[u.id].count;
                        if ((int)bp.internal_nodes.size() <= k + 10 &&
                            ((bp.any_prev_only && std::min(u_cov, end_cov) >= bp.avg_cov * 1.8f) ||
                             (bp.avg_cov <= std::max(2.3f, 0.22f * std::min(u_cov, end_cov)) &&
                              std::min(u_cov, end_cov) >= bp.avg_cov * 2.5f))) {
                            del.insert(del.end(), bp.internal_nodes.begin(), bp.internal_nodes.end());
                        }
                    }

                    // 2) Abundance-ratio bubble popping
                    for (size_t a = 0; a < paths.size(); ++a) {
                        for (size_t b = a + 1; b < paths.size(); ++b) {
                            if (paths[a].end_state != paths[b].end_state) continue;
                            int la = (int)paths[a].seq.size();
                            int lb = (int)paths[b].seq.size();
                            if (std::abs(la - lb) > 4) continue;
                            int min_l = std::min(la, lb);
                            int mm = std::abs(la - lb);
                            for (int p = 0; p < min_l; ++p) {
                                if (paths[a].seq[p] != paths[b].seq[p]) mm++;
                            }
                            if (mm <= std::max(3, min_l / 12)) {
                                size_t loser = (paths[a].avg_cov >= paths[b].avg_cov) ? b : a;
                                size_t winner = (loser == a) ? b : a;
                                if ((paths[loser].any_prev_only && !paths[winner].any_prev_only) ||
                                    (paths[loser].avg_cov <= std::max(2.3f, paths[winner].avg_cov * 0.35f) &&
                                     paths[winner].avg_cov >= paths[loser].avg_cov * 2.0f)) {
                                    del.insert(del.end(), paths[loser].internal_nodes.begin(), paths[loser].internal_nodes.end());
                                }
                            }
                        }
                    }
                }
            }
        };
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(worker, t);
        for (auto& th : threads) th.join();

        std::vector<uint32_t> all_del;
        for (int t = 0; t < num_threads; ++t) {
            all_del.insert(all_del.end(), thread_deleted[t].begin(), thread_deleted[t].end());
        }
        if (!all_del.empty()) {
            graph.update_deleted_neighbors(all_del);
        }
        return all_del.size();
    };

    for (int iter = 0; iter < 3; ++iter) {
        size_t r1 = clip_tips_and_bridges(2 * k);
        size_t r2 = pop_bubbles_and_chimeric();
        if (r1 + r2 == 0) break;
    }

    // 6. Extract Maximal Non-Branching Paths (Unitigs)
    auto is_chain_start = [&](DirState s) -> bool {
        int ideg = graph.in_deg(s);
        if (ideg != 1) return true;
        DirState rc_s = graph.flip(s);
        uint8_t b = (uint8_t)__builtin_ctz(graph.nodes[rc_s.id].adj[rc_s.dir]);
        DirState pred_rc = graph.step_forward(rc_s, b);
        if (pred_rc.id == UINT32_MAX || pred_rc.id == s.id) return true;
        DirState pred = graph.flip(pred_rc);
        return graph.out_deg(pred) != 1;
    };

    std::vector<Unitig> unitigs;
    auto walk_from = [&](DirState start_state) {
        if (graph.nodes[start_state.id].flags & 3) return;
        std::vector<DirState> chain;
        DirState cur = start_state;
        uint64_t cov_sum = 0;
        bool closed_cycle = false;
        while (true) {
            graph.nodes[cur.id].flags |= 2;
            chain.push_back(cur);
            cov_sum += graph.nodes[cur.id].count;
            if (graph.out_deg(cur) != 1) break;
            uint8_t b = (uint8_t)__builtin_ctz(graph.nodes[cur.id].adj[cur.dir]);
            DirState nxt = graph.step_forward(cur, b);
            if (nxt.id == UINT32_MAX) break;
            if (nxt == start_state) {
                closed_cycle = true;
                break;
            }
            if (graph.nodes[nxt.id].flags & 3) break;
            if (graph.in_deg(nxt) != 1) break;
            cur = nxt;
        }

        std::string seq;
        seq.reserve(chain.size() + k + 2);
        if (!is_final_step && graph.in_deg(start_state) == 1) {
            DirState rc_s = graph.flip(start_state);
            uint8_t b = (uint8_t)__builtin_ctz(graph.nodes[rc_s.id].adj[rc_s.dir]);
            seq.push_back(BASE_CHARS[3 ^ b]);
        }
        Kmer<NW> first_kmer = (start_state.dir == 0) ? graph.nodes[start_state.id].key
                                                     : graph.nodes[start_state.id].key.revcomp(k);
        seq += first_kmer.to_string(k);
        for (size_t idx = 1; idx < chain.size(); ++idx) {
            Kmer<NW> km = (chain[idx].dir == 0) ? graph.nodes[chain[idx].id].key
                                                : graph.nodes[chain[idx].id].key.revcomp(k);
            seq.push_back(BASE_CHARS[km.get_base(k - 1, k)]);
        }
        if (!is_final_step && graph.out_deg(chain.back()) == 1) {
            uint8_t b = (uint8_t)__builtin_ctz(graph.nodes[chain.back().id].adj[chain.back().dir]);
            seq.push_back(BASE_CHARS[b]);
        }
        if (is_final_step && closed_cycle && (int)seq.size() >= 500 + (k - 1)) {
            seq.resize(seq.size() - (k - 1));
        }
        if ((int)seq.size() >= k) {
            float avg_cov = (float)cov_sum / chain.size();
            unitigs.push_back({std::move(seq), avg_cov});
        }
    };

    for (size_t i = 0; i < graph.nodes.size(); ++i) {
        if (graph.nodes[i].flags & 3) continue;
        for (uint8_t d = 0; d < 2; ++d) {
            DirState s{(uint32_t)i, d};
            if (is_chain_start(s)) {
                walk_from(s);
                break;
            }
        }
    }
    for (size_t i = 0; i < graph.nodes.size(); ++i) {
        if (graph.nodes[i].flags & 3) continue;
        walk_from({(uint32_t)i, 0});
    }

    std::cerr << "[k=" << k << "] Extracted " << unitigs.size() << " unitigs in " << (now_sec() - t0) << "s\n";
    return unitigs;
}

// ============================================================================
// Post-Processing: Junction Overlap Trimming & Containment Deduplication
// ============================================================================
static std::vector<std::string> deduplicate_and_trim_contigs(std::vector<Unitig>& raw_unitigs, int k_final) {
    std::vector<Unitig> filtered;
    filtered.reserve(raw_unitigs.size());
    for (auto& u : raw_unitigs) {
        trim_single_hairpin(u.seq, 200);
        // Also trim exact circular wrap-around suffixes (up to k_final + 50 bp)
        int L = (int)u.seq.size();
        if (L >= 500 + 25) {
            int max_ovl = std::min(k_final + 50, L - 500);
            for (int ovl = max_ovl; ovl >= 25; --ovl) {
                if (u.seq.compare(0, ovl, u.seq, L - ovl, ovl) == 0) {
                    u.seq.resize(L - ovl);
                    break;
                }
            }
        }
        if ((int)u.seq.size() >= 500) {
            filtered.push_back(std::move(u));
        }
    }
    std::sort(filtered.begin(), filtered.end(), [](const Unitig& a, const Unitig& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
        return a.cov > b.cov;
    });

    const int KD = 31;
    const uint64_t mask = (1ULL << (2 * KD)) - 1ULL;
    size_t total_bp = 0;
    for (const auto& u : filtered) total_bp += u.seq.size();
    size_t cap = 1024;
    while (cap < total_bp * 2 + 1024) cap <<= 1;
    std::vector<uint64_t> seen_set(cap, UINT64_MAX);
    uint64_t smask = cap - 1;

    auto has_kmer = [&](uint64_t canon) -> bool {
        uint64_t h = canon * 0x9e3779b97f4a7c15ULL;
        uint64_t pos = (h >> 12) & smask;
        while (true) {
            uint64_t v = seen_set[pos];
            if (v == UINT64_MAX) return false;
            if (v == canon) return true;
            pos = (pos + 1) & smask;
        }
    };

    auto add_kmer = [&](uint64_t canon) {
        uint64_t h = canon * 0x9e3779b97f4a7c15ULL;
        uint64_t pos = (h >> 12) & smask;
        while (true) {
            uint64_t v = seen_set[pos];
            if (v == canon) return;
            if (v == UINT64_MAX) {
                seen_set[pos] = canon;
                return;
            }
            pos = (pos + 1) & smask;
        }
    };

    std::vector<std::string> final_contigs;
    std::vector<uint8_t> kmer_seen;
    for (auto& u : filtered) {
        const std::string& s = u.seq;
        int L = (int)s.size();
        if (L < 500) continue;
        int nk = L - KD + 1;
        kmer_seen.assign(nk, 0);

        uint64_t fw = 0, rc = 0;
        int seen_cnt = 0;
        for (int i = 0; i < L; ++i) {
            uint8_t b = char_to_base(s[i]);
            if (b >= 4) b = 0;
            fw = ((fw << 2) | b) & mask;
            rc = (rc >> 2) | ((uint64_t)(3 ^ b) << (2 * (KD - 1)));
            if (i >= KD - 1) {
                uint64_t c = (fw < rc) ? fw : rc;
                if (has_kmer(c)) {
                    kmer_seen[i - KD + 1] = 1;
                    seen_cnt++;
                }
            }
        }

        if (seen_cnt > nk * 0.80) continue;

        int trim_left = 0;
        while (trim_left < nk && trim_left < k_final + 20 && kmer_seen[trim_left]) {
            trim_left++;
        }
        if (trim_left > 0) {
            trim_left = std::min(k_final, trim_left + KD - 1);
        }

        int trim_right = 0;
        while (trim_right < nk && trim_right < k_final + 20 && kmer_seen[nk - 1 - trim_right]) {
            trim_right++;
        }
        if (trim_right > 0) {
            trim_right = std::min(k_final, trim_right + KD - 1);
        }

        if (L - trim_left - trim_right < 500) continue;
        std::string trimmed = s.substr(trim_left, L - trim_left - trim_right);

        fw = 0; rc = 0;
        for (int i = 0; i < L; ++i) {
            uint8_t b = char_to_base(s[i]);
            if (b >= 4) b = 0;
            fw = ((fw << 2) | b) & mask;
            rc = (rc >> 2) | ((uint64_t)(3 ^ b) << (2 * (KD - 1)));
            if (i >= KD - 1) {
                add_kmer((fw < rc) ? fw : rc);
            }
        }

        final_contigs.push_back(std::move(trimmed));
    }
    return final_contigs;
}

// ============================================================================
// Short-Read Assembly Pipeline
// ============================================================================
static std::vector<std::string> assemble_short_reads(const std::vector<std::string>& files, int num_threads) {
    double t0 = now_sec();
    ReadStore store;
    store.data.reserve(250 * 1024 * 1024);
    store.offsets.reserve(2000000);

    if (files.size() >= 2 && files.size() % 2 == 0) {
        for (size_t i = 0; i < files.size(); i += 2) {
            load_paired_fastq(files[i], files[i + 1], store);
        }
    } else {
        for (const auto& f : files) {
            load_single_fastq(f, store);
        }
    }
    std::cerr << "[Short] Loaded " << store.num_reads() << " merged/trimmed reads (" << store.data.size() << " bp) in " << (now_sec() - t0) << "s\n";

    error_correct_reads(store, num_threads);

    std::vector<Unitig> unitigs;
    unitigs = run_k_step<1>(21, store, unitigs, num_threads, true, false);
    unitigs = run_k_step<1>(31, store, unitigs, num_threads, true, false);
    unitigs = run_k_step<2>(47, store, unitigs, num_threads, false, false);
    unitigs = run_k_step<2>(63, store, unitigs, num_threads, false, false);
    unitigs = run_k_step<3>(85, store, unitigs, num_threads, false, false);
    unitigs = run_k_step<4>(107, store, unitigs, num_threads, false, true);

    auto final_contigs = deduplicate_and_trim_contigs(unitigs, 107);
    std::cerr << "[Short] Final contigs (>=500bp): " << final_contigs.size() << " in total " << (now_sec() - t0) << "s\n";
    return final_contigs;
}

// ============================================================================
// Long-Read Assembly Pipeline (HPC Universe Minimizers + Multi-km MDBG + Polishing)
// ============================================================================
struct MinHit {
    uint32_t min_id; // bits 0..29: canonical 15-mer in HPC space; bit 30: strand (0 or 1); bit 31: healed flag
    uint32_t pos;    // 0-based start coordinate in raw read
};

struct LongReadStore {
    std::vector<uint64_t> packed_bases;
    std::vector<uint64_t> read_offsets;
    std::vector<uint32_t> read_lens;

    size_t num_reads() const { return read_lens.size(); }

    void append_read(const std::string& seq) {
        if (read_offsets.empty()) read_offsets.push_back(0);
        uint32_t L = (uint32_t)seq.size();
        uint64_t start_base = read_offsets.back();
        uint64_t end_base = start_base + L;
        size_t req_words = (size_t)((end_base + 31ULL) >> 5);
        if (packed_bases.size() < req_words) {
            packed_bases.resize(req_words, 0ULL);
        }
        for (uint32_t i = 0; i < L; ++i) {
            uint8_t b = char_to_base(seq[i]);
            if (b >= 4) b = 0;
            uint64_t bit_idx = (start_base + i) << 1;
            packed_bases[bit_idx >> 6] |= ((uint64_t)b) << (bit_idx & 63);
        }
        read_lens.push_back(L);
        read_offsets.push_back(end_base);
    }

    inline uint8_t get_base(size_t read_id, uint32_t pos) const {
        uint64_t bit_idx = (read_offsets[read_id] + pos) << 1;
        return (uint8_t)((packed_bases[bit_idx >> 6] >> (bit_idx & 63)) & 3ULL);
    }

    // Returns the raw coordinate just after the hpc_len-th homopolymer run starting at start_pos
    inline uint32_t get_hpc_run_end(size_t read_id, uint32_t start_pos, int hpc_len = 15) const {
        uint32_t rlen = read_lens[read_id];
        if (start_pos >= rlen) return rlen;
        int runs = 1;
        uint8_t prev_b = get_base(read_id, start_pos);
        uint32_t p = start_pos + 1;
        while (p < rlen) {
            uint8_t b = get_base(read_id, p);
            if (b != prev_b) {
                if (runs >= hpc_len) break;
                runs++;
                prev_b = b;
            }
            p++;
        }
        return p;
    }

    inline std::string extract_slice(size_t read_id, uint32_t start_pos, uint32_t end_pos, bool rc) const {
        uint32_t rlen = read_lens[read_id];
        if (start_pos >= end_pos || end_pos > rlen) return "";
        uint32_t len = end_pos - start_pos;
        std::string s(len, 'A');
        if (!rc) {
            for (uint32_t i = 0; i < len; ++i) {
                s[i] = BASE_CHARS[get_base(read_id, start_pos + i)];
            }
        } else {
            for (uint32_t i = 0; i < len; ++i) {
                s[i] = BASE_CHARS[3 ^ get_base(read_id, end_pos - 1 - i)];
            }
        }
        return s;
    }
};

static inline uint64_t mix64_min(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static inline uint32_t rc_min_id(uint32_t m) {
    return (m & 0x7FFFFFFFU) ^ (1U << 30);
}

static std::string decode_hpc_minimizer(uint32_t m_oriented, int l = 15) {
    uint32_t canon = m_oriented & 0x3FFFFFFFU;
    bool is_rc = ((m_oriented >> 30) & 1U) != 0;
    std::string s(l, 'A');
    if (!is_rc) {
        for (int i = 0; i < l; ++i) {
            uint8_t b = (canon >> (2 * (l - 1 - i))) & 3U;
            s[i] = BASE_CHARS[b];
        }
    } else {
        for (int i = 0; i < l; ++i) {
            uint8_t b = 3U ^ ((canon >> (2 * i)) & 3U);
            s[i] = BASE_CHARS[b];
        }
    }
    return s;
}

static void extract_read_minimizers(
    const LongReadStore& store,
    std::vector<std::vector<MinHit>>& read_mins,
    int num_threads
) {
    constexpr int L_MIN = 19; // 38-bit canonical HPC 19-mer (odd -> zero palindromes, 7.75e8 universe)
    constexpr uint64_t MASK = (1ULL << (2 * L_MIN)) - 1ULL;
    constexpr uint64_t HASH_THRESH = UINT64_MAX / 50ULL; // ~1 minimizer per 68 raw bp

    size_t n_reads = store.num_reads();
    read_mins.assign(n_reads, {});

    std::atomic<size_t> next_idx{0};
    auto worker = [&]() {
        std::vector<uint32_t> hpc_pos;
        hpc_pos.reserve(32768);
        while (true) {
            size_t r = next_idx.fetch_add(256, std::memory_order_relaxed);
            if (r >= n_reads) break;
            size_t r_end = std::min(n_reads, r + 256);
            for (size_t idx = r; idx < r_end; ++idx) {
                uint32_t rlen = store.read_lens[idx];
                if (rlen < 200) continue;
                hpc_pos.clear();
                uint64_t fw = 0, rc = 0;
                uint8_t prev_b = 255;
                int hpc_cnt = 0;
                auto& out = read_mins[idx];
                out.reserve(rlen / 55 + 8);
                for (uint32_t p = 0; p < rlen; ++p) {
                    uint8_t b = store.get_base(idx, p);
                    if (b != prev_b) {
                        prev_b = b;
                        hpc_pos.push_back(p);
                        fw = ((fw << 2) | b) & MASK;
                        rc = (rc >> 2) | ((uint64_t)(3U ^ b) << (2 * (L_MIN - 1)));
                        hpc_cnt++;
                        if (hpc_cnt >= L_MIN) {
                            uint64_t canon = (fw < rc) ? fw : rc;
                            if (mix64_min(canon) <= HASH_THRESH) {
                                uint32_t start_p = hpc_pos[hpc_cnt - L_MIN];
                                uint32_t id30 = (uint32_t)(mix64_min(canon ^ 0x9e3779b97f4a7c15ULL) & 0x3FFFFFFFULL);
                                if (id30 == 0x3FFFFFFFU) id30 ^= 1U;
                                uint32_t strand = (fw < rc) ? 0U : 1U;
                                out.push_back({id30 | (strand << 30), start_p});
                            }
                        }
                    }
                }
            }
        }
    };

    std::vector<std::thread> threads;
    for (int t = 0; t < num_threads; ++t) threads.emplace_back(worker);
    for (auto& th : threads) th.join();
}

// Filter out singleton/error minimizers and perform distance-constrained skip/insertion/substitution healing
static void filter_and_heal_read_minimizers(
    std::vector<std::vector<MinHit>>& raw_mins,
    std::vector<std::vector<MinHit>>& healed_mins,
    int num_threads
) {
    size_t n_reads = raw_mins.size();

    // 1. Count global occurrences of each 30-bit canonical minimizer
    size_t total_hits = 0;
    for (const auto& v : raw_mins) total_hits += v.size();
    size_t cap = 1024;
    while (cap < total_hits / 2) cap <<= 1;
    uint64_t mask = cap - 1;
    std::vector<uint32_t> min_keys(cap, UINT32_MAX);
    std::vector<uint32_t> min_cnts(cap, 0);

    for (const auto& v : raw_mins) {
        for (const auto& h : v) {
            uint32_t c = h.min_id & 0x3FFFFFFFU;
            uint64_t slot = mix64_min(c) & mask;
            while (true) {
                if (min_keys[slot] == UINT32_MAX) {
                    min_keys[slot] = c;
                    min_cnts[slot] = 1;
                    break;
                } else if (min_keys[slot] == c) {
                    if (min_cnts[slot] < UINT32_MAX) min_cnts[slot]++;
                    break;
                }
                slot = (slot + 1) & mask;
            }
        }
    }

    auto get_min_cnt = [&](uint32_t c) -> uint32_t {
        uint64_t slot = mix64_min(c) & mask;
        while (min_keys[slot] != UINT32_MAX) {
            if (min_keys[slot] == c) return min_cnts[slot];
            slot = (slot + 1) & mask;
        }
        return 0;
    };

    // Strip singleton/rare error minimizers from raw_mins
    std::atomic<size_t> next_r{0};
    auto filter_worker = [&]() {
        std::vector<uint32_t> cnt_buf;
        while (true) {
            size_t r = next_r.fetch_add(256, std::memory_order_relaxed);
            if (r >= n_reads) break;
            size_t r_end = std::min(n_reads, r + 256);
            for (size_t idx = r; idx < r_end; ++idx) {
                auto& v = raw_mins[idx];
                if (v.empty()) continue;
                cnt_buf.clear();
                for (const auto& h : v) cnt_buf.push_back(get_min_cnt(h.min_id & 0x3FFFFFFFU));
                std::nth_element(cnt_buf.begin(), cnt_buf.begin() + cnt_buf.size() / 2, cnt_buf.end());
                uint32_t med = cnt_buf[cnt_buf.size() / 2];
                uint32_t min_thr = std::max<uint32_t>(2, std::min<uint32_t>(3, med / 14));
                size_t w = 0;
                for (size_t i = 0; i < v.size(); ++i) {
                    uint32_t c = get_min_cnt(v[i].min_id & 0x3FFFFFFFU);
                    if (c >= min_thr) {
                        v[w++] = v[i];
                    }
                }
                v.resize(w);
            }
        }
    };
    {
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(filter_worker);
        for (auto& th : threads) th.join();
    }

    healed_mins = raw_mins;

    // 2. Two passes of conservative distance-constrained 2-mer transition healing on healed_mins
    struct OutEdge {
        uint32_t to;
        uint32_t cnt;
        uint32_t mean_dist;
    };

    for (int pass = 0; pass < 2; ++pass) {
        size_t pair_cap = 1024;
        while (pair_cap < total_hits) pair_cap <<= 1;
        uint64_t pmask = pair_cap - 1;
        std::vector<uint64_t> pair_keys(pair_cap, UINT64_MAX);
        std::vector<uint32_t> pair_cnts(pair_cap, 0);
        std::vector<uint64_t> pair_dists(pair_cap, 0);

        auto pack_canon_pair = [](uint32_t u, uint32_t v, bool& is_rc) -> uint64_t {
            uint64_t fw = ((uint64_t)u << 32) | v;
            uint64_t rc = ((uint64_t)rc_min_id(v) << 32) | rc_min_id(u);
            if (fw <= rc) { is_rc = false; return fw; }
            is_rc = true;
            return rc;
        };

        for (const auto& v : healed_mins) {
            if (v.size() < 2) continue;
            for (size_t i = 0; i + 1 < v.size(); ++i) {
                uint32_t u = v[i].min_id & 0x7FFFFFFFU;
                uint32_t w = v[i + 1].min_id & 0x7FFFFFFFU;
                if (v[i + 1].pos <= v[i].pos) continue;
                uint32_t d = v[i + 1].pos - v[i].pos;
                if (d > 2500) continue;
                bool is_rc = false;
                uint64_t key = pack_canon_pair(u, w, is_rc);
                uint64_t slot = mix64_min(key) & pmask;
                while (true) {
                    if (pair_keys[slot] == UINT64_MAX) {
                        pair_keys[slot] = key;
                        pair_cnts[slot] = 1;
                        pair_dists[slot] = d;
                        break;
                    } else if (pair_keys[slot] == key) {
                        pair_cnts[slot]++;
                        pair_dists[slot] += d;
                        break;
                    }
                    slot = (slot + 1) & pmask;
                }
            }
        }

        // Build adjacency list for solid transitions (cnt >= 2)
        size_t node_cap = 1024;
        while (node_cap < cap * 2) node_cap <<= 1;
        uint64_t nmask = node_cap - 1;
        std::vector<uint32_t> node_keys(node_cap, UINT32_MAX);
        std::vector<uint32_t> node_ids(node_cap, UINT32_MAX);
        uint32_t num_nodes = 0;

        auto get_or_add_node = [&](uint32_t u) -> uint32_t {
            uint64_t slot = mix64_min(u) & nmask;
            while (true) {
                if (node_keys[slot] == UINT32_MAX) {
                    node_keys[slot] = u;
                    node_ids[slot] = num_nodes++;
                    return node_ids[slot];
                } else if (node_keys[slot] == u) {
                    return node_ids[slot];
                }
                slot = (slot + 1) & nmask;
            }
        };

        auto find_node = [&](uint32_t u) -> uint32_t {
            uint64_t slot = mix64_min(u) & nmask;
            while (node_keys[slot] != UINT32_MAX) {
                if (node_keys[slot] == u) return node_ids[slot];
                slot = (slot + 1) & nmask;
            }
            return UINT32_MAX;
        };

        std::vector<std::pair<uint32_t, OutEdge>> raw_edges;
        raw_edges.reserve(total_hits / 4);
        for (size_t s = 0; s < pair_cap; ++s) {
            if (pair_keys[s] != UINT64_MAX && pair_cnts[s] >= 2) {
                uint32_t u = (uint32_t)(pair_keys[s] >> 32);
                uint32_t w = (uint32_t)(pair_keys[s] & 0xFFFFFFFFULL);
                uint32_t c = pair_cnts[s];
                uint32_t md = (uint32_t)(pair_dists[s] / c);
                uint32_t uid = get_or_add_node(u);
                raw_edges.push_back({uid, {w, c, md}});
                uint32_t r_w = rc_min_id(w);
                uint32_t r_u = rc_min_id(u);
                if (r_w != u || r_u != w) {
                    uint32_t rwid = get_or_add_node(r_w);
                    raw_edges.push_back({rwid, {r_u, c, md}});
                }
            }
        }

        std::vector<uint32_t> deg(num_nodes + 1, 0);
        for (const auto& e : raw_edges) deg[e.first + 1]++;
        for (uint32_t i = 1; i <= num_nodes; ++i) deg[i] += deg[i - 1];
        std::vector<OutEdge> adj(raw_edges.size());
        std::vector<uint32_t> cur = deg;
        for (const auto& e : raw_edges) adj[cur[e.first]++] = e.second;
        for (uint32_t i = 0; i < num_nodes; ++i) {
            std::sort(adj.begin() + deg[i], adj.begin() + deg[i + 1],
                      [](const OutEdge& a, const OutEdge& b) { return a.cnt > b.cnt; });
        }

        auto query_edge = [&](uint32_t u, uint32_t w, uint32_t& out_cnt, uint32_t& out_dist) {
            bool is_rc = false;
            uint64_t key = pack_canon_pair(u, w, is_rc);
            uint64_t slot = mix64_min(key) & pmask;
            while (pair_keys[slot] != UINT64_MAX) {
                if (pair_keys[slot] == key) {
                    out_cnt = pair_cnts[slot];
                    out_dist = (uint32_t)(pair_dists[slot] / out_cnt);
                    return;
                }
                slot = (slot + 1) & pmask;
            }
            out_cnt = 0;
            out_dist = 0;
        };

        std::atomic<size_t> next_heal{0};
        auto heal_worker = [&]() {
            std::vector<MinHit> next_v;
            while (true) {
                size_t r = next_heal.fetch_add(256, std::memory_order_relaxed);
                if (r >= n_reads) break;
                size_t r_end = std::min(n_reads, r + 256);
                for (size_t idx = r; idx < r_end; ++idx) {
                    auto& v = healed_mins[idx];
                    if (v.size() < 2) continue;

                    // Step A: Heal 1-minimizer substitutions (u -> y -> w => u -> v_alt -> w) and spurious insertions (u -> y -> w => u -> w)
                    next_v.clear();
                    next_v.push_back(v[0]);
                    for (size_t i = 1; i < v.size(); ++i) {
                        if (i + 1 < v.size()) {
                            uint32_t u = next_v.back().min_id & 0x7FFFFFFFU;
                            uint32_t y = v[i].min_id & 0x7FFFFFFFU;
                            uint32_t w = v[i + 1].min_id & 0x7FFFFFFFU;
                            uint32_t pos_u = next_v.back().pos;
                            uint32_t pos_y = v[i].pos;
                            uint32_t pos_w = v[i + 1].pos;
                            if (pos_w > pos_u && pos_w - pos_u <= 2500) {
                                uint32_t c_uy = 0, d_uy = 0, c_yw = 0, d_yw = 0, c_uw = 0, d_uw = 0;
                                query_edge(u, y, c_uy, d_uy);
                                query_edge(y, w, c_yw, d_yw);
                                query_edge(u, w, c_uw, d_uw);
                                uint32_t c_path = std::min(c_uy, c_yw);
                                uint32_t span_uw = pos_w - pos_u;

                                // Check if y is a spurious extra minimizer (only when u->y->w is unsupported and u->w is strong)
                                if (c_path <= 1 && c_uw >= 5 &&
                                    std::abs((int)span_uw - (int)d_uw) <= std::max(18, (int)d_uw / 8)) {
                                    continue; // drop spurious y
                                }

                                // Check if y is a rare error substitution of a much stronger v_alt at same position
                                if (c_path <= 1) {
                                    uint32_t uid = find_node(u);
                                    if (uid != UINT32_MAX) {
                                        uint32_t best_alt = UINT32_MAX;
                                        uint32_t best_c = 4;
                                        for (uint32_t ei = deg[uid]; ei < deg[uid + 1]; ++ei) {
                                            uint32_t cand = adj[ei].to;
                                            if (cand == y || cand == w) continue;
                                            if (adj[ei].cnt <= best_c) break;
                                            uint32_t c2 = 0, d2 = 0;
                                            query_edge(cand, w, c2, d2);
                                            uint32_t c_alt = std::min(adj[ei].cnt, c2);
                                            if (c_alt > best_c) {
                                                int diff1 = std::abs((int)(pos_y - pos_u) - (int)adj[ei].mean_dist);
                                                int diff2 = std::abs((int)(pos_w - pos_y) - (int)d2);
                                                if (diff1 <= 15 && diff2 <= 15) {
                                                    best_c = c_alt;
                                                    best_alt = cand;
                                                }
                                            }
                                        }
                                        if (best_alt != UINT32_MAX) {
                                            next_v.push_back({best_alt | (1U << 31), pos_y});
                                            continue;
                                        }
                                    }
                                }
                            }
                        }
                        next_v.push_back(v[i]);
                    }
                    v.swap(next_v);

                    // Step B: Heal unambiguous 1-minimizer skips (u -> w => u -> m1 -> w) only when direct u->w is absent/singleton
                    next_v.clear();
                    next_v.reserve(v.size() + 16);
                    for (size_t i = 0; i < v.size(); ++i) {
                        next_v.push_back(v[i]);
                        if (i + 1 >= v.size()) break;
                        uint32_t u = v[i].min_id & 0x7FFFFFFFU;
                        uint32_t w = v[i + 1].min_id & 0x7FFFFFFFU;
                        uint32_t pos_u = v[i].pos;
                        uint32_t pos_w = v[i + 1].pos;
                        if (pos_w <= pos_u + 16 || pos_w - pos_u > 2000) continue;
                        uint32_t span = pos_w - pos_u;

                        uint32_t c_uw = 0, d_uw = 0;
                        query_edge(u, w, c_uw, d_uw);
                        if (c_uw >= 2) continue; // never overwrite a solid direct transition

                        uint32_t uid = find_node(u);
                        if (uid == UINT32_MAX) continue;

                        // Try 1-minimizer bridge u -> m1 -> w
                        uint32_t best_m1 = UINT32_MAX, best_d1 = 0, best_c1 = 0, second_c1 = 0;
                        for (uint32_t ei = deg[uid]; ei < deg[uid + 1]; ++ei) {
                            uint32_t m1 = adj[ei].to;
                            if (m1 == w) continue;
                            uint32_t c1 = adj[ei].cnt;
                            uint32_t d1 = adj[ei].mean_dist;
                            if (c1 < 4 || d1 < 8 || d1 >= span - 8) continue;
                            uint32_t c2 = 0, d2 = 0;
                            query_edge(m1, w, c2, d2);
                            if (c2 < 4 || d2 < 8) continue;
                            uint32_t c_bridge = std::min(c1, c2);
                            int dist_err = std::abs((int)(d1 + d2) - (int)span);
                            if (dist_err <= std::max(18, (int)span / 8)) {
                                if (c_bridge > best_c1) {
                                    second_c1 = best_c1;
                                    best_c1 = c_bridge;
                                    best_m1 = m1;
                                    best_d1 = (uint32_t)((uint64_t)span * d1 / (d1 + d2));
                                } else if (c_bridge > second_c1) {
                                    second_c1 = c_bridge;
                                }
                            }
                        }

                        if (best_m1 != UINT32_MAX && best_c1 >= 4 && second_c1 * 3 <= best_c1) {
                            uint32_t interp_pos = pos_u + std::clamp<uint32_t>(best_d1, 5, span - 5);
                            next_v.push_back({best_m1 | (1U << 31), interp_pos});
                        }
                    }
                    v.swap(next_v);
                }
            }
        };

        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(heal_worker);
        for (auto& th : threads) th.join();
    }
}

template <int KM>
struct MinKmer {
    uint32_t m[KM];

    bool operator==(const MinKmer& o) const {
        for (int i = 0; i < KM; ++i) {
            if (m[i] != o.m[i]) return false;
        }
        return true;
    }

    bool operator<(const MinKmer& o) const {
        for (int i = 0; i < KM; ++i) {
            if (m[i] != o.m[i]) return m[i] < o.m[i];
        }
        return false;
    }

    MinKmer revcomp() const {
        MinKmer r;
        for (int i = 0; i < KM; ++i) {
            r.m[i] = rc_min_id(m[KM - 1 - i]);
        }
        return r;
    }

    uint64_t hash() const {
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < KM; ++i) {
            h ^= mix64_min(m[i] + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
        }
        return h;
    }

    // Oriented sequence: dir == 0 -> forward, dir == 1 -> revcomp
    inline uint32_t get(int idx, uint32_t dir) const {
        return (dir == 0) ? m[idx] : rc_min_id(m[KM - 1 - idx]);
    }

    inline uint64_t prefix_hash(uint32_t dir) const {
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < KM - 1; ++i) {
            h ^= mix64_min(get(i, dir) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
        }
        return h;
    }

    inline uint64_t suffix_hash(uint32_t dir) const {
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        for (int i = 1; i < KM; ++i) {
            h ^= mix64_min(get(i, dir) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
        }
        return h;
    }
};

struct MinUnitig {
    std::vector<uint32_t> mins;
    float cov;
};

template <int KM>
static std::vector<MinUnitig> run_mdbg_step(
    const std::vector<std::vector<MinHit>>& healed_mins,
    const std::vector<MinUnitig>& prev_unitigs,
    int num_threads,
    bool is_final_step
) {
    double t0 = now_sec();

    // 1. Collect canonical KM-mers from healed_mins and prev_unitigs
    struct Entry {
        MinKmer<KM> kmer;
        uint16_t cnt;
        uint8_t flags; // bit 0: from_prev
    };

    constexpr int NUM_PARTS = 64;
    std::vector<std::vector<std::vector<Entry>>> thread_parts(num_threads, std::vector<std::vector<Entry>>(NUM_PARTS));

    std::atomic<size_t> next_r{0};
    auto read_worker = [&](int tid) {
        auto& parts = thread_parts[tid];
        for (int p = 0; p < NUM_PARTS; ++p) parts[p].reserve(4096);
        while (true) {
            size_t r = next_r.fetch_add(128, std::memory_order_relaxed);
            if (r >= healed_mins.size()) break;
            size_t r_end = std::min(healed_mins.size(), r + 128);
            for (size_t idx = r; idx < r_end; ++idx) {
                const auto& v = healed_mins[idx];
                if ((int)v.size() < KM) continue;
                for (size_t i = 0; i + KM <= v.size(); ++i) {
                    if (v[i + KM - 1].pos <= v[i].pos || v[i + KM - 1].pos - v[i].pos > (uint32_t)(KM * 500)) continue;
                    MinKmer<KM> fw;
                    for (int j = 0; j < KM; ++j) fw.m[j] = v[i + j].min_id & 0x7FFFFFFFU;
                    MinKmer<KM> rc = fw.revcomp();
                    MinKmer<KM> canon = (fw < rc) ? fw : rc;
                    uint64_t h = canon.hash();
                    parts[h & (NUM_PARTS - 1)].push_back({canon, 1, 0});
                }
            }
        }
    };
    {
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(read_worker, t);
        for (auto& th : threads) th.join();
    }

    // Add prev_unitigs
    for (size_t u = 0; u < prev_unitigs.size(); ++u) {
        const auto& utg = prev_unitigs[u];
        if ((int)utg.mins.size() < KM) continue;
        int tid = (int)(u % num_threads);
        uint16_t cov_w = (uint16_t)std::clamp<int>((int)std::lround(utg.cov), 2, 1000);
        for (size_t i = 0; i + KM <= utg.mins.size(); ++i) {
            MinKmer<KM> fw;
            for (int j = 0; j < KM; ++j) fw.m[j] = utg.mins[i + j] & 0x7FFFFFFFU;
            MinKmer<KM> rc = fw.revcomp();
            MinKmer<KM> canon = (fw < rc) ? fw : rc;
            uint64_t h = canon.hash();
            thread_parts[tid][h & (NUM_PARTS - 1)].push_back({canon, cov_w, 1});
        }
    }

    // 2. Aggregate per partition
    std::vector<std::vector<MinKmer<KM>>> part_kmers(NUM_PARTS);
    std::vector<std::vector<uint16_t>> part_cnts(NUM_PARTS);
    std::vector<std::vector<uint8_t>> part_flags(NUM_PARTS);

    std::atomic<int> next_part{0};
    auto agg_worker = [&]() {
        while (true) {
            int p = next_part.fetch_add(1, std::memory_order_relaxed);
            if (p >= NUM_PARTS) break;
            size_t total = 0;
            for (int t = 0; t < num_threads; ++t) total += thread_parts[t][p].size();
            if (total == 0) continue;

            std::vector<Entry> all;
            all.reserve(total);
            for (int t = 0; t < num_threads; ++t) {
                all.insert(all.end(), thread_parts[t][p].begin(), thread_parts[t][p].end());
                std::vector<Entry>().swap(thread_parts[t][p]);
            }
            std::sort(all.begin(), all.end(), [](const Entry& a, const Entry& b) { return a.kmer < b.kmer; });

            auto& out_k = part_kmers[p];
            auto& out_c = part_cnts[p];
            auto& out_f = part_flags[p];

            size_t i = 0;
            while (i < all.size()) {
                size_t j = i + 1;
                uint32_t read_cnt = 0;
                uint32_t prev_cov = 0;
                uint8_t fl = 0;
                while (j < all.size() && all[j].kmer == all[i].kmer) ++j;
                for (size_t k = i; k < j; ++k) {
                    if (all[k].flags & 1) {
                        fl |= 1;
                        prev_cov = std::max<uint32_t>(prev_cov, all[k].cnt);
                    } else {
                        read_cnt += all[k].cnt;
                    }
                }
                if (read_cnt >= 2 || ((fl & 1) && read_cnt >= 1)) {
                    uint16_t final_cnt = (read_cnt >= 2)
                        ? (uint16_t)std::min<uint32_t>(65535, read_cnt)
                        : (uint16_t)std::min<uint32_t>(65535, std::max<uint32_t>(2, prev_cov));
                    uint8_t node_fl = (read_cnt < 2) ? 4 : 0; // bit 2: from_prev_only
                    out_k.push_back(all[i].kmer);
                    out_c.push_back(final_cnt);
                    out_f.push_back(node_fl);
                }
                i = j;
            }
        }
    };
    {
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(agg_worker);
        for (auto& th : threads) th.join();
    }

    size_t N = 0;
    for (int p = 0; p < NUM_PARTS; ++p) N += part_kmers[p].size();
    std::vector<MinKmer<KM>> nodes;
    std::vector<uint16_t> counts;
    std::vector<uint8_t> flags;
    nodes.reserve(N);
    counts.reserve(N);
    flags.reserve(N);
    for (int p = 0; p < NUM_PARTS; ++p) {
        nodes.insert(nodes.end(), part_kmers[p].begin(), part_kmers[p].end());
        counts.insert(counts.end(), part_cnts[p].begin(), part_cnts[p].end());
        flags.insert(flags.end(), part_flags[p].begin(), part_flags[p].end());
    }

    if (N == 0) return {};

    // 3. Build CSR Prefix Index on (KM-1)-mer prefixes of all 2*N oriented states
    size_t idx_cap = 1024;
    while (idx_cap < N * 4) idx_cap <<= 1;
    uint64_t idx_mask = idx_cap - 1;

    std::vector<uint32_t> bucket_deg(idx_cap + 1, 0);
    for (size_t u = 0; u < N; ++u) {
        for (uint32_t d = 0; d < 2; ++d) {
            uint64_t h = nodes[u].prefix_hash(d) & idx_mask;
            bucket_deg[h + 1]++;
        }
    }
    for (size_t i = 1; i <= idx_cap; ++i) bucket_deg[i] += bucket_deg[i - 1];
    std::vector<uint32_t> prefix_csr(2 * N);
    {
        std::vector<uint32_t> cur = bucket_deg;
        for (size_t u = 0; u < N; ++u) {
            for (uint32_t d = 0; d < 2; ++d) {
                uint64_t h = nodes[u].prefix_hash(d) & idx_mask;
                prefix_csr[cur[h]++] = (uint32_t)((u << 1) | d);
            }
        }
    }

    auto is_deleted = [&](size_t u) -> bool { return (flags[u] & 1) != 0; };

    // Outgoing neighbors of state = (u << 1) | dir_u
    auto get_out_neighbors = [&](uint32_t state, std::vector<uint32_t>& out) {
        out.clear();
        uint32_t u = state >> 1;
        uint32_t dir_u = state & 1U;
        uint64_t h = nodes[u].suffix_hash(dir_u) & idx_mask;
        for (uint32_t idx = bucket_deg[h]; idx < bucket_deg[h + 1]; ++idx) {
            uint32_t cand = prefix_csr[idx];
            uint32_t v = cand >> 1;
            if (is_deleted(v) || v == u) continue;
            uint32_t dir_v = cand & 1U;
            bool match = true;
            for (int j = 0; j < KM - 1; ++j) {
                if (nodes[u].get(j + 1, dir_u) != nodes[v].get(j, dir_v)) {
                    match = false;
                    break;
                }
            }
            if (match) out.push_back(cand);
        }
    };

    auto get_in_neighbors = [&](uint32_t state, std::vector<uint32_t>& in) {
        get_out_neighbors(state ^ 1U, in);
        for (auto& s : in) s ^= 1U;
    };

    // 4. Abundance-Aware Local Edge Filtering: delete error nodes attached to high-coverage branches
    {
        std::vector<uint32_t> nb;
        for (size_t u = 0; u < N; ++u) {
            if (is_deleted(u) || counts[u] < 16) continue;
            for (uint32_t d = 0; d < 2; ++d) {
                get_out_neighbors((uint32_t)((u << 1) | d), nb);
                if (nb.size() < 2) continue;
                uint16_t max_c = 0;
                for (uint32_t s : nb) max_c = std::max(max_c, counts[s >> 1]);
                if (max_c >= counts[u] / 2) {
                    for (uint32_t s : nb) {
                        uint32_t v = s >> 1;
                        if (counts[v] * 10 <= counts[u] && counts[v] <= 3) {
                            flags[v] |= 1; // delete weak error branch
                        }
                    }
                }
            }
        }
    }

    // 5. Iterative Tip Clipping & Bubble Popping in Minimizer Space
    int max_tip_len = KM * 2 + 2;
    for (int iter = 0; iter < 3; ++iter) {
        size_t tips_removed = 0;
        std::vector<uint32_t> out_nb, in_nb, path;
        for (size_t u = 0; u < N; ++u) {
            if (is_deleted(u)) continue;
            for (uint32_t d = 0; d < 2; ++d) {
                uint32_t start_state = (uint32_t)((u << 1) | d);
                get_out_neighbors(start_state, out_nb);
                if (out_nb.size() < 2) continue;

                float max_branch_cov = 0;
                for (uint32_t s : out_nb) max_branch_cov = std::max<float>(max_branch_cov, counts[s >> 1]);

                for (uint32_t s : out_nb) {
                    path.clear();
                    uint32_t cur = s;
                    bool is_tip = false;
                    bool any_prev_only = false;
                    float sum_cov = 0;
                    for (int step = 0; step < max_tip_len; ++step) {
                        uint32_t v = cur >> 1;
                        if (step > 0) {
                            get_in_neighbors(cur, in_nb);
                            if (in_nb.size() != 1) break;
                        }
                        path.push_back(v);
                        sum_cov += counts[v];
                        if (flags[v] & 4) any_prev_only = true;

                        std::vector<uint32_t> next_nb;
                        get_out_neighbors(cur, next_nb);
                        if (next_nb.empty()) {
                            is_tip = true;
                            break;
                        }
                        if (next_nb.size() > 1) break;
                        cur = next_nb[0];
                    }
                    if (is_tip && !path.empty()) {
                        float avg_cov = sum_cov / path.size();
                        if (avg_cov * 2.0f <= max_branch_cov || avg_cov <= 3.0f || (any_prev_only && avg_cov < max_branch_cov)) {
                            for (uint32_t v : path) flags[v] |= 1;
                            tips_removed += path.size();
                        }
                    }
                }
            }
        }

        // Bubble popping: check diverging paths up to 3 * KM steps
        size_t bubbles_popped = 0;
        int max_bub_len = KM * 3;
        for (size_t u = 0; u < N; ++u) {
            if (is_deleted(u)) continue;
            for (uint32_t d = 0; d < 2; ++d) {
                uint32_t start_state = (uint32_t)((u << 1) | d);
                get_out_neighbors(start_state, out_nb);
                if (out_nb.size() < 2 || out_nb.size() > 4) continue;

                struct BPath {
                    std::vector<uint32_t> nodes;
                    uint32_t end_state;
                    float avg_cov;
                };
                std::vector<BPath> bpaths;
                for (uint32_t s : out_nb) {
                    BPath bp;
                    bp.end_state = UINT32_MAX;
                    float sum_c = 0;
                    uint32_t cur = s;
                    for (int step = 0; step < max_bub_len; ++step) {
                        uint32_t v = cur >> 1;
                        get_in_neighbors(cur, in_nb);
                        if (in_nb.size() > 1) {
                            bp.end_state = cur;
                            break;
                        }
                        bp.nodes.push_back(v);
                        sum_c += counts[v];
                        std::vector<uint32_t> next_nb;
                        get_out_neighbors(cur, next_nb);
                        if (next_nb.size() != 1) break;
                        cur = next_nb[0];
                    }
                    if (bp.end_state != UINT32_MAX && !bp.nodes.empty()) {
                        bp.avg_cov = sum_c / bp.nodes.size();
                        bpaths.push_back(std::move(bp));
                    }
                }

                for (size_t i = 0; i < bpaths.size(); ++i) {
                    for (size_t j = i + 1; j < bpaths.size(); ++j) {
                        if (bpaths[i].end_state == bpaths[j].end_state) {
                            size_t loser = (bpaths[i].avg_cov >= bpaths[j].avg_cov) ? j : i;
                            size_t winner = (loser == i) ? j : i;
                            if (bpaths[loser].avg_cov * 1.4f <= bpaths[winner].avg_cov || bpaths[loser].avg_cov <= 4.0f) {
                                for (uint32_t v : bpaths[loser].nodes) flags[v] |= 1;
                                bubbles_popped++;
                            }
                        }
                    }
                }
            }
        }
        if (tips_removed == 0 && bubbles_popped == 0) break;
    }

    // 6. Extract maximal non-branching MinUnitigs
    std::vector<MinUnitig> unitigs;
    std::vector<uint32_t> out_nb, in_nb;

    auto is_visited = [&](size_t u) -> bool { return (flags[u] & 2) != 0; };
    auto mark_visited = [&](size_t u) { flags[u] |= 2; };

    for (size_t u = 0; u < N; ++u) {
        if (is_deleted(u) || is_visited(u)) continue;

        // Walk backward to start of unitig
        uint32_t cur = (uint32_t)(u << 1);
        while (true) {
            get_in_neighbors(cur, in_nb);
            if (in_nb.size() != 1) break;
            uint32_t prev = in_nb[0];
            if (is_visited(prev >> 1) || (prev >> 1) == u) break;
            get_out_neighbors(prev, out_nb);
            if (out_nb.size() != 1) break;
            cur = prev;
        }

        // Walk forward to spell MinUnitig
        MinUnitig utg;
        for (int j = 0; j < KM; ++j) {
            utg.mins.push_back(nodes[cur >> 1].get(j, cur & 1U));
        }
        float sum_cov = counts[cur >> 1];
        size_t n_nodes = 1;
        mark_visited(cur >> 1);

        while (true) {
            get_out_neighbors(cur, out_nb);
            if (out_nb.size() != 1) break;
            uint32_t next = out_nb[0];
            if (is_visited(next >> 1)) break;
            get_in_neighbors(next, in_nb);
            if (in_nb.size() != 1) break;
            mark_visited(next >> 1);
            utg.mins.push_back(nodes[next >> 1].get(KM - 1, next & 1U));
            sum_cov += counts[next >> 1];
            n_nodes++;
            cur = next;
        }
        utg.cov = sum_cov / n_nodes;
        if (is_final_step && utg.mins.size() < (size_t)(KM + 2) && utg.cov < 3.0f) continue;
        unitigs.push_back(std::move(utg));
    }

    std::cerr << "[Long MDBG km=" << KM << "] Solid nodes=" << N << ", unitigs=" << unitigs.size()
              << " in " << (now_sec() - t0) << "s\n";
    return unitigs;
}

// Polish a single interval between consecutive minimizers using HPC + Banded NW + Run-Length Mode/Median Consensus
static std::string polish_interval_slices(const std::vector<std::string>& slices) {
    if (slices.empty()) return "";
    if (slices.size() == 1) return slices[0];

    size_t K = slices.size();
    std::vector<std::string> hpc_seqs(K);
    std::vector<std::vector<uint8_t>> hpc_runs(K);

    for (size_t r = 0; r < K; ++r) {
        const auto& s = slices[r];
        hpc_seqs[r].reserve(s.size());
        hpc_runs[r].reserve(s.size());
        for (char c : s) {
            uint8_t b = char_to_base(c);
            if (b >= 4) b = 0;
            if (hpc_seqs[r].empty() || (uint8_t)hpc_seqs[r].back() != b) {
                hpc_seqs[r].push_back((char)b);
                hpc_runs[r].push_back(1);
            } else if (hpc_runs[r].back() < 255) {
                hpc_runs[r].back()++;
            }
        }
    }

    // Select template read r_best
    size_t r_best = 0;
    size_t best_exact = 0;
    std::vector<size_t> hpc_lens(K);
    for (size_t r = 0; r < K; ++r) hpc_lens[r] = hpc_seqs[r].size();
    std::nth_element(hpc_lens.begin(), hpc_lens.begin() + K / 2, hpc_lens.end());
    size_t med_len = hpc_lens[K / 2];

    for (size_t r = 0; r < K; ++r) {
        size_t exact = 0;
        for (size_t r2 = 0; r2 < K; ++r2) {
            if (hpc_seqs[r] == hpc_seqs[r2]) exact++;
        }
        if (exact > best_exact ||
            (exact == best_exact &&
             std::abs((int)hpc_seqs[r].size() - (int)med_len) < std::abs((int)hpc_seqs[r_best].size() - (int)med_len))) {
            best_exact = exact;
            r_best = r;
        }
    }

    if (best_exact == 1 && K >= 3) {
        int64_t best_score = -1;
        for (size_t r = 0; r < K; ++r) {
            if (std::abs((int)hpc_seqs[r].size() - (int)med_len) > std::max(4, (int)med_len / 6)) continue;
            int64_t score = 0;
            const auto& sr = hpc_seqs[r];
            for (size_t r2 = 0; r2 < K; ++r2) {
                if (r == r2) continue;
                const auto& s2 = hpc_seqs[r2];
                size_t min_l = std::min(sr.size(), s2.size());
                for (size_t i = 0; i < min_l; ++i) {
                    if (sr[i] == s2[i]) score += 2;
                    else if (i + 1 < sr.size() && sr[i + 1] == s2[i]) score += 1;
                    else if (i + 1 < s2.size() && sr[i] == s2[i + 1]) score += 1;
                }
            }
            if (score > best_score) {
                best_score = score;
                r_best = r;
            }
        }
    }

    const std::string& T = hpc_seqs[r_best];
    int M = (int)T.size();
    if (M == 0) return slices[r_best];

    std::vector<std::array<uint8_t, 4>> base_votes(M, {0, 0, 0, 0});
    std::vector<uint8_t> del_votes(M, 0);
    std::vector<std::array<std::vector<uint8_t>, 4>> run_vals(M);
    std::vector<std::array<uint8_t, 4>> ins_votes(M + 1, {0, 0, 0, 0});
    std::vector<std::array<std::vector<uint8_t>, 4>> ins_runs(M + 1);

    int valid_reads = 0;
    std::vector<int> dp;
    std::vector<uint8_t> bt; // 0: diag, 1: up (del in Q), 2: left (ins in Q)

    for (size_t r = 0; r < K; ++r) {
        const std::string& Q = hpc_seqs[r];
        const auto& R = hpc_runs[r];
        int N = (int)Q.size();
        if (Q == T) {
            for (int i = 0; i < M; ++i) {
                uint8_t b = (uint8_t)Q[i];
                base_votes[i][b]++;
                run_vals[i][b].push_back(R[i]);
            }
            valid_reads++;
            continue;
        }
        if (std::abs(N - M) > std::max(10, M / 3)) continue;

        int W = std::max(8, std::abs(N - M) + 5);
        int cols = N + 1;
        dp.assign((M + 1) * cols, -1000000);
        bt.assign((M + 1) * cols, 0);
        dp[0] = 0;
        for (int j = 1; j <= std::min(N, W); ++j) {
            dp[j] = -3 * j;
            bt[j] = 2;
        }
        for (int i = 1; i <= M; ++i) {
            int j_lo = std::max(0, i - W);
            int j_hi = std::min(N, i + W);
            if (j_lo == 0) {
                dp[i * cols] = -3 * i;
                bt[i * cols] = 1;
                j_lo = 1;
            }
            for (int j = j_lo; j <= j_hi; ++j) {
                int sc_diag = dp[(i - 1) * cols + (j - 1)] + ((T[i - 1] == Q[j - 1]) ? 2 : -2);
                int sc_up = dp[(i - 1) * cols + j] - 3;
                int sc_left = dp[i * cols + (j - 1)] - 3;
                if (sc_diag >= sc_up && sc_diag >= sc_left) {
                    dp[i * cols + j] = sc_diag;
                    bt[i * cols + j] = 0;
                } else if (sc_up >= sc_left) {
                    dp[i * cols + j] = sc_up;
                    bt[i * cols + j] = 1;
                } else {
                    dp[i * cols + j] = sc_left;
                    bt[i * cols + j] = 2;
                }
            }
        }

        if (dp[M * cols + N] < -500000) continue;
        valid_reads++;

        int i = M, j = N;
        while (i > 0 || j > 0) {
            uint8_t move = bt[i * cols + j];
            if (i > 0 && j > 0 && move == 0) {
                uint8_t b = (uint8_t)Q[j - 1];
                base_votes[i - 1][b]++;
                run_vals[i - 1][b].push_back(R[j - 1]);
                i--;
                j--;
            } else if (i > 0 && (j == 0 || move == 1)) {
                del_votes[i - 1]++;
                i--;
            } else {
                uint8_t b = (uint8_t)Q[j - 1];
                ins_votes[i][b]++;
                ins_runs[i][b].push_back(R[j - 1]);
                j--;
            }
        }
    }

    auto pick_run_len = [](std::vector<uint8_t>& v, uint8_t fallback) -> uint8_t {
        if (v.empty()) return fallback;
        std::sort(v.begin(), v.end());
        size_t n = v.size();
        uint8_t lo = v[(n - 1) / 2];
        uint8_t hi = v[n / 2];
        if (lo == hi) return lo;
        size_t c_lo = 0, c_hi = 0;
        uint32_t sum = 0;
        for (uint8_t x : v) {
            if (x == lo) c_lo++;
            if (x == hi) c_hi++;
            sum += x;
        }
        if (c_lo != c_hi) return (c_lo > c_hi) ? lo : hi;
        // Break tie using arithmetic mean, preferring lo on exact half-integer tie
        return (sum * 2 > (uint32_t)(lo + hi) * n) ? hi : lo;
    };

    std::string out;
    out.reserve(slices[r_best].size() + 16);
    for (int i = 0; i <= M; ++i) {
        // Check majority insertion before position i
        uint8_t best_ins_b = 0, best_ins_v = 0;
        for (uint8_t b = 0; b < 4; ++b) {
            if (ins_votes[i][b] > best_ins_v) {
                best_ins_v = ins_votes[i][b];
                best_ins_b = b;
            }
        }
        if (best_ins_v * 2 > valid_reads) {
            uint8_t rlen = pick_run_len(ins_runs[i][best_ins_b], 1);
            out.append(rlen, BASE_CHARS[best_ins_b]);
        }
        if (i == M) break;
        if (del_votes[i] * 2 > valid_reads) continue;

        uint8_t best_b = (uint8_t)T[i];
        uint8_t best_v = base_votes[i][best_b];
        for (uint8_t b = 0; b < 4; ++b) {
            if (base_votes[i][b] > best_v) {
                best_v = base_votes[i][b];
                best_b = b;
            }
        }
        uint8_t rlen = pick_run_len(run_vals[i][best_b], hpc_runs[r_best][i]);
        out.append(rlen, BASE_CHARS[best_b]);
    }
    return out;
}

static std::vector<std::string> spell_and_polish_mdbg_unitigs(
    const LongReadStore& store,
    const std::vector<std::vector<MinHit>>& raw_mins,
    const std::vector<std::vector<MinHit>>& healed_mins,
    std::vector<MinUnitig>& unitigs,
    int num_threads
) {
    double t0 = now_sec();

    // 0. Trim shared (KM-1)-mer junction overlaps in minimizer space (longest unitigs first)
    std::sort(unitigs.begin(), unitigs.end(), [](const MinUnitig& a, const MinUnitig& b) {
        return a.mins.size() > b.mins.size();
    });

    size_t total_3mers = 0;
    for (const auto& utg : unitigs) {
        if (utg.mins.size() >= 3) total_3mers += utg.mins.size() - 2;
    }
    if (total_3mers > 0) {
        size_t cap3 = 1024;
        while (cap3 < total_3mers * 4) cap3 <<= 1;
        uint64_t mask3 = cap3 - 1;
        std::vector<uint64_t> claimed3(cap3, UINT64_MAX);

        auto hash3 = [](uint32_t a, uint32_t b, uint32_t c) -> uint64_t {
            MinKmer<3> fw{{a, b, c}};
            MinKmer<3> rc = fw.revcomp();
            uint64_t h = (fw < rc) ? fw.hash() : rc.hash();
            return (h == UINT64_MAX) ? (h ^ 1ULL) : h;
        };

        auto is_claimed3 = [&](uint64_t h) -> bool {
            uint64_t s = h & mask3;
            while (claimed3[s] != UINT64_MAX) {
                if (claimed3[s] == h) return true;
                s = (s + 1) & mask3;
            }
            return false;
        };

        auto add_claimed3 = [&](uint64_t h) {
            uint64_t s = h & mask3;
            while (claimed3[s] != UINT64_MAX) {
                if (claimed3[s] == h) return;
                s = (s + 1) & mask3;
            }
            claimed3[s] = h;
        };

        std::vector<MinUnitig> trimmed_unitigs;
        trimmed_unitigs.reserve(unitigs.size());
        for (auto& utg : unitigs) {
            auto& m = utg.mins;
            if (m.size() < 4) continue;
            size_t n3 = m.size() - 2;
            size_t claimed_cnt = 0;
            for (size_t j = 0; j < n3; ++j) {
                if (is_claimed3(hash3(m[j], m[j + 1], m[j + 2]))) claimed_cnt++;
            }
            // Skip unitigs whose interior is predominantly covered by longer unitigs
            if (claimed_cnt * 2 > n3 && (n3 - claimed_cnt) < 6) continue;

            // Trim claimed prefix 3-mers (up to KM-2 = 7 minimizers)
            size_t l_trim3 = 0;
            while (l_trim3 < n3 && l_trim3 < 6 && is_claimed3(hash3(m[l_trim3], m[l_trim3 + 1], m[l_trim3 + 2]))) {
                l_trim3++;
            }
            size_t start_idx = (l_trim3 > 0) ? (l_trim3 + 1) : 0;

            // Trim claimed suffix 3-mers (up to KM-2 = 7 minimizers)
            size_t r_trim3 = 0;
            while (r_trim3 < n3 && r_trim3 < 6 &&
                   is_claimed3(hash3(m[n3 - 1 - r_trim3], m[n3 - r_trim3], m[n3 + 1 - r_trim3]))) {
                r_trim3++;
            }
            size_t end_idx = (r_trim3 > 0) ? (m.size() - (r_trim3 + 1)) : m.size();

            if (end_idx <= start_idx + 6) continue; // require at least 7 minimizers (~450-500 bp) after trimming

            // Register all 3-mers of the original unitig before trimming so downstream branches see the junction
            for (size_t j = 0; j < n3; ++j) {
                add_claimed3(hash3(m[j], m[j + 1], m[j + 2]));
            }

            if (start_idx > 0 || end_idx < m.size()) {
                std::vector<uint32_t> sub(m.begin() + start_idx, m.begin() + end_idx);
                m.swap(sub);
            }
            trimmed_unitigs.push_back(std::move(utg));
        }
        unitigs.swap(trimmed_unitigs);
    }

    // Assign global interval IDs across all unitigs
    std::vector<size_t> utg_int_offsets(unitigs.size() + 1, 0);
    for (size_t u = 0; u < unitigs.size(); ++u) {
        size_t n_int = (unitigs[u].mins.size() >= 2) ? (unitigs[u].mins.size() - 1) : 0;
        utg_int_offsets[u + 1] = utg_int_offsets[u] + n_int;
    }
    size_t total_intervals = utg_int_offsets.back();
    if (total_intervals == 0) return {};

    struct SliceRef {
        uint32_t read_id;
        uint32_t p1;
        uint32_t p2;
        uint8_t rc;
        uint8_t is_last;
    };
    constexpr size_t MAX_SLICES_PER_INT = 19;
    std::vector<std::vector<SliceRef>> int_slices(total_intervals);

    // 1. Tier 1: Index interior unitig intervals by canonical 4-mer context (m_{j-1}, m_j, m_{j+1}, m_{j+2})
    auto hash4 = [](uint32_t a, uint32_t b, uint32_t c, uint32_t d, bool& is_rc) -> uint64_t {
        MinKmer<4> fw{{a, b, c, d}};
        MinKmer<4> rc = fw.revcomp();
        if (fw < rc) {
            is_rc = false;
            return fw.hash();
        }
        is_rc = true;
        return rc.hash();
    };

    size_t cap4 = 1024;
    while (cap4 < total_intervals * 4) cap4 <<= 1;
    uint64_t mask4 = cap4 - 1;
    struct IntEntry4 {
        uint64_t h;
        uint32_t int_id;
        uint8_t rc;
        uint8_t is_last;
    };
    std::vector<uint32_t> deg4(cap4 + 1, 0);
    std::vector<IntEntry4> entries4;
    entries4.reserve(total_intervals);

    for (size_t u = 0; u < unitigs.size(); ++u) {
        const auto& m = unitigs[u].mins;
        if (m.size() < 4) continue;
        for (size_t j = 1; j + 2 < m.size(); ++j) {
            bool is_rc = false;
            uint64_t h = hash4(m[j - 1], m[j], m[j + 1], m[j + 2], is_rc);
            uint32_t int_id = (uint32_t)(utg_int_offsets[u] + j);
            uint8_t is_last = (j + 2 == m.size()) ? 1 : 0;
            entries4.push_back({h, int_id, (uint8_t)(is_rc ? 1 : 0), is_last});
            deg4[(h & mask4) + 1]++;
        }
    }
    for (size_t i = 1; i <= cap4; ++i) deg4[i] += deg4[i - 1];
    std::vector<IntEntry4> csr4(entries4.size());
    {
        std::vector<uint32_t> cur = deg4;
        for (const auto& e : entries4) csr4[cur[e.h & mask4]++] = e;
    }

    auto scan_4mers = [&](const std::vector<std::vector<MinHit>>& mins_src, bool require_unhealed_inner) {
        for (size_t r = 0; r < mins_src.size(); ++r) {
            const auto& v = mins_src[r];
            if (v.size() < 4) continue;
            for (size_t i = 1; i + 2 < v.size(); ++i) {
                if (require_unhealed_inner && (((v[i].min_id | v[i + 1].min_id) & (1U << 31)) != 0)) continue;
                uint32_t m0 = v[i - 1].min_id & 0x7FFFFFFFU;
                uint32_t m1 = v[i].min_id & 0x7FFFFFFFU;
                uint32_t m2 = v[i + 1].min_id & 0x7FFFFFFFU;
                uint32_t m3 = v[i + 2].min_id & 0x7FFFFFFFU;
                if (v[i + 1].pos <= v[i].pos || v[i + 1].pos - v[i].pos > 2500) continue;
                bool r_rc = false;
                uint64_t h = hash4(m0, m1, m2, m3, r_rc);
                uint64_t b = h & mask4;
                for (uint32_t idx = deg4[b]; idx < deg4[b + 1]; ++idx) {
                    if (csr4[idx].h == h) {
                        uint32_t int_id = csr4[idx].int_id;
                        if (int_slices[int_id].size() < MAX_SLICES_PER_INT) {
                            uint8_t rel_rc = csr4[idx].rc ^ (r_rc ? 1 : 0);
                            int_slices[int_id].push_back({(uint32_t)r, v[i].pos, v[i + 1].pos, rel_rc, csr4[idx].is_last});
                        }
                    }
                }
            }
        }
    };

    // Collect Tier 1 slices from raw_mins first, then healed_mins with unhealed inner anchors
    scan_4mers(raw_mins, false);
    scan_4mers(healed_mins, true);

    // 1.5. Tier 1.5: For boundary intervals (j=0, j=m.size()-2) and any interval with < 5 slices, use 3-mer context
    auto hash3_ctx = [](uint32_t a, uint32_t b, uint32_t c, bool& is_rc) -> uint64_t {
        MinKmer<3> fw{{a, b, c}};
        MinKmer<3> rc = fw.revcomp();
        if (fw < rc) {
            is_rc = false;
            return fw.hash();
        }
        is_rc = true;
        return rc.hash();
    };

    struct IntEntry3 {
        uint64_t h;
        uint32_t int_id;
        uint8_t rc;
        uint8_t side; // 0: left pair (m0,m1), 1: right pair (m1,m2)
        uint8_t is_last;
    };
    std::vector<IntEntry3> entries3;
    for (size_t u = 0; u < unitigs.size(); ++u) {
        const auto& m = unitigs[u].mins;
        if (m.size() < 3) continue;
        for (size_t j = 0; j + 1 < m.size(); ++j) {
            uint32_t int_id = (uint32_t)(utg_int_offsets[u] + j);
            if (int_slices[int_id].size() >= 5) continue;
            uint8_t is_last = (j + 2 == m.size()) ? 1 : 0;
            if (j + 2 < m.size()) {
                bool is_rc = false;
                uint64_t h = hash3_ctx(m[j], m[j + 1], m[j + 2], is_rc);
                entries3.push_back({h, int_id, (uint8_t)(is_rc ? 1 : 0), 0, is_last});
            }
            if (j >= 1) {
                bool is_rc = false;
                uint64_t h = hash3_ctx(m[j - 1], m[j], m[j + 1], is_rc);
                entries3.push_back({h, int_id, (uint8_t)(is_rc ? 1 : 0), 1, is_last});
            }
        }
    }

    if (!entries3.empty()) {
        size_t cap3 = 1024;
        while (cap3 < entries3.size() * 4) cap3 <<= 1;
        uint64_t mask3 = cap3 - 1;
        std::vector<uint32_t> deg3(cap3 + 1, 0);
        for (const auto& e : entries3) deg3[(e.h & mask3) + 1]++;
        for (size_t i = 1; i <= cap3; ++i) deg3[i] += deg3[i - 1];
        std::vector<IntEntry3> csr3(entries3.size());
        {
            std::vector<uint32_t> cur = deg3;
            for (const auto& e : entries3) csr3[cur[e.h & mask3]++] = e;
        }

        auto scan_3mers = [&](const std::vector<std::vector<MinHit>>& mins_src, bool require_unhealed_pair) {
            for (size_t r = 0; r < mins_src.size(); ++r) {
                const auto& v = mins_src[r];
                if (v.size() < 3) continue;
                for (size_t i = 0; i + 2 < v.size(); ++i) {
                    uint32_t m0 = v[i].min_id & 0x7FFFFFFFU;
                    uint32_t m1 = v[i + 1].min_id & 0x7FFFFFFFU;
                    uint32_t m2 = v[i + 2].min_id & 0x7FFFFFFFU;
                    bool r_rc = false;
                    uint64_t h = hash3_ctx(m0, m1, m2, r_rc);
                    uint64_t b = h & mask3;
                    for (uint32_t idx = deg3[b]; idx < deg3[b + 1]; ++idx) {
                        if (csr3[idx].h == h) {
                            uint32_t int_id = csr3[idx].int_id;
                            if (int_slices[int_id].size() < MAX_SLICES_PER_INT) {
                                uint8_t rel_rc = csr3[idx].rc ^ (r_rc ? 1 : 0);
                                size_t pair_i = i + (size_t)(csr3[idx].side ^ rel_rc);
                                if (require_unhealed_pair &&
                                    (((v[pair_i].min_id | v[pair_i + 1].min_id) & (1U << 31)) != 0)) {
                                    continue;
                                }
                                if (v[pair_i + 1].pos <= v[pair_i].pos || v[pair_i + 1].pos - v[pair_i].pos > 2500) continue;
                                int_slices[int_id].push_back({(uint32_t)r, v[pair_i].pos, v[pair_i + 1].pos, rel_rc, csr3[idx].is_last});
                            }
                        }
                    }
                }
            }
        };

        scan_3mers(raw_mins, false);
        scan_3mers(healed_mins, true);
    }

    // 2. Tier 2: Only for intervals with 0 slices after 4-mer and 3-mer context lookups, index by canonical 2-mer
    auto pack2 = [](uint32_t a, uint32_t b, bool& is_rc) -> uint64_t {
        uint64_t fw = ((uint64_t)a << 32) | b;
        uint64_t rc = ((uint64_t)rc_min_id(b) << 32) | rc_min_id(a);
        if (fw <= rc) { is_rc = false; return fw; }
        is_rc = true;
        return rc;
    };

    std::vector<IntEntry4> entries2;
    for (size_t u = 0; u < unitigs.size(); ++u) {
        const auto& m = unitigs[u].mins;
        for (size_t j = 0; j + 1 < m.size(); ++j) {
            uint32_t int_id = (uint32_t)(utg_int_offsets[u] + j);
            if (int_slices[int_id].empty()) {
                bool is_rc = false;
                uint64_t k2 = pack2(m[j], m[j + 1], is_rc);
                uint8_t is_last = (j + 2 == m.size()) ? 1 : 0;
                entries2.push_back({k2, int_id, (uint8_t)(is_rc ? 1 : 0), is_last});
            }
        }
    }

    if (!entries2.empty()) {
        size_t cap2 = 1024;
        while (cap2 < entries2.size() * 4) cap2 <<= 1;
        uint64_t mask2 = cap2 - 1;
        std::vector<uint32_t> deg2(cap2 + 1, 0);
        for (const auto& e : entries2) deg2[(mix64_min(e.h) & mask2) + 1]++;
        for (size_t i = 1; i <= cap2; ++i) deg2[i] += deg2[i - 1];
        std::vector<IntEntry4> csr2(entries2.size());
        {
            std::vector<uint32_t> cur = deg2;
            for (const auto& e : entries2) csr2[cur[mix64_min(e.h) & mask2]++] = e;
        }

        auto scan_2mers = [&](const std::vector<std::vector<MinHit>>& mins_src, size_t min_needed) {
            for (size_t r = 0; r < mins_src.size(); ++r) {
                const auto& v = mins_src[r];
                if (v.size() < 2) continue;
                for (size_t i = 0; i + 1 < v.size(); ++i) {
                    uint32_t m1 = v[i].min_id & 0x7FFFFFFFU;
                    uint32_t m2 = v[i + 1].min_id & 0x7FFFFFFFU;
                    if (v[i + 1].pos <= v[i].pos || v[i + 1].pos - v[i].pos > 2500) continue;
                    bool r_rc = false;
                    uint64_t k2 = pack2(m1, m2, r_rc);
                    uint64_t b = mix64_min(k2) & mask2;
                    for (uint32_t idx = deg2[b]; idx < deg2[b + 1]; ++idx) {
                        if (csr2[idx].h == k2) {
                            uint32_t int_id = csr2[idx].int_id;
                            if (int_slices[int_id].size() < min_needed) {
                                uint8_t rel_rc = csr2[idx].rc ^ (r_rc ? 1 : 0);
                                int_slices[int_id].push_back({(uint32_t)r, v[i].pos, v[i + 1].pos, rel_rc, csr2[idx].is_last});
                            }
                        }
                    }
                }
            }
        };

        scan_2mers(raw_mins, 5);
        scan_2mers(healed_mins, 3);
    }

    // 3. Spell and polish all unitigs in parallel across num_threads
    std::vector<Unitig> base_unitigs(unitigs.size());
    std::atomic<size_t> next_u{0};
    auto polish_worker = [&]() {
        std::vector<std::string> raw_strs;
        raw_strs.reserve(MAX_SLICES_PER_INT);
        while (true) {
            size_t u = next_u.fetch_add(1, std::memory_order_relaxed);
            if (u >= unitigs.size()) break;
            const auto& m = unitigs[u].mins;
            if (m.size() < 2) continue;
            std::string seq;
            seq.reserve(m.size() * 75);

            for (size_t j = 0; j + 1 < m.size(); ++j) {
                uint32_t int_id = (uint32_t)(utg_int_offsets[u] + j);
                const auto& refs = int_slices[int_id];
                raw_strs.clear();
                for (const auto& sr : refs) {
                    uint32_t start_p = 0, end_p = 0;
                    if (sr.rc == 0) {
                        start_p = sr.p1;
                        end_p = sr.is_last ? store.get_hpc_run_end(sr.read_id, sr.p2, 19) : sr.p2;
                    } else {
                        start_p = sr.is_last ? sr.p1 : store.get_hpc_run_end(sr.read_id, sr.p1, 19);
                        end_p = store.get_hpc_run_end(sr.read_id, sr.p2, 19);
                    }
                    if (end_p > start_p && end_p - start_p <= 3000) {
                        raw_strs.push_back(store.extract_slice(sr.read_id, start_p, end_p, sr.rc != 0));
                    }
                }
                if (!raw_strs.empty()) {
                    seq += polish_interval_slices(raw_strs);
                }
            }
            base_unitigs[u].seq = std::move(seq);
            base_unitigs[u].cov = unitigs[u].cov;
        }
    };
    {
        std::vector<std::thread> threads;
        for (int t = 0; t < num_threads; ++t) threads.emplace_back(polish_worker);
        for (auto& th : threads) th.join();
    }

    auto final_contigs = deduplicate_and_trim_contigs(base_unitigs, 63);
    std::cerr << "[Long Polish] Polished " << final_contigs.size() << " contigs (>=500bp) in " << (now_sec() - t0) << "s\n";
    return final_contigs;
}

static std::vector<std::string> assemble_long_reads(const std::vector<std::string>& files, int num_threads) {
    double t0 = now_sec();
    LongReadStore store;
    store.packed_bases.reserve(64 * 1024 * 1024);
    store.read_offsets.reserve(500000);
    store.read_lens.reserve(500000);

    constexpr uint64_t MAX_TOTAL_BP = 18000000000ULL; // 18 Gbp cap (4.5 GB packed)
    uint64_t total_bp = 0;
    for (const auto& path : files) {
        bool is_pipe = false;
        FILE* fp = open_fastq_stream(path, is_pipe);
        if (!fp) {
            std::cerr << "Error opening long-read file: " << path << "\n";
            std::exit(1);
        }
        std::vector<char> buf(4 * 1024 * 1024);
        setvbuf(fp, buf.data(), _IOFBF, buf.size());
        std::string seq, qual;
        while (read_one_fastq_record(fp, seq, qual)) {
            if (seq.size() < 400) continue;
            if (total_bp + seq.size() > MAX_TOTAL_BP) break;
            store.append_read(seq);
            total_bp += seq.size();
        }
        close_fastq_stream(fp, is_pipe);
    }
    std::cerr << "[Long] Loaded " << store.num_reads() << " reads (" << (total_bp / 1000000.0)
              << " Mbp) in " << (now_sec() - t0) << "s\n";
    if (store.num_reads() == 0) return {};

    std::vector<std::vector<MinHit>> raw_mins, healed_mins;
    extract_read_minimizers(store, raw_mins, num_threads);
    filter_and_heal_read_minimizers(raw_mins, healed_mins, num_threads);

    std::vector<MinUnitig> unitigs;
    unitigs = run_mdbg_step<3>(healed_mins, unitigs, num_threads, false);
    unitigs = run_mdbg_step<5>(healed_mins, unitigs, num_threads, false);
    unitigs = run_mdbg_step<7>(healed_mins, unitigs, num_threads, false);
    unitigs = run_mdbg_step<9>(healed_mins, unitigs, num_threads, true);

    return spell_and_polish_mdbg_unitigs(store, raw_mins, healed_mins, unitigs, num_threads);
}


int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: assembler <manifest.tsv> <out.fa> <threads>\n";
        return 1;
    }
    std::string manifest_path = argv[1];
    std::string out_path = argv[2];
    int num_threads = std::max(1, std::atoi(argv[3]));

    fs::path mpath(manifest_path);
    fs::path mdir = mpath.parent_path();

    std::ifstream in(manifest_path);
    if (!in) {
        std::cerr << "Failed to open manifest: " << manifest_path << "\n";
        return 1;
    }

    std::string tech;
    std::vector<std::string> input_files;
    std::string line;
    bool first_line = true;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        std::stringstream ss(line);
        std::string sample, row_tech, files_str;
        if (!std::getline(ss, sample, '\t')) continue;
        if (!std::getline(ss, row_tech, '\t')) continue;
        if (!std::getline(ss, files_str, '\t')) continue;
        if (first_line && sample == "sample" && row_tech == "tech") {
            first_line = false;
            continue;
        }
        first_line = false;
        tech = row_tech;
        std::stringstream fss(files_str);
        std::string item;
        while (std::getline(fss, item, ',')) {
            if (!item.empty()) {
                fs::path fp = mdir / item;
                input_files.push_back(fp.string());
            }
        }
    }

    if (input_files.empty()) {
        std::cerr << "No input files found in manifest\n";
        return 1;
    }

    std::vector<std::string> contigs;
    if (tech == "illumina") {
        contigs = assemble_short_reads(input_files, num_threads);
    } else {
        contigs = assemble_long_reads(input_files, num_threads);
    }

    std::ofstream out(out_path);
    for (size_t i = 0; i < contigs.size(); ++i) {
        out << ">contig_" << (i + 1) << " len=" << contigs[i].size() << "\n";
        out << contigs[i] << "\n";
    }
    out.close();
    return 0;
}
