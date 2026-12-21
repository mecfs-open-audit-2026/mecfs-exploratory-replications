// Direct binary SRA exact 24-bp (48-bit) + 36-bp splice-junction & mate-deduped SNP scanner using libncbi-vdb.so.3.
// Reads ONLY READ + READ_LEN columns (skips quality scores!), splits paired mates strictly by READ_LEN.
// Supports optional dedup_group (col 7 of probe TSV): tiled SNP probes sharing a dedup_group count at most once per mate!
// Compile: g++ -O3 -march=native -std=c++17 sra_junction_scan_v2.cpp -o sra_junction_scan_v2 -l:libncbi-vdb.so.3
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

extern "C" {
uint32_t VDBManagerMakeRead(const void**, const void*);
uint32_t VDBManagerOpenTableRead(const void*, const void**, const void*, const char*, ...);
uint32_t VDBManagerOpenDBRead(const void*, const void**, const void*, const char*, ...);
uint32_t VDatabaseOpenTableRead(const void*, const void**, const char*, ...);
uint32_t VTableCreateCursorRead(const void*, const void**);
uint32_t VCursorAddColumn(const void*, uint32_t*, const char*, ...);
uint32_t VCursorOpen(const void*);
uint32_t VCursorIdRange(const void*, uint32_t, int64_t*, uint64_t*);
uint32_t VCursorCellDataDirect(const void*, int64_t, uint32_t, uint32_t*, const void**, uint32_t*, uint32_t*);
uint32_t VCursorRelease(const void*);
uint32_t VTableRelease(const void*);
uint32_t VDatabaseRelease(const void*);
uint32_t VDBManagerRelease(const void*);
}

struct Entry {
    uint64_t key;
    int32_t probe_idx;
    uint8_t is_rc;
};

static constexpr uint64_t MASK48 = (1ULL << 48) - 1ULL;
static constexpr uint32_t HT_SIZE = 1U << 17; // 131,072 slots (plenty for 1000+ probes)
static constexpr uint32_t HT_MASK = HT_SIZE - 1U;
static Entry ht[HT_SIZE];
static int8_t base2bit[256];

static inline uint32_t hash48(uint64_t k) {
    return (uint32_t)((k * 0x9E3779B97F4A7C15ULL) >> 47) & HT_MASK;
}

static std::string revcomp(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[s.size() - 1 - i];
        switch (c) {
            case 'A': case 'a': r[i] = 'T'; break;
            case 'C': case 'c': r[i] = 'G'; break;
            case 'G': case 'g': r[i] = 'C'; break;
            case 'T': case 't': r[i] = 'A'; break;
            default: r[i] = 'N'; break;
        }
    }
    return r;
}

static uint64_t encode24(const std::string& s) {
    uint64_t w = 0;
    for (size_t i = 0; i < 24; ++i) {
        int8_t b = base2bit[(uint8_t)s[i]];
        if (b < 0) { std::cerr << "Invalid base in 24-mer: " << s << "\n"; std::exit(2); }
        w = (w << 2) | (uint64_t)b;
    }
    return w;
}

static void ht_insert(uint64_t k, int32_t idx, uint8_t is_rc) {
    uint32_t h = hash48(k);
    while (ht[h].probe_idx != -1) {
        if (ht[h].key == k) {
            std::cerr << "Collision on 24-mer " << idx << " vs " << ht[h].probe_idx << "\n";
            std::exit(3);
        }
        h = (h + 1) & HT_MASK;
    }
    ht[h] = {k, idx, is_rc};
}

static inline void scan_mate(
    const char* seq, uint32_t len, uint64_t mate_uid,
    const std::vector<std::string>& seq36_fwd,
    const std::vector<std::string>& seq36_rc,
    const std::vector<int32_t>& out_idx,
    std::vector<uint64_t>& last_seen24,
    std::vector<uint64_t>& last_seen36,
    std::vector<uint64_t>& cnt24,
    std::vector<uint64_t>& cnt36
) {
    uint64_t w = 0;
    int valid = 0;
    for (uint32_t i = 0; i < len; ++i) {
        int8_t b = base2bit[(uint8_t)seq[i]];
        if (b < 0) { valid = 0; w = 0; continue; }
        w = ((w << 2) | (uint64_t)b) & MASK48;
        if (++valid >= 24) {
            uint32_t h = hash48(w);
            while (ht[h].probe_idx != -1) {
                if (ht[h].key == w) {
                    int32_t pid = ht[h].probe_idx;
                    int32_t oid = out_idx[pid];
                    if (last_seen24[oid] != mate_uid) {
                        last_seen24[oid] = mate_uid;
                        ++cnt24[oid];
                    }
                    int64_t start24 = (int64_t)i - 23;
                    if (start24 >= 6 && start24 + 30 <= (int64_t)len) {
                        const std::string& target36 = ht[h].is_rc ? seq36_rc[pid] : seq36_fwd[pid];
                        const char* p = seq + (start24 - 6);
                        bool ok36 = true;
                        for (int j = 0; j < 36; ++j) {
                            char c = p[j];
                            if (c >= 'a' && c <= 'z') c -= 32;
                            if (c != target36[j]) { ok36 = false; break; }
                        }
                        if (ok36 && last_seen36[oid] != mate_uid) {
                            last_seen36[oid] = mate_uid;
                            ++cnt36[oid];
                        }
                    }
                    break;
                }
                h = (h + 1) & HT_MASK;
            }
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " probes_ugp2_nt5c2_wasf3_xbp1.tsv path_to_sra [sample_id]\n";
        return 1;
    }
    std::string probe_file = argv[1];
    std::string sra_path = argv[2];
    std::string sample_id = (argc >= 4) ? argv[3] : sra_path;

    std::memset(base2bit, -1, sizeof(base2bit));
    base2bit[(uint8_t)'A'] = base2bit[(uint8_t)'a'] = 0;
    base2bit[(uint8_t)'C'] = base2bit[(uint8_t)'c'] = 1;
    base2bit[(uint8_t)'G'] = base2bit[(uint8_t)'g'] = 2;
    base2bit[(uint8_t)'T'] = base2bit[(uint8_t)'t'] = 3;
    for (uint32_t i = 0; i < HT_SIZE; ++i) ht[i] = {0, -1, 0};

    std::vector<std::string> out_ids, seq36_fwd, seq36_rc;
    std::vector<int32_t> out_idx;
    std::unordered_map<std::string, int32_t> id_to_oid;

    std::ifstream pf(probe_file);
    if (!pf) { std::cerr << "Cannot open " << probe_file << "\n"; return 1; }
    std::string line;
    std::getline(pf, line);
    while (std::getline(pf, line)) {
        if (line.empty()) continue;
        std::stringstream ss(line);
        std::string id, grp, gene, role, s24, s36, dedup;
        std::getline(ss, id, '\t');
        std::getline(ss, grp, '\t');
        std::getline(ss, gene, '\t');
        std::getline(ss, role, '\t');
        std::getline(ss, s24, '\t');
        std::getline(ss, s36, '\t');
        std::getline(ss, dedup, '\t');
        if (s24.size() != 24 || s36.size() != 36) continue;
        std::string out_name = (!dedup.empty() && dedup != "-") ? dedup : id;
        int32_t oid = -1;
        auto it = id_to_oid.find(out_name);
        if (it == id_to_oid.end()) {
            oid = (int32_t)out_ids.size();
            id_to_oid[out_name] = oid;
            out_ids.push_back(out_name);
        } else {
            oid = it->second;
        }
        int32_t pid = (int32_t)seq36_fwd.size();
        seq36_fwd.push_back(s36);
        seq36_rc.push_back(revcomp(s36));
        out_idx.push_back(oid);
        uint64_t kf = encode24(s24);
        uint64_t kr = encode24(revcomp(s24));
        ht_insert(kf, pid, 0);
        if (kr != kf) ht_insert(kr, pid, 1);
    }

    const void* mgr = nullptr;
    const void* db = nullptr;
    const void* tbl = nullptr;
    const void* cur = nullptr;
    if (VDBManagerMakeRead(&mgr, nullptr)) { std::cerr << "VDBManagerMakeRead failed\n"; return 2; }
    if (VDBManagerOpenTableRead(mgr, &tbl, nullptr, "%s", sra_path.c_str())) {
        if (VDBManagerOpenDBRead(mgr, &db, nullptr, "%s", sra_path.c_str()) ||
            VDatabaseOpenTableRead(db, &tbl, "SEQUENCE")) {
            std::cerr << "Cannot open SRA table/db: " << sra_path << "\n";
            return 3;
        }
    }
    if (VTableCreateCursorRead(tbl, &cur)) { std::cerr << "CreateCursor failed\n"; return 4; }
    uint32_t col_read = 0, col_rlen = 0;
    if (VCursorAddColumn(cur, &col_read, "(INSDC:dna:text)READ")) { std::cerr << "Add READ failed\n"; return 5; }
    bool has_rlen = (VCursorAddColumn(cur, &col_rlen, "(INSDC:coord:len)READ_LEN") == 0);
    if (VCursorOpen(cur)) { std::cerr << "CursorOpen failed\n"; return 6; }

    int64_t first = 0;
    uint64_t count = 0;
    if (VCursorIdRange(cur, col_read, &first, &count)) { std::cerr << "IdRange failed\n"; return 7; }

    std::vector<uint64_t> cnt24(out_ids.size(), 0), cnt36(out_ids.size(), 0);
    std::vector<uint64_t> last_seen24(out_ids.size(), 0), last_seen36(out_ids.size(), 0);
    uint64_t total_mates = 0, total_bases = 0, mate_uid = 0;

    for (uint64_t idx = 0; idx < count; ++idx) {
        int64_t row = first + (int64_t)idx;
        uint32_t elem_bits = 0, boff = 0, row_len = 0;
        const void* base = nullptr;
        if (VCursorCellDataDirect(cur, row, col_read, &elem_bits, &base, &boff, &row_len)) continue;
        const char* seq = static_cast<const char*>(base) + (boff >> 3);
        total_bases += row_len;

        if (has_rlen) {
            uint32_t lb = 0, loff = 0, n_mates = 0;
            const void* lbase = nullptr;
            if (VCursorCellDataDirect(cur, row, col_rlen, &lb, &lbase, &loff, &n_mates) == 0 && n_mates > 0) {
                const uint32_t* rlens = reinterpret_cast<const uint32_t*>(static_cast<const char*>(lbase) + (loff >> 3));
                uint32_t off = 0;
                for (uint32_t m = 0; m < n_mates; ++m) {
                    uint32_t ml = rlens[m];
                    ++mate_uid;
                    if (off + ml <= row_len && ml >= 24) {
                        scan_mate(seq + off, ml, mate_uid, seq36_fwd, seq36_rc, out_idx, last_seen24, last_seen36, cnt24, cnt36);
                    }
                    off += ml;
                    ++total_mates;
                }
                continue;
            }
        }
        ++mate_uid;
        if (row_len >= 24) {
            scan_mate(seq, row_len, mate_uid, seq36_fwd, seq36_rc, out_idx, last_seen24, last_seen36, cnt24, cnt36);
        }
        ++total_mates;
    }

    VCursorRelease(cur);
    VTableRelease(tbl);
    if (db) VDatabaseRelease(db);
    VDBManagerRelease(mgr);

    std::cout << "sample\tprobe_id\tcount24\tcount36\ttotal_spots\ttotal_mates\ttotal_bases\n";
    for (size_t i = 0; i < out_ids.size(); ++i) {
        std::cout << sample_id << '\t' << out_ids[i] << '\t' << cnt24[i] << '\t' << cnt36[i]
                  << '\t' << count << '\t' << total_mates << '\t' << total_bases << '\n';
    }
    return 0;
}
