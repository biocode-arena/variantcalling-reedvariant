// vc.cpp: germline SNV/indel caller for BAM files aligned to one contig.
//
// Usage: vc <reads.bam> <ref.fa> <out.vcf> <threads> [key=value ...]
//
// Pipeline: BGZF blocks are inflated in parallel batches (own RFC 1951
// decoder, no zlib headers needed); records are streamed into a window of
// active reads; each window is piled up (bases with qualities, indel events
// left-normalised against the reference), candidate sites are scored with a
// diploid genotype likelihood and a prior, and PASS calls are written.

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

typedef int64_t i64;

// ---------------------------------------------------------------------------
// Raw DEFLATE decoder (RFC 1951), canonical-Huffman decoding as in puff.c.
// ---------------------------------------------------------------------------

struct Huffman {
  short count[16];
  short symbol[320];
};

struct InflateState {
  const uint8_t* in;
  size_t inlen;
  size_t inpos;
  uint32_t bitbuf;
  int bitcnt;
  uint8_t* out;
  size_t outlen;
  size_t outpos;
  bool err;
};

inline int getBits(InflateState& s, int need) {
  uint32_t val = s.bitbuf;
  while (s.bitcnt < need) {
    if (s.inpos >= s.inlen) {
      s.err = true;
      return 0;
    }
    val |= (uint32_t)s.in[s.inpos++] << s.bitcnt;
    s.bitcnt += 8;
  }
  s.bitbuf = val >> need;
  s.bitcnt -= need;
  return (int)(val & ((1u << need) - 1));
}

// Returns 0 for a complete code, >0 for an incomplete one, <0 if over-subscribed.
int constructHuffman(Huffman& h, const short* length, int n) {
  for (int len = 0; len <= 15; len++) h.count[len] = 0;
  for (int s = 0; s < n; s++) h.count[length[s]]++;
  if (h.count[0] == n) return 0;
  int left = 1;
  for (int len = 1; len <= 15; len++) {
    left <<= 1;
    left -= h.count[len];
    if (left < 0) return left;
  }
  short offs[16];
  offs[1] = 0;
  for (int len = 1; len < 15; len++) offs[len + 1] = offs[len] + h.count[len];
  for (int s = 0; s < n; s++)
    if (length[s] != 0) h.symbol[offs[length[s]]++] = (short)s;
  return left;
}

inline int decodeSymbol(InflateState& s, const Huffman& h) {
  int code = 0, first = 0, index = 0;
  for (int len = 1; len <= 15; len++) {
    code |= getBits(s, 1);
    int count = h.count[len];
    if (code - count < first) return h.symbol[index + (code - first)];
    index += count;
    first += count;
    first <<= 1;
    code <<= 1;
  }
  s.err = true;
  return -1;
}

const short kLenBase[29] = {3,  4,  5,  6,  7,  8,  9,  10, 11,  13,  15,  17,  19,  23, 27,
                            31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
const short kLenExtra[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2,
                             2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
const short kDistBase[30] = {1,   2,   3,   4,   5,   7,    9,    13,   17,   25,
                             33,  49,  65,  97,  129, 193,  257,  385,  513,  769,
                             1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
const short kDistExtra[30] = {0, 0, 0, 0, 1, 1, 2, 2,  3,  3,  4,  4,  5,  5,  6,
                              6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};

bool inflateCodes(InflateState& s, const Huffman& lencode, const Huffman& distcode) {
  for (;;) {
    int symbol = decodeSymbol(s, lencode);
    if (s.err || symbol < 0) return false;
    if (symbol < 256) {
      if (s.outpos >= s.outlen) return false;
      s.out[s.outpos++] = (uint8_t)symbol;
    } else if (symbol == 256) {
      return true;
    } else {
      symbol -= 257;
      if (symbol >= 29) return false;
      int len = kLenBase[symbol] + getBits(s, kLenExtra[symbol]);
      symbol = decodeSymbol(s, distcode);
      if (s.err || symbol < 0 || symbol >= 30) return false;
      size_t dist = kDistBase[symbol] + getBits(s, kDistExtra[symbol]);
      if (dist > s.outpos || s.outpos + len > s.outlen) return false;
      uint8_t* o = s.out + s.outpos;
      const uint8_t* src = o - dist;
      for (int i = 0; i < len; i++) o[i] = src[i];
      s.outpos += len;
    }
  }
}

struct FixedTables {
  Huffman lit, dist;
  FixedTables() {
    short lengths[320];
    int s = 0;
    for (; s < 144; s++) lengths[s] = 8;
    for (; s < 256; s++) lengths[s] = 9;
    for (; s < 280; s++) lengths[s] = 7;
    for (; s < 288; s++) lengths[s] = 8;
    constructHuffman(lit, lengths, 288);
    for (s = 0; s < 30; s++) lengths[s] = 5;
    constructHuffman(dist, lengths, 30);
  }
};

bool inflateDynamic(InflateState& s) {
  static const short order[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
  int nlen = getBits(s, 5) + 257;
  int ndist = getBits(s, 5) + 1;
  int ncode = getBits(s, 4) + 4;
  if (s.err || nlen > 286 || ndist > 30) return false;
  short lengths[320];
  std::memset(lengths, 0, sizeof(lengths));
  int index = 0;
  for (; index < ncode; index++) lengths[order[index]] = (short)getBits(s, 3);
  for (; index < 19; index++) lengths[order[index]] = 0;
  if (s.err) return false;
  Huffman lencode, distcode;
  if (constructHuffman(lencode, lengths, 19) != 0) return false;
  index = 0;
  while (index < nlen + ndist) {
    int symbol = decodeSymbol(s, lencode);
    if (s.err || symbol < 0) return false;
    if (symbol < 16) {
      lengths[index++] = (short)symbol;
    } else {
      short len = 0;
      if (symbol == 16) {
        if (index == 0) return false;
        len = lengths[index - 1];
        symbol = 3 + getBits(s, 2);
      } else if (symbol == 17) {
        symbol = 3 + getBits(s, 3);
      } else {
        symbol = 11 + getBits(s, 7);
      }
      if (index + symbol > nlen + ndist) return false;
      while (symbol--) lengths[index++] = len;
    }
  }
  if (s.err || lengths[256] == 0) return false;
  int err = constructHuffman(lencode, lengths, nlen);
  if (err && (err < 0 || nlen != lencode.count[0] + lencode.count[1])) return false;
  err = constructHuffman(distcode, lengths + nlen, ndist);
  if (err && (err < 0 || ndist != distcode.count[0] + distcode.count[1])) return false;
  return inflateCodes(s, lencode, distcode);
}

// Inflates one raw DEFLATE stream into out (exactly outlen bytes expected).
bool inflateRaw(const uint8_t* in, size_t inlen, uint8_t* out, size_t outlen) {
  static const FixedTables fixed;
  InflateState s{in, inlen, 0, 0, 0, out, outlen, 0, false};
  int last = 0;
  do {
    last = getBits(s, 1);
    int type = getBits(s, 2);
    if (s.err) return false;
    bool ok;
    if (type == 0) {
      s.bitbuf = 0;
      s.bitcnt = 0;
      if (s.inpos + 4 > inlen) return false;
      unsigned len = in[s.inpos] | (in[s.inpos + 1] << 8);
      unsigned nlen = in[s.inpos + 2] | (in[s.inpos + 3] << 8);
      s.inpos += 4;
      if ((len ^ 0xffffu) != nlen) return false;
      if (s.inpos + len > inlen || s.outpos + len > outlen) return false;
      std::memcpy(out + s.outpos, in + s.inpos, len);
      s.inpos += len;
      s.outpos += len;
      ok = true;
    } else if (type == 1) {
      ok = inflateCodes(s, fixed.lit, fixed.dist);
    } else if (type == 2) {
      ok = inflateDynamic(s);
    } else {
      return false;
    }
    if (!ok) return false;
  } while (!last);
  return s.outpos == outlen;
}

// ---------------------------------------------------------------------------
// BGZF / BAM input. Blocks are read in batches and inflated in parallel.
// ---------------------------------------------------------------------------

inline uint32_t le32(const uint8_t* p) {
  return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}
inline int32_t le32s(const uint8_t* p) { return (int32_t)le32(p); }
inline uint16_t le16(const uint8_t* p) { return (uint16_t)(p[0] | (p[1] << 8)); }

class BgzfStream {
 public:
  BgzfStream(const char* path, int threads) : threads_(std::max(1, threads)) {
    f_ = std::fopen(path, "rb");
    if (!f_) {
      std::fprintf(stderr, "cannot open %s\n", path);
      std::exit(1);
    }
  }
  ~BgzfStream() {
    if (f_) std::fclose(f_);
  }
  BgzfStream(const BgzfStream&) = delete;
  BgzfStream& operator=(const BgzfStream&) = delete;

  // Makes need bytes available at buf[pos..]; returns false at end of data.
  bool ensure(size_t need) {
    if (buf_.size() - pos_ >= need) return true;
    if (pos_ > 0) {
      buf_.erase(buf_.begin(), buf_.begin() + (std::ptrdiff_t)pos_);
      pos_ = 0;
    }
    while (buf_.size() < need) {
      if (!loadBatch()) return false;
    }
    return true;
  }
  const uint8_t* data() const { return buf_.data() + pos_; }
  void advance(size_t n) { pos_ += n; }

 private:
  struct Block {
    size_t dataOff, dataLen, ulen;
  };

  bool loadBatch() {
    std::vector<uint8_t> cbuf;
    std::vector<Block> blocks;
    size_t total = 0;
    while (cbuf.size() < (size_t)(8 << 20)) {
      uint8_t h[12];
      if (std::fread(h, 1, 12, f_) != 12) break;
      if (h[0] != 31 || h[1] != 139) {
        std::fprintf(stderr, "bad BGZF block header\n");
        std::exit(1);
      }
      unsigned xlen = le16(h + 10);
      std::vector<uint8_t> blk(12 + xlen);
      std::memcpy(blk.data(), h, 12);
      if (std::fread(blk.data() + 12, 1, xlen, f_) != xlen) break;
      unsigned bsize = 0;
      for (unsigned p = 0; p + 4 <= xlen;) {
        unsigned slen = le16(blk.data() + 12 + p + 2);
        if (blk[12 + p] == 'B' && blk[12 + p + 1] == 'C' && slen == 2) bsize = le16(blk.data() + 12 + p + 4);
        p += 4 + slen;
      }
      size_t total_size = (size_t)bsize + 1;
      if (total_size < blk.size() + 8) {
        std::fprintf(stderr, "bad BGZF block size\n");
        std::exit(1);
      }
      size_t rest = total_size - blk.size();
      size_t old = blk.size();
      blk.resize(old + rest);
      if (std::fread(blk.data() + old, 1, rest, f_) != rest) break;
      size_t off = cbuf.size();
      cbuf.insert(cbuf.end(), blk.begin(), blk.end());
      size_t ulen = le32(blk.data() + total_size - 4);
      blocks.push_back({off + 12 + xlen, total_size - 12 - xlen - 8, ulen});
      total += ulen;
    }
    if (blocks.empty()) return false;

    std::vector<size_t> uoff(blocks.size());
    size_t base = buf_.size();
    size_t acc = 0;
    for (size_t i = 0; i < blocks.size(); i++) {
      uoff[i] = acc;
      acc += blocks[i].ulen;
    }
    buf_.resize(base + total);
    uint8_t* out = buf_.data() + base;
    int nt = std::min<int>(threads_, (int)blocks.size());
    std::vector<std::thread> pool;
    std::vector<int> bad(nt, 0);
    for (int t = 0; t < nt; t++) {
      pool.emplace_back([&, t]() {
        size_t lo = blocks.size() * t / nt, hi = blocks.size() * (t + 1) / nt;
        for (size_t i = lo; i < hi; i++) {
          if (!inflateRaw(cbuf.data() + blocks[i].dataOff, blocks[i].dataLen, out + uoff[i],
                          blocks[i].ulen)) {
            bad[t] = 1;
            return;
          }
        }
      });
    }
    for (auto& th : pool) th.join();
    for (int t = 0; t < nt; t++)
      if (bad[t]) {
        std::fprintf(stderr, "BGZF inflate failed\n");
        std::exit(1);
      }
    return true;
  }

  std::FILE* f_ = nullptr;
  int threads_;
  std::vector<uint8_t> buf_;
  size_t pos_ = 0;
};

// ---------------------------------------------------------------------------
// Reads, events and parameters.
// ---------------------------------------------------------------------------

enum Platform { ILLUMINA, PACBIO, ONT };

struct Event {
  i64 anchor;      // 0-based reference base the event is attached to (VCF POS - 1)
  bool del;        // deletion (true) or insertion (false)
  int len;         // deleted length (deletions)
  std::string ins; // inserted bases (insertions)
  std::string key; // "D<len>" or "I<seq>"
};

struct Read {
  i64 start = 0, end = 0;  // 0-based reference interval [start, end)
  uint8_t mapq = 0;
  std::vector<uint32_t> cigar;
  std::string seq;   // ASCII bases, as stored in the BAM
  std::string qual;  // raw Phred values
  std::vector<Event> events;
};

struct Params {
  Platform platform = ILLUMINA;
  int minMapq = 5;           // reads below this are dropped
  int mapqFull = 20;         // reads at or above this count fully, lower ones partly
  int minAlt = 2;            // alt reads needed for a candidate
  double minAF = 0.1;        // minimum alt fraction for a candidate
  int minDepth = 4;          // minimum pileup depth at a site
  double errFloor = 0.001;   // lowest per-base error used for SNV evidence
  double errScale = 1.0;     // multiplier on Phred-derived SNV error
  double indelErr = 0.005;   // per-read chance of an indel error
  double pSnvHet = 1e-3, pSnvHom = 5e-4;
  double pIndHet = 1e-4, pIndHom = 5e-5;
  double minQual = 10;       // phred of P(hom-ref) needed to call
  int window = 50000;
  int ambK = 40;            // ref reads must span +-ambK bases around an indel anchor
};

inline int baseIndex(char c) {
  switch (c) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return -1;
  }
}

struct Call {
  i64 pos;  // 0-based anchor
  std::string ref, alt;
  int gt;   // 1 = 0/1, 2 = 1/1
  double qual;
};

// ---------------------------------------------------------------------------
// Caller.
// ---------------------------------------------------------------------------

class Caller {
 public:
  Caller(const std::string& ref, const Params& p) : ref_(ref), p_(p) {
    errTab_.resize(256);
    for (int q = 0; q < 256; q++) {
      double e = std::pow(10.0, -q / 10.0) * p_.errScale;
      errTab_[q] = std::max(p_.errFloor, std::min(0.5, e));
    }
    if (p_.platform == ONT) {
      // Guppy qualities are not calibrated for ONT: keep a generous floor.
      for (int q = 0; q < 256; q++) errTab_[q] = std::max(errTab_[q], 0.02);
    }
  }

  // Parses the CIGAR and sequence of a read, normalises its indels against the
  // reference and stores them as events.
  void prepare(Read& r) const {
    i64 rp = r.start;
    size_t qp = 0;
    for (uint32_t c : r.cigar) {
      int op = c & 0xf;
      int L = (int)(c >> 4);
      if (op == 1) {  // insertion after rp-1
        i64 a = rp - 1;
        std::string s = r.seq.substr(qp, L);
        bool hasN = s.find('N') != std::string::npos;
        if (a >= r.start && !hasN) {
          while (!s.empty() && a >= 1 && s.back() == ref_[a]) {
            s = s.back() + s.substr(0, s.size() - 1);
            a--;
          }
          Event e;
          e.anchor = a;
          e.del = false;
          e.len = (int)s.size();
          e.ins = s;
          e.key = "I" + s;
          r.events.push_back(e);
        }
        qp += L;
      } else if (op == 2) {  // deletion of [rp, rp+L)
        i64 a = rp;
        bool hasN = false;
        for (int i = 0; i < L; i++) hasN |= ref_[rp + i] == 'N';
        while (a >= 1 && ref_[a - 1] == ref_[a + L - 1]) a--;
        if (a >= 1 && a - 1 >= r.start && !hasN) {
          Event e;
          e.anchor = a - 1;
          e.del = true;
          e.len = L;
          e.key = "D" + std::to_string(L);
          r.events.push_back(e);
        }
        rp += L;
      } else if (op == 0 || op == 7 || op == 8) {
        rp += L;
        qp += L;
      } else if (op == 4) {
        qp += L;
      } else if (op == 3) {
        rp += L;
      }
    }
  }

  void addRead(Read&& r) {
    if (r.end <= r.start) return;
    prepare(r);
    active_.push_back(std::move(r));
  }

  // Drops reads that end before ws, then calls variants in [ws, we).
  void flush(i64 ws, i64 we) {
    size_t keep = 0;
    for (size_t i = 0; i < active_.size(); i++) {
      if (active_[i].end > ws) {
        if (keep != i) active_[keep] = std::move(active_[i]);
        keep++;
      }
    }
    active_.resize(keep);
    window(ws, std::min<i64>(we, (i64)ref_.size()));
  }

  void writeVcf(const std::string& path) const {
    std::ofstream out(path);
    out << "##fileformat=VCFv4.2\n";
    out << "##source=variantcaller\n";
    out << "##contig=<ID=chr20,length=" << ref_.size() << ">\n";
    out << "##FILTER=<ID=PASS,Description=\"All filters passed\">\n";
    out << "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    out << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n";
    char qbuf[32];
    for (const Call& c : calls_) {
      std::snprintf(qbuf, sizeof(qbuf), "%.1f", std::min(c.qual, 9999.0));
      out << "chr20\t" << (c.pos + 1) << "\t.\t" << c.ref << "\t" << c.alt << "\t" << qbuf
          << "\tPASS\t.\tGT\t" << (c.gt == 1 ? "0/1" : "1/1") << "\n";
    }
  }

  size_t numCalls() const { return calls_.size(); }

 private:
  struct EvAgg {
    float n = 0;
    bool del = false;
    int len = 0;
    std::string ins;
  };

  struct Cand {
    i64 pos;
    std::string ref, alt;
    int gt;
    double qual;
  };

  // Posterior of the three genotypes from log-likelihoods ll[0..2] (0/0, 0/1, 1/1).
  void genotype(const double ll[3], double pHet, double pHom, int& gt, double& qual) const {
    double lp[3];
    lp[0] = ll[0] + std::log(1.0 - pHet - pHom);
    lp[1] = ll[1] + std::log(pHet);
    lp[2] = ll[2] + std::log(pHom);
    double m = std::max(lp[0], std::max(lp[1], lp[2]));
    double s = 0;
    for (int g = 0; g < 3; g++) s += std::exp(lp[g] - m);
    double lse = m + std::log(s);
    double lp00 = lp[0] - lse;
    qual = -10.0 * lp00 / std::log(10.0);
    gt = lp[1] >= lp[2] ? 1 : 2;
  }

  void window(i64 ws, i64 we) {
    const size_t n = (size_t)(we - ws);
    if (n == 0) return;
    mdepth_.assign(n, 0.f);
    anchorEv_.assign(n, 0.f);
    fullDiff_.assign(n + 1, 0.f);
    cnt_.assign(n, std::array<float, 4>{0, 0, 0, 0});
    errs_.assign(n, std::array<float, 4>{0, 0, 0, 0});
    evmap_.clear();

    for (const Read& r : active_) {
      if (r.end <= ws || r.start >= we) continue;
      // Reads below mapqFull count in proportion to their mapping quality.
      const float w = std::min(1.0f, (float)r.mapq / (float)p_.mapqFull);
      i64 rp = r.start;
      size_t qp = 0;
      for (uint32_t c : r.cigar) {
        int op = c & 0xf;
        int L = (int)(c >> 4);
        if (op == 0 || op == 7 || op == 8) {
          i64 a = std::max(rp, ws), b = std::min(rp + L, we);
          i64 lo = std::max(rp + p_.ambK, ws), hi = std::min(rp + L - p_.ambK - 1, we - 1);
          if (lo <= hi) {
            fullDiff_[(size_t)(lo - ws)] += w;
            fullDiff_[(size_t)(hi - ws) + 1] -= w;
          }
          for (i64 p = a; p < b; p++) {
            size_t q = qp + (size_t)(p - rp);
            size_t k = (size_t)(p - ws);
            mdepth_[k] += w;
            int bi = baseIndex(r.seq[q]);
            if (bi >= 0) {
              cnt_[k][bi] += w;
              errs_[k][bi] += w * (float)errTab_[(uint8_t)r.qual[q]];
            }
          }
          rp += L;
          qp += L;
        } else if (op == 1 || op == 4) {
          qp += L;
        } else if (op == 2 || op == 3) {
          rp += L;
        }
      }
      // Indel events, counted once per read at their normalised anchor.
      i64 seenAnchor[8];
      int nSeen = 0;
      for (const Event& e : r.events) {
        if (e.anchor < ws || e.anchor >= we) continue;
        auto key = std::make_pair(e.anchor, e.key);
        EvAgg& agg = evmap_[key];
        if (agg.n == 0.f) {
          agg.del = e.del;
          agg.len = e.len;
          agg.ins = e.ins;
        }
        agg.n += w;
        bool seen = false;
        for (int i = 0; i < nSeen; i++) seen |= seenAnchor[i] == e.anchor;
        if (!seen && nSeen < 8) {
          seenAnchor[nSeen++] = e.anchor;
          anchorEv_[(size_t)(e.anchor - ws)] += w;
        }
      }
    }

    // Reads spanning +-ambK around each position, prefix-summed.
    fullCov_.assign(n, 0.f);
    float run = 0;
    for (size_t k = 0; k < n; k++) {
      run += fullDiff_[k];
      fullCov_[k] = run;
    }

    std::vector<Cand> cands;
    const double eI = p_.indelErr;
    for (i64 p = ws; p < we; p++) {
      size_t k = (size_t)(p - ws);
      int ri = baseIndex(ref_[p]);
      if (ri < 0 || mdepth_[k] < p_.minDepth) continue;
      int bi = -1;
      float bn = 0;
      for (int b = 0; b < 4; b++)
        if (b != ri && cnt_[k][b] > bn) {
          bn = cnt_[k][b];
          bi = b;
        }
      if (bi < 0 || bn < p_.minAlt) continue;
      double nR = cnt_[k][ri], nA = bn;
      if (nA / (nR + nA) < p_.minAF) continue;
      double eR = nR > 0 ? errs_[k][ri] / nR : 0.01;
      double eA = nA > 0 ? errs_[k][bi] / nA : 0.01;
      eR = std::max(eR, 1e-4);
      eA = std::max(eA, 1e-4);
      double ll[3];
      ll[0] = nR * std::log(1 - eR) + nA * std::log(eA / 3);
      ll[1] = nR * std::log(0.5 * (1 - eR) + eR / 6) + nA * std::log(0.5 * (1 - eA) + eA / 6);
      ll[2] = nR * std::log(eR / 3) + nA * std::log(1 - eA);
      Cand c;
      c.pos = p;
      c.ref = std::string(1, ref_[p]);
      c.alt = std::string(1, "ACGT"[bi]);
      genotype(ll, p_.pSnvHet, p_.pSnvHom, c.gt, c.qual);
      if (c.qual >= p_.minQual) cands.push_back(c);
    }

    for (const auto& kv : evmap_) {
      i64 a = kv.first.first;
      const EvAgg& agg = kv.second;
      size_t k = (size_t)(a - ws);
      if (agg.n < p_.minAlt) continue;
      double nA = agg.n;
      double nR = fullCov_[k];
      if (mdepth_[k] < p_.minDepth) continue;
      if (nA / (nA + nR) < p_.minAF) continue;
      double ll[3];
      ll[0] = nA * std::log(eI) + nR * std::log(1 - eI);
      ll[1] = (nA + nR) * std::log(0.5);
      ll[2] = nA * std::log(1 - eI) + nR * std::log(eI);
      Cand c;
      c.pos = a;
      if (agg.del) {
        c.ref = ref_.substr(a, agg.len + 1);
        c.alt = std::string(1, ref_[a]);
      } else {
        c.ref = std::string(1, ref_[a]);
        c.alt = std::string(1, ref_[a]) + agg.ins;
      }
      if (c.ref.find('N') != std::string::npos) continue;
      genotype(ll, p_.pIndHet, p_.pIndHom, c.gt, c.qual);
      if (c.qual >= p_.minQual) cands.push_back(c);
    }

    std::sort(cands.begin(), cands.end(), [](const Cand& x, const Cand& y) {
      if (x.pos != y.pos) return x.pos < y.pos;
      return x.qual > y.qual;
    });
    // Keep one call per overlapping span: the more supported candidate wins.
    for (const Cand& c : cands) {
      if (!calls_.empty()) {
        Call& last = calls_.back();
        i64 lastEnd = last.pos + (i64)last.ref.size();
        if (c.pos < lastEnd) {
          if (c.qual > last.qual) last = Call{c.pos, c.ref, c.alt, c.gt, c.qual};
          continue;
        }
      }
      calls_.push_back(Call{c.pos, c.ref, c.alt, c.gt, c.qual});
    }
  }

  const std::string& ref_;
  Params p_;
  std::vector<double> errTab_;
  std::vector<Read> active_;
  std::vector<float> mdepth_, anchorEv_, fullCov_;
  std::vector<float> fullDiff_;
  std::vector<std::array<float, 4>> cnt_, errs_;
  std::map<std::pair<i64, std::string>, EvAgg> evmap_;
  std::vector<Call> calls_;
};

// ---------------------------------------------------------------------------
// Reference and BAM header.
// ---------------------------------------------------------------------------

std::string readFasta(const char* path) {
  std::ifstream in(path);
  if (!in) {
    std::fprintf(stderr, "cannot open %s\n", path);
    std::exit(1);
  }
  std::string seq, line;
  bool inRecord = false;
  bool first = true;
  while (std::getline(in, line)) {
    if (!line.empty() && line[0] == '>') {
      if (!first) break;
      first = false;
      inRecord = true;
      continue;
    }
    if (!inRecord) continue;
    for (char c : line) {
      if (c == ' ' || c == '\r' || c == '\t') continue;
      seq.push_back((char)std::toupper((unsigned char)c));
    }
  }
  return seq;
}

// Records of the BAM header that matter here.
struct BamHeader {
  std::vector<std::string> refNames;
  std::vector<i64> refLens;
  Platform platform = ILLUMINA;
};

// Reads the BAM header from the stream and returns the chr20 index (or -1).
int readHeader(BgzfStream& st, BamHeader& h) {
  if (!st.ensure(12)) {
    std::fprintf(stderr, "empty BAM\n");
    std::exit(1);
  }
  const uint8_t* p = st.data();
  if (std::memcmp(p, "BAM\1", 4) != 0) {
    std::fprintf(stderr, "not a BAM file\n");
    std::exit(1);
  }
  uint32_t lText = le32(p + 4);
  st.advance(8);
  st.ensure(lText);
  std::string text((const char*)st.data(), lText);
  st.advance(lText);
  // The first @RG line that carries PL names the platform.
  bool foundPl = false;
  size_t lp = 0;
  while (lp < text.size() && !foundPl) {
    size_t le = text.find('\n', lp);
    if (le == std::string::npos) le = text.size();
    std::string line = text.substr(lp, le - lp);
    lp = le + 1;
    if (line.compare(0, 3, "@RG") != 0) continue;
    size_t tp = 0;
    while (tp <= line.size()) {
      size_t te = line.find('\t', tp);
      if (te == std::string::npos) te = line.size();
      std::string field = line.substr(tp, te - tp);
      if (field.compare(0, 3, "PL:") == 0) {
        std::string v = field.substr(3);
        for (char& c : v) c = (char)std::toupper((unsigned char)c);
        if (v == "PACBIO") h.platform = PACBIO;
        else if (v == "ONT") h.platform = ONT;
        else h.platform = ILLUMINA;
        foundPl = true;
        break;
      }
      tp = te + 1;
    }
  }
  st.ensure(4);
  uint32_t nRef = le32(st.data());
  st.advance(4);
  int chr20 = -1;
  for (uint32_t i = 0; i < nRef; i++) {
    st.ensure(4);
    uint32_t lName = le32(st.data());
    st.advance(4);
    st.ensure(lName + 4);
    std::string name((const char*)st.data(), lName > 0 ? lName - 1 : 0);
    st.advance(lName);
    i64 len = le32s(st.data());
    st.advance(4);
    h.refNames.push_back(name);
    h.refLens.push_back(len);
    if (name == "chr20") chr20 = (int)i;
  }
  return chr20;
}

// Decodes one BAM record of the target contig into r. Returns false at end of
// the contig (or file). Reads that fail the flag and mapq filters are skipped.
bool nextRead(BgzfStream& st, int chr20, const Params& p, Read& r) {
  for (;;) {
    if (!st.ensure(4)) return false;
    uint32_t blockSize = le32(st.data());
    if (!st.ensure(4 + blockSize)) return false;
    const uint8_t* b = st.data() + 4;
    int32_t refId = le32s(b);
    bool stop = refId < 0 || refId > chr20;
    bool take = false;
    if (!stop && refId == chr20) {
      uint16_t flag = le16(b + 14);
      uint8_t mapq = b[9];
      take = !(flag & (0x4 | 0x100 | 0x200 | 0x400)) && mapq >= p.minMapq;
      if (take) {
        int64_t pos = le32s(b + 4);
        uint8_t lName = b[8];
        uint16_t nCig = le16(b + 12);
        int32_t lSeq = le32s(b + 16);
        const uint8_t* cig = b + 32 + lName;
        const uint8_t* sq = cig + 4 * (size_t)nCig;
        const uint8_t* ql = sq + (lSeq + 1) / 2;
        r.start = pos;
        r.mapq = mapq;
        r.cigar.resize(nCig);
        i64 span = 0;
        for (uint16_t i = 0; i < nCig; i++) {
          uint32_t c = le32(cig + 4 * (size_t)i);
          r.cigar[i] = c;
          int op = c & 0xf;
          if (op == 0 || op == 2 || op == 3 || op == 7 || op == 8) span += c >> 4;
        }
        r.end = pos + span;
        i64 qlen = 0;
        for (uint16_t i = 0; i < nCig; i++) {
          int op = r.cigar[i] & 0xf;
          if (op == 0 || op == 1 || op == 4 || op == 7 || op == 8) qlen += r.cigar[i] >> 4;
        }
        if (qlen != lSeq || span <= 0) {  // no usable sequence (e.g. "*")
          take = false;
          st.advance(4 + blockSize);
          continue;
        }
        static const char kNt[] = "=ACMGRSVTWYHKDBN";
        r.seq.resize(lSeq);
        for (int32_t i = 0; i < lSeq; i++) {
          int nib = (sq[i >> 1] >> (4 * (1 - (i & 1)))) & 0xf;
          r.seq[i] = kNt[nib];
        }
        r.qual.resize(lSeq);
        bool missing = lSeq > 0 && ql[0] == 0xff;
        for (int32_t i = 0; i < lSeq; i++) r.qual[i] = missing ? (char)30 : (char)ql[i];
        r.events.clear();
      }
    }
    st.advance(4 + blockSize);
    if (stop) return false;
    if (take) return true;
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 5) {
    std::fprintf(stderr, "usage: %s reads.bam ref.fa out.vcf threads [key=value ...]\n", argv[0]);
    return 1;
  }
  const char* bamPath = argv[1];
  const char* fastaPath = argv[2];
  const char* outPath = argv[3];
  int threads = std::atoi(argv[4]);
  if (threads < 1) threads = 1;

  std::string ref = readFasta(fastaPath);
  BgzfStream st(bamPath, threads);
  BamHeader hdr;
  int chr20 = readHeader(st, hdr);
  if (chr20 < 0) {
    std::fprintf(stderr, "no chr20 in header\n");
    return 1;
  }

  Params p;
  p.platform = hdr.platform;
  if (p.platform == PACBIO) {
    p.minAlt = 2;
    p.minAF = 0.1;
    p.errFloor = 0.001;
    p.indelErr = 0.001;
  } else if (p.platform == ONT) {
    p.minAlt = 3;
    p.minAF = 0.15;
    p.errFloor = 0.01;
    p.indelErr = 0.03;
    p.minDepth = 4;
  }
  // Optional overrides for tuning: key=value.
  for (int i = 5; i < argc; i++) {
    std::string kv = argv[i];
    size_t eq = kv.find('=');
    if (eq == std::string::npos) continue;
    std::string k = kv.substr(0, eq);
    double v = std::atof(kv.substr(eq + 1).c_str());
    if (k == "minMapq") p.minMapq = (int)v;
    else if (k == "mapqFull") p.mapqFull = (int)v;
    else if (k == "minAlt") p.minAlt = (int)v;
    else if (k == "minAF") p.minAF = v;
    else if (k == "minDepth") p.minDepth = (int)v;
    else if (k == "errFloor") p.errFloor = v;
    else if (k == "errScale") p.errScale = v;
    else if (k == "indelErr") p.indelErr = v;
    else if (k == "pSnvHet") p.pSnvHet = v;
    else if (k == "pSnvHom") p.pSnvHom = v;
    else if (k == "pIndHet") p.pIndHet = v;
    else if (k == "pIndHom") p.pIndHom = v;
    else if (k == "minQual") p.minQual = v;
    else if (k == "window") p.window = (int)v;
    else if (k == "ambK") p.ambK = (int)v;
  }

  Caller caller(ref, p);
  i64 ws = 0;
  Read next;
  bool have = nextRead(st, chr20, p, next);
  while (have) {
    while (ws + p.window <= next.start) {
      caller.flush(ws, ws + p.window);
      ws += p.window;
    }
    caller.addRead(std::move(next));
    next = Read();
    have = nextRead(st, chr20, p, next);
  }
  while (ws < (i64)ref.size()) {
    caller.flush(ws, ws + p.window);
    ws += p.window;
  }
  caller.writeVcf(outPath);
  std::fprintf(stderr, "platform=%d calls=%zu\n", (int)p.platform, caller.numCalls());
  return 0;
}
