// SPDX-License-Identifier: GPL-3.0-only
// Binary input adapter. Use the original IBDmix LOD, stack, segment and
// recorder.
#include "IBDmix/Genotype_Reader.h"
#include "IBDmix/IBD_Segment.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <zlib.h>
using namespace std;
using byte_t = unsigned char;

// Each output row is [AC,AN] (native uint32), then 4 genotypes/byte.
// The Python driver adds POS, chromosome partition and one archaic GT per
// reference.
extern "C" int pack38(const int8_t *g, int rows, int n, byte_t *out,
                      int threads, int haploid) {
  int bad = 0;
#pragma omp parallel for num_threads(threads) reduction(+ : bad)               \
    schedule(static)
  for (int r = 0; r < rows; r++) {
    auto dst = out + size_t(r) * (8 + (n + 3) / 4);
    uint32_t ac = 0, an = 0;
    for (int j = 0; j < n; j += 4) {
      unsigned code = 0;
      for (int k = 0; k < 4 && j + k < n; k++) {
        int a = g[size_t(r) * n + j + k];
        if (a == -9)
          a = 3;
        else if (a < 0 || a > 2 || (haploid && a == 1)) {
          ++bad;
          a = 3;
        } else {
          ac += a;
          an += 2;
        }
        code |= unsigned(a) << (2 * k);
      }
      dst[8 + j / 4] = code;
    }
    memcpy(dst, &ac, 4);
    memcpy(dst + 4, &an, 4);
  }
  return bad;
}

#ifndef PACK_ONLY
struct Caller {
  IBD_Pool pool;
  vector<unique_ptr<IBD_Segment>> seg;
  LodCalculator calc{0.01, 0.002, 2, 1e-200};
  ofstream out;
  int prev = -1;
  uint64_t seen = 0;
  Caller(const vector<string> &samples, const string &path, double cutoff)
      : out(path) {
    if (!out)
      throw runtime_error("cannot write " + path);
    for (auto &name : samples) {
      seg.emplace_back(new IBD_Segment(name, cutoff, &pool, true));
      seg.back()->add_recorder(make_shared<CountRecorder>());
    }
    out << "ID\tchrom\tstart\tend\tslod";
    seg.front()->writeHeader(out);
    out << '\n';
  }
  void flush() {
    for (auto &s : seg)
      s->purge(out);
  }
  void step(const string &chrom, uint32_t pos, int part, int ag, uint32_t ac,
            uint32_t an, int mac, const byte_t *data) {
    if (ag == 9 || !an)
      return;
    if (prev >= 0 && prev != part)
      flush();
    prev = part;
    seen++;
    unsigned char mask = (ag >= 4 ? IN_MASK : 0);
    ag &= 3;
    if (ac <= unsigned(mac))
      mask |= MAF_LOW;
    if (an - ac <= unsigned(mac))
      mask |= MAF_HIGH;
    calc.update_lod_cache(char('0' + ag), double(ac) / an, !mask);
    double score[4] = {0, 0, 0, 0};
    unsigned char bits[4] = {mask, mask, mask, mask};
    // Avoid computing an infinite LOD for impossible homozygotes at fixed
    // sites.
    for (int k = 0; k < 3; k++)
      if ((k == 0 && ac < an) || (k == 1 && ac && ac < an) || (k == 2 && ac))
        score[k] = calc.calculate_lod(char('0' + k));
    if (mask && ag == 0)
      bits[2] |= RECOVER_0_2;
    if (mask && ag == 2)
      bits[0] |= RECOVER_2_0;
    for (size_t j = 0; j < seg.size(); j++) {
      unsigned k = (data[j / 4] >> (2 * (j % 4))) & 3;
      seg[j]->add_lod(chrom, pos, score[k], bits[k], out);
    }
  }
};

int main(int argc, char **argv) try {
  if (argc < 10)
    throw runtime_error("usage: score shard.gz ids chrom lod mac threads "
                        "nsites prefix refs...");
  ifstream names(argv[2]);
  vector<string> ids;
  string line;
  while (names >> line)
    ids.push_back(line);
  if (ids.empty())
    throw runtime_error("empty sample list");
  string chrom = argv[3];
  int mac = stoi(argv[5]), nr = argc - 9, threads = min(nr, stoi(argv[6]));
  size_t expected = stoull(argv[7]);
  vector<unique_ptr<Caller>> callers;
  for (int i = 0; i < nr; i++)
    callers.emplace_back(
        new Caller(ids, string(argv[8]) + argv[9 + i] + ".txt", stod(argv[4])));
  gzFile in = gzopen(argv[1], "rb");
  if (!in)
    throw runtime_error("cannot open shard");
  size_t stride = 13 + nr + (ids.size() + 3) / 4, count = 0;
  vector<byte_t> buffer(stride * 512);
  uint32_t last = 0;
  for (;;) {
    int n = gzread(in, buffer.data(), buffer.size());
    if (n < 0 || n % stride)
      throw runtime_error("invalid compressed shard");
    if (!n)
      break;
    for (int j = 0; j < n; j += stride) {
      uint32_t p, ac, an;
      auto b = buffer.data() + j;
      memcpy(&p, b, 4);
      memcpy(&ac, b + 4, 4);
      memcpy(&an, b + 8, 4);
      if (p <= last || ac > an || b[12] > 4)
        throw runtime_error("bad site order or counts");
      last = p;
    }
    count += n / stride;
#pragma omp parallel for num_threads(threads) schedule(static)
    for (int i = 0; i < nr; i++) {
      for (int j = 0; j < n; j += stride) {
        auto b = buffer.data() + j;
        uint32_t p, ac, an;
        memcpy(&p, b, 4);
        memcpy(&ac, b + 4, 4);
        memcpy(&an, b + 8, 4);
        callers[i]->step(chrom, p, b[12], b[13 + i], ac, an, mac, b + 13 + nr);
      }
    }
    for (auto &ptr : callers)
      if (!ptr->out)
        throw runtime_error("output error (disk full?)");
  }
  if (gzclose(in) != Z_OK || count != expected)
    throw runtime_error("truncated shard");
  for (int i = 0; i < nr; i++) {
    auto &x = *callers[i];
    x.flush();
    x.out.close();
    if (!x.out || !x.seen)
      throw runtime_error("empty reference overlap or output error: " +
                          string(argv[i + 9]));
    cout << argv[i + 9] << '\t' << x.seen << '\n';
  }
  return 0;
} catch (exception &e) {
  cerr << "GU: " << e.what() << '\n';
  return 1;
}
#endif
