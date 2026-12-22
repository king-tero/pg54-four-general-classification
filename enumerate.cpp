#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
const int NW = 16;
struct Bits {
  array<uint64_t, NW> a{};
  bool any() const {
    for (auto x : a)
      if (x) return true;
    return false;
  }
  int first() const {
    for (int i = 0; i < NW; i++)
      if (a[i]) return i * 64 + std::countr_zero(a[i]);
    return -1;
  }
  void set(int i) { a[i / 64] |= 1ULL << (i % 64); }
  void clear(int i) { a[i / 64] &= ~(1ULL << (i % 64)); }
  void intersect(const Bits& b) {
    for (int i = 0; i < NW; i++) a[i] &= b.a[i];
  }
  void subtract(const Bits& b) {
    for (int i = 0; i < NW; i++) a[i] &= ~b.a[i];
  }
};
int gm[4][4] = {{0, 0, 0, 0}, {0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}},
    sm[4][4096], nm[4096], idx[4096];
vector<int> base, cand, chosen;
vector<Bits> adj, forb;
vector<int> hyperplanes;
vector<Bits> hmasks;
array<vector<int>, 4096> through;
vector<int> hcounts;
int maxhyp = 22;
long long solutions = 0, nodes = 0;
int target;
template <class F>
void plane(int a, int b, int c, F f) {
  for (int u = 0; u < 4; u++)
    for (int v = 0; v < 4; v++) f(nm[a ^ sm[u][b] ^ sm[v][c]]);
  for (int v = 0; v < 4; v++) f(nm[b ^ sm[v][c]]);
  f(c);
}
void colors(Bits rem, vector<int>& vs, vector<int>& cs) {
  int col = 0;
  while (rem.any()) {
    col++;
    Bits avail = rem;
    while (avail.any()) {
      int v = avail.first();
      vs.push_back(v);
      cs.push_back(col);
      rem.clear(v);
      avail.clear(v);
      avail.subtract(adj[v]);
    }
  }
}
void dfs(Bits opts) {
  nodes++;
  if ((int)chosen.size() == target) {
    solutions++;
    vector<uint16_t> row{0};
    for (int i : chosen) {
      int v = cand[i], t = v >> 10;
      row.push_back(sm[t == 2 ? 3 : t == 3 ? 2 : 1][v] & 1023);
    }
    sort(row.begin(), row.end());
    for (int v : row) cout << v << ' ';
    cout << '\n';
    return;
  }
  vector<int> vs, cs;
  colors(opts, vs, cs);
  for (int j = (int)vs.size() - 1; j >= 0; j--) {
    if ((int)chosen.size() + cs[j] < target) return;
    int v = vs[j];
    Bits next = opts;
    next.intersect(adj[v]);
    for (int a : chosen) next.subtract(forb[v * cand.size() + a]);
    int candidates = 0;
    for (auto word : next.a) candidates += std::popcount(word);
    if (candidates + (int)chosen.size() + 1 < target) {
      opts.clear(v);
      continue;
    }
    for (unsigned i = 0; i < chosen.size(); i++)
      for (unsigned k = 0; k < i; k++)
        plane(cand[v], cand[chosen[i]], cand[chosen[k]], [&](int p) {
          if (idx[p] >= 0) next.clear(idx[p]);
        });
    bool admissible = true;
    for (int h : through[cand[v]]) {
      hcounts[h]++;
      if (hcounts[h] > maxhyp) admissible = false;
      if (hcounts[h] == maxhyp) next.subtract(hmasks[h]);
    }
    chosen.push_back(v);
    if (admissible) dfs(next);
    chosen.pop_back();
    for (int h : through[cand[v]]) hcounts[h]--;
    opts.clear(v);
  }
}
int main() {
  int v;
  while (cin >> v) {
    if (v < 1 || v >= 1024) return 2;
    base.push_back(v);
  }
  if (base.size() < 9 || base.size() > 11) return 2;
  target = 20 - base.size();
  if (base.size() == 9) maxhyp = 9;
  base.push_back(1024);
  for (int a = 0; a < 4; a++)
    for (int v = 0; v < 4096; v++) {
      int r = 0;
      for (int i = 0; i < 6; i++) r |= gm[a][(v >> (2 * i)) & 3] << (2 * i);
      sm[a][v] = r;
    }
  for (int v = 1; v < 4096; v++) {
    int f = 0;
    while (((v >> (2 * f)) & 3) == 0) f++;
    int c = (v >> (2 * f)) & 3;
    nm[v] = sm[c == 2 ? 3 : c == 3 ? 2 : 1][v];
  }
  fill(begin(idx), end(idx), -1);
  // A new point cannot lie on a plane spanned by three fixed points.
  array<bool, 4096> bad{};
  for (unsigned i = 0; i < base.size(); i++)
    for (unsigned j = 0; j < i; j++)
      for (unsigned k = 0; k < j; k++)
        plane(base[i], base[j], base[k], [&](int p) { bad[p] = true; });
  for (int v = 1; v < 4096; v++)
    if (nm[v] == v && (v >> 10) != 0 && !bad[v]) {
      idx[v] = cand.size();
      cand.push_back(v);
    }
  if (cand.size() > NW * 64) {
    cerr << "too many\n";
    return 3;
  }
  Bits all;
  for (unsigned i = 0; i < cand.size(); i++) all.set(i);
  // Compatibility excludes coplanarity with a pair of fixed points.
  adj.resize(cand.size());
  for (unsigned i = 0; i < cand.size(); i++) {
    adj[i] = all;
    adj[i].clear(i);
    for (unsigned a = 0; a < base.size(); a++)
      for (unsigned b = 0; b < a; b++)
        plane(cand[i], base[a], base[b], [&](int p) {
          if (idx[p] >= 0) adj[i].clear(idx[p]);
        });
  }
  // Triple masks exclude coplanarity with a single fixed point.
  forb.resize(cand.size() * cand.size());
  for (unsigned i = 0; i < cand.size(); i++)
    for (unsigned j = 0; j < i; j++) {
      Bits b;
      for (int p : base)
        plane(cand[i], cand[j], p, [&](int p) {
          if (idx[p] >= 0) b.set(idx[p]);
        });
      forb[i * cand.size() + j] = b;
      forb[j * cand.size() + i] = b;
    }
  if (maxhyp == 9)
    for (int h = 1; h < 4096; h++)
      if (nm[h] == h) hyperplanes.push_back(h);
  hmasks.resize(hyperplanes.size());
  hcounts.resize(hyperplanes.size());
  for (unsigned j = 0; j < hyperplanes.size(); j++) {
    int h = hyperplanes[j];
    for (int v = 1; v < 4096; v++)
      if (nm[v] == v) {
        int dot = 0;
        for (int k = 0; k < 6; k++)
          dot ^= gm[(h >> (2 * k)) & 3][(v >> (2 * k)) & 3];
        if (!dot) {
          through[v].push_back(j);
          if (idx[v] >= 0) hmasks[j].set(idx[v]);
        }
      }
    for (int v : base) {
      int dot = 0;
      for (int k = 0; k < 6; k++)
        dot ^= gm[(h >> (2 * k)) & 3][(v >> (2 * k)) & 3];
      if (!dot) hcounts[j]++;
    }
    if (hcounts[j] > maxhyp) {
      cerr << "invalid initial hyperplane bound\n";
      return 4;
    }
    if (hcounts[j] == maxhyp) all.subtract(hmasks[j]);
  }
  dfs(all);
  cout << "EXHAUSTED " << solutions << ' ' << nodes << '\n';
  return cout.good() ? 0 : 1;
}
