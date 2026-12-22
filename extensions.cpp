// Direct check by deleting at most nine points and inserting exterior points.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
void check(bool ok) {
  if (!ok) throw runtime_error("inconsistent data");
}
int times4(int a, int b) {
  int u = 0;
  while (b) {
    if (b & 1) u ^= a;
    b >>= 1;
    a <<= 1;
    if (a & 4) a ^= 7;
  }
  return u;
}
int scale4[4][4096], N[4096];
vector<int> points;
void init() {
  for (int a = 0; a < 4; a++)
    for (int x = 0; x < 4096; x++)
      for (int i = 0; i < 6; i++)
        scale4[a][x] |= times4(a, x >> (2 * i) & 3) << (2 * i);
  for (int x = 1; x < 4096; x++) {
    N[x] = min({x, scale4[2][x], scale4[3][x]});
    if (N[x] == x) points.push_back(x);
  }
}
int dot4(int x, int y) {
  int d = 0;
  while (x && y) {
    d ^= times4(x & 3, y & 3);
    x >>= 2;
    y >>= 2;
  }
  return d;
}
template <class F>
void plane(int x, int y, int z, F apply) {
  for (int a = 0; a < 4; a++) {
    for (int b = 0; b < 4; b++) apply(N[x ^ scale4[a][y] ^ scale4[b][z]]);
    apply(N[y ^ scale4[a][z]]);
  }
  apply(z);
}
struct Set {
  array<uint64_t, 6> a{};
  bool any() const {
    for (auto w : a)
      if (w) return true;
    return false;
  }
  int first() const {
    for (int i = 0; i < 6; i++)
      if (a[i]) return 64 * i + countr_zero(a[i]);
    throw runtime_error("Empty set");
  }
  int count() const {
    int n = 0;
    for (auto w : a) n += popcount(w);
    return n;
  }
  bool operator[](int i) const { return a[i / 64] >> (i % 64) & 1; }
  void set(int i) { a[i / 64] |= 1ull << (i % 64); }
  void reset(int i) { a[i / 64] &= ~(1ull << (i % 64)); }
  Set& operator&=(const Set& b) {
    for (int j = 0; j < 6; j++) a[j] &= b.a[j];
    return *this;
  }
  Set operator&(const Set& b) const {
    Set u = *this;
    u &= b;
    return u;
  }
  Set operator~() const {
    Set u = *this;
    for (auto& w : u.a) w = ~w;
    return u;
  }
};
int idx[4096];
vector<int> X, C, base, chosen;
vector<Set> adj, bad;
long long calls = 0;
int target;
int current_weight;
int tally[2]{}, solutions;
void answer() {
  vector<int> Y = base;
  for (int a : chosen) Y.push_back(C[a]);
  int nines = 0;
  for (int h : points) {
    int hits = 0;
    for (int p : Y) hits += dot4(p, h) == 0;
    check(hits <= 9);
    nines += hits == 9;
  }
  check(nines == 72 || nines == 63);
  int type = nines == 63;
  tally[type] += current_weight;
  solutions++;
  if (target == 6) {
    cout << "DELTAS " << type << ' ' << current_weight;
    for (int p : X)
      if (find(base.begin(), base.end(), p) == base.end()) cout << ' ' << p;
    cout << " +";
    for (int i : chosen) cout << ' ' << C[i];
    cout << '\n';
  }
}
void extend(Set remaining) {
  calls++;
  if (int(chosen.size()) == target) {
    answer();
    return;
  }
  int need = target - int(chosen.size());
  if (int(remaining.count()) < need) return;
  // Properly colour the candidate graph, then use upper bounds for prefixes.
  int n = 0, k = 0, colour[384], order[384];
  Set todo = remaining;
  while (todo.any()) {
    k++;
    Set same = todo;
    while (same.any()) {
      int i = same.first();
      same.reset(i);
      todo.reset(i);
      same &= ~adj[i];
      order[n] = i;
      colour[n++] = k;
    }
  }
  for (int j = n - 1; j >= 0 && colour[j] >= need; j--) {
    int i = order[j];
    remaining.reset(i);
    Set next = remaining & adj[i];
    for (int u : chosen) next &= ~bad[u * C.size() + i];
    if (int(next.count()) < need - 1) continue;
    for (int u : chosen)
      for (int v : chosen)
        if (u < v) {
          plane(C[i], C[u], C[v], [&](int p) {
            if (idx[p] >= 0) next.reset(idx[p]);
          });
        }
    chosen.push_back(i);
    extend(next);
    chosen.pop_back();
  }
}
void run(unsigned mask) {
  base.clear();
  bool excluded[4096]{};
  fill(begin(idx), end(idx), -1);
  for (int j = 0; j < 21; j++) {
    excluded[X[j]] = true;
    if (mask >> j & 1) base.push_back(X[j]);
  }
  target = 21 - base.size();
  for (int p : base)
    for (int q : base)
      if (p < q)
        for (int r : base)
          if (q < r) plane(p, q, r, [&](int x) { excluded[x] = true; });
  C.clear();
  for (int x : points)
    if (!excluded[x]) {
      idx[x] = C.size();
      C.push_back(x);
    }
  int m = C.size();
  if (m < target) return;
  check(m <= 384);
  Set all;
  for (int i = 0; i < m; i++) all.set(i);
  adj.assign(m, all);
  for (int i = 0; i < m; i++)
    for (int p : base)
      for (int q : base)
        if (p < q) {
          plane(C[i], p, q, [&](int x) {
            if (idx[x] >= 0) adj[i].reset(idx[x]);
          });
        }
  bad.assign(m * m, Set{});
  for (int i = 0; i < m; i++)
    for (int j = 0; j < i; j++)
      if (adj[i][j]) {
        Set mask;
        for (int p : base)
          plane(p, C[i], C[j], [&](int x) {
            if (idx[x] >= 0) mask.set(idx[x]);
          });
        bad[i * m + j] = bad[j * m + i] = mask;
      }
  extend(all);
}
int main() {
  init();
  for (int i = 0; i < 21; i++) {
    int v;
    cin >> v;
    check(bool(cin) && v > 0 && v < 4096);
    X.push_back(N[v]);
  }
  int n;
  while (cin >> n) {
    int nrep, weight;
    cin >> nrep;
    tally[0] = tally[1] = solutions = calls = weight = 0;
    for (int i = 0; i < nrep; i++) {
      unsigned s;
      cin >> s >> current_weight;
      check(cin && popcount(s) == n && current_weight > 0);
      weight += current_weight;
      run(s);
    }
    cout << "SIZE " << n << ' ' << nrep << ' ' << weight << ' ' << solutions
         << ' ' << tally[0] << ' ' << tally[1] << ' ' << calls << endl;
  }
}
