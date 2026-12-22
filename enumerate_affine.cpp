#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
// Affine coordinates (a,1) over GF(4), using the polynomial X^2 + X + 1.
int mul(int a, int b) {
  int r = 0;
  while (b) {
    if (b & 1) r ^= a;
    b >>= 1;
    a <<= 1;
    if (a & 4) a ^= 7;
  }
  return r;
}
int sc[4][1024], norm[1024];
int dot(int a, int b) {
  int r = 0;
  for (int i = 0; i < 5; i++) r ^= mul((a >> (2 * i)) & 3, (b >> (2 * i)) & 3);
  return r;
}
struct Set {
  array<uint64_t, 11> b{};
  void put(int i) { b[i / 64] |= 1ULL << (i % 64); }
  void del(int i) { b[i / 64] &= ~(1ULL << (i % 64)); }
  bool nonempty() const {
    for (auto x : b)
      if (x) return true;
    return false;
  }
  int last() const {
    for (int j = 10; j >= 0; j--)
      if (b[j]) return 64 * j + 63 - std::countl_zero(b[j]);
    return -1;
  }
  void meet(const Set& o) {
    for (int j = 0; j < 11; j++) b[j] &= o.b[j];
  }
  void minus(const Set& o) {
    for (int j = 0; j < 11; j++) b[j] &= ~o.b[j];
  }
};
vector<int> H, A, chosen;
int id[1024], wanted, cap;
vector<Set> adj, forbid, masks;
vector<array<int, 341>> on;
vector<int> counts;
long long solutions = 0, nodes = 0;
void color(Set s, vector<int>& vertices, vector<int>& bounds) {
  int n = 0;
  while (s.nonempty()) {
    n++;
    Set independent = s;
    while (independent.nonempty()) {
      int i = independent.last();
      vertices.push_back(i);
      bounds.push_back(n);
      s.del(i);
      independent.del(i);
      independent.minus(adj[i]);
    }
  }
}
void visit(Set available) {
  nodes++;
  if ((int)chosen.size() == wanted) {
    solutions++;
    vector<uint16_t> row{0};
    for (int i : chosen) row.push_back(A[i]);
    sort(row.begin(), row.end());
    for (int v : row) cout << v << ' ';
    cout << '\n';
    return;
  }
  vector<int> order, bounds;
  color(available, order, bounds);
  for (int k = (int)order.size() - 1; k >= 0; k--) {
    if ((int)chosen.size() + bounds[k] < wanted) return;
    int i = order[k];
    Set next = available;
    next.meet(adj[i]);
    for (int j : chosen) next.minus(forbid[i * A.size() + j]);
    int candidates = 0;
    for (auto word : next.b) candidates += std::popcount(word);
    if (candidates + (int)chosen.size() + 1 < wanted) {
      available.del(i);
      continue;
    }
    for (unsigned j = 0; j < chosen.size(); j++)
      for (unsigned l = 0; l < j; l++)
        for (int c = 0; c < 4; c++)
          for (int d = 0; d < 4; d++) {
            int a =
                A[i] ^ sc[c][A[chosen[j]] ^ A[i]] ^ sc[d][A[chosen[l]] ^ A[i]];
            if (id[a] >= 0) next.del(id[a]);
          }
    bool ok = true;
    if (cap < 22)
      for (int h : on[i]) {
        counts[h]++;
        if (counts[h] > cap)
          ok = false;
        else if (counts[h] == cap)
          next.minus(masks[h]);
      }
    chosen.push_back(i);
    if (ok) visit(next);
    chosen.pop_back();
    if (cap < 22)
      for (int h : on[i]) counts[h]--;
    available.del(i);
  }
}
int main() {
  int v;
  while (cin >> v) {
    if (v < 1 || v >= 1024) return 2;
    H.push_back(v);
  }
  if (H.size() < 9 || H.size() > 11) return 2;
  wanted = 20 - H.size();
  cap = H.size() == 9 ? 9 : 22;
  for (int a = 0; a < 4; a++)
    for (int v = 0; v < 1024; v++)
      for (int j = 0; j < 5; j++)
        sc[a][v] |= mul(a, (v >> (2 * j)) & 3) << (2 * j);
  for (int v = 1; v < 1024; v++) {
    int j = 0;
    while (!((v >> (2 * j)) & 3)) j++;
    int a = (v >> (2 * j)) & 3;
    norm[v] = sc[a == 2 ? 3 : a == 3 ? 2 : 1][v];
  }
  // s1 and s2 are sums supported on at most one or two section points.
  array<bool, 1024> s1{}, s2{};
  s1[0] = true;
  for (int x : H)
    for (int a = 1; a < 4; a++) s1[sc[a][x]] = true;
  s2 = s1;
  for (unsigned i = 0; i < H.size(); i++)
    for (unsigned j = 0; j < i; j++)
      for (int a = 1; a < 4; a++)
        for (int b = 1; b < 4; b++) s2[sc[a][H[i]] ^ sc[b][H[j]]] = true;
  assert(size_t(count(s2.begin(), s2.end(), true)) ==
         1 + 3 * H.size() + 9 * H.size() * (H.size() - 1) / 2);
  fill(begin(id), end(id), -1);
  for (int a = 0; a < 1024; a++)
    if (!s2[a]) {
      id[a] = A.size();
      A.push_back(a);
    }
  assert(A.size() <= 704);
  Set all;
  adj.resize(A.size());
  for (unsigned i = 0; i < A.size(); i++) {
    all.put(i);
    for (unsigned j = 0; j < A.size(); j++)
      if (i != j && !s2[A[i] ^ A[j]] && !s1[A[i] ^ sc[2][A[j]]] &&
          !s1[A[i] ^ sc[3][A[j]]])
        adj[i].put(j);
  }
  // Eliminate triples violating the affine conditions with the origin or H.
  forbid.resize(A.size() * A.size());
  for (unsigned i = 0; i < A.size(); i++)
    for (unsigned j = 0; j < i; j++) {
      Set z;
      auto put = [&](int a) {
        if (id[a] >= 0) z.put(id[a]);
      };
      for (int s = 0; s < 1024; s++)
        if (s1[s]) {
          put(A[i] ^ s);
          put(A[j] ^ s);
          put(sc[2][A[i]] ^ sc[3][A[j]] ^ s);
          put(sc[3][A[i]] ^ sc[2][A[j]] ^ s);
        }
      for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++) put(sc[a][A[i]] ^ sc[b][A[j]]);
      forbid[i * A.size() + j] = z;
      forbid[j * A.size() + i] = z;
    }
  // In the size-nine case, every other hyperplane also has at most nine points.
  if (cap < 22) {
    vector<int> forms;
    for (int h = 1; h < 1024; h++)
      if (norm[h] == h) forms.push_back(h);
    assert(forms.size() == 341);
    on.resize(A.size());
    masks.resize(1364);
    counts.resize(1364);
    for (unsigned j = 0; j < forms.size(); j++) {
      int z = 0;
      for (int h : H) z += dot(h, forms[j]) == 0;
      for (int t = 0; t < 4; t++) counts[4 * j + t] = z + (t == 0);
      for (unsigned i = 0; i < A.size(); i++) {
        int k = 4 * j + dot(A[i], forms[j]);
        on[i][j] = k;
        masks[k].put(i);
      }
    }
    for (int h = 0; h < 1364; h++) {
      assert(counts[h] <= cap);
      if (counts[h] == cap) all.minus(masks[h]);
    }
  }
  visit(all);
  cout << "EXHAUSTED " << solutions << ' ' << nodes << '\n';
  return cout.good() ? 0 : 1;
}
