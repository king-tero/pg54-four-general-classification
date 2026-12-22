#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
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
int sc[4][1024], normal[1024];
array<bool, 1024> used{};
vector<int> S = {1, 4, 16, 64, 85, 256}, C, chosen;
array<long long, 7> counts{};
ofstream out;
// Record exactly those sums of weight at most two that use the new column.
bool add(int v, vector<int>& delta) {
  array<bool, 1024> local{};
  auto put = [&](int x) {
    if (used[x] || local[x]) return false;
    local[x] = true;
    delta.push_back(x);
    return true;
  };
  for (int a = 1; a < 4; a++) {
    if (!put(sc[a][v])) return false;
    for (int s : S)
      for (int b = 1; b < 4; b++)
        if (!put(sc[a][v] ^ sc[b][s])) return false;
  }
  return true;
}
void dfs(unsigned begin) {
  counts[chosen.size()]++;
  if (chosen.size() >= 3) {
    out << chosen.size();
    for (int x : chosen) out << ' ' << x;
    out << '\n';
  }
  if (chosen.size() == 6) return;
  for (unsigned i = begin; i < C.size(); i++) {
    vector<int> d;
    if (!add(C[i], d)) continue;
    for (int x : d) used[x] = true;
    S.push_back(C[i]);
    chosen.push_back(C[i]);
    dfs(i + 1);
    chosen.pop_back();
    S.pop_back();
    for (int x : d) used[x] = false;
  }
}
int main(int argc, char** argv) {
  if (argc != 2) return 2;
  for (int a = 0; a < 4; a++)
    for (int v = 0; v < 1024; v++) {
      for (int i = 0; i < 5; i++)
        sc[a][v] |= mul(a, (v >> (2 * i)) & 3) << (2 * i);
    }
  for (int v = 1; v < 1024; v++) {
    int j = 0;
    while (!((v >> (2 * j)) & 3)) j++;
    int a = (v >> (2 * j)) & 3;
    normal[v] = sc[a == 2 ? 3 : a == 3 ? 2 : 1][v];
  }
  used[0] = true;
  vector<int> base = S;
  S.clear();
  for (int v : base) {
    vector<int> d;
    if (!add(v, d)) return 3;
    for (int x : d) used[x] = true;
    S.push_back(v);
  }
  for (int v = 256; v < 1024; v++)
    if (normal[v] == v) {
      vector<int> d;
      if (add(v, d)) C.push_back(v);
    }
  assert(C.size() == 150);
  out.open(argv[1]);
  if (!out) return 4;
  dfs(0);
  out.close();
  if (!out) return 5;
  for (unsigned j = 0; j < counts.size(); j++)
    cout << j << ' ' << counts[j] << '\n';
}
