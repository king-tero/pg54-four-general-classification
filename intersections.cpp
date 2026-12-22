// Exact intersection moments for the two 21-point classes in PG(5,4).
// Classify subsets by a distinguished deletion and its point orbit.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <deque>
#include <iostream>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using namespace std;
using Point = uint16_t;
using Mask = uint32_t;
constexpr int n = 21;
constexpr Mask width = 1u << n;
array<array<Point, n>, 2> X;
int mul[4][4] = {{0, 0, 0, 0}, {0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}};
Point sc[4][4096], normal[4096], square_map[4096];
void require(bool ok) {
  if (!ok) throw runtime_error("Consistency check failed");
}
int digit(Point x, int j) { return (x >> (2 * j)) & 3; }
void init() {
  for (int i = 0; i < 4; i++)
    for (int x = 0; x < 4096; x++)
      for (int j = 0; j < 6; j++) sc[i][x] |= mul[i][digit(x, j)] << (2 * j);
  for (int x = 1; x < 4096; x++) {
    for (int j = 0; j < 6; j++)
      square_map[x] |= mul[digit(x, j)][digit(x, j)] << (2 * j);
    int c = digit(x, countr_zero(unsigned(x)) / 2);
    normal[x] = sc[mul[c][c]][x];
  }
}
struct Mat {
  array<Point, 6> col = {1, 4, 16, 64, 256, 1024};
  bool frob = false;
  auto operator<=>(const Mat&) const = default;
  Point operator()(Point v) const {
    if (frob) v = square_map[v];
    Point a = 0;
    for (int j = 0; j < 6; j++) a ^= sc[digit(v, j)][col[j]];
    return a;
  }
  Point image(Point v) const { return normal[(*this)(v)]; }
};
Mat operator*(const Mat& a, const Mat& b) {
  Mat m;
  m.frob = a.frob != b.frob;
  for (int i = 0; i < 6; i++) m.col[i] = a(b.col[i]);
  return m;
}
Mat inverse(Mat m) {
  Mat u;
  u.frob = m.frob;
  for (int j = 0; j < 6; j++) {
    int i = j;
    while (i < 6 && !digit(m.col[i], j)) i++;
    require(i < 6);
    swap(m.col[i], m.col[j]);
    swap(u.col[i], u.col[j]);
    int z = digit(m.col[j], j), a = mul[z][z];
    m.col[j] = sc[a][m.col[j]];
    u.col[j] = sc[a][u.col[j]];
    for (int t = 0; t < 6; t++)
      if (j != t) {
        int b = digit(m.col[t], j);
        m.col[t] ^= sc[b][m.col[j]];
        u.col[t] ^= sc[b][u.col[j]];
      }
  }
  if (u.frob)
    for (auto& v : u.col) v = square_map[v];
  return u;
}

// Normalized representative of the map restricted to the first r coordinates.
Mat restrict_map(Mat m, int r) {
  require(m.col[0] != 0);
  int c = digit(m.col[0], countr_zero(unsigned(m.col[0])) / 2);
  for (int i = 0; i < r; i++) {
    require(m.col[i] && m.col[i] < 1 << (2 * r));
    m.col[i] = sc[mul[c][c]][m.col[i]];
  }
  for (int j = r; j < 6; j++) m.col[j] = 1 << (2 * j);
  return m;
}
struct Slot {
  Point representative;
  Mat transport;
};
struct Type {
  int r;
  vector<Point> points;
  vector<Mat> group;
  unordered_map<Point, Slot> locations;
  map<Point, int> children;
  int count[2]{};
  Mask sample[2]{};
  Type(int d, vector<Point> p) : r(d), points(move(p)) {
    sort(points.begin(), points.end());
  }
  Slot point_orbit(Point z) {
    if (group.size() == 1) return {z, Mat{}};
    if (auto it = locations.find(z); it != locations.end()) return it->second;
    for (const auto& g : group) {
      Point y = g.image(z);
      if (!locations.contains(y)) locations.emplace(y, Slot{z, inverse(g)});
    }
    return locations.at(z);
  }
  void audit() {
    sort(group.begin(), group.end());
    require(!group.empty() &&
            adjacent_find(group.begin(), group.end()) == group.end());
    require(binary_search(group.begin(), group.end(), Mat{}));
    vector<Point> image;
    for (const Mat& g : group) {
      image.clear();
      for (Point p : points) image.push_back(g.image(p));
      sort(image.begin(), image.end());
      require(image == points && g * inverse(g) == Mat{});
    }
  }
};
deque<Type> types;
struct Card {
  int id = -1;
  Mat transporter;
};
array<vector<Card>, 2> cards;
int independent[7];
// The stabilizer of a projective basis as a set in its span.
int independent_type(int r) {
  int id = types.size();
  vector<Point> v;
  for (int j = 0; j < r; j++) v.push_back(1 << (2 * j));
  Type& t = types.emplace_back(r, v);
  int scales = 1;
  for (int j = 1; j < r; j++) scales *= 3;
  do {
    for (int k = 0; k < scales; k++) {
      Mat g;
      int m = k;
      g.col[0] = v[0];
      for (int j = 1; j < r; j++) {
        g.col[j] = sc[1 + m % 3][v[j]];
        m /= 3;
      }
      t.group.push_back(g);
      g.frob = true;
      t.group.push_back(g);
    }
  } while (next_permutation(v.begin(), v.end()));
  t.audit();
  return id;
}
bool basis_case(int side, Mask set, int k, Card& out) {
  if (k > 6) return false;
  int r = 0;
  Point pivots[6]{};
  Mat m;
  auto add = [&](Point v) {
    Point x = v;
    while (x) {
      int j = countr_zero(unsigned(x)) / 2;
      if (!pivots[j]) {
        pivots[j] = normal[x];
        m.col[r++] = v;
        return true;
      }
      x ^= sc[digit(x, j)][pivots[j]];
    }
    return false;
  };
  for (Mask S = set; S; S &= S - 1)
    if (!add(X[side][countr_zero(S)])) return false;
  for (int j = 0; j < 6 && r < 6; j++) add(1 << (2 * j));
  require(r == 6);
  out = {independent[k], inverse(m)};
  return true;
}

// In a dependent set some deletion spans the same space. First select
// a single spanning deletion type, then a single point orbit over that type.
Card classify(int side, Mask set, int k) {
  Card out;
  if (basis_case(side, set, k, out)) return out;
  auto& table = cards[side];
  int best = -1, rank = 0;
  for (Mask S = set; S; S &= S - 1) {
    int id = table[set ^ (S & -S)].id;
    require(id >= 0);
    int r = types[id].r;
    if (r > rank || (r == rank && id < best)) {
      best = id;
      rank = r;
    }
  }
  Type& parent = types[best];
  array<Mat, n> maps;
  int num = 0;
  Point root = 4096;
  for (Mask S = set; S; S &= S - 1) {
    auto& c = table[set ^ (S & -S)];
    if (c.id != best) continue;
    Point p = c.transporter.image(X[side][countr_zero(S)]);
    require(p > 0 && p < (1 << (2 * rank)));
    auto slot = parent.point_orbit(p);
    if (slot.representative > root) continue;
    if (slot.representative < root) {
      num = 0;
      root = slot.representative;
    }
    maps[num++] = slot.transport * c.transporter;
  }
  require(num > 0);
  if (auto it = parent.children.find(root); it != parent.children.end())
    return {it->second, maps[0]};
  int id = types.size();
  parent.children.emplace(root, id);
  vector<Point> pts = parent.points;
  pts.push_back(root);
  Type& child = types.emplace_back(rank, move(pts));
  // The deletion choices in this orbit give disjoint cosets of the pointed
  // stabilizer.
  Mat back = inverse(maps[0]);
  for (const Mat& g : parent.group)
    if (g.image(root) == root)
      for (int i = 0; i < num; i++)
        child.group.push_back(restrict_map(g * maps[i] * back, rank));
  child.audit();
  return {id, maps[0]};
}

int largest[2][2]{};
void witness(int a, int b, const Mat& g) {
  auto Y = X[b];
  for (auto& p : Y) p = g.image(p);
  sort(Y.begin(), Y.end());
  int common = 0;
  for (Point p : X[a]) common += binary_search(Y.begin(), Y.end(), p);
  if (common == 21 || common <= largest[a][b]) return;
  largest[a][b] = common;
  cerr << "MAP " << a << ' ' << b << ' ' << common << ' ' << int(g.frob);
  for (Point v : g.col) cerr << ' ' << v;
  cerr << '\n';
}
void record(int side, Mask mask, int k) {
  Card c = classify(side, mask, k);
  Type& t = types[c.id];
  cards[side][mask] = c;
  // Every actual subset must map onto its stored representative.
  array<Point, n> image;
  int j = 0;
  for (Mask S = mask; S; S &= S - 1)
    image[j++] = c.transporter.image(X[side][countr_zero(S)]);
  sort(image.begin(), image.begin() + j);
  require(int(t.points.size()) == j &&
          equal(t.points.begin(), t.points.end(), image.begin()));
  if (t.count[side]++ == 0) t.sample[side] = mask;
  if (k >= 10)
    for (int a = 0; a <= side; a++) {
      if (!t.count[a] || largest[a][side] >= k) continue;
      Mat back = inverse(cards[a][t.sample[a]].transporter);
      for (auto& g : t.group) {
        witness(a, side, back * g * c.transporter);
        if (largest[a][side] >= k) break;
      }
    }
}

int main() {
  init();
  for (int side = 0; side < 2; side++) {
    for (auto& p : X[side]) {
      cin >> p;
      require(cin && p && p < 4096 && normal[p] == p);
    }
    cards[side].resize(width);
  }
  cout << "size,rank,order,count0,count1\n";
  for (int k = 1; k <= n; k++) {
    int begin = types.size();
    if (k <= 6) independent[k] = independent_type(k);
    for (int side = 0; side < 2; side++)
      for (Mask s = 1; s < width; s++)
        if (popcount(s) == k) record(side, s, k);
    cerr << "LEVEL " << k << " TYPES " << types.size() - begin << '\n';
    for (int id = begin; id < int(types.size()); id++) {
      auto& t = types[id];
      cout << k << ',' << t.r << ',' << t.group.size() << ',' << t.count[0]
           << ',' << t.count[1] << '\n';
    }
  }
}
