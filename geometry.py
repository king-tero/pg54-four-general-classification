"""Finite geometry of the two configurations. The low two bits are coordinate 0."""

from collections import Counter
from itertools import combinations, permutations, product
from functools import lru_cache

M = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
INV = (0, 1, 3, 2)
S = [[sum(M[a][(v >> j) & 3] << j for j in range(0, 12, 2))
      for v in range(4096)] for a in range(4)]


def leading(v):
    return ((v & -v).bit_length() - 1) // 2


def norm(v):
    return S[INV[(v >> (2 * leading(v))) & 3]][v] if v else 0


N = list(map(norm, range(4096)))
POINTS = [v for v in range(1, 4096) if N[v] == v]
FROB = [sum(INV[(v >> j) & 3] << j for j in range(0, 12, 2)) for v in range(4096)]
FRAME = (1, 4, 16, 64, 85)
BASE = FRAME + (256,)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def linear(cols, x):
    y = 0
    for v in cols:
        y ^= S[x & 3][v]
        x >>= 2
    return y


def rank(points):
    basis = {}
    for x in points:
        while x:
            j = 2 * leading(x)
            if j not in basis:
                basis[j] = N[x]
                break
            x ^= S[(x >> j) & 3][basis[j]]
    return len(basis)


def dot(h, x):
    d = 0
    while h and x:
        d ^= M[h & 3][x & 3]
        h >>= 2
        x >>= 2
    return d


def hyperplanes(X):
    return [tuple(x for x in X if dot(h, x) == 0) for h in POINTS]


def check_independence(X):
    require(len(set(X)) == len(X) and all(0 < x < 4096 and x == N[x] for x in X),
            "Repeated or noncanonical point")
    used = {0}
    for i, x in enumerate(X):
        for ax in (x, S[2][x], S[3][x]):
            used.add(ax)
            for y in X[:i]:
                used.update((ax ^ y, ax ^ S[2][y], ax ^ S[3][y]))
    require(len(used) == 1 + 3 * len(X) + 9 * len(X) * (len(X) - 1) // 2,
            "Dependent subset of size at most four")


def circuits(H):
    return [C for C in combinations(H, 5) if rank(C) == 4]


def plane_counts(X):
    counts = Counter()
    for a, b, c in combinations(X, 3):
        for s, t in product(range(4), repeat=2):
            counts[N[a ^ S[s][b] ^ S[t][c]]] += 1
        for t in range(4):
            counts[N[b ^ S[t][c]]] += 1
        counts[c] += 1
    return Counter(counts[p] for p in POINTS if p not in X)


def coordinates(cols):
    """Inverse of a full-rank basis map on its span."""
    L = {0: 0}
    for i, v in enumerate(cols):
        L.update({x ^ S[a][v]: y | (a << (2*i))
                  for x, y in L.items() for a in (1, 2, 3)})
    require(len(L) == 4 ** len(cols), "Singular basis")
    return L


@lru_cache(maxsize=1)
def anchor_actions():
    # Fix e4 and permute the projective frame in the solid x4=0.
    # The omitted fifth image is the sum of the four ordered images.
    actions = []
    for F in permutations(FRAME):
        images = [linear(F[:4], i) for i in range(256)]
        for a in (1, 2, 3):
            for conj in (False, True):
                actions.append([N[S[a][images[FROB[i] if conj else i]] ^ 256]
                                for i in range(256)])
    return actions


def normalizations(H):
    """All anchored sections in the orbit of H in PG(4,4)."""
    result = set()
    for C in circuits(H):
        outside = set(H).difference(C)
        for v in outside:
            L = coordinates(C[:4] + (v,))
            d = L[C[4]]
            correction = [INV[(d >> j) & 3] << j for j in range(0, 8, 2)]
            require(all(correction) and d < 256, "Invalid five-circuit")
            rest = []
            for p in outside - {v}:
                y = L[p]
                require(y >> 8, "More than five points in a solid")
                rest.append(S[INV[y >> 8]][linear(correction, y)])
            result.update(tuple(sorted(action[x] for x in rest)) for action in anchor_actions())
    return result
