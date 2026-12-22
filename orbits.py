from math import comb
from itertools import combinations
from geometry import N, FROB, linear, require


def orbits(entry, start):
    X = entry["points"]
    transforms = []
    for g in entry["generators"].values():
        if not isinstance(g, dict):
            continue
        perm = [X.index(N[linear(g["cols"], FROB[x] if g["frob"] else x)]) for x in X]
        transforms.append([[sum(1 << perm[j+r] for j in range(7) if (a >> j) & 1)
                            for a in range(128)] for r in range(0, 21, 7)])
    yield " ".join(map(str, X))
    seen = bytearray(1 << 21)
    for k in range(20, start-1, -1):
        cases = []
        for subset in combinations(range(21), k):
            m = sum(1 << j for j in subset)
            if seen[m]:
                continue
            stack = [m]
            seen[m] = 1
            for x in stack:
                for a, b, c in transforms:
                    y = a[x & 127] | b[(x >> 7) & 127] | c[x >> 14]
                    if not seen[y]:
                        stack.append(y)
                        seen[y] = 1
            cases.append((m, len(stack)))
        require(sum(mass for _, mass in cases) == comb(21, k), "Orbit mass")
        yield f"{k} {len(cases)}"
        for mask, size in cases:
            yield f"{mask} {size}"


