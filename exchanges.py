"""Connectivity of the six-point exchange graph by a short stabilizer chain."""

from collections import Counter
from itertools import combinations, product
from math import prod
from geometry import FROB, INV, N, S, coordinates, leading, linear, rank, require, check_independence
import json
from pathlib import Path

E = (1, 4, 16, 64, 256, 1024)
ID = (E, False)
STEP = ((555, 64, 2625, 4, 2367, 2069), False)
TO_B = ((2264, 696, 2, 3707, 1024, 278), True)


def normalize(columns, twist):
    c = columns[0]
    factor = INV[(c >> (2 * leading(c))) & 3]
    return tuple(S[factor][v] for v in columns), twist


def apply(g, p):
    return linear(g[0], FROB[p] if g[1] else p)


def transform(g, X):
    return frozenset(N[apply(g, p)] for p in X)


def compose(g, h):
    return normalize([apply(g, v) for v in h[0]], g[1] ^ h[1])


def inverse(g):
    L = coordinates(g[0])
    return normalize([FROB[L[v]] if g[1] else L[v] for v in E], g[1])


def generators(entry):
    return [normalize(g["cols"], g["frob"]) for g in entry["generators"].values()
            if isinstance(g, dict)]


def group(gs):
    seen = {ID}
    order = [ID]
    for g in order:
        for h in gs:
            y = compose(g, h)
            if y not in seen:
                order.append(y)
                seen.add(y)
    return order


def chain(gens):
    base = E + (sum(E), 9)
    sizes = []
    for depth, p in enumerate(base):
        require(all(N[apply(g, b)] == b for g in gens for b in base[:depth]), "Wrong stabilizer")
        steps = [(g, inverse(g)) for g in gens]
        paths = {p: (ID, ID)}
        orbit = [p]
        for x in orbit:
            f, h = paths[x]
            for g, inv in steps:
                y = N[apply(g, x)]
                if y not in paths:
                    paths[y] = (compose(g, f), compose(h, inv))
                    orbit.append(y)
        sizes.append(len(orbit))
        # A few Schreier elements suffice. Each fixes p and the earlier points.
        subset = {}
        for j in range(len(orbit)):
            x = orbit[(j*1097) % len(orbit)]
            f, _ = paths[x]
            for g, _ in steps:
                y = N[apply(g, x)]
                t = compose(paths[y][1], compose(g, f))
                if t != ID:
                    subset[t] = True
            if j >= 13 and len(subset) >= 24:
                break
        gens = list(subset)[::max(1, len(subset)//24)]
    return sizes


def main():
    a, b = json.loads((Path(__file__).resolve().parent / "classes.json").read_text())
    A = frozenset(a["points"])
    B = transform(TO_B, b["points"])
    require(len(A & B) == 15, "Exchange map")
    ga = generators(a)
    gb = [compose(compose(TO_B, g), inverse(TO_B)) for g in generators(b)]
    require(all(transform(g, A) == A for g in ga), "A generators")
    require(all(transform(g, B) == B for g in gb), "B generators")
    homes = {transform(g, B): g for g in group(ga)}
    guests = {transform(g, A): g for g in group(gb)}
    require(len(homes) == 3 and len(guests) == 42, "Mixed valencies")
    require(rank(STEP[0]) == rank(TO_B[0]) == 6, "Exchange maps must be invertible")
    first = {transform(g, transform(STEP, A)) for g in group(ga)}
    require(len(first) == 9 and all(len(x & A) == 15 for x in first), "A neighbours")
    for star in (first | set(homes), set(guests)):
        require(max(len(x & y) for x,y in combinations(star,2)) == 12, "Local triangle")
    print("The full exchange graph is triangle-free.")
    print("A has 3 neighbours of type B. B has 42 of type A.")
    same = Counter(transform(g, Y) for g in homes.values() for Y in guests if Y != A)
    around = Counter(transform(g, Y) for g in guests.values() for Y in homes if Y != B)
    require(Counter(same.values()) == {1: 117, 3: 2}, "Common B neighbours")
    require(Counter(around.values()) == {3: 28}, "Common A neighbours")
    rows = [A] + [Y for Y, m in same.items() if m == 3]
    cols = list(homes)
    require(all(len(r & c) == 15 for r in rows for c in cols), "Wrong mixed intersection")
    require(all(len(x & y) == 12 for side in (rows, cols) for x, y in combinations(side,2)),
            "Wrong internal intersection")
    for X in rows + cols:
        check_independence(sorted(X))
    U = frozenset.union(*cols)
    T = frozenset.intersection(*cols)
    require(len(U) == 30 and len(T) == 3 and U == frozenset.union(*rows)
            and T == frozenset.intersection(*rows), "Common union and core")
    cells = [(U - r) & (U - c) for r in rows for c in cols]
    require(all(len(cell) == 3 for cell in cells) and frozenset.union(*cells) == U-T,
            "Grid of triples")
    print("The quotient is 3-uniform, linear and 14-regular. Core", sorted(T))
    print("Grid cell sizes", [len(v) for v in cells])
    local(U, T, rows + cols)
    blocks = {transform(g, U) for g in group(gb)}
    require(len(blocks) == 14 and all(x & y == B for x,y in combinations(blocks,2)),
            "Two distinct grids meet outside the central B")
    cores = Counter(transform(g, T) for g in group(gb))
    require(len(cores) == 7 and set(cores.values()) == {36} and frozenset.union(*cores) == B,
            "Seven cores")
    require(all(rank(x | y) == 6 for x,y in combinations(cores,2)), "Core planes")
    print("14 grids at B. Their 7 distinct cores partition B and span pairwise disjoint planes.")
    # The transformations used at each level form a subgroup of the pointwise stabilizer.
    lengths = chain(ga + gb)
    require(prod(lengths) == 2 * prod(4096-4**j for j in range(6)) // 3, "Generation")
    print("Mixed graph connected. Stabilizer chain", lengths)


def local(U, T, predicted):
    # A 21-set must omit exactly one point on each of the nine trisecants.
    outside = sorted(U - T)
    lines = [s for s in combinations(outside, 3) if rank(s) == 2]
    require(len(lines) == 9 and len(set().union(*lines)) == 27, "Trisecants")
    require(sum(rank(s) == 2 for s in combinations(U, 3)) == 9, "Another trisecant")
    constraints = [frozenset(s) for s in combinations(outside, 3)
                   if rank(s) == 3 and any(rank(s+(x,)) == 3 for x in T)]
    require(len(constraints) == 18, "Triple constraints")
    # Each constraint and each line must be hit exactly once. Their total incidence is 3-regular.
    require(Counter(x for s in lines + constraints for x in s)
            == {x:3 for x in outside}, "Constraint degrees")
    pivots = {}
    for s in lines + constraints:
        v = sum(1 << outside.index(x) for x in s)
        while v and v.bit_length() in pivots:
            v ^= pivots[v.bit_length()]
        if v:
            pivots[v.bit_length()] = v
    require(len(pivots) == 23, "Binary rank")
    survivors = {U - set(d) for d in product(*lines)
                 if all(not c.isdisjoint(d) for c in constraints)}
    require(survivors == set(predicted), "Extra 21-set")
    print("Nine disjoint trisecants and 18 core constraints. Binary rank 23. Six solutions.")


if __name__ == "__main__":
    main()
