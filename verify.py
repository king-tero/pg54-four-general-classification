"""Verify the normalization, group bounds and marked count in the article."""

from fractions import Fraction
from json import loads
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from itertools import product

from geometry import (BASE, FROB, M, N, POINTS, S, check_independence, circuits,
                      hyperplanes, linear, normalizations, plane_counts, rank, require)
from search import FORMS, ROOT, compile_program, read_rows


def anchored_sections():
    with TemporaryDirectory() as temp:
        binary = compile_program("classify_independent", temp)
        path = Path(temp) / "sections.txt"
        done = run([str(binary), str(path)], check=True, text=True, capture_output=True)
        counts = {int(i)+6: int(n) for i, n in
                  (line.split() for line in done.stdout.splitlines())}
        require(counts == {6: 1, 7: 150, 8: 5220, 9: 39720, 10: 42660, 11: 2160, 12: 0},
                "Section census changed")
        sections = {h: set() for h in range(9, 13)}
        for s in path.read_text().splitlines():
            a, *points = map(int, s.split())
            require(len(points) == a, "Malformed section record")
            sections[6+a].add(tuple(points))
        for h, sets in sections.items():
            require(len(sets) == counts[h], "Incomplete section list")
        return sections


def total_extensions(pending):
    mass = 0
    print("Section  Circuits  Anchored  Extensions   Contribution")
    for entry in FORMS:
        H = tuple(entry["points"])
        h = len(H)
        require(H[:6] == BASE and all(0 < p < 1024 for p in H), "Wrong frame")
        check_independence(H)
        cover = normalizations(H)
        require(cover and cover <= pending[h], "Missing section or duplicate orbit")
        pending[h] -= cover
        rows = read_rows(entry)
        for row in rows:
            X = H + tuple(N[p | 1024] for p in row)
            check_independence(X)
        n = len(cover) * len(rows)
        mass += n
        print(f"{entry['name']:8s} {len(circuits(H)):7d} {len(cover):9d} {len(rows):11d} {n:14d}")
    require(not any(pending.values()), "Uncovered section")
    return mass


def group_bound(X, blocks, i):
    # e0,...,e5 are fixed up to scale. The point 85 equalizes the
    # first four scales. Point 329 forces the field map and fifth scale.
    require(set(BASE + (329, 1024)) <= set(X) and any(p > 1024 for p in X),
            "Faithful action needs the specified frame")
    if i == 0:
        require(sum(1 in B for B in blocks) == 31, "First point degree")
        bound = sum(sum(x in B for B in blocks) == 31 for x in X)
        colour = {x: int(x == 1) for x in X}
    else:
        require(sum(1 in B and 4 in B for B in blocks) == 11, "Pair degree")
        bound = sum(sum(x in B and y in B for B in blocks) == 11
                    for x in X for y in X if x != y)
        colour = {x: (1 if x == 1 else 2 if x == 4 else 0) for x in X}
    sizes = []
    for _ in range(2):
        profiles = [tuple(sorted(colour[y] for y in B)) for B in blocks]
        signatures = [(colour[x], tuple(sorted(p for p, B in zip(profiles, blocks)
                                               if x in B))) for x in X]
        colour = {x: signatures.index(sig) for x, sig in zip(X, signatures)}
        sizes.append(len(set(colour.values())))
    require(sizes == ([9, 21] if i == 0 else [12, 21]), "Marks fail to distinguish points")
    print(f"Class {i}: marked refinement {sizes}, stabilizer at most {bound}.")
    return bound


IDENTITY = tuple(range(21))


def times(g, h):
    return tuple(g[j] for j in h)


def power(g, r):
    u = IDENTITY
    for _ in range(r):
        u = times(u, g)
    return u


def generate(gens):
    seen = {IDENTITY}
    queue = [IDENTITY]
    while queue:
        word = queue.pop()
        for g in gens:
            u = times(word, g)
            if u not in seen:
                seen.add(u)
                queue.append(u)
    return seen


def group_witness(X, generators, i, bound):
    def permutation(spec, twisted=False):
        A = spec["cols"]
        require(spec["frob"] is twisted and len(A) == rank(A) == 6, "Generator data")
        return tuple(X.index(N[linear(A, FROB[x] if twisted else x)]) for x in X)

    if i == 0:
        a = permutation(generators["central_C3_generator"])
        c = permutation(generators["S3_order3_generator"])
        d = permutation(generators["S3_order2_generator"], True)
        left = [a]
        require(power(a, 3) == IDENTITY, "C3 relation")
    else:
        a = permutation(generators["normal_C7_generator"])
        b = permutation(generators["complement_C6_generator"])
        c = permutation(generators["commuting_S3_order3_generator"])
        d = permutation(generators["commuting_S3_order2_generator"], True)
        left = [a, b]
        require(power(a, 7) == power(b, 6) == IDENTITY and
                times(b, a) == times(power(a, 3), b), "Affine group relation")
    require(power(c, 3) == power(d, 2) == IDENTITY and
            times(d, c) == times(power(c, 2), d), "S3 relation")
    require(all(times(u, v) == times(v, u) for u, v in product(left, [c, d])),
            "Factors do not commute")
    group = generate(left + [c, d])
    require(len(group) == bound and len(generate(left + [c])) * 2 == bound,
            "Generator orders do not match upper bound")
    orbits = {tuple(sorted({g[j] for g in group})) for j in range(21)}
    print("  Point orbits", sorted(map(len, orbits)))


def pavese(X):
    """Field reduction in GF(4)[z]/(z^3 + z + 1)."""
    def mul(x, y):
        coeff = [0] * 5
        for i, j in product(range(3), repeat=2):
            coeff[i+j] ^= M[(x >> (2*i)) & 3][(y >> (2*j)) & 3]
        for i in (4, 3):
            coeff[i-3] ^= coeff[i]
            coeff[i-2] ^= coeff[i]
        return sum(c << (2*i) for i, c in enumerate(coeff[:3]))

    model = set()
    for x in range(1, 64):
        y = next(a for a in range(1, 64) if mul(a, mul(x, x)) == 1)
        model.add(N[x | (y << 6)])
    cols = (65, 3247, 2509, 783, 3324, 891)
    require(rank(cols) == 6 and {N[linear(cols, x)] for x in X} == model,
            "Pavese identification failed")

    # The constacyclic generator recorded for the [21,15,5] code.
    alpha = 6  # z + omega
    powers = [1]
    for _ in range(63):
        powers.append(mul(alpha, powers[-1]))
    require(powers[63] == 1 and powers[21] == 2 and powers[9] == 21, "Order of alpha")
    roots = {i for i in range(63)
             if not (powers[6*i % 63] ^ mul(3, powers[5*i % 63]) ^
                     powers[4*i % 63] ^ mul(3, powers[2*i % 63]) ^ powers[i] ^ 3)}
    require(roots == {1, 4, 16, 61, 55, 31}, "Generator roots")
    require({N[powers[i] | (powers[-2*i % 63] << 6)] for i in range(21)} == model,
            "Constacyclic coordinates differ from the projective model")


def main(pending=None):
    require(len(POINTS) == 1365, "Point count")
    total = total_extensions(anchored_sections() if pending is None else pending)
    print(f"Anchored configurations meeting H0 in nine points: {total}")
    entries = loads((ROOT / "classes.json").read_text())
    require(len(entries) == 2, "Wrong number of representatives")
    mass = 0
    for i, entry in enumerate(entries):
        X = entry["points"]
        require(len(X) == 21, "Wrong size")
        check_independence(X)
        gram = [0] * 6
        for x in X:
            for j in range(6):
                gram[j] ^= S[(FROB[x] >> (2*j)) & 3][x]
        require(rank(gram) == (3, 6)[i], "Hermitian Gram rank")
        sections = hyperplanes(X)
        require(max(map(len, sections)) == 9, "Largest sections")
        blocks = [H for H in sections if len(H) == 9]
        require(len(blocks) == (72, 63)[i], "Distinguishing invariant failed")
        bound = group_bound(X, blocks, i)
        group_witness(X, entry["generators"], i, bound)
        b = sum(len(circuits(H)) for H in blocks)
        contribution = Fraction(120 * 4 * 12 * 3 * 3 * 2 * b, bound)
        mass += contribution
        print(f"  {len(blocks)} sections with {b} marked circuits contribute {contribution}.")
        least = min(plane_counts(X))
        require(least == (5, 8)[i], "Incomplete configuration")
        print(f"  Every exterior point lies on at least {least} triple planes.")
        if i == 1:
            pavese(X)
    require(total == mass == 6894720, "Marked count fails")
    print("All anchored configurations meeting H0 in nine points accounted for. Two PΓL orbits, two PGL orbits.")
    print("This short verification uses the retained rows. Run search.py to exhaust the cases.")


if __name__ == "__main__":
    main()
