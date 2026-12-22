"""Compiler-free replay using the retained extensions and subset-type table."""

from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations

import components
import distribution
import exchanges
import model
import verify
import walk
from geometry import BASE, POINTS, S, require


def sections():
    """Enumerate all eligible subsets of PG(4,4) containing the fixed six points."""
    # A bit marks each syndrome on at most two columns. A repeated syndrome
    # is equivalent to a dependence involving at most four columns.
    triples = {x: (x, S[2][x], S[3][x]) for x in POINTS if x < 1024}

    def single(x):
        return sum(1 << a for a in triples[x])

    def pair(x, y):
        return sum(1 << (a ^ b) for a in triples[x] for b in triples[y])

    base = 1 + sum(map(single, BASE)) + sum(pair(x, y) for x, y in combinations(BASE, 2))
    require(base.bit_count() == 154, "Frame dependence")
    extra = {}
    for x in triples.keys() - set(BASE):
        delta = single(x)
        for y in BASE:
            delta |= pair(x, y)
        if delta.bit_count() == 57 and not base & delta:
            extra[x] = delta
    points = sorted(extra)
    require(len(points) == 150, "One-point extensions")
    pairs = {(x, y): pair(x, y) for x, y in combinations(points, 2)}
    census = [0] * 7
    result = {h: set() for h in range(9, 13)}

    def visit(chosen, used, start):
        k = len(chosen)
        census[k] += 1
        if k >= 3:
            result[k + 6].add(chosen)
        if k == 6:
            return
        for i in range(start, len(points)):
            y = points[i]
            delta = extra[y]
            if used & delta:
                continue
            for x in chosen:
                delta |= pairs[x, y]
            if not used & delta and delta.bit_count() == 57 + 9 * k:
                visit(chosen + (y,), used | delta, i + 1)

    visit((), base, 0)
    require(census == [1, 150, 5220, 39720, 42660, 2160, 0], "Anchored census")
    return result


def check(log, function, *args):
    output = StringIO()
    with redirect_stdout(output):
        function(*args)
    require(output.getvalue() == (verify.ROOT / log).read_text(encoding="utf-8"),
            f"Results differ from {log}")
    print(log, "OK", flush=True)


def main():
    check("verify.log", verify.main, sections())
    check("model.log", model.main)
    hist = distribution.invert(distribution.saved_types())
    check("distribution.csv", distribution.print_distribution, hist)
    check("exchanges.log", exchanges.main)
    check("components.log", components.main)
    check("walk.log", walk.main)
    print("Replay passed using the supplied extension rows and subset types.")
    print("Recompute those inputs with search.py and distribution.py.")


if __name__ == "__main__":
    main()
