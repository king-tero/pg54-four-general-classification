"""Exact pair distributions. With --direct also extend every large intersection."""

import argparse
import csv
import gzip
from io import StringIO
import json
from math import comb, prod
import os
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from geometry import require
from orbits import orbits

ROOT = Path(__file__).resolve().parent
CASES = json.loads((ROOT / "classes.json").read_text())
STAB = [18, 252]
ORDER = 2 * prod(4096 - 4**i for i in range(6)) // 3
PAIRS = [(a, b) for a in range(2) for b in range(2)]


def invoke(name, data):
    with TemporaryDirectory() as work:
        exe = Path(work) / name
        run([os.getenv("CXX", "g++"), "-std=c++20", "-O3", "-Wall", "-Wextra",
             str(ROOT / (name + ".cpp")), "-o", str(exe)], check=True)
        for text in data:
            out = run([str(exe)], input=text, check=True, capture_output=True, text=True)
            yield out.stdout


def distributions():
    text = "\n".join(" ".join(map(str, entry['points'])) for entry in CASES) + "\n"
    output, = invoke("intersections", [text])
    require(output == saved_types(), "Recomputed subset types differ from the supplied table")
    return invert(output)


def saved_types():
    with gzip.open(ROOT / "ref/subset_types.csv.gz", "rt", encoding="ascii") as table:
        return table.read()


def invert(output):
    table = csv.reader(StringIO(output))
    require(next(table) == ["size", "rank", "order", "count0", "count1"], "Column names")
    moments = {pair: [ORDER] + [0] * 21 for pair in PAIRS}
    counts = [[0] * 22 for _ in CASES]
    types = [0] * 22
    for row in table:
        k, r, c, *f = map(int, row)
        require(1 <= k <= 21 and min(4, k) <= r <= min(6, k) and c > 0, "Bad rank or order")
        require(len(f) == 2 and min(f) >= 0 and sum(f) > 0, "Empty type")
        types[k] += 1
        for i in (0, 1):
            counts[i][k] += f[i]
        factor = c * prod(4096 - 4**j for j in range(r, 6))
        for a, b in PAIRS:
            moments[a, b][k] += factor * f[a] * f[b]
    require(all(c[k] == comb(21, k) for c in counts for k in range(1,22)), "Subset totals")
    require(sum(types) == 53797 and types[21] == 2, "Type counts")
    hist = {}
    for a, b in PAIRS:
        m = moments[a, b]
        bins = []
        for k in range(22):
            value = sum((-1)**(j-k) * comb(j, k) * m[j] for j in range(k, 22))
            n, rem = divmod(value, STAB[b])
            require(n >= 0 and rem == 0, "Invalid inversion")
            bins.append(n)
        for k in range(22):
            require(sum(comb(j,k) * bins[j] for j in range(k,22)) * STAB[b] == m[k],
                    "Moment reconstruction")
        for k in range(5):
            num = prod(1365 - (4**i - 1)//3 for i in range(k))
            den = prod(range(1, k+1))
            require(m[k] * num == ORDER * den * comb(21,k)**2, "Independent subset moment")
        require(bins[21] == int(a == b), "Top coefficient")
        hist[a, b] = bins
    return hist


def direct(hist):
    cases = ("\n".join(orbits(case, 12)) + "\n" for case in CASES)
    for i, log in enumerate(invoke("extensions", cases)):
        levels = []
        for line in log.splitlines():
            if line.startswith("DELTAS "):
                continue
            status, *fields = line.split()
            k, reps, weight, count, a, b, calls = map(int, fields)
            require(status == "SIZE" and weight == comb(21,k) and reps >= 1, "Direct search mass")
            require((a,b) == (hist[i,0][k],hist[i,1][k]), "Direct enumeration disagrees")
            levels.append(k)
            print(i, line, flush=True)
        require(levels == list(range(20,11,-1)), "Missing direct search level")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", action="store_true", help="Also check intersections 12 to 20")
    args = parser.parse_args()
    hist = distributions()
    print_distribution(hist)
    if args.direct:
        direct(hist)


def print_distribution(hist):
    print("intersection,A-A,A-B,B-A,B-B")
    for k in range(22):
        print(k, *(hist[p][k] for p in PAIRS), sep=",")


if __name__ == "__main__":
    main()
