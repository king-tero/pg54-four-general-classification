"""The two nine-point orbits over the Eisenstein integers and over F4."""

from collections import Counter
from itertools import combinations, permutations
from components import MODEL
from distribution import CASES
from exchanges import transform
from geometry import require

ZERO, ONE, W, W2 = (0,0), (1,0), (0,1), (-1,-1)
UNITS = (ONE,W,W2)
PERMS = [(pi, (-1)**sum(pi[i] > pi[j] for i,j in combinations(range(4),2)))
         for pi in permutations(range(4))]


def mul(x, y):
    a,b = x
    c,d = y
    return a*c-b*d, a*d + b*c - b*d


def orbit(point):
    for i in range(3):
        for j in range(3):
            v = tuple(mul(z,UNITS[(j*k)%3]) for k,z in enumerate(point))
            for _ in range(i):
                v = (mul(W,v[2]),v[0],v[1],mul(W,v[5]),v[3],v[4])
            unit = next(u for u in v if u != ZERO)
            yield tuple(mul(z,UNITS[-UNITS.index(unit)]) for z in v)


def norm_minor(points, rows):
    a,b = 0,0
    for pi,sign in PERMS:
        value = ONE
        for i,j in enumerate(pi):
            value = mul(value,points[i][rows[j]])
            if value == ZERO:
                break
        a += sign*value[0]
        b += sign*value[1]
    return a*a-a*b+b*b


def main():
    T = [tuple(ONE if i==j else ZERO for j in range(6)) for i in range(3)]
    p = (ONE,ZERO,ZERO,ONE,ONE,ONE)
    r = (W,W,ONE,ONE,ONE,ONE)
    X = sorted(T + list(orbit(p)) + list(orbit(r)))
    require(len(set(X)) == 21, "Two orbits")
    code = (ZERO,ONE,W,W2)
    pts = [sum(code.index(z) << (2*i) for i,z in enumerate(v)) for v in X]
    require(transform(MODEL,pts) == set(CASES[0]["points"]), "Transport to A")
    hist = Counter()
    for four in combinations(X,4):
        for rows in combinations(range(6),4):
            norm = norm_minor(four,rows)
            if norm in (1,3,9,27,81):
                hist[norm] += 1
                break
        else:
            raise ValueError("No certified minor")
    require(hist == {1:1233,3:2679,9:1572,27:450,81:51}, "Norm counts")
    print("Model A verified. Certified minors", dict(sorted(hist.items())))


if __name__ == "__main__":
    main()
