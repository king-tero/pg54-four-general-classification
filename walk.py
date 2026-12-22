"""Optional direct distance check on actual 21-sets without a quotient calculation."""

from collections import Counter, deque

from distribution import CASES
from exchanges import ID, STEP, compose, generators, group, transform
from geometry import require


def main():
    A = frozenset(CASES[0]["points"])
    choices = {compose(k, STEP) for k in group(generators(CASES[0]))}
    moves = {transform(s,A):s for s in choices}
    require(len(moves) == 9 and all(len(x & A) == 15 for x in moves), "Initial moves")
    seen = {tuple(sorted(A)): 0}
    queue = deque([(ID,0)])
    layers = Counter({0:1})
    while queue:
        h,d = queue.popleft()
        for points, step in moves.items():
            Y = tuple(sorted(transform(h, points)))
            if Y in seen:
                require(abs(d - seen[Y]) == 1, "Parity or distance")
            else:
                seen[Y] = d+1
                queue.append((compose(h,step),d+1))
                layers[d+1] += 1
    values = [layers[k] for k in range(max(layers)+1)]
    require(values == [1,9,63,408,1944,7119,16467,26307,26577,15264,4097,45,3],
            "Distance counts disagree")
    print("Direct walk",len(seen),"point sets",values)


if __name__ == "__main__":
    main()
