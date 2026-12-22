"""Connected components when exchanges must stay in the nontransitive orbit."""

from collections import Counter

from exchanges import (ID, STEP, compose, inverse, transform, normalize, generators, group)
from distribution import CASES, ORDER
from geometry import rank, require


MODEL = ((3707, 1475, 48, 2455, 3685, 2339), False)


def levi(g):
    columns, twist = g
    require(all(v < 64 for v in columns[:3]), "Wrong plane")
    return normalize(columns[:3] + tuple(v & ~63 for v in columns[3:]), twist)


def translation(g):
    require(levi(g) == ID, "Wrong kernel element")
    return sum((x & 63) << (6*i) for i,x in enumerate(g[0][3:]))


def kernel_basis(elements):
    pivots = {}
    for g in elements:
        v = translation(g)
        while v and v.bit_length() in pivots:
            v ^= pivots[v.bit_length()]
        if v:
            pivots[v.bit_length()] = v
    return list(pivots.values())


def positions(gens):
    reps = {ID:ID}
    todo = [ID]
    loops = []
    for g in todo:
        for s in gens:
            u = compose(s, g)
            key = levi(u)
            if key not in reps:
                reps[key] = u
                todo.append(u)
            else:
                loops.append(compose(inverse(reps[key]), u))
    return reps, kernel_basis(loops)


def encoded_moves(reps, K, step, values):
    lookup = {}
    states = []
    for g,h in reps.items():
        if g in lookup:
            continue
        for k in K:
            u = compose(h,k)
            require(levi(u) not in lookup, "Repeated right factor")
            lookup[levi(u)] = len(states), inverse(u)
        states.append(h)
    require(len(lookup) == len(reps) == len(K)*len(states), "Cosets")
    moves = []
    for h in states:
        entries = Counter()
        for k in K:
            u = compose(h, compose(k, step))
            j, back = lookup[levi(u)]
            v = translation(compose(u, back))
            entries[j, values[v]] += 1
        require(len(entries) == 9 and set(entries.values()) == {2}, "Multiplicity")
        moves.append(list(entries))
    for i, row in enumerate(moves):
        for j,t in row:
            require(i != j and (i,t) in moves[j], "Not undirected")
    support = [Counter(j for j,t in row) for row in moves]
    sides = [frozenset(c) for c in support]
    require(len(set(sides)) == 2 and all(set(c.values()) == {3} for c in support)
            and sides[0].isdisjoint(next(t for t in sides if t != sides[0])), "Not K3,3")
    return moves


def breadth_first(edges):
    distances = {(0,0):0}
    queue = [(0,0)]
    for i,z in queue:
        for j,v in edges[i]:
            y = (j,z^v)
            if y not in distances:
                distances[y] = distances[i,z] + 1
                queue.append(y)
    counts = Counter(distances.values())
    return [counts[j] for j in range(max(counts)+1)]


def main():
    require(rank(MODEL[0]) == rank(STEP[0]) == 6, "Singular map")
    def local(g):
        return compose(inverse(MODEL), compose(g, MODEL))
    A = transform(inverse(MODEL), CASES[0]["points"])
    gens = [local(g) for g in generators(CASES[0])]
    K = group(gens)
    step = local(STEP)
    require(len(K) == 18 and all(transform(g,A)==A for g in K), "Stabilizer")
    require(len(A & transform(step,A)) == 15, "Wrong exchange")
    require(len({transform(compose(k,step), A) for k in K}) == 9, "Neighbour orbit")

    reps, basis = positions(gens + [step])
    require((len(reps),len(basis)) == (108,14), "Image or kernel")
    vs = [0]
    for v in basis:
        vs += [w^v for w in vs]
    code = {v:i for i,v in enumerate(vs)}
    require(len(code) == 16384, "Wrong kernel size")
    moves = encoded_moves(reps, K, step, code)
    layers = breadth_first(moves)
    size = len(reps) * len(vs)
    require(ORDER % size == 0 and len(K) * sum(layers) == size, "Component size")
    print("Image",len(reps),"kernel",len(vs),"generated group",size)
    print("Components",ORDER//size,"vertices each",sum(layers))
    print("Distances",layers,"diameter",len(layers)-1)
    print("The quotient has three parallel edges over each edge of K3,3.")


if __name__ == "__main__":
    main()
