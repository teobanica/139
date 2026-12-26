#!/usr/bin/env python3
"""Direct tests of the 27 paired classes of order 81.

All computations use integer exponents modulo 9. There is no dependency
on the classification script. Elements are indexed by their coordinates
on a,b,c,d, with 3b = q c. The units are represented by displacements.
"""
from itertools import product


def check(ok, claim):
    if not ok:
        raise ArithmeticError(claim)


def verify(D, q, r):
    X = list(product(range(3), repeat=4))
    n = len(X)
    indices = range(n)
    a, b, c, d = (27, 9, 3, 1)
    basis = (a, b, c, d)

    def ix(i, j, k, l):
        return 27*(i % 3) + 9*(j % 3) + 3*((k+q*(j//3)) % 3) + l % 3

    def add(x, y):
        return ix(*(u+v for u, v in zip(x, y)))

    def mul(x, y):
        i, j = x[:2]
        s, t = y[:2]
        return ix(0, 0, i*s+D*j*t, j*s-i*t)

    def exponent(x, y):
        i, j, k, l = x
        s, t, u, v = y
        return (3*(r*i*s-i*v+j*u+k*t+l*s)+q*j*t) % 9

    def table(fun):
        return [[fun(x, y) for y in X] for x in X]

    plus, times, H = map(table, (add, mul, exponent))
    G = [[plus[plus[x][y]][times[x][y]] for y in indices] for x in indices]
    check(times[a][b] != times[b][a], "noncommutativity")
    check(all(len(set(row)) == n for row in G), "left translations")
    check(all(len(set(col)) == n for col in zip(*G)), "right translations")
    check(G[0] == list(indices) and all(G[x][0] == x for x in indices), "identity")
    check(len(set(map(tuple, H))) == n, "perfection")
    check(G[G[b][b]][b] == q*c, "cube of the second generator")
    K = [x for x in indices if all((H[x][y]+H[y][x]) % 9 == 0 for y in indices)]
    check(len(K) == (3 if r else 9), "translations of graph arrays")
    check(all(H[x][x] == 0 for x in K), "positive sign")

    # Exact reductions modulo 9 for each triple. The exponent of S is -H.
    for x, y in product(indices, repeat=2):
        xy = G[x][y]
        sx = plus[x][y]
        for z in indices:
            yz = G[y][z]
            if G[xy][z] != G[x][yz]:
                raise ArithmeticError("associativity of G")
            if (H[x][y]+H[xy][z]-H[x][yz]-H[y][z]) % 9:
                raise ArithmeticError("cocycle")
            if (H[sx][z]-H[x][z]-H[y][z]) % 9 or (H[z][sx]-H[z][x]-H[z][y]) % 9:
                raise ArithmeticError("character identities")
            if H[times[x][y]][z] != H[x][times[y][z]]:
                raise ArithmeticError("invariance")

    # A perfect pairing forces bijectivity of any additive map preserving
    # its values on generators. Search with all four images unconstrained
    # except for the additive relations and the pairing.
    def generate(w):
        j = len(w)
        if j == 4:
            yield w
            return
        i = basis[j]
        for x in indices:
            if x == 0 or H[x][x] != H[i][i]:
                continue
            if j != 1 and plus[plus[x][x]][x]:
                continue
            if j == 2 and plus[plus[w[1]][w[1]]][w[1]] != (0, x, plus[x][x])[q]:
                continue
            if all(H[x][y] == H[i][basis[k]] and H[y][x] == H[basis[k]][i]
                   for k, y in enumerate(w)):
                yield from generate(w+(x,))

    O = J = 0
    for A, B, C, L in generate(()):
        O += 1
        # The four products on a,b suffice once the images of c,d
        # annihilate the ring. Check both annihilators explicitly.
        if (all(not times[f][x] and not times[x][f] for f in (C, L) for x in basis)
                and times[A][A] == C and times[B][A] == L
                and times[A][B] == plus[L][L]
                and times[B][B] == (0, C, plus[C][C])[D]):
            J += 1
    check(O == (6 if r else 24)*(2 if q else 4), "isometry count")
    check(J == 6, "paired ring automorphism count")
    print(f"D={D} q={q} r={r} | isometries {O}, laws {O//J}, arrays {O*len(K)}")


if __name__ == "__main__":
    for parameters in product(range(3), repeat=3):
        verify(*parameters)
    print("27 paired classes | 14348907 triples checked")

