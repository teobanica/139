#!/usr/bin/env python3
"""All group laws for the two sign matrices of size 16, in Python 3.8+.

Start directly with the cocycle equation on the 256 entries of the group
table, with no ring assumptions. Store each displacement x*y - x - y in
the four bits starting at position 4*(16*x+y) of a single Python integer.
"""
from collections import Counter
from itertools import product


M = ((0, 0, 1, 0), (0, 0, 1, 1), (1, 0, 0, 0), (0, 1, 0, 0))
I = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
X = range(16)
BITS = range(4)


def offset(x, y):
    return 4*(16*x+y)


def pairing(matrix):
    """Exponents in the sign matrix, with low-order bit first."""
    def form(x, y):
        return sum(((x >> i) & 1)*matrix[i][j]*((y >> j) & 1)
                   for i in BITS for j in BITS) % 2

    return [[form(x, y) for y in X] for x in X]


def solutions(b):
    """Eliminate the identity and cocycle equations over the binary field."""
    right = [sum(b[1 << j][z] << j for j in BITS) for z in X]
    left = [sum(b[x][1 << j] << j for j in BITS) for x in X]
    pivots = {}

    def add(row):
        while row:
            top = row.bit_length() - 1
            if top not in pivots:
                pivots[top] = row
                return
            row ^= pivots[top]

    # The displacement vanishes on the zero row and column.
    for x in X:
        for i in BITS:
            add(1 << (offset(0, x)+i))
            add(1 << (offset(x, 0)+i))

    # The cocycle equation is b(D(x,y),z) = b(x,D(y,z)).
    for x, y, z in product(X, repeat=3):
        add((right[z] << offset(x, y)) ^ (left[x] << offset(y, z)))

    # Solve once for each unit vector on the nonpivot coordinates.
    basis = []
    order = sorted(pivots)
    for i in range(1024):
        if i not in pivots:
            v = 1 << i
            for j in order:
                if bin(pivots[j] & v).count("1") % 2:
                    v |= 1 << j
            basis.append(v)
    return basis


def translation(perm):
    """Necessary condition for a row or column of a group table of size 16.

    Each nonidentity translation has no fixed points. Squaring repeatedly
    gives the identity in at most four steps, with no fixed point before
    reaching the identity.
    """
    if len(set(perm)) != 16:
        return False
    for _ in range(4):
        if any(perm[x] == x for x in X):
            break
        perm = [perm[t] for t in perm]
    return perm == list(X)


def laws(basis):
    rows = [[offset(x, y) for y in X] for x in X]
    cols = list(map(list, zip(*rows)))
    stages = [[] for _ in range(len(basis)+1)]
    # Test each nonidentity row and column as soon as the last basis
    # coefficient affecting it has been assigned.
    for offsets in rows[1:] + cols[1:]:
        mask = sum(15 << j for j in offsets)
        last = max((i+1 for i, v in enumerate(basis) if v & mask), default=0)
        stages[last].append(offsets)

    def visit(i, w):
        for offsets in stages[i]:
            if not translation([(w >> j) & 15 for j in offsets]):
                return
        if i < len(basis):
            yield from visit(i+1, w)
            yield from visit(i+1, w ^ basis[i])
        else:
            t = [[(w >> j) & 15 for j in row] for row in rows]
            if all(t[t[x][y]][z] == t[x][t[y][z]] for x, y, z in product(X, repeat=3)):
                yield t

    addition = sum((x ^ y) << offset(x, y) for x, y in product(X, repeat=2))
    yield from visit(0, addition)


def powers(t):
    """Dimensions from R^2 up to and including the first zero power."""
    current = set(X)
    result = []
    while len(current) > 1:
        span = {0}
        for x, y in product(current, X):
            v = t[x][y] ^ x ^ y
            if v not in span:
                span |= {a ^ v for a in span}
        if not span < current:
            raise ArithmeticError("non-nilpotent product")
        result.append(len(span).bit_length()-1)
        current = span
    return tuple(result)


def verify(name, matrix):
    b = pairing(matrix)
    basis = solutions(b)
    print(name, "dimension", len(basis))
    counts = Counter()
    types = Counter()
    if len(basis) != (12 if name == 'M' else 24):
        raise ArithmeticError("unexpected kernel dimension")
    for t in laws(basis):
        # Recheck the original sign equation for every surviving triple.
        if any(b[x][y] ^ b[t[x][y]][z] ^ b[x][t[y][z]] ^ b[y][z]
               for x, y, z in product(X, repeat=3)):
            raise ArithmeticError("cocycle equation")
        center = sum(1 for x in X if all(t[x][y] == t[y][x] for y in X))
        involutions = sum(1 for x in range(1, 16) if t[x][x] == 0)
        counts[center, involutions, powers(t)] += 1
        # The number of involutions distinguishes the two nonabelian
        # groups after the ring classification. Among the abelian types
        # we must also distinguish exponent 4 from exponent 8.
        squares = [t[x][x] for x in X]
        fourth = [squares[squares[x]] for x in X]
        eighth = [squares[fourth[x]] for x in X]
        if any(eighth):
            raise ArithmeticError("unexpected exponent")
        exponent = 8 if any(fourth) else 4 if any(squares) else 2
        types[center, involutions, exponent] += 1
    keys = [(16, 15, 2), (16, 7, 4), (16, 3, 4), (16, 3, 8),
            (4, 11, 4), (4, 3, 4)]
    labels = ["C2^4", "C4 x C2^2", "C4^2", "C8 x C2", "D8 x C2", "Q8 x C2"]
    expected = [1, 9, 6, 0, 4, 4] if name == "M" else [1, 49, 18, 36, 0, 0]
    if set(types) - set(keys) or [types[k] for k in keys] != expected:
        raise ArithmeticError("wrong group frequencies")
    for group, key in zip(labels, keys):
        print(group, types[key])
    print("Total", sum(counts.values()))
    for (c, i, p), n in sorted(counts.items()):
        print("Center", c, "involutions", i, "dimensions from R^2", p, "count", n)


if __name__ == "__main__":
    verify("M", M)
    verify("Walsh", I)
