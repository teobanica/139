#!/usr/bin/env python3
"""Enumerate the binary data of order 16 and their orbits.

V = R/R^2 has basis a,b. Identify R^2 with its dual V* via the pairing,
with dual basis c,d. Use bits 0,1 for the coordinates in either basis.

An input consists of J on V, the trilinear tensor T, and the block C of
pairing exponents on the chosen lifts of a,b. Entries of C are in Z/4,
so the actual values of the pairing are powers of i. The other three
blocks are determined by J and the chosen identification of R^2 with V*.
"""

from collections import Counter
from itertools import product


def check(ok, claim):
    if not ok:
        raise ArithmeticError(claim)


bits = (0, 1)
V = range(4)
basis = (1, 2)
bases = [(x, y) for x in V for y in V if x and y and x != y]
support = [[i for i in bits if x & (1 << i)] for x in V]


def apply(P, x):
    """Apply a linear map with columns P to the vector x."""
    return (P[0] if x & 1 else 0) ^ (P[1] if x & 2 else 0)


def dot(u, x):
    return sum((u >> i) & 1 for i in support[x]) % 2


def block(C, x, y):
    return sum(C[2*i+j] for i in support[x] for j in support[y]) % 4


def tensor(T, x, y, z):
    return sum(T[4*i+2*j+k] for i in support[x] for j in support[y]
               for k in support[z]) % 2


def tensors(J):
    """Require twisted cyclicity, noncommutativity and full product span."""
    for T in product(bits, repeat=8):
        if any(tensor(T, x, y, z) != tensor(T, y, z, apply(J, x))
               for x, y, z in product(basis, repeat=3)):
            continue
        if all(tensor(T, 1, 2, z) == tensor(T, 2, 1, z) for z in basis):
            continue
        # The product xy has dual coordinates T(x,y,a), T(x,y,b).
        # Two distinct nonzero vectors span the binary plane.
        products = {tuple(tensor(T, x, y, z) for z in basis)
                    for x, y in product(basis, repeat=2)}
        if len(products - {(0, 0)}) >= 2:
            yield T


def blocks(J):
    # The rows of C mod 2 are the coordinates of 2a,2b in c,d.
    # Compatibility of the two evaluations of the doubled pairing
    # requires C(x,y) = C(y,Jx) modulo 2.
    for C in product(range(4), repeat=4):
        if all((block(C, x, y) - block(C, y, apply(J, x))) % 2 == 0
               for x, y in product(basis, repeat=2)):
            yield C


def orbit(data):
    """All six quotient bases and sixteen choices of lifts per basis."""
    J, T, C = data
    for P in bases:
        coordinates = {apply(P, x): x for x in V}
        new_J = tuple(coordinates[apply(J, x)] for x in P)
        new_T = tuple(tensor(T, x, y, z) for x, y, z in product(P, repeat=3))
        # Add u and v in R^2 to the two new lifts. B(u,y) and B(x,v)
        # have fourth-root exponents 2 u(y) and 2 v(Jx) respectively.
        for u, v in product(V, repeat=2):
            lifts = ((P[0], u), (P[1], v))
            new_C = tuple((block(C, x, y) + 2*dot(s, y)
                           + 2*dot(t, apply(J, x))) % 4
                          for (x, s), (y, t) in product(lifts, repeat=2))
            yield new_J, new_T, new_C


def normal_form(D, E, q):
    # J(a) = a, J(b) = a+b. Tensor order is aaa, aab, ..., bbb.
    # a^2 = d, ab = c, ba = c+d, b^2 = Dd, 2a = 0, 2b = qd.
    return (1, 3), (0, 1, 1, 0, 1, 1, 0, D), (2*E, 0, 0, q)


def main():
    pairs = [(J, T) for J in bases for T in tensors(J)]
    counts = Counter(J for J, T in pairs)
    check(counts == {(1, 3): 2, (3, 2): 2, (2, 1): 2}, "tensor counts")
    data = {(J, T, C) for J, T in pairs for C in blocks(J)}
    check(len(data) == 192, "number of coordinate data")
    print(f"Admissible (J,T): {len(pairs)} | coordinate data: {len(data)}")

    covered = set()
    for D, E, q in product(bits, repeat=3):
        model = normal_form(D, E, q)
        changes = Counter(orbit(model))
        members = set(changes)
        check(model in members and members <= data, "valid orbit")
        check(len(members) == 24 and set(changes.values()) == {4},
              "orbit size and multiplicities")
        check(not covered.intersection(members), "disjoint orbits")
        covered.update(members)
        print(f"D={D} E={E} q={q} | orbit size {len(members)} | "
              f"stabilizer size {changes[model]}")
    check(covered == data, "exhaustion")
    print("All 192 data covered by eight disjoint orbits.")


if __name__ == "__main__":
    main()
