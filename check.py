#!/usr/bin/env python3
"""Finite checks for Cocyclic Hadamard matrices and nilpotent rings.

Run python3 check.py. All tests are exact, using integers and rational
numbers. Complex entries in the tests belong to {0, 1, -1, i, -i, 2}.
"""
from fractions import Fraction
from itertools import permutations, product


def check(ok, claim):
    if not ok:
        raise ArithmeticError(claim)


def bit(x, j):
    return (x >> j) & 1


def dot(x, y):
    return bin(x & y).count("1") % 2


def sign(x):
    return 1 - 2 * (x % 2)


def orthogonal(rows):
    for i, a in enumerate(rows):
        for j in range(i + 1):
            b = rows[j]
            check(sum(x * complex(y).conjugate() for x, y in zip(a, b))
                  == len(a) * int(i == j), "row orthogonality")


def powers(name, n, multiply, expected):
    """Compute each additive span R^(j+1) = span(R^j R) over F_2."""
    elements = range(n)
    current = set(elements)
    sizes = [len(current)]
    while len(current) > 1:
        span = {0}
        for a in current:
            for b in elements:
                c = multiply(a, b)
                if c not in span:
                    span = span.union(x ^ c for x in span)
        check(span < current, "power ideals decrease strictly until zero")
        current = span
        sizes.append(len(current))
    check(sizes == expected, name + " powers")
    print(name, "| sizes of successive ring powers:", *sizes)


def heisenberg(cyclic):
    # The low three bits in H are coefficients at e12, e23, e13.
    # Their images in the trilinear ring are e1, e2, e3*.
    def multiply(x, y):
        return (bit(x, 0) & bit(y, 1)) << 2

    def embed(x):
        return (x & 3) | (bit(x, 2) << 5)

    powers("Strictly upper triangular", 8, multiply, [8, 2, 1])
    check(len({embed(x) for x in range(8)}) == 8, "embedding")
    for x, y in product(range(8), repeat=2):
        a, b = embed(x), embed(y)
        check(embed(x ^ y) == a ^ b, "addition in H")
        check(embed(multiply(x, y)) == cyclic(a, b), "product in H")
        check(embed(x ^ y ^ multiply(x, y)) == a ^ b ^ cyclic(a, b),
              "Heisenberg subgroup")
    # Every invariant pairing on H kills e13 since e23 annihilates H.
    check(multiply(1, 2) == 4 and all(multiply(2, x) == 0 for x in range(8)),
          "obstruction to a perfect pairing on H")
    print("Heisenberg embedding | all 64 products OK")


def table(n, multiply, form):
    """The additive group is a vector space over F_2, addition is XOR."""
    G = range(n)
    circle = [[x ^ y ^ multiply(x, y) for y in G] for x in G]
    S = [[sign(form(x, y)) for y in G] for x in G]
    orthogonal(S)
    zero = list(G)
    check(circle[0] == zero and [row[0] for row in circle] == zero,
          "identity")
    check(all(sorted(row) == zero for row in circle)
          and all(sorted(col) == zero for col in zip(*circle)), "Latin square")
    check(S[0] == [1] * n and [r[0] for r in S] == [1] * n, "normalization")
    for x, y, z in product(G, repeat=3):
        xy, yz = circle[x][y], circle[y][z]
        check(circle[xy][z] == circle[x][yz], "associativity")
        check(S[x][y] * S[xy][z] == S[x][yz] * S[y][z], "cocycle")
    if n == 64:
        check(any(circle[x][y] != circle[y][x] for x, y in product(G, repeat=2)),
              "nonabelian group")
    return S


def square(z):
    z = complex(z)
    return int(z.real)**2 + int(z.imag)**2


def residual(F, S, labels, phases, lam):
    """Direct double transform versus the matrix distance in Theorem 1.3."""
    n = len(S)
    G = range(n)
    B = [[F[x][labels[y]] * phases[y] for y in G] for x in G]
    num = dist = 0
    for x, y in product(G, repeat=2):
        v = sum(F[x][u] * S[y][t] * B[u][t] for u, t in product(G, repeat=2))
        num += square(v - n * lam * B[x][y])
        m = lam * F[labels[x]][labels[y]] * phases[x] * phases[y].conjugate()
        dist += square(S[x][y] - m)
    check(num == n * n * dist, "residual identity")
    return Fraction(num, n**4)


def order_four():
    def multiply(x, y):
        return (x & y & 1) << 1

    powers("Order 4", 4, multiply, [4, 2, 1])
    x = 0
    for target in [1, 2, 3, 0]:
        x = x ^ 1 ^ multiply(x, 1)
        check(x == target, "successive powers of t for the group law")
    S = table(4, multiply,
              lambda x, y: dot(x & 1, y >> 1) ^ dot(y & 1, x >> 1))
    count = 0
    for labels in permutations(range(4)):
        for phases in product([1, -1], repeat=3):
            for lam in [1, -1]:
                if residual(S, S, labels, (1,) + phases, lam) == 0:
                    check(lam == 1, "order four sign")
                    count += 1
    check(count == 24, "number of normalized eigenarrays")
    print("Cyclic order 4 | eigenarrays modulo global phase:", count)
    T = [[2 * int(x == y) for y in range(4)] for x in range(4)]
    orthogonal(T)
    delta = residual(S, T, (0, 1, 1, 2), (1, 1j, -1, -1j), 1)
    print("S = 2I, repeated labels | squared residual =", delta)


def order_sixty_four():
    def cyclic(x, y):
        return sum((bit(x, (i+1) % 3) & bit(y, (i+2) % 3)) << (i+3)
                   for i in range(3))

    def hyperbolic(x, y):
        return dot(x & 7, y >> 3) ^ dot(y & 7, x >> 3)

    words = ("a", "b", "ab", "ba", "aba", "bab")
    triples = [(i, j, words.index(x+y)) for i, x in enumerate(words)
               for j, y in enumerate(words) if x+y in words]
    pairs = [(i, j) for i, x in enumerate(words) for j, y in enumerate(words)
             if x+y in ("abab", "baba")]

    def word_product(x, y):
        out = 0
        for i, j, k in triples:
            out ^= (bit(x, i) & bit(y, j)) << k
        return out

    def word_form(x, y):
        return sum(bit(x, i) & bit(y, j) for i, j in pairs) % 2

    heisenberg(cyclic)
    powers("Trilinear", 64, cyclic, [64, 8, 1])
    powers("Alternating words", 64, word_product, [64, 16, 4, 1])
    for name, mul, form, neg in [("trilinear", cyclic, hyperbolic, 0),
                                 ("words", word_product, word_form, 32)]:
        S = table(64, mul, form)
        negative = sum(S[b][b] == -1 for b in range(64))
        check(negative == neg, "negative signs")
        check(bool(mul(mul(1, 2), 1)) == (name == "words"), "triple product")
        print(f"Order 64 | {name}: group law, cocycle, orthogonality OK,"
              f" negative translations {negative}/64")


def scalar(k):
    """Independent coboundary evaluation for the last proposition."""
    q = 2**k
    n = q*q
    G = range(n)

    def g(y):
        x, z = y % q, y // q
        return sign(dot(x, z)) * (1 if x == 0 else 1j)

    values = [g(y) for y in G]
    S = [[values[y] * values[t] * values[y ^ t].conjugate()
          for t in G] for y in G]
    orthogonal(S)
    total = imag = 0
    for y, t in product(G, repeat=2):
        beta = sign(dot(y % q, t // q) ^ dot(y // q, t % q))
        total += square(S[y][t] - 1j * beta)
        imag += int(S[y][t].real == 0)
    delta, lower = Fraction(total, n*n), Fraction(2*imag, n*n)
    check(delta == Fraction(2*(3*q-2), q*q), "scalar residual")
    check(lower == Fraction(2*(q-1)*(q-2), q*q), "unphased lower bound")
    print(f"q = {q} | order {n}: residual {delta}, lower bound {lower}")


if __name__ == "__main__":
    order_four()
    order_sixty_four()
    for k in (2, 3, 4):
        scalar(k)
