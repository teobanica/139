#!/usr/bin/env python3
"""Check all eight paired rings of order 16, using exact integer arithmetic."""

from itertools import product


def check(ok, claim):
    if not ok:
        raise ArithmeticError(claim)


def verify(D, E, q):
    # Coordinates are the coefficients of a, b, c, d, in this order.
    R = list(product((0, 1), repeat=4))
    zero = R[0]
    a, b, c, d = (R[i] for i in (8, 4, 2, 1))

    def add(x, y):
        # The only carry is 2b = qd.
        r, s, t, u = x
        i, j, k, l = y
        return r ^ i, s ^ j, t ^ k, u ^ l ^ (q*s*j)

    def mul(x, y):
        # a^2 = d, ab = c, ba = c+d, b^2 = Dd.
        r, s = x[:2]
        i, j = y[:2]
        return 0, 0, (r*j+s*i) % 2, (r*i+s*i+D*s*j) % 2

    def B(x, y):
        # The pairing is exp(2 pi i B(x,y)/4).
        r, s, t, u = x
        i, j, k, l = y
        return (2*(E*r*i + r*k + s*k + s*l + t*i + u*j) + q*s*j) % 4

    def nu(x):
        r, s, t, u = x
        return r ^ s, s, t ^ (E*s), u ^ t ^ (E*s)

    def circle(x, y):
        return add(add(x, y), mul(x, y))

    check(add(b, b) == (d if q else zero), "double of b")
    check(mul(a, b) != mul(b, a), "noncommutativity")
    check(B(a, a) == 2*E and B(b, b) == q, "diagonal")
    check(B(b, c) != B(c, b), "asymmetry")
    check({mul(x, y) for x, y in product(R, repeat=2)} ==
          {zero, c, d, add(c, d)}, "square of the ring")

    for x in R:
        check(x == zero or any(B(x, y) for y in R), "left kernel")
        check(x == zero or any(B(y, x) for y in R), "right kernel")
        check(circle(x, zero) == circle(zero, x) == x, "identity")
        check(any(circle(x, y) == circle(y, x) == zero for y in R), "inverse")
        check(nu(nu(nu(nu(x)))) == x, "fourth power of nu")
    check(any(nu(nu(x)) != x for x in R) == bool(E), "square of nu")
    check(nu(c) != c, "nonidentity nu")
    for x, y in product(R, repeat=2):
        check(B(x, y) == B(y, nu(x)), "pairing automorphism")
        check(nu(add(x, y)) == add(nu(x), nu(y)), "nu additive")
        check(nu(mul(x, y)) == mul(nu(x), nu(y)), "nu multiplicative")
    for x, y, z in product(R, repeat=3):
        check(add(add(x, y), z) == add(x, add(y, z)), "additive law")
        check(mul(add(x, y), z) == add(mul(x, z), mul(y, z)), "right distributivity")
        check(mul(x, add(y, z)) == add(mul(x, y), mul(x, z)), "left distributivity")
        check(mul(mul(x, y), z) == mul(x, mul(y, z)) == zero, "cube of the ring")
        check(B(add(x, y), z) == (B(x, z)+B(y, z)) % 4, "first character")
        check(B(x, add(y, z)) == (B(x, y)+B(x, z)) % 4, "second character")
        check(B(mul(x, y), z) == B(x, mul(y, z)), "invariance")
        xy, yz = circle(x, y), circle(y, z)
        check(circle(xy, z) == circle(x, yz), "group law")
        check((B(x, y)+B(xy, z)-B(x, yz)-B(y, z)) % 4 == 0, "cocycle")

    # Direct tensor transform, with neither orthogonality nor the fibre
    # formula used to compute the sum. All phases are Gaussian units.
    units = (1, 1j, -1, -1j)
    F = {(x, y): units[B(x, y)] for x, y in product(R, repeat=2)}
    S = {key: value.conjugate() for key, value in F.items()}
    for shift in (zero, a, d, add(a, d)):
        array = {(x, y): F[x, add(y, shift)] * F[y, shift]
                 for x, y in product(R, repeat=2)}
        lam = F[shift, shift]
        for x, y in product(R, repeat=2):
            z = sum(F[x, u] * S[y, t] * array[u, t] for u, t in product(R, repeat=2))
            check(z == 16*lam*array[x, y], "Fourier eigenarray")

    roots = sum(circle(x, x) == zero for x in R)
    check(roots == (12 if D == q else 4), "square roots of the identity")
    print(f"D={D} E={E} q={q} | order of nu {2+2*E} | square roots {roots} | OK")


if __name__ == "__main__":
    for parameters in product((0, 1), repeat=3):
        verify(*parameters)
