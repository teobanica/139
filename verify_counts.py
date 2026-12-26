#!/usr/bin/env python3
"""Isometries, labelled laws and graph eigenarrays for the eight rings of order 16.

The coordinates are the coefficients of a, b, c and d. We store a pairing
by its exponent in Z/4Z and enumerate the images of the four generators.
All checks are exact. Only the standard library is needed.
"""
from functools import reduce
from itertools import product


def check(ok, claim):
    if not ok:
        raise ArithmeticError(claim)


def census(D, E, q):
    R = list(product((0, 1), repeat=4))
    zero = R[0]
    a, b, c, d = (R[i] for i in (8, 4, 2, 1))
    basis = (a, b, c, d)

    def add(x, y):
        r, s, t, u = x
        i, j, k, l = y
        return r ^ i, s ^ j, t ^ k, u ^ l ^ (q*s*j)

    def mul(x, y):
        r, s = x[:2]
        i, j = y[:2]
        return 0, 0, (r*j+s*i) % 2, (r*i+s*i+D*s*j) % 2

    def B(x, y):
        r, s, t, u = x
        i, j, k, l = y
        return (2*(E*r*i + r*k + s*k + s*l + t*i + u*j) + q*s*j) % 4

    def images(w):
        # The additive relations are 2b=qd and 2a=2c=2d=0.
        # Pairing preservation on the generators forces injectivity.
        i = len(w)
        if i == 4:
            yield w
            return
        for x in R:
            if x == zero or B(x, x) != B(basis[i], basis[i]):
                continue
            if i != 1 and add(x, x) != zero:
                continue
            if i == 3 and add(w[1], w[1]) != (x if q else zero):
                continue
            if all(B(y, x) == B(basis[j], basis[i])
                   and B(x, y) == B(basis[i], basis[j])
                   for j, y in enumerate(w)):
                yield from images(w + (x,))

    iso = aut = 0
    laws = set()
    for w in images(()):
        f = {x: reduce(add, (y for bit, y in zip(x, w) if bit), zero)
             for x in R}
        check(len(set(f.values())) == 16, "bijective")
        check(all(f[add(x, y)] == add(f[x], f[y]) and B(f[x], f[y]) == B(x, y)
                  for x, y in product(R, repeat=2)), "isometry")
        iso += 1
        aut += all(f[mul(x, y)] == mul(f[x], f[y]) for x, y in product(R, repeat=2))
        inv = {y: x for x, y in f.items()}
        laws.add(tuple(f[mul(inv[x], inv[y])] for x, y in product(R, repeat=2)))

    K = [v for v in R if all((B(v, x) + B(x, v)) % 4 == 0 for x in R)]
    check(set(K) == {zero, a, d, add(a, d)}, "translation subgroup")
    neg = sum(B(v, v) == 2 for v in K)
    check(neg == 2*E, "negative signs")
    check(iso == (4 if E else 8 if q else 16), "number of isometries")
    check(aut == 4 and len(laws)*aut == iso, "orbit size")
    print(f"D={D} E={E} q={q} | isometries {iso}, paired automorphisms {aut}, "
          f"laws {len(laws)}, arrays +{iso*(len(K)-neg)} -{iso*neg}")


if __name__ == "__main__":
    for parameters in product((0, 1), repeat=3):
        census(*parameters)
