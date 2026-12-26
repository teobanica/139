"""Odd p^4 examples, exact checks in Python 3.8+.

Run python3 verify_odd.py and compare with expected_odd.txt.
Matrices and three-tensors are flattened in lexicographic index order.
Pairing exponents on the chosen lifts are represented modulo p^2.
"""
from itertools import product


def check(ok):
    if not ok:
        raise ArithmeticError("classification check failed")


def transpose(M):
    a, b, c, d = M
    return a, c, b, d


def matmul(M, N, mod):
    a, b, c, d = M
    e, f, g, h = N
    return tuple(x % mod for x in (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h))


def det(M):
    a, b, c, d = M
    return a*d-b*c


def kernel(rows, p):
    """Enumerate the nullspace over F_p by row reduction."""
    m = len(rows)
    pivots = []
    for j in range(len(rows[0])):
        i = len(pivots)
        k = next((k for k in range(i, m) if rows[k][j] % p), None)
        if k is None:
            continue
        rows[i], rows[k] = rows[k], rows[i]
        t = pow(rows[i][j], -1, p)
        rows[i] = [x*t % p for x in rows[i]]
        for k in range(m):
            if k != i and rows[k][j] % p:
                u = rows[k][j]
                rows[k] = [(x-u*y) % p for x, y in zip(rows[k], rows[i])]
        pivots.append(j)
    free = sorted(set(range(len(rows[0]))) - set(pivots))
    for values in product(range(p), repeat=len(free)):
        v = [0]*len(rows[0])
        for j, x in zip(free, values):
            v[j] = x
        for row, j in zip(rows, pivots):
            v[j] = -sum(row[k]*v[k] for k in free) % p
        yield tuple(v)


def tensors(gl, p):
    """All twists, with no prescribed form for T or the tensor."""
    found = {}
    for T in gl:
        rows = []
        for i, j, k in product(range(2), repeat=3):
            # tau(i,j,k) = tau(j,k,T i).
            row = [0]*8
            row[4*i+2*j+k] = 1
            for z in range(2):
                row[4*j+2*k+z] -= T[2*z+i]
            rows.append(row)
        for t in kernel(rows, p):
            if t[2:4] == t[4:6]:
                continue  # commutative
            if not any(det(t[i:i+2]+t[j:j+2]) % p
                       for i in range(0, 8, 2) for j in range(0, i, 2)):
                continue  # products fail to span the dual
            check(t not in found)  # surjectivity makes T unique
            found[t] = T
    return found


def transform(t, M, p):
    """Evaluate t on the two columns of M in each argument."""
    for step in (1, 2, 4):
        w = [0]*8
        for i in range(8):
            if not i & step:
                a, b = t[i], t[i+step]
                w[i] = (M[0]*a + M[2]*b) % p
                w[i+step] = (M[1]*a + M[3]*b) % p
        t = w
    return tuple(t)


def check_lifts(T, stabilizer, representatives, p):
    """Compute every possible lift matrix K modulo p^2 and its orbits.

    P=K mod p must satisfy P=(PT)^t. A change of lifts adds
    p(D+(DT)^t). A basis change acts by congruence, including carries.
    """
    shifts, extensions = set(), []
    for D in product(range(p), repeat=4):
        E = transpose(matmul(D, T, p))
        if D == E:
            extensions.append(D)
        shifts.add(tuple(p*((x+y) % p) for x, y in zip(D, E)))
    # Reduce the free p-part modulo all changes of lifts.
    coset = {}
    for row in product(range(p), repeat=4):
        R = tuple(p*x for x in row)
        if R not in coset:
            for H in shifts:
                coset[tuple((x+y) % (p*p) for x, y in zip(R, H))] = R

    def reduce_lift(K):
        P = tuple(x % p for x in K)
        R = tuple(x-y for x, y in zip(K, P))
        return P, coset[R]

    remaining = set(product(extensions, set(coset.values())))
    for K in representatives:
        orbit = {reduce_lift(matmul(transpose(M), matmul(K, M, p*p), p*p))
                 for M in stabilizer}
        check(orbit <= remaining)
        remaining -= orbit
    check(not remaining)


def normal_forms(p):
    """Select one of each orbit under the proposed scalar action."""
    for s in range(2, p):
        def choices(ok):
            return range(p) if ok else (0,)
        for u, D, q, r, v in product(choices(s**3 % p == 1),
                                     choices(s == p-1), choices(s == p-1),
                                     choices(s == p-1), choices(s*s % p == p-1)):
            def scale(t):
                return tuple(a*pow(t, j, p) % p for a, j in
                             zip((u,D,q,r,v), (3,-6,-4,2,-4)))
            if (u,D,q,r,v) != min(scale(t) for t in range(1, p)):
                continue
            T = (s, 0, u, pow(s, -2, p))
            tau = (u*pow(1-s, -1, p) % p, 1, pow(s, -1, p), 0,
                   pow(s, -2, p), 0, 0, D)
            yield tau, T, (p*r, 0, 0, q+p*v)


def verify(p):
    reps = {}
    total = 0
    for tau, T, K in normal_forms(p):
        reps.setdefault((tau, T), []).append(K)
        total += 1
    check(total == 2*p*p + 3*p + 10*((p % 3 == 1) + (p % 4 == 1)))
    gl = [M for M in product(range(p), repeat=4) if det(M) % p]
    remaining = tensors(gl, p)
    count = len(remaining)
    for (t, T), lifts in reps.items():
        check(remaining[t] == T)
        orbit, stabilizer = set(), []
        for M in gl:
            u = transform(t, M, p)
            orbit.add(u)
            if u == t:
                stabilizer.append(M)
        check(len(orbit)*len(stabilizer) == len(gl))
        for u in orbit:
            del remaining[u]  # catches overlaps and inadmissible tensors
        check_lifts(T, stabilizer, lifts, p)
    check(not remaining)
    print(f"p={p}: {count} tensors, {len(reps)} tensor orbits, {total} paired classes")


if __name__ == "__main__":
    for p in (3, 5, 7, 13):
        verify(p)
