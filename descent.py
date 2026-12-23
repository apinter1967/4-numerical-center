"""Verify the finite calculations for the (3,1) and (5,3) descents.

Run with Python 3.8 or later. Only the standard library is needed.
All field operations use integers or fractions.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt


def check(ok):
    if not ok:
        raise ArithmeticError("verification failed")


def val(x):
    return (abs(x) & -abs(x)).bit_length() - 1 if x else float('inf')


def ord2(v):
    return min(map(val, v))


def check_lift(trace, relation, V, h, expected):
    """Use omega^2 = c + f omega and T = a + b omega."""
    a, b = trace
    c, f = relation

    def shift(v):
        x, y, z, t = v
        return z, t, a*z + c*b*t - x, b*z + (a + f*b)*t - y

    def H(v):
        w = v
        for _ in range(h):
            w = shift(w)
        return tuple(j-i for i, j in zip(v, w))

    units = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    values = min(ord2(H(u)) for u in units), val(H(V)[1]), ord2(H(H(V)))
    check(values == expected)
    check(values[0] >= 1 and values[2] >= values[1] + 2)


def check_period(V, trace, relation, modulus, expected):
    a, b = trace
    c, f = relation
    W = V
    residues = []
    for _ in expected:
        x, y, z, t = W
        residues.append(y % modulus)
        W = z, t, a*z + c*b*t - x, b*z + (a + f*b)*t - y
    check(residues == expected)
    check(all((i-j) % modulus == 0 for i, j in zip(W, V)))


def descent31():
    # Coordinates on the basis 1, u, eta, u*eta, with u^2=-2 and eta^2=d*u.
    def mul(p, q):
        r = [0]*4
        for i, j in product(range(4), repeat=2):
            s = i//2 + j//2
            t = i % 2 + j % 2 + s//2
            r[2*(s % 2) + t % 2] += p[i]*q[j]*(-2)**(t//2)*d**(s//2)
        return tuple(r)

    def star(g):
        a, b, p, q = g
        return a, b, -p, -q

    def normalize(g):
        def positive(t):
            return max(t, tuple(-x for x in t))
        return positive(g[:2]) + positive(g[2:])

    pairs = [(a, b) for a, b in product(range(-8, 9), repeat=2)
             if a*a + 2*b*b < 72]
    expected = {
        1: {(1, 1, 0, 1), (3, 1, 2, -1), (5, -1, 2, -3)},
        3: {(1, -1, 0, 1), (5, 1, 2, -1)}
    }
    xs = set()
    for d in (1, 3):
        hits = set()
        for (a, b), (p, q) in product(pairs, repeat=2):
            if a*a - 2*b*b + 4*d*p*q == -1:
                t = 2*a*b - d*(p*p-2*q*q)
                check(t != -4)
                if t == 4:
                    hits.add(normalize((a, b, p, q)))
        check(hits == expected[d])
        if d == 1:
            v = (-1, -4, -4, -2)
            generators = [(3, 1, 2, -1), (-1, -1, 0, 1)]
            initial = [(3, 1, 5, -25), (-1, -1, 1, 9)]
        else:
            v = (3, 2, -2, 0)
            generators = [(1, -1, 0, 1)]
            initial = [(1, -1, 19, -1)]
        check(mul(v, star(v)) == (1, 0, 0, 0))
        covered = {normalize(g) for g in generators}
        covered.add(normalize(mul(generators[0], star(v))))
        check(covered == hits)
        T = 2*v[0], 2*v[1]
        for g, V in zip(generators, initial):
            check(mul(g, star(g)) == (-1, 4, 0, 0))
            check(g[:2] + mul(g, v)[:2] == V)
            if d == 3:
                check_period(V, T, (-2, 0), 4, [3, 3])
                check_period(V, T, (-2, 0), 17,
                             [16, 16, 3, 10, 1, 12, 4, 9, 5, 10, 10, 15, 3, 14, 9, 16])
            for r in ([-1, 0] if d == 1 else [-1, 0, 1]):
                G = {-1: mul(g, star(v)), 0: g, 1: mul(g, v)}[r]
                a, b = G[:2]
                check(abs(b) == 1 and (1-a*b) % 2 == 0)
                xs.add((1-a*b)//2)
                vals = (1, 3, 5) if d == 1 else (4, 7-abs(r), 10)
                check_lift(T, (-2, 0), G[:2]+mul(G, v)[:2],
                           2 if d == 1 else 16, vals)
    check(xs == {-2, -1, 0, 1, 3, 8, 10})
    solutions = []
    for x in sorted(t for t in xs if t >= 2):
        N = (2*x+1)**2 + 2*(x*(x-1))**2
        y = (1 + isqrt(N))//2
        check(y >= x + 2 and sum(i**3 for i in range(1, x)) == sum(range(x+1, y)))
        solutions.append((x, y))
    check(solutions == [(3, 6), (8, 41), (10, 65)])
    print("(3,1) verified", solutions)


def sqrtq(n):
    if n < 0:
        return None
    r = F(isqrt(n.numerator), isqrt(n.denominator))
    return r if r*r == n else None


class K(tuple):
    """Represent a+b*u, where u^2=-15."""
    def __new__(cls, a, b=0):
        return tuple.__new__(cls, (F(a), F(b)))

    def __add__(x, y):
        return K(x[0]+y[0], x[1]+y[1])

    def __neg__(x):
        return K(-x[0], -x[1])

    def __sub__(x, y):
        return x + (-y)

    def __mul__(x, y):
        return K(x[0]*y[0] - 15*x[1]*y[1], x[1]*y[0]+x[0]*y[1])

    def root(x):
        n = sqrtq(x[0]**2 + 15*x[1]**2)
        if n is None:
            return None
        a, b = sqrtq((n+x[0])/2), sqrtq((n-x[0])/30)
        if a is None or b is None:
            return None
        w = K(a, b if x[1] >= 0 else -b)
        check(w*w == x)
        return w

    def coords(x):
        a, b = x[0]-x[1], 2*x[1]
        check(a.denominator == b.denominator == 1)
        return int(a), int(b)


def descent53():
    D = K(10, -6)
    table = {
        2: [(K(1, 1), K(-8), K(28, 4)), (K(8), K(-1, -1), K(41, -7))],
        30: [(K(7, -1), K(F(7, 2), F(-1, 2)), K(F(43, 2), F(3, 2))),
             (K(F(7, 2), F(-1, 2)), K(7, -1), K(F(11, 2), F(3, 2))),
             (K(F(11, 2), F(3, 2)), K(F(7, 2), F(-1, 2)), K(-1, 7))]
    }
    for d, r, s, t in [(1, 2, 1, 1), (2, 5, -1, 2), (3, 5, 1, 2), (5, 5, -1, 4),
                       (6, 2, -1, 1), (10, 1, -1, 2), (15, 1, 1, 2), (30, 5, 1, 4)]:
        a = K(F(r, t), F(s, t))
        b = a*a-K(1)
        check((b*K(-3, -1)*K(F(1, 24*d))).root() is not None)
        T = a + a
        T.coords()
        check(s != 0 and r*r+15*s*s <= 19*t*t)
        hits = set()
        for p, q in product(range(-64, 65), range(-16, 17)):
            if (p-q) % 2 or p*p+15*q*q >= 4160:
                continue
            z = K(F(p, 4), F(q, 4))
            w = ((z*z-D)*b).root()
            if w is not None:
                hits.add((z, a*z+w))
                hits.add((z, a*z-w))
        expected = {(z, w) for z, w1, w2 in table.get(d, []) for w in [w1, w2]}
        check(hits == expected.union({(-z, -w) for z, w in expected}))
        if not hits:
            continue
        if d == 2:
            z0, z1 = K(1, 1), K(-8)
            residues = [2, 0, 14, 24, 2, 16, 14, 8]
            modulus, h, vals = 32, 4, (2, 5, 7)
        else:
            z0, z1 = K(-7, 1), K(F(-7, 2), F(1, 2))
            residues = [2, 1, 61, 50, 33, 61, 34, 1, 61, 18, 33, 61]
            modulus, h, vals = 64, 12, (2, 6, 11)
        covered = set()
        z, w = z0, z1
        for _ in range(4):
            z, w = T*z-w, z
        for _ in range(8):
            covered.update([(z, w), (w, z), (-z, -w), (-w, -z)])
            z, w = w, T*w-z
        check(hits <= covered)
        V = z0.coords() + z1.coords()
        check_period(V, T.coords(), (-4, 1), modulus, residues)
        check([i for i, j in enumerate(residues) if j in (2, modulus-2)]
              == list(range(0, len(residues), h)))
        check(modulus-2 not in residues)
        check_lift(T.coords(), (-4, 1), V, h, vals)
        check(z0[1] == 1 and (z0[0]+3)/4 == (1 if d == 2 else -1))
    print("(5,3) verified, the auxiliary quartic has only x = +/-1")


if __name__ == "__main__":
    descent31()
    descent53()
