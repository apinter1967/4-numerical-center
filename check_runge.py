"""Independent exact check of the Runge certificates, using only Python 3.9+.

Run 'python check_runge.py' beside certificates.json. To check the ranges
passed to the finite sieve as well, run 'python check_runge.py --bounds'.
Neither mode writes files. This program does not run the finite sieve.
"""

import argparse
import json
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import zip_longest
from math import comb, gcd, isqrt, lcm
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


# Coefficients of polynomials are in ascending order.
def add(P, H):
    return [a + b for a, b in zip_longest(P, H, fillvalue=0)]


def scale(a, P):
    return [a * b for b in P]


def product(P, H):
    result = [Q(0)] * (len(P) + len(H) - 1)
    for i, a in enumerate(P):
        for j, b in enumerate(H):
            result[i+j] += a * b
    return result


@lru_cache(maxsize=None)
def power_sum(j):
    """Solve S(X+1)-S(X)=X^j, S(0)=0 by descending substitutions."""
    P = [Q(0)] * (j+2)
    for i in range(j, -1, -1):
        above = sum(comb(h, i) * P[h] for h in range(i+2, j+2))
        P[i+1] = (Q(int(i == j)) - above) / (i+1)
    return P


def root_series(P, e, d):
    """Return C up to degree d, with C(0)=1 and C^e=H the reversal of P."""
    require(P[-1] == 1 and (len(P)-1) % e == 0, "root degree or leading term")
    H = P[::-1]
    C = [Q(1)]
    # Compare coefficients of z^(j-1) in e H C' = H' C.
    for j in range(1, d+1):
        v = sum(((e+1)*i-e*j) * H[i] * C[j-i]
                for i in range(1, min(j+1, len(H))))
        C.append(v / Q(e*j))
    return C


def clear(values):
    """Multiply by a common positive denominator, without rounding."""
    den = lcm(*(v.denominator for v in values))
    return [v.numerator * (den // v.denominator) for v in values], den


def evaluator(P):
    coefficients, den = clear(P)

    def evaluate(x):
        value = 0
        for c in reversed(coefficients):
            value = value * x + c
        return Q(value, den)
    return evaluate


def positive(values):
    """Check P>0 on [T,infinity) from P(T+i), 0<=i<=d with d>=deg P."""
    row, _ = clear(values)
    require(row[0] > 0, "nonpositive value at the threshold")
    differences = []
    while row:
        differences.append(row[0])
        row = [y-x for x, y in zip(row, row[1:])]

    # Newton interpolation of the cleared polynomial in z=X-T gives
    # sum_j differences[j] * binom(z,j). Convert to monomials by Horner's
    # rule in falling factorials. Multiplying by d! keeps the result integral.
    coefficients = [differences[-1]]
    factor = 1
    for j in range(len(differences)-2, -1, -1):
        factor *= j+1
        coefficients = [factor*differences[j] - j*coefficients[0]] + [
            a - j*b for a, b in zip(coefficients, coefficients[1:])
        ] + [coefficients[-1]]
    require(min(coefficients) >= 0, "negative translated coefficient")


def size(P, x):
    return evaluator([abs(c) for c in P])(x)


def floor_root(a, m):
    """Integer Newton iteration starting above the positive m-th root."""
    z = 1 << ((a.bit_length()+m-1)//m)
    while True:
        next_z = ((m-1)*z + a//z**(m-1)) // m
        if next_z >= z:
            return z
        z = next_z


def check(row):
    k, ell, e, r, s, t, b, flag, fraction, den, nums = row
    require(all(type(j) is int for j in (k, ell, e, r, s, t, b, flag, den, *nums)),
            "noninteger data")
    n, m = k+1, ell+1
    require(k > ell >= 1 and e >= 2 and n % e == m % e == 0, "exponents")
    require(r > s > 0 and gcd(r, s) == 1 and n*s**e == m*r**e, "scaling")
    require(1 <= t <= 63 and b >= 0 and den > 0, "threshold or denominator")
    require(len(nums) == b+1 and nums[-1] > 0, "multiplier")
    W = [Q(c, den) for c in nums]
    A, B, T = n//e, m//e, 2**t

    # Use S_ell(X+1) = S_ell(X) + X^ell.
    offset = Q(1, 8) if ell == 1 else Q(0)
    shifted = add(power_sum(ell), [offset])
    G = scale(m, shifted)
    F = scale(n, add(power_sum(k), add(shifted, [Q(0)]*ell + [Q(1)])))
    V = root_series(G, e, B)[::-1]
    # The polynomial part of s W F^(1/e) needs b+A+1 series terms.
    coeff = product(W[::-1], root_series(F, e, b+A))
    U = scale(s, coeff[:b+A+1][::-1])
    wf, vf, uf, ff = map(evaluator, (W, V, U, F))

    # Integer values on the entire degree grid give integer coefficients
    # in the product binomial basis. Test E-E(0,0) directly.
    E0 = U[0] - r*W[0]*V[0]
    vs = [vf(y) for y in range(B+1)]
    for x in range(A+b+1):
        u, rw = uf(x)-E0, r*wf(x)
        require(all((u-rw*v).denominator == 1 for v in vs), "nonintegral grid")
    delta = Q(1) if E0.denominator == 1 else min(E0 % 1, (-E0) % 1)
    require(delta == Q(fraction), "incorrect distance to zero")

    # All polynomials below have degree at most e(A+b). Interpolate from
    # their values rather than symbolically expanding powers and translating.
    tests = [[], [], [], []]
    sign_test = []
    for x in range(T, T+e*(A+b)+1):
        u, w = uf(x), wf(x)
        p = (s*w)**e * ff(x)
        tests[0].append(w)
        tests[1].append(u-delta/2)
        tests[2].append((u+delta/2)**e-p)
        tests[3].append(p-(u-delta/2)**e)
        if flag == -1:
            sign_test.append(u**e-p)
    for values in tests:
        positive(values)

    power = [Q(1)]
    for _ in range(e):
        power = product(power, V)
    R = add(G, scale(-1, power))
    while R and R[-1] == 0:
        R.pop()
    if R:
        degree = len(R)-1
        h = (e-1)*B - degree
        require(h >= 1 and n*h >= m*b, "tail degree")
        top = m*(T-1)**n
        Z = floor_root(top//n, m)
        require(Z >= 1 and n*Z**m <= top < n*(Z+1)**m, "floor of root")
        L = 2 - size(V, Z)/Z**B
        J0 = size(R, Z)/Z**degree
        require(L > 0 and 2*r*size(W, T)*J0 < delta*L**(e-1)*Z**h, "tail bound")
    else:
        positive([vf(y) for y in range(T, T+B+1)])

    # A nonzero E has already been excluded. Check the obstruction to E=0.
    if E0.denominator != 1:
        require(flag == 1, "fractional case flag")
    elif flag == -1:
        require(not R, "the sign test requires G=V^e")
        positive(sign_test if sign_test[0] > 0 else scale(-1, sign_test))
    else:
        p = flag
        require(p > max(A+b, B, 2) and all(p % q for q in range(2, isqrt(p)+1)),
                "invalid obstruction prime")
        require(k % (p-1) and ell % (p-1), "power sum periodicity")
        # Compute both power sums directly modulo p.
        sums = [0]
        for j in range(p):
            sums.append((sums[-1] + pow(j, ell, p)) % p)
        sk = 0
        for x in range(p):
            lhs = (sk + sums[x+1]) % p
            for y in range(p):
                if lhs == sums[y]:
                    E = uf(x)-r*wf(x)*vf(y)
                    require(E.denominator == 1 and E.numerator % p, "modular test")
            sk = (sk + pow(x, k, p)) % p
    return k, ell, t, flag


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bounds", action="store_true", help="also read and check bounds.txt")
    args = parser.parse_args()
    base = Path(__file__).resolve().parent
    rows = json.loads((base / "certificates.json").read_text())
    require(len(rows) > 0, "empty data file")
    bounds = []
    flags = Counter()
    for i, row in enumerate(rows, 1):
        try:
            k, ell, t, flag = check(row)
        except ArithmeticError as err:
            raise ArithmeticError(f"certificate {i}, pair {row[:2]} failed ({err})") from err
        bounds.append((k, ell, t))
        flags[flag] += 1
    pairs = [(k, ell) for k, ell, t in bounds]
    require(pairs == sorted(set(pairs)), "duplicate or out-of-order pairs")
    if args.bounds:
        lines = (base / "bounds.txt").read_text().splitlines()
        require(bounds == [tuple(map(int, line.split())) for line in lines], "bounds mismatch")
        print("All sieve ranges agree with bounds.txt.")
    print(f"Verified {len(rows)} certificates by exact rational arithmetic.")
    print(f"{flags.pop(1, 0)} used the fractional part of E(0,0).")
    print(f"{flags.pop(-1, 0)} used a strict polynomial sign.")
    for p, count in sorted(flags.items()):
        print(f"{count} used a congruence modulo {p}.")


if __name__ == "__main__":
    main()
