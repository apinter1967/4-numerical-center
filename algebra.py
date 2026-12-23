"""Exact checks for geometric simplicity and absence of torsion over
the splitting field of T^5 - 2. Python 3, no dependencies."""
from math import gcd
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Run without -O")

# f(u) = 16 F((u+4)/2), in descending order.
f = (1, 0, -240, -2160, -6720, -5040, 14400)

# Polynomials stored as tuples in descending order. Zero is ().
def trim(a):
    i = 0
    while i < len(a) and not a[i]:
        i += 1
    return tuple(a[i:])

def rem(a, b, p):
    while len(a) >= len(b):
        k = a[0] * pow(b[0], -1, p) % p
        a = trim([(x-k*y) % p for x, y in zip(a,b)] + list(a[len(b):]))
    return a

def gcddeg(a, b, p):
    while b:
        a, b = b, rem(a,b,p)
    return len(a)-1

def degrees(p):
    F = tuple(x % p for x in f)
    dF = trim([((6-i)*x) % p for i,x in enumerate(f[:-1])])
    assert gcddeg(F,dF,p) == 0
    # Degree of gcd(f,u^(p^j)-u) is the sum of factor degrees dividing j.
    u = (1,0)
    h, ds = u, []
    for j in range(1,7):
        a = (1,)
        for _ in range(p):
            b = [0]*(len(a)+len(h)-1)
            for i,x in enumerate(a):
                for k,y in enumerate(h):
                    b[i+k] = (b[i+k]+x*y) % p
            a = rem(trim(b), F, p)
        h = a
        delta = [0]*(6-len(h)) + list(h)
        delta[-2] = (delta[-2]-1) % p
        r = gcddeg(F,trim(delta),p) - sum(d for d in ds if j%d == 0)
        assert r >= 0 and r%j == 0
        ds += [j]*(r//j)
    assert sum(ds) == 6
    return ds

def counts(p):
    # F_(p^2) = F_p[w]/(w^2-d), character via norm.
    chi = [-1]*p
    for x in range(p):
        chi[x*x%p] = 1
    chi[0] = 0
    d = chi.index(-1)
    n1,n2 = p+2, p*p+2  # two rational points at infinity
    for x in range(p):
        for y in range(p):
            a = b = 0
            for c in f:
                a,b = (a*x+b*y*d+c)%p, (a*y+b*x)%p
            n2 += chi[(a*a-d*b*b)%p]
            if y == 0:
                n1 += chi[a]
    # Sym^2(D) -> J is the blow-up at the canonical class.
    return n1,n2,(n1*n1+n2)//2-p

for p,ds in [(167,[6]),(11,[1,5]),(19,[1,2,3])]:
    assert degrees(p)==ds
    print(p,ds)
for p in [151,241]:
    degrees(p)
    roots = [x for x in range(p) if pow(x,5,p) == 2]
    assert len(roots)==5
    print(p,'roots of T^5-2:',roots,'N1,N2,#J:',counts(p))
a,b = counts(151)[2],counts(241)[2]
assert gcd(a,b) == 1 and b%151 and a%241

def F(t):return 4*t**6-48*t**5+200*t**3+42*t+496
T=[-Q(1,2),-Q(16,7),Q(2),Q(3,2)]
Z=[Q(170,8),Q(13620,343),Q(30),Q(242,8)]
assert all(F(t)==z*z for t,z in zip(T,Z))
assert all(16*F(Q(a+4,2))==sum(v*a**(6-i) for i,v in enumerate(f)) for a in range(7))
rows=[]
for p,a,b in [(31,0,16),(67,46,59),(67,46,63),(139,45,86)]:
    assert F(a)%p==F(b)%p==0
    degrees(p)
    row=[]
    for t in T:
        u=(a-t)*(b-t)
        v=pow(u.numerator*u.denominator,p//2,p)
        assert v in [1,p-1]
        row.append(int(v!=1))
    rows.append(row)
    print(p,a,b,row)
assert len({tuple(sum(row[j]*((i>>j)&1) for j in range(4))%2 for row in rows) for i in range(16)})==16
print("Algebra checks passed.")
