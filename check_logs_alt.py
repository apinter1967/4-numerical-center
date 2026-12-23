"""Independent check of all 16 entries in log_matrix.txt.

Run python check_logs_alt.py [path/to/log_matrix.txt] with python-flint 0.9.0
on a system supporting fork. No precomputed quadrature nodes or periods.
The optional WORKERS environment variable controls the number of processes.

For a straight segment t=a+d*s, 0<=s<=1, F(s)=h^6 f(a+d*s)
has Gaussian integer coefficients after clearing a denominator h.
Subdivide until sum_{j>=1} |F_j| 2^j < 15 |F_0|/16. Then
Y(s)=sqrt(F_0/F(s)), with Y(0)=1, is analytic and bounded by 4
on |s|<=2. The principal branch at the right endpoint is correct.
From 2F Y'+F' Y=0 one gets

  2n F_0 c_n = -sum_{j=1..6} (2n-j) F_j c_{n-j}

for the coefficients c_n of Y. By Cauchy's estimate the absolute
error from truncating before c_N on [0,1] is <= 8*2^(-N).
This error also bounds both integrals of Y and sY from 0 to S<=1.

For each of three branch points r, integrate once around a triangle
based at 0 enclosing only r. Since the lift returns on the other sheet,
this integral is twice that from 0 to r. The direct straight arc is
inside the triangle, so the path convention agrees with logarithms.py.
"""
from fractions import Fraction as Q
from math import comb, lcm
import multiprocessing as mp
import os
from pathlib import Path
import sys
from flint import arb, acb, acb_poly, ctx

if not __debug__:
    raise RuntimeError("Run without -O")
sys.set_int_max_str_digits(0)
D = 10600
ctx.dps = D + 70
N = ctx.prec - 100
tail_error = arb(0, arb(2)**(3-N))
f = [496,42,0,200,0,-48,4]
f_reverse = [4,48,0,-200,0,-42,496]  # s^6 f(-1/s)

def point(a,b=0): return Q(a),Q(b)
def add(a,b): return a[0]+b[0],a[1]+b[1]
def sub(a,b): return a[0]-b[0],a[1]-b[1]
def mul(a,b): return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def norm(a): return a[0]**2+a[1]**2
def conj(a): return a[0],-a[1]
def cast(x): return arb(x.numerator)/x.denominator
def ball(x): return acb(cast(x[0]),cast(x[1]))
def power(x,n):
    y = (1,0)
    for _ in range(n):
        y = mul(x,y)
    return y

def coefficients(a,d,poly):
    h = lcm(*(x.denominator for x in a+d))
    u,v = [tuple(int(h*x) for x in z) for z in (a,d)]
    F = []
    for j in range(7):
        w = (0,0)
        for k in range(j,7):
            r = mul(power(u,k-j),power(v,j))
            w = add(w,tuple(x*poly[k]*comb(k,j)*h**(6-k) for x in r))
        F.append(w)
    return F,h

def subdivide(a,b,poly):
    d = sub(b,a)
    F,h = coefficients(a,d,poly)
    s = [arb(norm(x)).sqrt() for x in F]
    if 15*s[0] > 16*sum(2**j*s[j] for j in range(1,7)):
        yield a,d,F,h
    else:
        mid = tuple(x/2 for x in add(a,b))
        yield from subdivide(a,mid,poly)
        yield from subdivide(mid,b,poly)

# Serialize dyadic midpoints exactly. Use a larger radius on recovery.
def serialize(x,k):
    assert x.rad() < arb(10)**(-k-1)
    return tuple(map(int,x.mid().man_exp()))
def send(z,k): return serialize(z.real,k),serialize(z.imag,k)
def receive(x,k): return acb(*(arb(y,arb(10)**(-k)) for y in x))

def integral(task):
    name,a,d,F,h0,real = task
    C = arb if real else acb
    q = 2*norm(F[0])
    w = [mul(x,conj(F[0])) for x in F[1:]]
    if real:
        assert all(y == 0 for x,y in F)
        weights = [-x for x,y in w]
    else:
        weights = [-acb(x,y) for x,y in w]
    w1,w2,w3,w4,w5,w6 = weights
    c0,c1,c2,c3,c4,c5 = C(1),C(0),C(0),C(0),C(0),C(0)
    z0,z1 = C(1),C(1)/2
    alpha = name == 'alpha'
    if alpha:
        series = [c0]
    for n in range(1,N):
        j = n+n
        cn = (c0*w1*(j-1)+c1*w2*(j-2)+c2*w3*(j-3)+c3*w4*(j-4)
              +c4*w5*(j-5)+c5*w6*(j-6))/(n*q)
        c0,c1,c2,c3,c4,c5 = cn,c0,c1,c2,c3,c4
        if alpha:
            series.append(cn)
        else:
            z0 += cn/(n+1)
            z1 += cn/(n+2)
    if alpha:
        S = (arb(2).root(5)-cast(a[0]))/cast(d[0])
        assert 0 < S < 1 and a[1] == d[1] == 0
        z0,z1 = C(0),C(0)
        for j in reversed(range(N)):
            z0 = S*(z0+series[j]/(j+1))
            z1 = S*(z1+series[j]/(j+2))
        z1 *= S
    e = tail_error if real else acb(tail_error,tail_error)
    z0,z1 = z0+e,z1+e
    A,V = ball(a),ball(d)
    m = V*receive(h0,D+20)
    I,J = m*z0,m*(A*z0+V*z1)
    if name == 'tail':
        I,J = -J,I   # t=-1/s traversed from s=1 to 0
    return name,send(I,D+10),send(J,D+10)

origin = point(0)
paths = {
    'A':[origin,point(3,-1),point(3,1),origin],
    'C':[origin,point(Q(3,2),2),point(Q(-1,2),2),origin],
    'E':[origin,point(-2,Q(1,8)),point(-2,1),origin],
    'tail':[origin,point(1)],
    'm1':[origin,point(Q(-1,2))],
    'm2':[point(Q(-1,2)),point(-1)],
    'm3':[point(-1),point(Q(-16,7))],
    'p1':[origin,point(1)],
    'p2':[point(1),point(Q(3,2))],
    'p3':[point(Q(3,2)),point(2)],
    'alpha':[point(1),point(Q(5,4))],
}
# Check exactly which root lies in each triangle by oriented areas.
def cross(z,w): return z.real*w.imag-z.imag*w.real
roots = acb_poly(f).roots(arb(10)**(-30))
assert len(roots) == 6
for name in ['A','C','E']:
    u,v = map(ball,paths[name][1:3])
    inside = []
    for z in roots:
        signs = [cross(u,z),cross(v-u,z-u),cross(-v,z-v)]
        assert all(0 not in x for x in signs)
        if all(x>0 for x in signs) or all(x<0 for x in signs):
            inside.append(z)
    assert len(inside)==1
    z = inside[0]
    if name=='A': assert 2<z.real<3 and 0 in z.imag
    if name=='C': assert 0<z.real<1 and 1<z.imag<2
    if name=='E': assert -2<z.real<-1 and 0<z.imag<1

tasks = []
for name,path in paths.items():
    real = name not in ['A','C','E']
    poly = f_reverse if name=='tail' else f
    first = len(tasks)
    for u,v in zip(path,path[1:]):
        for a,d,F,h in subdivide(u,v,poly):
            if len(tasks) == first:
                assert F[0][1] == 0 and F[0][0] > 0
                y = acb(F[0][0]).rsqrt()*h**3
            tasks.append((name,a,d,F,send(y,D+20),real))
            y *= (sum(acb(*j) for j in F)/acb(*F[0])).rsqrt()
    if name=='alpha': assert len(tasks)==first+1
    if not real: assert (y+acb(poly[0]).rsqrt()).contains(0)
print("Integrating",len(tasks),"segments with",N,"terms",flush=True)
r = {name:(acb(0),acb(0)) for name in paths}
with mp.get_context("fork").Pool(int(os.getenv("WORKERS","4"))) as pool:
    for name,i,j in pool.imap_unordered(integral,tasks):
        r[name] = add(r[name],(receive(i,D+10),receive(j,D+10)))

inf = add(add(r['m1'],r['m2']),r['tail'])
u1 = sub(r['m1'],inf)
u2 = sub(r['m3'],r['tail'])
u4 = sub(add(r['p1'],r['p2']),inf)
u3 = add(u4,r['p3'])
u5 = sub(r['A'],add(inf,inf))
u6 = sub(add(r['p1'],r['alpha']),inf)
c = sub(r['C'],r['A'])
d = sub(r['E'],r['A'])
rows = [u1,u2,u3,u4,u5,u6,add(c,c),add(d,d)]
matrix = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('log_matrix.txt')
data = [list(map(int,line.split())) for line in matrix.read_text().splitlines()]
assert len(data)==8 and all(len(row)==2 for row in data)
for i,row in enumerate(rows):
    for j,x in enumerate(row):
        assert abs(10**D*x.real-data[i][j]) < arb(1)/2
print("All 16 rounded entries agree at scale 10^10600.")
