"""Archimedean part of the proof. Only python-flint 0.9.0 is required.
The lower bound is verified over Z by Gram determinants, independently
of the reliability of the floating point LLL implementation.
"""
from flint import arb, acb, arb_poly, acb_poly, fmpz_mat, ctx
import time, sys, multiprocessing as mp, os
sys.set_int_max_str_digits(0)
K=int(os.getenv("WORKERS","6"))
if not __debug__: raise RuntimeError("Run without -O")
start=time.time()
FAST = '--test' in sys.argv
D = 96 if FAST else 10600
n = 128 if FAST else 9700
ctx.dps=D+70
T=10**D
# Bernstein ellipse rho=18/5 has semimajor axis <2. Truncate
# the Chebyshev expansion after degree 2n-1, and use positivity.
assert 8*10**6*18*5**(2*n)*10**(D+10)<13*18**(2*n)
err=arb(0,arb(10)**(-D-10))
nodes=[]
def unpack(a):
    x,y=a.mid().man_exp()
    return int(x),int(y)
def pack(q):
    return arb(q,arb(2)**(-ctx.prec+10))
def getnode(i):
    x,y=arb.legendre_p_root(n,i,weight=True)
    assert x.rad()<arb(2)**(-ctx.prec+9) and y.rad()<arb(2)**(-ctx.prec+9)
    return unpack(x),unpack(y)
with mp.get_context("fork").Pool(K) as pool:
    for i,(x,y) in enumerate(pool.imap(getnode,range(n//2),chunksize=12)):
        a,b=pack(x),pack(y)
        nodes.extend([(a,b),(-a,b)])
        if i%500==0:print("node",i,round(time.time()-start,2),flush=True)
print('Nodes ready',round(time.time()-start,2),flush=True)

f=[496,42,0,200,0,-48,4]
F=acb_poly(f)
R=F.roots(arb(10)**(-D-45))
ra=next(w.real for w in R if 2<w.real<3 and 0 in w.imag)
rb=next(w.real for w in R if 11<w.real<12 and 0 in w.imag)
c=next(w for w in R if 0<w.real<1 and 1<w.imag<2)
d=next(w for w in R if -2<w.real<-1 and 0<w.imag<1)
assert len(R)==6 and c.imag>d.imag
assert (c.conjugate()-next(w for w in R if w.real>0 and w.imag<0)).contains(0)
assert (d.conjugate()-next(w for w in R if w.real<0 and w.imag<0)).contains(0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(a,k):return tuple(x*k for x in a)
def real(a):return tuple(v.real for v in a)
def imag(a):return tuple(v.imag for v in a)
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def report(tag,x,s=0):
    print(tag,tuple(complex(z) for z in x),s,round(time.time()-start,2),flush=True)
def integrate(h, num, tag):
    """Integral on [0,1] of the 2-vector num / sqrt(h).
    Start at s=1 with the positive square root. Continue backwards.
    """
    poly=type(h)
    co=arb if poly==arb_poly else acb
    def pieces(left,right):
        u=(left+right)/2
        v=(right-left)/2
        aff=poly([u,2*v])
        w=h(aff)
        lo=abs(w[0])-sum(abs(z) for z in w.coeffs()[1:])
        if (lo>arb('1e-6') and lo>abs(w[0])/100 and
            all(sum(abs(z) for z in a(aff).coeffs())<1000 for a in num)):
            yield u,v
        else:
            assert v>arb('1e-7')
            yield from pieces(u,right)
            yield from pieces(left,u)
    assert 0 in h(1).imag and h(1).real>0
    prev=co(h(1).real.rsqrt())
    total=[co(0),co(0)]
    count=0
    for u,v in pieces(arb(0),arb(1)):
        count+=1
        if co==acb:
            # Square root of h(s)/h(u) is principal on this piece.
            anchor=h(u)
            inv=anchor.rsqrt()
            def reciprocal(s):
                return inv*(h(s)/anchor).rsqrt()
            test=reciprocal(u+v)
            if (prev+test).contains(0): inv=-inv
            assert (prev-reciprocal(u+v)).contains(0)
            assert not (prev+reciprocal(u+v)).contains(0)
            prev=reciprocal(u-v)
        else:
            assert h(u)>0
            def reciprocal(s):return h(s).rsqrt()
        a=b=co(0)
        for t,wt in nodes:
            s=u+t*v
            g=wt*reciprocal(s)
            a+=g*num[0](s)
            b+=g*num[1](s)
        e=err if co==arb else acb(err,err)
        total[0]+=v*(a+e)
        total[1]+=v*(b+e)
    report(tag,total,count)
    return tuple(total)
def I(t,tag):
    a=arb_poly([0,t])
    return integrate(arb_poly(f)(a),[arb_poly([t]),a*t],tag)
def branch(r,tag):
    poly=arb_poly if type(r)==arb else acb_poly
    a=poly([r,0,-r])
    p=poly(f)(a)
    assert p[0].contains(0)
    return integrate(poly(p.coeffs()[2:]),[poly([2*r]),a*(2*r)],tag)
# The integral from 0 to infinity-minus along the negative real ray.
# On the second part t=-1/s traverses s=1 to 0.
def one_path(i):
    a=all_paths[i]()
    assert all(v.real.rad()<arb(10)**(-D-6) and v.imag.rad()<arb(10)**(-D-6) for v in a)
    return [(unpack(v.real),unpack(v.imag)) for v in a]
all_paths=[lambda:integrate(arb_poly([4,48,0,-200,0,-42,496]),
               [arb_poly([0,-1]),arb_poly([1])],"tail"),lambda:I(arb(-1),'minus one'),lambda:branch(ra,'A'),
           lambda: I(-arb(1)/2,'1'),lambda:I(-arb(16)/7,'2'),
           lambda: I(arb(2),'3'),lambda:I(arb(3)/2,'4'),
           lambda: I(arb(2).root(5),'alpha'),lambda:branch(c,'C'),lambda:branch(d,'D')]
def un(a):return arb(a,arb(10)**(-D-5))
with mp.get_context('fork').Pool(K) as pool:
    order=[9,8,0,4,2,5,6,7,1,3]
    paths={i:tuple(acb(un(x),un(y)) for x,y in a) for i,a in zip(order,pool.map(one_path,order))}
inf=real(add(paths[0],paths[1]))
a=real(paths[2])
L=[sub(real(paths[i]),inf) for i in [3,4,5,6]]
L.extend([scale(sub(a,inf),2),sub(real(paths[7]),inf)])
C=scale(sub(paths[8],a),2)
E=scale(sub(paths[9],a),2)
assert abs(det(imag(C),imag(E)))>arb('1e-5')
L.extend([scale(real(C),2),scale(real(E),2)])
assert abs(det(L[6],L[7]))>arb('1e-5')
assert all(abs(z)<10 for l in L for z in l)
def near(z):
    w=T*z
    k=(w.mid()+arb(1)/2).floor().unique_fmpz()
    assert k is not None and abs(w-k)<1
    return int(k)
M=fmpz_mat([[int(i==j) for j in range(8)]+list(map(near,L[i])) for i in range(8)])
print("Certified rounding",round(time.time()-start,2),flush=True)
if not FAST:
    with open('log_matrix.txt','w') as fout:
        for i in range(8):print(M[i,8],M[i,9],file=fout)
B,U=M.lll(transform=True)
assert B==U*M and abs(U.det())==1
G=B*B.transpose()
last=1
for i in range(1,9):
    g=fmpz_mat([[G[j,k] for k in range(i)] for j in range(i)]).det()
    assert g>last*10**(2*(20 if FAST else 2600))
    print("Gram",i,"squared length decimal digits",len(str(g//last)))
    last=g
print("All logarithm checks passed, scale 10^"+str(D),round(time.time()-start,2))
