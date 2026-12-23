"""Finite lemma in the proof. Standard Python 3, exact integers only."""
from math import gcd
from functools import lru_cache
if not __debug__: raise RuntimeError('Run without -O')
B=10**6000
D=4*B**2
A=2*D**5
a=2*D
while True:
    b=(4*a+A//a**4)//5
    if b>=a:break
    a=b
assert a**5<2*D**5<(a+1)**5
L,R=a,D
p0,p1,q0,q1=0,1,1,0
pairs=[(j,k) for j in range(1,9) for k in range(-8,9) if gcd(j,k)==1]
primes=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103]
@lru_cache(None)
def ok(l,p,q):
    A=(3*p**5-6*q**5)%l
    B=(10*p**3+40*q**3)%l
    C=(7*p+16*q)%l
    return any(((A*u*u-B)*u*u+C)%l==0 for u in range(l))
last=[]
counts=[0]*len(primes)
n=0
while q1<=B:
    assert R>0
    v,r=divmod(L,R)
    L,R=R,r
    p0,p1=p1,p0+v*p1
    q0,q1=q1,q0+v*q1
    n+=1
    active=pairs
    active=[(j,k) for j,k in active if abs(j*q1+k*q0)>=4]
    active=[(j,k) for j,k in active if (j*(q1&1)+k*(q0&1))%2==0]
    for i,l in enumerate(primes):
        u,w,h,z=p1%l,p0%l,q1%l,q0%l
        active=[(j,k) for j,k in active if ok(l,(j*u+k*w)%l,(j*h+k*z)%l)]
        if l==59:
            for j,k in active:
                last.append((n-1,j,k,(j*p1+k*p0)%61,(j*q1+k*q0)%61))
        counts[i]+=len(active)
        if not active:break
    assert not active
print(n,"continued fraction terms checked,",len(pairs),"coefficient pairs per term")
print(list(zip(primes,counts)))
assert n==11605 and len(pairs)==87
assert last==[(4397,7,8,23,40)]
assert [(v,counts[primes.index(v)]) for v in [7,13,23,31,41,47,53,59,61]] == [
 (7,169199),(13,28536),(23,2068),(31,438),(41,100),(47,14),(53,8),(59,1),(61,0)]
p,q=23,40
assert [(3*p**5-6*q**5)%61,(-10*p**3-40*q**3)%61,(7*p+16*q)%61]==[19,12,8]
assert (12**2-4*19*8)%61==24 and pow(24,30,61)==60
print("Last candidate modulo 61:",last[0])
print("All finite checks passed.")
