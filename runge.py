"""Verify the certificates at infinity and export exactly the ranges left for sieve.cpp.
Usage: python runge.py   (requires python-flint 0.9.0).
"""
import json
from pathlib import Path
from flint import fmpq as Q, fmpz as Z, fmpq_poly as Poly
from math import gcd

X = Poly([0,1])

def require(statement):
    if not statement:
        raise ArithmeticError("invalid Runge certificate")

def power_sum(j):
    # Support the formula by a polynomial difference check.
    p = Poly.bernoulli_poly(j+1)
    u = (p-p[0])/(j+1)
    require(u[0] == 0 and u(X+1)-u == X**j)
    return u

def polynomial_part(V, e):
    """Polynomial part of the positive monic root at infinity."""
    a, rem = divmod(V.degree(), e)
    require(rem == 0 and V.leading_coefficient() == 1)
    P = X**a
    for i in reversed(range(a)):
        P += (V-P**e)[(e-1)*a+i]/e * X**i
    require((V-P**e).degree() < (e-1)*a)
    return P

def product_part(V, W, e):
    # Make the input monic to use the same coefficient recursion.
    c = W.leading_coefficient()
    return c*polynomial_part(V*(W/c)**e,e)

def positive(P,N):
    C = P(X+N)
    return C[0] > 0 and all(z>=0 for z in C.coeffs())

def size(P,T):
    return sum(abs(a)*T**j for j,a in enumerate(P.coeffs()))

def check(data):
    k,l,e,r,s,t,b,flag,fraction,den,nums = data
    n,m = k+1,l+1
    require(k>l>=1 and e>=2 and n%e==m%e==0 and r>s>0 and gcd(r,s)==1)
    require(n*s**e == m*r**e and 1<=t<=63 and den>0)
    W = Poly(nums)/den
    require(W.degree() == b and b>=0 and W.leading_coefficient()>0)
    T = 2**t
    sk, sl = power_sum(k), power_sum(l)
    offset = Q(1,8) if l==1 else Q(0)
    F, G = n*(sk+sl(X+1)+offset), m*(sl+offset)
    U = s*product_part(F,W,e)
    V = polynomial_part(G,e)
    # E=U(x)-rW(x)V(y) must have constant fractional part on Z^2.
    # This follows by the integral Newton interpolation formula in each variable.
    E0 = U[0]-r*W[0]*V[0]
    ax = U-r*W*V[0]-E0
    by = r*(V-V[0])
    require(all(ax(x).q==1 for x in range(ax.degree()+1)))
    require(all((W(x)*by(y)).q==1 for x in range(b+1) for y in range(by.degree()+1)))
    delta = min(E0-E0.floor(),E0.ceil()-E0) if E0.q>1 else Q(1)
    require(delta == Q(fraction))
    # |U-sWF^(1/e)| < delta/2
    P = F*(s*W)**e
    require(positive(W,T) and positive(U-delta/2,T))
    require(positive((U+delta/2)**e-P,T))
    require(positive(P-(U-delta/2)**e,T))
    # |rW(G^(1/e)-V)| < delta/2
    R = G-V**e
    if R:
        B = V.degree()
        h = (e-1)*B-R.degree()
        require(h>=1 and n*h>=m*b)
        Z0 = Z(m*(T-1)**n//n).root(m)
        require(Z0>=1 and n*Z0**m<=m*(T-1)**n<n*(Z0+1)**m)
        L = 2-size(V,Z0)/Z0**B
        J = size(R,Z0)/Z0**R.degree()
        require(L>0 and 2*r*size(W,T)*J < delta*L**(e-1)*Z0**h)
    else:
        require(positive(V,T))
    # A nonzero E is now impossible. Rule out E=0 as well.
    if E0.q>1:
        require(flag==1)
    elif flag==-1:
        require(not R)
        A = U**e-P
        require(positive(A,T) or positive(-A,T))
    else:
        p = flag
        require(p>2 and Z(p).is_prime() and k%(p-1) and l%(p-1))
        require(max(U.degree(),W.degree(),V.degree()) < p)
        for x in range(p):
            for y in range(p):
                if (int(sk(x)+sl(x+1)-sl(y)) % p)==0:
                    E=U(x)-r*W(x)*V(y)
                    require(E.q==1 and int(E)%p != 0)
    print(k,l,"root",e,"multiplier degree",b,"threshold 2^"+str(t),"checked",flush=True)
    return k,l,t

if __name__=="__main__":
    certs=json.loads(Path("certificates.json").read_text())
    out=[check(row) for row in certs]
    require(len(out)>0 and [(k,l) for k,l,t in out]==sorted(set((k,l) for k,l,t in out)))
    # All pairs with k <= 47 satisfying the Runge hypothesis are present.
    pairs={(k,l) for k,l,t in out}
    required=set()
    for n in range(3,49):
        for m in range(2,n):
            d=gcd(n,m)
            for e in range(2,d+1):
                if d%e==0 and Z(n//d).root(e)**e==n//d and Z(m//d).root(e)**e==m//d:
                    required.add((n-1,m-1))
    require(required == {(k,l) for k,l in pairs if k<=47})
    print("All",len(required),"eligible cases with k <= 47 included.")
    Path("bounds.txt").write_text("".join(f"{k} {l} {t}\n" for k,l,t in out))
    print("All",len(out),"certificates at infinity verified.")
