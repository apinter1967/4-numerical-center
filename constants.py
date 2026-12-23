"""Small exact checks for the proof of the fourth-power case. Standard Python 3."""
from fractions import Fraction as Q
from math import factorial as fac

if not __debug__:
    raise RuntimeError("Run without -O")

def F(x):
    return 3*x**5-10*x**3+7*x

def H(x):
    return 6*x**5+40*x**3-16*x

def f(t):
    return 4*t**6-48*t**5+200*t**3+42*t+496

# These identities have degrees at most six, so seven evaluations suffice.
for x in range(7):
    assert F(2*x+1)==480*sum(j**4 for j in range(1,x+1))
    assert F(x-1)+F(x+1)==H(x)
    assert 32*(F(Q(3*x,2))-H(x))==x*(x*x-4)*(537*x*x-212)
    assert 25*(x**3+4)**2-3*(x**5-2)*(7*x+16)==f(x)
assert (10*(Q(3,2)**3+4)/45)**5<2**4
assert 496-48*Q(3,2)**5>1
print("Quintic, quotient and approximation identities checked.")

# The interpolation proof uses L1 norms and triangle inequalities.
assert sum(abs(a) for a in [4,-48,200,42,496]) == 790
assert 6*4+5*48+3*200+42 == 906
assert 2*30**2*8<10**5
assert 2*(2*30**3*6*4+30*906*2*2*4)<10**7
R=10**14+790*10**10
a=R
b=R+4*a
c=R+4*b+6*a
assert max(a,b,c)<10**17
# The fourth coordinate has two contributions: d^2 F0 and 2 W(q1) W(q2).
assert (10**10*(2*790)+2*(4+6*4)*10**14)*10**51<10**70
assert 2*10**16*10**70<10**100
assert fac(140)*10**14000<10**14300
# log(10)<7/3, log(35)<4, log(56+4sqrt(790))<6.
assert sum(Q(7,3)**j/fac(j) for j in range(9))>10
assert 14300*Q(7,3)+4<34000
assert Q(34000,3)+6+3*4<13000
print("Kummer interpolation constants checked.")

# pi>3.14 gives a strict lower bound. Work with squares for the 5-ball.
pi0=Q(314,100)
assert 2*pi0**2*2000**2>(8*790)**2
assert (8*pi0**2/15)**2*Q(1,4*512)**5 > (400**8*20**2)**2*Q(1,10**62)
assert 13000**5 * 10**62<10**84
assert 13000**4 * (3*2+13000) * 10**62<10**84
# Verify a=127 via log(10) in (2.30258,2.30259).
# log 10 = 2 sum_{j>=0} z^(2j+1)/(2j+1) with z=9/11.
z=Q(9,11)
u=2*sum(z**(2*j+1)/(2*j+1) for j in range(45))
assert Q(230258,100000)<u<u+2*z**91/(91*(1-z*z))<Q(230259,100000)
assert 126<55*Q(230258,100000)<55*Q(230259,100000)<127
C=180**2106
assert C**2*127*1127**2*(1+635*10**11)**16<10**(2*4950)
assert 45*3+10**4950*(1+55*3+2500*3)<2*10**5000
assert 5*10**10600*10**42<10**12000
assert 10**5110+2*(1+3*10**2555)**2<10**5114
print("Covolume, logarithm and lattice constants checked.")
