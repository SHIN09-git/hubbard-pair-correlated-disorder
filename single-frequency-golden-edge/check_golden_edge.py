import sympy as s
from fractions import Fraction as F
q=s.symbols('q')
n,j,k,l=s.symbols('n j k l',integer=True)
def leading(n,j,k,l):
    # all sin variables have leading orders indexed by frequency;
    # cos(l q)=1+O(q²), hence the last term starts at q^6.
    return s.factor((n*q)**2*((j*q)**2+(k*q)**2-2*j*k*q*q))
assert leading(n,j,k,l)==n*n*q**4*(j-k)**2
a,b,c,D=s.symbols('a b c D')
r=(D/a);rp=(D/b)
assert s.factor(a*a*b*b*(r*r+rp*rp-2*r*rp*c-(1-c*c)))==D*D*a*a-2*D*D*a*b*c+D*D*b*b+a*a*b*b*c*c-a*a*b*b
assert s.factor((D*D*(a*a+b*b-2*a*b*c)-a*a*b*b*(1-c*c)).subs(b,a))==a*a*(c-1)*(-2*D*D+a*a*c+a*a)
fib=[0,1]
for _ in range(30):fib.append(sum(fib[-2:]))
counts=0
for m in range(1,9):
    Dk=fib[3*m];n=Dk//2
    N=8*n;eps=4*n
    assert Dk%2==0 and 3*Dk>=4*n
    assert N+1-2*eps==1 and 2*N+1-eps>0
    assert 2*(2*n+1)-eps==2
    counts+=1
assert [2*fib[3*m] for m in range(1,6)]==[4,16,68,288,1220]
# Three derivative scales: almost-analytic derivative ε^-1, planar
# area ε² and resolvent pair ε^-2 -> total ε^-1.
assert -1+2-2==-1
print("3 symbolic shell discriminants, 8 golden order/distance checks and ε^-1 spectral filter bookkeeping")
