import sympy as s
from fractions import Fraction as F
w,M,t=s.symbols('w M t', nonzero=True)

def L(y):
    return (M+t*(y-1/y))/(M-t*(y+1/y))
def B(y):
    return 1-2*y**2/(1-y)**2
assert s.factor(L(w)/w-w*L(1/w)-(1/w-w))==0
assert s.factor(B(w)/w-w*B(1/w)-(1/w-w))==0
y=s.symbols('y',nonzero=True)
assert s.factor(1+2*t*y/(M-t*(y+1/y))-L(y))==0

count=0
for n in range(2,129):
    for j in range(1,n):
        order=n+j
        assert not any(m%order==0 for m in (n-j,))
        assert [k for k in range(1,n) if (n+k)%order==0 or (n-k)%order==0]==[j]
        count+=1
    N=5*n+3
    # δ<1/(7000 n²), enough to certify these circle-distance inequalities.
    bound=F(1,7000*n*n)
    assert F(1,2*n)-N*bound>n*bound and N*bound<F(1,2)
print(f"Three symbolic identities, {count} primitive-root separation probes, 127 exact gap margins")
