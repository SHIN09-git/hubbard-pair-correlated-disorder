from fractions import Fraction as F
from mpmath import iv as m
m.dps=78
h=lambda x:x**3+x*x+2*x-2
a,b=F(1,3),F(1)
for _ in range(225):
    x=(a+b)/2
    if h(x)>0:b=x
    else:a=x
v=lambda x:m.mpf(x.numerator)/x.denominator
y=m.mpf([v(a).a,v(b).b]); c=m.sqrt(1+1/y)/2; sn=m.sqrt(1-c*c)
z=m.mpc(c,sn);U=2*sn*(m.sqrt(y)+1/m.sqrt(y))
N=20;L=40
pk={k:z**k for k in range(-L,L+1)}
t={j:2*pk[j].imag for j in range(-N,N+1)}
op=[]
for j,x in t.items():
    assert not (0 in U-2*abs(x))
    if U<2*abs(x):op.append(j)
assert 2 in op and 3 in op and 4 not in op
for j in op:
    c0=U/(2*t[j]);s0=m.sqrt(1-c0*c0)
    for jj in op:
        for l in pk:
            if j==jj and l==0:continue
            for sign in [-1,1]:
                dif=2*t[jj]*(c0*pk[l].real-sign*s0*pk[l].imag)-U
                assert abs(dif)>m.mpf('.0000016')
T=m.mpf(['8.745','8.748'])
gamma=2*m.sqrt(4*t[2]**2-U**2)*T*T/(4*t[2]**2)
assert gamma>0
print('Gamma4 bounded by',gamma)
print('All required true-irrational finite-shell nonresonances and dressed width bounds pass')
