from mpmath import iv as m
from fractions import Fraction as F
m.dps=60
q=m.pi/7;t=[2*m.sin(j*q) for j in [1,2,3]]
y=1/(4*m.cos(q)**2-1);r=m.sqrt(y);U=t[0]*(r+1/r)
assert 2*t[0]<U<2*t[1] and U<2*t[2]
for u in t:assert not (0 in (U**2-4*u*u))
for i,u in enumerate(t):
    a=2*u
    for j,v in enumerate(t[:i+1]):
        b=2*v
        for k in range(14):
            if k==0 and j==i:continue
            c=m.cos(k*q);s=m.sin(k*q)
            x=(a*b*s)**2/(a*a+b*b-2*a*b*c)
            assert not (0 in (x-U**2))
z=r*m.exp(m.j*q); C=-z/(t[1]*(1-y));d1=m.sqrt(U*U-4*t[0]**2)-U
c=U/(2*t[2])
F3=lambda w:1-2*w*w/(1-2*c*w+w*w)
T3=(C*(F3(r)+F3(z*z/r))).real/(2*d1)
G=2*m.sqrt(4*t[2]**2-U**2)*T3*T3/(4*t[2]**2)
assert abs(T3)>m.mpf('.00001') and G>m.mpf('.00000001')
assert all(2*x**3+4*x*x+x-2!=0 for x in [F(i,j) for i in [-2,-1,1,2] for j in [1,2]])
print('T3',T3)
print('Gamma3',G)
print('Regular folded crossings, nonzero delayed width, and irrational double-zero checks pass')
