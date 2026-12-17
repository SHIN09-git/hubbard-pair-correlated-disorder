import sympy as S
import numpy as np
c,U,x,W=S.symbols("c U x W")
P=lambda u:(u-4*(1+c*x))**2-4*W**2*u-16*(c+x)**2
zv=-c*U/(4*(1-c*c))
assert S.factor(P(U).subs(x,zv)-(U**2/(1-c*c)-4*(W*W+2)*U+16*(1-c*c)))==0
u0=4*(W*W+2-2*c)
assert S.factor(P(u0)-(1+x)*(16*(1-c*c)-8*c*u0-16*(1-c*c)*x))==0
k=np.linspace(-np.pi/2,np.pi/2,262145)
for w in [.2,.8,1.7]:
    for K in [.12,.45,.93,1.37,np.pi/2]:
        c=np.cos(K);f=np.sqrt(w*w+4*np.cos(k)**2);g=np.sqrt(w*w+4*np.cos(K-k)**2)
        F=np.sqrt(w*w+4)
        m=np.sin(K)*(F+w) if c*(F+w)**2<=4 else 2*np.sqrt(w*w+2*(1-c))
        assert abs(max(abs(f-g))-np.sin(K)*(F-w))<1e-8
        assert abs(min(f+g)-m)<1e-8
print("Two exact edge factorizations and 15 independent free-band grids pass")
