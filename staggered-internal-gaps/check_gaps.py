import sympy as S
import mpmath as m
E,W,c=S.symbols('E W c',real=True)
A=E**2-4*W**2-16*c*c
R=S.Matrix([[E*(E+2*W)-8*c*c,8*c*c],[8*c*c,E*(E-2*W)-8*c*c]])/(E*A)
n=S.Matrix([(1-2*W/E)/2,-(1+2*W/E)/2])
assert all(S.factor(v)==0 for v in R*n-S.Matrix([1,-1])/(2*E))
m.mp.dps=65
W=m.mpf('1.7');F=m.sqrt(W*W+4)
def beta(E):
    d=E*E-4*F*F
    I=-1/m.sqrt(d*(d+16));J=((d+16)*I-1)/2
    A=E*I-J/E
    Q=m.sqrt((2*W*I)**2+(J/E)**2)
    return (A+Q) if A>0 else I/(A-Q)
def root(U,side):
    a=(m.mpf('1e-38') if side else -2*W+m.mpf('1e-38'))
    b=(2*W-m.mpf('1e-38') if side else -m.mpf('1e-38'))
    for i in range(180):
        x=(a+b)/2
        if beta(x)>1/U:a=x
        else:b=x
    return (a+b)/2
f=m.mpf('1e-6')
vals=[(root(f,0)+2*W)/f**2,-root(1/f,0)/f,root(f,1)/f,(2*W-root(4*W-f,1))/f**2]
tar=[W/4,4*W*(F-W),1-W/F,W/4]
assert all(abs(a/b-1)<m.mpf('0.00002') for a,b in zip(vals,tar))
print("Exact canceled edge denominator; four independent numerical asymptotic ratios:",[m.nstr(x,9) for x in vals])
