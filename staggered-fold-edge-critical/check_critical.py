import sympy as S
import mpmath as m
c,b=S.symbols('c b')
f=4*(b+1+c)/S.sqrt(1+(b+2)*c+c*c)
q=[4*(1+b),-2*b*(b+3),b*(3*b*b+15*b+16)/2]
for n,x in enumerate(q):
    assert S.simplify(S.diff(f,c,n).subs(c,0)/S.factorial(n)-x)==0
m.mp.dps=70
def small(E,c,W):
    # x=cos(2k-K), P quadratic; evaluate angular averages by partial fractions.
    aa=-16*(1-c*c)
    bb=-8*c*E**2
    dd=(E**2-4)**2-(2*W*E)**2-16*c*c
    roots=m.polyroots([aa,bb,dd],maxsteps=200)
    sx=ss=m.mpf(0)
    for r,t in (roots,roots[::-1]):
        assert abs(r)>1
        rr=-m.sign(r)/m.sqrt(r*r-1)
        ss+=rr/(aa*(r-t));sx+=r*rr/(aa*(r-t))
    T=2*E*((E*E-4)*ss-4*c*sx)
    R=2*E*m.sqrt((2*W*E*ss)**2+(4*(c*ss+sx))**2)
    return (T-R)/2
for W in map(m.mpf,['.55','1.4']):
    b=W*W; F=m.sqrt(b+2)
    for s in [0,1-2*b*(b+3)]:
        k=(b+1)*(s+2*b*(b+3))/(2*b*F**m.mpf('2.5'))
        for c in map(m.mpf,['1e-4','1e-6']):
            M=2*m.sqrt(b+2+2*c); U=m.sqrt(c)*(4*(b+1)+s*c)
            for factor in [.99,1.01]:
                d=(m.mpf(factor)*k)**2*c**3
                assert m.sign(small(M+d,c,W)-1/U)==m.sign(1-factor),(W,s,c,factor)
            Uc=4*m.sqrt(c)*(b+1+c)/m.sqrt(1+(b+2)*c+c*c)
            assert m.sqrt(c)*(4*(b+1)-2*b*(b+3)*c)<Uc
print("Exact series and 16 high-precision above/below root brackets pass")
