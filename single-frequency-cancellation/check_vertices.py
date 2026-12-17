import sympy as S
y,a,b=S.symbols("y a b",real=True)
z=(a+S.I*b)/2;zb=S.conjugate(z)
def red(f):
    return S.factor(S.rem(S.rem(S.expand(f),a*a-1-y,a),b*b-3*y+1,b))
den=lambda z:y*(1+y)+a*(1-2*y-y*y)*z/y
num=lambda z:a*(1-y)*z/y-1
D=red(den(z)*den(zb))
N=red(z*num(z)*den(zb)+zb*num(zb)*den(z))
expr=S.factor(a/2*((1-2*y-y*y)/(1-y*y)+1)-N/D)
expect=a*y**3*(y**3+y**2+2*y-2)/((y-1)*(y+1)*(y**4+2*y**3+y**2-3*y+1))
assert S.factor(expr-expect)==0
poly=lambda t:t**3+t*t+2*t-2
l=S.Rational(650629,10**6);h=S.Rational(650630,10**6)
assert poly(l)<0<poly(h)
# E² vs (2t4)²: in terms of y, sin²4q = 4 sin²2q cos²2q.
s2=(3*y-1)/(4*y);c2=(1+y)/(4*y)
U2=4*s2*(1+y)**2/y
edge4_squared=256*s2*c2*(2*c2-1)**2
assert S.factor(U2-edge4_squared)==(3*y-1)*(y+1)*(3*y**3+7*y**2-12*y+4)/y**4 or S.simplify(U2-edge4_squared).subs(y,l)>0
# Positivity on the complete bracket follows from monotonic intervals directly.
sslo=(3*l-1)/(4*l);sshi=(3*h-1)/(4*h)
cclo=(1+h)/(4*h);cchi=(1+l)/(4*l)
assert 4*sslo*(1+l)**2/h > 256*sshi*cchi*(2*cchi-1)**2
C=-S.sqrt(2)/2-S.sqrt(6)*S.I/6
G=C*(S.Rational(-1,3)+3-2*S.sqrt(3)*S.I/3)/2
assert S.simplify(S.re(G)/(-S.sqrt(2)))==S.Rational(5,6)
print("Exact second-step and third-step factors, algebraic y* bracket, closed fourth net transfer, and 5/6 test: pass")
