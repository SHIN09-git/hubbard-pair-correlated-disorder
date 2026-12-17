from fractions import Fraction as F
from mpmath import iv
iv.dps=90
I=iv.mpf
def frac(x):
    return I(x.numerator)/I(x.denominator)
def bracket():
    a,b=F(1,3),F(1)
    for _ in range(185):
        z=(a+b)/2
        if z**3+z**2+2*z-2<0:a=z
        else:b=z
    return I([frac(a).a,frac(b).b])
def cp(a,b=0):
    return iv.mpc(a,b)
y=bracket()
rho=iv.sqrt(y)
a=iv.sqrt(1+y);b=iv.sqrt(3*y-1)
eq=cp(a/(2*rho),b/(2*rho))
t1=b/rho;t2=a*b/y;t3=b/(y*rho)
U=t1*(rho+1/rho)
Delta=U-2*t1*rho
den=Delta-U
z=rho*eq;w=rho*eq**2
C=-z/(t2*(1-y))
c=U/(2*t2);s=iv.sqrt(1-c*c)
ek=cp(c,s)
B=-c/s
R=160
dist=[abs(n) for n in range(-R,R+1)]
M=[(eq**r).real for r in dist]
phi=[(ek**r).real+B*(ek**r).imag for r in dist]
rr=[rho**r for r in dist]
G1=[x/den for x in rr]
G2=[(C*z**r).real/den for r in dist]
d3a=U-t3*(rho+1/rho)
d3b=U-t3*(w+1/w)
G3=[(C*(rho**r/d3a+w**r/d3b)).real/(2*den) for r in dist]
f=[]
for m,r,x,v in zip(M,dist,G1,G2):
    reduc=0 if r==0 else m*x/U*(1+(-1)**r)
    f.append(m*(v+reduc))
L=I(0);ls=[]
for x in f:
    L=rho*L+x;ls.append(L)
Rt=I(0);rs=[]
for x in reversed(f):
    Rt=rho*Rt+x;rs.append(Rt)
Q=sum(x*y for x,y in zip(rr,f))
G=[(l+r-x)/Delta+(U/(Delta*den))*p*Q for l,r,x,p in zip(ls,reversed(rs),f,rr)]
bare=sum(v*m*(x+y) for v,m,x,y in zip(phi,M,G3,G))
ar=F(81,100)
assert rho<frac(ar) and s>I(1)/2
assert 1/Delta<3 and abs(U/(Delta*den))<3
assert abs(C)/abs(den)+2/(abs(den)*U)<2
assert abs(C)/(2*abs(den))*(1/abs(d3a)+1/abs(d3b))<2
A=ar**(R+1)
tail=24*A*(F(R+11)/(1-ar)+ar/(1-ar)**2)+488*A/(1-ar)
assert tail<F(1,10**9)
err=frac(tail).b
bare=bare+I([-err,err])
kp=-1/(2*t2*s);Bp=-U*c/(4*t2*t2*s**3);drho=-1/Delta
zz=[rho*ek*eq,rho*ek/eq]
S=sum(w/(1-w) for w in zz)
Sd=sum(cp(drho,kp)*w/(1-w)**2 for w in zz)
der=(cp(0,-Bp)*S+cp(1,-B)*Sd).real/den
adjust=bare+(2/den)*der
assert bare<I(-2.443) and bare>I(-2.445)
assert adjust>I(8.745) and adjust<I(8.748)
print("bare fourth reduced vertex:",bare)
print("formal energy-shift-adjusted vertex:",adjust)
print("absolute convolution tail < 1e-9; both strict signs certified")
