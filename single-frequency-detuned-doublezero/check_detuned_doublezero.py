from fractions import Fraction as F
from math import comb
from mpmath import iv as iv
iv.dps=95
def f(y):return y**3+y*y+2*y-2
a,b=F(1,3),F(1)
for _ in range(270):
    m=(a+b)/2
    if f(m)>0:b=m
    else:a=m
def rat(x):return iv.mpf(x.numerator)/x.denominator
y=iv.mpf([rat(a).a,rat(b).b]);c=iv.sqrt(1+1/y)/2
sn=iv.sqrt(1-c*c); z=iv.mpc(c,sn)
U=2*sn*(iv.sqrt(y)+1/iv.sqrt(y))
def zero():return iv.mpc(0)
p={}
t={}
for j in range(-24,25):
    tj=t[j]=(2*z**j).imag if j else iv.mpf(0)
    if j and U>2*abs(tj):
        p[j]=2*tj/(U+iv.sqrt(U*U-4*tj*tj))

# A sequence is (contact delta coefficient, {(closed root tag, phase shift):
# polynomial coefficients of r^k times (rho*z^shift)^|r|}}).
nil=(zero(),{})
def sm(a,b,k=1):
    d1,p1=a;d2,p2=b
    pp={j:list(v) for j,v in p1.items()}
    for j,v in p2.items():
        w=pp.setdefault(j,[])
        w.extend(zero() for _ in range(len(v)-len(w)))
        for i,u in enumerate(v):w[i]+=k*u
    return d1+k*d2,pp
def scale(a,k):return sm(nil,a,k)
def root(k):return p[k[0]]*z**k[1]
def at(a,r):
    dd,polys=a
    return (dd if r==0 else zero())+sum(sum(v*r**i for i,v in enumerate(poly))*root(k)**r for k,poly in polys.items())
def mulcos(a):
    d,g=a;v=(d,{})
    for (j,k),pp in g.items():
        for s in [-1,1]:v=sm(v,(zero(),{(j,k+s):pp}),iv.mpf('.5'))
    return v
def vs(w,j):return sm(mulcos(w.get(j-1,nil)),mulcos(w.get(j+1,nil)))
def solve(a,j):
    u=zero(),{}
    if j==0:
        # G on all noncontact sites of zero relative hopping.
        u=(zero(),scale(a,1/U)[1])
        return sm(u,(-at(u,0),{})),zero()
    tj=t[j]
    for k,aa in a[1].items():
        w=root(k);D=U-tj*(w+1/w)
        reson=(j==k[0] and k[1]==0)
        d=int(reson)
        if reson:
            assert 0 in D.real and 0 in D.imag
        else:
            # At m=0, signed opposite roots do not match with t chosen.
            assert not (0 in D.real and 0 in D.imag), (j,k,D)
        vals=[zero() for _ in range(len(aa)+d)]
        for i in range(len(aa)-1,-1,-1):
            cont=aa[i]
            for ell in range(i+d+1,len(vals)):
                cont+=tj*comb(ell,i)*(w+(-1)**(ell-i)/w)*vals[ell]
            factor=D if not d else -tj*(i+1)*(w-1/w)
            vals[i+d]=cont/factor
        u=sm(u,(zero(),{k:vals}))
    defect=at(a,0)+2*tj*at(u,1)
    if j in p:
        u=sm(u,(zero(),{(j,0):[-defect/(2*tj*p[j])]}))
    return u,defect

psi={0:(iv.mpc(1),{})}
g1={j:solve(vs(psi,j),j)[0] for j in [-1,1]}
E2=at(vs(g1,0),0)
def low(x):
    def reparam(a):return sm(scale(a,-E2-x),(at(a,0),{}),x)
    g2={};g3={};g4={}
    for j in [-2,0,2]:
        g2[j],d2=solve(sm(vs(g1,j),reparam(psi.get(j,nil))),j)
        if j not in p and j:assert abs(d2)<iv.mpf('1e-60')
    for j in [-3,-1,1,3]:
        g3[j],d3=solve(sm(vs(g2,j),reparam(g1.get(j,nil))),j)
        if j not in p:assert abs(d3)<iv.mpf('1e-58')
    def at4(j):return sm(vs(g3,j),reparam(g2.get(j,nil)))
    def at5(j):return sm(vs(g4,j),reparam(g3.get(j,nil)))
    for j in [-4,-2,0,2,4]:g4[j],_=solve(at4(j),j)
    return solve(at4(2),2)[1],solve(at5(3),3)[1]
A,_=low(iv.mpf(0));A1,_=low(iv.mpf(1))
B=(A1-A).real
eta=-A.real/B
T4,T5=low(eta)
for v in [E2,A,A1,T4,T5]:assert abs(v.imag)<iv.mpf('1e-57')
print('E2',E2.real);print('fourth',A.real);print('detuning slope',B);print('eta',eta)
print('fourth tuned',T4.real);print('fifth',T5.real)
Gamma=2*iv.sqrt(4*t[3]**2-U**2)*T5.real**2/(4*t[3]**2)
print('Gamma',Gamma)
assert A.real>iv.mpf('8.746') and A.real<iv.mpf('8.747')
assert B>iv.mpf('-10.429') and B<iv.mpf('-10.428')
assert eta>iv.mpf('.83867') and eta<iv.mpf('.83868')
assert 0 in T4.real and abs(T4.real)<iv.mpf('1e-70')
assert T5.real>iv.mpf('.59258') and T5.real<iv.mpf('.59259')
assert Gamma>iv.mpf('.14094') and Gamma<iv.mpf('.14096')
N=24;L=48
phases={l:z**l for l in range(-L,L+1)}
opens=[j for j in t if j and U<2*abs(t[j])]
assert [j for j in opens if 0<j<=5]==[2,3]
assert all(not (0 in U-2*abs(tj)) for tj in t.values())
num=0
for j in opens:
    ck=U/(2*t[j]); sk=iv.sqrt(1-ck*ck)
    for jj in opens:
        for l,powz in phases.items():
            if j==jj and l==0:continue
            for sign in [-1,1]:
                dif=2*t[jj]*(ck*powz.real-sign*sk*powz.imag)-U
                assert abs(dif)>iv.mpf('1e-7'),(j,jj,l,sign,dif)
                num+=1
print(num,'free shell exclusions and exact detuning width pass')
