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

def mp(d):
    return {k:[zero()]+v for k,v in d.items()}
def vd(w,j):
    a=sm(w.get(j-1,nil),w.get(j+1,nil)); ans=nil
    for (i,k),vv in mp(a[1]).items():
        for l in [-1,1]:
            ans=sm(ans,(zero(),{(i,k+l):vv}),iv.mpc(0,iv.mpf('.5')*l))
    return ans
def lap(a):
    acc=nil
    for k,poly in a[1].items():
        w=root(k)
        accum=[sum(ck*comb(ell,i)*(w+(-1)**(ell-i)/w) for ell,ck in enumerate(poly) if ell>=i)
               for i in range(len(poly))]
        acc=sm(acc,(zero(),{k:accum}))
    if a[0]!=0:
        # A delta source enters neighboring |r|=1; avoid this case in
        # physical H'_j applications, where j=0 derivatives vanish.
        assert 0 in a[0].real and abs(a[0])<iv.mpf('1e-60'),a[0]
    return sm(acc,(2*at(a,1)-at(acc,0),{}))
psi={0:(iv.mpc(1),{})}
g1={j:solve(vs(psi,j),j)[0] for j in [-1,1]}
E2=at(vs(g1,0),0).real
def higher(eta,beta):
    def f2(a,j):
        val=sm(scale(a,-E2-eta),(at(a,0),{}),eta)
        return sm(val,lap(a),beta*2*j*(z**j).real) if j else val
    g2={j:solve(sm(vs(g1,j),f2(psi.get(j,nil),j)),j)[0] for j in [-2,0,2]}
    g3={j:solve(sm(sm(vs(g2,j),f2(g1.get(j,nil),j)),vd(psi,j),beta),j)[0] for j in [-3,-1,1,3]}
    def f4(j):return sm(sm(vs(g3,j),f2(g2.get(j,nil),j)),vd(g1,j),beta)
    E4=at(f4(0),0).real
    g4={j:solve(f4(j),j)[0] for j in [-4,-2,0,2,4]}
    def f5(j):
        u1=g1.get(j,nil)
        return sm(sm(sm(sm(vs(g4,j),f2(g3.get(j,nil),j)),vd(g2,j),beta),u1,-E4),lap(u1),-beta**2*j*j*t[j]/2)
    return solve(f4(2),2)[1].real,solve(f5(3),3)[1].real,f5,g4,f2,E4,g2,g3
A0,B0,*_=higher(0,0)
A1,B1,*_=higher(1,0)
A2,B2,*_=higher(0,1)
d1=A1-A0;d2=A2-A0;d3=B1-B0;d4=B2-B0
D=d1*d4-d2*d3
print('4 constants and slopes',A0,d1,d2)
print('5 constants and slopes',B0,d3,d4)
# Check linearity independently: B at nonzero controls should have
# no quadratic because u2 fixed, u3 affine, and h4 doesn't reach j=3.
A3,B3,*_=higher(2,3)
for err in [A3-A0-2*d1-3*d2,B3-B0-2*d3-3*d4]:
    assert 0 in err and abs(err)<iv.mpf('1e-60'),err
eta=(-A0*d4+d2*B0)/D
beta=(-d1*B0+d3*A0)/D
A,B,f5,g4,f2,E4,g2,g3=higher(eta,beta)
print('det',D);print('eta',eta);print('beta',beta)
print('tuned',A,B)
g5={j:solve(f5(j),j)[0] for j in [-5,-3,-1,1,3,5]}
def f6(j):
    u2=g2.get(j,nil)
    vpp=vs(g1,j)
    vpp=(zero(),{k:[zero(),zero()]+v for k,v in vpp[1].items()})
    ans=sm(sm(sm(vs(g5,j),f2(g4.get(j,nil),j)),vd(g3,j),beta),u2,-E4)
    ans=sm(ans,vpp,-beta**2/2)
    return sm(ans,lap(u2),-beta**2*j*j*t[j]/2)
gamma=0
for j in [2,6]:
    T=solve(f6(j),j)[1]
    print('T6 shell',j,T.real)
    gamma+=2*iv.sqrt(4*t[j]**2-U**2)*T.real**2/(4*t[j]**2)
print('Gamma6',gamma)
assert D>90 and D<91
assert eta>iv.mpf('1.01708') and eta<iv.mpf('1.01709')
assert beta>iv.mpf('.06854') and beta<iv.mpf('.06855')
assert 0 in A and abs(A)<iv.mpf('1e-70') and 0 in B and abs(B)<iv.mpf('1e-70')
assert gamma>iv.mpf('3.33863') and gamma<iv.mpf('3.33865')
T2extra=solve(f6(2),2)[1].real
T6=solve(f6(6),6)[1].real
floor=2*iv.sqrt(4*t[6]**2-U**2)*T6**2/(4*t[6]**2)
eta4=-T2extra/d1
print('eta fourth (minimal width)',eta4)
print('minimum Gamma6',floor)
assert T6<iv.mpf('-3.07431') and T6>iv.mpf('-3.07432')
assert floor>iv.mpf('2.96669') and floor<iv.mpf('2.96672')
opens=[j for j in t if j and U<2*abs(t[j])]
assert [j for j in opens if 0<j<=6]==[2,3,6]
assert all(not (0 in U-2*abs(tj)) for tj in t.values())
num=0
for j in opens:
    ck=U/(2*t[j]); sk=iv.sqrt(1-ck*ck)
    for jj in opens:
        for l in range(-48,49):
            if j==jj and l==0:continue
            powz=z**l
            for sign in [-1,1]:
                dif=2*t[jj]*(ck*powz.real-sign*sk*powz.imag)-U
                assert abs(dif)>iv.mpf('1e-7'),(j,jj,l,sign,dif)
                num+=1
print(num,'uniform local non-Bragg inequalities pass at central q')
