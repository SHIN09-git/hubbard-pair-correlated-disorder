import sympy as S
import mpmath as m
m.mp.dps=85
x,k,l=S.symbols('x k l')
manual=1/(x*x-k*k)+2*k*((l-k)+(l-k)**2/(x-l))/(x*x-k*k)**2
assert S.cancel(manual-(x+2*k-l)/((x-l)*(x+k)**2))==0
for l0 in [-2,0,4]:
    k0=m.mpf('2.5')
    mass=m.quad(lambda y: 4*k0*(l0-k0)**2*y*y/(m.pi*(y*y+l0*l0)*(y*y+k0*k0)**2),[0,1,m.inf])
    assert abs(mass+(4*k0*l0/(k0+l0)**2 if l0>0 else 0)-1)<m.mpf('1e-75')
Id=m.eye(2);sx=m.matrix([[0,1],[1,0]]);sz=m.matrix([[1,0],[0,-1]])
def contact(E,c,W):
    a=-16*(1-c*c); b=-8*c*E**2
    d=(E*E-4)**2-(2*W*E)**2-16*c*c
    rr=m.polyroots([a,b,d],maxsteps=250); s0=s1=m.mpc(0)
    for x,y in (rr,rr[::-1]):
        d=-1/(m.sqrt(x-1)*m.sqrt(x+1)*a*(x-y))
        s0+=d;s1+=x*d
    return E*(((E*E-4)*s0-4*c*s1)*Id+2*W*E*s0*sz+4*(c*s0+s1)*sx)
c=m.mpf('1e-6')
for W in map(m.mpf,['.7','1.2']):
    b=W*W;F=m.sqrt(b+2);s0=-2*b*(b+3);L=(b+1)/(2*b*F**m.mpf('2.5'))
    M=2*m.sqrt(b+2+2*c);F0=M/2;U=lambda s:m.sqrt(c)*(4*(b+1)+s*c)
    n=m.matrix([(1-W/F0)/2,-(1+W/F0)/2]);n/=m.norm(n)
    for s in [s0-2,s0,s0+3]:
        z=m.mpc(.3,.9);B=contact(M+c**3*z,c,W); U1=U(s)
        out=(Id/U1-B)**-1/U1**2-Id/U1
        assert abs(c**m.mpf('1.5')*(n.T*out*n)[0]-L/(m.sqrt(z)-L*(s-s0)))<m.mpf('1e-4')
    s=s0+4;k=L*(s-s0);Uit=U(s)
    def eig(E):
        ds,V=m.eigsy(contact(E,c,W).apply(m.re))
        return ds[0], V[:,0]
    lo=k**2*.95;hi=k**2*1.05
    assert eig(M+c**3*lo)[0]>1/Uit>eig(M+c**3*hi)[0]
    for _ in range(160):
        zz=(lo+hi)/2
        if eig(M+c**3*zz)[0]>1/Uit:lo=zz
        else:hi=zz
    zz=(lo+hi)/2; E0=M+c**3*zz;_,v=eig(E0)
    weight=-1/(Uit**2*(v.T*m.diff(lambda E:contact(E,c,W),E0)*v)[0])
    for s in [s0,s0+2]:
        u=U(s);l=L*(s-s0)
        for z in [m.mpc(.4,1),m.mpc(-1,1)]:
            B=contact(M+c**3*z,c,W); dU=u-Uit
            R=(Id/u-B)**-1/u**2-Id/u
            val=1/(z-zz)+weight/c**3*(dU+dU**2*(v.T*R*v)[0])/(z-zz)**2
            assert abs(val-(m.sqrt(z)+2*k-l)/((m.sqrt(z)-l)*(m.sqrt(z)+k)**2))<m.mpf('1e-4')
print('Exact scalar reduction, 3 masses, 6 complex contacts and 8 true shallow-mode quench probes pass')
