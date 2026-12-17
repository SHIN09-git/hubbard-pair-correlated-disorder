import mpmath as m
m.mp.dps=90
Id=m.eye(2);sx=m.matrix([[0,1],[1,0]]);sz=m.matrix([[1,0],[0,-1]])
def contact(E,c,W):
    a=-16*(1-c*c); b=-8*c*E**2
    d=(E*E-4)**2-(2*W*E)**2-16*c*c
    rr=m.polyroots([a,b,d],maxsteps=250); s0=s1=m.mpc(0)
    for x,y in (rr,rr[::-1]):
        d=-1/(m.sqrt(x-1)*m.sqrt(x+1)*a*(x-y))
        s0+=d;s1+=x*d
    return E*(((E*E-4)*s0-4*c*s1)*Id+2*W*E*s0*sz+4*(c*s0+s1)*sx)
F=m.sqrt(2); rho=2/F
c=m.mpf('1e-6')
for beta in map(m.mpf,['0','.35','1.1']):
    W=m.sqrt(c*beta) if beta else c
    b=W*W; M=2*m.sqrt(b+2+2*c); g=32*beta/F**m.mpf('4.5')
    Uc=4*m.sqrt(c)*(b+1+c)/m.sqrt(c*b+(1+c)**2)
    U=lambda s:Uc+s*c**m.mpf('2.5')
    s=m.mpf(3); xi=rho*s; k=(-g+m.sqrt(g*g+4*xi))/2; Ut=U(s)
    def eig(E):
        ds,V=m.eigsy(contact(E,c,W).apply(m.re));return ds[0], V[:,0]
    lo=k*k*.98;hi=k*k*1.02
    assert eig(M+c**3*lo)[0]>1/Ut>eig(M+c**3*hi)[0]
    for _ in range(160):
        z0=(lo+hi)/2
        if eig(M+c**3*z0)[0]>1/Ut:lo=z0
        else:hi=z0
    z0=(lo+hi)/2; E0=M+c**3*z0;_,v=eig(E0)
    weight=-1/(Ut**2*(v.T*m.diff(lambda E:contact(E,c,W),E0)*v)[0])
    Z=1/(1+g/(2*k))
    for target in [-2,0,2]:
        xs=rho*target; diff=xs-xi; u=U(target);dU=u-Ut
        for z in [m.mpc(.35,.9),m.mpc(-1,1.2)]:
            B=contact(M+c**3*z,c,W)
            R=(Id/u-B)**-1/u**2-Id/u
            actual=1/(z-z0)+weight/c**3*(dU+dU**2*(v.T*R*v)[0])/(z-z0)**2
            expected=1/(z-k*k)+Z*(diff+diff**2/(z+g*m.sqrt(z)-xs))/(z-k*k)**2
            assert abs(actual-expected)<m.mpf('1e-4'),(beta,target,z,abs(actual-expected))
print('18 exact joint-scale quench probes pass, including beta=0 with a negative limiting atom')
