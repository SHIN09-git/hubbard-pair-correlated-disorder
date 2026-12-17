import mpmath as m
m.mp.dps=65
id=m.eye(2); sx=m.matrix([[0,1],[1,0]]); sz=m.matrix([[1,0],[0,-1]])
W=m.mpf('0.8'); F=m.sqrt(W*W+2); a=4/F**3; D=4/F
p=(1+W/F)/2;q=1-p;gp=m.matrix([p,q]);gm=m.matrix([p,-q])
G=lambda z:(gp*gp.T/m.sqrt(z)+gm*gm.T/m.sqrt(z+D))/m.sqrt(a)
def B(E,c):
    a0=-16*(1-c*c);b=-8*c*E**2
    d=(E*E-4)**2-(2*W*E)**2-16*c*c
    rr=m.polyroots([a0,b,d],maxsteps=250)
    s0=s1=m.mpc(0)
    for x,y in (rr,rr[::-1]):
        I=-1/(m.sqrt(x-1)*m.sqrt(x+1)*a0*(x-y))
        s0+=I;s1+=x*I
    return E*(((E*E-4)*s0-4*c*s1)*id+2*W*E*s0*sz+4*(c*s0+s1)*sx)
def eig(A,i):
    vals, V=m.eigsy(A.apply(m.re))
    return vals[i],V[:,i]
def solve(fun):
    hi=m.mpf(100);lo=m.mpf('1e-5')
    assert fun(lo)>0>fun(hi)
    for i in range(145):
        z=(hi+lo)/2
        if fun(z)>0:lo=z
        else:hi=z
    return (lo+hi)/2
for r,i in [(m.mpf(3),1),(m.mpf(10),0)]:
    zeta=solve(lambda z:eig(G(z),i)[0]-1/r)
    _,eta=eig(G(zeta),i)
    w=-1/(r*r*(eta.T*m.diff(G,zeta)*eta)[0])
    mass=m.mpf(0)
    for g,d in [(gp,0),(gm,D)]:
        mass+=w*r*r*(eta.T*g)[0]**2/(2*m.sqrt(a)*(zeta+d)**m.mpf('1.5'))
    assert abs(mass-1)<m.mpf('1e-40')
    for c in map(m.mpf,['.0001','.000001']):
        M=2*m.sqrt(W*W+2+2*c); U=r*m.sqrt(c)
        z0=solve(lambda z:eig(B(M+c*z,c),i)[0]-1/U)
        E0=M+c*z0;_,v=eig(B(E0,c),i)
        Pnorm=-1/(U*U*(v.T*m.diff(lambda x:B(x,c),E0)*v)[0])
        for u in [0,2,12]:
            for z in [m.mpc(.3,1),m.mpc(-1,1.5)]:
                delta=u-r; E=M+c*z; B0=B(E,c); g=G(z)
                pred=1/(z-zeta)+w*(delta+delta**2*(eta.T*g*(id-u*g)**-1*eta)[0])/(z-zeta)**2
                obs=1/(z-z0)+Pnorm/m.sqrt(c)*(delta+delta**2*m.sqrt(c)*(v.T*B0*(id-u*m.sqrt(c)*B0)**-1*v)[0])/(z-z0)**2
                assert abs(obs-pred)<8*c,(c,u,z,abs(obs-pred))
print('24 finite-parameter quench resolvents and both full-release mass checks pass')
