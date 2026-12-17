from fractions import Fraction as F
import mpmath as m
import numpy as np
m.mp.dps=40
for U in map(m.mpf,['3.05','3.9']):
    for T in map(m.mpf,['.03','2.9','3.99','4']):
        f=lambda z: T*T*m.sin(z)**2/(m.pi*(U*U+T*T*m.sin(z)**2)*((4-T)+2*T*m.sin(z/2)**2)) if z else m.mpf(0)
        assert m.quad(f,[0,m.pi/2,m.pi])<16/(m.pi*U*U)
N=241
rr=np.arange(N)-(N//2); R=np.diag(rr)
s=np.diag(np.ones(N-1),1); P0=np.zeros((N,N));P0[N//2,N//2]=1
for K in [0,.08,.5,2.9,np.pi]:
    U=3.98;c=np.cos(K/2); Gf=-2*c*(s+s.T)
    H=Gf+U*P0; val,V=np.linalg.eigh(H)
    psi=V[:,-1]; P=np.outer(psi,psi); Q=np.eye(N)-P
    Vr=Q@(H@R-R@H)@Q
    for v,E in zip(V[:,:-1].T[::21],val[:-1:21]):
        if E<4:
            assert np.linalg.norm(Vr@v)**2 <= 8*(1+16/(np.pi*U))*(4-E)+1e-10
            assert abs(v[N//2])**2 <= 16/(np.pi*U*U)*(4-E)+1e-10
    assert abs(psi@(H@R-R@H)@psi)<1e-10
# Taylor cos upper at pi/(4b) gives 4(1-cos(...))b² > .7+.5 for b>=3.
p0=F(3141,1000); p1=F(22,7)
assert p0*p0/8-p1**4/(6*4**4*3**2)-F(1,2)>F(7,10)
assert F(-4)+2*F(5,2)-1==0
print('Eight contact integrals, relative velocity compressions, and b^(5/2) gap scales pass')
