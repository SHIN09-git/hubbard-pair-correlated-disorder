import numpy as np
from scipy.optimize import brentq
k=(np.arange(1<<16)+.5)*np.pi/(1<<16)-np.pi/2
for W in (.55, 1.4):
    F=np.sqrt(W*W+2); a=4/F**3; D=4/F
    u0=4*(W*W+1); p=(1+W/F)/2; q=1-p
    A=np.outer([p,q],[p,q]); B=np.outer([p,-q],[p,-q])
    G=lambda z:(A/np.sqrt(z)+B/np.sqrt(z+D))/np.sqrt(a)
    J=lambda z:-(A/z**1.5+B/(z+D)**1.5)/(2*np.sqrt(a))
    def contact(c,z):
        K=np.arccos(c)
        t1=2*np.cos(k); t2=2*np.cos(K-k)
        def eig(t):
            f=np.hypot(W,t)
            aa=np.sqrt((1+W/f)/2)
            bb=np.sign(t)*np.sqrt((1-W/f)/2)
            return ((f,aa,bb),(-f,-bb,aa))
        E=2*np.sqrt(W*W+2+2*c)+c*z
        out=np.zeros((2,2)); der=np.zeros((2,2))
        for f,aa,bb in eig(t1):
            for e,cc,dd in eig(t2):
                aa_cc=aa*cc;bb_dd=bb*dd
                v=np.array([[aa_cc**2,aa_cc*bb_dd],[aa_cc*bb_dd,bb_dd**2]])
                den=E-f-e
                out+=np.mean(v/den,axis=2)
                der-=np.mean(v/den**2,axis=2)
        return out*np.sqrt(c),der*c**1.5
    for z in (.6,2.2):
        last=None
        for c in (1e-4,1e-6):
            m,j=contact(c,z)
            err=max(np.linalg.norm(m-G(z)),np.linalg.norm(j-J(z)))
            if last is not None: assert err < last/8 and err < 0.002,(W,z,err,last)
            last=err
    det=(2*p*q)**2
    assert abs(det/(p*p+q*q)/np.sqrt(a*D)-1/u0)<1e-15
    roots=[brentq(lambda z:np.linalg.eigvalsh(G(z))[i]-1/(2*u0),1e-5,1e5) for i in (1,0)]
    assert roots[0]>roots[1]>0
    assert np.linalg.eigvalsh(G(1e-5))[0]<1/(.9*u0)
print('Eight independent two-band tensor contact probes, derivative scaling, and threshold root tests pass')
