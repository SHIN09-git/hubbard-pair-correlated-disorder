import numpy as np
from scipy.linalg import solve_banded
w=1.2
err=[]
for a,b in [(8,13),(34,55),(55,89)]:
    Q=2*np.pi*a/b;W=w/b; ix=np.arange(b)
    V=np.zeros((b,b),complex)
    V[ix,(ix+1)%b]=W/2*np.exp(.29j)
    V[(ix+1)%b,ix]=W/2*np.exp(-.29j)
    def top(p):
        H=V.copy();H[ix,ix]=-2*np.cos(p+ix*Q)
        return np.linalg.eigvalsh(H)[-1]
    p0=np.pi-np.pi/(2*b)
    best=max(top(p0+x)+top(p0-x) for x in np.linspace(-np.pi/b,np.pi/b,33))
    M=4*np.cos(np.pi/(2*b))
    sf=1/(2*(1-np.cos(Q)))
    err.append(abs((best-M)/W**2-sf))
    U=4-1/(2*b*b);T=4*abs(np.sin(Q/2))
    # E-H0 with hopping -T/2 and an on-site U at r=0.
    N=601; z=np.zeros((3,N));z[1]=U;z[1,N//2]=0;z[0,1:]=z[2,:-1]=T/2
    e=np.zeros(N);e[N//2]=1
    actual=2*solve_banded((1,1),z,e)[N//2]
    expected=2/(np.sqrt(U*U-T*T)-U)
    assert abs(actual-expected)<1e-11
assert err[-1]<.008 and err[-1]<err[0]
Q=2*np.pi*(np.sqrt(5)-1)/2
wc=np.sqrt((np.pi**2-1)/(1/(1-np.cos(Q))+1/(1-abs(np.cos(Q/2)))))
assert 2<wc<2.1
print('Three unfitted one-body band sums, direct virtual resolvents and gap coefficient checks pass')
