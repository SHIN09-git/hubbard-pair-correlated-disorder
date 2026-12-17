from fractions import Fraction as F
import numpy as np
from scipy.sparse import csr_matrix, block_diag, diags, bmat
from scipy.sparse.linalg import eigsh
a=(np.sqrt(5)-1)/2;Q=2*np.pi*a
for n in range(1,5000):
    m=round(n*a);r=round(n*a-.5)*2+1
    assert m*m+n*m-n*n!=0 and r*r+2*n*r-4*n*n!=0
    assert abs(n*a-m)>=1/(3*n) and abs(n*a-r/2)>=1/(12*n)
assert F(1,32)-F(1,2*32**2)>F(1,40)
assert F(16,12)*(F(1,4)-F(22,7)**2/F(16*32**2))>F(1,40)
assert F(1,6)-F(1,64)>F(1,8) and F(2,3)-F(1,64)>F(1,2)
U=4-1/(2*480**2); K=np.pi-.001
L=71; r=np.arange(L)-L//2; V=diags(np.cos(Q*r/2),0)
J=diags(U*(r==0),0)
for N in [1,2,3]:
    Hs=[diags([-2*np.cos((K+n*Q)/2)]*2,[-1,1],shape=(L,L))+J for n in range(-N,N+1)]
    E0=np.sqrt(U*U+16*np.cos(K/2)**2)
    old=None
    for W in [.02,.01]:
        B=[[None]*(2*N+1) for i in range(2*N+1)]
        for i,H in enumerate(Hs):
            B[i][i]=H
            if i:B[i-1][i]=B[i][i-1]=W*V
        H=bmat(B,format='csc')
        ev,psi=eigsh(H,k=1,sigma=E0+.00001)
        u=psi[:,0];assert np.linalg.norm(u[N*L:(N+1)*L])>.997
        end=np.linalg.norm(np.r_[u[:L],u[-L:]])
        if old is not None:assert .85 < old/end/2**N <1.15
        old=end
print('Golden inhomogeneous arithmetic and six actual relative-motion boundary checks pass')
