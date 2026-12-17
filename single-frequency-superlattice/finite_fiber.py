"""Independent finite-relative-coordinate comparison; no infinite-size extrapolation."""
import numpy as np
from scipy.linalg import eigh, norm
b,m,U,W,phi,R=9,1,3.97,0.0002,0.37,36
Q=2*np.pi*m/b
r=np.arange(R+1)
M=4*np.cos(np.pi/(2*b))
g=U-M
assert g>4*W
z=(R+1)*b
H0=np.zeros((z,z),dtype=np.complex128)
V=H0.copy()
node=lambda j,l:j*(R+1)+l
for j in range(b):
    K=np.pi+j*Q
    hopping=-2*np.cos(K/2)
    for l in range(R):
        a,c=node(j,l),node(j,l+1)
        H0[a,c]=H0[c,a]=hopping*(np.sqrt(2) if l==0 else 1)
    H0[node(j,0),node(j,0)]=U
    k=(j+1)%b
    for l in range(R+1):
        v=W*np.exp(1j*phi)*np.cos(Q*l/2)*((-1)**(m*l) if j==b-1 else 1)
        a,c=node(k,l),node(j,l)
        V[a,c]+=v;V[c,a]+=v.conjugate()
assert norm(V,2)<=2*W+1e-14
H=H0+V
e,P=eigh(H0);f,S=eigh(H)
cut=(M+U)/2
X=P[:,e>cut];Y=S[:,f>cut]
assert X.shape[1]==Y.shape[1]==b
d=norm(X@X.conj().T-Y@Y.conj().T,2)
bound=2*W/(g-4*W)
assert d<=bound+1e-12
state=X[:,0]
max_lost=0
for t in [0,1,10,60,300,1000]:
    evolved=S@(np.exp(-1j*f*t)*(S.conj().T@state))
    resid=evolved-X@(X.conj().T@evolved)
    max_lost=max(max_lost,norm(resid)**2)
assert max_lost<=(2*bound)**2+1e-14
print(f"finite half-line R={R} odd b={b}: top-rank={b}, projected gap cut={cut:.9f}")
print(f"||P-P0||={d:.8g}, rigorous comparison {bound:.8g}; sampled max loss={max_lost:.8g}, all-time bound={(2*bound)**2:.8g}")
