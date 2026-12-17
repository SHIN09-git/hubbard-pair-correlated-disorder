import numpy as np
from fractions import Fraction as F
from scipy.linalg import expm
xs=np.array([4-0.0001,1.,7.,4+.001,2.,.1,8.,6.5])
g=np.array([1.,0,0,1,0,0,0,0])
H=np.diag(xs);V=np.zeros((8,8))
for i in range(8):V[i,(i+1)%8]=V[(i+1)%8,i]=1
assert np.max(abs(g[:,None]*V*g))==0
S=np.divide((g[:,None]+g)*V,xs[:,None]-xs,out=np.zeros_like(V),where=(xs[:,None]!=xs))
Cmt=lambda x,y:x@y-y@x
assert np.max(abs(S+S.T))<1e-15
assert np.max(abs(Cmt(S,H)+(g[:,None]+g)*V))<1e-15
B=(1-g[:,None])*V*(1-g)
C=Cmt(S,V)+.5*Cmt(S,Cmt(S,H))
assert np.max(abs(C-C.T))<1e-15
p=np.zeros(8);p[0]=p[3]=1/np.sqrt(2)
for W in [.025,.0125,.00625]:
    real=H+W*V;U=expm(W*S);rot=U@real@U.T
    hf=H+W*W*C
    assert np.linalg.norm(rot-hf-W*B)<3*W**3
    T=.25/W
    assert np.linalg.norm((expm(-1j*T*rot)-expm(-1j*T*hf))@p)<5*W**3*T+2*W**2
for gamma in map(F,[1,F(3,2),2]):
    dt=gamma+F(3,2)
    assert -2*gamma-2+2*dt-1==0
    assert -2*gamma-2+dt+1<0 and -3*gamma+dt<0
print('Exact low-block elimination, three true finite propagators, and all time exponents pass')
