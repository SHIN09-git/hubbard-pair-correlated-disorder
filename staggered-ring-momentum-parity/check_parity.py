import numpy as np
import sympy as S
a,c,x,E,w=S.symbols("a c x E w")
assert S.expand((E*E-4*(1+c*x))**2-4*w*w*E*E-16*(c+x)**2).coeff(x,2)==16*c*c-16
def exact(L,W,j,xi,z):
    K=np.pi*j/L;F=np.sqrt(W*W+4);M=2*F;U=4*(W*W+2)/F+xi*W**4
    e=M+W**4*z;k=np.pi*np.arange(L)/L
    x=np.cos(2*k-K);c=np.cos(K)
    D=(e*e-4*(1+c*x))**2-4*W*W*e*e-16*(c+x)**2
    d=np.mean(e*(e*e-4*(1+c*x))/D)
    w0=np.mean(2*W*e*e/D);m=np.mean(4*e*(c+x)/D)
    B=np.array([[d+w0,m],[m,d-w0]])
    n=np.array([1.,-1.])/np.sqrt(2)
    return W**4*n@np.linalg.inv(np.linalg.inv(B)-U*np.eye(2))@n
for l in [1.2,2.1]:
    for j in [0,1,2]:
        v=complex(-.3,.7);xi=.1;lam=np.pi*j/l
        a=np.sqrt((v+lam*lam/2)/2);s=np.tanh(l*a)
        want=1/(v-xi-lam*lam/2+a*(1/s if j%2 else s))
        x=abs(exact(300,np.sqrt(l/300),j,xi,v)-want)
        y=abs(exact(1200,np.sqrt(l/1200),j,xi,v)-want)
        assert y<.40*x and y<.025,(l,j,x,y)
z,l=S.symbols("z l")
assert S.series(z*S.tanh(l*z),z,0,4).removeO()==l*z*z
assert S.series(z*S.coth(l*z),z,0,4).removeO()==1/l+l*z*z/3
print("Arbitrary total momentum matrix, six separate parity-scaled resolvents and edge residues pass")
