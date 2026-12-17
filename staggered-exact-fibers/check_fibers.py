import sympy as S
import numpy as np
E,W,x,u,v=S.symbols('E W x u v',real=True)
M=S.Matrix([[E-2*W,x,0],[x,E,x],[0,x,E+2*W]])
assert S.factor(M.det()-E*(E**2-4*W**2-2*x*x))==0
Q=S.Matrix([[E-2*W,v,u,0],[v,E,0,u],[u,0,E,v],[0,u,v,E+2*W]])
ik=[0,3];jr=[1,2]
R=Q.extract(ik,ik)-Q.extract(ik,jr)*Q.extract(jr,jr).inv()*Q.extract(jr,ik)
assert S.simplify(R[0,0]-(E**2-2*W*E-u*u-v*v)/E)==0
assert S.simplify(R[0,1]+2*u*v/E)==0
# Independent contact resolvent integration from 4x4 free tensor sums.
q=(np.arange(8192)+.5)*np.pi/8192-np.pi/2
np.set_printoptions(precision=14)
for Wv in [.3,1.,2.5]:
    def h(k):
        return np.array([[Wv,-2*np.cos(k)],[-2*np.cos(k),-Wv]])
    for K in [0.,np.pi/2]:
        F=np.sqrt(Wv*Wv+(4 if K==0 else 2))
        e=2*F+.21
        num=np.zeros((2,2))
        for k in q:
            free=np.kron(h(k),np.eye(2))+np.kron(np.eye(2),h(K-k))
            nr=np.linalg.inv(e*np.eye(4)-free)
            num+=nr[np.ix_([0,3],[0,3])]/len(q)
        if K==0:
            d=e*e-4*F*F;i=1/np.sqrt(d*(d+16));j=((d+16)*i-1)/2
            exact=i*np.diag([e+2*Wv,e-2*Wv])+j/e*np.array([[-1,1],[1,-1]])
        else:
            X=(e*e-4)**2-4*Wv*Wv*e*e
            exact=e*np.diag([e*e+2*Wv*e-4,e*e-2*Wv*e-4])/np.sqrt(X*(X-16))
        assert np.max(np.abs(num-exact))<2e-12
print("Exact contact Schur identities and six independent tensor-resolvent integrations pass")
