from fractions import Fraction as F
import numpy as np
alpha=(np.sqrt(5)-1)/2
assert alpha-.5>.1
assert F(9,2)-F(1,2)*(F(12,32)**2)>2
assert F(4,3)*(F(9,4)-F(22,7)**2*F(12,32)**2/16)>2
assert F(2,144)-F(1,200)>F(1,144)
assert F(1,200)*F(1,100)>F(1,240**2)
assert 480*F(1,1920)==F(1,4)
assert 2*(48*F(11,4))**2<2**16
for N in [4,17,101,503,4093]:
    rho=np.sort(abs((2*alpha*np.arange(1,N+1)+.5)%1-.5)/2)
    assert np.all(rho>=np.arange(1,N+1)/(48*N))
    assert np.sum(np.log(1/rho))<N*np.log(48*np.e)
# A real toy chain with locally huge r but small adjacent products.
N=12; W=.003
d=np.array([.0004 if i%2==0 else 8 for i in range(N)])
D=np.diag(d)+W*(np.eye(N,k=1)+np.eye(N,k=-1))
r=W/d
assert np.max(r)>1 and np.max(r[:-1]*r[1:])<1/8
q=np.zeros(N);q[0]=W
x=np.linalg.solve(D,q)
assert abs(x[-1]) <= np.prod(2*r)
A=np.diag(1/np.sqrt(d))
assert np.linalg.norm(A@(D-np.diag(d))@A,2)<1/4
print('Five denominator-product tests and weighted-chain bounds with individually large ratios pass')
