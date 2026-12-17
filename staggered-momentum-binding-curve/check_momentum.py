import sympy as S
import numpy as np
c,x,w,F=S.symbols('c x w F',real=True)
wp=(1+w/F)/2;wm=(1-w/F)/2
nn=S.Matrix([wm,-wp])
V=S.Matrix([[4*F**2-4*(1+c*x)+4*w*F,4*(c+x)],
            [4*(c+x),4*F**2-4*(1+c*x)-4*w*F]])
want=4*(1-x)*S.Matrix([c*wm+wp,-c*wp-wm])
for item in V*nn-want:
    assert S.rem(S.cancel(item).as_numer_denom()[0],F**2-w*w-2-2*c,F)==0
# Independent numerical integration on the even relative Hilbert space: the contact
# entries are unaffected by working before exchange projection.
k=(np.arange(1<<17)+.5)*np.pi/(1<<17)-np.pi/2
for W in [.6,1.2]:
    for K in [.2,.9,1.4]:
        c=np.cos(K);F=np.sqrt(W*W+2*(1+c));E=2*F+1e-8
        z=W*W*c+(1+c)**2;b2=np.sqrt(z)/(4*np.sqrt(c)*(W*W+1+c))
        t1=2*np.cos(k);t2=2*np.cos(K-k)
        a=E-2*W-(t1*t1+t2*t2)/E
        d=E+2*W-(t1*t1+t2*t2)/E
        s=-2*t1*t2/E;b=a*d-s*s
        M=np.array([[np.mean(d/b),np.mean(-s/b)],[np.mean(-s/b),np.mean(a/b)]])
        assert abs(np.linalg.eigvalsh(M)[0]-b2)<3e-5
print("Six independent arbitrary-K near-edge contact tests and canceled-numerator identity pass")
