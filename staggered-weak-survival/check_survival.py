import sympy as S
import numpy as np
E,W,R=S.symbols('E W R',nonzero=True)
I=1/R
J=((E**2-4*W**2)*I-1)/2
B=S.Matrix([[E*I,2*W*I],[2*W*I,E*I-2*J/E]])
assert S.simplify(B.det()-I)==0
direct=S.Matrix([[(R+4*W**2)/E,-2*W],[-2*W,E]])
assert all(S.simplify(x)==0 for x in B.inv()-direct)
for U in [0.7,2.3,3.8]:
    def err(w):
        F=np.sqrt(w*w+4)
        out=0.
        for z in [1j,-.5+.3j,1.6+.7j]:
            e=U+w*w*z;r=np.sqrt(e*e-4*F*F)*np.sqrt(e*e-4*w*w)
            got=w*w/(e-U-4*w*w/(r/e+4*w*w/e-U))
            want=1/(z+(U+1j*np.sqrt(16-U*U))/4)
            out=max(out,abs(got-want))
        return out
    a,b=err(.05),err(.025)
    assert b<.30*a and b<.005
print("Exact inverse contact matrix; 9 retarded probes converge at tested W² scaling")
