import numpy as np
import sympy as S
def finite(L,w,xi,z):
    F=np.sqrt(w*w+4);M=2*F;U=4*(w*w+2)/F+xi*w**4;E=M+w**4*z
    Du=E*E-M*M
    I=np.mean(1/(Du+16*np.sin(np.pi*np.arange(L)/L)**2))
    zet=2*np.arcsinh(np.sqrt(Du/16))
    R=8*np.sinh(zet)*np.tanh(L*zet/2)
    assert abs(R*I-1)<1e-10
    return w**4/(E-U-4*w*w/((R+4*w*w)/E-U))
for l in [.25,1.2,4.]:
    for xi in [-.6,0.,.9]:
        for z in [.3+.7j,-1.4+.4j]:
            a,b=100,400
            x=finite(a,np.sqrt(l/a),xi,z); y=finite(b,np.sqrt(l/b),xi,z)
            z0=np.sqrt(z/2);goal=1/(z-xi+z0*np.tanh(l*z0))
            assert abs(y-goal)<.35*abs(x-goal) and abs(y-goal)<.02
w,l=S.symbols('w l',positive=True)
assert S.limit(w*S.tanh(l*w)/w**2,w,0)==l
print("18 finite-ring resolvents, Poisson identity and top atom normalization pass")
