import numpy as np
def G(U,L,w,scale,z):
    E=U+scale*z;F=np.sqrt(4+w*w);D=E*E-4*F*F
    I=np.mean(1/(D+16*np.sin(np.pi*np.arange(L)/L)**2))
    return scale/(E-U-4*w*w/((1/I+4*w*w)/E-U))
for mod in range(3):
    U=2.;s=np.sqrt(16-U*U);phi=mod*np.pi/3;l=1.3
    for z in [.3+.7j,-1.1+.5j]:
        goal=1/(z-4/(-s*np.tan(phi-l*(z-2/U)/s)-U))
        a=abs(G(U,600+mod,np.sqrt(l/(600+mod)),l/(600+mod),z)-goal)
        b=abs(G(U,2400+mod,np.sqrt(l/(2400+mod)),l/(2400+mod),z)-goal)
        assert b<.4*a and b<.01,(mod,z,a,b)
for z in [.25+.8j,-.6+.55j]:
    U=2*np.sqrt(2);s=np.sqrt(16-U*U);goal=1/(z-s*s/(4*z))
    a=abs(G(U,255,1/255,255**-1.5,z)-goal)
    b=abs(G(U,1023,1/1023,1023**-1.5,z)-goal)
    assert b<.65*a and b<.06,(z,a,b)
print("Three in-band commensuration phases and two Rabi-scale contact probes verified")
