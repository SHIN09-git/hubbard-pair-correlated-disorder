import mpmath as m
m.mp.dps=55
for xi in [-1.,0.,1.]:
    for z in [m.mpc('.3','.7'),m.mpc('-1.1','.4'),m.mpc('1.7','.2')]:
        def get(w):
            w=m.mpf(w);o=w*w
            F=m.sqrt(4+o);M=2*F;U=4*(o+2)/F+xi*o*o
            E=M+o*o*z
            R=m.sqrt(E*E-M*M)*m.sqrt(E*E-4*o)
            return o*o/(E-U-4*o/((R+4*o)/E-U))
        target=1/(z-xi+m.sqrt(z/2))
        a=abs(get('.1')-target);b=abs(get('.05')-target)
        assert b<.28*a and b<m.mpf('.03')
    mass=m.quad(lambda u:m.sqrt(u/2)/(m.pi*((-u-xi)**2+u/2)),[0,1,m.inf])
    if xi>0:
        Y=((-1/m.sqrt(2)+m.sqrt(m.mpf('.5')+4*xi))/2)**2
        mass+=1/(1+1/(2*m.sqrt(2*Y)))
    assert abs(mass-1)<m.mpf('1e-25')
print("9 retarded threshold probes and all 3 spectral-mass cases verified")
