import mpmath as m
m.mp.dps=60
for W in map(m.mpf,['.125','.22']):
    b=W*W;F=m.sqrt(b+2);D=4/F;a=4/F**3;h=W*F/(b+1)
    v=(1/h-1+m.sqrt((1/h-1)**2-4))/2
    z=D/(v*v-1)
    p=(1+W/F)/2;q=1-p;gp=m.matrix([p,q]);gm=m.matrix([p,-q])
    L=[z,z+D]
    T=lambda z:(gp*gp.T/m.sqrt(z)+gm*gm.T/m.sqrt(z+D))/m.sqrt(a)
    ls,V=m.eigsy(T(z));n=V[:,0];r=1/ls[0]
    C=[-(n.T*g)[0]**2/(m.pi*m.sqrt(a)*(n.T*m.diff(T,z)*n)[0]) for g in [gp,gm]]
    A=[m.sqrt(m.pi)*k/l**2 for k,l in zip(C,L)]
    assert abs(A[0]/A[1]-1)<m.mpf('1e-55')
    assert r>4*(b+1)
    C3=A[0]**2*(1/L[0]-1/L[1])**2
    def amplitude(t):
        def kernel(l):
            return m.sqrt(m.pi)/l**2*m.quad(lambda y:y*m.exp(-y)/m.sqrt(y/l-1j*t),[0,1,m.inf])
        return sum(k*kernel(l)*m.exp(1j*t*D*j) for j,(k,l) in enumerate(zip(C,L)))
    t=m.pi*(2*10**6+1)/D
    assert abs(t**3*abs(amplitude(t))**2/C3-1)<m.mpf('1e-7')
    t=2*m.pi*10**6/D
    assert abs(t*abs(amplitude(t))**2/(4*A[0]**2)-1)<m.mpf('1e-7')
print('Two distinct release preparations pass matched amplitude and alternating power-law checks')
