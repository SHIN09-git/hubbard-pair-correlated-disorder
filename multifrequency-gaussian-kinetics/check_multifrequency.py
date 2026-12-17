from mpmath import iv as w, mp as m
w.dps=42;m.dps=45
q1=w.pi*(w.sqrt(5)-1)/2;q2=w.pi*w.sqrt(2)/8; U=w.mpf(77)/20
N=8;L=16
I=[(i,j) for i in range(-N,N+1) for j in range(-N,N+1) if abs(i)+abs(j)<=N]
T={k:2*w.sin(k[0]*q1+k[1]*q2) for k in I}
op=[]
for j,x in T.items():
    assert not (0 in U-2*abs(x))
    if U<2*abs(x):op.append(j)
assert set(j for j in op if abs(j[0])+abs(j[1])<=2)=={(1,-1),(-1,1)}
ms=[(i,j) for i in range(-L,L+1) for j in range(-L,L+1) if abs(i)+abs(j)<=L]
tr=[(l,w.cos(l[0]*q1+l[1]*q2),w.sin(l[0]*q1+l[1]*q2)) for l in ms]
# Changing sign of the shell root is equivalent to l -> -l.
for j in op:
    c=U/(2*T[j]);s=w.sqrt(1-c*c)
    rot=[(l,c*c0-s*s0) for l,c0,s0 in tr]
    for k in op:
        for l,a in rot:
            if k==j and l==(0,0):continue
            assert abs(2*T[k]*a-U)>w.mpf('.0000011')
u=T[1,-1]; c=U/(2*u)
F=lambda z:1-2*z*z/(1-2*c*z+z*z)
amp=w.mpc(0,0)
for t,q in [(T[1,0],q2),(T[0,-1],q1)]:
    D=w.sqrt(U*U-4*t*t);rho=2*t/(U+D)
    amp+=(F(rho*w.exp(w.j*q))+F(rho*w.exp(-w.j*q)))/(2*(D-U))
assert abs(amp.real)>w.mpf('.00001') and 0 in amp.imag
gam=2*w.sqrt(4*u*u-U*U)*amp.real**2/(4*u*u)
print('Mixed width at unit amplitudes:',gam)
for v in map(m.mpf,['.01','1','70']):
    direct=m.quad(lambda x:m.exp(-x)/(1+v*x),[0,1,m.inf])
    assert abs(direct-m.exp(1/v)*m.e1(1/v)/v)<m.mpf('1e-41')
print('Two-mode finite shifted shells, coherent mixed amplitude and exact log integral pass')
