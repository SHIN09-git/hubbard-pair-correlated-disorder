from mpmath import iv as m
m.dps=65
q=m.pi*(m.sqrt(5)-1)/2;U=m.mpf(98)/25
N=16; L=32
t={j:2*m.sin(j*q) for j in range(-N,N+1)}
op=[j for j,x in t.items() if U<2*abs(x)]
assert min(abs(j) for j in op)==4 and 9 in op
cs={l:m.cos(l*q) for l in range(-L,L+1)}
ss={l:m.sin(l*q) for l in range(-L,L+1)}
for j in op:
    c=U/(2*t[j]);s=m.sqrt(1-c*c)
    for j1 in op:
        for l in cs:
            if j1==j and l==0:continue
            for sig in [-1,1]:
                assert not (0 in 2*t[j1]*(c*cs[l]-sig*s*ss[l])-U)
D=m.sqrt(U*U-4*t[1]**2);rho=2*t[1]/(U+D)
z=m.exp(m.j*q); g=[(1/(D-U),rho)]
for h in [t[2],t[3]]:
    D=m.sqrt(U*U-4*h*h);rho=2*h/(U+D); a=[];C=m.mpc(0,0)
    for coef,k in g:
        for w in [k*z,k/z]:
            A=1/(U-h*(w+1/w)); a.append((coef*A/2,w));C+=coef/2*(-1/(2*h)-A*w)/rho
    a.append((C,rho));g=a
c=U/(2*t[4]);F=lambda w:1-2*w*w/(1-2*c*w+w*w)
T=sum((coef/2*(F(k*z)+F(k/z)) for coef,k in g),m.mpc(0,0))
assert 0 in T.imag and abs(T.real)>m.mpf('1e-5')
gamma=2*m.sqrt(4*t[4]**2-U**2)*T.real**2/(4*t[4]**2)
for n in range(1,15):
    N=4*n;L=2*N
    for i in range(-N,N+1):
        for j in range(-N,N+1):
            assert abs(i-j)+abs(j)>=abs(i) and abs(i-j)<=L
    assert N+1-4*n>0 and L+1-2*n>0
print('No-barrier example, finite-shift nonresonance, and width pass:',gamma)
