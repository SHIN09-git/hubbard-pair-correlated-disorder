from mpmath import iv as m
m.dps=75
q=m.pi*(m.sqrt(5)-1)/2;U=m.mpf(199)/50
t={j:2*m.sin(j*q) for j in range(-16,17)}
for j,x in t.items():
    if abs(j)==4:assert U<2*abs(x)
    else:assert U>2*abs(x)
for j in [-4,4]:
    c=U/(2*t[j]);s=m.sqrt(1-c*c)
    for j1 in [-4,4]:
        for l in range(-8,9):
            if j1==j and l==0:continue
            for sign in [-1,1]:
                e=2*t[j1]*(c*m.cos(l*q)-sign*s*m.sin(l*q))
                assert not (0 in e-U)
D=m.sqrt(U*U-4*t[1]**2);rho=2*t[1]/(U+D)
z=m.exp(m.j*q); g=[(1/(D-U),rho)]
for h in [t[2],t[3]]:
    D=m.sqrt(U*U-4*h*h);rho=2*h/(U+D)
    a=[];C=m.mpc(0,0)
    for coef,k in g:
        for w in [k*z,k/z]:
            A=1/(U-h*(w+1/w))
            a.append((coef*A/2,w))
            C+=coef/2*(-1/(2*h)-A*w)/rho
    a.append((C,rho));g=a
c=U/(2*t[4]); F=lambda w:1-2*w*w/(1-2*c*w+w*w)
T=sum((coef/2*(F(k*z)+F(k/z)) for coef,k in g),m.mpc(0,0))
assert 0 in T.imag and abs(T.real)>m.mpf('1e-5')
Gamma=2*m.sqrt(4*t[4]**2-U**2)*T.real**2/(4*t[4]**2)
print('T4',T.real)
print('Gamma',Gamma)
print('33 channels, 132 on-shell move checks, and exact finite width expression pass')
