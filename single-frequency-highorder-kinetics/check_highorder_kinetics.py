from mpmath import iv as m
m.dps=65
q=8*m.pi/13;U=5*m.pi/4;t=[2*m.sin(j*q) for j in range(1,5)]
for x in t[:-1]:assert 2*abs(x)<U
assert U<2*abs(t[3])
D=m.sqrt(U*U-4*t[0]**2);rho=2*t[0]/(U+D)
atoms=[(1/(D-U),rho)]
z=m.exp(m.j*q)
for h in t[1:3]:
    D=m.sqrt(U*U-4*h*h);rho=2*h/(U+D)
    aa=[]; C=m.mpc(0,0)
    for coef,k in atoms:
        for w in [k*z,k/z]:
            A=1/(U-h*(w+1/w))
            aa.append((coef*A/2,w))
            C+=coef/2*(-1/(2*h)-A*w)/rho
    aa.append((C,rho));atoms=aa
c=U/(2*t[3])
out=m.mpc(0,0)
for coef,k in atoms:
    for w in [k*z,k/z]:
        out+=coef/2*(1-2*w*w/(1-2*c*w+w*w))
assert 0 in out.imag
assert abs(out.real)>m.mpf('1e-5')
G=2*m.sqrt(4*t[3]**2-U*U)*out.real**2/(4*t[3]**2)
assert G>m.mpf('1e-10')
print('T4',out.real)
print('Gamma',G)
print('Exact closed-step exponentials and rigorous n=4 width sign pass')
