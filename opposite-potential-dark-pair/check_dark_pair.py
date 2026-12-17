from mpmath import iv
import mpmath as m
iv.dps=75
N=8;L=16
a=iv.mpf('.5')+iv.sqrt(2)/1000;q=iv.pi*a
t={j:2*iv.sin(j*q) for j in range(-N,N+1)}
U=(4*t[1]+2*abs(t[3]))/3
assert 2*t[1]-U>iv.mpf('1e-4')
for j in t:
    if j in (-1,0,1):continue
    assert U-2*abs(t[j])>iv.mpf('1e-4')
    assert iv.sqrt(U*U+4*t[j]**2)-U>iv.mpf('1e-5')
count=0
for j in [-1,1]:
    co=U/(2*t[j]);si=iv.sqrt(1-co*co)
    for jj in [-1,1]:
        for l in range(-L,L+1):
            if j==jj and l==0:continue
            for sign in [-1,1]:
                dif=U-2*t[jj]*(co*iv.cos(l*q)-sign*si*iv.sin(l*q))
                assert abs(dif)>iv.mpf('1e-6'),(j,jj,l,sign,dif)
                count+=1
width=4*iv.sin(q)**2*iv.sqrt(1-(U/(2*t[1]))**2)/(U*U*t[1])
assert width>iv.mpf('.0005') and width<iv.mpf('.003')

# Exact arbitrary opposite potentials on a finite even ring.
J=10; interactions=[3,23,5,0,-3,2,-10,17,19,1]; contact=7
z={(x,y):((-1)**x if x==y else 0) for x in range(J) for y in range(J)}
for x,y in z:
    val=(interactions[x]-interactions[y]+contact*(x==y))*z[x,y]
    val-=sum(z[(x+dx)%J,(y+dy)%J] for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)])
    assert val==contact*z[x,y]

# Check the relative odd-vector upper boundary independently via factorized
# infinite free resolvent, not finite box.
m.mp.dps=50
tt=m.mpf(str(float(t[1].mid))); uu=m.mpf(str(float(U.mid)))
sr=m.sqrt(m.mpc(uu**2-4*tt**2))
rho=(uu-sr)/(2*tt)
expect=2*m.sqrt(1-(uu/(2*tt))**2)/tt
assert abs(-(2*(1-rho**2)/sr).imag-expect)<m.mpf('1e-45')
print('Exact even-ring dark pair; strict intervals',count,'no coincidences; Gamma/K^2',width)
