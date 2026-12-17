import mpmath as m
m.mp.dps=48
def vertex(q,U,n,R=420):
    g=[m.mpf(j==0) for j in range(R+1)]
    mult=[m.cos(q*j) for j in range(R+1)]
    for j in range(1,n):
        t=2*m.sin(j*q);D=m.sqrt(U*U-4*t*t);rho=2*t/(U+D)
        assert U>2*abs(t)
        f=[x*y for x,y in zip(mult,g)]
        full=f[:0:-1]+f
        L=[]; y=m.mpf(0)
        for z in full:y=z+rho*y;L.append(y)
        L2=[]; y=m.mpf(0)
        for z in reversed(full):y=z+rho*y;L2.append(y)
        L2.reverse()
        F0=f[0]+2*sum(rho**r*f[r] for r in range(1,R+1))
        g=[(L[R+r]+L2[R+r]-f[r])/D+U*rho**r*F0/(D*(D-U)) for r in range(R+1)]
    t=2*m.sin(n*q); prev,cur=m.mpf(1),m.mpf(0);out=g[0]
    for r in range(2,R+1):
        prev,cur=cur,U/t*cur-prev
        out+=2*cur*mult[r]*g[r]
    return out
q=m.pi*(m.sqrt(5)-1)/2
assert abs(vertex(m.pi/6,3/m.sqrt(2),2))<m.mpf('1e-40')
for n,U in [(4,m.mpf('3.92')),(17,m.mpf('3.997'))]:
    t=[2*abs(m.sin(j*q)) for j in range(1,n+1)]
    assert 2*max(t[:-1])<U<2*t[-1]
    x=vertex(q,U,n)
    assert abs(x)>m.mpf('1e-12')
    assert abs(x-vertex(q,U,n,R=530))<m.mpf('1e-8')*abs(x)
for n in [1,4,17]:
    U=m.mpf(400)
    lead=m.fprod(-1/(2*(2*m.sin(j*q))**2) for j in range(1,n))*U**(n-1)
    assert abs(vertex(q,U,n)/lead-1)<m.mpf('.02')
print('Known cancellation, two golden open-order examples, and three analytic-leading controls pass')
