import mpmath as m
from mpmath import iv
iv.dps=72
a=iv.mpf('0.5')+iv.sqrt(2)/1000
q=iv.pi*a;N=8;L=16
t={j:2*iv.sin(j*q) for j in range(-N,N+1)}
M=2*t[1]
gaps=[]
for j in range(-N,N+1):
    if j not in (-1,0,1):
        gaps.append(M-2*abs(t[j]))
        gaps.append(iv.sqrt(M*M+4*t[j]*t[j])-M)
assert all(g>iv.mpf('2e-5') for g in gaps)
check=0
for j in [-1,1]:
    ck=iv.mpf(j)
    for jj in [-1,1]:
        for l in range(-L,L+1):
            if j==jj and l==0:continue
            df=M-2*t[jj]*ck*iv.cos(l*q)
            assert abs(df)>iv.mpf('3e-5')
            check+=1
m2=(1/M+1/(M-2*t[2]*iv.cos(q)))/2
u2=m2+2/M
kap=2*iv.sqrt(2*M)/M**2
assert u2>iv.mpf('.75') and u2<iv.mpf('.751')
print('isolated bands, positive contact gaps,',check,'edge moves pass; U2',u2,'cusp',kap)

m.mp.dps=50
ml=4*m.sin(m.pi*(m.mpf('.5')+m.sqrt(2)/1000))
k=2*m.sqrt(2*ml)/ml**2
for eta in map(m.mpf,['-1.2','-.09','0','.12','2.8']):
    r=(m.sqrt(k*k+4*eta)-k)/2 if eta>0 else m.mpf(0)
    p=2*r/(2*r+k) if eta>0 else m.mpf(0)
    # x=s^2; this density is continuous at s=0 even when eta=0.
    def d(s):
        if not s:return 2/(m.pi*k) if not eta else m.mpf(0)
        return 2*k*s*s/(m.pi*((s*s+eta)**2+k*k*s*s))
    sp=[0,m.mpf('.07'),m.mpf('.4'),1,4,m.inf]
    assert abs(m.quad(d,sp)+p-1)<m.mpf('1e-44')
    for z in [m.mpc(1,1),m.mpc('-1.5','.3'),m.mpc('5','.07')]:
        want=1/(z-eta+k*m.sqrt(z))
        got=m.quad(lambda s:d(s)/(z+s*s),sp)+p/(z-r*r)
        assert abs(got-want)<m.mpf('1e-38')
print('Five probability measures and fifteen physical-page resolvents pass')
