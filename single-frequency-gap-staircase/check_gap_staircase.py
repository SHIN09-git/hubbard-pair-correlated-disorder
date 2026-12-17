import numpy as np
import mpmath as m
Q=2*np.pi*(np.sqrt(5)-1)/2; root=1/(2*(1-np.cos(Q)))
p=np.pi+np.arange(-32,33)/2000
p1,p2=np.meshgrid(p,p)
S=np.zeros_like(p1)
for shift in [-Q,Q]:
    for x,y in [(p1+shift,p2),(p1,p2+shift)]:
        S+=.25/(4+2*np.cos(x)+2*np.cos(y))
assert np.max(abs(S-root))<3e-4
# Repeated kicks differ by Q modulo 2pi, much larger than their relative width.
assert min(Q,2*np.pi-Q)>2*.016
m.mp.dps=38
for T in [m.mpf('3.99'),m.mpf(4)]:
    for d in map(m.mpf,['.001','.02','.1']):
        lo=max(-T,4-d)
        mass=0 if lo>=T else m.quad(lambda E:m.sqrt(max(0,T*T-E*E))/(m.pi*(16+T*T-E*E)),[lo,T])
        assert mass<=m.sqrt(8)*2/(3*m.pi*16)*d**m.mpf('1.5')
s=root+1/(2*(1-abs(np.cos(Q/2))))
for w,n in [(2.3,1),(5,3),(10,5)]:
    D=(np.pi*np.pi-1)/2-w*w*s
    j=np.arange(-99,100)
    assert np.sum(D+2*np.pi*np.pi*j*j < .1)==n
print('Momentum-kick, near-top contact envelope, and three supercritical staircase checks pass')
