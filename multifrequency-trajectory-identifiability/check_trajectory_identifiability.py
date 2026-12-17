import mpmath as m
m.mp.dps=57
roots=[m.mpf(2)**(-m.mpf(j)/2) for j in range(1,7)]
def bl(w):
    return m.fprod((w-a)/(w+a) for a in roots)
def h(w):
    return bl(w)*m.exp(-m.sqrt(w))/(1+w)**2
def signed_q(x):
    return 4*x*m.re(h(1j*x*x))/m.pi
sp=list(map(m.mpf,['0','.06','.12','.25','.5','1','2','4','8','12','18','26','40','64','96','130','190','260']))+[m.inf]
def st(w):
    return m.quad(lambda x:signed_q(x)*w/(w*w+x**4),sp)
for w in roots+[m.mpf('.42'),m.mpf('1.7'),m.mpf('4.2')]:
    assert abs(st(w)-h(w))<m.mpf('1e-43'),(w,st(w),h(w))
for k in range(5):
    z=m.quad(lambda x:signed_q(x)*x**(4*k),sp)
    assert abs(z)<m.mpf('1e-35'),(k,z)
assert abs(st(m.mpf('.42')))>m.mpf('1e-8')
for y in [m.mpf('1e-4'),m.mpf('.21'),1,6,100]:
    prop=m.exp(-m.sqrt(y/2))/(m.pi*(1+y*y))
    assert abs(m.re(h(1j*y))/m.pi)<=prop
print('Six exact sample zeros, three nonsample transforms and five matched signed moments pass')
