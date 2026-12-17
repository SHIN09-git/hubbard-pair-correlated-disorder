import mpmath as m
m.mp.dps=55
C=m.mpf('1.7')
for t in map(m.mpf,['.1','1','4']):
    val=m.quad(lambda s:m.exp(-s-C*t*s),[0,1,m.inf])
    assert abs(val-1/(1+C*t))<m.mpf('1e-50')
for d in [3,4,17]:
    for v in map(m.mpf,['.025','.007']):
        # Put t=v^-d/C so at d=17 the test remains in true asymptotic range.
        I=v*m.quad(lambda s:m.exp(-s**d-v*s),[0,1,2,m.inf])
        est=v*m.gamma(1/d+1)-v*v*m.gamma(2/m.mpf(d))/d
        A=m.gamma(3/m.mpf(d))/(2*d)
        assert abs(I-est)<=m.mpf('1.0001')*A*v**3
    for k in [1,2,3]:
        val=m.quad(lambda s:s**(d*k)*m.exp(-s),[0,1,50,m.inf])
        assert abs(val/m.factorial(d*k)-1)<m.mpf('1e-45')
    t=m.mpf(4);p=m.exp(-C*t*m.log(2)**d)
    assert abs((-m.log(p)/(C*t))**(1/m.mpf(d))-m.log(2))<m.mpf('1e-49')
print('Closed case, six algebraic-tail estimates, factorial moments and sample medians pass')
