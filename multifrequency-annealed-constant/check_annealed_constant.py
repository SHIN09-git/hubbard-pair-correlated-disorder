import mpmath as m
m.mp.dps=55
# One independent factor vs the exact Gamma constant.
for a,b,c in [(2,m.mpf('.6'),3),(4,m.mpf('1.4'),m.mpf('.7'))]:
    v=m.mpf('1e-5')
    val=m.quad(lambda x:x**(b-1)*m.exp(-c*x**a-v*x)/m.gamma(b),[0,1,m.inf])
    pref=m.gamma(b/a)/(a*c**(b/a)*m.gamma(b))
    assert abs(val/pref-1)<3*v
# Product of two exponentials, exact A(t) asymptotic.
for c in map(m.mpf,['.73','3.1']):
    t=m.exp(70);z=1/(c*t);A=z*m.exp(z)*m.e1(z)
    assert abs(c*t*A-m.log(c*t)+m.euler)<m.mpf('1e-26')
# Chain, integrating s2 then the radial s1+s3 coordinate.
for a,b in [(m.mpf('1.7'),m.mpf('.4')),(m.mpf('2.2'),m.mpf('2.2'))]:
    target=1/a if a==b else m.log(a/b)/(a-b)
    def A(t):
        def f(r):
            if not r:return m.mpf(0)
            if a==b:return r*m.exp(-r)/(1+t*r*a)
            return m.exp(-r)*m.log((1+t*r*a)/(1+t*r*b))/(t*(a-b))
        return m.quad(f,[0,1,m.inf])
    t=m.mpf(10)**8
    assert abs(t*A(t)-target)<m.mpf('1e-6')
print('Six independent exact or asymptotic prefactor checks pass')
