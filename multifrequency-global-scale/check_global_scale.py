import mpmath as m
m.mp.dps=60

def product(y):
    if y < m.mpf('.01'):
        x=1/y
        # Equivalent transformed integral avoids e^x E1(x) arithmetic.
        return m.quad(lambda s:m.exp(-s)/(1+y*s),[0,1,10,m.inf])
    x=1/y
    return x*m.exp(x)*m.e1(x)

def gamma_mix(t,a,n,fn, upper_x=None):
    L=m.log(t)
    def ff(x):
        y=m.exp(x)
        g=m.exp((x-L)/n)
        return m.exp(a*(x-L)/n-g)*fn(y)/(n*m.gamma(a))
    sp=[-m.inf,-L,-1,0,L/4,L/2,3*L/4,L,L+n*3,L+n*7]
    if upper_x is not None:
        sp=[x for x in sp if x<upper_x]+[upper_x]
    return m.quad(ff,sp)
t=m.mpf('1e32')
for a in [m.mpf('.3'),m.mpf('1.7')]:
    v=gamma_mix(t,a,1,lambda x:1/(1+x))
    c=m.gamma(1-a) if a<1 else 1/(a-1)
    assert abs(v*t**min(a,1)/c-1)<m.mpf('.0001')
v=gamma_mix(t,1,1,lambda x:1/(1+x))
assert abs(v*t/m.log(t)-1)<m.mpf('.012')
# Product: n=2, benchmark beta=1, f=1. Shared scale shape a=2
# creates a second logarithm and shifts surviving global scales.
# Use asymptotic large x and direct positive finite integration at low x.
t=m.mpf('1e80')
L=m.log(t)
def stable_product(x):
    if x<m.mpf('.01'):
        total=m.mpf(0)
        for k in range(21):total+=(-x)**k*m.factorial(k)
        return total
    return product(x)
v=gamma_mix(t,2,2,stable_product)
assert abs(4*t*v/L**2-1)<m.mpf('.025')
for b in [m.mpf('.31'),m.mpf('.57'),m.mpf('.79')]:
    v0=gamma_mix(t,2,2,stable_product,b*L)
    assert abs(v0/v-b*b)<m.mpf('.019'),(b,v0/v)
print('Three power regimes, double logarithm and three conditional-scale probes pass')
