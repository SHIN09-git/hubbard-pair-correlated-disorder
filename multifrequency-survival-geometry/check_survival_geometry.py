import mpmath as m
m.mp.dps=45

# Exact conditional Laplace law in two nontrivial kinetic models.
def product(t):
    x=1/t
    return x*m.exp(x)*m.e1(x)
def one(t,beta):
    # Gamma label with P=s, beta shape, original unit scale.
    return (1+t)**(-beta)
for model,beta in [(product,m.mpf(1)),(lambda t:one(t,m.mpf('3.25')),m.mpf('3.25'))]:
    t=m.mpf('1e35')
    for lam in map(m.mpf,['0.2','1','3.7']):
        assert abs(model((1+lam)*t)/model(t) - (1+lam)**(-beta))<m.mpf('.009')

# For P=s1*s2, Y1=(log(s2)-log(s1)+log t)/(2log t).
# Exact tail Y1<a is s1 > s2 * t**(1-2a).
# Integrating s1 analytically leaves a single 1d positive quadrature.
# Rescale log(s2) with split at the two sharp transition regions.
def yprob(t,a):
    L=m.log(t); h=m.exp((1-2*a)*L)
    def integrand(x):
        s=m.exp(x)
        return m.exp(x-s-h*s*(1+t*s))/(1+t*s)
    bounds=sorted({-2*L,-L,-m.log(h),-(m.log(h)+L)/2,m.mpf(0),L})
    num=m.quad(integrand,bounds)
    return num/product(t)
for a in map(m.mpf,['0.16','0.31','0.50','0.75','0.88']):
    assert abs(yprob(m.mpf('1e22'),a)-a)<m.mpf('.012')

# Chain P=a*s1*s2+b*s2*s3; after scaling, outer labels are biased by
# 1/(a*s1+b*s3), but the scaled total rate is gamma(1) independent of them.
aa=m.mpf(2);bb=m.mpf(5)
Z=m.log(aa/bb)/(aa-bb)
for ell,r in [(0,1),(1,0),(2,0),(1,1),(0,3)]:
    # moments reduce to positive Laplace integrals.
    out=m.quad(lambda z:m.factorial(ell)/((1+aa*z)**(ell+1)*(1+bb*z)),[0,1,m.inf])/Z
    asym=m.gamma(r+1)*out
    assert asym>0
    t=m.mpf('1e8')
    def joint(z):
        # Integrate s2 exactly, then t*s2*(a*s1+b*s3) conditional moments
        # using a one-dimensional transform over s1/labeled total only.
        s=z; q=bb-aa
        D=t*s
        if ell==0:
            g=(m.exp(-s/bb)-m.exp(-s/aa))/q
        else:
            c=1-aa/bb
            g=m.exp(-s/bb)/bb*m.gammainc(ell+1,0,c*s/aa)/c**(ell+1)
        return g*m.factorial(r)*D**r/(1+D)**(r+1)
    norm=m.quad(lambda z:(m.exp(-z/bb)-m.exp(-z/aa))/(bb-aa)/(1+t*z),[0,1/t,1,m.inf])
    ans=m.quad(joint,[0,1/t,1,m.inf])/norm
    assert abs(ans-asym)<m.mpf('0.00001'),(r,ell,ans,asym)
print('Rate transforms, uniform face geometry and five joint independence moments pass')
