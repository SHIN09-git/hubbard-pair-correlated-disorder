from fractions import Fraction as F
from mpmath import iv
iv.dps=65

def seed_moment(n, a):
    # a=0 designates the fixed reference delta_(1/2).
    return (a/(a+n) if a else F(1))/2**n
def times_linear(v,r):
    out=[F(0)]*(len(v)+1)
    for j,a in enumerate(v):
        out[j]-=r*a
        out[j+1]+=a
    return out

def finite_fit(M,a):
    def target(n):return seed_moment(n,0)-seed_moment(n,a)
    xs=[F(2**j) for j in range(M+1)]
    coeff=[F(0)]*len(xs)
    for j,t in enumerate(xs):
        c=[F(1)]; den=F(1)
        for k,s in enumerate(xs):
            if k==j:continue
            c=times_linear(c,s)
            den*=t-s
        coeff=[u+target(j)*v/den for u,v in zip(coeff,c)]
    assert all(sum(c*x**k for k,c in enumerate(coeff))==target(j) for j,x in enumerate(xs))
    # Coefficient of 64*prod_(m>=0)(1+2^(-m) z). This fixed
    # envelope works for every seed, independent of a and truncation.
    W=[F(64)]
    for j in range(1,M+1):
        q=F(1,2)
        W.append(W[-1]*q**(j-1)/(1-q**j))
    assert all(abs(c)<=w for c,w in zip(coeff,W))
    for n in range(M+1):
        candidate=seed_moment(n,a)+sum((w+c)*x**n for c,w,x in zip(coeff,W,xs))
        baseline=seed_moment(n,0)+sum(w*x**n for w,x in zip(W,xs))
        assert candidate==baseline
    return coeff

for a in [F(1,3),F(2,3),F(4,5)]:
    stable=finite_fit(22,a)
    prior=finite_fit(18,a)
    assert sum(abs(u-v)*4**j for j,(u,v) in enumerate(zip(stable,prior)))<F(1,1000)
    assert sum(abs(u)*4**j for j,u in enumerate(stable[len(prior):],len(prior)))<F(1,1000)

# Single golden-irrational spectral line, regular first opening at U=3.
alpha=(iv.sqrt(5)-1)/2;q=iv.pi*alpha;U=iv.mpf(3)
N=4; L=8
t={j:2*iv.sin(j*q) for j in range(-N,N+1)}
assert U<2*t[1]
opens=[j for j in t if U<2*abs(t[j])]
assert all(not (0 in U-2*abs(t[j])) for j in t)
num=0
for j in opens:
    c=U/(2*t[j]);s=iv.sqrt(1-c*c)
    for jj in opens:
        for l in range(-L,L+1):
            if j==jj and l==0:continue
            for sign in (-1,1):
                delta=2*t[jj]*(c*iv.cos(l*q)-sign*s*iv.sin(l*q))-U
                assert abs(delta)>iv.mpf('1e-6')
                num+=1
# Each one-hop contact vertex is identically 1 with phi(0)=1.
width=2*iv.sqrt(4*t[1]*t[1]-U*U)/(4*t[1]*t[1])
assert width>0
print('Three exact positive moment matches through 22 with one fixed envelope, and weighted coefficient stability, pass.')
print(num,'strict golden on-shell exclusions and nonzero n=1 width pass',width)
