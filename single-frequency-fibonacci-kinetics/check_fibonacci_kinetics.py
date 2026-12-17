from math import isqrt,cos,pi,sqrt
def sign(a,b):
    if a==0:return (b>0)-(b<0)
    if b==0 or (a>0)==(b>0):return (a>0)-(a<0)
    return ((a>0)-(a<0))*((a*a>5*b*b)-(a*a<5*b*b))
def absf(s):
    return s if sign(*s)>=0 else tuple(-u for u in s)
def cmp(s,t):
    return sign(s[0]-t[0],s[1]-t[1])
def err(d):
    f=(isqrt(5*d*d)-d)//2
    cand=[f] if f%2 else [f-1,f+1]
    ab=[absf((-d-2*n,d)) for n in cand]
    return ab[0] if len(ab)==1 or cmp(*ab)<=0 else ab[1]
F=[0,1]
for _ in range(24):F.append(F[-1]+F[-2])
a=(sqrt(5)-1)/2
for m in range(1,8):
    k=3*m;f=F[k];luc=f+2*F[k-1]
    ep=err(f); e2=(5*ep[1],ep[0])
    assert err(luc)==e2 and f<luc<=3*f and not f%2 and not luc%2
    for d in range(2,3*f+1,2):
        if d not in [f,luc]:assert cmp(err(d),e2)>0
    delta=a**k/2
    width=4*(cos(pi*delta)-cos(pi*sqrt(5)*delta))
    if m>=3:assert abs(width/(8*pi**2*delta**2)-1)<.001
print('Seven exact Lucas runner-up errors, finite barriers, and width checks pass')
