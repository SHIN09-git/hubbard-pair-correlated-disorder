from math import isqrt


def sign(a,u,v):
    # Sign of u+v*alpha = (2u-a*v+v*sqrt(a²+4))/2, exact.
    L=2*u-a*v
    if v==0:return (L>0)-(L<0)
    if L==0:return (v>0)-(v<0)
    if (L>0)==(v>0):return (L>0)-(L<0)
    d=L*L-v*v*(a*a+4)
    assert d!=0
    return (1 if L>0 else -1)*(1 if d>0 else -1)
def power(a,k):
    u,v=1,0
    for _ in range(k):u,v=v,u-a*v
    return u,v
def subtract_abs(a,u,v,A,B):
    c=sign(a,u,v)
    return sign(a,c*u-A,c*v-B)
def closest_int(a,d):
    lo,hi=0,d
    while lo<hi:
        m=(lo+hi+1)//2
        if sign(a,-m,d)>=0:lo=m
        else:hi=m-1
    return lo+int(sign(a,-2*lo-1,2*d)>0)

probes=0
for a in (6,8,10,12,14):
    assert isqrt(a*a+4)**2!=a*a+4
    Ds=[1,a]
    for k in range(1,36): Ds.append(a*Ds[-1]+Ds[-2])
    for k in range(1,34,2):
        D,p=Ds[k],Ds[k-1]
        A,B=power(a,k+1)
        assert D%2==0 and p%2==1
        assert (-p,D)==(-A,-B)
        assert a*D+Ds[k-1]>5*D+6
        if k in (1,3):
          for d in range(1,5*D+7):
            pp=closest_int(a,d)
            err=subtract_abs(a,-pp,d,A,B)
            assert err==(0 if d==D else 1)
            if d==D:assert pp==p
            probes+=1
D=[1,6]
for j in range(1,5):D.append(6*D[-1]+D[-2])
assert [D[k]//2 for k in (1,3,5)]==[3,114,4329]
print(probes,"full finite-orbit exact checks, plus 85 closed-form large-index checks")
