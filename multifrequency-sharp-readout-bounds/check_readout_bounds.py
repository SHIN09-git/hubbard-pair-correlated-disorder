from fractions import Fraction as F
import mpmath as mp
mp.mp.dps=65
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def product(polys):
    u=[F(1)]
    for p in polys:u=mul(u,p)
    return u
def solve(A,b):
    T=[list(x)+[y] for x,y in zip(A,b)]
    n=len(A)
    for j in range(n):
        i=next(i for i in range(j,n) if T[i][j]);T[i],T[j]=T[j],T[i]
        a=T[j][j];T[j]=[x/a for x in T[j]]
        for i in range(n):
            if i==j:continue
            a=T[i][j];T[i]=[x-a*y for x,y in zip(T[i],T[j])]
    return [x[-1] for x in T]
def pad(x,n):return x+[F(0)]*(n-len(x))
def val(p,x):return sum(c*x**i for i,c in enumerate(p))
def mv(a):return mp.mpf(a.numerator)/a.denominator if isinstance(a,F) else mp.mpf(a)

base=[(F(1,12),F(1,5)),(F(2,13),F(1,7)),(F(1,3),F(1,9)),(F(2,3),F(1,6)),(F(3,4),F(1,8)),(F(7,8),F(1,10)),(F(11,12),1-F(1,5)-F(1,7)-F(1,9)-F(1,6)-F(1,8)-F(1,10))]
assert sum(p for _,p in base)==1 and min(p for _,p in base)>0
def pop(lam):
    return sum(p*x/(lam+(1-lam)*x) for x,p in base)
def known(lams):
    ds=[[z,1-z] for z in lams]
    D=product(ds)
    mat=[D,[F(0)]+D]+[[F(0)]+product(ds[:i]+ds[i+1:]) for i in range(len(ds))]
    b=[F(1),pop(F(1))]+[pop(l) for l in lams]
    k=len(lams)+1
    u=solve([pad(x,k+1) for x in mat],b)
    assert all(u[j]==sum(p*x**j/val(D,x) for x,p in base) for j in range(k+1))
    return D,u,k

def quadrature(u,end,m):
    # End factors enter orthogonality as the nonnegative weights.
    mu=list(map(mv,u))
    J={():[1],(0,):[0,1],(1,):[1,-1],(0,1):[0,1,-1]}[end]
    if m:
        M=lambda r:sum(j*mu[r+i] for i,j in enumerate(J))
        co=mp.lu_solve(mp.matrix([[M(i+j) for j in range(m)]for i in range(m)]),
                       mp.matrix([-M(m+i) for i in range(m)]))
        roots=mp.polyroots([1]+list(reversed(list(co))),maxsteps=250,error=False)
    else:roots=[]
    nodes=sorted(list(end)+roots)
    assert all(0<=x<=1 for x in nodes)
    w=mp.lu_solve(mp.matrix([[x**j for x in nodes] for j in range(len(nodes))]),
                  mp.matrix(mu[:len(nodes)]))
    assert min(w)>0
    assert all(abs(sum(p*x**j for x,p in zip(nodes,w))-muj)<mp.mpf('1e-59') for j,muj in enumerate(mu))
    return nodes,w

for k in range(1,7):
    lams=list(map(F,[2,3,5,8,13][:k-1]))
    D,u,k1=known(lams);assert k1==k
    if not k%2:
        cases=[((0,),k//2),((1,),k//2)]
    else:
        cases=[((),(k+1)//2),((0,1),(k-1)//2)]
    gg=[quadrature(u,ends,m) for ends,m in cases]
    j=(k//2 if not k%2 else (k-1)//2)
    shift=k%2
    HH=mp.matrix([[mv(u[r+s+shift]) for s in range(j+1)] for r in range(j+1)])
    ones=mp.matrix([1]*(j+1))
    floor=1/sum(mp.lu_solve(HH,ones))
    assert gg[1][0][-1]==1 and abs(list(gg[1][1])[-1]-floor)<mp.mpf('1e-58')
    for l in map(F,['0.4','1.5','4.1','30','1000']):
        vals=[sum(p*x*val(list(map(mv,D)),x)/(mv(l)+mv(1-l)*x) for x,p in zip(xs,ws))
              for xs,ws in gg]
        assert min(vals)<mv(pop(l))<max(vals)
        for xs,ws in gg:
            for w in [F(1)]+lams:
                p=sum(a*x*val(list(map(mv,D)),x)/(mv(w)+mv(1-w)*x) for x,a in zip(xs,ws))
                assert abs(p-mv(pop(w)))<mp.mpf('1e-58')
print('Six exact positive moment transforms, twelve extremal quadratures, 30 brackets and six exact-form plateau values pass')
