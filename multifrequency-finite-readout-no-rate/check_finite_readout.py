from fractions import Fraction as F

N=12
times=(F(1),F(4),F(25))
anchors=[F(1,7),F(1,5),F(1,3),F(1,2)]
qs=[F(2**j) for j in range(N+1)]

def times_linear(poly,c):
    ans=[F(0)]*(len(poly)+1)
    for j,v in enumerate(poly):ans[j]-=c*v;ans[j+1]+=v
    return ans
basis=[]
for j,x in enumerate(qs):
    c=[F(1)];den=F(1)
    for k,s in enumerate(qs):
        if j!=k:
            c=times_linear(c,s);den*=x-s
    basis.append([v/den for v in c])

W=[F(64)]
q=F(1,2)
for j in range(1,N+1):
    W.append(W[-1]*q**(j-1)/(1-q**j))
M=1+sum(W)

def target(g):
    m=[F(1,2)**j-g**j for j in range(N+1)]
    a=[sum(mj*row[k] for mj,row in zip(m,basis)) for k in range(N+1)]
    assert len(a)==len(W) and all(abs(v)<=w for v,w in zip(a,W))
    return [(g,1/M)]+[(x,(w+v)/M) for x,w,v in zip(qs,W,a)]
def population(atoms,t):
    return sum(p/(1+t*x) for x,p in atoms)
def probes(atoms):
    return [F(1)]+[population(atoms,t) for t in times]
def solve(B,Y):
    C=[row[:] + [b] for row,b in zip(B,Y)]
    n=len(C)
    for i in range(n):
        j=next(j for j in range(i,n) if C[j][i])
        C[j],C[i]=C[i],C[j]
        fac=C[i][i]
        C[i]=[x/fac for x in C[i]]
        for j in range(n):
            if j!=i:
                fac=C[j][i]
                C[j]=[a-fac*b for a,b in zip(C[j],C[i])]
    return [r[-1] for r in C]
def blend(weights,laws):
    return [(x,p*w) for w,law in zip(weights,laws) for x,p in law]

laws=[target(g) for g in anchors]
slow0=blend([F(1,3),F(2,3)],[target(F(1,10000)),target(F(1,10**10))])
A=list(map(list,zip(*[probes(law) for law in laws])))
weights=solve(A,probes(slow0))
eps=F(1,16)/(1+max(abs(c) for c in weights))
u=[F(1,4)]*4
v=[a-eps*b for a,b in zip(u,weights)]
assert min(v)>0 and sum(v)+eps==1
fast=blend(u,laws);slow=blend(v+[eps],laws+[slow0])
assert probes(fast)==probes(slow)
for k in range(N+1):
    assert sum(x**k*p for x,p in fast)==sum(x**k*p for x,p in slow)
t=F(10**10)
assert population(slow,t)>eps/(3*M)
assert population(slow,t)>1000*population(fast,t)
print('Three exact early readouts and 13 moments identical in the finite surrogate; late ratio',float(population(slow,t)/population(fast,t)))
