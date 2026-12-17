from fractions import Fraction as F
from itertools import combinations
def eliminate(rows,D):
    rows=[list(map(F,r)) for r in rows]; cur=0
    for j in range(D):
        p=next((k for k in range(cur,len(rows)) if rows[k][j]),None)
        if p is None:continue
        rows[cur],rows[p]=rows[p],rows[cur]
        q=rows[cur][j];rows[cur]=[x/q for x in rows[cur]]
        for k in range(len(rows)):
            if k!=cur:
                q=rows[k][j];rows[k]=[v-q*x for v,x in zip(rows[k],rows[cur])]
        cur+=1
    return cur,rows
def lp(mon,w):
    d=len(w); A=[[*r,1] for r in mon]+[[*(int(i==j) for i in range(d)),0] for j in range(d)]
    pts=set()
    for C in combinations(A,d):
        rank,rows=eliminate(C,d)
        if rank<d:continue
        v=tuple(r[-1] for r in rows)
        if all(sum(x*y for x,y in zip(v,r))>=r[-1] for r in A):pts.add(v)
    obj=lambda pt:sum(a*b for a,b in zip(pt,w))
    beta=min(map(obj,pts)); opt=[p for p in pts if obj(p)==beta]
    f=eliminate([[x-y for x,y in zip(p,opt[0])] for p in opt],d)[0]
    return beta,f
tests=[
 ([(4,)],[1],(F(1,4),0)),
 ([(4,0),(0,4)],[1,1],(F(1,2),0)),
 ([(1,1)],[1,1],(F(1),1)),
 ([(1,1,1)],[1,1,1],(F(1),2)),
 ([(1,1,0),(0,1,1)],[1,1,1],(F(1),0)),
 ([(1,1,0),(0,1,1),(1,0,1)],[1,1,1],(F(3,2),0)),
 ([(2,2,1)],[1,1,1],(F(1,2),1)),
 ([(1,1)],[F(1,2),1],(F(1,2),0)),
]
for A,b,want in tests:
    assert lp(A,b)==want,(A,lp(A,b),want)
print('Eight exact optimal-face exponents and log multiplicities pass')
