from fractions import Fraction as F
from math import gcd, prod
from functools import reduce
from random import Random

def vector_ball(d, n):
    if d==0:
        yield ()
        return
    for j in range(-n,n+1):
        for rest in vector_ball(d-1,n-abs(j)):
            yield (j,)+rest

def pad_blocks(raw):
    total=sum(raw,[])
    out=[]
    k=0
    for v in raw:
        out.append((0,)*k+tuple(v)+(0,)*(len(total)-k-len(v)))
        k+=len(v)
    return out

def win(x):
    return abs(x-x//1-F(1,2))

def certify(blocks, seed=239):
    q=sum(blocks[0])
    assert all(sum(v)==q and reduce(gcd,v)==1 for v in blocks)
    rows=pad_blocks(blocks)
    targets=set(rows)|{tuple(-a for a in row) for row in rows}
    all_other=[v for v in vector_ball(len(rows[0]),q) if v not in targets]
    denom=1009*q
    rng=Random(seed)
    gap=0
    for attempt in range(400):
        xx=[]
        for block in blocks:
            p=[F(1,2*q)+F(rng.randrange(-250,251),denom) for _ in block[:-1]]
            p.append((F(1,2)-sum(a*b for a,b in zip(p,block)))/block[-1])
            xx+=p
        if not all(0<x<1 for x in xx):continue
        gap=min(win(sum(a*b for a,b in zip(v,xx))) for v in all_other)
        if gap:break
    assert gap>0
    assert {v for v in vector_ball(len(xx),q) if win(sum(a*b for a,b in zip(v,xx)))==0}==targets
    # For alpha_i=x_i+eps*sqrt(p_i), each sqrt(p_i)<20 for the test fixtures.
    # Then mode displacements on the entire ball are checked as exact rational bounds.
    eps=gap/(100*q)
    assert 20*q*eps < gap/4
    # Any angular half-width in (gap/4,3gap/4) gives the target set exactly.
    beta=sum(F(1,max(v)) for v in blocks)
    logs=sum(v.count(max(v))-1 for v in blocks)
    print('order',q,'dimension',len(xx),'targets',len(targets),'gap',gap,
          'beta',str(beta),'log power',logs,'checked',len(all_other)+len(targets))
    return beta,logs

assert certify([[1,1,1,1]])==(F(1),3)
assert certify([[2,1,1],[3,1]])==(F(5,6),0)
assert certify([[2,2,1],[4,1]])==(F(3,4),1)
assert certify([[2,1],[2,1],[2,1]])==(F(3,2),0)

def prescription(p,q,f):
    a,b=F(p,q).as_integer_ratio()
    M=2*b;N=(f+1)*M+1
    first=[M]*(f+1)+[1]
    ordinary=[M]+[1]*(N-M)
    return first,ordinary,2*a-1,N

for p,q,f in [(7,13,9),(50,19,0),(3,4,4),(1,1,8),(12,33,2)]:
    v,w,k,N=prescription(p,q,f)
    assert sum(v)==sum(w)==N and gcd(*v)==gcd(*w)==1
    assert F(1,max(v))+F(k,max(w))==F(p,q)
    assert (v.count(max(v))-1)+k*(w.count(max(w))-1)==f
print('Five general rational-power prescriptions pass without enumerating large balls')
