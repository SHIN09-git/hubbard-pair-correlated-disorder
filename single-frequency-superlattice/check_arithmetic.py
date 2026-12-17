"""Exact Q(sqrt(5)) records: (a,b) represents a + b sqrt(5)."""
from math import isqrt
from functools import cmp_to_key
def sign(a,b):
    if b==0:return (a>0)-(a<0)
    if a==0:return (b>0)-(b<0)
    if a*b>0:return (a>0)-(a<0)
    d=a*a-5*b*b
    return ((d>0)-(d<0))*((a>0)-(a<0))
def cmp(x,y):return sign(x[0]-y[0],x[1]-y[1])
def ab(x):return x if sign(*x)>=0 else tuple(-a for a in x)
records=[]
best=(2,0)
for n in range(1,10001):
    d=2*n
    k=(isqrt(5*d*d)-d)//2
    candidates=[ab((-d-2*j,d)) for j in range(k-2,k+3) if j%2]
    z=min(candidates,key=cmp_to_key(cmp))
    if cmp(z,best)<0:
        best=z;records.append(n)
assert records==[1,4,17,72,305,1292,5473]
for n,m in zip(records,records[1:]):
    assert m==(4*n+(records[records.index(n)-1] if n!=1 else 0)) # Fibonacci stride-3 recurrence
print("Exact first 10000 golden-ratio folded-momentum records:",records)
