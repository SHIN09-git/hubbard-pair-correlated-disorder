from fractions import Fraction as F
from itertools import permutations

V=((0,1),(1,0),(1,1))
for A,B in permutations(V,2):
    C,P=A,B
    sels=[]
    for digit in (6,7,6):
        if C==(0,1):sels.append(digit)
        C,P=tuple((digit*x+y)%2 for x,y in zip(C,P)),C
    assert len(sels)==1 and sels[0]>=6
q0,q1=1,0
for a in (6,7,6):q0,q1=a*q0+q1,q0
assert (q0,q1)==(264,43)
J=F(1,q0*(q0+q1))
p=J/4
assert p==F(1,324192) and p/3==F(1,972576)
for ratio in (F(0),F(1,7),F(1,2),F(1)):
    assert (1+ratio)**2<=4
for D in range(6,1000):
    assert 6*D+1>5*D+6 and F(5*D+6,D)<=6
print("6 ordered parity bases, exact cylinder and density, 994 gap thresholds")
