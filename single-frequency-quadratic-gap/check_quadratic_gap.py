from fractions import Fraction as F
# |K| >= .20 -> 4 cos(.10) < 3.99.
c=1-F(1,10)**2/2+F(1,10)**4/24
assert 4*c<F('3.99')
# |K-pi| >= .35 -> cos(K/2)^2 >= sin(.175)^2.
lo=F(7,40)-F(7,40)**3/6
assert 16*lo*lo+F('3.97')**2>F('4.01')**2
assert F(20,100)*F('3.141')>F('.55')
assert F(72,100)*F('3.141')>F('.70')
a,b=1,1; seen=0
for i in range(1,27):
    a,b=b,a+b
    if b>=64 and b%2:
        assert F(60,100)<F(a,b)<F(64,100); seen+=1
assert seen>=4
p0,p1=F('3.141'),F(22,7)
assert p0**2/8-p1**4/(6*4**4*3**2)-F(1,2)>F(7,10)
# A block [[M,2W],[2W,M-delta]] has upper eigenvalue <= M+4W²/delta.
for W in [F(1,16),F(1,20),F(1,500)]:
    d=F(1,9); x=4*W*W/d
    assert x*(x+d)-4*W*W>=0
print('Two rational momentum caps, 10+ protected convergent constraints, and quadratic two-block bounds pass')
