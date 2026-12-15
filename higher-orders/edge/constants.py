#!/usr/bin/env python3
"""Rational enclosures for the two constants in THEOREM.md §5. Standard library."""
from fractions import Fraction as F
from math import isqrt


class Bound:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        if self.hi < self.lo:
            raise ArithmeticError("unordered endpoints")

    def __add__(self, other):
        a = box(other)
        return Bound(self.lo+a.lo, self.hi+a.hi)

    __radd__ = __add__

    def __neg__(self):
        return Bound(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+-box(other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        a = box(other)
        p = [x*y for x in (self.lo,self.hi) for y in (a.lo,a.hi)]
        return Bound(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, other):
        a = box(other)
        if a.lo <= 0 <= a.hi:
            raise ArithmeticError("division by zero")
        return self*Bound(1/a.hi, 1/a.lo)

    def rounded_out(self, digits):
        j = 10**digits
        lo = self.lo*j
        hi = self.hi*j
        return lo.numerator//lo.denominator, -((-hi.numerator)//hi.denominator)


def box(x):
    return x if isinstance(x,Bound) else Bound(x)


def atan_small(x,n):
    # Alternating series for 0<x<1, n even.
    if not 0<x<1 or n%2:
        raise ValueError
    a = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    return Bound(a,a+x**(2*n+1)/(2*n+1))


def ln_greater_one(v,n):
    z = (v-1)/(v+1)
    if z.lo < 0 or z.hi >= 1:
        raise ValueError
    def partial(t):
        return 2*sum(t**(2*j+1)/(2*j+1) for j in range(n))
    u = z.hi
    return Bound(partial(z.lo), partial(u) + 2*u**(2*n+1)/((2*n+1)*(1-u*u)))


def catalan(n):
    # Euler transform. Finite differences Delta^m a_0 are integrals of
    # (-log t)*(1-t^2)^m on [0,1], hence between 0 and 1.
    a = [F(1,(2*j+1)**2) for j in range(n)]
    total = F(0)
    for j in range(n):
        total += a[0]/2**(j+1)
        a = [x-y for x,y in zip(a,a[1:])]
    return Bound(total,total+F(1,2**n))


def main():
    p = 16*atan_small(F(1,5),48)-4*atan_small(F(1,239),16)
    den = 2**160
    num = isqrt(2*den**2)
    root = Bound(F(num,den), F(num+1,den))
    g = catalan(150)
    a = ln_greater_one(Bound(2),52)
    b = ln_greater_one((root+1)/2,26)
    reg = 2*p/(3*root)*(4-p/2-a)+8*root*p*(1-p/8-a/4-g/4-p*p/64)
    det = 2*p/3*(4*root-5)+8*p*(root-1-2*b)
    for name,v in [("I(0,0,1)",reg),("I(1,2,0)",det)]:
        lo, hi = v.rounded_out(24)
        if hi-lo != 1 or lo <= 0:
            raise ArithmeticError("insufficient resolution")
        print(f"{name} in [{lo}, {hi}] / 10^24")
    print("PASS: constants only. Integral reductions are proved analytically.")


if __name__ == "__main__":
    main()
