#!/usr/bin/env python3
"""Rational shell checks for the endpoint-mass counterexample. No numerical integration."""
from fractions import Fraction as F


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def exponent(p, theta):
    beta = (1+p)/(1+theta)
    return 2*p+beta*(p-F(1, 2))


def two(a):
    return F(2)**a


P, THETA = F(9, 50), F(11, 225)


def verify_exponents():
    beta = (1+P)/(1+THETA)
    require(beta == F(9, 8) and THETA*beta == F(11, 200), "spike shape")
    require(3*P-F(1, 2) == F(1, 25), "unspiked integrability")
    require(exponent(P, THETA) == 0, "marginal case")
    require(exponent(P, F(1, 25)) < 0 < exponent(P, F(1, 20)), "two sides")
    for p in (F(0), F(1, 12), F(1, 6), P, F(2, 9), F(1, 3), F(1, 2)):
        for theta in (F(0), p/4, p/2, p):
            b = (1+p)/(1+theta)
            d = exponent(p, theta)
            require(d*(1+theta) == p*p+(F(5, 2)+2*theta)*p-F(1, 2), "boundary")
            require(d == (F(3, 2)+p+2*theta)*b-2, "lower exponent")
            require(d <= 3*p-F(1, 2), "fixed-height comparison")
    print("p =", P, "critical theta =", THETA, "beta =", beta,
          "smooth exponent =", 3*P-F(1, 2))


def factor(j):
    # 1/sqrt(j) <= a_j < 2/sqrt(j), nonincreasing and dyadic.
    return two(-((j.bit_length()-1)//2))


def check_box(j):
    r, d, a = two(-200*j), two(-225*j), factor(j)
    height = a*two(-11*j)
    require(1 <= a*a*j < 4, "harmonic envelope")
    require(r+d < two(-200*(j-1)), "shell separation")
    # d^theta=2^(-11*j), d^p=2^(-81*j/2). Keep the latter squared.
    require(225*THETA == 11 and 225*P == F(81, 2), "power identities")
    require(height*d == a*two(-236*j), "triangular mass before factor 1/2")
    u = (r+5*d/8, r+3*d/4)
    y = (r+d/4, r+3*d/8)
    z = (d/16, d/8)
    for lo, hi in (u, y):
        require(r+d/4 <= lo <= hi <= r+3*d/4, "tent >= half")
    require(d/4 <= u[0]-y[1] and u[1]-y[0] <= d/2, "difference")
    require(u[0]-y[1]-z[1] >= d/8 > d/16, "outgoing root")
    require(16**P.numerator < 2**P.denominator, "z^p >= d^p/2")
    require(u[1]**2+d*d <= 5*r*r, "first squared pole")
    require((u[1]-y[0])**2+d*d <= 2*d*d, "second squared pole")
    volume = (u[1]-u[0])*(y[1]-y[0])*(z[1]-z[0])
    require(volume == d**3/1024, "box volume")
    # sqrt(d)*d^p = 2^(-153*j) exactly.
    require(225*(F(1, 2)+P) == 153, "square-root times background")
    lower = volume*(height/2)**2*(two(-153*j)/8)/(5*r*r*2*d*d)
    require(lower == a*a/327680 and lower >= F(1, 327680*j), "box lower bound")


def main():
    verify_exponents()
    total = F(0)
    for j in range(1, 49):
        check_box(j)
        total += factor(j)**2
    print("first 48 disjoint boxes: normalized lower sum =", total,
          "kernel lower sum =", total/327680)
    for k in (1, 2, 5, 10, 100, 500):
        lo, hi = 4**(k-1), 4**k-1
        require(factor(lo) == factor(hi), "constant on a block")
        require((hi-lo+1)*factor(hi)**2 == 3, "each complete block contributes 3")
    print("PASS: rational finite checks. Infinite statements are proved in THEOREM.md.")


if __name__ == "__main__":
    main()
