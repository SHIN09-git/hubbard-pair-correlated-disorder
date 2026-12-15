#!/usr/bin/env python3
"""Outward one-transfer-at-a-time derivatives of the ordered vertex."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import sys

# Reuse the sibling interval arithmetic and the certified zero brackets.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"onset"))
from onset import C, Dual, I, E, K, U, a, bracket, cospi, evaluate, hull, require
from zeros import ROOTS, along


def gradients(n, x0, err, k0, kerr, energy, u, a0):
    """The model is fixed during differentiation; the box allows uncertain inputs."""
    sign = 1 if n % 2 else -1

    def phase(j, base, eps):
        angle = (base + sign*j*(x0-1))/2
        r = I.exact(2*(eps + abs(j)*err))
        w = hull(-r, r)
        return cospi(angle)+w, cospi(F(1, 2)-angle)+w

    X, Y = phase(1, 0, 0)
    slopes = []
    for index in range(1, n+1):
        table = [(Dual(a0), Dual(1))]
        for j in range(1, n+1):
            x, y = phase(j, k0, kerr)
            tdot = sign if j >= index else 0
            t = Dual(2*x, -tdot*y)
            if j < n:
                root = (energy*energy-16*x*x).sqrt()
                d = Dual(root, 8*tdot*x*y/root)
            # Do not merge exponents: equal values need not have equal derivatives.
            m = sign if j == index else 0
            phases = [Dual(C(X, p*Y), C(-m*Y/2, p*m*X/2)) for p in (-1, 1)]
            tail = []
            edge = Dual(0)
            for z0, weight in table:
                for w in phases:
                    z = z0*w
                    inv = z.inv()
                    coeff = weight/(t*(z+inv)+energy)
                    edge += coeff*(Dual(u)-t*(z-inv))
                    if j < n:
                        tail.append((z, coeff))
            if j < n:
                table = tail + [((-2*t)/(d+energy), edge/(d-u))]
        require(edge.v.y.contains(0) and edge.d.y.contains(0), "real derivative")
        slopes.append(edge.d.x)
    return slopes


def report(g, L, B=None):
    n = len(g)
    require((sum(g)-n*L).contains(0), "sum of gradients check")
    spread = sum((x-L)*(x-L) for x in g)
    require(spread.lo > 0, "order variation not certified")
    if B is None:
        val = 15*L*L/(15*L*L+4*spread)
        require(val.inside(0, 1), "coherence bounds")
        label = "onset coherence"
    else:
        val = 4*spread/((2*n+3)*(2*n+5)*B*B)
        label = "quadratic loss coefficient"
    print("  gradients:", " ".join(x.fmt(5) for x in g))
    print(" ", label, val.fmt(22))
    if B is None:
        print("  ratio to diagonal contraction", (factorial(n)*val).fmt(16))
    require(val.hi-val.lo < val.lo//10**16, "relative width")


def main():
    qlo, qhi = bracket()
    for n in (3, 7):
        print("original threshold n =", n)
        aleft, aright = (1-K-qhi)/n, (1-K-qlo)/n
        m = 1 << 174
        x0 = F((aleft*m)//1, m)
        g = gradients(n, x0, aright-x0, K, 0, E, U, a)
        B, L = evaluate(n, qlo, qhi)
        report(g, L, B)
    for n, q, j in ROOTS:
        lo, hi = F(j, 1 << 160), F(j+1, 1 << 160)
        x0, err = (lo+hi)/2, (hi-lo)/2
        print("edge zero n =", n, "Q/pi", q, "x/pi", I.exact(x0).fmt(10))
        _, slope, energy, u = along(n, q, lo, hi, False)
        k0 = 1-q-n*x0 if n % 2 else q+n*x0
        width = I.exact(2*n*err)
        a0 = -4*(cospi(k0/2)+hull(-width, width))/(energy+u)
        g = gradients(n, x0, err, k0, n*err, energy, u, a0)
        report(g, slope/n)
    print("PASS: interval gradients and opening limits only.")


if __name__ == "__main__":
    main()
