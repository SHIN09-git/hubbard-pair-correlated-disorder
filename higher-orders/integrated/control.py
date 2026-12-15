#!/usr/bin/env python3
"""Finite-source 60-digit derivative control for the six zeros, not a certificate."""
from decimal import Decimal as F, localcontext
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"onset"))
from zeros import ROOTS


pi = F("3.141592653589793238462643383279502884197169399375105820974944592307816406286")


def cos(x):
    z = x % (2*pi)
    if z > pi:
        z -= 2*pi
    if z < -pi:
        z += 2*pi
    a, out = F(1), F(1)
    for k in range(1, 70):
        a *= -z*z / ((2*k)*(2*k-1))
        out += a
    return out


def wall(n, Q, x, index, dx, R):
    # Model fixed: apply dx to only one transfer slot.
    k = pi-Q-n*x if n % 2 else Q+n*x
    sign = 1 if n % 2 else -1
    E = 4*cos(Q/2)
    U = (8*(cos(Q)-cos(k))).sqrt()
    a = -4*cos(k/2)/(E+U)
    f = [a**r for r in range(R+1)]
    for j in range(1, n+1):
        q = sign*(x-pi+(dx if j == index else 0))
        t = 2*cos((k+sign*(j*(x-pi)+(dx if j >= index else 0)))/2)
        op = [F(2), 2*cos(q/2)]
        for _ in range(2, R+1):
            op.append(op[1]*op[-1] - op[-2])
        g = [u*v for u, v in zip(f, op)]
        if j < n:
            d = (E*E-4*t*t).sqrt()
            b = -2*t/(E+d)
            h = 0
            for r in range(R, 0, -1):
                h = f[r] = b*h + 2*g[r]/(E+d)
            f[0] = (g[0]-2*t*h)/(d-U)
            for r in range(1, R+1):
                f[r] += b*f[r-1]
        else:
            vals = [g[0]]
            last, wave = 1, (U-E)/(2*t)
            for r in range(1, R+1):
                vals.append(2*g[r]*wave)
                last, wave = wave, -(E/t)*wave-last
            return sum(vals)
    raise ValueError("positive n required")


def main():
    for n, q, j in ROOTS:
        Q = F(q.numerator)*pi/q.denominator
        x = F(j)*pi/(1 << 160)
        R = 2048 if n == 8 else 1024
        e = F("1e-14")
        s = [(wall(n, Q, x, i, e, R)-wall(n, Q, x, i, -e, R))/(2*e)
             for i in range(1, n+1)]
        L = sum(s)/n
        spread = sum((v-L)**2 for v in s)
        ratio = 15*L**2/(15*L**2+4*spread)
        print(f"n={n} x/pi={x/pi:.10g} L={L:.11g} onset coherence={ratio:.13g}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        main()
