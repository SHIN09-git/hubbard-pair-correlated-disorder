#!/usr/bin/env python3
"""Independent finite-source check at the six cancellations. Not interval arithmetic."""
from decimal import Decimal as F, localcontext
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


def wall(n, Q, x, dt, dx, R):
    # Model parameter is x+dt; apply n identical transfers with offset +dx.
    k = pi-Q-n*(x+dt) if n % 2 else Q+n*(x+dt)
    q = ((x+dt+dx)-pi)*(1 if n % 2 else -1)
    E = 4*cos(Q/2)
    U = (8*(cos(Q)-cos(k))).sqrt()
    a = -4*cos(k/2)/(E+U)
    f = [a**r for r in range(R+1)]
    op = [F(2), 2*cos(q/2)]
    for _ in range(2, R+1):
        op.append(op[1]*op[-1] - op[-2])
    for j in range(1, n+1):
        t = 2*cos((k+j*q)/2)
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
        # Centered differences. dt moves along threshold; dx fixes the model.
        for R in (512, 1024, 2048):
            def value(dt=0, dx=0):
                return wall(n, Q, x, dt, dx, R)
            eps = F('1e-14')
            D = (value(eps)-value(-eps))/(2*eps)
            L = (value(0, eps)-value(0, -eps))/(2*eps*n)
            print(f"n={n}, x/pi={x/pi:.10g}, R={R} B={value():.6g} D={D:.11g} L={L:.11g}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        main()
