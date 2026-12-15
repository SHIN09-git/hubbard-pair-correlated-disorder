#!/usr/bin/env python3
"""Independent real-space diagnostics for two quadratic cancellations. Not a proof."""
from decimal import Decimal as F, localcontext
from certificate import CENTERS, GRID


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


def wall(n, Q, x, moves, R):
    # J=1. Source radius R, arbitrary vector of deviations from the corner.
    k = pi-Q-n*x if n % 2 else Q+n*x
    sign = 1 if n % 2 else -1
    E = 4*cos(Q/2)
    U = (8*(cos(Q)-cos(k))).sqrt()
    a = -4*cos(k/2)/(E+U)
    f = [a**r for r in range(R+1)]
    total = k
    for j in range(1, n+1):
        q = sign*(x-pi+moves[j-1])
        total += q
        t = 2*cos(total/2)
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


def check(n, a, b, target):
    x, Q = pi*a/GRID, pi*b/GRID
    e, radius = F("1e-12"), 1024

    def test(dx=0, dy=0, du=0):
        return wall(n, Q+dy, x+dx, [du]*n, radius)

    B = test()
    L = (test(du=e)-test(du=-e))/(2*n*e)
    A = (test(du=e)+test(du=-e)-2*B)/(2*e*e*n*n)
    print(f"n={n} B={B:.4g} L={L:.4g}")

    def direction(i):
        def w(du):
            return wall(n, Q, x, [(n-1)*du if k == i else -du for k in range(n)], radius)
        return (w(e)+w(-e)-2*B)/(2*e*e*n*(n-1))

    T = sum(direction(i) for i in range(n))/n

    def jac(dx, dy):
        d = (test(dx, dy)-test(-dx, -dy))/(2*e)
        c = (test(dx, dy, e)-test(dx, dy, -e)
             -test(-dx, -dy, e)+test(-dx, -dy, -e))/(4*n*e*e)
        return d, c

    u, v = jac(e, 0)
    r, s = jac(0, e)
    det = u*s-r*v
    print(f"  A={A:.13g} T={T:.13g} det={det:.13g}")
    for actual, expected in zip((A, T, det), target):
        if abs(actual/F(expected)-1) > F("1e-9"):
            raise ArithmeticError("quadratic control")

    # Along one nonuniform angular ray, test the two sides of the limiting node.
    z = (F(n-1)/n).sqrt()/2
    t = (-T/A).sqrt()
    front = t*z/(1+t*z)
    h = F("1e-7")
    for shift in [F("-0.01"), F("0.01")]:
        R = front+shift
        vals = []
        for i in range(n):
            w = [(F(1)/n+int(i == k))/2 for k in range(n)]
            moves = [h*(F(1)/n-(1-R)*wk) for wk in w]
            vals.append(wall(n, Q, x, moves, radius))
        estimate = sum(vals)/(n*h*h)
        P = A*R**2+T*z*z*(1-R)**2
        print(f"  R={R:.9g} projected/h^2={estimate:.9g} quadratic={P:.9g}")
        if not min(vals) < 0 < max(vals) or estimate*shift <= 0:
            raise ArithmeticError("sign reversal")
    print("  PASS: direct radial recurrence; no error bounds.")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        check(*CENTERS[0], ("183756.866338", "-208111.173079", "-35215102487.5"))
        check(*CENTERS[1], ("7369234.86991", "-4411013.07944", "-95492031367608"))
