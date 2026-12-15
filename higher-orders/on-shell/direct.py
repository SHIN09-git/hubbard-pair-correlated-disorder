#!/usr/bin/env python3
"""Nonrigorous independent finite-relative-coordinate diagnostic, Python 3.10+.

This imposes Dirichlet walls at r = +/-(R+1) in intermediate Green solves.
No geometric-series recurrence, interval module, saved data or external package.
"""
from math import cos, sin, sqrt, pi, acos, fsum, isfinite, isclose

U, K = 3.5, 3*pi/4
E = sqrt(U*U+16*cos(K/2)**2)
a = -4*cos(K/2)/(E+U)


def direct(q, n, R):
    f = [a**r for r in range(R+1)]   # unnormalized bound state
    op = [2*cos(q*r/2) for r in range(R+1)]
    for j in range(1, n+1):
        t = 2*cos((K+j*q)/2)
        f = [u*v for u, v in zip(f, op)]
        if j == n:
            p = acos(-E/(2*t))
            ratio = U/(2*t*sin(p))
            return f[0]+2*fsum(f[r]*(cos(p*r)+ratio*sin(p*r)) for r in range(1, R+1))
        # Thomas elimination on the even subspace: first upper off-diagonal 2t.
        main = [E-U] + [E]*R
        upper = [2*t] + [t]*(R-1)
        for r in range(1, R+1):
            ratio = t/main[r-1]
            main[r] -= ratio*upper[r-1]
            f[r] -= ratio*f[r-1]
        f[R] /= main[R]
        for r in range(R-1, -1, -1):
            f[r] = (f[r]-upper[r]*f[r+1])/main[r]
    raise ValueError


def main():
    for n, angle, expected in [(1, -3/4, 2.182912920043372),
                               (3, -125/128, -15.728684991115088),
                               (7, -507/512, -971.9442951025671)]:
        values = [direct(angle*pi, n, R) for R in (32, 64, 128, 256, 512)]
        print(f"n={n}: " + ", ".join(f"{v:.14g}" for v in values))
        if not all(isfinite(v) and isclose(v,expected,rel_tol=5e-10,abs_tol=1e-11)
                   for v in values[-2:]):
            raise ArithmeticError("finite-wall check differs from expected witness")
    print("PASS: numerical diagnostic only.")


if __name__ == "__main__":
    main()
