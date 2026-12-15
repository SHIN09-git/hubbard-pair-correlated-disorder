#!/usr/bin/env python3
"""Two-scale point diagnostics using all six orderings. Not an integral estimate."""
from math import sin, cos, sqrt, pi, hypot
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"edge"))
from check import B3


def test(delta, eta_ratio):
    k, Q = (pi+delta)/2, (pi-3*delta)/2
    E = 4*cos(Q/2)
    U = sqrt(8*(cos(Q)-cos(k)))
    v = 4*sin(k)/E
    a = -4*cos(k/2)/(E+U)
    FB = 2*(1-a*a)**2/(1-2*a*a*cos(k)+a**4)
    Bstar = 2*(U/E)/sin(k/2)**2
    C = (U/E)*sqrt(8*sin(Q))*FB**4*Bstar**2/((2*pi)**3*U**2*v**4)
    errors = []
    for j in (8, 12, 16, 20):
        r = 2.**(-j)
        d = r**(9/8)/4
        u, y, z = r+11*d/16, r+5*d/16, 3*d/32
        rho = u-y-z
        g = eta_ratio*d
        q = [-2*k+u, 2*k-y, -pi+delta-z]
        B = B3(k, U, q, v*g)
        D = sqrt(16*sin(Q-rho/2)*sin(rho/2))
        actual = 36*(U/E)*D*abs(B)**2/((2*pi)**3*(D*D+U*U))
        corner = C*sqrt(rho)*abs(1/(u-y+1j*g)+1/(u-z+1j*g))**2/hypot(u, g)**2
        errors.append(abs(actual/corner-1))
    print(f"delta/pi={delta/pi:.5f} g/l={eta_ratio} |ratio-1|:",
          " ".join(f"{x:.4g}" for x in errors))
    if not (errors[-1] < 0.001 and errors[-1] < errors[0]/20):
        raise ArithmeticError("two-scale comparison")


if __name__ == "__main__":
    for delta in (pi/12, pi/6, pi/4):
        for ratio in (0, 0.5, 1):
            test(delta, ratio)
    print("PASS: binary64 point controls; spectral weights cancel in the ratio.")
