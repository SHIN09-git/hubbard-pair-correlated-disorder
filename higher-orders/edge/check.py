#!/usr/bin/env python3
"""Numerical cross-checks for the simultaneous-touch theorem (standard library).

The trigonometric calculations here are floating point, not interval proofs.
"""
import cmath
import math
from itertools import permutations

pi, sin, cos, sqrt = math.pi, math.sin, math.cos, math.sqrt


def B3(K, U, q, eta):
    """Reduced symmetrized vertex, J=1. Same eta in both intermediate solves."""
    E = sqrt(U*U+16*cos(K/2)**2)
    Z = E+1j*eta
    a = -4*cos(K/2)/(E+U)
    ans = 0j
    for order in permutations(q):
        P = K
        terms = [(1+0j, a)]
        for j, transfer in enumerate(order, 1):
            P += transfer
            t = 2*cos(P/2)
            w = cmath.exp(0.5j*transfer)
            out = []
            total = 0j
            if j < 3:
                d = cmath.sqrt(Z*Z-4*t*t)
            for c, b in terms:
                for z in (b*w, b/w):
                    lam = (Z if j < 3 else E)+t*(z+1/z)
                    total += c*(U-t*(z-1/z))/lam
                    if j < 3:
                        out.append((c/lam,z))
            if j < 3:
                terms = out+[(total/(d-U),-2*t/(Z+d))]
            else:
                ans += total
    return ans/6


def simpson(f, n=16384):
    return math.fsum(f(k/n)*(1 if k in (0,n) else 2+2*(k % 2))
                     for k in range(n+1))/(3*n)


def integrals():
    # Catalan = -4 integral_0^1 x log(x)/(1+x^4) dx; the power x=t^6
    # removes the troublesome first derivative at the left end.
    G = simpson(lambda t: -144*t**11*math.log(t)/(1+t**24) if t else 0.)
    if abs(G-0.915965594177219) > 2e-12:
        raise ArithmeticError("Catalan constant")
    diag = 2*pi/(3*sqrt(2))*(4-pi/2-math.log(2))
    cross = 8*sqrt(2)*pi*(1-pi/8-math.log(2)/4-G/4-pi*pi/64)
    fun = lambda y: (1+y+y*y)/((1+y)*(1+y*y))
    diag2 = 4*pi/(3*sqrt(2))*simpson(lambda y: 2*y*fun(y))
    cross2 = 8*sqrt(2)*pi*simpson(lambda y: (y-math.atan(y))*fun(y))
    if max(abs(diag-diag2),abs(cross-cross2))>1e-10:
        raise ArithmeticError("quadrature cross-check")
    det_d = 2*pi*(4*sqrt(2)-5)/3
    det_c = 8*pi*(sqrt(2)-1-2*math.log((1+sqrt(2))/2))
    # x = y^4 smooths the logarithmic endpoint in the cross integral.
    det_c2 = 2*pi*simpson(lambda y: -16*y**7*math.log(y)/(1+y**4)**1.5 if y else 0.)
    det_d2 = (4/3)*simpson(lambda y: 2*y**4/((y*y+(1-y)**2)**2*
                                              (y*y+2*(1-y)**2)))
    if max(abs(det_c2-det_c),abs(det_d2-det_d))>1e-10:
        raise ArithmeticError("one-sided constants")
    print(f"regulator: diagonal={diag:.11f}, cross={cross:.11f}, sum={diag+cross:.11f}")
    print(f"detuning: diagonal={det_d:.11f}, cross={det_c:.11f}, sum={det_d+det_c:.11f}")
    return diag+cross,det_d+det_c


def constants(delta, I, I_det):
    K = (pi+delta)/2
    Q = (pi-3*delta)/2
    E = 4*cos(Q/2)
    U = sqrt(E*E-16*cos(K/2)**2)
    v = 4*sin(K)/E
    a = -4*cos(K/2)/(E+U)
    FB = 2*(1-a*a)**2/(1-2*a*a*cos(K)+a**4)
    Bstar = 2*(U/E)/sin(K/2)**2
    pref = FB**2*Bstar/6
    C = (U/E)*sqrt(8*sin(Q))*FB**4*Bstar**2*I/((2*pi)**3*U**2*v**3.5)
    Cdet = C*I_det/(I*sqrt(v))
    print(f"delta/pi={delta/pi:.7f}, K/pi={K/pi:.7f}, Q/pi={Q/pi:.7f}, "
          f"U={U:.10f}, v={v:.10f}, C_reg={C:.11f}, C_det={Cdet:.11f}")
    return K, U, v, pref


def check():
    I, I_det = integrals()
    for delta in (pi/12,pi/6,pi/4):
        K, U, v, pref = constants(delta,I,I_det)
        for x,y,z in [(1,0.2,0.3), (2,0.1,1.5), (0.6,0.31,0.04)]:
            predicted = pref/(-x+1j)*(1/(x-y+1j)+1/(x-z+1j))
            errors = []
            for eta in (1e-3,1e-4,1e-5,1e-6):
                h = eta/v
                q = [-2*K+h*x, 2*K-h*y, -pi+delta-h*z]
                actual = eta**2*B3(K,U,q,eta)
                errors.append(abs(actual/predicted-1))
            print("  scaled-vertex relative errors:", " ".join(f"{e:.3g}" for e in errors))
            if not errors[-1] < 2e-4 or not errors[-1] < errors[0]*0.02:
                raise ArithmeticError("scaled vertex check")
            # Narrow the half-width by epsilon at fixed k,Q: alpha=eps, beta=2 eps.
            det = pref/(-x-2)*(1/(x-y+1)+1/(x-z+1))
            errors2 = []
            for eps in (1e-3,1e-4,1e-5,1e-6):
                q = [-2*K+eps*(x+2), 2*K-eps*(1+y), -pi+delta-eps*(1+z)]
                actual = (v*eps)**2*B3(K,U,q,0)
                errors2.append(abs(actual/det-1))
            print("  detuned-vertex relative errors:", " ".join(f"{e:.3g}" for e in errors2))
            if not errors2[-1] < 2e-4 or not errors2[-1] < errors2[0]*0.02:
                raise ArithmeticError("detuned vertex check")
    print("PASS: synthetic corner, not finite-W dynamics.")


if __name__ == "__main__":
    check()
