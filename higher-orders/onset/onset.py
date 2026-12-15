#!/usr/bin/env python3
"""Outward dyadic bounds at a repeated-transfer opening. No numerical packages."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location, module_from_spec
from math import factorial
from pathlib import Path

spec = spec_from_file_location("vertex_verify",
                               Path(__file__).resolve().parents[1]/"on-shell"/"verify.py")
v = module_from_spec(spec)
spec.loader.exec_module(v)
I, C, S, cospi, require = v.I, v.C, v.S, v.cospi, v.require
K, U, E, a = v.K, v.U, v.E, v.a


def hull(lo, hi):
    return I(min(lo.lo, hi.lo), max(lo.hi, hi.hi))


def atan_inverse(m):
    t = sum(F((-1)**j, (2*j+1)*m**(2*j+1)) for j in range(96))
    return hull(I.exact(t), I.exact(t+F(1, 193*m**193)))


PI = 16*atan_inverse(5)-4*atan_inverse(239)


def powi(x, n):
    out = I.exact(1)
    for _ in range(n):
        out = out*x
    return out


def bracket(bits=174):
    lo, hi = v.QLO, v.QHI
    require((4*cospi(lo/2)-E).lo > 0 and (4*cospi(hi/2)-E).hi < 0, "Q bracket")
    for _ in range(bits):
        mid = (lo+hi)/2
        diff = 4*cospi(mid/2)-E
        require(diff.lo > 0 or diff.hi < 0, "unresolved Q bisection")
        if diff.lo > 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


class Dual:
    """Complex box and first derivative with respect to a common angle in radians."""
    def __init__(self, value, slope=0):
        self.v = C.box(value)
        self.d = C.box(slope)

    @staticmethod
    def of(x):
        return x if isinstance(x, Dual) else Dual(x)

    def __add__(self, other):
        z = self.of(other)
        return Dual(self.v+z.v, self.d+z.d)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.v, -self.d)

    def __sub__(self, other):
        return self + (-self.of(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        z = self.of(other)
        return Dual(self.v*z.v, self.d*z.v+self.v*z.d)

    __rmul__ = __mul__

    def inv(self):
        inv = self.v.inv()
        return Dual(inv, -self.d*inv*inv)

    def __truediv__(self, other):
        return self*self.of(other).inv()

    def __rtruediv__(self, other):
        return self.inv()*other


def vertex(n, k0, kerr, x0, xerr, energy, u_dual, a_dual, kdot, qdot):
    """K/pi in k0 +/- kerr. x/pi in x0 +/- xerr; q=qdot*(x-pi).
    All center angles and errors are dyadic. Differentiate in radians.
    """
    def phase(index, base, base_error):
        t = (base+index*(x0-1))/2
        rad = I.exact(2*(abs(index)*xerr+base_error))
        expand = hull(-rad, rad)   # pi/2 < 2
        return cospi(t)+expand, cospi(F(1, 2)-t)+expand

    phases = {}
    for r in range(-n, n+1):
        x, y = phase(r*qdot, 0, 0)
        phases[r] = Dual(C(x, y), C(-y*r*qdot/2, x*r*qdot/2))

    # A state (k,r) is chi_{b_k w^r}; k=0 uses the incoming a.
    roots = [a_dual]
    table = {(0, 0): Dual(1)}
    for j in range(1, n+1):
        x, y = phase(j*qdot, k0, kerr)
        zprime = kdot+j*qdot
        t = Dual(2*x, -zprime*y)
        s = energy*energy-16*x*x
        if j < n:
            require(s.lo > 0, "closed intermediate")
            root = s.sqrt()
            require((root-u_dual.v.x).lo > 0 or (root-u_dual.v.x).hi < 0, "bound pole")
            d = Dual(root, 8*zprime*x*y/root)
        else:
            require(s.contains(0), "target is an edge")
        source = {}
        for (k, r), weight in table.items():
            for u in [r-1, r+1]:
                source[k, u] = source.get((k, u), Dual(0)) + weight
        boundary = Dual(0)
        table = {}
        for (k, r), weight in source.items():
            z = roots[k]*phases[r]
            inv = z.inv()
            lam = t*(z+inv)+energy
            coeff = weight/lam
            boundary += coeff*(u_dual-t*(z-inv))
            if j < n:
                table[k, r] = coeff
        require(boundary.v.y.contains(0) and boundary.d.y.contains(0), "reality")
        if j == n:
            return boundary.v.x, boundary.d.x
        roots.append((-2*t)/(d+energy))
        table[j, 0] = boundary/(d-u_dual)
    raise ValueError("positive order required")


def evaluate(n, qlo, qhi):
    require(n % 2 == 1, "odd opening required")
    xleft, xright = (1-K-qhi)/n, (1-K-qlo)/n
    steps = 1 << 174
    x0 = F((xleft*steps)//1, steps)
    err = xright-x0
    require(0 <= err < F(2, steps), "angle bracket")
    for j in range(1, n):
        require(j*xright < (1-K if j % 2 else K)-qhi,
                "lower-order support not separated")
    b, slope = vertex(n, K, 0, x0, err, E, Dual(U), Dual(a), 0, 1)
    return b, slope/n


def coefficients(n, qlo, qhi):
    B, L = evaluate(n, qlo, qhi)
    sinQ = hull(cospi(F(1, 2)-qlo), cospi(F(1, 2)-qhi))
    cosQ = hull(cospi(qlo), cospi(qhi))
    r = PI*hull(I.exact(1-K-qhi), I.exact(1-K-qlo))
    g = I.exact(1)
    for i in range(n):
        g *= F(2, 2*i+3)  # Gamma(3/2) / Gamma(n+3/2)
    const = 2*factorial(n)*(U/E)*g*(8*sinQ).sqrt()/(U*U*powi(2*PI, n))
    A = const*B*B
    c = (2*L/B - cosQ/(4*sinQ) - 8*sinQ/(U*U))*F(3, 2*n+3)
    Av = A*powi(PI*n/r, n)
    cv = c-n/r
    return B, L, A, c, Av, cv


def main():
    lo, hi = bracket()
    print("Q/pi", hull(I.exact(lo), I.exact(hi)).fmt(24))
    for n in (1, 3, 5, 7, 9, 11, 13):
        result = coefficients(n, lo, hi)
        print("n =", n)
        for key, x in zip(("B*", "L", "A", "c", "Av", "cv"), result):
            print(" ", key, x.fmt(16))
            require(x.lo > 0 or x.hi < 0, "zero not excluded")
            require(x.hi-x.lo < max(abs(x.lo), abs(x.hi))//10**20, "relative width")
    print("PASS: edge coefficients, not full integrals or lifetimes.")


if __name__ == "__main__":
    main()
