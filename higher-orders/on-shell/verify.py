#!/usr/bin/env python3
"""Exact-outward dyadic enclosures for the clean, symmetrized on-shell amplitude.

No packages, data files, floating point, or network needed. Angles in units of pi.
All rows in this script use J = 1, U = 7/2, K = 3*pi/4.
"""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache

S = 1 << 384


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def ceil(a, b):
    return -((-a) // b)


class I:
    """Closed interval [lo/S,hi/S] with integer lo and hi."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        require(type(lo) is int and type(hi) is int and lo <= hi, "interval endpoints")
        self.lo, self.hi = lo, hi

    @classmethod
    def exact(cls, a):
        if isinstance(a, cls):
            return a
        require(isinstance(a, (int, F)), "no float input")
        a = F(a)
        return cls(a.numerator*S//a.denominator, ceil(a.numerator*S, a.denominator))

    def __add__(self, other):
        y = I.exact(other)
        return I(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-I.exact(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        y = I.exact(other)
        p = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(p)//S, ceil(max(p), S))

    __rmul__ = __mul__

    def inv(self):
        require(self.lo > 0 or self.hi < 0, "division by interval containing zero")
        return I(S*S//self.hi, ceil(S*S, self.lo))

    def __truediv__(self, other):
        return self * I.exact(other).inv()

    def __rtruediv__(self, other):
        return self.inv() * other

    def sqrt(self):
        require(self.lo >= 0, "negative root")
        a = isqrt(S*self.lo)
        b = isqrt(S*self.hi)
        return I(a, b + (b*b != S*self.hi))

    def contains(self, a):
        return self.lo <= F(a)*S <= self.hi

    def inside(self, lo, hi):
        return F(lo)*S < self.lo and self.hi < F(hi)*S

    def fmt(self, digits=15):
        den = 10**digits

        def one(x):
            return ("-" if x < 0 else "") + f"{abs(x)//den}.{abs(x)%den:0{digits}d}"
        return "[" + one(self.lo*den//S) + ", " + one(ceil(self.hi*den, S)) + "]"


class C:
    """Complex boxes, built only from real intervals."""
    __slots__ = ("x", "y")

    def __init__(self, x, y=0):
        self.x, self.y = I.exact(x), I.exact(y)

    @classmethod
    def box(cls, z):
        return z if isinstance(z, cls) else cls(z)

    def __add__(self, z):
        z = C.box(z)
        return C(self.x+z.x, self.y+z.y)

    __radd__ = __add__

    def __neg__(self):
        return C(-self.x, -self.y)

    def __sub__(self, z):
        return self + (-C.box(z))

    def __rsub__(self, z):
        return -self + z

    def __mul__(self, z):
        z = C.box(z)
        return C(self.x*z.x - self.y*z.y, self.x*z.y + self.y*z.x)

    __rmul__ = __mul__

    def conj(self):
        return C(self.x, -self.y)

    def inv(self):
        det = self.x*self.x + self.y*self.y
        require(det.lo > 0, "complex inverse")
        return self.conj()*det.inv()

    def __truediv__(self, z):
        return self * C.box(z).inv()


@lru_cache(maxsize=None)
def cospi(t):
    """Outward cos(pi*t) by symmetry and half angles for any dyadic t."""
    t = F(t) % 2
    require(t.denominator & (t.denominator-1) == 0, "non-dyadic angle")
    if t > 1:
        return cospi(2-t)
    if t > F(1, 2):
        return -cospi(1-t)
    if t == 0:
        return I.exact(1)
    if t == F(1, 2):
        return I.exact(0)
    return ((1+cospi(2*t))/2).sqrt()


K, U = F(3, 4), I.exact(F(7, 2))
t0 = 2*cospi(K/2)
E = (U*U + 4*t0*t0).sqrt()
a = -2*t0/(E+U)
QLO, QHI = F(49, 256), F(197, 1024)


def phase(q):
    return C(cospi(q/2), cospi((1-q)/2))


def kernel(z, t):
    # lambda_t(z) and the unnormalized outgoing form ell_t(chi_z).
    zi = z.inv()
    lam = (z + zi)*t + E
    ell = (C(U) - (z-zi)*t) / lam
    return lam, ell


def amplitude(q, n):
    # Equal transfers: all n! orderings are the same; the symmetrized
    # amplitude is their arithmetic mean, not their sum.
    w = phase(q)
    terms = [(C(a), C(1))]
    for j in range(1, n+1):
        t = 2*cospi((K+j*q)/2)
        s = E*E - 4*t*t
        if j < n:
            require(s.lo > 0, "open intermediate channel")
            d = s.sqrt()
            require((d-U).lo > 0 or (d-U).hi < 0, "intermediate bound pole")
        else:
            require(s.hi < 0, "final channel not open")
        regular = []
        boundary = C(0)
        for z, coeff in terms:
            for v in (z*w, z*w.conj()):
                lam, ell = kernel(v, t)
                boundary += coeff*ell
                if j < n:
                    regular.append((v, coeff/lam))
        require(boundary.y.contains(0), "imaginary cancellation")
        if j == n:
            return boundary.x, (-s).sqrt()
        terms = regular + [(C(-2*t/(E+d)), boundary/(d-U))]
    raise ArithmeticError("need n >= 1")


def order(q0):
    for m in range(1, 100):
        d = 1-K if m % 2 else K
        reach = m*(1-q0)
        if reach > d-QLO:
            return m
        require(reach < d-QHI, "insufficient separation from threshold")
    raise ArithmeticError("increase search cap")


def check():
    require((4*cospi(QLO/2)-E).lo > 0 and (E-4*cospi(QHI/2)).lo > 0,
            "bad Q bracket")
    print("E =", E.fmt(), " Q/pi in", QLO, QHI)
    b, _ = amplitude(-K, 1)
    closed_form = 2*(U/E)/(1-16*cospi(K/2)*cospi(K/2)/(E*E))
    require((b-closed_form).contains(0) and b.hi-b.lo < S//10**50, "n=1 test")
    print("n=1 normalization checked at q=-K:", b.fmt())
    for q0, q, n in [(F(95,100), -F(125,128), 3),
                     (F(97,100), -F(125,128), 3),
                     (F(99,100), -F(507,512), 7)]:
        require(q0 < abs(q) < 1 and order(q0) == n, "bad support witness")
        b, D = amplitude(q, n)
        require(b.lo > 0 or b.hi < 0, "zero not excluded")
        require(b.hi-b.lo < S//10**40, "insufficient numerical precision")
        local = 2*(U/E)*D*b*b/(D*D + U*U)
        require(local.lo > 0, "nonpositive local kernel")
        print(f"q0/pi={q0}, q/pi={q}, n={n}: B={b.fmt()}, D={D.fmt()}, "
              f"local={local.fmt()}")
    print("PASS: open, regular witnesses; not integrated rates or lifetimes.")


if __name__ == "__main__":
    check()
