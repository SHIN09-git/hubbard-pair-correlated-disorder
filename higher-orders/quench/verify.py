#!/usr/bin/env python3
"""Exact dyadic verification for the examples and the averaged startup term.

The interval class and dyadic cosine routine are shared with the on-shell note.
All inputs to the certificate are integers or rational numbers. No packages.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec


spec = spec_from_file_location("vertex_verify",
                               Path(__file__).resolve().parents[1]/"on-shell"/"verify.py")
v = module_from_spec(spec)
spec.loader.exec_module(v)
I, S, cospi, require = v.I, v.S, v.cospi, v.require


def hull(a,b):
    return I(min(a.lo,b.lo),max(a.hi,b.hi))


def sq(x):
    return x*x


def powi(x,n):
    z = I.exact(1)
    for _ in range(n):
        z = z*x
    return z


def atan_unit_inverse(m):
    # Alternating atan series, 80 terms.
    p = sum(F((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(80))
    return hull(I.exact(p),I.exact(p+F(1,161*m**161)))


PI = 16*atan_unit_inverse(5)-4*atan_unit_inverse(239)
K = F(1,4)               # angles in units of pi
U = I.exact(F(3,2))
DELTA = F(1,32)
C, SN = cospi(K/2), cospi((1-K)/2)
E = (sq(U)+16*sq(C)).sqrt()
A = -4*C/(E+U)
N = 64


def sincos(x):
    # Taylor through degree 26. Remainder <= (1/10)^27 / 27!.
    require(x.inside(-F(1,10),F(1,10)), "Taylor range")
    r = I.exact(F(1,10**27*factorial(27)))
    rem = hull(-r,r)
    sn = sum(((-1)**i*powi(x,2*i+1)/factorial(2*i+1) for i in range(13)),
             I.exact(0))
    cs = sum(((-1)**i*powi(x,2*i)/factorial(2*i) for i in range(14)),
             I.exact(0))
    return sn+rem,cs+rem


def startup(b1,b2,cosqhalf):
    # b1,b2 are 2*t(P1), 2*t(P2) with signed, unfolded momenta.
    e1sq = sq(U)+sq(b1)
    e1 = e1sq.sqrt()
    a1 = -b1/(e1+U)
    z = A*a1
    f2 = 4*sq(U)/(E*e1)*sq((1-sq(z))/(1-2*z*cosqhalf+sq(z)))
    d2 = sq(b2)-e1sq
    require(d2.lo>0, "startup path closed")
    B = 1-sq(b1)*sq(b2)/(16*e1sq)
    kernel = 8*powi(U/e1,3)*d2.sqrt()/((d2+sq(U))*sq(B))
    return f2*kernel/sq(E-e1)


def geometry():
    lo,hi = F(49,1024),F(51,1024)
    require((4*cospi(lo/2)-E).lo>0 and (E-4*cospi(hi/2)).lo>0,"Q enclosure")
    for j in range(1,8):
        require(j*DELTA < (K if j%2==0 else 1-K)-hi,"earlier order")
    require(8*DELTA > K-lo,"eighth opening")
    b1 = hull(4*cospi((1-K+DELTA)/2),4*cospi((1-K-DELTA)/2))
    b2 = hull(4*cospi((K+2*DELTA)/2),4*cospi((K-2*DELTA)/2))
    e1 = (sq(U)+sq(b1)).sqrt()
    require(0<b1.lo<=b1.hi<e1.lo<=e1.hi<b2.lo<=b2.hi<E.lo,
            "separated geometry")
    print("K/pi=1/4; U=3/2; delta/pi=1/32; n=8")
    print("2|t1|, E1, 2|t2|, E:",b1.fmt(6),e1.fmt(6),b2.fmt(6),E.fmt(6))
    # One common dyadic envelope covers delta/pi in {1/20,3/100,1/100}.
    # Need first transfer closed; 13/256 is slightly larger than 1/20.
    d = F(13,256)
    k = F(3,4)
    u = I.exact(F(7,2))
    e = (sq(u)+16*sq(cospi(k/2))).sqrt()
    x1 = hull(4*cospi((1-k+d)/2),4*cospi((1-k-d)/2))
    x2 = hull(4*cospi((k+2*d)/2),4*cospi((k-2*d)/2))
    e1 = (sq(u)+sq(x1)).sqrt()
    require(0<x1.lo<=x1.hi<e.lo<=e.hi<e1.lo and 0<x2.lo<=x2.hi<e.lo,
            "base examples")
    print("K/pi=3/4; U=7/2; 0<delta/pi<=13/256: both fourth-order terms zero")


    # A disconnected two-arc spectrum where both terms are positive.
    k,q,d = F(15,16),F(1,4),F(1,128)
    e = (4+16*sq(cospi(k/2))).sqrt()
    def edge(center,width):
        require(0<center-width<center+width<2 and abs(center-1)>width,"arc shape")
        sgn = 1 if center<1 else -1
        return hull(4*sgn*cospi((center-width)/2),4*sgn*cospi((center+width)/2))
    p,m = edge(k+q,d),edge(k-q,d)
    pp,mm,pm = edge(k+2*q,2*d),edge(k-2*q,2*d),edge(k,2*d)
    for first,second in ((p,pp),(m,mm)):
        bound = (4+sq(first)).sqrt()
        require(0<first.lo<=first.hi<e.lo<=e.hi<bound.lo<=bound.hi<second.lo,
                "two positive contributions")
    require(0<pm.lo<=pm.hi<e.lo,"mixed transfers")
    print("K/pi=15/16; U=2; arcs around +/- pi/4 of radius pi/128: both terms positive")


def complex_majorant():
    # For x,y in complex disks |x|,|y|<=2 pi DELTA, full details in CERTIFICATE.md.
    def triple_remainder(z):
        return sq(z)/(2*(1-z/3))
    r = PI*DELTA
    db1 = 4*(C*r+triple_remainder(r))
    db2 = 4*(SN*2*r+triple_remainder(2*r))
    qcos = r+triple_remainder(r)
    b1,b2 = 4*SN,4*C
    a1,a2 = b1+db1,b2+db2
    dev1,dev2 = db1*(2*b1+db1),db2*(2*b2+db2)
    c1 = sq(b1)+sq(U)
    c2 = sq(b2)-c1
    low,high = c1-dev1,c1+dev1
    dlow,dhigh = c2-dev1-dev2,c2+dev1+dev2
    require(low.lo>0 and dlow.lo>0,"root disks")
    e1low,e1high = low.sqrt(),high.sqrt()
    gap = E-e1high
    z = (-A)*a1/(U+e1low)
    fden = 1-2*z*qcos-sq(z)
    ratio = sq(b1)/c1+sq(U)*dev1/(c1*low)
    B = 1-ratio*sq(a2)/16
    require(min(gap.lo,fden.lo,B.lo)>0,"analytic denominators")
    f2 = 4*sq(U)/(E*e1low)*sq((1+sq(z))/fden)
    kernel = 8*powi(U/e1low,3)*dhigh.sqrt()/((dlow+sq(U))*sq(B))
    bound = f2*kernel/sq(gap)
    require(bound.hi<100*S,"majorant")
    print("analytic modulus majorant:",bound.fmt(6),"at radius 2")


def nodes():
    for j in range(N):
        theta = F(2*j+1,2*N)
        z = cospi(theta)
        # Fejer-I weights normalized for the average, not the integral.
        w = (1-sum(2*cospi(2*k*theta)/(4*k*k-1) for k in range(1,N//2)))/N
        require(w.lo>0,"weight sign")
        sx,cx = sincos((PI*DELTA/2)*z)
        yield w,sx,cx


def main():
    geometry()
    complex_majorant()
    ns = list(nodes())
    require(sum(z[0] for z in ns).contains(1),"weight normalization")
    g = I.exact(0)
    for wx,sx,cx in ns:
        s1,c1 = SN*cx+C*sx, C*cx-SN*sx
        for wy,sy,cy in ns:
            g += wx*wy*startup(-4*s1,-4*(c1*cy-s1*sy),-sx)
    # Uniform analytic bound 100, slice Taylor tail <= 2*100/2^N.
    # Exactness to degree N-1 and positive weights give <= 8*100/2^N in 2D.
    err = I.exact(F(800,2**N))
    val = g+hull(-err,err)
    require(val.lo>0 and val.hi-val.lo<S//10**16,"positive narrow enclosure")
    print("G_start variance-normalized:",val.fmt(18))
    print("G_start height one:",(val*DELTA**2).fmt(21))
    print("delta -> 0 variance-normalized:",startup(-4*SN,-4*C,I.exact(0)).fmt(18))
    print("PASS: geometric and quadrature certificate; not finite-time evolution.")


if __name__=="__main__":
    main()
