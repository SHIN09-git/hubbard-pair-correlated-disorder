#!/usr/bin/env python3
"""Existence and local simplicity of six tunable high-pass edge cancellations."""
from onset import F, I, Dual, hull, cospi, vertex, require, factorial, powi, PI

# Adjacent dyadic endpoints delta/pi = (j,j+1) / 2^160.
ROOTS = [
    (3, F(7, 16), 9678436403345341497387877419438400343520486052),
    (4, F(31, 64), 3741065199338623816132189541336918929568747201),
    (5, F(31, 64), 4394429824568323846779574362119006762134529029),
    (7, F(7, 16), 4736585144472551919782467404583581399388095833),
    (8, F(31, 64), 326156687045887646956981890931091006269530926),
    (8, F(31, 64), 2002091291255587372528841211401031700771346676),
]


def along(n, q, lo, hi, move):
    # q is Q/pi here. x, k and Q are angles in units of pi.
    sign = 1 if n % 2 else -1
    x0, err = (lo+hi)/2, (hi-lo)/2
    k0 = 1-q-n*x0 if sign > 0 else q+n*x0
    kdot = -sign*n if move else 0
    kerr = n*err
    require(0 < q < k0-kerr and k0+kerr < 1, "incoming momentum")
    require(0 < lo <= hi and (2*n-1)*hi < 1-2*q, "strict first opening")
    rad = I.exact(4*kerr)
    widen = hull(-rad, rad)
    ck = cospi(k0)+widen
    sk = cospi(F(1, 2)-k0)+widen
    c = cospi(k0/2)+widen
    s = cospi((1-k0)/2)+widen
    E = 4*cospi(q/2)
    U = (8*(cospi(q)-ck)).sqrt()
    require(U.lo > 0, "repulsive")
    u = Dual(U, 4*sk*kdot/U)
    a = Dual(-4*c, 2*s*kdot)/(u+E)
    B, slope = vertex(n, k0, kerr, x0, err, E, u, a, kdot, sign)
    return B, slope, E, U


def main():
    for n, q, j in ROOTS:
        lo, hi = F(j, 1 << 160), F(j+1, 1 << 160)
        left = along(n, q, lo, lo, True)[0]
        right = along(n, q, hi, hi, True)[0]
        require((left*right).hi < 0, "no sign change")
        B, D, E, U = along(n, q, lo, hi, True)
        b, d, _, _ = along(n, q, lo, hi, False)
        L = d/n
        require(B.contains(0) and b.contains(0), "enclosure failure")
        require(D.lo > 0 or D.hi < 0, "not transverse")
        require(L.lo > 0 or L.hi < 0, "not a first-degree amplitude")
        g = I.exact(1)
        for i in range(n):
            g *= F(2, 2*i+3)
        norm = (2*factorial(n)*(U/E)*g*(8*cospi(F(1, 2)-q)).sqrt()
                /(U*U*powi(2*PI, n)))
        A = norm*L*L*F(15, (2*n+3)*(2*n+5))
        require(A.lo > 0, "zero coefficient")
        print("n", n, "Q/pi", q, "delta_c/pi", hull(I.exact(lo), I.exact(hi)).fmt(18))
        print("  endpoint signs", "+" if left.lo > 0 else "-", "+" if right.lo > 0 else "-")
        print("  U", U.fmt(12), "D", D.fmt(8), "L", L.fmt(8))
        print("  flat anomalous coefficient", A.fmt(12))
    print("PASS: six isolated simple roots in their own brackets; no global count.")


if __name__ == "__main__":
    main()
