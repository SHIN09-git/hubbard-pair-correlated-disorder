#!/usr/bin/env python3
"""Two-parameter contractions for quadratic onsets. No floating-point operations."""
from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"onset"))
from onset import I, C, S, cospi, hull, require, powi, PI


# Centers of (x/pi, Q/pi), grid step 2^-180. No claim about their exact values.
CENTERS = [
    (5, 5427657101995040279313597713785734952145487149857937,
        737571333221699626855609145126615336915974945249477711),
    (9, 3673514574529552659854629074621023567804917471974804,
        723754225035541960907902731399583155823535082060748413)
]
GRID = 1 << 180
RADIUS = F(1, 1 << 130)


class Jet:
    """Complex value, three first partials, and row u of the Hessian (not halved)."""
    __slots__ = ("v", "x", "y", "u", "ux", "uy", "uu")

    def __init__(self, v, x=0, y=0, u=0, ux=0, uy=0, uu=0):
        self.v, self.x, self.y, self.u, self.ux, self.uy, self.uu = map(
            C.box, (v, x, y, u, ux, uy, uu))

    @staticmethod
    def of(z):
        return z if isinstance(z, Jet) else Jet(z)

    def parts(self):
        return self.v, self.x, self.y, self.u, self.ux, self.uy, self.uu

    def real(self):
        require(all(q.y.contains(0) for q in self.parts()), "expected a real jet")
        return tuple(q.x for q in self.parts())

    def __add__(a, b):
        b = Jet.of(b)
        return Jet(*(x+y for x, y in zip(a.parts(), b.parts())))

    __radd__ = __add__

    def __neg__(a):
        return Jet(*(-z for z in a.parts()))

    def __sub__(a, b):
        return a+(-Jet.of(b))

    def __rsub__(a, b):
        return -a+b

    def __mul__(a, b):
        b = Jet.of(b)
        return Jet(a.v*b.v,
                   a.x*b.v + a.v*b.x,
                   a.y*b.v + a.v*b.y,
                   a.u*b.v + a.v*b.u,
                   a.ux*b.v + a.x*b.u + a.u*b.x + a.v*b.ux,
                   a.uy*b.v + a.y*b.u + a.u*b.y + a.v*b.uy,
                   a.uu*b.v + 2*(a.u*b.u) + a.v*b.uu)

    __rmul__ = __mul__

    def compose(a, val, d1, d2):
        b, c = C.box(d1), C.box(d2)*a.u
        return Jet(val, b*a.x, b*a.y, b*a.u, b*a.ux+c*a.x,
                   b*a.uy+c*a.y, b*a.uu+c*a.u)

    def inv(a):
        y = a.v.inv()
        return a.compose(y, -y*y, 2*y*y*y)

    def sqrt(a):
        val = a.real()[0]
        require(val.lo > 0, "strictly positive radicand")
        t = val.sqrt()
        return a.compose(t, 1/(2*t), -1/(4*val*t))

    def __truediv__(a, b):
        return a*Jet.of(b).inv()


def trig(angle, dx, dy, du, err, phase=False):
    """Linear argument with specified slopes in radians and center in pi units."""
    rad = I.exact(4*(abs(dx)+abs(dy))*err)
    expand = hull(-rad, rad)
    c, s = cospi(angle)+expand, cospi(F(1, 2)-angle)+expand
    v, d = (C(c, s), C(-s, c)) if phase else (C(c), C(-s))
    return Jet(v, d*dx, d*dy, d*du, -v*du*dx, -v*du*dy, -v*du*du)


def vertex(n, x0, y0, err=0, slot=0):
    """Along the odd threshold family. Slot 0 shifts every transfer, i only slot i."""
    require(n >= 3 and n % 2 == 1 and 0 <= slot <= n, "odd order and slot")
    require(0 < x0-err and 0 < y0-err and (2*n-1)*(x0+err)+2*(y0+err) < 1,
            "nondegenerate opening and strict lower-order separation")
    k0 = 1-y0-n*x0
    h = F(1, 2)
    E = 4*trig(y0/2, 0, h, 0, err)
    U = (8*(trig(y0, 0, 1, 0, err)-trig(k0, -n, -1, 0, err))).sqrt()
    a = -4*trig(k0/2, -n*h, -h, 0, err)/(E+U)

    # Exponent is b_k * exp(i (r*(x-pi) + l*u)/2), b_0=a.
    # When differentiating separately, l cannot be inferred from r alone.
    phases = {}
    roots = [a]
    table = {(0, 0, 0): Jet(1)}
    for j in range(1, n+1):
        moved = j if slot == 0 else int(j >= slot)
        t = 2*trig((k0+j*(x0-1))/2, (j-n)*h, -h, moved*h, err)
        rad = E*E-4*t*t
        if j < n:
            d = rad.sqrt()
            require(not (d.v.x-U.v.x).contains(0), "intermediate bound pole")
        else:
            require(rad.v.x.contains(0), "edge check")
        source = {}
        for (k, r, l), weight in table.items():
            for sign in (-1, 1):
                z = (k, r+sign, l+sign*int(slot == 0 or j == slot))
                source[z] = source[z]+weight if z in source else weight
        edge = Jet(0)
        table = {}
        for (k, r, l), weight in source.items():
            if (r, l) not in phases:
                phases[r, l] = trig(r*(x0-1)/2, r*h, 0, l*h, err, True)
            z = roots[k]*phases[r, l]
            inv = z.inv()
            coeff = weight/(E+t*(z+inv))
            edge += coeff*(U-t*(z-inv))
            if j < n:
                table[k, r, l] = coeff
        if j == n:
            return edge.real(), E.v.x, U.v.x
        roots.append((-2*t)/(d+E))
        table[j, 0, 0] = edge/(d-U)
    raise ArithmeticError("positive order")


def bound(x):
    return F(max(abs(x.lo), abs(x.hi)), S)


def mid(x):
    return F(x.lo+x.hi, 2*S)


def solve(n, p, q):
    x0, y0 = F(p, GRID), F(q, GRID)
    center = vertex(n, x0, y0)[0]
    box, E, U = vertex(n, x0, y0, RADIUS)
    f = (center[0], center[3]/n)
    J = ((box[1], box[2]), (box[4]/n, box[5]/n))
    det = J[0][0]*J[1][1]-J[0][1]*J[1][0]
    require(not det.contains(0), "transverse intersection")
    a, b, c, d = (mid(y) for row in J for y in row)
    den = a*d-b*c
    A = ((d/den, -b/den), (-c/den, a/den))
    residual = max(bound(sum(row[k]*f[k] for k in range(2))) for row in A)
    lipschitz = max(sum(bound(int(i == j)-sum(A[i][k]*J[k][j] for k in range(2)))
                        for j in range(2)) for i in range(2))
    require(residual < RADIUS/4 and lipschitz < F(1, 2), "contraction")
    require(box[0].contains(0) and box[3].contains(0), "zero consistency")
    require(not box[6].contains(0), "nonzero equal-angle second derivative")
    enlarge = hull(I.exact(-RADIUS), I.exact(RADIUS))
    print("n =", n, "x/pi", (enlarge+x0).fmt(17), "Q/pi", (enlarge+y0).fmt(17))
    print("  U", U.fmt(16), "det", det.fmt(6))
    print("  residual / 2^-130", I.exact(residual/RADIUS).fmt(16),
          "Lipschitz bound", I.exact(lipschitz).fmt(16))
    print("  common second derivative", box[6].fmt(12), flush=True)
    return x0, y0, E, U, box[6]


def rising(x, m):
    return prod(x+i for i in range(m))


def moments(n, A, T):
    alpha = n+F(3, 2)

    def M(i, j=0):
        return F(rising(F(3, 2), i)*rising(n, j), rising(alpha, i+j))

    mean = F(n-1, n*(n+1))
    var = F(4*(n-1), (n+1)**2*(n+2)*(n+3))
    m0 = A*M(2)+T*(mean*M(0, 2))
    m1 = A*M(3)+T*(mean*M(1, 2))
    m2 = (A*A*M(4)+2*A*T*(mean*M(2, 2))+T*T*((mean**2+var)*M(0, 4)))
    D = M(2)-M(1)**2
    slope = -(m1-m0*M(1))/D
    constant = -m0-slope*M(1)
    minimal = m2+constant*m0+slope*m1
    angular = T*T*(var*M(0, 4))
    k = M(4)-M(2)**2-(M(3)-M(1)*M(2))**2/D
    expected = A+T*mean
    check = angular+expected*expected*k
    require(k > 0 and (check-minimal).contains(0), "projection check")
    require(angular.lo > 0 and angular.hi < minimal.lo and minimal.hi < m2.lo,
            "nontrivial irreducible angular contribution")
    print("  EP^2", m2.fmt(10), "angular", angular.fmt(10))
    print("  optimum B/h^2, L/h", constant.fmt(10), slope.fmt(10))
    print("  optimum fraction", (minimal/m2).fmt(16))
    return m2, minimal


def coefficients(n, x, y, E, U, H):
    jets = [vertex(n, x, y, RADIUS, i)[0] for i in range(1, n+1)]
    require(sum(row[3] for row in jets).contains(0), "gradient sum")
    print("  gradients", " ".join(row[3].fmt(4) for row in jets))
    require(all(not row[3].contains(0) for row in jets), "ordered slots")
    V = sum(row[3]*row[3] for row in jets)
    require(V.lo > 0, "order variation")
    diag = sum(row[6] for row in jets)/n
    off = (H-n*diag)/(n*(n-1))
    A, T = H/(2*n*n), (diag-off)/2
    require(A.lo > 0 and T.hi < 0, "indefinite quadratic")
    cone = (-T/A).sqrt()
    z = I.exact(F(n-1, n)).sqrt()/2
    print("  nodal t", cone.fmt(15), "R for half contrast",
          (z*cone/(1+z*cone)).fmt(15))
    print("  V", V.fmt(6), "diag", diag.fmt(6), "off", off.fmt(6))
    print("  A", A.fmt(10), "T", T.fmt(10))
    m2, opt = moments(n, A, T)
    widen = I.exact(4*RADIUS)
    sine = cospi(F(1, 2)-y)+hull(-widen, widen)
    Cn = (2*factorial(n)*(U/E)*(8*sine).sqrt()
          /(U*U*powi(2*PI, n)*rising(F(3, 2), n)))
    leading = Cn*m2
    alpha = n+F(3, 2)
    ratio = m2*(alpha*(alpha+1))/V
    require(leading.lo > 0 and ratio.lo > 0, "strict leading terms")
    require(leading.hi-leading.lo < leading.lo//10**13, "width")
    require(ratio.hi-ratio.lo < ratio.lo//10**13, "width")
    print("  height-one coefficient", leading.fmt(14))
    print("  best local coefficient", (Cn*opt).fmt(14))
    print("  Xi/h^2", ratio.fmt(16), flush=True)


def main():
    for row in CENTERS:
        coefficients(row[0], *solve(*row))
    print("PASS: two local quadratic openings. No global root count.")


if __name__ == "__main__":
    main()
