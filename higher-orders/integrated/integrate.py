"""Binary64 cubature of the integrated symmetrized clean on-shell weights."""
import argparse
import ctypes
import subprocess
import tempfile
from collections import Counter
from fractions import Fraction
from math import acos, cos, factorial, gamma, pi, sqrt, fsum, prod, isclose
from pathlib import Path

import numpy as np
from scipy.special import roots_jacobi


K = 3*pi/4
U = 3.5
E = sqrt(U**2 + 16*cos(K/2)**2)
Q = 2*acos(E/4)
R0 = pi-K-Q
CASES = [(3, 0.05*pi), (3, 0.03*pi), (7, 0.01*pi)]


def load_lib(path):
    lib = ctypes.CDLL(str(Path(path).resolve()))
    scalar = ctypes.c_int
    pointer = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    lib.amplitudes.restype = scalar
    lib.amplitudes.argtypes = [scalar, scalar, scalar, scalar, pointer, pointer]
    return lib


def amplitude(lib, q, R, ordered=False):
    q = np.ascontiguousarray(q, dtype=np.float64)
    rows, n = q.shape
    out = np.zeros(rows)
    if lib.amplitudes(n, rows, R, int(ordered), q, out):
        raise RuntimeError("amplitude call failed")
    if not np.isfinite(out).all():
        raise FloatingPointError("nonfinite amplitude")
    return out


def box_to_simplex(v):
    c = np.cumprod(1-v, axis=1)
    y = v.copy()
    y[:, 1:] *= c[:, :-1]
    return y, c[:, -1]


def cubature_points(n, order):
    """Tensor product in Duffy coordinates for Dirichlet(1,...,1,3/2)."""
    nodes, weights = [], []
    for i in range(n):
        x, w = roots_jacobi(order, n-i-0.5, 0)
        nodes.append((x+1)/2)
        weights.append(w/w.sum())
    size, chunk = order**n, 32768
    for lo in range(0, size, chunk):
        ids = np.arange(lo, min(size, lo+chunk))
        points = np.empty((len(ids), n))
        w = np.ones(len(ids))
        for j in range(n-1, -1, -1):
            idx = ids % order
            points[:, j] = nodes[j][idx]
            w *= weights[j][idx]
            ids //= order
        yield (*box_to_simplex(points), w)


def weights(lib, n, delta, R, points, ordered=False):
    y, rest, w = points
    h = n*delta-R0
    assert 0 < h < min(2*Q, 2*delta)
    assert (n-1)*delta < K-Q
    q = -pi+delta-h*y
    rho = rest*h
    b = amplitude(lib, q, R, ordered)
    d = np.sqrt(8*np.sin(Q-rho/2)*np.sinc(rho/(2*pi)))
    integrand = b*b*d/(U**2 + d*d*rho)
    norm = (2*factorial(n)*U/E * h**(n+0.5) / (2*pi)**n
            * gamma(1.5)/gamma(n+1.5))
    base = norm*fsum(integrand*w)
    return base, base*(pi/delta)**n


def partitions(k, n, limit):
    if n == 0:
        if k == 0:
            yield ()
        return
    for j in range(min(k, limit), (k-1)//n, -1):
        for tail in partitions(k-j, n-1, j):
            yield (j, *tail)


def angular_rule(n, s):
    y, weights = [], []
    for j in range(s+1):
        coeff = Fraction((-1)**(s-j)*(n+2*j)**(2*s+1)*factorial(n-1),
                         4**s*factorial(s-j)*factorial(n+s+j))
        for b in partitions(j, n, j):
            count = factorial(n) // prod(factorial(x) for x in Counter(b).values())
            y.append([(2*i+1)/(n+2*j) for i in b])
            weights.append(count*coeff)
    assert sum(weights) == 1
    nodes = np.array(y)
    w = np.array([float(x) for x in weights])
    # Permutation-invariant power sums have elementary Dirichlet moments.
    for power in range(1, min(2*s+1, 8)+1):
        actual = fsum(np.sum(nodes**power, axis=1)*w)
        exact = n*factorial(n-1)*factorial(power)/factorial(n-1+power)
        assert abs(actual-exact) < 2e-9
    return nodes, w


def gm_points(n, order, s):
    y, a = angular_rule(n, s)
    x, w = roots_jacobi(order, n-1, 0.5)
    rest = (x+1)/2
    y = (y[:, None, :]*(1-rest[None, :, None])).reshape((-1, n))
    return y, np.tile(rest, len(a)), np.outer(a, w/w.sum()).ravel()


def product_rule(lib, n, d, R, order):
    sym, ordered, masses = [], [], []
    for points in cubature_points(n, order):
        sym.append(weights(lib, n, d, R, points)[0])
        ordered.append(weights(lib, n, d, R, points, ordered=True)[0])
        masses.append(fsum(points[2]))
    assert abs(fsum(masses)-1) < 2e-13
    a, b = fsum(sym), fsum(ordered)
    return a, b


def run(lib, long, full):
    from independent import compare
    compare(lib, amplitude, CASES, R0)
    reference = [0.00137279793675, 4.87152353754e-5, 1.72073775487e-11]
    coherent = [0.5404245572, 0.9327802160, 0.7552866790]
    for (n, d), goal, target_ratio in zip(CASES, reference, coherent):
        print(f"\nn={n}, delta/pi={d/pi:.2f}, h={n*d-R0:.15g}")
        orders = [12, 18, 24] if n == 3 else [3, 4, 5]
        if long or full:
            orders += [32] if n == 3 else [6]
        if full:
            orders += [48] if n == 3 else [7, 8]
        for degree in orders:
            a, b = product_rule(lib, n, d, 256, degree)
            print(f"  positive {degree}^{n}: G={a:.13g} variance={a*(pi/d)**n:.13g}"
                  f" ordered={b:.13g} ratio={a/b:.11g}", flush=True)
        # The numerical thresholds flag regressions; they are not error bounds.
        assert isclose(a, goal, rel_tol=3e-8 if n == 7 else 3e-10)
        assert isclose(a/b, target_ratio, rel_tol=3e-7 if n == 7 else 3e-10)
        for s in (5, 7, 9):
            p = gm_points(n, 16, s)
            g, _ = weights(lib, n, d, 256, p)
            print(f"  radial 16, angular s={s}: G={g:.13g} L1={fsum(abs(p[2])):.3f}")
        assert isclose(g, goal, rel_tol=3e-5)
        for radius in (64, 128, 192, 256, 384):
            g, _ = weights(lib, n, d, radius, p)
            print(f"  angular s=9, R={radius}: G={g:.14g}")
        for power in (7, 9, 11):
            h = R0*2**(-power)
            dsmall = (R0+h)/n
            # The reduced symmetric input tends to a constant on the simplex.
            g, _ = weights(lib, n, dsmall, 384, p)
            norm = g/h**(n+0.5)
            print(f"  h=r/2^{power} G/h^(n+1/2)={norm:.10g}")
        assert isclose(norm, 0.22371737916 if n == 3 else 1.34192154416, rel_tol=0.002)
    print("PASS: diagnostics only, no certified full-width cubature errors.")


def main():
    if not __debug__:
        raise RuntimeError("run without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("--long", action="store_true", help="include 6^7 and 32^3")
    parser.add_argument("--full", action="store_true", help="include 8^7 and 48^3")
    args = parser.parse_args()
    source = Path(__file__).resolve().with_name("vertex.cpp")
    with tempfile.TemporaryDirectory() as temp:
        dest = Path(temp)/"vertex.so"
        subprocess.run(["g++", "-std=c++17", "-O3", "-march=native",
                        "-ffp-contract=off", "-fPIC", "-shared", str(source), "-o", str(dest)],
                       check=True)
        run(load_lib(dest), args.long, args.full)


if __name__ == "__main__":
    main()
