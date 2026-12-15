#!/usr/bin/env python3
"""Independent infinite generating functions at unequal tuples; no wall radius."""
from functools import lru_cache
from itertools import permutations
from math import isclose
import mpmath as mp
import numpy as np


def vertex(angles):
    """Evaluate a symmetrized on-shell vertex, J=1, K=3pi/4, U=7/2."""
    q = list(map(mp.mpf, angles))
    n = len(q)
    k, u = 3*mp.pi/4, mp.mpf("3.5")
    E = mp.sqrt(u*u + 16*mp.cos(k/2)**2)
    a = -4*mp.cos(k/2)/(E+u)
    w = [mp.exp(mp.j*x/2) for x in q]
    full = (1 << n)-1
    bits = [[i for i in range(n) if m >> i & 1] for m in range(full+1)]
    t = [2*mp.cos((k+sum(q[i] for i in b))/2) for b in bits]
    plus, minus = [mp.mpc(1)], [mp.mpc(1)]
    for b in bits[1:]:
        factor = mp.fprod(w[i] for i in b)
        plus.append(factor)
        minus.append(1/factor)
    origin = [mp.mpf(1)]
    for target in range(1, full+1):
        tau = t[target]
        if target < full:
            assert E > 2*abs(tau)
            d = mp.sqrt(E**2-4*tau**2)
            z0 = -2*tau/(E+d)
        else:
            assert E < 2*abs(tau)
            p = mp.acos(-E/(2*tau))
            z0 = mp.exp(mp.j*p)

        @lru_cache(None)
        def solve(mask, pos):
            # Evaluate at z0 multiplied by all suffix factors, with either sign.
            z = z0*plus[pos]*minus[(target ^ mask) ^ pos]
            if mask == 0:
                return (1+a*z)/(1-a*z)
            g = mp.fsum(solve(mask ^ (1 << i), new)
                        for i in bits[mask] for new in (pos, pos | (1 << i)))
            g /= len(bits[mask])
            if mask == target:
                return g
            return (g-(t[mask]*(z-1/z)-u)*origin[mask])/(E+t[mask]*(z+1/z))

        g = solve(target, 0)
        solve.cache_clear()
        if target < full:
            origin.append(g/(d-u))
        else:
            return mp.re(g) + u*mp.im(g)/(2*tau*mp.sin(p))
    raise ValueError("positive order required")


def compare(lib, amplitude, cases, r0):
    with mp.workdps(60):
        for n, delta in cases:
            h = n*delta-r0
            # Nonsymmetric interior point with unequal transfer angles.
            fractions = np.arange(1, n+1)/(n*(n+1))
            q = -np.pi+delta-h*fractions
            ref = float(vertex(q.tolist()))
            B = amplitude(lib, q[None, :], 384)[0]
            all_q = np.array(list(permutations(q)))
            avg = float(np.mean(amplitude(lib, all_q, 384, ordered=True)))
            print(f"unequal n={n} delta/pi={delta/np.pi:.2f}: "
                  f"series={ref:.12g} DP={B:.12g} explicit permutations={avg:.12g}")
            if not (isclose(ref, B, rel_tol=1e-9) and isclose(ref, avg, rel_tol=1e-9)):
                raise ArithmeticError("vertex comparison failed")
