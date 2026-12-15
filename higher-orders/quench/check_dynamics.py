#!/usr/bin/env python3
"""Direct sudden-switch Dyson calculation through W^4 for the n=8 example.

Requires NumPy and SciPy. Uses a finite relative half-chain with Dirichlet end
and Gauss-Legendre integration over the continuous disorder arc. Chebyshev
propagation of the triangular hierarchy is real until the last Bessel sum.
This is a diagnostic, not an interval bound on truncation or propagation error.
"""
import argparse
import math
import numpy as np
from scipy.special import jv, roots_legendre


def run(T, nq, radius, extra=0):
    k, u, delta = math.pi/4, 1.5, math.pi/32
    x,w = roots_legendre(nq)
    q = math.pi+delta*x
    w *= .5  # probability measure on the band, not fixed-height S
    M = 2*np.sqrt(w[:,None])*np.cos(.5*q[:,None]*np.arange(radius+1))
    # Vacuum; a1; a20; a22; a31. Only these chaos components enter [W^4].
    block = [k*np.ones(1), k+q, k*np.ones(1), (k+q[:,None]+q).ravel(), k+q]
    starts = np.cumsum([0]+[len(z) for z in block])
    vacuum, one, ztwo, pair, three = (slice(starts[j],starts[j+1]) for j in range(5))
    allp = np.concatenate(block)
    t = 2*np.cos(.5*allp)
    eb = np.hypot(u,2*t)
    b = np.sqrt(2*u/eb[:,None])*(-2*t[:,None]/(eb[:,None]+u))**np.arange(radius+1)
    b[:,0] /= math.sqrt(2)
    shape = (nq,nq,radius+1)
    fac = math.sqrt(2)
    scale = 5.
    def apply(a):
        y = np.empty_like(a)
        y[:,1:-1] = a[:,2:]+a[:,:-2]
        y[:,0] = fac*a[:,1]
        y[:,1] += (fac-1)*a[:,0]
        y[:,-1] = a[:,-2]
        y *= -t[:,None]
        y[:,0] += u*a[:,0]
        y[one] += M*a[vacuum]
        y[ztwo] += np.sum(M*a[one],axis=0)
        temp = M[:,None,:]*a[one][None,:,:]
        y[pair] += ((temp+temp.swapaxes(0,1))/fac).reshape(-1,radius+1)
        y[three] += M*a[ztwo]+fac*np.einsum("jr,ijr->ir",M,a[pair].reshape(shape))
        return y
    # The full clean Hamiltonian, not H-E, keeps the spectral interval small.
    d = math.ceil(scale*T+18*(scale*T+1)**(1/3)+32)+extra
    B = 2*jv(np.arange(d+1),scale*T)
    B[0] /= 2
    a = np.zeros_like(b)
    a[vacuum] = b[vacuum]
    re,im = B[0]*a,np.zeros_like(b)
    c = apply(a)/scale
    im -= B[1]*c
    for j in range(2,d+1):
        a,c = c,(2/scale)*apply(c)-a
        if j%2==0:
            re += (B[j] if j%4==0 else -B[j])*c
        else:
            im += (B[j] if j%4==3 else -B[j])*c
    for data in (re,im):
        data -= np.sum(data*b,axis=1)[:,None]*b
    def norm(rows):
        return np.sum(re[rows]**2)+np.sum(im[rows]**2)
    second = norm(one)
    diag = norm(ztwo)+norm(pair)
    cross = 2*np.sum(re[one]*re[three]+im[one]*im[three])
    return second,diag/T,cross/T,(diag+cross)/T


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--long",action="store_true",help="also run T=128 (slower)")
    args = parser.parse_args()
    print("T   nq   R   second       fourth diagonal/T   interference/T   total fourth/T")
    def row(T,nq,radius,extra=0):
        c2,diag,cross,y = run(T,nq,radius,extra)
        print(f"{T:3d} {nq:3d} {radius:4d}  {c2:12.9f} {diag:16.9f} "
              f"{cross:16.9f} {y:16.9f}",flush=True)
        return y
    rows = []
    for T,nq in [(8,10),(16,12),(32,16),(64,22)]+([(128,36)] if args.long else []):
        y = row(T,nq,5*T+36)
        rows.append(y)
    more = row(T,nq+6,5*T+64,16)
    print(f"refinement shift in last ratio: {more-y:+.3g}")
    print("predicted limit from separate integral: 0.51378902101129...")
    print("successive doubling secants:", *(f"{2*b-a:.9f}" for a,b in zip(rows,rows[1:])))
    if abs(more-y)>1e-6 or not np.isfinite(rows).all():
        raise ArithmeticError("finite-time cross-check")
    print("PASS: grid refinement only; convergence to the predicted limit is not tested.")


if __name__=="__main__":
    main()
