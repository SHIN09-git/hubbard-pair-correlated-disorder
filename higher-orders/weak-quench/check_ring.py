#!/usr/bin/env python3
"""Finite-ring two-strength diagnostic. Requires NumPy and SciPy.

A direct coordinate-space calculation at finite W versus a separate polynomial
recursion through three insertions. No stochastic sampling and no file access.
The fixed finite ring and Gaussian quadrature are not the infinite-system limit.
"""
import itertools
import math
import numpy as np
from scipy.special import jv

N = 64
K = N//8                    # integer momentum index: k=pi/4
U = 1.5
T = 8.
SCALE = 6.5
DEG = 115
STRENGTHS = (.005,.01,.02,.04)


def bound_vectors():
    p = 2*np.pi*np.arange(N)/N
    # Ungauged relative coordinate r=y-x. Both periodic and twisted sectors
    # are covered, without identifying a twisted ring with a periodic one.
    r = np.arange(N)
    h = np.zeros((N,N,N),complex)
    h[:,r,(r+1)%N] = -(1+np.exp(-1j*p[:,None]))
    h[:,r,(r-1)%N] = -(1+np.exp(1j*p[:,None]))
    h[:,0,0] = U
    _,b = np.linalg.eigh(h)
    b = np.ascontiguousarray(b[:,:,-1])
    psi = np.exp(1j*p[K]*r[:,None])*b[K,None,:]/math.sqrt(N)
    return b,psi


def frequencies(order):
    # Momentum cells of width pi/32 on the arc of half-width pi/32.
    # The middle pi cell has mass 1/2, each adjacent cell has mass 1/4.
    a,w = np.polynomial.hermite_e.hermegauss(order)
    w /= math.sqrt(2*math.pi)
    idx = np.array(list(itertools.product(range(order),repeat=3)))
    wt = np.prod(w[idx],axis=1)
    x = np.arange(N)
    q = np.pi-2*np.pi/N
    raw = a[idx]@np.stack([(-1.)**x,np.cos(q*x),np.sin(q*x)])/math.sqrt(2.)
    rows = (x[:,None]+x[None,:])%N
    field = raw[:,:,None]+raw[:,rows]
    return wt,field


def clean(psi):
    # Coordinates are x and r. Relative hopping shifts x when particle x moves.
    minus = np.roll(psi,-1,axis=-1)
    plus = np.roll(psi,1,axis=-1)
    a = -minus-plus-np.roll(minus,1,axis=-2)-np.roll(plus,-1,axis=-2)
    a[...,0] += U*psi[...,0]
    return a


def project(states,b):
    freq = np.fft.fft(states,axis=-2,norm="ortho")
    return freq-b*np.sum(b.conj()*freq,axis=-1,keepdims=True)


def propagate(initial,apply,degree):
    # exp(-i H T) via a Chebyshev expansion, recurrence also valid for Taylor blocks.
    weights = 2*(-1j)**np.arange(degree+1)*jv(np.arange(degree+1),T*SCALE)
    weights[0] *= .5
    prev = initial
    curr = apply(initial)/SCALE
    ans = weights[0]*prev+weights[1]*curr
    for c in weights[2:]:
        prev,curr = curr, (2/SCALE)*apply(curr)-prev
        ans += c*curr
    return ans


def taylor(b,psi,order=3):
    # Three nodes per normal integrate all Gaussian moments through degree four.
    wt,field = frequencies(order)
    v = np.zeros((4,len(wt),N,N),complex)
    v[0] = psi
    def action(y):
        a = clean(y)
        a[1:] += field*y[:-1]
        return a
    a = project(propagate(v,action,DEG),b)
    def inner(i,j):
        return np.sum(wt*np.sum(a[i].conj()*a[j],axis=(-2,-1))).real
    if inner(0,0)>1e-20:
        raise ArithmeticError("clean loss")
    return inner(1,1),inner(2,2)+2*inner(1,3)


def direct(b,psi,order,degree):
    wt,field = frequencies(order)
    if 4+U+max(STRENGTHS)*np.max(abs(field))>=SCALE:
        raise ArithmeticError("spectral scale")
    ans = []
    for W in STRENGTHS:
        v = np.broadcast_to(psi,field.shape)
        # Direct, unexpanded nonzero-strength propagation at each Gaussian node.
        def action(y):
            return clean(y)+W*field*y
        out = propagate(v,action,degree)
        err = np.max(abs(np.sum(abs(out)**2,axis=(-2,-1))-1))
        if err>1e-10:
            raise ArithmeticError("norm")
        ans.append(np.sum(wt*np.sum(abs(project(out,b))**2,axis=(-2,-1))))
    estimates = [(b2-4*a)/(12*w**4*T)
                 for w,a,b2 in zip(STRENGTHS,ans,ans[1:])]
    return np.array(ans),np.array(estimates)


def main():
    b,psi = bound_vectors()
    if np.linalg.norm(clean(psi)-np.vdot(psi,clean(psi))*psi)>1e-12:
        raise ArithmeticError("initial state")
    c2,c4 = taylor(b,psi)
    print(f"finite ring N={N}, time={T}, c2={c2:.10f}, c4/T={c4/T:.10f}")
    first,aa = direct(b,psi,3,DEG)
    second,bb = direct(b,psi,4,DEG+15)
    for W,y in zip(STRENGTHS,second):
        print(f"W={W:g}, finite quadrature loss={y:.12f}")
    print("W      two-strength estimate    absolute error   coarser quadrature shift")
    for W,a,d in zip(STRENGTHS,aa,bb):
        print(f"{W:.4f} {d:20.10f} {abs(d-c4/T):17.8g} {a-d:+22.8g}")
    if not (np.isfinite(bb).all() and abs(bb[0]-c4/T)<.02
            and abs(bb[0]-c4/T)<.25*abs(bb[-1]-c4/T)):
        raise ArithmeticError("weak-strength trend")
    print("PASS: finite-ring extraction only, not the infinite-ring, long-time theorem.")


if __name__=="__main__":
    main()
