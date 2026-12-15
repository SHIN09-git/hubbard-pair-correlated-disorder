#!/usr/bin/env python3
"""Two-transfer pulse check. Deterministic ordered Dyson hierarchy in relative space.

Dependency: NumPy. No external files or network. This is a numerical diagnostic,
not the stochastic integral, a finite-W simulation, or an error certificate.
"""
import cmath
import math
import numpy as np

J, U, K = 1., 2., .4*math.pi
q = .85*math.pi


def pulse(s):
    return math.exp(4.-1./(s*(1.-s))) if 0. < s < 1. else 0.


def analytic():
    """Untruncated on-shell geometric recurrence (two equal transfers)."""
    t0, t1, t2 = [2*J*math.cos((K+j*q)/2) for j in range(3)]
    E = math.hypot(U,2*t0)
    Q = 2*math.acos(E/(4*J))
    if not (abs(Q/math.pi-.2) < 1e-12 and
            math.pi-K-Q > .2*math.pi and K-Q < 2*.2*math.pi):
        raise AssertionError("geometry")
    d = math.sqrt(E*E-4*t1*t1)
    D = math.sqrt(4*t2*t2-E*E)
    z0 = -2*t0/(E+U)
    w = cmath.exp(.5j*q)
    parts = []
    coef = 0j
    for z in (z0*w,z0/w):
        c = 1/(E+t1*(z+1/z))
        parts.append((c,z))
        coef += c*(U-t1*(z-1/z))
    parts.append((coef/(d-U),-2*t1/(E+d)))
    B = 0j
    for c,z in parts:
        for a in (z*w,z/w):
            B += c*(U-t2*(a-1/a))/(E+t2*(a+1/a))
    if abs(B.imag) > 1e-11:
        raise ArithmeticError("non-real vertex")
    area = math.fsum(pulse(i/8192)**4 for i in range(8192))/8192
    target = 2*(U/E)*D/(D*D+U*U)*abs(B)**2*area
    print(f"J={J}, U={U}, K/pi={K/math.pi:.4f}, q1=q2={q/math.pi:.4f} pi")
    print(f"Q/pi={Q/math.pi:.10f}, E={E:.9f}, D={D:.9f}, B2={B.real:.10f}")
    print(f"integral of g^4={area:.12f}, ordered target={target:.12g}")
    return target


def simulate(T,dt,R):
    """Classical RK4 in the orthonormal parity basis |0>,(|r>+|-r>)/sqrt(2)."""
    r = np.arange(R+1)
    t = 2*J*np.cos((K+np.arange(3)*q)/2)
    bound_energy = np.hypot(U,2*t)
    b = (np.sqrt(2*U/bound_energy[:,None]) *
         (-2*t[:,None]/(bound_energy[:,None]+U))**r)
    b[:,0] /= math.sqrt(2.)
    M = 2*np.cos(.5*q*r)
    src = M*b[0]
    diag = np.full(R+1,-bound_energy[0])
    diag[0] += U
    edge = np.repeat(-t[1:,None],R,axis=1)
    edge[:,0] *= math.sqrt(2.)
    psi = np.zeros((2,R+1),np.complex128)
    def rhs(x,g):
        y = diag*x
        y[:,1:] += edge*x[:,:-1]
        y[:,:-1] += edge*x[:,1:]
        y[0] += g*src
        y[1] += (g*M)*x[0]
        return -1j*y
    nsteps = round(T/dt)
    dt = T/nsteps
    for j in range(nsteps):
        g = pulse((j+.5)/nsteps)
        k1 = rhs(psi,pulse(j/nsteps))
        k2 = rhs(psi+.5*dt*k1,g)
        k3 = rhs(psi+.5*dt*k2,g)
        k4 = rhs(psi+dt*k3,pulse((j+1)/nsteps))
        psi += (dt/6)*(k1+2*k2+2*k3+k4)
    for j in (0,1):
        psi[j] -= b[j+1]*np.dot(b[j+1],psi[j])
    return np.sum(abs(psi)**2,axis=1)/T


def main():
    target = analytic()
    print("T   R    first/T       second/T      second/target-1")
    errors = []
    for T in (16,32,64,128,256):
        R = 5*T+48
        x,y = simulate(T,.08,R)
        print(f"{T:3} {R:4} {x:13.6g} {y:15.8g} {y/target-1:+.8f}")
        errors.append(abs(y/target-1))
    _,y2 = simulate(T,.04,R+128)
    print(f"last-row step halved and radius raised: {y2:.10g} (shift {abs(y2/y-1):.3g})")
    if not (abs(y2/y-1) < 1e-5 and errors[-1] < .04 and errors[-1] < .1*errors[0]):
        raise ArithmeticError("convergence check")
    print("PASS: one deterministic transfer tuple only.")


if __name__ == "__main__":
    main()
