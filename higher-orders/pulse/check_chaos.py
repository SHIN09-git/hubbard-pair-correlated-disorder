#!/usr/bin/env python3
"""Check Wick/chaos normalization and folding on a tiny odd ring.

Compare every projected amplitude Gram entry through four insertions per side.
A finite product of six split steps is tested as defined, not extrapolated.
Requires NumPy. No external data or random sampling.
"""
import itertools
import math
import numpy as np

N, K, U, J = 7, 2, 2.3, 1.0  # K here is the integer momentum index.
L = N//2
M = 4
MOM = (2,-2,3,-3)
VAR = np.array([.16,.16,.29,.29])  # E|xi_q|^2 for each signed mode
DT = .29
G = (.08,.41,.93,.84,.37,.04)
r = np.arange(L+1)


def clean(index):
    # Positive and negative representatives are deliberately not folded.
    t = 2*J*math.cos(math.pi*index/N)
    hop = np.full(L,-t)
    hop[0] *= math.sqrt(2)
    h = np.diag(hop,1)+np.diag(hop,-1)
    h[0,0] = U
    h[-1,-1] = -t*(-1)**index  # odd ring wrap with twist
    e,b = np.linalg.eigh(h)
    return b[:,-1], (b*np.exp(-1j*DT*e))@b.T


def chaos():
    occ = [n for n in itertools.product(range(M+1),repeat=4) if sum(n)<=M]
    ix = {n:i for i,n in enumerate(occ)}
    bound,step = zip(*(clean(K+sum(j*l for j,l in zip(MOM,n))) for n in occ))
    bound,step = np.array(bound),np.array(step)
    v = np.zeros((len(occ),len(occ),L+1))
    for i,n in enumerate(occ):
        if sum(n)==M:
            continue
        for s,q in enumerate(MOM):
            bumped = list(n)
            bumped[s] += 1
            j = ix[tuple(bumped)]
            v[i,j] = v[j,i] = (math.sqrt(VAR[s]*(n[s]+1))*
                                2*np.cos(math.pi*q*r/N))
    psi = np.zeros((M+1,len(occ),L+1),complex)
    psi[0,0] = bound[0]
    for g in G:
        new = psi.copy()
        acc = psi
        for j in range(1,M+1):
            acc = (-1j*DT*g/j)*np.einsum("ibr,mbr->mir",v,acc[:-1])
            new[j:] += acc
        psi = np.einsum("ibr,mir->mib",step,new)
    cont = psi - bound*np.sum(bound*psi,axis=-1,keepdims=True)
    return np.einsum("mij,nij->mn",cont.conj(),cont),np.einsum("mij,nij->mn",psi.conj(),psi)


def direct():
    x,y = (a.ravel() for a in np.indices((N,N)))
    rr = (y-x+L)%N-L
    def pair(index):
        b = clean(index)[0]
        return (b[abs(rr)]*np.exp(2j*np.pi*index*(x+rr/2)/N)/
                np.sqrt(N*np.where(rr==0,1.,2.)))
    band = np.stack([pair(index) for index in range(N)])
    h = np.zeros((N*N,N*N))
    for d in (1,-1):
        h[x*N+y,((x+d)%N)*N+y] -= J
        h[x*N+y,x*N+(y+d)%N] -= J
    h += np.diag(U*(x==y))
    E,X = np.linalg.eigh(h)
    step = (X*np.exp(-1j*DT*E))@X.T
    for index,b in enumerate(band):
        v = step@b
        if np.linalg.norm(v-b*np.vdot(b,v))>1e-12:
            raise ArithmeticError("folding failure")
    # M+1 Gauss-Hermite nodes integrate total degree 2M in each variable.
    t,w = np.polynomial.hermite_e.hermegauss(M+1)
    w /= math.sqrt(2*math.pi)
    idx = np.array(list(itertools.product(range(M+1),repeat=4)))
    prob = np.prod(w[idx],axis=1)
    v = np.zeros((len(prob),N*N))
    for s in (0,2):
        z = math.sqrt(VAR[s]/2)*(t[idx[:,s]]+1j*t[idx[:,s+1]])
        q = 2*np.pi*MOM[s]/N
        v += 2*(z[:,None]*(np.exp(1j*q*x)+np.exp(1j*q*y))).real
    psi = np.zeros((M+1,len(prob),N*N),complex)
    psi[0] = band[K]
    for g in G:
        new = psi.copy()
        acc = psi
        for j in range(1,M+1):
            acc = (-1j*DT*g/j)*v*acc[:-1]
            new[j:] += acc
        psi = new@step.T
    cont = psi-(psi@band.conj().T)@band
    return (np.einsum("mij,nij,i->mn",cont.conj(),cont,prob),
            np.einsum("mij,nij,i->mn",psi.conj(),psi,prob))


def main():
    a,aa = chaos()
    b,bb = direct()
    errors = [np.max(abs(a-b)), np.max(abs(aa-bb))]
    print("max Gram differences (continuum, all):", *(f"{x:.3g}" for x in errors))
    for k in (2,4):
        loss = sum(a[j,k-j] for j in range(k+1))
        norm = sum(aa[j,k-j] for j in range(k+1))
        print(f"W^{k} loss coefficient={loss.real:.10f}; total norm residual={abs(norm):.3g}")
        errors.extend([abs(loss.imag),abs(norm)])
    print(f"W^4 diagonal={a[2,2].real:.10f}; interference={2*a[1,3].real:.10f}")
    if max(errors)>2e-11 or abs(a[1,3].real)<1e-4:
        raise ArithmeticError("Gram check")
    print("PASS: a finite split-step ring identity, not the scaling theorem.")


if __name__ == "__main__":
    main()
