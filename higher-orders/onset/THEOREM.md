# Corner cancellations change the onset power of a clean on-shell vertex

This note uses the [symmetrized vertex and Gaussian weight, §§2–5](../on-shell/THEOREM.md), and the [high-pass geometry, §1](../edge/THEOREM.md), in the model of [JIN HANZHE](https://doi.org/10.5281/zenodo.23552352). Angles and derivatives are in radians. This is a statement about the **integrated squared clean on-shell Born vertex**. It is not a sudden-switch lifetime or a finite-disorder kinetic limit.

## 1. Geometry and statement

Take $J,U>0$, $K=k\in(0,\pi)$ by reflection, $E=\sqrt{U^2+16J^2\cos^2(k/2)}<4J$, $Q=2\arccos(E/(4J))$, $k+Q<\pi$. For a symmetric band of half-width $\delta$ about $\pi$ and a proposed opening order $n\ge1$, put
$$
 r=\begin{cases}\pi-k-Q&n\text{ odd},\\ k-Q&n\text{ even},\end{cases}
 \qquad x_*=\frac rn,\qquad h=n\delta-r,\qquad \sigma=(-1)^{n+1}.
$$
Assume the threshold is isolated: at $\delta=x_*$ all lower transfer sums miss even the **closed** continuum. Equivalently, $m x_*<d_m$ for $1\le m<n$, where $d_m=\pi-k-Q$ for odd $m$ and $k-Q$ for even $m$. Keep the model fixed and let $h\downarrow0$ from the open side.

Use representatives $q_j=\sigma(x_j-\pi)$ with $|x_j|\le\delta$. Write
$$
 \mathcal B(x_1,\ldots,x_n)=B_n(K;q_1,\ldots,q_n),\quad
 B_*=\mathcal B(x_*,\ldots,x_*),\quad
 L=\frac1n\frac{d}{dx}\mathcal B(x,\ldots,x)\big|_{x=x_*}.
$$
The value and derivatives here are of the **reduced** vertex, not the scattering state with its vanishing edge normalization. For a flat spectrum of height one set
$$
 C_n=\frac{2n!U}{E(2\pi)^n}\frac{\sqrt{8J^2\sin Q}}{U^2}
                 \frac{\Gamma(3/2)}{\Gamma(n+3/2)} .
$$

**Result.** The power of $h$ in $G_{2n}^{\rm os}$ is exactly $n+1/2+2d$, where $d\ge0$ is the finite vanishing order of the analytic function $\mathcal B$ at the equal-transfer corner. The leading coefficient is strictly positive.

* If $B_*\ne0$, then
$$
 G_{2n}^{\rm os}= A h^{n+1/2}(1+c h+O(h^2)),\qquad
 A=C_n B_*^2,\quad
 c=\frac{3}{2n+3}\left(\frac{2L}{B_*}-\frac14\cot Q-\frac{8J^2\sin Q}{U^2}\right).       \tag{1}
$$
* If $B_*=0,\ L\ne0$, the opening is instead
$$
 G_{2n}^{\rm os}= A_{\rm zero} h^{n+5/2}(1+O(h)),\quad
 A_{\rm zero}=C_n L^2\frac{15}{(2n+3)(2n+5)}.                         \tag{2}
$$
* The second case **occurs**. Section 4 gives six interval certificates, including two different thresholds at $n=8$ with the same $Q$. The leading corner coefficient can vanish without contradicting [almost-everywhere noncancellation](../on-shell/THEOREM.md): a single corner has measure zero.

For height $S_0$ multiply the entire weight by $S_0^n$. With the variance normalization $S_0=\pi/\delta$, multiply the leading coefficient by $(\pi n/r)^n$ and in (1) replace $c$ by $c-n/r$. None of these changes replaces the order $W^{2n}$ by a different order in the disorder strength. The differing powers are powers of **opening width**.

## 2. Proof and a non-flat extension

For small positive $h<\min(2Q,2\delta)$ the productive domain is exactly the simplex
$$
            Y_j=\delta-x_j\ge0,\qquad \rho=h-\sum_jY_j>0 .
$$
Indeed $\rho=\sum_j x_j-r$ is the distance in total momentum from the first edge into the open interval; the strict lower-order inequalities persist. For $n=1$ the opposite wrap is also strictly separated at $\delta=x_*$ because $0<k<\pi$. At the corner with $h=0$ no intermediate momentum can equal $\pm K$: the remaining transfers, possibly negated, would then reach a closed edge at a lower order. This excludes all intermediate bound poles as well as continuum edges, uniformly on a neighborhood by compactness.

For clarity, $\mathcal B$ is real analytic even **across** the final edge. Each intermediate resolvent acts on an exponentially weighted relative-coordinate space by the small-weight conjugation argument in [the first-order selection proof, §2](../on-shell/THEOREM.md). Small complex shifts of the parameters preserve bounded invertibility. Each complex multiplier $2\cos(q_j r'/2)$ needs only an arbitrarily small loss of exponential weight as the parameter neighborhood shrinks; finitely many multipliers suffice. For the final hopping $t$, the reduced test wave at relative coordinate $l\ge1$ is
$$
             T_l(z)+\frac{U}{2t}U_{l-1}(z),\qquad z=-E/(2t),
$$
where $T_l,U_{l-1}$ are Chebyshev polynomials of first and second kind. Near $z=\pm1$ both roots of $\xi+\xi^{-1}=2z$ have modulus between $e^{-\epsilon}$ and $e^\epsilon$ for arbitrarily small fixed $\epsilon$ on a sufficiently small neighborhood. Expressing the polynomials as $(\xi^l+\xi^{-l})/2$ and a sum of $l$ powers of $\xi$ bounds the test wave there by $C(1+l)e^{\epsilon l}$. Thus the defining series is locally normally convergent, with no division by a final square root. This argument also gives joint analyticity in model parameters at the regular thresholds below. Analyticity and noncancellation on nearby open tuples imply finite $d$.

Set $s_j=Y_j/h$, $R=1-\sum_j s_j$, $v_j=1/n-s_j$, so $x_j=x_*+h v_j$ and $\rho=hR$. With $D$ the **outgoing** square root of [the on-shell note](../on-shell/THEOREM.md), one has
$$
 \frac{D^2}{\rho}=8J^2\sin(Q-\rho/2)\operatorname{sinc}(\rho/2),\qquad
 \frac{D}{\sqrt{\rho}(D^2+U^2)}
 =\frac{\sqrt{8J^2\sin Q}}{U^2}
    \left(1-\Big(\tfrac14\cot Q+\frac{8J^2\sin Q}{U^2}\Big)\rho+O(\rho^2)\right),
$$
where $\operatorname{sinc}(z)=\sin z/z$. All errors are uniform on the compact simplex. Dividing $G_{2n}^{\rm os}$ by $C_n h^{n+1/2}$ gives the expectation of $\mathcal B^2$ times the parenthetical factor under
$$
                (s_1,\ldots,s_n,R)\sim\operatorname{Dirichlet}(1,\ldots,1,3/2).
$$
This is the simplex integral with density proportional to $\sqrt R$; the gamma ratio in $C_n$ is its unnormalized mass.

If $P_d$ is the first nonzero homogeneous Taylor polynomial, the leading coefficient is $C_n\,\mathbb E[P_d(v)^2]$. The affine image of the simplex has nonempty $n$-dimensional interior, so this number is positive. Symmetry of the averaged vertex makes all first derivatives equal to $L$. Hence $\mathcal B=B_*+LhR+O(h^2)$. Using $\mathbb E R=3/(2n+3)$ and $\mathbb E R^2=15/((2n+3)(2n+5))$ proves (1)–(2).

**Tapered or singular spectra.** If, uniformly on the productive domain off the null faces, the edge density is $S_\delta(q_j)=S_*Y_j^\gamma(1+O(h))$ with $\gamma>-1$ and $S_*>0$, the same argument changes the power to
$$
                       n(1+\gamma)+1/2+2d .
$$
Replace the first $n$ Dirichlet parameters by $1+\gamma$ and the gamma ratio by $\Gamma(3/2)\Gamma(1+\gamma)^n/\Gamma(3/2+n(1+\gamma))$, and multiply by $S_*^n$. This applies to nonnegative integrable spectra with the stated support and edge law, not to atoms. Integrability on the faces follows from $\gamma>-1$.

## 3. A quadratic crossover near a simple zero

For $n\ge2$, $J=1$, fix $Q\in(0,\pi/2)$ and parameterize the threshold by $x$:
$$
 0<x<\frac{\pi-2Q}{2n-1},\qquad
 k(x)=\begin{cases}\pi-Q-nx & n\ {\rm odd},\\ Q+nx & n\ {\rm even},\end{cases}
 \qquad U(x)=\sqrt{8(\cos Q-\cos k(x))}.
$$
This keeps $E=4\cos(Q/2)$ fixed and ensures strict lower-order separation, since $(n-1)x<\pi-2Q-nx$. Let $x_c$ be a zero of the threshold vertex, and define
$$
      D_c=\frac{d}{dx}B_*(k(x),U(x))\big|_{x=x_c},\qquad L_c=L(k(x_c),U(x_c)).
$$
These are **different derivatives**: $D_c$ changes the model and its threshold together; $L_c$ moves the transfer angles with the physical model held fixed. Use $\tau=x-x_c$ and give the actual band half-width $\delta=x+h/n$. The same analytic expansion, now uniform jointly in $\tau$ and $h$, gives at height one
$$
 \frac{G_{2n}^{\rm os}}{C_n(x_c)h^{n+1/2}}
  = (D_c\tau)^2+2D_c\tau L_c h\,\mathbb E R
         +L_c^2 h^2\,\mathbb E R^2+O((|\tau|+h)^3).                  \tag{3}
$$
When both derivatives are nonzero the quadratic form is positive definite: its determinant is $D_c^2 L_c^2\operatorname{Var} R>0$. Optimizing its leading part at fixed small $h$ shifts the minimum to $\tau=-(L_c/D_c)\mathbb E R\,h$. At that shift the leading coefficient is a fraction
$$
               \frac{\operatorname{Var}R}{\mathbb E R^2}
                       =\frac{4n}{5(2n+3)}
$$
of the coefficient at exact threshold tuning. Thus retuning can deepen the dip but cannot remove the integrated leading power; the transfers have a distribution of distances to the edge. For $n=3$ the fraction is $4/15$. The implicit function theorem also continues each transversely certified zero locally as a function of $Q$; the claim is local, not a count of all such curves.

## 4. Interval certificates and numerical controls

At these six settings both derivatives are nonzero. Entries below are **rounded labels** for roots, not the exact input parameters of a cancellation. Use the dyadic brackets in [zeros.py](zeros.py) for the exact result. $A_{\rm zero}$ is at height one; $J=1$.

| $n$ | $Q/\pi$ | $x_c/\pi$ | $U(x_c)$ | $D_c$ | $L_c$ | $A_{\rm zero}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 7/16 | 0.006622254917 | 1.621423 | −686.399 | 102.417 | 3.272915 |
| 4 | 31/64 | 0.002559740683 | 0.507131 | 1465.702 | 1043.515 | 114.598567 |
| 5 | 31/64 | 0.003006790901 | 0.638276 | −259309.601 | 4494.145 | 179.191074 |
| 7 | 7/16 | 0.003240903071 | 1.599607 | −71045.852 | 7015.375 | 2.131161 |
| 8 | 31/64 | 0.000223165461 | 0.211712 | 7783.201 | 30822.525 | 40.596572 |
| 8 | 31/64 | 0.001369886451 | 0.524670 | −254234.482 | 222952.705 | 857.112295 |

Each row in the script gives an integer $j$ defining adjacent bounds $j/2^{160},(j+1)/2^{160}$ for $x_c/\pi$. The program verifies opposite signs at the endpoints, strict separation, no singular denominators, and fixed nonzero signs of $D_c,L_c$ on the entire bracket. Continuity and strict monotonicity therefore give exactly one root **in that bracket**. This finite certificate does not presume that a decimal approximation is an exact zero.

In contrast, at the [original model](../on-shell/README.md) $J=1,\ U=7/2,\ K=3\pi/4$ the ordinary case (1) is certified for $n=1,3,5,7,9,11,13$. In particular:

| $n$ | $B_*$ | $L$ | $A$ | $c$ |
|---:|---:|---:|---:|---:|
| 3 | −19.525412 | 120.701551 | 0.22371738 | −4.365731 |
| 7 | −2262.605833 | 56926.753677 | 1.34192154 | −9.009405 |

These numbers describe $\delta\downarrow r/n$ **from above**. They are not the finite-width integrals at the original cutoffs. No extrapolation of an observed sign pattern to arbitrarily high order is used.

### Verification mechanics

[onset.py](onset.py) imports only the earlier [dyadic interval arithmetic](../on-shell/verify.py) and the Python standard library. It evaluates the geometric-state Green identity and the reduced scattering functional of [the on-shell note, §3](../on-shell/THEOREM.md). Because all transfers here are equal, their average is one ordered value. Identical exponents after multiplication are grouped by the pair $(j,l)$ representing $\chi_{b_j w^l}$, $w=e^{iq/2}$; $b_0$ denotes the incoming ratio. A solve adds one new contact term. Dual complex boxes propagate the value and its first directional derivative through the same rational operations.

All trigonometric centers are dyadic fractions of $\pi$ via half angles. Envelopes use $|\sin'|,|\cos'|\le1$ and $\pi<4$. The dyadic arithmetic rounds outward at 384 binary places. The constant $\pi$ in the integrated prefactor is bounded by the two adjacent partial sums of the alternating arctangent series in Machin's identity. At the original model, $Q/\pi$ is bracketed by monotone bisection. The check uses real intervals for positive intermediate roots, excludes zero before every required division, and includes the zero of the final radicand, which follows exactly from the threshold parameterization. Neither a floating-point root finder nor a numerical derivative is used for the certificate.

[independent.py](independent.py) checks the six derivative pairs separately by a real-space recurrence with finite source radius, 60-decimal-place arithmetic and centered differences. For an even Green solve $(E-H_t)f=g$ and $b=-2t/(E+d)$, $d=\sqrt{E^2-4t^2}$, set $h_r=f_r-b f_{r-1}$. Then, for $r\ge1$,
$$
 h_r=b h_{r+1}+\frac{2g_r}{E+d},\qquad f_0=\frac{g_0-2t h_1}{d-U}.
$$
A backward pass from $h_{R+1}=0$ and forward reconstruction solve exactly for a source zero beyond $R$; subsequent multipliers again discard the tail. The last scattering test uses its three-term recurrence, not the geometric vertex. The small-$x$ order-eight root is ill-conditioned: at $R=512$ its residual is about $-1.48\times10^{-3}$, at $R=1024$ about $-1.68\times10^{-11}$, and at $R=2048$ about $-2.85\times10^{-28}$. At the last radius all six derivative pairs agree with the interval values to the digits reported in the table. This is an independent numerical diagnostic, **not** part of the error proof.

## 5. Scope

The argument needs strict separation at the limiting lower orders. Simultaneous lower-order touches are a different problem, as in the [regulator analysis](../edge/THEOREM.md). A corner zero found here does not make a nonempty productive domain dark, and is not a claim about a particular experiment. The calculations are research continuations, not formal kernel verification or peer review.
