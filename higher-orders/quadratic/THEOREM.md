# Two transverse quadratic openings with interior zeros of the symmetrized amplitude

This continues the [high-pass onset expansion](../onset/THEOREM.md) and [permutation projection law](../integrated/THEOREM.md) for the model of [JIN HANZHE](https://doi.org/10.5281/zenodo.23552352). The observable is the **clean on-shell** $G_{2n}^{\mathrm{os}}$ of [equation (7)](../on-shell/THEOREM.md), not a long-time lifetime after switching on disorder.

## 1. Result

Use $J=1$ and odd $n\ge3$. Parameterize a threshold by angles $x,Q$ in radians:
$$
 K=\pi-Q-nx,\qquad U=\sqrt{8(\cos Q-\cos K)},\qquad E=4\cos(Q/2),
 \qquad x,Q>0,\quad (2n-1)x+2Q<\pi .
$$
Set $\delta=x+h/n$ for small $h>0$. Thus $x$ is the **threshold** half-width, $\delta$ is the actual half-width and $h$ is the excess width of the sum. All lower orders stay strictly separated from the closed continuum. Write
$$
 b(\boldsymbol z)=B_n^{\rm ord}(K;z_1-\pi,\dots,z_n-\pi),\qquad
 \mathcal B(\boldsymbol z)=\text{permutation average of }b(\boldsymbol z),
 \qquad
 F(x,Q,u)=b((x+u)\mathbf 1).
$$
The dependence of $b$ and $\mathcal B$ on the physical model $(x,Q)$ is implicit. The reduced outgoing scattering functional continues analytically across the final edge by [the opening theorem, §2](../onset/THEOREM.md). The two relevant coordinates are
$$
 B_*(x,Q)=F(x,Q,0),\qquad L(x,Q)=F_u(x,Q,0)/n.
$$
Derivatives in $x,Q$ change the model along the specified family; the derivative in $u$ moves all transfers **at fixed model**.

**Theorem.** There exist isolated transverse zeros $(B_*,L)=(0,0)$ in each of the two certified boxes in §5. At each such model point the symmetrized vertex has vanishing order exactly two. For a flat height-one spectrum,
$$
 G_{2n}^{\rm os}=C_n\,m_2\, h^{n+9/2}(1+O(h)),\qquad
 \Xi=\frac{(n+3/2)(n+5/2)m_2}{V}\,h^2(1+O(h)).
 \tag{1}
$$
Here $C_n$ is the positive normalization of [the opening theorem](../onset/THEOREM.md), $\Xi$ is the squared norm of the averaged ordering divided by the mean squared norm of the orderings, and $V=\sum_{i=1}^n g_i^2$ with $g_i=\partial_{z_i}b(x\mathbf1)$. The polynomial moment $m_2>0$ is explicit below. All decimals in the following tables are rounded, **not** exact tuning parameters.

| $n$ | $x/\pi$ | $Q/\pi$ | $K/\pi$ | $U$ | Power of $h$ | $C_nm_2$ | $\lim\Xi/h^2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0.003541711514 | 0.481287751614 | 0.501003690817 | 0.7037362643 | $19/2$ | 71878.821066 | 6.26770546 |
| 9 | 0.002397080107 | 0.472271667836 | 0.506154611204 | 0.9223234636 | $27/2$ | 6902.143146 | 0.01068307 |

The integrated power gains **four** relative to an ordinary opening. The factors in disorder strength are still $W^{10},W^{18}$ respectively. For a different flat height multiply $G$ by $S_0^n$, not $\Xi$. Even the ratio to retaining just the identity Gaussian pairing, $n!\Xi$, tends to zero. Nevertheless the integral stays positive for each sufficiently small positive $h$.

These examples go beyond a zero at a single corner: **every sufficiently small positive opening has a smooth surface of exact interior zeros** where the amplitude changes sign. Some of those zeros have all $n!$ individual orderings nonzero (§3). A further local retuning can reduce the leading coefficient but not improve the power in (1) (§4).

## 2. The quadratic and its moments

At the joint zero all first derivatives of $\mathcal B$ vanish by permutation symmetry. The Hessian of $\mathcal B$ has one diagonal value $d$ and one off-diagonal value $o$. Hence, with $H=F_{uu}(x,Q,0)$,
$$
 d=\frac1n\sum_i\partial^2_{z_i}b(x\mathbf1),\qquad
 o=\frac{H-nd}{n(n-1)},\qquad A=\frac{H}{2n^2},\qquad T=\frac{d-o}{2}.
$$
For a displacement $\boldsymbol v$ set $R=\sum v_i$. The quadratic Taylor term is
$$
 P(\boldsymbol v)=A R^2+T\sum_i(v_i-R/n)^2.
$$
The certificates give $A>0>T$ in both cases, so the Hessian has one positive and $n-1$ negative eigenvalues. They also verify every $g_i\ne0$. The identity $\sum g_i=nL=0$ holds at the exact roots.

| $n$ | $A$ | $T$ | $V$ | $m_2$ |
|---:|---:|---:|---:|---:|
| 5 | 183756.86634 | −208111.17308 | $5.37046841\cdot10^9$ | $6.90472085\cdot10^8$ |
| 9 | 7369234.86991 | −4411013.07944 | $2.02122908\cdot10^{15}$ | $1.78823496\cdot10^{11}$ |

On the productive simplex $z_i=x+hv_i$, write $v_i=1/n-s_i$, $s_i=(1-R)w_i$, $w_i\ge0$, $\sum w_i=1$, $0<R<1$. Here $hR$ is the distance of the outgoing total momentum to the opening boundary. The common leading measure is $\operatorname{Dirichlet}(1,\dots,1,3/2)$ in $(\boldsymbol s,R)$: $R\sim\operatorname{Beta}(3/2,n)$ is independent of the uniform simplex vector $\boldsymbol w$. Put $Y=\sum_i(w_i-1/n)^2$. Then
$$
 P=A R^2+T(1-R)^2Y,\quad
 \mu=\mathbb E Y=\frac{n-1}{n(n+1)},\qquad
 \sigma^2=\operatorname{Var}(Y)=\frac{4(n-1)}{(n+1)^2(n+2)(n+3)} .
$$
Indeed $\mathbb E\sum w_i^2=2/(n+1)$ and $\mathbb E(\sum w_i^2)^2=4(n+5)/[(n+1)(n+2)(n+3)]$ by the elementary simplex monomial integral. With rising factorials,
$$
 M_{ij}=\mathbb E[R^i(1-R)^j]
       =\frac{(3/2)_i(n)_j}{(n+3/2)_{i+j}},\qquad
 m_2=\mathbb E P^2=A^2M_{40}+2AT\mu M_{22}+T^2(\mu^2+\sigma^2)M_{04}.
$$
The uniform expansion $\mathcal B(x\mathbf1+h\boldsymbol v)=h^2P+O(h^3)$ gives the first formula in (1). For the ordered vertex $b=-h\sum_i g_i s_i+O(h^2)$, the leading second moment after dividing by $h^2$ is $V/[(n+3/2)(n+5/2)]$. This gives the second formula in (1).

## 3. Direction-resolved zeros

Fix either of the **exact** models in §1. For all sufficiently small $h>0$, each nonuniform angular vector $\boldsymbol w$ has exactly one value $R_c\in(0,1)$ giving a zero of $\mathcal B$ along the associated radial segment. Write $Z=\sqrt Y$ and $t_0=\sqrt{-T/A}$. Uniformly in nonuniform directions,
$$
 \frac{R_c}{(1-R_c)Z}=t_0+O(hZ).
 \tag{2}
$$
The sign is negative for $0<R<R_c$ and positive for $R_c<R<1$. On the uniform ray there are no zeros for $R>0$.

To prove this take $\boldsymbol e=(\boldsymbol w-\mathbf1/n)/Z$, a unit vector perpendicular to $\mathbf1$, and set
$$
 t=\frac{R}{(1-R)Z},\quad \lambda=\frac{h Z}{1+t Z},\qquad
 h\boldsymbol v=\lambda(t\mathbf1/n-\boldsymbol e).
$$
On every bounded $t$ interval the analytic expansion gives
$$
 \lambda^{-2}\mathcal B(x\mathbf1+\lambda(t\mathbf1/n-\boldsymbol e))
          =A t^2+T+O(hZ)
$$
also in the first derivative in $t$, by uniform boundedness of the Taylor remainder and its first derivatives on compact sets. The positive simple root $t_0$ therefore persists, is unique near $t_0$, and there are no other zeros on the bounded interval chosen to contain it. To exclude unbounded $t$, the ratio $P(\boldsymbol v)/\|\boldsymbol v\|^2=(At^2+T)/(t^2/n+1)$ is bounded below by a positive constant for all sufficiently large $t$. The error after factoring out $h^2\|\boldsymbol v\|^2$ is $O(h\|\boldsymbol v\|)$, uniformly small. The same bound holds on the uniform ray with limiting ratio $nA$. This proves (2), the signs and uniqueness. The nonzero radial derivative makes the zero set a smooth graph over the nonuniform interior angular vectors. Boundary directions can be included by continuity but need not carry spectral mass.

For a concrete **interior** example take $\boldsymbol w=(\mathbf1/n+\boldsymbol e_i)/2$, where $\boldsymbol e_i$ now denotes a standard coordinate vector. The exceptional entry may occupy any slot $i$. The limiting $R_c$ is approximately $0.3224599993$ at $n=5$ and $0.2672454142$ at $n=9$. At the exact root for that ray each ordered amplitude is
$$
 -\tfrac h2(1-R_c)g_i+O(h^2)\ne0 .
$$
Their average is exactly zero. This is consistent with [almost-everywhere noncancellation](../on-shell/THEOREM.md): the zero graph has codimension one, not positive volume.

## 4. How far can local retuning go?

Use the coordinates $(B_*,L)$, valid locally by the certified nonzero Jacobian determinant and the inverse function theorem. For bounded real $c,\ell$ choose $B_*=h^2c,\ L=h\ell$, always setting the actual half-width relative to that model's threshold as $\delta=x+h/n$. The coordinates can be varied independently. At the central model let $C_n^0=C_n$. Uniformly for $(c,\ell)$ in a compact set,
$$
 \frac{G_{2n}^{\rm os}}{C_n^0 h^{n+9/2}}
          =\mathbb E[(P+c+\ell R)^2]+O(h).
 \tag{3}
$$
This follows by joint analyticity: the shift in the model is $O(h)$, the Hessian changes by $O(h)$, and the normalized outgoing weight changes by a relative $O(h)$.

The unique limiting optimum is
$$
 \ell_*=-\frac{\mathbb E[RP]-M_{10}\mathbb EP}{M_{20}-M_{10}^2},
 \qquad c_*=-\mathbb EP-\ell_* M_{10}.
$$
Separating the conditional variance in $Y$ and projecting $R^2$ off the span of $1,R$ gives the minimum
$$
 m_{\min}=
 T^2\sigma^2 M_{04}
 +(A+T\mu)^2
 \left[M_{40}-M_{20}^2-\frac{(M_{30}-M_{10}M_{20})^2}{M_{20}-M_{10}^2}\right] >0 .
$$
The first term is already strict: the angular variation cannot be removed by adjusting an intercept and a radial slope.

This lower bound is not restricted to paths assuming the stated coordinate scales. Fix a sufficiently small closed neighborhood on which $(B_*,L)$ are coordinates, with the root in its interior. Uniformly there,
$$
 \mathcal B=B_*+hLR+O(h^2),
$$
and the normalized measure and prefactor are bounded above and away from zero relative to the common Dirichlet measure and $C_n^0$. Any sequence with bounded left-hand side in (3) has $\|B_*+hLR\|_2=O(h^2)$. Since the Gram matrix of $1,R$ is positive definite, $B_*=O(h^2)$ and $L=O(h)$. Thus the actual minimum over that neighborhood has leading coefficient $C_n^0 m_{\min}$, attained asymptotically at the indicated scaling. This is a **local** statement at fixed excess $h$, not an optimization over all disorder shapes or all thresholds.

| $n$ | $c_*$ | $\ell_*$ | $m_{\min}/m_2$ | $C_n^0m_{\min}$ |
|---:|---:|---:|---:|---:|
| 5 | 36925.13935 | −147266.14219 | 0.24405827 | 17542.62074 |
| 9 | 574102.52503 | −3575038.03038 | 0.21651787 | 1494.43733 |

## 5. Reproducible existence and derivative certificate

[certificate.py](certificate.py) uses exact integer operations and outward 384-bit dyadic boxes from [the earlier certificate](../on-shell/verify.py). For each triple $(n,p,q)$ in its short list take the center $\boldsymbol a=\pi(p,q)/2^{180}$ and the closed max-norm square with radius $\pi\,2^{-130}$ about it. The approximate locations are not inputs. The program performs the following checks.

1. Strict admissibility throughout the square. All trigonometric centers are dyadic multiples of $\pi$, evaluated by half angles and enclosed over the square by the Lipschitz bound with $\pi<4$. Every intermediate positive square root and every inverse is checked. The last sector is at the edge by parameterization.
2. Put $f=(B_*,L)$, and use complex boxes for the value and derivatives $(F_x,F_Q,F_u,F_{ux},F_{uQ},F_{uu})$ in radians. The implementation propagates actual derivatives by product and chain rules, not finite differences. The [geometric Green expansion](../on-shell/THEOREM.md) stores a state $(k,r,l)$ for the exponent $b_k\exp(i[r(x-\pi)+lu]/2)$, where $b_k$ is the last contact root, or the incoming ratio at $k=0$. The extra $l$ distinguishes paths with the same value but different one-slot derivatives. Evaluating once with all slots shifted and then once for each slot also gives $H$, $g_i$ and all the ordered diagonal second derivatives.
3. The box enclosure $J$ of $Df$ has determinant separated from zero (approximately $-3.52151025\cdot10^{10}$ and $-9.54920314\cdot10^{13}$ respectively). Let $M$ be the **exact rational inverse of the midpoint matrix** of $J$. Direct interval tests verify
$$
 \|M f(\boldsymbol a)\|_\infty<2^{-130}/4,\qquad
 \|I-MJ\|_\infty<1/2.
$$
The latter uses maximum row sums. Hence $\boldsymbol z\mapsto \boldsymbol z-M f(\boldsymbol z)$ contracts the entire square into itself. Its unique fixed point is an actual joint zero, without assuming any rounded decimal is a root.
4. Over each entire square, the script certifies $A>0>T$, each $g_i\ne0$, and the coefficient enclosures. In using $V=\sum_i g_i^2$ it uses the proven exact equality $L=0$ at the fixed point. All moments use rational formulas; the prefactor uses the previous Machin enclosure of $\pi$.

[real_space.py](real_space.py) is an independent diagnostic at the center using 60-digit arithmetic, centered differences and source radius 1024 in the relative coordinate. It estimates $T$ using the $n$ placements of a contrast vector with one entry $n-1$ and the others $-1$, not by differentiating the grouped geometric terms. For $h=10^{-7}$ on the half-contrast ray it checks opposite signs of the averaged vertex at radial values $0.01$ on either side of the limiting front, and mixed signs among individual orderings. These finite-radius checks are **not** used as proof or as an enclosure of the exact finite-$h$ node.

No assertion is made that the two examples exhaust all solutions, that higher vanishing orders are impossible, or that a physical experiment lies at either exact tuning.
