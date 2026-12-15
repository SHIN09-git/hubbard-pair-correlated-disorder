# A pulse experiment that measures the first open coefficient

Research draft. This note changes the **time protocol**, not the spatial disorder or the measured clean band. It connects [the first-open on-shell vertex](../on-shell/THEOREM.md) to an actual ensemble-averaged probability. The proof includes a weak-disorder, long-time joint limit. The original sudden quench is different; see §8.

## 1. Statement and order of limits

Use the notation and hypotheses of [the vertex note](../on-shell/THEOREM.md): $J,U>0$, $0<|K|<\pi$, $E=\sqrt{U^2+16J^2\cos^2(K/2)}<4J$, $Q=2\arccos(E/4J)$, and an even nonnegative spectral density $S\not\equiv0$ with closed essential support $A$ on the momentum circle. Here require $S$ bounded. Use the first $n\ge1$ for which $K+nA$ meets $(-Q,Q)$ modulo $2\pi$. Assume the **strict lower gap**
$$
 (K+jA)\cap[-Q,Q]=\varnothing\pmod{2\pi}\qquad(0\le j<n). \tag{1}
$$
The zeroth condition follows from $U>0$. Elastic scattering need not be closed. This note does **not** take a lower gap to zero; the constants need not be uniform there.

Let $\xi_x$ be a real centered stationary Gaussian field with spectral measure $\mu(dq)=S(q)dq/(2\pi)$. On $0\le t\le T$ apply the common potential
$$
 Wg(t/T)(\xi_x+\xi_y)
$$
to the two particles. The **same** field is held throughout. Initially use the clean bound pair at $K$. At the end measure the loss from the entire clean bound band, not the return probability. Write $L_g(T,W)$ for that loss averaged over the field, taking the ring size to infinity **first at fixed $T,W$**. One can discretize $\mu$ by the masses of symmetric momentum cells, with incoming allowed momenta tending to $K$. Point sampling with the usual $1/N$ weight is equivalent for bounded piecewise-continuous representatives. Use the dimensionless units of [the base paper](https://doi.org/10.5281/zenodo.23552352), with the hopping unit held fixed.

**Theorem A (fixed shape).** Let $g\in C^\infty(\mathbb R)$ be real, not identically zero, and supported in $[0,1]$. Suppose
$$
 S(q)\le C|\sin(q/2)|^\nu,\qquad 0\le\nu\le1
$$
almost everywhere. Every bounded density admits $\nu=0$; a gap around zero admits $\nu=1$. For $T>e$ put
$$
 \Lambda=\left[T\big(\log T+T^{(1-\nu)/2}\big)\right]^{1/2}.
$$
Along any sequence with $T\to\infty$, $|W|\ge T^{-b}$ for some finite $b$, and
$$
       |W|\Lambda\sqrt{\log T}\longrightarrow0,
$$
one has
$$
 \boxed{\displaystyle
 \lim\frac{L_g(T,W)}{|W|^{2n}T}
     =G_{2n}^{\rm os}\int_0^1 g(s)^{2n}\,ds \ \in(0,\infty).} \tag{2}
$$
Here $G_{2n}^{\rm os}$ is exactly (7) in [the vertex note](../on-shell/THEOREM.md), including the Gaussian $n!$ and $S$ normalization. In particular for a high-pass band with $q_0>0$ the upper restriction is just $|W|\sqrt{T}\log T\to0$. It allows any fixed power $T=|W|^{-a}$ with $0<a<2$. The polynomial lower bound on $|W|$ keeps small nonresonant switch transients negligible compared with the requested scale.

**Theorem B (long flat top).** Assume a genuine gap in $S$ about $0$. Fix $0<\rho<1$ and a real smooth function $h$ equal to zero on $(-\infty,0]$ and one on $[1,\infty)$. Instead take
$$
 g_T(s)=h(T^{1-\rho}s)h(T^{1-\rho}(1-s)).
$$
Thus the disorder is fully on except for two ramps of duration $T^\rho$ each. Under the same polynomial lower bound and the sufficient upper restriction
$$
 |W|\sqrt T(\log T)^{n+2}\longrightarrow0 ,
$$
the limit in (2) for $L_{g_T}$ is $G_{2n}^{\rm os}$ **without** an envelope factor. All the power examples above are still allowed. The logarithms in these sufficient conditions are not claimed optimal.

For both protocols, at each fixed perturbative degree $d<2n$ the Taylor coefficient $[W^d]L$ decays faster than any power of $T$, while $[W^{2n}]L/T$ has the respective limit in (2). These coefficient assertions do not require choosing $W(T)$. The probability assertions are stronger: they control the rest of the series on the specified joint window. Neither is a fixed-$W$ lifetime or a kinetic-scale limit.

## 2. A Hilbert space for the average

In the even relative coordinate write $H(P)=-t(P)(\mathcal T+\mathcal T^*)+U|0\rangle\langle0|$, where $t(P)=2J\cos(P/2)$, $e(P,p)=-2t(P)\cos p$, and $E_b(P)=\sqrt{U^2+4t(P)^2}$. Denote the unit bound vector by $b_P$. The remaining subspace is denoted by $c$ (at $t=0$ the zero-energy complement). Use the bound and even-wave spectral resolution of [the model](https://github.com/SHIN09-git/hubbard-pair-correlated-disorder/blob/459c3e739e9ba34d71d685210aba5997e10beb29/paper/source/main.tex#L294).

Use the orthogonal sum of chaos levels
$$
 \mathscr H_l=L^2_{\rm sym}(\mu^{\otimes l};\ell^2_{\rm even}(\mathbb Z)),\qquad
 P=K+q_1+\cdots+q_l,\qquad \mathscr L=H(P)-E.
$$
Start with $b=b_K$ on level zero. Sums need not be folded: a $2\pi$ change of representative is accompanied by the relative gauge $(-1)^r$. With $M_q(r)=2\cos(qr/2)$ define
$$
 (V^+f_l)_{l+1}=\sqrt{l+1}\ {\rm Sym}\big[M_{q_{l+1}} f_l(q_1,\ldots,q_l)\big],
 \quad V^-=(V^+)^*,\qquad V=V^++V^- . \tag{3}
$$
Here symmetrization is the average. In the scaled time $s=t/T$, solve
$$
 i\partial_s\Psi=T(\mathscr L+Wg(s)V)\Psi,\qquad \Psi(0)=b. \tag{4}
$$
Use $g_T$ in place of $g$ for Theorem B. Then
$L_g=\|\Pi_c\Psi(1)\|^2$, with clean complementary projection in every fiber.

For clarity, (3) is the multiplication rule in the normalized Gaussian Wick basis, **not an extra physical bath**. On a ring, a degree-$l$ Wick product of modes labeled by $q_i$ accompanies total momentum $P$. Multiplication by a mode either adds its label or pairs it with one existing opposite label, removing that label. The latter uses $M_{-q}=M_q$ and the mode variance. The Wick isometry gives the factor $l!$ for an unnormalized symmetric kernel of degree $l$, hence (3) after normalization. This follows directly by comparing coefficients in the product of two Gaussian exponentials with their self-variances subtracted. It also treats real self-opposite modes. For general background on stationary fibers and Gaussian chaos see [Duerinckx and Shirley](https://arxiv.org/abs/2004.12025). The two-particle bounds below are derived here.

On levels $\le m$, $V$ has norm at most $C\sqrt{m+1}$ into levels $\le m+1$, by (3). Thus the $j$-insertion Duhamel term has norm at most $(C T|W|)^j/\sqrt{j!}$, uniformly for bounded pulse height and bounded spectral mass, on rings as well as in the limit. The series and its differentiated equation converge at fixed $T,W$; the bound with one extra $\sqrt{j+1}$ also converges. The equation preserves norm by symmetry. For an approximate finite-level solution, the error in norm is bounded by the initial error plus the time integral of the residual norm, by differentiating the squared norm of the difference. These arguments require no uniform bound on the random field in physical space.

To justify the ring limit term by term, use the relative twist of the base paper. The infinite bound vector decays exponentially uniformly in $P$ since $U>0$. Truncating it well before the boundary gives an exponentially accurate approximate eigenvector, uniformly for either twist. The exact positive bound eigenvalue is isolated for large rings: the gap above the free upper edge is uniformly positive and a positive rank-one perturbation can create at most one eigenvalue above that edge. This proves uniform convergence of the corresponding projectors on the relevant vectors. For any fixed time and fixed number of insertions, approximate the bounded clean propagators by finite polynomials, and truncate the initial tail first. Then no step can reach the wrap boundary on sufficiently large rings. Finite contractions are integrals of continuous functions of the signed transfers, up to representative choices on null boundaries. Cell masses converge weakly and have vanishing boundary mass; terminal inner products respect the gauge. Removing the approximations and summing by the uniform series bound proves the assertion. In particular the use of (4) does not exchange the large-$T$ and ring limits.

## 3. The resolvent weight estimate

Put $\eta=T^{-1}$ and
$$
 A_u=(|\mathscr L-u/T|+\eta)^{-1/2},\qquad
 R_u=((u+i)/T-\mathscr L)^{-1}.
$$
Here $A_u$ denotes a weight, not the transfer support $A$. We have $\|A_u^{-1}R_u A_u^{-1}\|\le\sqrt2$. For $|u|,|v|\le c_0 T$ with a sufficiently small fixed $c_0>0$, we claim on levels $\le m$ that
$$
 \|A_v V A_u\|\le C\sqrt{m+1}\,\Lambda\, (1+|v-u|)^{\nu/4}. \tag{5}
$$
With a gap around zero the last factor can be omitted at $\nu=1$, by making $c_0$ small depending on the gap.

We prove this estimate, including the role of the contact interaction. Write $E_u=E+u/T$. These energies stay away from zero, from both extrema of the bound band, and from the global free upper edge. For $V^+$ use that symmetrization is a contraction and the output weight depends symmetrically on labels. It suffices at fixed $P$ to bound
$$
 \int \|A_v(P+q) M_q A_u(P)\psi\|^2\,d\mu(q)
$$
for unit $\psi$, omitting the level factor. The reversed bound for $V^-$ follows by adjunction.

**Local spectral weights.** The even continuum waves for $0<p<\pi$ are
$$
 \phi_{P,p}(r)=
 \frac{D_p\cos(pr)+U\,{\rm sgn}(t)\sin(p|r|)}
      {\sqrt{\pi(D_p^2+U^2)}},\qquad D_p=2|t|\sin p .
$$
In a fixed neighborhood of $E_u$ one has $|t|\ge c>0$, so $|\phi_{P,p}(r)|\le C(1+|r|)D_p$. A vector with bounded exponential weight in $r$ has continuum spectral density bounded by $C D_p$ there, since $|de/dp|=D_p$. In particular
$$
 \|A_u(P)\Pi_c f\|\le C_\gamma\sqrt{\log T}\ \|e^{\gamma|r|}f\| . \tag{6}
$$
At $t=0$ the complement is separated. The same local density bound holds for evaluation at $r=0,\pm1$, using even projections of point vectors.

An outgoing bound projection costs at most $CT\log T$ in the squared estimate since
$\int (|E_b(P+q)-E_v|+\eta)^{-1}d\mu(q)\le C\log T$ by the simple roots of the bound dispersion. For an incoming bound projection and outgoing continuum use uniform exponential localization of $b_P$, (6), and the trivial incoming weight $\sqrt T$. We are left with the continuum-to-continuum part.

**Reduction to free momenta.** Put $f=A_u(P)\Pi_c\psi$, $f_0=f$, $f_1(r)={\rm sgn}(r)f(r)$ with sign zero at zero. Hats on sequences denote ordinary Fourier transforms with Parseval measure $d\xi/(2\pi)$. The cosine and sine in the wave formula have bounded coefficients and use respectively the transforms of $f_0$ and $f_1$. Multiplication by $M_q$ gives two shifts. Squaring the finite sum and changing variables from $p$ to $\xi=p\pm q/2$ bounds the remaining contribution by a constant times sums of
$$
 \int |\widehat f_j(\xi)|^2
     \int\frac{|\sin(q/2)|^\nu\,dq}{|\epsilon(a)+\epsilon(b'+q)-E_v|+\eta}\,
         \frac{d\xi}{2\pi}, \tag{7}
$$
where $\epsilon(z)=-2J\cos z$ and $(a,b')=(P/2\pm\xi,P/2\mp\xi)$. Just one of the two single-particle momenta is shifted. Write $d(\xi)=\epsilon(a)+\epsilon(b')-E_u=e(P,\xi)-E_u$.

For the inner integral use
$$
 |\sin(q/2)|\le C\left(|\sin(b'+q)|+
              |\cos(b'+q)-\cos b'|^{1/2}\right).
$$
This follows from the chord distance on the circle and $|\sin b'|\le|\sin(b'+q)|+\sqrt{2|\cos(b'+q)-\cos b'|}$. With $z=\epsilon(a)+\epsilon(b'+q)-E_v$ the cosine difference is bounded by $C(|z|+|d|+|v-u|/T)$. Uniformly in the offset, the set $|z|\le\lambda$ has length at most $C\sqrt\lambda$, and its integral with weight $|\sin(b'+q)|^\nu$ is at most $C\lambda^{(1+\nu)/2}$ for $0<\lambda\le1$; change variables to the cosine. A dyadic sum from $\eta$ to a fixed constant bounds the inner integral by
$$
 C\left[\log T + T^{(1-\nu)/2}(1+|v-u|)^{\nu/2}
                    +\sqrt T\,|d|^{\nu/2}\right]. \tag{8}
$$
Read exponent zero as a factor of one. With a gap around zero one can instead integrate only on the support. If $|d|$ and $|z|$ are both small, $|\sin(b'+q)|$ is then bounded below: an extremum of the cosine with unchanged value would require $q=0$ modulo $2\pi$. Compactness gives the bound for sufficiently small $c_0$. The inner integral is therefore $O(\log T)$ for $|d|$ small and $O(\sqrt T)$ otherwise.

**Free-shell tail despite the contact term.** We need
$$
 \int |d(\xi)|^{\nu/2}|\widehat f_j(\xi)|^2\,\frac{d\xi}{2\pi}
        \le C T^{1-\nu/2}\qquad(j=0,1). \tag{9}
$$
This is not an assumption that free momentum diagonalizes the interacting problem. The portion $|d|\le\eta$ follows from $\|f\|^2\le T$. On a free annulus $\lambda<|d|\le2\lambda$, $\lambda\ge\eta$, we show the unweighted squared mass is at most $C\lambda^{-1}\log(1+\lambda T)$.

Split $f$ by the **interacting** energy at distance $\lambda$ from $E_u$. The high part has squared norm at most $1/\lambda$, even after multiplication by sign. For the low part $F$ one has $\|(H(P)-E_u)F\|\le\sqrt\lambda$. Put $\zeta=\big|2|t(P)|-E_u\big|$. At $0,\pm1$ the squared absolute values of $F$ are bounded by
$$
 C\sqrt{\zeta+\lambda}\,\log(1+\lambda T).
$$
Indeed the local density is bounded by $C D_p\le C\sqrt{\zeta+\lambda}$ on the low interval, and Cauchy–Schwarz integrates the squared resolvent weight there. This is for small $\lambda$; for $\lambda$ bounded below the coarser $C\log T$ follows from (6) by duality. In free Fourier coordinates, $d$ times the transform of $F$ is a term of norm $\le\sqrt\lambda$ plus the transform of a contact term. The same holds for $\operatorname{sgn}(r)F$: the extra commutator with hopping uses only $0,\pm1$. The squared supremum of each such local transform is bounded by the displayed local estimate. Finally the free annulus has length at most $C\lambda/\sqrt{\zeta+\lambda}$ for small $\lambda$, by the cosine dispersion near the positive upper edge; if the whole interval lies above that edge it is empty. Dividing by $|d|\ge\lambda$ proves the mass bound. For $\lambda$ bounded below use the coarser bound and the finite range of $d$. Summing over $\lambda=2^j/T$ gives (9), since $\sum_{j\ge0}(1+j)2^{-j(1-\nu/2)}<\infty$.

Now (7)–(9) and $\|f_j\|^2\le T$ imply the square of (5) after reinstating the level factor. With a genuine gap the improved integral bound above (9), using (9) at $\nu=1$ on $|d|$ bounded below, gives (5) without a frequency loss.

## 4. Separating resonant crossings

For a small fixed $\kappa>0$ partition the identity at each momentum into three commuting spectral projections:
* $B$ is the bound line if $|E_b(P)-E|\le\kappa$, zero otherwise.
* $C$ is the **whole** continuum if $2|t(P)|\ge E-\kappa$, zero otherwise.
* $D=1-B-C$.

Both $B$ and $C$ cannot be present in one fiber for sufficiently small $\kappa$. By (1), reflection symmetry and compactness, going from a $B$ momentum to a $C$ momentum requires at least $n$ transfers in $A$. To see this, let $\kappa\downarrow0$ in any putative shorter path. Its limit would go from $\pm K$ to the closed continuum in fewer than $n$ steps. On chaos levels each insertion in (3) changes momentum by a member of $A$ or its negative, even when a label is removed. The separation therefore applies to the operator product.

Choose $c_0<\kappa/4$ in §3. On $D$, $R_u$ is uniformly bounded also in the norm with weight $e^{\gamma|r|}$ for some fixed small $\gamma>0$. Indeed, if a whole continuum is removed only the uniformly localized bound line can remain. Otherwise the free band is separated; if needed, shift the excluded bound line a fixed distance away using its uniformly decaying projector. Conjugation by a truncated exponential changes hopping and this projector by $O(\gamma)$ in norm. Invert by a Neumann series and remove the truncation. All these estimates apply fiberwise, including the cutoff projections, and hence in the chaos norm. Multiplication by $V$ preserves the weighted space with the same $O(\sqrt{m+1})$ cost on levels $\le m$.

In a product of factors $A_v V A_u$ with intermediate $A_u^{-1} R_u A_u^{-1}$, consider a consecutive stretch from $B$ to $C$ with only $D$ in between. Write its length in insertions as $l$. Recombine the intervening weights and resolvents. The input $A_u B$ maps to the exponential space with norm $O(\sqrt T)$, each $D R$ preserves it uniformly, and the outgoing $C A_v$ costs only $O(\sqrt{\log T})$ by (6). Consequently, on paths with at most $m$ insertions from level zero, the whole stretch costs at most
$$
            (C_1\sqrt m)^l \sqrt{T\log T},\qquad l\ge n, \tag{10}
$$
where $C_1$ is a constant, not a projection. In particular the $n-1$ compulsory intermediate detunings cannot be charged as independent near-resonant factors.

## 5. Controlling the full evolution

We give the truncation details because a fixed-order calculation alone does not imply (2). Write $f=g$ or $g_T$, set $f_\pm(s)=e^{\pm s}f(s)$ and use $\hat f(u)=\int e^{ius}f(s)\,ds$ with inverse measure $du/(2\pi)$. Put
$$
 M=\lfloor\log T\rfloor,\quad L_0=c_0 T/(2M),\quad
 B_T=\begin{cases}1&\text{fixed shape},\\ \log T&\text{flat top}.\end{cases}
$$
Subscript $<$ on a function means smooth Fourier truncation by a cutoff bounded by one, equal to one for $|u|\le L_0/2$ and zero for $|u|\ge L_0$ (a fixed smooth profile rescaled). For the three functions $f,f_\pm$ this changes them in both $L^\infty$ and $L^1$ by $O(T^{-D_*})$ for **every** $D_*>0$. For the flat top, integration by parts $a$ times bounds $\hat f$ and its first two derivatives for $|u|\ge1$ by $C_a T^{(1-\rho)(a-1)}|u|^{-a}$ for integers $a\ge1$; the same applies to $f_\pm$ using the product rule. Use arbitrarily large $a$ and integrate the inverse transform with up to two derivatives of the discarded part. The fixed-shape bounds are immediate. In either case the Fourier transforms are bounded by $C/(1+|u|)$, with truncated $L^1$ norms at most $C B_T$. For fixed shape one can include any fixed polynomial weight in that $L^1$ bound. In the flat-top case we will use the gap version of (5).

Define $z_1,\ldots,z_M$ by the damped causal equations on the full scaled time line:
$$
 \begin{aligned}
 (i\partial_s-T\mathscr L+i)z_1 &= T(f_-)_{<} V b,\\
 (i\partial_s-T\mathscr L+i)z_j &= T f_{<} V z_{j-1}\quad(j\ge2).
 \end{aligned} \tag{11}
$$
The homogeneous propagation decays as $e^{-(s-s')}$ for $s\ge s'$. Each source in (11) gives a Fourier multiplier $R_u$ at the cumulative frequency $u$ (the prefactor $T$ is included in $R_u$). In particular $z_j$ is the integral of
$$
 e^{-iu_j s} R_{u_j} V R_{u_{j-1}}V\cdots R_{u_1} V b
$$
against the $j$ Fourier factors with increments $u_i-u_{i-1}$, $u_0=0$, the first from $(f_-)_{<}$ and the rest from $f_{<}$. Every partial sum stays within $c_0 T$. Insert the weights of §3, using $\|A_0^{-1}b\|=T^{-1/2}$ and $\|A_{u_j}\|\le\sqrt T$ at the ends. By (5),
$$
       \sup_s\|z_j(s)\|\le (C_2\sqrt j\,\Lambda B_T)^j . \tag{12}
$$
The extra frequency factor for fixed shape is integrable **per increment**, not per cumulative frequency.

Both theorem assumptions give $x\sqrt M\to0$ for $x=|W|\Lambda B_T$. Thus $\sum_{j\le M}|W|^j\|z_j(s)\|$ is uniformly bounded and its last term is smaller than every inverse power of $T$, since $(C_2 x\sqrt M)^M=\exp[-\omega(\log T)]$. On $0\le s\le1$ the approximate solution
$$
        \widetilde\Psi(s)=b+e^s\sum_{j=1}^M W^j z_j(s)
$$
satisfies (4) with superpolynomially small integrated residual: the cutoff mismatches cost at most a polynomial times their superpolynomial errors by (12) and (3), and the omitted last forcing costs at most $C T |W| \sqrt{M+1}\, |W|^M\sup_s\|z_M(s)\|$. Its initial error is also superpolynomially small. Indeed on $s\le0$ the truncated sources have superpolynomially small $L^1$ tails inherited from the original supports; iterate (11) with norm cost at most $CT\sqrt{M+1}$ per step times that tail norm. By §2 the exact solution and this approximation differ at $s=1$ by $O(T^{-D_*})$ for every $D_*>0$. This error is negligible even after division by $|W|^n\sqrt T$ by the assumed lower bound.

For the final output replace $e z_j(1)$ by
$$
 Y_j=-iT e^{-iT\mathscr L}\int_{\mathbb R} e^{iT\mathscr L s}
  \begin{cases}
   f_{<}(s)Vb,&j=1,\\
   (f_+)_{<}(s)Vz_{j-1}(s),&j>1
  \end{cases} ds. \tag{13}
$$
In the weighted sum with coefficients $W^j$ this is again a superpolynomial error. The causal representation at 1 has $e^s(f_-)_{<}$ or $e^s f_{<}$ on $s\le1$; these differ in $L^1$ there from the replacements by superpolynomial errors, and the added tail on $s>1$ in (13) is as small. Use (12) for all $s$. At any **fixed** $j$ the same replacements, initial and source estimates hold for the coefficient alone, since the remaining costs are polynomial for fixed $j$.

In frequency variables the final operation in (13) instead of $R_{u_j}$ is multiplication by
$-iT e^{-iT\mathscr L}\widehat F_{<}(T\mathscr L-u_{j-1})$,
where $F=f$ for $j=1$ and $F=f_+$ otherwise. It has norm at most $C\sqrt T$ **after** right multiplication by $A_{u_{j-1}}^{-1}$, by Fourier decay. The frequency support implies that the only possible output in $\Pi_c$ belongs to $C$ from §4. Hence $\Pi_cY_j=0$ for $j<n$. For $j\ge n$, between $b\in B$ and this output, decompose intermediate propagators by $B,C,D$. Take the first $C$ and the last $B$ before it. Apply (10) on that stretch and (5) elsewhere, including a weight $A_{u_{j-1}}$ at the last output if needed. The $C\sqrt T$ terminal cost cancels the incoming $T^{-1/2}$. The at most $3^j$ projection choices are absorbed into the constant to the power $j$. As $\Lambda\ge1$,
$$
 \|\Pi_cY_j\|\le (C_3\sqrt j)^j B_T^{j-1}
                  \sqrt{T\log T}\,\Lambda^{j-n}
              \qquad(n\le j\le M). \tag{14}
$$
Dividing the weighted tail $j>n$ by $|W|^n\sqrt T$ gives at most
$$
 C_n\sqrt{\log T}\,B_T^{n-1} x=o(1).
$$
Indeed the ratio of successive majorants is $\le C_4\sqrt M\,x=o(1)$, and the first one tends to zero by the respective hypothesis. This proves that **the entire probability** is determined to leading order by $\|\Pi_cY_n\|^2$.

## 6. Evaluation of the first term

An output of $Y_n$ in $C$ can only have $n$ creations: any annihilation would leave fewer than $n$ labels and could not reach $C$. By (3) one therefore obtains $\sqrt{n!}$ times the symmetrized kernel. For each tuple in $A^n$ ending at a $C$ momentum, every intermediate momentum has the **whole** fiber in $D$: an earlier $C$ is impossible by (1) and an intermediate $B$ would give a shorter crossing. We may evaluate the intermediate resolvents at $E$ to leading order. Here are details controlling this operation even for the varying pulse.

For an ordering define the localized source
$$
 F_{\rm ord}(\mathbf q)=
 M_{q_n}(E-H(P_{n-1}))^{-1} M_{q_{n-1}}\cdots
         (E-H(P_1))^{-1}M_{q_1} b_K ,
 \qquad P_i=K+\sum_{l=1}^i q_l .
$$
For $n=1$ use $M_{q_1}b_K$. Put $\bar F={\rm Sym}\,F_{\rm ord}$. These are defined here only for final $C$ momenta. The uniform detunings and the weighted resolvent identity show that using $R_{u_i}$ instead in an ordering changes this source in exponential norm by at most
$C_n\sum_{i<n}(1+|u_i|)/T$.
For any localized source $F'$ at this endpoint the terminal factor in (13), projected to $C$, has output norm at most $C\sqrt T\|e^{\gamma|r|}F'\|$ by the bounded continuum density near $E$ and the uniform $L^2$ Fourier norm. Its shifted argument remains supported in that neighborhood. Integrating the source error against the $n-1$ Fourier factors thus gives $o(\sqrt T)$ in norm: for fixed shape use the first moments, and for the flat top use
$$
 \int |u|\,|\widehat f_{<}(u)|du\le C T^{1-\rho}
$$
and likewise for $f_\pm$, by splitting at $T^{1-\rho}$ and using §5. The other factors cost only powers of $\log T$ for fixed $n$.

The frequency convolution that remains is the transform of the time product $(f_-)_{<}\,(f_{<})^{n-2}\,(f_+)_{<}$ for $n\ge2$, or $f_{<}$ for $n=1$. Replacing that product by $f^n$ has superpolynomially small $L^1$ error and hence negligible effect even with the terminal factor $T$. Consequently $\Pi_cY_n$ differs by $o(\sqrt T)$ from the level-$n$ vector
$$
       -i\sqrt{n!}\,T e^{-iT\mathscr L}
                  \widehat{f^n}(T\mathscr L)\,C\bar F . \tag{15}
$$

For final momentum $P_n$ the continuum spectral density $\sigma_{\mathbf q}(e')$ of $\bar F$ is
$|\langle\phi_{P_n,p},\bar F\rangle|^2/D_p$ at $e'=e(P_n,p)$ in the band, and zero outside. It extends continuously by zero at the upper edge by the local bound in §3. For these momenta $|t(P_n)|$ is bounded below, so the same wave estimate gives a uniform bound on the full density, including the lower edge. If the output is open at $E$, [the vertex normalization](../on-shell/THEOREM.md) gives
$$
 2\pi\sigma_{\mathbf q}(E)=
       2\frac{U}{E}\frac{D}{D^2+U^2}|B_n(\mathbf q)|^2,
       \qquad D=\sqrt{4t(P_n)^2-E^2}.
$$
The squared norm in (15) divided by $T$ is
$$
 n!\int_{P_n\ \mathrm{in}\ C}\prod_i d\mu(q_i)
     \int_{\mathbb R}|\widehat{f^n}(y)|^2
           \sigma_{\mathbf q}(E+y/T)\,dy .
$$
The transforms are uniformly $O((1+|y|)^{-1})$ by the bounded total variation of $f^n$. They converge pointwise to the transform of $g^n$ or $\mathbf1_{[0,1]}$, respectively. Dominated convergence and Parseval give (2) and its flat-top version. Finiteness and positivity follow from the strict gap and the [noncancellation result](../on-shell/THEOREM.md). This calculation restores both the $2\pi$ and $n!$ factors; a single deterministic ordered transfer tuple alone carries no factorial.

## 7. Fixed Taylor coefficients

At fixed degree, use the fixed-$j$ observation following (13), together with exact momentum exclusion in the cutoff representation. Every projected amplitude of degree $<n$ is superpolynomially small. The other fixed degrees are at most polynomial by the Duhamel bound. In the squared norm at degree $<2n$ at least one factor has degree $<n$; at $2n$ only the pair $(n,n)$ survives at scale $T$. This proves the coefficient assertions separately from the joint limit.

## 8. What changes for abrupt switching

For the rectangular pulse $f=\mathbf1_{[0,1]}$ and $n\ge2$ under (1), the second-order coefficient instead has the strictly positive limit
$$
 \lim_{T\to\infty}[W^2]L_{\rm rect}(T,W)
   = 2\int \left\|(E-H(K+q))^{-1}\Pi_c M_q b_K\right\|^2 d\mu(q)
   \quad\in(0,\infty). \tag{16}
$$
Here the inverse acts **only on the complement**, so an elastic bound pole is immaterial. Indeed the first amplitude there has squared spectral factor
$2[1-\cos(T(e'-E))]/(e'-E)^2$. The continuum is uniformly separated by (1). The oscillating integral vanishes by the Riemann–Lebesgue lemma for every nonflat fiber and dominated convergence; flat fibers are a null set. The integrand is positive almost everywhere: to be purely bound the sequence $a^{|r|}\cos(qr/2)$, with $a\ne0$ the initial geometric ratio, would have to be geometric on $r\ge0$. Its first three entries would require $\cos q=\cos^2(q/2)$, hence $q=0$ modulo $2\pi$.

Thus the original switch-on experiment already has a nonzero bounded off-shell term at order $W^2$ even when its **linear-in-time** coefficient at that order is zero. For instance if $|W|T^2\to0$, the crude Duhamel tail after the first amplitude is $O((WT)^2)=o(|W|)$ in norm, so (16) also gives the limit of $L_{\rm rect}/W^2$ on that narrower window. It would be incorrect to insert the rectangular indicator into (2) merely because smooth flat tops approach it in $L^2$. The latter still require ramps of growing physical duration. This note does not compute the general higher-order secular coefficients after a sudden switch or prove a finite-disorder lifetime.
