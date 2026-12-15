# The fourth-order secular coefficient after a sudden switch

Research draft. We return to the **rectangular protocol and clean bound-band observable** in [the original paper](https://doi.org/10.5281/zenodo.23552352). Unlike [the pulse experiment](../pulse/THEOREM.md), the switch now creates a term at the energies of *other* bound pairs. We compute its contribution in a separated regime. The result is for a Taylor coefficient, not a claim that its secular part dominates the full loss at fixed disorder.

## 1. The statement

Use $J,U>0$, $0<|K|=k<\pi$, $t(P)=2J\cos(P/2)$, $e(P,p)=-2t(P)\cos p$, $E_b(P)=\sqrt{U^2+4t(P)^2}$, $E=E_b(K)<4J$. Let $H(P)$ be the clean relative operator and $b_P$ the unit bound vector. Use a real, centered, stationary common Gaussian field with even bounded nonnegative density $S\not\equiv0$, closed essential support $A$ on the circle and $\mu(dq)=S(q)dq/(2\pi)$. Write $I_j=K+jA$ on the circle, and let $P_j=K+\sum_{i=1}^j q_i$ in an ordering. Assume
$$
 \begin{aligned}
 & E>\max_{P\in I_1} 2|t(P)|,\qquad
    E\notin E_b(I_1),\\
 & \min_{P\in I_1} E_b(P)>\max_{P\in I_1} 2|t(P)|,\qquad
    \min_{P\in I_1\cup I_2}|t(P)|>0 . \tag{1}
 \end{aligned}
$$
These are **sufficient**, not necessary, conditions. They put the entire one-transfer spectrum away from the initial energy, separate its bound and free bands even across different momenta, and avoid flat relative fibers in the first two steps. In particular transfers are bounded away from zero. No analogous gap between $E$ and the two-transfer continuum is required.

Take the large-ring limit first at fixed time, as in [the pulse note, §2](../pulse/THEOREM.md). For a constant potential $W\xi$ applied from time $0$ to $t$, let $L(t,W)$ be the expected loss from the entire clean bound band. Write $[W^j]L$ for its Taylor coefficient at fixed time, **not** its $j$-th derivative. The theorem is
$$
 \boxed{\displaystyle
 \lim_{t\to\infty}\frac{[W^4]L(t,W)}{t}
     = G_4^{\rm direct}+G_4^{\rm start}.} \tag{2}
$$
Both terms are nonnegative. The first is the [clean-shell weight](../on-shell/THEOREM.md) at two insertions, zero if no two transfers open a continuum at $E$. Explicitly, with $M_q(r)=2\cos(qr/2)$ put
$$
 d(q)=(E-H(P_1))^{-1}M_{q} b_K,\qquad
 f(q_1,q_2)=\tfrac12\big(M_{q_2}d(q_1)+M_{q_1}d(q_2)\big).
$$
Writing $\sigma_{P,F}(\omega)$ for the continuum spectral density of a localized vector $F$ in $H(P)$, extended by zero outside, we have
$$
 G_4^{\rm direct}=2!\int 2\pi\,\sigma_{P_2,f(q_1,q_2)}(E)
                   \,d\mu(q_1)d\mu(q_2). \tag{3}
$$
The second term is
$$
 G_4^{\rm start}=
 \int \frac{|\langle b_{P_1},M_{q_1}b_K\rangle|^2}
             {(E-E_b(P_1))^2}\,
                   c(P_1)\,d\mu(q_1),                                \tag{4}
$$
where $c(P)$ is the **second-order** coefficient of the base paper for an incoming pair at $P$ in the same spectrum:
$$
 \begin{aligned}
 c(P)&=\int {\cal K}(P,q)\,d\mu(q),\\
 {\cal K}(P,q)&=\frac{8(U/E_b(P))^3 d_*}
 {(d_*^2+U^2)\left(1-4\cos^2(P/2)t(P+q)^2/E_b(P)^2\right)^2},\\
 d_*&=\sqrt{[4t(P+q)^2-E_b(P)^2]_+}.
 \end{aligned}
$$
Set the kernel to zero at closed outputs. The overlap in (4) is strictly positive:
$$
 \langle b_{P_1},M_{q_1}b_K\rangle
 =\frac{2U}{\sqrt{E E_b(P_1)}}
       \frac{1-z^2}{1-2z\cos(q_1/2)+z^2},
 \qquad z=\frac{-2t(K)}{E+U}\frac{-2t(P_1)}{E_b(P_1)+U}.
$$
All formulas use consistent signed representatives; $2\pi$ changes carry the relative gauge. Thus (4) is positive precisely when the second transfer can reach a continuum open at **the energy after the first transfer**, on positive product measure. It has no additional factorial. It is not evaluated at the original energy and is absent in the smooth-switch result. A fourth-order **coefficient** need not be nonnegative at arbitrary finite time.

## 2. Setup and three estimates

Use the normalized Gaussian chaos representation in [the pulse note, §2](../pulse/THEOREM.md), with total momentum $K+\sum q_j$ on level $l$ and symmetric creation and annihilation $V=V^++V^-$. Put $\mathcal L=H(P)-E$, $\mathcal U_W(t)=e^{-it(\mathcal L+WV)}$, $U_j(t)=[W^j]\mathcal U_W(t)$. We only need matrix elements on finitely many levels, where each fixed-degree expansion and its norm identities follow by Duhamel expansion; the pulse note justifies the ring limit and convergence. Let $\Pi_b,\Pi_c$ project onto the clean bound band and its complement, with a level subscript when necessary. In the formulas below $V$ between fixed neighboring levels is bounded.

**(i) Local continuum decay.** On a compact family $|t(P)|\ge c>0$, two uniformly exponentially localized vectors $F,G$ obey
$$
 |\langle F,e^{-itH(P)}\Pi_c G\rangle|\le C(1+t)^{-3/2}.       \tag{5}
$$
Indeed the even waves in [the pulse note, §3](../pulse/THEOREM.md) give a smooth amplitude in $p$ vanishing quadratically at $0,\pi$, with uniform derivative bounds. The complement of two edge neighborhoods admits arbitrary integrations by parts. At an edge one may use a smooth coordinate proportional to $\sin(p/2)$ or $\cos(p/2)$ to obtain a quadratic phase and a smooth even amplitude vanishing to order two; the bound follows by stationary phase, or by splitting at $t^{-1/2}$ and integrating twice by parts outside that scale. The continuum density is consequently bounded and continuous, also seen directly by dividing the squared scattering transform by $2|t(P)|\sin p$. The vector $d(q)$ above is uniformly exponentially localized by (1), using weighted resolvents as in the vertex note. The same holds for its two spectral components.

**(ii) One insertion is sublinear in the strong sense.** On the level transitions $0\leftrightarrow1$ and $1\leftrightarrow2$,
$$
                       U_1(t)/t\longrightarrow0\quad\text{strongly}. \tag{6}
$$
For fixed adjacent momenta $P,P'=P+q$, it suffices to consider
$t^{-1}\int_0^t e^{iH(P')s}M_q e^{-iH(P)s}\,ds$.
The bound-line input gives zero in the limit by the spectral theorem except for $E_b(P)=E_b(P')$, a null set in the relevant integrations: $q=0$ or $q=-2P$ modulo $2\pi$. The assignments with a removed label satisfy the same exclusions, taking the other labels fixed.

For a continuum input, first use the free operators $H^0$ without the contact term. Each of the two Fourier shifts in $M_q$ has energy difference
$$
 e(P+q,p\pm q/2)-e(P,p)
        =4J\sin(q/2)\sin(P/2\pm p+q/2).                         \tag{7}
$$
Cut out small symmetric neighborhoods of the finitely many zeros, with an even smooth retained cutoff $Z(p)$. Dividing the retained shifts by their energy differences gives a bounded operator $X$ on the full relative line, with $H^0(P')X-XH^0(P)=M_q Z$. Restoring the contact terms adds only finite-rank errors. In the time average a commutator of this form costs $O(1/t)$ and a compact error on the propagated continuum input gives $o(1)$ by weak decay. For the omitted part, $Z$ is a continuous function of $H^0(P)$ because $t(P)\ne0$ and it is even. Replacing it by the same function of $H(P)$ changes it by a compact operator, by polynomial approximation. The remaining omitted norm can be made arbitrarily small since the continuum input has an absolutely continuous spectral measure. This proves the claim for almost all fixed labels. Use the uniform bound on the average, dominated convergence, symmetrization, and Cauchy–Schwarz for label integration in the annihilation map to get (6).

**(iii) Separated blocks.** Commuting the full evolution with its generator yields
$$
 [\mathcal L,U_j]=U_{j-1}V-VU_{j-1}.
$$
Between two ordered spectral sets separated by a fixed gap one can invert this commutator: if the left restriction $A_1$ lies above the right $A_2$ and $A_1 X-X A_2=Y$, then $X=\int_0^\infty e^{-s A_1}Y e^{s A_2}ds$. Interchange signs for reversed order. It follows that the corresponding block of $U_1$ is uniformly bounded. Between $\Pi_{b,1}$ and $\Pi_{c,1}$ in either direction, $U_2(t)/t\to0$ strongly by (1), (6) and dominated convergence in this integral. The two-step paths between level-one endpoints use only levels $0,1,2$.

## 3. The startup identity and all fourth-order terms

Let $b=b_K$ on level zero, $d=-\mathcal L_1^{-1} V b=m+s$ on level one, $m=\Pi_b d$, $s=\Pi_c d$, and $D=Vd$ on levels zero and two. These definitions agree with $d(q)$ in §1. Since $(\mathcal L+WV)(b+Wd)=W^2D$, the exact identity is
$$
 \mathcal U_W(t)b=b+Wd-W\mathcal U_W(t)d
                    -iW^2\int_0^t \mathcal U_W(r)D\,dr .            \tag{8}
$$
Define $f_j=U_j(t)d$, $f_{jc}=\Pi_c f_j$, and $u_j=\Pi_c(-i\int_0^t U_j(r)D\,dr)$. The first three projected amplitudes are
$s-f_{0c},\ u_0-f_{1c},\ u_1-f_{2c}$. Thus
$$
 \begin{aligned}
 [W^4] L={}&\|u_0\|^2+
       \big(\|f_{1c}\|^2+2\Re\langle f_{0c},f_{2c}\rangle\big)\\
 &-2\Re\langle u_0,f_{1c}\rangle
   +2\Re\langle s-f_{0c},u_1\rangle
   -2\Re\langle s,f_{2c}\rangle.                                    \tag{9}
 \end{aligned}
$$
We evaluate these groups separately; simply squaring the two-insertion amplitude would not be justified.

**Direct term.** The zero-level part of $u_0$ is bounded since $2|t(K)|<E$. On level two the source is $\sqrt2\,f(q_1,q_2)$ with $f$ as in (3). The approximate identity
$$
 \frac1t\left|\int_0^t e^{i\omega r}dr\right|^2
          \ \longrightarrow\ 2\pi\delta_0(\omega)
$$
on continuous bounded spectral densities and (5) give $\|u_0\|^2/t\to G_4^{\rm direct}$. In particular $\|u_0\|=O(\sqrt t)$. Take a small energy window about zero for $\mathcal L$, separated from the level-one spectrum by (1). In that window $f_1$ is uniformly bounded by §2(iii). Outside, $u_0$ is bounded by the spectral gap from zero and $f_1=o(t)$ by (6). Hence $\langle u_0,f_{1c}\rangle=o(t)$.

**Integrated three-insertion part.** Only level one of $u_1$ contributes to its pairing with $s-f_{0c}$. Put $X_0(t)=-i\int_0^t U_0(r)D\,dr$. Coefficient comparison in $(\mathcal L+WV)(-i\int_0^t \mathcal U_W(r)D\,dr)=(\mathcal U_W(t)-1)D$ gives
$$
 \Pi_{c,1}u_1=(-\mathcal L_1)^{-1}\Pi_{c,1}
                       (V X_0(t)- U_1(t)D).
$$
The spectral theorem gives $X_0(t)/t\to-i b\langle b,D\rangle$. Level two cannot supply a zero eigenvector: its momentum has an absolutely continuous distribution, the bound energy equals $E$ on a null set and the complement here has no atoms. Thus by (6)
$$
                   \Pi_{c,1}u_1/t\to -i\langle b,D\rangle s .
$$
The scalar $\langle b,D\rangle$ is real. Also $f_{0c}=U_0(t)s$ tends weakly to zero by absolute continuity. These facts make the middle pairing on the second line of (9) $o(t)$.

**Remaining endpoint pairing.** In $\langle s,f_{2c}\rangle$, the part with initial $m$ is $o(t)$ by §2(iii). The continuum-to-continuum part satisfies
$$
                         \langle s,U_2(t)s\rangle=o(t).                \tag{10}
$$
A proof of this pointwise, not just time-averaged, estimate is given in §5. If only the averaged slope $2T^{-2}\int_0^T [W^4]L(t,W)\,dt$ is desired, (10) can be replaced by a short argument: $U_1(t)s=o(t)$ by (6), hence $U_2(t)s=o(t^2)$ by Duhamel. Integrate $i\partial_t U_2=\mathcal L U_2+VU_1$ against $\mathcal L_1^{-1}s$ over $[0,T]$. The resulting integrated pairing is $o(T^2)$.

## 4. Evaluating the parenthesized group in (9)

Consider evolution from the vector $d=m+s$ rather than $b$. For the initial bound part $m$ alone, the group is just $\|\Pi_c U_1(t)m\|^2$. For the continuum part $s$ alone it is $-\|\Pi_b U_1(t)s\|^2$ by unitarity. This is bounded: a final bound vector paired through $M_q$ with the propagated $s$ gives the integrable local kernel (5) uniformly in the momenta, and the finite label measure allows symmetrization and integration. In particular no bound on continuum-to-continuum **transition probability** at this order is being assumed.

For the mixed group use the negative of the corresponding bound-band expression by unitarity. It consists of
$$
 -2\Re\langle\Pi_b U_1(t)m,\Pi_b U_1(t)s\rangle
 -2\Re\langle U_0(t)m,\Pi_b U_2(t)s\rangle .
$$
The first term is $o(t)$ by (6) and the uniform bound just proved, the second by §2(iii). This leaves only the initial bound part.

Write $E_i=E_b(K+q_i)$ and
$$
 m(q_i)=m_i b_{K+q_i},\qquad
 m_i=\langle b_{K+q_i},M_{q_i}b_K\rangle/(E-E_i).
$$
On level zero the time-dependent forcing before propagation is, up to a constant phase convention,
$\int M_q m(q)e^{-i(E_b(K+q)-E)r}\,d\mu(q)$.
It is square integrable in $r$ with values in the relative Hilbert space: the energy derivative is bounded away from zero on $I_1$ by (1) (neither 0 nor $\pi$ can occur), and the pushforward has bounded density on finitely many monotone branches. Apply vector-valued Plancherel. The integral of its norm up to $t$ is $o(\sqrt t)$ by separating off a fixed initial segment and applying Cauchy–Schwarz to the tail. This disposes of the contraction into level zero.

In the level-two continuum spectral representation the amplitude, up to a common unit phase and constant of modulus one, is
$$
 \frac1{\sqrt2}
 \sum_{(i,j)=(1,2),(2,1)}
 m_i\langle \phi_{P_2,p},M_{q_j} b_{K+q_i}\rangle
                 \int_0^t e^{i(e(P_2,p)-E_i)r}\,dr .
$$
The two diagonal squares divided by $t$ give exactly (4), by the same approximate identity as before and the base-paper kernel. The cross term tends to zero after division by $t$: the two incoming energies are different for almost all pairs, and the two approximate identities then concentrate on disjoint energy neighborhoods. Use Cauchy–Schwarz on each neighborhood and its complement, followed by bounded convergence from the uniform local spectral density bound. This is why the startup term does **not** get the extra $2!$ of (3). Subject to (10), this proves (2).

## 5. Dephasing of the two-insertion endpoint matrix element

We prove (10). Time variables in this section are nonnegative. Temporarily remove the global energy shift $E$; it only adds a common scalar phase. Constants are uniform on the compact momentum sets in (1).

### 5.1 A free switching integral

Write $\mathbf e(p)=(\cos p,\sin p)$. For two nonidentical free energies $v\cdot\mathbf e(p)$ and $w\cdot\mathbf e(p)$ arising from adjacent momenta and a shift in (7), one has $|v-w|=4J|\sin(q/2)|$ bounded below. The two angles $p_*$ at which the energies agree are opposite. The common energies are
$$
             \omega_*=\pm4J\cos(P/2)\cos((P+q)/2).                  \tag{11}
$$
Extra common shifts of the $p$ coordinate do not change these values.

The following principal value observation will also apply to an extra free propagation. For smooth periodic $a(p)$,
$$
 {\rm pv}\int \frac{a(p)e^{-it\,u\cdot\mathbf e(p)}}
                         {(v-w)\cdot\mathbf e(p)}\,dp                \tag{12}
$$
is bounded independently of $t\ge0$ and the real vector $u$, with constants controlled by a fixed smooth norm of $a$ and the lower bound on $|v-w|$. For fixed $u\ne0$ it is a sum of bounded constant multiples of $e^{-it\,u\cdot\mathbf e(p_*)}$ plus $o(1)$ as $t\to\infty$.

Here the integral is over a period, with symmetric principal values at both zeros. Away from the zeros the assertion follows by the change of variable to the phase on its monotone intervals. Near a zero use the coordinate $x=\sin(p-p_*)$ and a symmetric small interval $|x|\le c<1$. After subtracting the value at zero of the smooth numerator amplitude, the remaining ordinary integral is bounded and tends to zero for $u\ne0$. The singular part is a constant multiple of
$$
 {\rm pv}\int_{-c}^c e^{i(Ax+B\sqrt{1-x^2})}\,\frac{dx}{x}.
$$
For $|x|\le\min(c,|B|^{-1/2})$ replace the even exponential by $e^{iB}$ with integrated error $O(1)$, using $|B|x^2$; the sine integral is uniformly bounded. On larger dyadic intervals of size $h$ the second derivative test gives $O(1/(h\sqrt{|B|}))$ using the weight $1/x$, summable. For the asserted asymptotic at fixed vector $u$, if the phase derivative at zero is nonzero use the phase difference as local coordinate. The principal part is the usual bounded multiple of the phase at zero by $\int_0^\infty\sin z\,dz/z=\pi/2$; the integrable remainder tends to zero. If the derivative is zero the singular part cancels by oddness. The multipliers are bounded and measurable in all parameters. This proves (12).

Denote free propagators by $F_P(t)=e^{-itH^0(P)}$. A scalar convolution of **two** adjacent free propagators with one $M_q$ between localized endpoints is uniformly bounded. Indeed expand $M_q$ into its two Fourier shifts. Integrating over the division of the time between the two propagators gives a difference of two exponentials divided by $i$ times the energy difference. Its integral is the corresponding difference of (12); it has asymptotic terms only at the frequencies (11), plus $o(1)$, since the two energy vectors are nonzero. The Fourier amplitudes are uniformly smooth by localization.

For a scalar time convolution of **three** free propagators with two transfers, the corresponding bound is $O(t)$, and we describe the leading phases after division by $t$. Expand both shifts and fix the fraction $\tau$ of time spent in the third propagator. In a common momentum coordinate let the energy vectors be $v,w,v_3$, taking $v,w$ to be the first adjacent pair. Integration of the split of the remaining time gives (12) with vectors
$$
                 (1-\tau)v+\tau v_3,\qquad (1-\tau)w+\tau v_3 .
$$
The integration over $\tau\in[0,1]$ accounts for the factor $t$. The displayed vectors are nonzero for almost every $\tau$ at each fixed choice of momenta. Thus the normalized leading phases are
$$
                  (1-\tau)\omega_*+\tau v_3\cdot\mathbf e(p_*).       \tag{13}
$$
The uniform bound in (12) permits dominated convergence for the remainders. All these statements allow different localized test vectors at the two ends.

### 5.2 Which momenta are averaged

A matrix element from chaos level one back to level one with two insertions is a finite sum over three assignments of the left, middle and right momenta, integrated against $d\mu(q)d\mu(q')$. In chronological order these are
$$
 \begin{array}{lll}
 K+q,& K+q+q',&K+q,\\
 K+q,& K+q+q',&K+q',\\
 K+q,& K,&K+q'.
 \end{array}                                                       \tag{14}
$$
The shifts between adjacent fibers are their differences; a removed label uses the negative transfer. Formula (14) follows by expanding (3) of the pulse note once up and once down, or once down and once up. In every assignment each adjacent-pair frequency (11) is a nonconstant real analytic function of $(q,q')$. For example for the last assignment it is a nonzero constant times $\cos((K+q)/2)$ or $\cos((K+q')/2)$. In the other two assignments the middle factor depends on both labels. Formula (13) is analytic in the labels as well: by (7) the two roots can be taken as signed affine angles, including any common shift. For all but at most one $\tau$ per branch, (13) is nonconstant as a function of the labels, since it is affine in $\tau$ and nonconstant at $\tau=0$.

A bounded measurable amplitude times any of these nonconstant analytic phases in the exponential averages to zero as $t\to\infty$ under $d\mu(q)d\mu(q')$. Indeed the pushforward of an integrable density by a nonconstant analytic function is absolutely continuous here: off its null critical set use a nonzero partial derivative as a local coordinate and a countable cover. Alternatively, for these trigonometric expressions the critical-set assertion follows by one-variable uniqueness and Fubini. Apply the Riemann–Lebesgue lemma. Thus the three-free-propagator term is $o(t)$ after averaging. The same is true for the time convolution of two scalar two-propagator terms: divide by $t$ and integrate over a fraction $\tau$. The resulting leading frequencies are affine combinations of the two frequencies (11), nonconstant for almost all $\tau$. Boundedness and the asymptotic description in §5.1 justify ignoring the remainders, also at the integration endpoints by dominated convergence.

### 5.3 Restoring the interactions

It remains to justify using the free estimates when none of the three fibers is actually free. Write $P_0=|0\rangle\langle0|$ here for the contact projector. Stars in this subsection denote time convolutions, with constant operators between the indicated factors. An outer propagation acting on a localized continuum vector $s_q$ equals the free propagation on that vector plus a convolution of the free propagation on $|0\rangle$ with
$-iU\langle0,e^{-itH(P)}s_q\rangle$. This scalar kernel is uniformly $O((1+t)^{-3/2})$ by (5). Use the analogous row identity at the other end. It is important that **both** original endpoint vectors for (10) are continuum vectors.

In the middle fiber abbreviate $F=F_P$, $B=E_b(P)$ and $R=(B-H^0(P))^{-1}$. Duhamel expansion once at each end is the exact identity
$$
 e^{-itH(P)}
 =F-iU F*P_0 F
       +(-iU)^2 F*\big[P_0 k\big]*F,\qquad
 k(t)=\langle0,e^{-itH(P)}0\rangle .
$$
The continuum part of $k$ is integrable by (5), leaving a bound part $|b_P(0)|^2 e^{-iBt}$. With $e_B(t)=e^{-iBt}$,
$$
 (F*[P_0 e_B]*F)(t)
    =-i\big[(F R)*P_0 F\big](t)
      +R P_0 F(t) R-e_B(t) R P_0 R .                                \tag{15}
$$
This follows twice from $F*e_B=-i(F-e_B)R$, with $e_B$ interpreted as a scalar times the identity where appropriate. The vector $R|0\rangle$ is uniformly exponentially localized, because the gap between the bound and free energies is uniform for fixed $U>0$.

The final term of (15) is a bound propagation between localized vectors. With the original outer propagators it contributes $O(1)$ by (5) at both ends. For $R P_0 F(t)R$, one outer leg retains a localized overlap bounded by (5); the other leg and the middle free propagation form a bounded two-propagator convolution, including its integrable outer correction. So this term is also $O(1)$. All remaining terms reduce to the three-free-propagator integral or to two scalar two-propagator convolutions from §5.2, possibly convolved with one or more integrable kernels, with uniformly localized endpoint vectors. To see that averaging still works, fix all additional delay variables first: replace time by $t$ minus their sum and absorb the delay factors into the bounded label amplitude. After division by $t$ the terms are dominated by a constant times the product of the integrable delay bounds. Fubini and dominated convergence apply. This proves (10), hence the ordinary limit (2), without invoking random-phase decorrelation.

## 6. A narrow-band classification and a counterexample to naive order transfer

Take a high-pass arc $q=\pi+x$ with $-\delta<x<\delta$ and normalized height $S_V=\pi/\delta$. Let $K=k$ by symmetry, and assume $k+Q<\pi$ and $k\ne\pi/2$, $Q=2\arccos(E/(4J))$. At every sufficiently small **positive** $\delta$, (1) holds: $I_1$ shrinks to $k+\pi$, its bound energy differs from $E$, and $I_2$ shrinks to $k$. The direct term is zero for small $\delta$, and the clean-shell first allowed number of transfers tends to infinity by the arc criterion of [the vertex note](../on-shell/THEOREM.md).

Put $P_*=k+\pi$, $E_*=E_b(P_*)$ and $m_*=\langle b_{P_*},M_\pi b_K\rangle/(E-E_*)$. The second transfer from that other bound pair tests
$$
          4t(k)^2-E_*^2=16J^2\cos k-U^2.
$$
This gives three possibilities for the coefficient in (2), taking $\delta\downarrow0$ **after** the time limit:

1. If $16J^2\cos k>U^2$, it tends to $|m_*|^2{\cal K}(P_*,\pi)>0$, by continuity.
2. If $16J^2\cos k<U^2$, it is identically zero for sufficiently small $\delta$, by the strict reversed inequality.
3. In the equality case it is asymptotic to
$$
 |m_*|^2\frac{8(U/E_*)^3}{U^2\cos^4(k/2)}
       \sqrt{8J^2\sin k}\ \frac{9\sqrt3-1}{30}\,\sqrt\delta .
$$
Indeed for $q_1=\pi+\delta u,\ q_2=\pi+\delta v$ the argument of the positive part in $d_*^2$ is
$$
 8J^2[\cos(k+\delta u+\delta v)+\cos(k+\delta u)]-U^2
        =-8J^2\sin k\,\delta(2u+v)+O(\delta^2)
$$
uniformly on the unit square $-1\le u,v\le1$. The average of $\sqrt{[-(2u+v)]_+}$ there is $(9\sqrt3-1)/30$, by two elementary integrations. The denominator factor in the base kernel tends to $\cos^4(k/2)$ after squaring. Use dominated convergence after division by $\sqrt\delta$.

For the fixed-height family $S_H=1$ on the arc, multiply every result in this section by $(\delta/\pi)^2$ since (2) is quadratic in the spectral density. No assertion is made for a point mass at $\pi$; in particular one may not exchange the singular bandwidth limit with the time limit or delete the dephasing argument at positive bandwidth.

**Examples.** The original three settings $J=1,\ U=7/2,\ K=3\pi/4,\ q_0/\pi=0.95,0.97,0.99$ satisfy (1) and have both terms in (2) equal to zero. This establishes a vanishing fourth-order secular coefficient in the **sudden** protocol, not just the absence of its two-transfer on-shell vertex. It does not give the first nonzero sudden coefficient in those three settings.

Conversely for $J=1,\ U=3/2,\ K=\pi/4,\ \delta=\pi/32$ the first clean-energy opening takes **eight** transfers. Nevertheless (4) alone gives the positive fourth-order slope of approximately $0.513789021011295$ for $S_V$ (see [certificate](CERTIFICATE.md) for bounds rather than rounded display). This is not a contradiction: (3) vanishes, while (4) concerns other incoming energies. The first case above shows that the discrepancy can persist even for arbitrarily large clean opening orders.

The two terms can also coexist. For $J=1,\ U=2,\ K=15\pi/16$, take positive constant density on two arcs of radius $\pi/128$ centered at $\pm\pi/4$ and zero elsewhere. Throughout either same-sign pair of arcs,
$2|t(P_1)|<E<E_b(P_1)<2|t(P_2)|$.
Mixed pairs end outside the open continuum at $E$. The full hypotheses (1) hold, and (3) is positive by the [symmetrized-vertex theorem](../on-shell/THEOREM.md) while (4) is positive directly. These inequalities are included in the certificate.

## Scope

The calculation uses the original Gaussian covariance, the full clean complementary band, the one-dimensional contact model, the large-ring limit before time, and the hypotheses (1). The direct and startup effects add for this fourth-order coefficient. This need not be an additive prescription at higher orders or in the presence of one-transfer elastic resonances. A positive secular term does not mean that the measured loss at a particular small $W$ and finite time is dominated by it: the abrupt protocol already has the nonzero bounded second-order transient in [the pulse note, §8](../pulse/THEOREM.md). No resummation, kinetic limit or finite-disorder lifetime is asserted.
