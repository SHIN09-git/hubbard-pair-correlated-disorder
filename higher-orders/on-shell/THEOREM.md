# The first allowed dissociation vertex does not cancel

Research continuation of JIN HANZHE, [*Second-order dissociation of a Hubbard bound pair in a common spatially correlated lattice potential*](https://doi.org/10.5281/zenodo.23552352), especially its [higher-order appendix](https://github.com/SHIN09-git/hubbard-pair-correlated-disorder/blob/459c3e739e9ba34d71d685210aba5997e10beb29/paper/source/main.tex#L478). This note treats **clean on-shell Born vertices**, not a theorem about the lifetime of a state of the disordered Hamiltonian. It uses the same even-channel normalization.

## 1. Statement

Take hopping $J>0$, repulsion $U>0$, $0<|K|=k<\pi$, and
$$
 t(P)=2J\cos(P/2),\quad
 E=\sqrt{U^2+4t(K)^2}<4J,\quad
 Q=2\arccos(E/(4J)),\qquad 0<Q<k .
$$
A total momentum $P$ is **open** when $|\operatorname{wrap}P|<Q$, equivalently $4t(P)^2>E^2$. When $E\ge4J$ there is no open continuum at the clean energy, irrespective of order. For a symmetric transfer support $A$ on the circle let $n$ be the least positive number of transfers reaching the open sector from $K$. For definiteness $A$ is the **closed essential support** of a nonzero, nonnegative, even, integrable spectral density $S$. Use no atoms. Reaching the open sector is equivalent to positive product measure under $\prod_j S(q_j)dq_j$. Indeed any open neighborhood of a support point has positive mass. The number $n$ is finite: the difference set of a positive-measure symmetric support contains a neighborhood of zero (continuity of translation in $L^1$ applied to its indicator), so finitely many two-step sums cover the circle.

**Theorem.**

1. Whenever the final sector is open at this first allowed order, almost every such tuple of transfers is a regular point of every ordered intermediate resolvent. The zero-imaginary-part limit of the symmetrized $n$-insertion clean on-shell vertex exists there and is **nonzero almost everywhere**. The statement is about the amplitude **after** summing orderings. It is not a claim that every isolated tuple works.
2. The nonnegative on-shell Born weight defined in §5 is strictly positive as an extended integral. It is finite, and equals the limit obtained by removing the positive imaginary regulator from the intermediate resolvents, if no lower-order transfer sum reaches even the **closed** continuum at the clean energy:
$$
    (K+mA)\cap[-Q,Q]=\varnothing \pmod{2\pi},\qquad 1\le m<n. \tag{1}
$$
No exclusion of elastic scattering elsewhere is required. The statement of finiteness here does not cover closures touching a lower-order continuum edge.
3. In particular for the two flat high-pass spectra of the paper let $\delta=\pi-q_0>0$, and suppose $k+Q<\pi$. The first allowed amplitude order is exactly
$$
 n=\min\{m\ge1:\ m\delta>d_m\},
 \qquad d_m=
 \begin{cases}\pi-k-Q,&m\ {\rm odd},\\ k-Q,&m\ {\rm even}.\end{cases} \tag{2}
$$
If $m\delta<d_m$ for each $m<n$, the first nonzero clean on-shell **squared** Born weight is at order $W^{2n}$ and has a finite positive coefficient. In (2) equality by itself is not opening. This is a sum-of-arcs test, since $A$ is the arc of radius $\delta$ about $\pi$; it is the kinematic test of the original paper with noncancellation now established. For $k+Q\ge\pi$, a nonempty flat high-pass band already opens at $n=1$. The excluded $|K|=\pi$ case with $E<4J$ likewise opens at $n=1$ for these flat spectra.

The proof combines a regularity observation at minimal order with a residue at the **elastic backscattering** pole. The residue is evaluated on an auxiliary analytic continuation, generally outside the experimental pass band. A single nonzero value somewhere in a different real component would not suffice without the branch argument in §4.

## 2. Definitions and productive tuples

Use the even relative-coordinate subspace on $\mathbb Z$. With $T$ the shift and $\delta_0$ the unit vector at the origin, put
$$
 h(t)=-t(T+T^*)+U|\delta_0\rangle\langle\delta_0|,\qquad
 R_t=(E-h(t))^{-1},\qquad
 (M_q f)(r)=2\cos(qr/2) f(r).
$$
Set $\chi_z(r)=z^{|r|}$, $a=-2t(K)/(E+U)$, and $C=\sqrt{U/E}$; the unit incoming bound vector is $C\chi_a$. At an open output let $p\in(0,\pi)$ solve $-2t\cos p=E$, $D=2|t|\sin p$. The real even scattering wave, divided by its value at zero, acts on localized vectors by
$$
 \ell_t(f)= f(0)+2\sum_{r\ge1} f(r)
  \left(\cos(pr)+\frac{U}{2t\sin p}\sin(pr)\right).
$$
The physical $\delta(p-p')$-normalized wave has the additional factor $D/\sqrt{\pi(D^2+U^2)}$; see [the base model](https://doi.org/10.5281/zenodo.23552352) and the two-particle solution of [Valiente and Petrosyan](https://doi.org/10.1088/0953-4075/41/16/161002). With the given order $q_1,\ldots,q_n$, let $P_j=K+\sum_{i\le j}q_i$, $t_j=t(P_j)$. Define the reduced ordered vertex and its arithmetic symmetrization by
$$
 B^{\rm ord}_n
 =\ell_{t_n} M_{q_n} R_{t_{n-1}} M_{q_{n-1}}\cdots R_{t_1}M_{q_1}\chi_a,
 \qquad B_n=\frac1{n!}\sum_{\sigma\in S_n} B^{\rm ord}_n(q_{\sigma(1)},\ldots,q_{\sigma(n)}).
 \tag{3}
$$
For $n=1$ the first expression means just $\ell_{t_1}M_{q_1}\chi_a$. No wrapping is required in computing $t_j$: a change by $2\pi$ flips the hopping sign and induces the relative-coordinate gauge $(-1)^r$, consistently in all later factors.

Call a tuple in $A^n$ productive if $P_n$ is open. For each nonempty proper subset $I$ let $P_I=K+\sum_{j\in I}q_j$. By minimality, $P_I$ is never open; the boundary $P_I=\pm Q\bmod 2\pi$ has zero product measure. Nor can $P_I$ equal $K$ or $-K$ modulo $2\pi$ at a productive tuple: in the first case the remaining transfers would suffice, and in the second their negatives would suffice since $A=-A$ and the open region is symmetric. The singleton bound eigenvalue in the intermediate fiber is $\sqrt{U^2+4t(P_I)^2}$, so exactly these two possibilities would give a bound pole. This proves regularity almost everywhere.

Under (1), even on the compact set of tuples with final momentum in the **closed** continuum all intermediate spectra have a uniform positive distance from $E$. Indeed the same subset and complement argument works with closed endpoints. Consequently the resolvents with or without a small positive imaginary regulator are uniformly bounded there. They also map exponentially localized inputs to exponentially localized outputs with a common small weight: conjugate by $\exp(\gamma |r|)$, first truncated to a bounded weight. The hopping changes in operator norm by at most $4J(e^\gamma-1)$, which can be made less than half the uniform spectral distance. A Neumann series and then removal of the truncation give the assertion. The multipliers $M_q$ cost at most 2 in this norm. Finally $|\sin(pr)/\sin p|\le r$ and on the final region $|t_n|\ge E/2$. Thus $\ell_{t_n}$ on these outputs remains bounded even on approach to either continuum edge. This proves the uniform domination needed in §5; locally the same argument works at each regular productive tuple without (1).

## 3. Rational vertex calculus

A transfer with $w=e^{iq/2}$ sends $\chi_z$ to $\chi_{zw}+\chi_{z/w}$. Write
$$
 \lambda_t(z)=E+t(z+z^{-1}),\quad c_t(z)=t(z-z^{-1})-U,
 \quad d_t=\sqrt{E^2-4t^2},\quad b_t=-2t/(E+d_t).
$$
In a closed intermediate sector take the positive root. For generic $z,t$,
$$
 (E-h(t))\chi_z=\lambda_t(z)\chi_z+c_t(z)\delta_0,\quad
 \lambda_t(b_t)=0,\quad c_t(b_t)=d_t-U.
$$
Hence the two rules needed are
$$
 R_t\chi_z=\frac{\chi_z}{\lambda_t(z)}
 -\frac{c_t(z)}{\lambda_t(z)(d_t-U)}\,\chi_{b_t},
 \qquad
 \ell_t(\chi_z)=-\frac{c_t(z)}{\lambda_t(z)}. \tag{4}
$$
The first follows by substitution with $|z|,|b_t|<1$. For the second pair with the on-shell solution normalized to one at zero, or sum its geometric series. Use the right-hand side as the algebraic continuation of the final functional when the final sector is closed. The actual physical vertex at regular points is continuous even at removable singularities introduced by this notation. The generic formulas alone suffice for the almost-everywhere claim.

## 4. Noncancellation, including all orders of the transfers

**One algebraic field, all regular real components.** Treat $w_j=e^{iq_j/2}$ as independent Laurent variables. For every nonempty proper subset $I$, the only new radical needed in (4) is $d_I=\sqrt{E^2-4t(P_I)^2}$, where
$$
 t(P_I)=J\left(e^{iK/2}\prod_{j\in I}w_j+
              e^{-iK/2}\prod_{j\in I}w_j^{-1}\right).
$$
Over $F=\mathbb C(w_1,\ldots,w_n)$ these radicands have independent square classes. Indeed in the Laurent polynomial ring each has four distinct simple zeros as a function of the single monomial $\prod_{j\in I} w_j$ ($0<E<4J$). Each corresponding binomial $\prod_{j\in I} w_j-c$ is prime, by solving for one variable; none is shared by distinct subsets. Valuations at these primes rule out a square product of a nonempty collection of radicands.

For clarity, adjoining all the roots therefore gives a field with independent sign flips. Inductively, if the next radicand were a square in the preceding field, its square root would be an eigenvector of every earlier sign flip, each with sign $\pm1$. In the basis of square-free products of the previous roots the simultaneous eigenspaces are one-dimensional over $F$. Squaring would contradict the square-class independence. This also proves the claimed basis by induction. Any consistent choice of the local square roots away from their zeros realizes this field injectively in meromorphic germs. In particular a nonzero algebraic vertex cannot vanish identically on a different real patch of regular physical signs. More explicitly, take its field norm to $F$: this is a nonzero rational function. Its zeros, its poles, and poles of the finitely many conjugate expressions are confined to proper algebraic sets, negligible on the real torus (a nonzero Laurent polynomial cannot vanish on a positive-measure subset there, by one-variable uniqueness and Fubini). It remains to prove that the element given by the **symmetrized** expression is not zero.

**Backscattering residue.** For either sign of $K$, continue to the real configuration
$$
 q_1=-2K,\qquad q_2,\ldots,q_n \text{ sufficiently small and generic},
 \tag{5}
$$
using positive $d_I$. For the other transfers small, all fiber momenta are near $\pm K$, strictly above their own free band in energy, with nonzero hopping. In a sufficiently small neighborhood the free roots therefore stay real, nonzero and distinct. The only vanishing $d_I-U$ at (5) is for the singleton $I=\{1\}$: choose the other variables off the finite union of additional exact-resonance planes.

There are no hidden poles from $\lambda$ at a generic point of (5). Just after any multiplication by $M_q$, every exponent in (4) is a nonzero real root ($a$ or a previous $b_t$) multiplied by $\exp(i\sum_{j\in H}\pm q_j/2)$ from a **nonempty** suffix $H$ of transfers since that root was created. For generic small transfers this multiplier is not real: a suffix containing only $q_1$ gives $\exp(\pm iK)$, also not real. A zero of $\lambda$ would require a real exponent. This argument covers the final functional as well as all intermediate regular divisions, and also verifies that none of the formal denominators is identically zero.

Only terms having $q_1$ **first** can now have a pole. Let
$$
 H(K)=\sum_{r\in\mathbb Z}2 a^{2|r|}\cos(Kr)
      =\frac{2(1-a^4)}{1-2a^2\cos K+a^4}>0,\qquad
 d'(P)=4J^2\sin(P)/d_{t(P)}.
$$
At $P=-K$, $b_{t(-K)}=a$, the even solution normalized to one at zero is $\chi_a$, and $d'(-K)=-4J^2\sin K/U\ne0$. In particular (4) gives $\ell_{t(-K)}(M_{-2K}\chi_a)=H(K)$, since the bound-state pairing itself satisfies that algebraic rule. This first establishes $B_1\not\equiv0$. For $n\ge2$, the pole part of the first Green solve is
$$
 \frac{H(K)\,\chi_a}{(q_1+2K)d'(-K)} .
$$
All subsequent operations are precisely those of the $(n-1)$-transfer problem started at $-K$. The fraction of permutations with $q_1$ first is $1/n$. Consequently
$$
 \operatorname*{Res}_{q_1=-2K} B_n(K;q_1,\ldots,q_n)
 =
 \frac{H(K)}{n d'(-K)}\, B_{n-1}(-K;q_2,\ldots,q_n). \tag{6}
$$
By induction simultaneously for both signs of $K$, the last factor is a nonzero algebraic element. By the field argument it does not vanish identically on the real patch of small transfers in (5). Thus the residue is not identically zero, completing the induction. This is not a use of an on-shell elastic pole *inside* a productive path; §2 proves there is no such pole there. The auxiliary point instead detects a nonzero algebraic function.

## 5. Which weight this proves positive

With $P_n=K+\sum_j q_j$ and $D=\sqrt{4t(P_n)^2-E^2}$ on the productive domain, define the coefficient
$$
 G_{2n}^{\mathrm{os}} =
 2 n!\frac{U}{E}
 \int_{P_n\ {\rm open}}\!
 \frac{D}{D^2+U^2}\, |B_n|^2
 \prod_{j=1}^n S(q_j)\frac{dq_j}{2\pi}.
 \tag{7}
$$
The reduced vertex omits $C$ and the final scattering normalization. Restoring them and applying $2\pi\delta(E-e_p)\,dp$ gives $2(U/E)D/(D^2+U^2)$ since $|de_p/dp|=D$. The $n!$ convention is that of centered Gaussian Fourier modes with covariance as in the base paper, and an **average** in (3). At fixed total momentum the disorder factors commute, so the integral can be symmetrized without changing it. At the first allowed order a contraction within one amplitude would remove a pair of opposite transfers and leave fewer than $n$ transfers to an open output, impossible (zero transfers also cannot do this). Wick pairings with the conjugate amplitude therefore only pair across the two amplitudes, giving $n!$ identical terms after symmetrization. Equivalently, (7) can be taken directly as the weighted squared norm of the clean on-shell kernel, with the Gaussian-chaos normalization. No such prefactor is asserted for non-Gaussian disorder.

The density is nonzero on positive product measure by definition of $n$, and (3) is nonzero almost everywhere there by §4. This proves strict positivity. Under (1), §2 gives uniform domination by a constant times the integrable product of spectral densities and permits removal of a positive imaginary regulator in the intermediate Green functions. For $n=1$ the reduced factor is
$$
 B_1=2(U/E)\Big/\left[1-4\cos^2(K/2)\,t_1^2/E^2\right],
$$
so (7) agrees exactly with the second-order kernel in the original paper. A flat band of height one and its variance-normalized version differ in (7) by the factor $(\pi/\delta)^n$.

At clean on-shell output all amplitudes of lower order are absent by support. No claim is made that (7) equals the long-time coefficient of the finite-time bare-band population loss at order $2n>2$. In that other problem off-shell transients, higher terms interfering with lower ones, and energy shifts require separate control. This result does not prove a kinetic limit, convergence of the Born series, or a finite-disorder lifetime.

## 6. Scope of the continuation

The original support argument and the example parameters are from [the base manuscript](https://doi.org/10.5281/zenodo.23552352), not new here. Multi-transfer order selection also occurs for a different object, one-particle localization under stealthy disorder; see [Vanoni et al.](https://arxiv.org/abs/2509.13502). The point of this note is to rule out an identically vanishing **symmetrized bound-to-even-continuum vertex** in the stated pair model. No general priority or external-validation claim is made.
