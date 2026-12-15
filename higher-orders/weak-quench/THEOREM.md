# Extracting the fourth-order coefficient from full sudden-switch probabilities

This continues [the quench calculation](../quench/THEOREM.md). It addresses a different limit. A coefficient defined by first differentiating in $W$ need not describe exact probabilities when the observation time also grows. We give a uniform remainder for the original abrupt protocol, and a two-strength comparison that cancels the entire second-order transient.

## 1. Result

Use the large-ring limit **first**, at each $T,W$, and the same real stationary common Gaussian potential of bounded even spectral density $S$ as in the [pulse](../pulse/THEOREM.md) and [quench](../quench/THEOREM.md) notes. Time and energy are dimensionless with hopping unit fixed. Take $J,U>0$, $0<|K|<\pi$, $E=E_b(K)<4J$. Let $A$ be the closed essential transfer support. Assume
$$
     0\notin A,\qquad E>\max_{q\in A}2|t(K+q)| .                    \tag{1}
$$
Thus single-transfer dissociation is strictly closed and there is a gap in the potential spectrum around zero. For the **remainder estimate** we need not exclude one-transfer elastic backscattering. To identify the particular fourth-order limit below, we additionally impose [the stronger separated conditions (1) of the quench note](../quench/THEOREM.md), which imply (1) here.

Let $L(T,W)$ be the expected loss from the full clean bound band after abruptly switching on the potential of strength $W$ for time $T$. Denote its Taylor coefficients at fixed $T$ by $\ell_j(T)=[W^j]L(T,W)$. For every joint sequence $T\to\infty$ with
$$
                     |W|\sqrt T\log T\longrightarrow0
$$
one has
$$
 L(T,W)=W^2\ell_2(T)+W^4\ell_4(T)+
              O\left(|W|^6 T^2(\log T)^4\right).                    \tag{2}
$$
The constant may depend on the fixed model and spectrum, not on the sequence. The powers of the logarithm are sufficient bounds, not claimed optimal. In particular the bound applies eventually in the indicated limit. No lower bound on $|W|$ is required.

**Consequences with the separated conditions.** Put $G=G_4^{\rm direct}+G_4^{\rm start}$ from [the quench note](../quench/THEOREM.md). For nonzero $W$ with
$$
                     |W|\sqrt T(\log T)^2\longrightarrow0 ,           \tag{3}
$$
and any fixed $\lambda>0$, $\lambda\ne1$,
$$
 \boxed{\displaystyle
 \frac{L(T,\lambda W)-\lambda^2 L(T,W)}
 {\lambda^2(\lambda^2-1) W^4 T}\longrightarrow G .}                 \tag{4}
$$
For example $\lambda=2$ gives $[L(T,2W)-4L(T,W)]/(12W^4 T)$. The same conclusion follows by subtracting the **actual** $W^2\ell_2(T)$ from one loss and dividing by $W^4 T$. These comparisons use expectations; using shared underlying draws can help numerical cancellation but is not required by the identity. It is not a statement about the variance of an estimator.

All powers $T=|W|^{-a}$ with $0<a<2$ satisfy (3). The unadjusted loss on this window is instead led by the bounded transient:
$$
 L(T,W)/W^2\longrightarrow
 C_{\rm end}=2\int\|(E-H(K+q))^{-1}\Pi_c M_q b_K\|^2\,d\mu(q)>0 .
$$
In fact $\ell_2(T)=C_{\rm end}+O(T^{-3/2})$: expand the first amplitude as in [the pulse note, §8](../pulse/THEOREM.md) and use uniform local continuum decay from [the quench note, §2](../quench/THEOREM.md), since $|t(K+q)|$ stays away from zero. Therefore if additionally $W^2 T^{5/2}\to\infty$ (for the power example, $a>4/5$),
$$
               L(T,W)=C_{\rm end} W^2+W^4 T\,(G+o(1)).               \tag{5}
$$
Equation (4) needs no such extra restriction. It cancels all dependence on $\ell_2(T)$ before passing to the limit. Equations (4)–(5) follow from (2), symmetry in $W$, and $\ell_4(T)/T\to G$. The rest of this note proves (2).

## 2. A global all-energy bound

Use the Gaussian Hilbert space of [the pulse note, §2](../pulse/THEOREM.md), $\mathcal L=H(P)-E$, and the normalized creation plus annihilation operator $V$. On each finite set of levels its action into the next enlarged set is bounded. Let
$$
 \eta=1/T,\quad z=x+i\eta,\quad R_z=(z-\mathcal L)^{-1},\qquad
 A_x=(|\mathcal L-x|+\eta)^{-1/2},\quad \Lambda=\sqrt{T\log T}.
$$
We take $T>e$. For $x$ in **any fixed compact interval**, on chaos levels $\le m$,
$$
              \|A_x V A_x\|\le C\sqrt{m+1}\ \Lambda .               \tag{6}
$$
It is essential here to cover energies other than the incoming energy. In particular a bound-band extremum or a nearly flat relative fiber cannot simply be omitted from an inversion contour.

As in [the pulse note, §3](../pulse/THEOREM.md), by symmetrization, adjunction, and the bounded density, it is enough to bound
$\int_A\|A_x(P+q)M_q A_x(P)\psi\|^2dq$
by $C T\log T$ for each unit vector and incoming momentum. Write $w=E+x$. Split both sides of $M_q$ into the bound and complementary sectors.

* **Bound to bound.** If both bound energies are near $w$, then $|E_b'(P+q)|$ is bounded below. Indeed equality of the two energies at a stationary output would force $q=0$ modulo $2\pi$, excluded by compactness and (1). Thus the outgoing squared weight integrates to at most $C\log T$ on this part; the incoming squared weight is at most $T$. If either energy is separated, just use $T$ for the other.
* **Between bound and continuum.** If $w<U/2$ the bound factor is separated. Otherwise for every uniformly localized test vector the continuum weight costs only $C\sqrt{\log T}$ in norm, uniformly in the fiber. To see this, energies close to $w$ require $|t|\ge c>0$ and the even scattering waves give a bounded local density, as in [the pulse note, (6)](../pulse/THEOREM.md). Use that estimate on the localized bound vector after multiplication by $M_q$, or by duality on the incoming continuum, and bound the remaining weight by $\sqrt T$.
* **Continuum to continuum.** Let $f=A_x(P)\Pi_c\psi$ and $f_0=f,\ f_1(r)=\operatorname{sgn}(r)f(r)$ with sign zero at zero. Both have norm at most $\sqrt T$. For the free operator $H^0(P)$ we have
$$
             \|(H^0(P)-w)f_j\|\le C\sqrt{\log T}.                    \tag{7}
$$
Indeed $\|(H(P)-w)f\|\le C$ on the compact energy range. Removing the contact term costs $U|f(0)|$; commuting sign with hopping also costs at most a constant times $|t(P)|$ times the absolute values at $0,\pm1$. These particular localized functionals have bounded continuum spectral densities **even at small hopping**. In the wave formula from the pulse note, the values at 0 and $t(P)$ times the values at $\pm1$ are all bounded by $C D_p$, $D_p=2|t(P)|\sin p$, on the entire band. Dividing their squares by $D_p$ gives a uniform bound. At exactly zero hopping the complementary vector vanishes at zero and the commutator vanishes identically. This proves (7).

For the last case use the Fourier shift reduction [in the pulse note, (7)](../pulse/THEOREM.md). With $\epsilon(a)=-2J\cos a$, $(a,b')=(P/2\pm\xi,P/2\mp\xi)$ and $d=\epsilon(a)+\epsilon(b')-w$, one must integrate $|\widehat f_j(\xi)|^2$ times
$$
          \int_A\frac{dq}{|\epsilon(a)+\epsilon(b'+q)-w|+\eta}.
$$
When $|d|$ is small, this integral is at most $C\log T$ by the same gap argument: an outgoing stationary cosine of unchanged value would force $q=0$. This uses equal incoming and outgoing energies, and is uniform also for $w$ near zero. When $|d|$ is bounded below use the crude bound $C T$, but now the mass of $|\widehat f_j|^2$ on that part is only $O(\log T)$ by (7) and Parseval. A flat outgoing fiber is a null set in the creation integral. The four cases prove (6).

## 3. Uniform bounds for the iterates

Set $U_j(t)=[W^j]\exp[-it(\mathcal L+WV)]$ on the initial vector $b=b_K$ of level zero. For $j\ge1$ and $0\le t\le T$,
$$
 U_j(t)b=\frac{i}{2\pi}\int_{\mathbb R}
             e^{-itz} R_z(VR_z)^j b\,dx .                            \tag{8}
$$
This is just Fourier inversion of the damped causal Duhamel coefficient: for a scalar spectral value $\ell$ the transform of $\mathbf1_{t>0} e^{-it\ell}$ at $z$ is $i/(z-\ell)$. Each insertion contributes $-i$ in time. All products use finitely many levels and (8) is absolutely convergent for $j\ge1$. The initial value at zero is continuous for positive degree. Only the clean resolvent is used; we do not expand an infinite-volume resolvent with an unbounded potential in operator norm.

We prove, increasing a fixed constant $C$ as needed,
$$
 \begin{aligned}
 \|U_j(t)b\|&\le (C\sqrt j)^j\,\Lambda^j\log T ,\\
 \|\Pi_c U_j(t)b\|&\le (C\sqrt j)^j\,\Lambda^{j-1}\log T .          \tag{9}
 \end{aligned}
$$
Outside a sufficiently large fixed compact $x$-interval, $\|R_z\|\le 2/|x|$ and $\|V\|\le C\sqrt j$ on the levels reached. The integral there costs only $(C\sqrt j)^j$. Inside that interval $I$, use (6) and
$$
 \|A_x^{-1}R_z A_x^{-1}\|\le\sqrt2,\qquad
 \int_I\|A_x h\|^2 dx\le C\log T\,\|h\|^2
$$
by the spectral theorem. Take the inner product with a fixed unit test vector in the output levels and use Cauchy–Schwarz in $x$ for the two terminal weights. Since $|e^{-itz}|\le e$, this gives the first estimate.

For the projected estimate there is a gain of one factor $\Lambda$. We supply the details for all parts of the contour.

1. **Away from the incoming energy**, $|x|\ge c$ with fixed small $c>0$. Instead of bounding the rightmost insertion by (6), start with $V R_z b=Vb/z$. The $L^2(dx)$ bound for the input $A_x Vb/z$ is now $C\sqrt{\log T}$, and only $j-1$ insertions remain.
2. **Near the incoming energy**, $|x|<c$, partition into $B,C,D$ as in [the pulse note, §4](../pulse/THEOREM.md): $B$ is the bound line for $|E_b(P)-E|\le\kappa$, $C$ the continuum where $2|t(P)|\ge E-\kappa$, $D$ the remainder. Choose $\kappa$ small and $c<\kappa/4$. By (1), reflection and compactness going from $B$ to $C$ takes at least two transfers. For output in $C$, take the first $C$ along the product and the last $B$ before it. The intervening stretch of $l\ge2$ insertions has only $D$ between. As in [estimate (10) of the pulse note](../pulse/THEOREM.md), the product with endpoint weights costs only $(C_1\sqrt j)^l\sqrt{T\log T}$. Explicitly $A_x B$ costs $\sqrt T$ into the exponentially weighted space, all intermediate $R_zD$ are uniformly bounded there, $V$ preserves that space with cost $O(\sqrt j)$, and $C A_x$ costs only $O(\sqrt{\log T})$ back to the ordinary space. Use the usual $L^2(dx)$ bounds for the **outermost** weights on the test and input sides, outside the factored resolvents. Thus one replaces at least two factors $\Lambda$ by one. The at most $3^j$ block choices are harmless.
3. **Separated continuum output** in $D$ on this same near interval. Move the last resolvent and insertion onto the test vector $\varphi$. In place of an output $A_x\varphi$ and a factor from (6), it suffices to bound
$$
       \int_{-c}^c \|A_x V R_z^* D\Pi_c\varphi\|^2dx
                   \le C j\log T\,\|\varphi\|^2 .
$$
One may project onto the levels needed at that insertion; hence the factor $j$. For a proof, expand the separated resolvent as a norm-convergent power series in $x$ at zero, whose coefficient of $x^r$ has norm at most $\kappa^{-1-r}$. Apply the $L^2(dx)$ weight bound termwise to each fixed coefficient after $V$, and sum by the triangle inequality since $c/\kappa<1$. This leaves only $j-1$ ordinary weighted insertions.

These cases give the second estimate in (9). For $j=1$ one also has the stronger $\|\Pi_c U_1(t)b\|\le C$ directly by (1), independently of any elastic channel.

## 4. Remainder in probability

Write $x_0=|W|\Lambda$ and $M=\lfloor\log T\rfloor$. Under the assumption of (2), $x_0\sqrt M\to0$. For each fixed integer $r\ge1$,
$$
 \left\|\Pi_c\left(\mathcal U_W(T)b-
              \sum_{j=0}^{r-1}W^j U_j(T)b\right)\right\|
       \le C_r |W|^r\Lambda^{r-1}\log T                               \tag{10}
$$
eventually. Indeed the projected bounds in (9) form a majorant from $r$ through $M$ with consecutive ratio at most $C\sqrt M\,x_0=o(1)$. The exact remainder after degree $M$ is bounded in full norm by
$$
 C T |W|\sqrt{M+1}\,(C\sqrt M\, x_0)^M\log T
$$
using the integrated equation residual and norm conservation as in [the pulse note, §2](../pulse/THEOREM.md). Divided by the right side of (10) this is bounded by a polynomial in $T,M$ times $(C\sqrt M\, x_0)^{M+1-r}$, which tends to zero for fixed $r$. This also explains why no lower cutoff on $W$ is needed.

Use (10) at $r=5$. The projected amplitudes through degree four have bounds $C$ at degree one and $C_j\Lambda^{j-1}\log T$ above degree one. The initial projected amplitude is zero. In the squared norm the odd total degrees vanish by chaos parity, and the exact degrees two and four are the stated Taylor coefficients. The remaining products through degree eight are bounded by $C|W|^6\Lambda^4(\log T)^2$ because $|W|\Lambda=o(1)$. The higher amplitude tail paired with the low terms or itself satisfies the same bound by (10); for the degree-one pairing use its $O(1)$ coefficient. Since $\Lambda^4=T^2(\log T)^2$, this proves (2). More generally (9) implies $|\ell_{2j}(T)|\le C_j T^{j-1}(\log T)^{j+1}$ at every fixed $j\ge2$.

## What this does not establish

The two-strength estimate removes the leading transient **in expectation**. It does not prove precise error bars for a finite ring, a particular quadrature, a finite number of disorder samples, or subtraction of close floating-point numbers. The window in (3) is smaller than the kinetic scale $T\asymp W^{-2}$. The proof does not identify the first nonzero higher-order slope when $G=0$, nor justify taking bandwidth to zero jointly with $T$ and $W$.
