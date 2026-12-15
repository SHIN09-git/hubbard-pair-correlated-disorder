# Removal of the intermediate regulator: a single exceptional curve

This continues the [noncancellation theorem](../on-shell/THEOREM.md), using its notation, including the normalization of the symmetrized vertex and the Gaussian factor $n!$. Throughout, angles are in radians, $J,U>0$, $0<k=|K|<\pi$, $0<Q=2\arccos(E/(4J))<k$, and the common static disorder has a flat pass band of height $S_0>0$ and half-width $\delta=\pi-q_0>0$ about $\pi$. The cases $S_0=1$ and $S_0=\pi/\delta$ are both covered. Assume the first open order $n$ is at least two, so $k+Q<\pi$. Let $G_{2n}(\eta)$ be (7) there, with **each intermediate** $R_t$ evaluated at $E+i\eta$, but the **final scattering wave and energy shell kept at $E$**. $G_{2n}(0)$ refers to the almost-everywhere pointwise vertex before integration. No broadening of the final delta function is included.

## Result

The first-open-order squared vertex is integrable and
$$
 0<G_{2n}(0)=\lim_{\eta\downarrow0}G_{2n}(\eta)<\infty
$$
**except precisely** on
$$
 n=3,\qquad \pi-k-Q=\delta,\qquad k-Q=2\delta,
 \quad\text{i.e.}\quad
 k=(\pi+\delta)/2,\quad Q=(\pi-3\delta)/2,\quad 0<\delta<\pi/3. \tag{8}
$$
Here $E=4J\cos(Q/2)$ and $U^2=8J^2(\cos Q-\cos k)$. On (8), $G_6(0)=+\infty$. With the stated regulator the divergence is exactly of order $\eta^{-1/2}$; approaching the same curve from the narrower-band side gives another inverse square root, with a **different** constant. The joint scaling function and both constants are in §§4–5.

These statements concern a specified perturbative integral. Its divergence is a failure of that regular expansion, **not an infinite physical dissociation rate**, and does not determine a finite-disorder exponent or a kinetic limit.

## 1. Productive geometry

By reflection take $K=k$. For any ordered path put
$$
 q_i=\pi+(-1)^{n+1}x_i\pmod{2\pi},\quad -\delta\le x_i\le\delta,\qquad
 X_j=\sum_{i=1}^j x_i,\qquad
 d=\begin{cases}k& n\text{ even},\\ \pi-k& n\text{ odd},\end{cases}
 \quad r=d-Q,\qquad s=\pi-d-Q .
$$
The strict first-opening inequalities are
$$
 n\delta>r,\qquad (n-2)\delta\le r,\qquad (n-1)\delta\le s. \tag{9}
$$
Here $r,s>0$. Modulo signs the sector after $j$ transfers is $d-X_j$ for $j$ of the same parity as $n$, and $\pi-d+X_j$ otherwise. The productive domain, up to null boundaries, is exactly
$$
 r<X_n<r+2Q .
$$
Indeed $n\delta\le s+\delta<2\pi-d-Q$, so the other wrap of the final open interval cannot occur. Write $\rho=X_n-r$; the final factor $D/(D^2+U^2)$ is bounded above by $C\sqrt{\rho}$, and
$D\sim\sqrt{8J^2\sin Q}\sqrt{\rho}$ at the lower endpoint.

We classify possible small denominators on the compact closure of the productive domain. Constants denoted $C$ may depend on the fixed model point and $n$, but not on sufficiently small $\eta$.

* **Intermediate continuum edge.** Only the prefix $j=n-2\ge1$ can touch, only when $r=(n-2)\delta$, and only at $X_j=r$. For the opposite parity the sole candidate $j=n-1$ would require $X_j=-s$, whereas $X_j\ge r-\delta>-s$. The other wraps are excluded by (9).
* **Intermediate bound pole.** If a prefix arrives at $\pm K$, the remaining transfers must reach the closed continuum from one of these momenta. By (9) this is possible only for $j=1$ with $s=(n-1)\delta$, or $j=2<n$ with $r=(n-2)\delta$. In the first case $P_1=-K\bmod 2\pi$ requires $x_1=r-s$; returning to $K$ after one step is impossible. In the second case $P_2=K\bmod 2\pi$ requires $X_2=0$; reaching $-K$ would require $X_2=2d\bmod2\pi$, impossible since $d,\pi-d>\delta$ in this case. These are simple poles because $|\partial_P E_b(\pm K)|=v=4J^2\sin k/E>0$ with $E_b(P)=\sqrt{U^2+4t(P)^2}$.
* Define
$$
 \alpha=r-(n-2)\delta,\quad \beta=s-(n-1)\delta,\quad
 Y_i=\delta-x_i,\qquad
 p_1=x_1-(r-s)=\rho+\beta+\sum_{i>1}Y_i,\quad
 p_2=X_2=\rho+\alpha+\sum_{i>2}Y_i. \tag{10}
$$
The two potential divisors, when present, are bounded in inverse magnitude by $C/(p_j+\eta)$. A simultaneous pole requires $\alpha=\beta=0$ and $(x_1,x_2,\ldots,x_n)=(-\delta,\delta,\ldots,\delta)$.

Away from the intermediate continuum edge these are the only singular factors. To see the uniformity also for localized vectors, near a pole split off the rank-one bound projector divided by $E+i\eta-E_b(P)$. The remainder stays bounded between exponentially weighted spaces: the projector has a uniformly exponentially decaying kernel there, and shifting that eigenvalue by a fixed real amount away from $E$ gives a uniformly invertible operator. Conjugation by truncated $e^{\gamma |r|}$ changes the hopping and the projector by $O(\gamma)$ in norm. The same argument without a shift applies off the pole. The last reduced wave is uniformly bounded on exponentially localized inputs as in the [previous proof](../on-shell/THEOREM.md). Consequently the ordered vertex is bounded here by a constant times the product of $1+(p_j+\eta)^{-1}$ over the poles present.

## 2. Why a free band edge does not produce a further exception

The following estimate is needed because bounding the full operator by the inverse spectral distance alone is too crude. Near the only possible intermediate continuum edge put
$$
 h=r-X_{n-2}=\alpha+\sum_{i\le n-2}Y_i,\qquad T=x_{n-1}+x_n,\qquad
 0<h<T,\quad \rho=T-h .
$$
We consider $h$ small and $n\ge3$. The following bounds apply also uniformly when approaching an equality in (9) from the allowed side, locally around a fixed point with $Q>0$. Earlier intermediate solutions are uniformly localized: their continua are separated, and the prefixes before this edge have $x_i$ close to $+\delta$, excluding the possible bound poles in (10). In particular when $\alpha=\beta=0$ the first bound pole requires $x_1=-\delta$, not $+\delta$. No bound pole occurs in the edge solve itself. The **next** solve can encounter a bound pole only when $n=3$, at $p_2=0$.

Use the gauge with $t=2J\cos((Q+h)/2)>0$ at the edge step. Put $Z=E+i\eta$, $D_i=\sqrt{Z^2-4t^2}$ with positive real part and $b=-2t/(Z+D_i)=-e^{-\kappa}$. As $h+\eta\to0$,
$$
 |D_i|\asymp\Re D_i\asymp \sqrt{h+\eta},\quad
 |\kappa|=O(\sqrt{h+\eta}),\quad
 \cosh\kappa=Z/(2t),\quad \sinh\kappa=D_i/(2t).
$$
Here and below distances in angles and energies can be compared up to fixed model-dependent constants. For an even exponentially localized input $f$, the exact Green kernel gives
$$
 (R_t(Z)f)(m)
 =\frac{\sum_l b^{|m-l|}f(l)}{D_i}
 +\frac{U b^{|m|}\sum_l b^{|l|}f(l)}{D_i(D_i-U)}
 =A b^{|m|}+g(m),
$$
where $A$ is bounded and $g$ is uniformly exponentially localized. Indeed for $m\ge0$ the coefficient is
$$
 A=\sum_l\left(\frac{b^{-l}-b^{|l|}}{D_i}
        +\frac{b^{|l|}}{D_i-U}\right)f(l).
$$
The difference quotient is bounded by $C|l|e^{|\kappa|\,|l|}$. The remainder consists of the terms $l>m$ with quotient $(b^{l-m}-b^{m-l})/D_i$, bounded by $C(l-m)e^{|\kappa|(l-m)}$. Reflection gives the negative half-line. The kernel identity follows directly from the free geometric kernel and the rank-one contact correction.

For $g$, the rest of the path thus costs at most $C(1+1/(p_2+\eta))$ if the second pole is possible, and $C$ otherwise. For the long tail, the next multiplication gives exponents $b e^{\pm i q_{n-1}/2}$. The intermediate free band at step $n-1$ has a uniform gap, so the corresponding free denominators in (4) of the previous proof are bounded away from zero even as $|b|\to1$. That Green solve produces bounded multiples of these same exponents plus a uniformly localized term, the latter possibly multiplied by the single bound pole just described. **The pole does not multiply the long tail.**

After the final multiplication, equal choices of the two phase signs give free denominators of the form
$$
 L_\pm= E-4J\cos((Q+h-T)/2)\cosh(\kappa\pm i T/2).
$$
Here both transfers may be written about $\pi$, flipping the final hopping sign relative to the edge step. Opposite signs give a plus instead of a minus and a phase $(x_{n-1}-x_n)/2$ up to sign, hence no zero: $2Q+(2n-3)\delta\le\pi$ and thus $\delta<\pi/3$ in this regime. At $h=\eta=0$ the only possible zeros of $L_\pm$ for $0\le T\le2Q$ are $0$ and $Q$, because the product reduces to a sum of $\cos(Q/2)$ and $\cos(Q/2-T)$. Their derivatives in $T$ are respectively $-2J\sin(Q/2)$ and $2J\sin(Q/2)$.

Near zero, $L_\pm(0)=-i\eta$ and the real derivative stays strictly negative. Near $Q$ the imaginary part of the term involving $\sinh\kappa$ has magnitude at least $c\sqrt{h+\eta}$, while the other imaginary part is $O(\eta)$. Also $L_\pm$ differs from its $h=\eta=0$ value by $O(\sqrt{h+\eta})$. Together these estimates give, for both signs,
$$
 |L_\pm|^{-1}\le C\left(1+\frac1T+
                       \frac1{|T-Q|+\sqrt h}\right).
$$
All final numerators stay bounded. The squared long-tail terms are integrable with the final weight: the volume density of $h$ from the first $n-2$ variables is at most $C h^{n-3}$, and that of $T$ from the last two is bounded. Near zero,
$\int_h^{2Q+h}\sqrt{T-h}\,T^{-2}dT\le C h^{-1/2}$.
Near $Q$ the analogous bound follows by integrating $(|T-Q|+\sqrt h)^{-2}$. Thus $\int_0^{h_0} h^{n-7/2}dh$ suffices, finite even at $n=3$. The localized single-pole term is treated next.

## 3. Pole integrals

For a single pole at $j=1$ or $2$, put $m=n-j\ge1$. With $p_j$ fixed, the final $m$ nonnegative $Y_i$ in (10) have sum at most $p_j$, and $\sqrt{\rho}\le\sqrt{p_j}$. The other $j-1$ variables have bounded range. The squared-pole integral is dominated by
$$
 C\int_0^{p_0} p^{m+1/2-2}dp<\infty.
$$
For simultaneous poles set $\alpha=\beta=0$, so $0<p_2\le p_1$, with $Y_2=p_1-p_2$. The squared product costs at most
$$
 C\int_0^{p_0}p_1^{-2}\int_0^{p_1} p_2^{n-7/2}\,dp_2\,dp_1
 = C'\int_0^{p_0}p_1^{n-9/2}dp_1.
$$
This is finite for $n\ge4$. Summing finitely many orderings, these estimates yield integrable domination independent of the regulator and hence the asserted limit except possibly at $n=3$ with both equalities. Positivity follows from the [noncancellation theorem](../on-shell/THEOREM.md). The exceptional conditions for $n=3$ are exactly (8).

## 4. The exceptional corner and the joint limit

Approach any fixed point of (8) through parameters with $n=3$, $\alpha,\beta\ge0$. Take a scale $\lambda\downarrow0$ with
$$
 (\alpha,\beta,\eta/v)/\lambda\longrightarrow (A,B,H)\in[0,\infty)^3\setminus\{0\}.
$$
All constants on the right-hand sides below are evaluated at the limiting model point. Put
$$
 a=-4J\cos(k/2)/(E+U),\qquad
 F_B=\frac{2(1-a^2)^2}{1-2a^2\cos k+a^4},\qquad
 B_*=\frac{2U/E}{\sin^2(k/2)} .
$$
These are respectively the incoming geometric ratio, the unit-normalized elastic backscattering overlap, and the edge limit of the **reduced** one-transfer vertex. Then
$$
 \lim \sqrt\lambda\,G_6(\eta)=
 \frac{S_0^3}{(2\pi)^3}\frac{U}{E}
 \frac{\sqrt{8J^2\sin Q}\,F_B^4 B_*^2}{U^2v^4}\,
 \mathcal I(A,B,H),                                                   \tag{11}
$$
where $S_0$ has a finite positive limit and
$$
 \mathcal I(A,B,H)=
 \int_{\substack{x>y+z\\ y,z\ge0}}
 \frac{\sqrt{x-y-z}}{(x+B)^2+H^2}
 \left|\frac1{x-y+A+iH}+\frac1{x-z+A+iH}\right|^2 dx\,dy\,dz.
 \tag{12}
$$
In particular this function is positive and homogeneous of degree $-1/2$.

**Derivation.** There are three disjoint small corner neighborhoods, indexed by which $x_i$ is near $-\delta$. At the first such corner set
$$
 x_1=-\delta+\alpha+\lambda x,\qquad
 x_2=\delta-\lambda y,\qquad x_3=\delta-\lambda z.
$$
Then $\rho=\lambda(x-y-z)$. Use representatives $q_1=-2K+\beta+\lambda x$, $q_2=2K+\alpha-\beta-\lambda y$ and $q_3=-\pi+\delta-\lambda z$. The choice of representatives is immaterial by the relative-coordinate gauge. In the order $1,2,3$ the first two intermediate momenta are $-K+\beta+\lambda x$ and $K+\alpha+\lambda(x-y)$. Thus the two bound denominators are asymptotic to $v\lambda[-(x+B)+iH]$ and $v\lambda(x-y+A+iH)$ at fixed interior points. Of the six permutations only the two beginning with the negative end of the arc can have both bound poles. Taking the two rank-one projections gives the same numerator $F_B^2B_*$ in both orders: the incoming and outgoing normalizations $C$ cancel, and the final edge transfer connects $K$ to $-Q$. Hence the scaled two-pole part of $(v\lambda)^2 B_3$ tends to
$$
 \frac{F_B^2B_*}{6[-(x+B)+iH]}
 \left(\frac1{x-y+A+iH}+\frac1{x-z+A+iH}\right). \tag{13}
$$
The terms with at most one projection pole, and the orderings starting at the opposite end with a possible continuum edge, have uniformly bounded squared integral by §§2–3. Here the bounds are uniform as the gaps close: (10) only decreases the permitted volume when $\alpha,\beta>0$, and $h\ge\sum_{i\le n-2}Y_i$ in §2. Outside fixed small corners the same estimates suffice, since both poles cannot be simultaneously approached. Such remainders disappear in the scaled squared norm by Cauchy–Schwarz.

For domination of the scaled two-pole terms in (12), use the sum of squares and write $t=x-y$. After integrating $z$ the corresponding majorant is a constant times
$$
 \int_0^\infty \frac{dx}{(x+B+H)^2}
          \int_0^x \frac{t^{3/2}\,dt}{(t+A+H)^2}.
$$
For large $x$ both shifts may be dropped, giving an integrable $x^{-3/2}$. Near zero either $B+H$ or $A+H$ is bounded below, uniformly for the scaled sequence; one can drop the other. The integrals are finite in both cases. This proves convergence and bounds the scaled norms of the main terms. The three corners, the $2(3!)$ in the weight, and $1/6^2$ in the squared vertex multiply to one. The volume is $\lambda^3dx\,dy\,dz$ and the outgoing factor is asymptotic to $\sqrt{8J^2\sin Q}\,\sqrt{\lambda(x-y-z)}/U^2$. This gives (11).

At the point (8) itself with $\eta=0$, use the unscaled corner variables $a_1=x_1+\delta$, $b_2=\delta-x_2$, $b_3=\delta-x_3$. On $a_1/8<b_2,b_3<a_1/4$ the two real double poles have equal sign and magnitude at least $c/a_1^2$ for sufficiently small $a_1$. Their squared norm has the divergent lower bound $c'\int_0^{a_0}a_1^{-3/2} da_1$. The remainder has finite squared norm by §§2–3, so cannot cancel that divergence. This argument proves the assertion for the pointwise unregularized integral, independently of the divergence of its regularizations.

## 5. Two explicit constants

* At a fixed double touch take $\lambda=\eta/v$: in (11) the factor is
$$
 \mathcal I(0,0,1)=
 \frac{2\pi}{3\sqrt2}\left(4-\frac\pi2-\log2\right)
 +8\sqrt2\pi\left(1-\frac\pi8-\frac{\log2}4-\frac{\mathsf G}4-\frac{\pi^2}{64}\right)
 \simeq4.376980519705 ,
$$
with $\mathsf G=\sum_{m\ge0}(-1)^m/(2m+1)^2$ (Catalan). For the limit with $\sqrt{\eta}$ on the left multiply the right of (11) by $\sqrt v$.
* At fixed $J,k,U$ narrow the band from the double touch by $\epsilon>0$, i.e. $q_0\mapsto q_0+\epsilon$, and set $\eta=0$. Then $\alpha=\epsilon,\ \beta=2\epsilon$; taking $\lambda=\epsilon$ gives
$$
 \mathcal I(1,2,0)=
 \frac{2\pi}{3}(4\sqrt2-5)+
 8\pi\left(\sqrt2-1-2\log\frac{1+\sqrt2}{2}\right)
 \simeq2.324743467750 .
$$

**Evaluation details.** Split (12) into its two equal diagonal terms and the real cross term. In the regulator case, put $u=x-y-z$, integrate over $u\le t=x-y\le x$, and use partial fractions. The sums of the diagonals and the cross term respectively are
$$
 \frac43\int_0^\infty \frac{t^{3/2}\arctan(1/t)}{1+t^2}\,dt,\qquad
 2\int_0^\infty \frac{dx}{1+x^2}\int_0^x
 \frac{\sqrt u}{x+u}\log\frac{1+x^2}{1+u^2}\,du .
$$
Set $P(w)=(1+w+w^2)/[(1+w)(1+w^2)]$. The diagonal becomes
$4\pi/(3\sqrt2)\int_0^1 2wP(w)dw$ by writing $\arctan(1/t)=\int_0^1 t/(t^2+v^2)dv$ and setting $v=w^2$. The cross term becomes $8\sqrt2\pi\int_0^1(w-\arctan w)P(w)dw$: use $u=vx$ and
$$
 \log\frac{1+x^2}{1+v^2 x^2}=\int_v^1\frac{2l x^2}{1+l^2x^2}\,dl .
$$
The inner rational integrals reduce to $\int_0^\infty t^{1/2}/(t^2+c^2)\,dt=\pi/\sqrt{2c}$. Finally $2P(w)=1/(1+w)+(w+1)/(1+w^2)$. Integration by parts and $\int_0^{\pi/4}\log(\cos t)\,dt=\mathsf G/2-\pi\log 2/4$ give the stated constants. The latter identity follows by integrating the cosine series of $\log(2\cos t)$, or by the usual definition of Catalan's constant.

For the detuning case the diagonal sum is $\frac43\int_0^\infty t^{3/2}/[(t+1)^2(t+2)]dt$, evaluated by partial fractions after factoring out $t^{-1/2}$. For the cross term write $u=x-y-z$ and use positive Laplace integrals for the three factors $(x+2)^{-2},(u+z+1)^{-1},(u+y+1)^{-1}$. If their integration variables are $t,ts,tr$ respectively, integrating $u,y,z$ and then $t$ gives
$$
 \pi\int_{s,r>0}
 \frac{ds\,dr}{(1+s)(1+r)(1+s+r)^{3/2}(2+s+r)^{1/2}}
 =2\pi\int_1^\infty\frac{\log t}{[t(1+t)]^{3/2}}dt .
$$
Inverting $t$ gives $2\pi\int_0^1(-\log x)x/(1+x)^{3/2}dx$. Integrate by parts with primitive $2(\sqrt{1+x}+1/\sqrt{1+x}-2)$ and set $w=\sqrt{1+x}$ to obtain the formula above.
