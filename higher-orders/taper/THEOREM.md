# How much taper removes the double-touch singularity?

This note gives a criterion for **bounded, not necessarily monotone spectra** at the exceptional threshold of [the regulator analysis](../edge/THEOREM.md). The exponent of the total spectral mass near the edge does not, by itself, always answer the question. We give the sharp ambiguity interval, with examples having even the **same leading mass asymptotic**.

## 1. Model and conclusions

Use the common disorder model and centered Gaussian normalization of [the on-shell note](../on-shell/THEOREM.md). The regulator $+i\eta$ is applied to the **intermediate resolvents only**. Work at
$$
 K=k=(\pi+\delta)/2,\qquad Q=(\pi-3\delta)/2,\qquad
 0<\delta<\pi/3,\qquad E=4J\cos(Q/2),\quad U^2=8J^2(\cos Q-\cos k)
$$
with $J,U>0$. The supported arc has half-width $\delta$ about $\pi$. Let $S$ be bounded, nonnegative, even and measurable, positive almost everywhere in that arc and zero outside. No atoms. Write
$$
 w(u)=S(\pi-\delta+u)=S(\pi+\delta-u),\qquad
 W(u)=\int_0^u w(z)\,dz
$$
for small positive inward distance $u$. Here $W(u)$ denotes an endpoint mass, **not** the overall disorder strength. The first open amplitude order is three. Put $v=4J^2\sin k/E>0$ and $g=\eta/v$.

* If $w(u)\asymp u^p$ with $p\ge0$, the clean squared vertex $G_6(0)$ is finite exactly when **$p>1/6$**. The divergence for $G_6(\eta)$ is of order $g^{3p-1/2}$ for $p<1/6$ and $\log(1/g)$ at equality.
* For nondecreasing $w$ near the endpoint the exact test is $\int_0^\epsilon u^{-3/2}w(u)^3\,du<\infty$. The test is sufficient without monotonicity but not necessary. For arbitrary bounded profiles the necessary-and-sufficient test is (2) below.
* Suppose only that $W(u)\asymp u^{1+p}$, $p\ge0$. At $p\le1/6$ divergence is unavoidable. With no further regularity, finiteness is guaranteed for
$$
             p>p_c(0)=\frac{\sqrt{33}-5}{4}=0.18614\ldots .
$$
Throughout $1/6<p\le p_c(0)$ there are both finite and divergent **continuous** examples, even with $W(u)\sim u^{1+p}/(1+p)$ in both.
* More generally add local Hölder continuity of order $0<\theta\le1$. For $p>0$ the assumptions force $w(0)=0$ and $p\ge\theta$. The sharp upper threshold becomes
$$
      p_c(\theta)=\frac{\sqrt{(5+4\theta)^2+8}-(5+4\theta)}4 .
$$
There is ambiguity exactly on $1/6<p\le p_c(\theta)$, when nonempty. In particular $\theta\ge1/6$ removes this ambiguity. In the upper estimates below, $\theta=0$ means only boundedness.

Whenever $G_6(0)<\infty$, the regulated value converges to it and it is positive. Divergence is a failure of this perturbative integral, **not** a physical rate prediction. Away from this exceptional curve, bounded spectra with the same support inherit finiteness and convergence by the flat-band majorants of [the regulator analysis, §§1–3](../edge/THEOREM.md).

## 2. An exact local test

For fixed sufficiently small $\epsilon$ define
$$
 \mathcal I_g[w]=\int_0^\epsilon\!\!du\int_{\substack{y,z\ge0\\y+z<u}}\!\!dy\,dz\
 \frac{\sqrt{u-y-z}\ w(u)w(y)w(z)}{u^2+g^2}
       \left|\frac1{u-y+ig}+\frac1{u-z+ig}\right|^2 .                 \tag{1}
$$
This is a positive corner model. With $A(s)=\int_0^s\sqrt{s-z}\,w(z)\,dz$ one has, uniformly for $g\ge0$,
$$
 \mathcal I_g[w]\asymp
 \int_0^\epsilon \frac{w(u)}{(u+g)^2}
          \int_0^u \frac{w(u-s) A(s)}{(s+g)^2}\,ds\,du .              \tag{2}
$$
Indeed the two reciprocal factors in (1) lie in the same quadrant. Their squared sum is between the sum of squares and twice that sum; use symmetry and $s=u-y$. The two expressions in (2) are equivalent up to fixed positive factors, not equal as numerical coefficients.

**Connection to the vertex.** Finiteness of (2) at $g=0$ is equivalent to $G_6(0)<\infty$. For small $g>0$,
$$
 G_6(\eta)=C_*\,\mathcal I_g[w]+O(1+\sqrt{\mathcal I_g[w]}),\qquad
 C_*=\frac{1}{(2\pi)^3}\frac{U}{E}\,
           \frac{\sqrt{8J^2\sin Q}\,F_B^4B_*^2}{U^2v^4},              \tag{3}
$$
where $F_B$ and $B_*$ are the unit elastic overlap and reduced **one-transfer** edge value of [the regulator analysis, §4](../edge/THEOREM.md), both strictly positive.

To see this, take the three disjoint corners with one transfer at the negative end and two at the positive end in the coordinates there. In the first corner $x_1=-\delta+u,\ x_2=\delta-y,\ x_3=\delta-z$, and $\rho=u-y-z>0$. Keep the two terms with both intermediate bound projections in the two orders beginning with the negative end. At zero regulator their pole distances are $u$ and either $u-y$ or $u-z$. Taylor expansion of the two bound energies at $\pm K$ gives denominators
$$
 v(-u+ig)(1+O(u)),\qquad
 v(s+ig)(1+O(u)),\quad s=u-y\ \text{or}\ u-z .
$$
The errors are uniform even for $s\ll u$, since $s^2/|s+ig|\le s$. The residues are $F_B^2 B_*/6+O(u)$ after permutation averaging: the two projections have localized analytic bound vectors and the last reduced scattering functional is regular at the edge. The reciprocal terms in (1) cannot cancel, so the combined relative amplitude error is $O(u)$. The final spectral factor is $\sqrt{8J^2\sin Q}\sqrt\rho\,(1+O(u))/U^2$. Counting three corners and the $2(3!)$ factor yields (3). The integrated error from the relative $O(u)$ is uniformly bounded: with all three $w$ bounded, (2) and $A(s)\lesssim s^{3/2}$ give a majorant proportional to $u^{-1/2}du$ after that extra factor.

The remaining amplitude has bounded squared norm uniformly in $g$, including its pointwise unregulated value, by the single-pole and continuum-edge estimates in [the regulator analysis, §§2–4](../edge/THEOREM.md); multiplication by a bounded product of spectral densities preserves those estimates. Cauchy–Schwarz gives the remainder in (3). In particular an infinite norm of the double-pole part cannot be canceled by this remainder. If $\mathcal I_0$ is finite, the corner amplitude is dominated in squared norm by a constant times the integrand of (1) at $g=0$, and the other terms have the same flat-band majorants as before. If $\mathcal I_0=\infty$, Fatou's lemma implies $\mathcal I_g\to\infty$ and (3) gives $G_6(\eta)\sim C_*\mathcal I_g$. This argument also distinguishes actual pointwise integrability from a regulator limit.

### A simpler test for monotone or power-like spectra

At $g=0$, put $y=ua,z=ub$ in (1). The weight in $u$ is $u^{-3/2}w(u)w(ua)w(ub)$ and the angular kernel is
$$
 K(a,b)=\sqrt{1-a-b}\left(\frac1{1-a}+\frac1{1-b}\right)^2,\quad a,b>0,\quad a+b<1 .
$$
It is integrable: for the squared first summand integrate $b$ to get $(2/3)(1-a)^{-1/2}$, and use symmetry and Cauchy–Schwarz. Hölder's inequality in $u$ with three equal exponents bounds the inner integral by
$$
 (ab)^{1/6}\int_0^\epsilon u^{-3/2}w(u)^3\,du.
$$
Conversely for nondecreasing $w$, restricting $a,b$ to $[1/4,1/3]$ gives a lower bound by a positive constant times the same integral up to $\epsilon/4$. Thus, for example, at $w(u)\asymp u^{1/6}(\log(1/u))^{-\lambda}$ finiteness is equivalent to $\lambda>1/3$, by comparison with an eventually increasing representative. For $w(u)\asymp u^p$, (2) with $A(s)\asymp s^{p+3/2}$ yields the stated power and log rates: the shells $u\ge g$ have density comparable to $u^{3p-3/2}$ (for the lower bound take $s\in[u/4,u/2]$); $u<g$ contributes $O(g^{3p-1/2})$.

## 3. Endpoint mass versus concentration inside a shell

Assume $W(u)\asymp u^{1+p}$. Then
$$
 \sqrt{s/2}\,W(s/2)\le A(s)\le\sqrt s\,W(s)
 \quad\Longrightarrow\quad A(s)\asymp s^{p+3/2}.
$$

**Necessary threshold.** In (2) restrict $u\ge 2g$ and $u/2\le s\le u$. This gives
$$
 \mathcal I_g[w]\ \gtrsim\int_{2g}^\epsilon w(u) u^{2p-3/2}\,du .
$$
The mass of each shell $[a r,r]$ is comparable to $r^{1+p}$ for a fixed sufficiently small $a>0$ by the two mass bounds. Summing disjoint shells gives at least a constant times $g^{3p-1/2}$ for $p<1/6$ and $\log(1/g)$ for $p=1/6$. At $g=0$ either case diverges.

**Uniform upper bound.** For $p\ge1/2$, $A(s)/s^2\lesssim s^{p-1/2}\le u^{p-1/2}$ for $s\le u$, so (2) converges by the same shell exponents. For $p=0$ boundedness gives the flat-band upper bound, matching the preceding lower bound. Now take $0<p<1/2$. Use $0\le\theta\le p$ and put
$$
 \beta=\frac{1+p}{1+\theta},\qquad
 \Delta=2p+\beta(p-1/2)
       =\frac{p^2+(5/2+2\theta)p-1/2}{1+\theta}.                   \tag{4}
$$
For $\theta>0$ continuity and the mass upper bound imply $w(0)=0$, and $W(u)\gtrsim u^{1+p}$ forces $\theta\le p$. On $[0,r]$ one has
$$
        \sup w \lesssim r^{\beta\theta}.
$$
Indeed a value $M$ persists above $M/2$ over a one-sided interval of length comparable to $M^{1/\theta}$ by the Hölder bound; the interval fits to the left since $w(0)=0$. Its mass is bounded by $W(r)$. For $\theta=0$ use the given essential bound.

On a shell $r/2\le u\le r$, put $l=r^\beta$. Split the inner integral of (2) at $s=l$. At $s<l$ use the height bound, and for $s>l$ the mass bound, to obtain
$$
 \int_0^u w(u-s)\frac{A(s)}{(s+g)^2}\,ds
 \lesssim r^{\beta\theta}l^{p+1/2}+W(r)l^{p-1/2}
 \lesssim r^{1+p}l^{p-1/2}.
$$
Alternatively the bound $\sup_s s^{p+3/2}/(s+g)^2\lesssim g^{p-1/2}$ gives $O(r^{1+p}g^{p-1/2})$. The outer integral costs at most $C r^{p-1}$ on this shell, so its total contribution is at most
$$
 C r^{2p}\max(r^\beta,g)^{p-1/2}.
$$
Sum over dyadic shells, splitting at $r=g^{1/\beta}$. Below that point use $p>0$; above it the shell exponent is $\Delta$. Consequently
$$
 G_6(\eta)\lesssim
 \begin{cases}
 g^{\Delta/\beta},&\Delta<0,\\
 1+\log(1/g),&\Delta=0,\\
 1,&\Delta>0 .
 \end{cases}                                                     \tag{5}
$$
The positive root of $\Delta=0$ is $p_c(\theta)$ in §1. When $\Delta>0$ the same summation works at $g=0$.

## 4. Sharpness, including equal leading mass asymptotics

Take $0<p<1/2$, $0\le\theta\le p$. Let $r_j=2^{-j}$ for sufficiently large $j$, $l_j=r_j^\beta/4$, and $\phi(t)=\max(0,1-|2t-1|)$. Set
$$
 w_0(u)=u^p,\qquad
 w_1(u)=u^p+\sum_j a_j l_j^\theta\phi((u-r_j)/l_j),
                 \qquad 0<a_j\le1.                                 \tag{6}
$$
Only values near zero matter; extend positively and boundedly through the rest of the arc and reflect at its center. The bumps are disjoint. Each has mass $a_j l_j^{1+\theta}/2\asymp a_j r_j^{1+p}$. Thus $W_1(u)\asymp u^{1+p}$, and when $a_j\to0$ one has $W_1(u)\sim W_0(u)=u^{1+p}/(1+p)$ by summing the geometric tail. For $\theta>0$ the bumps have uniformly bounded Hölder seminorms of order $\theta$ after scaling; for two points in distinct bumps compare each to its intervening zero. The background has the same regularity. For $\theta=0$ and $a_j\to0$ the function is still continuous at zero.

For $g\le l_j$ use the box
$$
 \frac{u-r_j}{l_j}\in[5/8,3/4],\qquad
 \frac{y-r_j}{l_j}\in[1/4,3/8],\qquad
 \frac z{l_j}\in[1/16,1/8].
$$
Here $u-y\asymp l_j$, $u-y-z\asymp l_j$, both large-distance weights are at least $a_j l_j^\theta/2$, and $w_1(z)\ge z^p$. Use just the first squared reciprocal as a lower bound on the sum in (1). These disjoint boxes contribute at least
$$
 c\,a_j^2 r_j^{-2} l_j^{3/2+p+2\theta}
        \asymp a_j^2 r_j^\Delta                                     \tag{7}
$$
each, since $\beta(1+\theta)=1+p$. With $a_j=1$ this attains both divergent upper rates in (5) within constants, under the mass comparison hypothesis. With $a_j=j^{-1/2}$ the series at $g=0$ still diverges whenever $\Delta\le0$. In particular for $1/6<p\le p_c(\theta)$ the two continuous profiles in (6) have **the same leading endpoint mass**, yet one integral is finite and the other infinite.

For completeness the monotone test of §2 is not necessary without monotonicity. Take $p=3/8,\ \theta=0$ in (6), and replace the height $a_j$ of each bump by $r_j^{1/32}$ and its width by $r_j^{1+p-1/32}/4$. The endpoint mass remains comparable to $u^{1+p}$ and $\Delta>0$ by (4), so $G_6(0)$ is finite. But the middle half of each bump contributes at least a constant times $r_j^{p-1/2+2/32}=r_j^{-1/16}$ to the cubic integral of §2. Both endpoint profiles can be continuous; this example uses no atoms or unbounded densities.

### An exact borderline example

Take $p=9/50,\ \theta=11/225$. Then $\beta=9/8$ and $\Delta=0$, whereas the unspiked exponent $3p-1/2=1/25$ is positive. To have simple powers of two in (7), use
$$
 r_j=2^{-200j},\quad l_j=2^{-225j},\quad
 a_j=2^{-\lfloor(\log_2 j)/2\rfloor},\qquad j\ge1 .
$$
One may omit any finite initial segment to fit inside the desired arc. The proof of (6)–(7) still applies with these geometrically spaced radii. The boxes in (7) have volume $l_j^3/1024$. For $g\le l_j$ use $\sqrt{u-y-z}\ge\sqrt{l_j}/4$, $z^p\ge l_j^p/2$, and upper bounds $5r_j^2,2l_j^2$ on the two squared denominators. Each contribution to $\mathcal I_g$ is at least $a_j^2/327680$. The sum of $a_j^2$ over $4^m\le j<4^{m+1}$ equals 3 for every $m\ge0$. This gives an explicit divergence despite sharing the leading endpoint mass with a convergent profile.

[boxes.py](boxes.py) checks the exponents, box inequalities and the dyadic constants by rational arithmetic on a finite set of cases. The infinite comparison and sharpness arguments are analytic. The construction is a mathematical stress test, not a claim about the smoothness of any measured disorder spectrum.

[two_scale.py](two_scale.py) checks the local reduction on two-scale paths in the box geometry with $r=2^{-j}$, $l=r^{9/8}/4$ for $j=8,12,16,20$. It compares the actual six-ordering squared vertex including the outgoing factor and three-corner multiplicity to the integrand of (1) times $C_*$, for $g/l=0,1/2,1$ and three values of $\delta$. The common spectral factors cancel. These are binary64 point diagnostics, not numerical estimates of the divergent integrals.
