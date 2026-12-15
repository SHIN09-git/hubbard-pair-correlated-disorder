# Permutation interference: a projection law and finite-width diagnostics

We use the ordered vertex, symmetrization convention and Gaussian factor of [the clean on-shell theorem](../on-shell/THEOREM.md), and the variables and Dirichlet law of [the opening theorem](../onset/THEOREM.md). Angles are in radians. This is a statement about coefficients of a clean on-shell expansion, not lifetimes of the full sudden quench.

## 1. What is lost by squaring before averaging?

Use the first allowed order $n$ with strict lower-order separation and let
$$
 d\mu=\mathbf 1_{\rm open}\frac{D}{D^2+U^2}\prod_{i=1}^n S(q_i)\frac{dq_i}{2\pi},\quad
 b=B_n^{\rm ord},\quad \bar b=B_n,\qquad
 \Xi=\frac{\int |\bar b|^2 d\mu}{\int |b|^2 d\mu}.
$$
The measure is invariant under permuting the transfers. Permutation averaging is an orthogonal projection, so
$$
 0<\Xi\le1,\qquad
 1-\Xi=\frac{\int |b-\bar b|^2\,d\mu}{\int |b|^2\,d\mu}.
$$
Positivity uses the almost-everywhere noncancellation result. This definition divides by the integral of the **mean of the squared orderings**, not by an amplitude at an arbitrary single tuple.

There is an important factorial. In the centered Gaussian setting of [the original model](https://doi.org/10.5281/zenodo.23552352), the full weight is $2(U/E)n!\int |\bar b|^2d\mu$. In the original ordered expression, cross-pairings with the conjugate amplitude give the sum over relative permutations $\tau$ of $\int b\,\overline{b\circ\tau}\,d\mu$. Keeping **only the identity** pairing gives $2(U/E)\int |b|^2 d\mu$. The ratio of the full result to this particular diagonal-only approximation is therefore **$n!\Xi$**, not $\Xi$. The former can be greater or less than one. No change of disorder ensemble is meant.

## 2. Exact opening laws

For the flat band with an isolated opening write $x_i=x_*+hv_i$, $v_i=1/n-s_i$, and $R=1-\sum s_i$ as in the [opening theorem, §§1–2](../onset/THEOREM.md). At the corner define
$$
 g_i=\partial_{x_i} b,\quad L=\frac1n\sum_i g_i,\quad
 V=\sum_i(g_i-L)^2,\qquad \alpha=n+3/2 .
$$
The model is held fixed during **each** derivative. For $h\downarrow0$:

* At an ordinary corner, $B_*=b(x_*,\dots,x_*)\ne0$,
$$
      \Xi=1-\frac{V}{\alpha(\alpha+1)B_*^2}h^2+O(h^3).
$$
* At a simple corner zero, $B_*=0,\ L\ne0$,
$$
      \Xi=\frac{15L^2}{15L^2+4V}+O(h).
$$

Indeed, the Dirichlet reduction replaces the common measure, up to an overall constant, by $\operatorname{Dirichlet}(1,\dots,1,3/2)$ times $1+O(h)$ uniformly. Taylor expansion gives
$$
 b=B_*+h(LR-Z)+O(h^2),\quad \bar b=B_*+hLR+O(h^2),\qquad
 Z=\sum_i(g_i-L)s_i .
$$
Conditional on $R$, the mean of $Z$ vanishes by symmetry. Second moments give
$$
 \mathbb E Z^2=V/[\alpha(\alpha+1)],\qquad
 \mathbb E R^2=15/[4\alpha(\alpha+1)] .
$$
Use the complementary projection for the first result, and the two norms directly for the second. Heights common to all orders of the tuple cancel in the ratio. For a tapered spectrum with first $n$ Dirichlet parameters equal to $p>0$, replace $\alpha$ by $np+3/2$ and $V$ by $pV$ in both results, under the same uniform edge hypothesis as in the opening theorem.

### Certified examples

For $J=1,\ U=7/2,\ K=3\pi/4$ the coefficients of $h^2$ in $1-\Xi$ at $n=3,7$ respectively are approximately **7.96677284** and **221.389128**. The following are the limits at the exact zeros bracketed in [onset/zeros.py](../onset/zeros.py); decimals in the table are rounded identifiers and outputs.

| $n$ | $Q/\pi$ | $x_*/\pi$ | $\Xi(0+)$ | $n!\Xi(0+)$ |
|---:|---:|---:|---:|---:|
| 3 | 7/16 | 0.006622254917 | 0.04101466007 | 0.24608796 |
| 4 | 31/64 | 0.002559740683 | 0.03606946560 | 0.86566717 |
| 5 | 31/64 | 0.003006790901 | 0.00644704928 | 0.77364591 |
| 7 | 7/16 | 0.003240903071 | 0.00042412786 | 2.13760443 |
| 8 | 31/64 | 0.000223165461 | $1.68294318\cdot10^{-10}$ | $6.78562691\cdot10^{-6}$ |
| 8 | 31/64 | 0.001369886451 | 0.00010809431 | 4.35836246 |

In particular the two eighth-order examples have the same $Q$ and **opposite** conclusions about the direction of error of the diagonal-only approximation. [gradients.py](gradients.py) gives the outward enclosure $[0.0000067856269064,0.0000067856269065]$ for the smaller limit in the last column. This uses the dyadic half-angle and geometric-resolvent interval infrastructure of the [opening certificate](../onset/THEOREM.md). Exponents with equal values are **not merged** here: moving just one slot can give them different derivatives. The script checks $\sum_i g_i=nL$ against the simultaneous derivative and certifies $V>0$. Run the preceding zero certificate first. [control.py](control.py) independently checks the six ratios by centered differences at 60 digits with real-space source radii 1024 or 2048, not a bound.

## 3. Original cutoffs: numerical integration, not an error certificate

Take $J=1,\ U=7/2,\ K=3\pi/4$. For each of the following cutoffs $q_0=\pi-\delta$, $n$ is odd and $0<h=n\delta-(\pi-K-Q)<\min(2Q,2\delta)$; also $(n-1)\delta<K-Q$. Thus the simplex from the opening theorem covers the **entire** productive domain at these finite widths. For an exactly flat band the following reduction uses no Taylor approximation:
$$
 G_{2n}^{\rm os}=\frac{2n!U\,S_0^n h^{n+1/2}}{E(2\pi)^n}
 \frac{\Gamma(3/2)}{\Gamma(n+3/2)}
 \mathbb E\left[\frac{d(hR)\bar b^2}{U^2+hR\,d(hR)^2}\right],
 \quad d(z)=\sqrt{8\sin(Q-z/2)\operatorname{sinc}(z/2)} .
$$
Here $\operatorname{sinc}(z)=\sin(z)/z$. The corresponding integral with $b^2$ replacing $\bar b^2$ and **retaining** the factorial gives the denominator for the ratio $\Xi$, not the single Gaussian pairing.

| $q_0/\pi$ | $n$ | $G_{2n}^{\rm os}$, height 1 | $G_{2n}^{\rm os}$, variance 1 | $\Xi$ |
|---:|---:|---:|---:|---:|
| 0.95 | 3 | 0.00137279794 | 10.98238 | 0.54042456 |
| 0.97 | 3 | $4.87152354\cdot10^{-5}$ | 1.804268 | 0.93278022 |
| 0.99 | 7 | $1.72073775\cdot10^{-11}$ | 1720.738 | 0.75528668 |

Variance one means $S_0=\pi/\delta$. In particular a comparison of **coefficients alone** between the last and the first two rows ignores the very different factors $W^{14}$ and $W^6$. These numbers do not predict a clean-bound-band survival time after sudden switching; see the separate [quench analysis](../quench/THEOREM.md).

### Algorithms and independent checks

1. [vertex.cpp](vertex.cpp) averages over the **last** transfer in each nonempty subset $A$:
$$
 f_\varnothing=\chi_a,\quad
 g_A=\frac1{|A|}\sum_{i\in A} M_{q_i} f_{A\setminus\{i\}},\quad
 f_A=(E-h(t_A))^{-1}g_A\quad(0<|A|<n).
$$
The full set uses $\ell_{t_A}(g_A)$ instead. Conditioning a uniform permutation on its last element proves the recursion. This replaces factorial enumeration by $O(n2^n)$ vector operations per tuple. The real-space Green solve is the two-pass recurrence of [the opening note, §4](../onset/THEOREM.md). At finite radius sources are discarded beyond that radius; no hard-wall reflections are introduced. The ordered variant retains just prefix subsets.
2. [independent.py](independent.py) evaluates unequal tuples without a radius, using $F_f(z)=f(0)+2\sum_{l\ge1} f(l)z^l$. With $w=e^{iq/2}$ one has $F_{\chi_a}=(1+az)/(1-az)$ and $F_{M_qf}(z)=F_f(zw)+F_f(z/w)$. For $(E-h(t))f=g$, summing the recurrence gives
$$
 F_g=\lambda_t F_f+c_t f(0),\qquad f(0)=F_g(b_t)/(d_t-U)
$$
in the notation of [the on-shell theorem, §3](../on-shell/THEOREM.md). The origin value follows by evaluating at the interior root of $\lambda_t$. At the final open momentum use $\Re F_g(e^{ip})+[U/(2t\sin p)]\Im F_g(e^{ip})$. The tested tuples avoid removable singularities. At $s_i=i/[n(n+1)]$, $1\le i\le n$, 60-digit series evaluation, subset recursion and explicit averaging of all $n!$ ordered evaluations agree within $10^{-9}$ relative error; the three values in table order are about $-9.30915836,-14.76706472,-1411.30015358$.
3. [integrate.py](integrate.py) first uses nonnegative product Gauss–Jacobi rules in stick-breaking coordinates $s_i=v_i'\prod_{j<i}(1-v_j')$ with independent $v_i'\sim\operatorname{Beta}(1,n-i+3/2)$. At radius 256, increasing $32^3$ to $48^3$ leaves the first two rows unchanged at displayed precision. At $n=7$ the $5^7,6^7,7^7,8^7$ results for $10^{11}G$ (height one) are about $1.7207377381,1.7207377544,1.720737755,1.720737755$. The reduced $G/h^{n+1/2}$ is also tested against §1 of the opening theorem as $h\to0$.
4. A second rule uses $R\sim\operatorname{Beta}(3/2,n)$ with 16 nodes and a uniform angular simplex conditional on $R$. For the symmetric numerator only, [Grundmann–Möller](https://doi.org/10.1137/0715019) rules are compressed to permutation orbits. At index 9 they agree with the product-rule estimates to $3\cdot10^{-5}$ relative or better. The angular weights alternate in sign and have substantial total variation; increasing the source radius from 256 to 384 tests truncation only at those nodes. Neither this agreement nor order refinement is a rigorous bound on the errors of the full-width table.
