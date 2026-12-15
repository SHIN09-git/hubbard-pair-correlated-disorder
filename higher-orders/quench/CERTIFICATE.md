# Certificate for a strictly positive startup term

See [formula (4)](THEOREM.md). The script [verify.py](verify.py) imports the elementary dyadic interval class and half-angle cosine from [the preceding certificate](../on-shell/verify.py). It uses no floating point and needs only Python's standard library. This note gives the mathematical error bound used by the script. It is not a machine-checked proof of the dynamical theorem.

## Geometry

Use $J=1,\ U=3/2,\ k=\pi/4,\ \delta=\pi/32$, and $S_V=\pi/\delta$ on the arc. Since $49/1024<Q/\pi<51/1024$, the strict inequalities for the first seven closed transfers and the eighth opening follow by rational comparison. The trigonometric endpoint bounds also give
$$
 0< 2|t(P_1)| < E_b(P_1') < 2|t(P_2)|< E
$$
for **all** first-step momenta $P_1,P_1'$ and all two-step momenta $P_2$. The script checks this by enclosing the ranges separately. This implies the hypotheses of the theorem, no direct opening and a startup opening throughout the square. A separate enclosure with $\delta/\pi\le13/256$ certifies (1) and absence of both openings for the three original settings $U=7/2,\ K=3\pi/4$; the three actual bandwidths are smaller.

## Integrand

Write $q_1=\pi+x,\ q_2=\pi+y$, with $x=\delta u,\ y=\delta v$. The normalized measure makes (4) the **average** over $[-1,1]^2$. Put
$$
 b_1=-4\sin((k+x)/2),\quad b_2=-4\cos((k+x+y)/2),\quad
 c_1=U^2+b_1^2,\quad c_2=b_2^2-c_1,\quad e_1=\sqrt{c_1},
 \quad z=\frac{-4\cos(k/2)}{E+U}\frac{-b_1}{e_1+U}.
$$
The signed hopping quantities $b_i$ here are scalars, **not** the bound vectors in the theorem. The integrand is
$$
 F(u,v)=\frac{4U^2}{E e_1(E-e_1)^2}
      \left(\frac{1-z^2}{1+2z\sin(x/2)+z^2}\right)^2
      \frac{8(U/e_1)^3\sqrt{c_2}}{(c_2+U^2)
               \left(1-\frac{b_1^2 b_2^2}{16c_1}\right)^2}.
$$
In the complex extension these are analytic squares, **not** absolute squares.

## Uniform analytic bound

The routine named $\,\mathtt{complex\_majorant}\,$ checks $|F|<100$ for $|u|,|v|\le2$. Here are its inequalities. Use subscript 0 for the center and set $r=\delta$, $R(w)=w^2/[2(1-w/3)]$, an upper bound for $e^w-1-w$ for $0\le w<3$ by the exponential series. The angular increments in $b_1,b_2$ have moduli at most $r,2r$. Consequently
$$
 |\Delta b_1|\le 4(\cos(k/2)r+R(r))=:h_1,\quad
 |\Delta b_2|\le 4(2\sin(k/2)r+R(2r))=:h_2,\quad
 |\sin(x/2)|\le r+R(r).
$$
Take $d_i=h_i(2|b_{i0}|+h_i)$. Then $|\Delta c_1|\le d_1$ and $|\Delta c_2|\le d_1+d_2$. Both closed disks lie in the open right half-plane. Thus one may use the principal square roots; for instance
$\Re e_1\ge\sqrt{c_{10}-d_1}$ and $|e_1|\le\sqrt{c_{10}+d_1}$. To bound the last denominator more sharply use
$$
 \left|\frac{b_1^2}{c_1}\right|
 =\left|1-\frac{U^2}{c_1}\right|
 \le \frac{b_{10}^2}{c_{10}}+\frac{U^2d_1}{c_{10}(c_{10}-d_1)} .
$$
Triangle inequalities as in the routine now give strictly positive lower bounds for all denominators and an upper bound below 40, rounded up to 100 in the error allowance.

## Positive quadrature and error

In either variable take $N=64$, $\theta_j=(2j+1)\pi/(2N)$, and nodes $u_j=\cos\theta_j$ for $j=0,\ldots,N-1$. The normalized Fejér first-rule weights are
$$
 w_j=\frac1N\left(1-2\sum_{l=1}^{N/2-1}\frac{\cos(2l\theta_j)}{4l^2-1}\right).
$$
They are positive by telescoping $\sum_{l\ge1}2/(4l^2-1)=1$. The finite cosine sums give orthogonality of $\cos(m\theta_j)$ for $0\le m<N$ with squared mean $1/2$ for $m\ne0$. The mean of the Chebyshev polynomial of degree $2l$ under the uniform probability measure on $[-1,1]$ is $-1/(4l^2-1)$, by substituting $u=\cos\theta$; the odd means vanish. Therefore the rule integrates every polynomial through degree $N-1$ exactly, and its norm is one.

For either fixed real second argument, Cauchy's estimate on the radius-two circle bounds the degree-$(N-1)$ Taylor tail on $[-1,1]$ by $2\cdot100/2^N$. Apply exactness and positivity and telescope the two one-coordinate errors. The total error of the product average is at most $800/2^N$.

All node and weight cosines are dyadic multiples of $\pi$ and are enclosed by half angles. The remaining small angles use $\pi=16\arctan(1/5)-4\arctan(1/239)$ with alternating-series remainders and Taylor polynomials of degree 26 at angles of magnitude $<1/10$. The common sine/cosine error $10^{-27}/27!$ is sufficient. All subsequent arithmetic rounds outward.

## Output

Including the quadrature allowance and final display rounding, the startup coefficient is in

- $[0.513789021011294668,\ 0.513789021011294756]$ for fixed variance;
- $[0.000501747090831342449,\ 0.000501747090831342535]$ for height one.

The second is the first multiplied by $(\delta/\pi)^2=1/1024$. The fixed-variance narrow-band limit at this $k,U$ is in $[0.513794030850765444,\ 0.513794030850765445]$.
