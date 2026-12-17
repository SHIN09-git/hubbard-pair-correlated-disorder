# 不止幂与 log 次数：多频平均尾的精确首常数

沿用已证真实弱势模型的总体人口
$$
A(t)=\int_{\mathbb R_+^d} e^{-\sum_i s_i-tP(s)}
 \prod_i \frac{s_i^{b_i-1}\,ds_i}{\Gamma(b_i)},
\qquad P(s)=\sum_{\nu\in\mathcal A} c_\nu s^\nu,\quad c_\nu>0,\quad b_i>0 .
$$
此处取非空有限指数集 \(\mathcal A\subset\mathbb N_0^d\setminus\{0\}\)，所以 \(P(0)=0\)；不允许常数单项（若 \(P_0>0\)，需先提出精确因子 \(e^{-tP_0}\)）。

平稳独立 Gaussian 象限给 b_i=1，Gamma 的尺度可吸收到 c。固定 P≠0、至少一个有效通道。保先弱势后总体平均长时，不说固定原势的极久尾。同一线性规划给 \(\mathcal C=\{x\ge0:\nu\cdot x\ge1\}\)，\(\beta=\min_{\mathcal C}b\cdot x\)，最优面 F 维数 f。令 \(T_F=\mathrm{span}(F-F)\)，定义**在 F 全体恰饱和**的坐标与通道
$$
I_0=\{i:y_i=0\ \forall y\in F\},\qquad
A_0=\{\nu:\nu\cdot y=1\ \forall y\in F\}.
$$
则有真首项（不只上下界）：
$$
A(t)\sim t^{-\beta}(\log t)^f
\frac{\operatorname{Vol}_f(F)}{\prod_i\Gamma(b_i)}
\int_{T_F^\perp}
\exp\!\left[-b\cdot v-\sum_{i\in I_0}e^{-v_i}
-\sum_{\nu\in A_0}c_\nu e^{-\nu\cdot v}\right]\,dv .
$$
体积与正交积分均按 Euclidean 度量；点面体积取1。积分严格正且有限。非饱和领先通道的系数不进入首常数，饱和的 c 会进入；这比看最小一个 Γ 或仅作 log–log 图拟合更明确。

## 证明：保留活跃坐标的原 Gamma 因子

取 \(x=-\log s\in\mathbb R^d,\ L=\log t\)，而**不**截 s≤1，以免错丢首常数（I₀ 的典型 s_i 可能是1左右甚至更大）。写唯一分解 \(x=L y+v\), \(y\in\operatorname{aff}F,v\perp T_F\)，Jacobian 为 \(L^f\)，且 \(b\cdot y=\beta\)。去掉公因子 \(e^{-\beta L}L^f/\prod\Gamma(b_i)\) 后 integrand 为
$$
e^{-b\cdot v}\exp\!\left[
-\sum_i e^{-L y_i-v_i}
-\sum_\nu c_\nu e^{L(1-\nu\cdot y)-\nu\cdot v}\right].
$$
在 \(y\in \operatorname{relint}F\)，非活跃项趋零、活跃项保留；若 \(y\in \operatorname{aff}F\setminus F\)，至少一条约束破，故 integrand 趋零。F 相对边界测度0；f=0 时点就是其相对内部。由此界面上不需数几种重合多面体贡献。

支配收敛需统一控制 v 和无界的 y。对满足 \(\nu\cdot v\ge0\)（ν∈A₀）、\(v_i\ge0\)（i∈I₀）的非零 v∈正交空间，有 \(b\cdot v>0\)：从 F 的相对内点沿短方向 v 保持全部约束，若 b·v<0 违最优，若恰0则 v 为 F 的切方向，与 v⊥T_F 矛盾。正交单位球紧性给某 δ>0，使任一 v 要么 b·v≥δ|v|，要么某活跃约束至少负 δ|v|。故仅保活跃项的 v 因子即 ≤C exp(−c|v|)：负约束一侧由 exp(−c exp(δ|v|)) 压住 e^(−b·v)。

若 y 在 affine F 内范数很大，b_i>0 和 b·y=β 迫使某个**非活跃**坐标 \(y_i\le-c_1|y|\)（I₀ 坐标恒0）。在 L≥1，若 \(|v|\le c_1|y|/2\)，该坐标的原 Gamma 因子额外给超指数衰减；否则拆一半已有的 v 指数，换成 y 的指数衰减。于是全局存在乘积可积上界 \(C e^{-c'|v|}e^{-c''|y|}\)，支配收敛给上式与有限性。如此避免了简单“最小指数控制全部常数”忽略稀有方向的错误。

## 三个明确首常数

- 一个 \(P=c\prod_{i=1}^d s_i^a\)、同形状 \(b_i=b\)：最优面为 \(\sum y_i=1/a\) 的单形，首常数 \(\Gamma(b/a)/[a^d(d-1)!\,c^{b/a}\Gamma(b)^d]\)，指数 b/a，log 次数 d−1。d=2,a=b=1 给 \(1/c\cdot\log(t)/t\)。
- 分离 \(P=\sum c_i s_i^{a_i}\)：F 是一点，正交积分按坐标分解，首常数 \(\prod_i\Gamma(b_i/a_i)/(a_i c_i^{b_i/a_i}\Gamma(b_i))\)。
- \(P=a s_1s_2+b s_2s_3\) 且单位指数，F 点 (0,1,0)，β=1；两活跃坐标的精确保留给首常数 \(\log(a/b)/(a-b)\)（a=b 时 1/a）。若粗暴把所有 Gamma 因子都换成0端密度，会丢这个有限量甚至误判发散。

## 复算

python -B check_annealed_constant.py

独立积分核单项与分离项精确常数、二模 log 首系数、及三模链中的活跃坐标常数。脚本不是边界支配证明。
