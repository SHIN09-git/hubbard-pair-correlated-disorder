# 活到长时的是哪些样本？最优面上均匀，幸存率的缩放量服从独立 Gamma

对于此前真实固定样本弱势极限的 Gaussian 多频系综（一般 Gamma 形状也适用），定义长时幸存样本的概率倾斜
\[
d\mathbb P_t(s)=\frac{e^{-tP(s)}}{A(t)}
      \prod_{i=1}^d\frac{e^{-s_i}s_i^{b_i-1}}{\Gamma(b_i)}\,ds_i,
\quad P=\sum_\nu c_\nu s^\nu,\quad
\varnothing\ne\mathcal A\subset\mathbb N_0^d\setminus\{0\},\quad c_\nu>0,\quad b_i>0.
\]
指数集为有限集，只列严格正系数项（零系数删掉，不含常数项）。它是环境样本按已经得到的清洁束缚带人口加权的统计，**不是**固定 W 对同一量子态的反复测量。先弱势极限，再令 t→∞。用前稿 LP 得最优面 F、最优值 β>0、维数 f；定义 F 的线性切空间 T，活跃坐标 I₀ 和活跃单项 A₀。设 X_i=−log s_i、L=log t，唯一写成 \(X=L Y+V\) 且 \(Y\in\operatorname{aff}F,V\in T^\perp\)。

**条件极限定理。** (Y,V) 在总变差上趋「F 上均匀 Euclidean f-体积分布」乘下面的具有显式密度的法向分布：
\[
g(v)\propto e^{-b\cdot v-\sum_{i\in I_0}e^{-v_i}
                             -\sum_{\nu\in A_0}c_\nu e^{-\nu\cdot v}}.
\]
进一步令 \(w=\operatorname{proj}_{T^\perp}y_0\)（任何 \(y_0\in F\) 给同一 w），\(v=z+\sigma w\)；\(z\in T^\perp\cap w^\perp\)。在极限中，Y、z、缩放真率 \(R=tP(S)\) **三者独立**，且 \(R\sim\mathrm{Gamma}(\beta,1)\)，不是猜测样本率仍指数分布。给定 z，活跃通道的极限相对份额是
\[
\frac{c_\nu e^{-\nu\cdot z}}{K(z)},\quad
K(z)=\sum_{\nu\in A_0}c_\nu e^{-\nu\cdot z};
\]
不活跃份额趋零；实际率、份额与该位置/形状的联合结论按弱收敛，只有 (Y,V) 的归一密度结论是总变差。法向横切 z 的独立密度正比
\[
e^{-b\cdot z-\sum_{i\in I_0}e^{-z_i}}\,K(z)^{-\beta}.
\]
R 的所有非负整数矩也收敛，故幸存样本平均率 \(\mathbb E_t P(S)\sim \beta/t\)，方差 \(\operatorname{Var}_t(P(S))\sim\beta/t^2\)。极限概率正对应沿 face 的连续机制族，不能拿任意一个「最典型」点替代。

## 证明和直接复核

精确首常数前稿中已把未归一密度在 (Y,V) 上去掉 t^−β L^f 并证明正法向积分与统一乘积指数支配。点态极限是上述 g 乘 \(1_F(y)\)。同支配给 L¹ 收敛，常数极限非零，故归一后总变差；不用声称原本 X/L 的整体总变差趋降维面（通常不可能）。

对 i∈I₀ 有 w_i=0，对活跃 ν 有 ν·w=1，并有 b·w=β。这是因为 T 被各在 F 恒等的线性约束，以及 b·y=β，所湮没；w非零。于是令 \(R=K(z)e^{-\sigma}\)，正交分解的 Euclidean Jacobian 是 |w|，并有 \(e^{-\beta\sigma}|d\sigma|=R^{\beta-1}K(z)^{-\beta}\,dR\)。因而三个因子真分离。相对内点处每一不活跃项带 \(e^{-L(\nu\cdot y-1)}\to0\)；加回这个实变量得到 \(tP\) 及份额联合弱收敛。矩收敛用 \(x^m e^{-x}\le C_m e^{-x/2}\) 后复用同一有界面支配（ν系数减半不改 F）。另一独立检查是
\[
\mathbb E_t e^{-\lambda tP}=\frac{A((1+\lambda)t)}{A(t)}
   \longrightarrow (1+\lambda)^{-\beta};
\]
单靠这个检验不能证明率与法向形状独立。

## 三个具体读法

- \(P=c s_1s_2\)，单位指数形状：Y 在 \(y_1+y_2=1, y_i\ge0\) 上均匀，任一 \(y_1\) 都同密度；并非只能靠其中某一个频率突然消失，或只能两者等比例变小。总缩放率独立单位指数。
- \(P=a s_1s_2+b s_2s_3\)：Y 集中 (0,1,0)，外标签联合被 \(1/(a s_1+b s_3)\) 倾斜（不是原外标签先验）；缩放总率仍独立单位指数。
- 单项同幂、同形状的 d 模：分布在 \(\sum y_i=1/a\) 的均匀单形，故单坐标比例的极限为 Beta(1,d−1)（d>1）；改变 c 会改首常数和横向位置，不能让面上均匀概率偏向某个方向。

## 复跑

python -B check_survival_geometry.py

脚本独立积分二模的均匀位置、两类 Laplace 比率、三模链五个联合矩。不以积分替代全多项式的支配/正交分解证明。
