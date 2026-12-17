# 一次共同强度涨落能改掉总体尾指数：临界恰多一重 log

此前的独立 Gaussian 有限谱线给每样本真实弱势率 \(P(S)\)，其中同阶齐次正系数多项式 P 的次数是 n，默认指数标签独立，且
\(A(t)=\mathbb E[e^{-tP(S)}]\sim C t^{-\beta}(\log t)^f\)。
现在额外取正、独立、样本共同的强度 G；把每个 Gaussian 正弦/余弦系数同时乘 \(\sqrt G\)。这保平稳性但一般不再是 Gaussian，也不声称遍历。对固定样本它只令每个强度平方 S_i 乘 G，故率真的变成 \(G^nP(S)\)，不是任选一个模型拟合。先无限、再弱势、最后系综长 t；因为概率 ≤1 可按样本取平均，无需 G 有界。

设 G 在某零邻域有密度 \(g(x)\sim c x^{a-1}\)，a,c>0，且无零原子。令 \(\rho=a/n\)。则
\[
\mathbb E[A(tG^n)]\sim
\begin{cases}
C\,\mathbb E[G^{-n\beta}]\,t^{-\beta}(\log t)^f,&\rho>\beta,\\
\displaystyle\frac c n\Gamma(\rho)\mathbb E[P(S)^{-\rho}]\,t^{-\rho},&\rho<\beta,\\
\displaystyle\frac{cC}{n(f+1)}t^{-\beta}(\log t)^{f+1},&\rho=\beta .
\end{cases}
\]
上方可有任何概率尾，包括离散原子；G 的**零附近概率**决定新机制。若 G~Gamma(a,1)，有 c=1/Γ(a)，第一行负矩恰 Γ(a−nβ)/Γ(a)。

临界时还可判典型幸存机制：在同样的人口加权下，
\[
X_t=\frac{\log(tG^n)}{\log t}\Rightarrow\mathrm{Beta}(f+1,1),
\quad
-\frac{n\log G}{\log t}\Rightarrow\mathrm{Beta}(1,f+1).
\]
共同变弱与频率相对退化不是二选一；在临界有一整个连续的对数比例分配。这是 #103 正面识别的另一种分层机制，不是对单个系统重复投影。

## 证明

当 \(\rho>\beta\)，在 x=G 不太小时 \(A(tx^n)/(t^{-\beta}(\log t)^f)\to Cx^{-n\beta}\)；给 all x 的支配可取 \(C'x^{-n\beta}(1+|\log x|\,1_{x>1})^f\)。x≤1 且 tx^n<1 时用 A≤1 与 \(t^\beta\le x^{-n\beta}\)，x≤1 且 tx^n≥1 用 \(\log(tx^n)\le \log t\)；上端该界有界，零端因 a>nβ 可积。

其余两种情形，把 x≤ε 的密度与 \(c x^{a-1}\) 按任意相对误差夹住，换 \(y=tx^n\) 后得到 \(c t^{-\rho}/n\) 乘 \(\int_0^{t\epsilon^n} y^{\rho-1}A(y)dy\)。x≥ε 的贡献 O(t^−β(log t)^f)。当 \(\rho<\beta\)，正积分收敛 Fubini 给 Γ(ρ)E[P^−ρ]；严格临界积分上端是 \(C\int^T(\log y)^fdy/y\sim C(\log T)^{f+1}/(f+1)\)。限制 \(y<t^z\), \(0<z<1\)，同样分子给 \(z^{f+1}\)，y≤1 和 x≥ε 都只占消失比例，于是推出 Beta。若有零原子，则另有原子质量的永久总体平台，不应混入这些无零假设。

## 复跑

python -B check_global_scale.py

单因子三段、两个频率乘积临界 log² 以及三个条件 CDF 点独立积分。改变 G 的起始密度也可保持协方差（只须同一 E[G]）；不宣称一般有限 W 谱行为。
