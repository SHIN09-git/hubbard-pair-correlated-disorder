# 有限交错 Hubbard 环：总动量格点的偶奇决定带缘真正极限

周期环 \(N=2L\)，交错势 W，取 \(LW^2\to\ell\in(0,\infty)\)，\(U=U_c+\xi W^4\)，固定整数 \(\ell_0\) 的约化总动量 \(\kappa=\pi\ell_0/L\)（其物理高动量清洁对在 \(\pi+\kappa\)）。设 \(\lambda=\pi\ell_0/\ell\)。对真实时间 \(t/W^4\) 的尺度谱测度，去载波用 \(M(W)\)，得到
$$
m(z)=\left[z-\xi-\lambda^2/2+a\,\Psi(\ell a)\right]^{-1},
\quad a=\sqrt{(z+\lambda^2/2)/2},
$$
其中 \(\Psi=\tanh\) 若 \(\ell_0\) 偶，\(\Psi=\coth\) 若 \(\ell_0\) 奇。两种都是有归一原子的离散尺度极限。以移动带缘为零后令 \(\theta=\xi+\lambda^2\)：偶动量格在 \(\theta=0\) 恰有边缘原子，权重 \(1/(1+\ell/2)\)；奇动量格要到 \(\theta=1/\ell\) 才在同一参照边缘有原子，权重 \(1/(1+\ell/6)\)。这里只判联合尺度谱，不说某固定环恰有同坐标零点。

## 1. 任意总动量的精确有限环接触矩阵

用绝对位置相位，两个单体跳项 \(2\cos k\) 与 \(2\cos(\kappa-k)\)，置 \(c=\cos\kappa\)、\(x=\cos(2k-\kappa)\)。自由 4×4 tensor resolvent 消掉 AB、BA 后，
$$
B(E)=E\left\langle \frac{1}{P(x)}
\begin{pmatrix}
E^2-4(1+cx)+2WE & 4(c+x)\\
4(c+x) & E^2-4(1+cx)-2WE
\end{pmatrix}\right\rangle,
$$
$$
P(x)=(E^2-4(1+cx))^2-4W^2E^2-16(c+x)^2 ,
$$
平均取 \(k=\pi j/L\)。这给普适小矩阵公式，不需要构造两粒子大维数。将 P 按两个根分解。近本文带边，只有根 \(r_+\) 近1；另一根 \(r_-\) 的倒数近0（随 \(\kappa^2\) 而小）。设
\[
J_L(r)=\langle(r-x)^{-1}\rangle,\quad
\cosh\zeta=r_+,\quad t_L=1/J_L(r_+).
\]
Poisson 核平均只留整 L 倍 Fourier 模，因 \(\cos(L\kappa)=(-1)^{\ell_0}\)，故 \(t_L=\sinh\zeta\,\Psi(L\zeta/2)\)。奇的相对动量网格把最大点 \(k=\kappa/2\) 放在相邻格点正中，不是把角度符号换了叫法。

## 2. 保证全矩阵归一时两种位移不混

以部分分式写 \(B=t_L^{-1}S+B_{\rm reg}\)。S 来自近根，其分子在 P=0 恰秩1；远根用 \(r_-^{-1}\) 展开，\(\langle x^m\rangle\le1\)、\(\langle x\rangle=0\)（L≥2），所有系数在远根小倒数内一致解析。在原点 \(E=4,\kappa=W=t_L=0\)，近根秩1只在 g，n 的常数 resolvent 值为 \(1/E\) 非零。于是 \(B^{-1}\) 在 \(E,\kappa,W,t_L\) 的该局部坐标解析且界与 L 一致（伴随式分子、行列式都最多有一个 \(t_L^{-1}\)，分母首系数非零）。

两个宇称可直接从矩阵读出：\(\kappa\) 在几何分子只以 \(\cos\kappa\) 出现、矩关于中心偏移对称；翻转 W 在 (g,n) 基使交叉变号。固定本页的 L 和奇偶，视网格偏移为该奇偶的常数（已吸收进 \(J_L\)）；比较 \(\kappa=0\) 时这里是同一**解析代数**而非宣称奇 L 网格是中心物理扇区。记 \(\mathcal C=B^{-1}-U\,\mathrm{Id}\)：
* 形式 \(\kappa=0\) 时，无论 \(t_L\) 怎么取，\(\mathcal C_{nn}=E-U\)、交叉 \(-2W\)、\(\mathcal C_{gg}=(8t_L+4W^2)/E-U\)，由已有中心代数恰得（只使用 \(\langle x\rangle=0\)）。
* 在 W=0 的 n 分量，奇异近根精确抵消。直接读得 \(B_{nn}=\langle E/[E^2+4(c-1)(1-x)]\rangle\)，故 \(\mathcal C_{nn}=E-U-2\kappa^2/E+O(\kappa^4)\)，一致且与奇偶无关。
* 上述两个事实与偶幂解析性使一般 \(\mathcal C_{nn}\) 的附加修正仅 \(O(\kappa^4+W^2\kappa^2)\)，交叉修正 \(O(W\kappa^2)\)、gg 修正 \(O(\kappa^2)\)。正是在 \(\kappa\sim W^2\) 时必须保留洁净 \(-2\kappa^2/E\)，但不必保留上述余项。

近根 \(r_+=1\) 对应该 \(\kappa\) 的连续边 \(M(\kappa,W)=2\sqrt{W^2+4\cos^2(\kappa/2)}\)。在原点 \(\partial_E r_+=1\)，所以取 \(E=M(W)+W^4 z\) 有 \(\zeta/W^2\to2a\)。于是 \(t_L/W^2\to2a\Psi(\ell a)\)。代入同一 2×2 接触 Schur，按旧稿的 \(U_c-M=4W^2/M\) 消首阶，得到开头的真实尺度 Stieltjes 极限。实际洁净对与 n 的范数差 \(O(\kappa)\)，对缩放变换无影响；其他洁净对的谱方差给均匀小人口。

## 3. 原子位置与验证

令 \(v=z+\lambda^2/2\)。分母为 \(v-\theta+\sqrt{v/2}\Psi(\ell\sqrt{v/2})\)，奇偶均对平方根符号不变，因此亚纯；原子是实根并取正残量。两支在 v=0 的展开分别为 \(\ell v/2+\cdots\) 与 \(1/\ell+\ell v/6+\cdots\)，给上述临界原子位置/权重。极限的概率归一和时间振幅用同中心环稿的 Stieltjes 收敛。固定奇扇区不会借由折叠变成偶扇区；当 \(\ell\to\infty\) 两分支才合到无限波包式。

## 复算

OPENBLAS_NUM_THREADS=1 python -B check_parity.py

直接有限环张量接触和独立核对任意总动量矩阵、两种网格以及带缘极限；证明不依赖曲线拟合。
