# 固定 U 的有限 Hubbard 环：从动理学指数到相位依赖纯点，再到 Rabi

交错公共势 W、跃迁1、固定 \(0<U<4\)，初态原 \(K=\pi\) 的原位对；周期环 \(N=2L\) 个格点，折叠 \(K=0\)。记
$$
s=\sqrt{16-U^2},\quad k_0=\arccos(U/4),\quad
\omega=W^2,\quad \varphi_L=Lk_0\bmod\pi.
$$
在真实 \(T=t/W^2\) 且 \(LW^2\to\ell\in(0,\infty)\)、\(\varphi_L\to\varphi\) 的子序列上，实谱测度有依赖相位的纯点极限，不等同于无限链的指数律。在更小环 \(LW^2\to0\) 的精确调谐下，还能看到不同时间尺度的真实双态 Rabi。

## 1. \(LW^2\) 临界大小及能级相位

已有环公式 \(R_L=8\sinh\zeta\,\tanh(L\zeta/2)\)，\(\cosh\zeta=1+(E^2-4F^2)/8\)、\(F=\sqrt{4+W^2}\)。令 \(E=U+\omega z\)，物理上半平面上一阶展开
$$
\zeta=2ik_0-2i\omega(z-2/U)/s+O(\omega^2).
$$
所以 \(R_L/E \to -s\tan[\varphi-\ell(z-2/U)/s]\)。带入真实接触 resolvent，尺度变换为
$$
m_{\ell,\varphi}(z)=
\left[z-\frac4{-s\tan[\varphi-\ell(z-2/U)/s]-U}\right]^{-1}.
$$
这是清洁初态的实际归一谱测度极限，振幅为其傅里叶变换（去载波 \(e^{-iUT}\)），全清洁束缚人口为其模平方（另一个清洁态由均匀谱方差界压到 \(O(W^2)\)）。当 \(\ell\to\infty\) 时上半面 tan 趋到 \(-i\)，回到 Cauchy 与无限链指数律。有限正 \(\ell\) 时内部分母的零点为实数等距列；在相邻两个零点之间，外分母严格增、有唯一实零，若 tan 自己出现极点则其倒数正则。变换只含这些简单原子；非平凡纯点回归和正时间 Cesàro 存活值取代普遍指数。若 \(\ell\to0\) 且 \(-s\tan\varphi-U\ne0\)（无穷也可按倒数0），W² 缩放退化为单相位，不保证真正调到零分母时仍紧。

## 2. 准确调谐的较小环：双态 Rabi 时间 \(\sqrt L/W\)

取 \(LW^2\to0\)、\(g=W\sqrt L\to0\)。取相位差的局部一一提升，使
\[
\{\varphi_L-(k_0-\pi/2)\}/g\longrightarrow \eta\in\mathbb R
\]
（花括号表示模 \(\pi\) 的最小有符号差；因为 \(\tan(k_0-\pi/2)=-U/s\)）。令 \(a_W=W/\sqrt L\)、\(E=U+a_W z\)，则
\[
L\zeta/2=i\varphi_L-i g z/s+O(g^2+W^2).
\]
并有
\[
(R_L+4W^2)/E-U =
g\,{16\over s^2}(z-s\eta)+o(g),\qquad
a_W G_{nn}(U+a_Wz)\to\frac1{z-(s^2/4)/(z-s\eta)}.
\]
最后一式是实对称双态矩阵 \(\left(\begin{smallmatrix}0&s/2\\ s/2&s\eta\end{smallmatrix}\right)\) 在第一坐标的真实谱测度；归一且紧，故在真实 \(T=t/a_W\) 的洁净束缚人口趋
$$
1-\frac{\sin^2(\tfrac{s}{2}\sqrt{1+\eta^2}\,t)}{1+\eta^2}.
$$
例如固定 \(U=2\sqrt2\), \(k_0=\pi/4\)，取 \(L\equiv3\pmod4\) 和 \(W=1/L\)，恰好 \(\eta=0\)，极限是纯 \(\cos^2(st/2)\) 振荡。这个调谐由包含接触势的**相位**给定，不是直接把 U 对准未相互作用的某条离散能级。

本稿为有限环联合极限，不称固定 W 的无限链动力学；也不推广到其它 K 或高斯无序。

## 复算

python -B check_inband.py

对环直接接触 resolvent 做有限尺寸数值互核，不是把数值拟合当证明。
