# 带缘自然宽度波包：中心无残留，边缘动量切片仍可保留束缚人口

沿交错 Hubbard 的带缘缩放 \(U=U_c(W)+\xi W^4\)，取 \(W\downarrow0\)，真实时间 \(T=t/W^4\)。让干净原 \(K\approx\pi\) 的归一束缚波包有折叠动量 \(\kappa=W^2\lambda\)，\(\lambda\) 上的固定紧支撑包络 \(f\) 的 \(\int|f|^2=1\)。这是自然的 \(O(W^2)\) 宽度，不是以前用范数-Duhamel 直接推的 \(o(W^4)\)。

令 \(\nu_\theta\) 为中心纤维上一稿的显式带缘测度，\(A_\theta(t)=\int e^{-itx}d\nu_\theta(x)\)，\(Z_\theta\) 为 \(\theta>0\) 的原子权重、否则为0。则：
$$
\begin{aligned}
\text{清洁束缚人口}(T)&\longrightarrow
 \int |f(\lambda)|^2|A_{\xi+\lambda^2}(t)|^2\,d\lambda,\\
e^{iM(W)T}\langle\Psi,e^{-iH_WT}\Psi\rangle&\longrightarrow
 \int |f(\lambda)|^2 e^{it\lambda^2/2} A_{\xi+\lambda^2}(t)\,d\lambda.
\end{aligned}
$$
先取这个弱势极限，再取 \(t\to\infty\)，人口趋 \(\int |f|^2 Z_{\xi+\lambda^2}^2\)。即便中心 \(\xi<0\) 归入无残留连续谱，只要包络在 \(|\lambda|>\sqrt{-\xi}\) 有正质量，就留下严格正人口。本结论是两限次序下的物理投影，不是固定 W 的长时率或任意宽波包。

## 1. 边缘局部解析坐标

自由两单体张量和的顶带在 \(k=\kappa/2\) 取唯一非退化最大
$$
M(\kappa,W)=2\sqrt{W^2+4\cos^2(\kappa/2)}
          =M(W)-\kappa^2/F+O(\kappa^4),
\qquad F=\sqrt{W^2+4}.
$$
在 \((\kappa,W)=(0,0)\) 显然是唯一二次极大；远离其邻域有闭域严格 gap，近邻有解析唯一极值，由交换 \(k\leftrightarrow\kappa-k\) 锁定位置。单体折区端点的交叉与这个顶能相隔，不形成积分奇性。令 \(\zeta=\sqrt{E-M(\kappa,W)}\) 为物理平方根。

在顶点附近，把解析的非退化带差换成 \(s^2\)（解析 Morse 坐标，雅可比非零），接触 resolvent 的唯一奇项形如
\(\int_{-s_0}^{s_0}A(s)/(\zeta^2+s^2)\,ds\)。
奇部分积分为0，偶部分用解析除法写成 \(A_{\rm even}(i\zeta)+(\zeta^2+s^2)C(s,\zeta)\)。因此 \(B(E,\kappa,W)\) 有对 \(\zeta\) 的简单 Laurent 奇性，首阶秩1；在原点 \((W,\kappa)=(0,0)\)，这个秩1方向是原物理 \(K=0\) 的对称接触分量 g，对角正交的 n 分量趋 \(1/M(0,0)\ne0\)。故 \(\det B\) 的 \(1/\zeta\) 系数严格非零，\(B^{-1}\) 在 \(\zeta,\kappa,W\) 原点共同解析。这个论证避免了在带缘直接对 E 求普通 Taylor。

## 2. 宇称留下两个相反的半 \(\lambda^2\)

绝对相位下，反射 \(k,\kappa\mapsto-k,-\kappa\) 保持接触矩阵，故关于 \(\kappa\) 偶。翻转 W 由平移一格实现，在 \((g,n)\) 中交换相对符号，因此对角偶、交叉奇。令 \(\mathcal C=B^{-1}-U\,\mathrm{Id}\)。结合洁净矩阵与既有 \(\kappa=0\) 精确式：

* \(\mathcal C_{nn}=\sqrt{E^2-16\sin^2(\kappa/2)}-U+O(W^2\kappa^2)\)，差值在 \(\kappa=0\) 和 \(W=0\) 恒零后由上述宇称因式分解；
* \(\mathcal C_{gn/ng}=-2W+O(W\kappa^2)\)；
* \(\mathcal C_{gg}\) 与同 \(\zeta,W,U\) 的中心值之差 O(\(\kappa^2\))，该中心值为 \((R(E_0)+4W^2)/E_0-U\)，\(E_0=M(W)+\zeta^2\)。

令 \(E=M(W)+W^4 z,\ \kappa=W^2\lambda\)，则 \(\zeta/W^2\to\sqrt{z+\lambda^2/2}\)。n 的洁净束缚能向上移 \(+\lambda^2 W^4/2\)，自由顶带向下移 \(-\lambda^2 W^4/2\)。代入 Schur，同时用 \(U_c-M=2W^2/F\) 消掉中间的大项，得到
$$
W^4 G_{nn}(E,\kappa,W)\longrightarrow
\frac{1}{z-\xi-\lambda^2/2+\sqrt{(z+\lambda^2/2)/2}}
=m_{\xi+\lambda^2}(z+\lambda^2/2).
$$
紧集的上半 z 和 \(\lambda\) 上严格一致。实际洁净束缚初态与该纤维 n 向量的范数差 \(O(|\kappa|)\)，缩放后 resolvent 仍有统一上界，不改极限。概率谱测度弱收敛、紧集特征函数和另一洁净束缚态的谱方差估计与前两稿相同，给直积分的人口/振幅。这里取先 \(W\to0\)、再 \(t\to\infty\)，不将原子权重平方宣称为任意有限 W 的实验残留。

## 复算

OPENBLAS_NUM_THREADS=1 python -B check_threshold_wavepackets.py

用独立完整张量 resolvent 的接触积分核对同时存在的 \(\lambda^2/2\) 两个位移；动态结论来自解析式和真实谱测度，而非时间曲线拟合。
