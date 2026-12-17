# 折边双峰的真实淬火生存：从束缚态到两阈值连续谱

固定 W≠0，c=cos K↓0，无限链双粒子玻色纤维。先在 U_r=r√c（r>0）制备一个单位归一高侧束缚态 Ψ_r(c)，所选支在前稿有正归一结合根 ζ>0（上支任意 r，次支要求 r>4(W²+1)）。在 t=0 突换到 U_u=u√c，其中 u≥0。设 \(\eta\) 为正根处 \(G(\zeta)\) 的实单位接触本征向量，\(w=[-r^2\gamma_i'(\zeta)]^{-1}\) 为归一接触权，G 为前稿的精确双峰极限。用真实时间 T=t/c 并移除自由顶 M(c) 的整体相位，则 Ψ_r(c) 的生存幅趋到显式概率谱的特征函数。其 Stieltjes 变换为
$$
m_{r,u}(z)=\frac1{z-\zeta}
+\frac{w[\Delta+\Delta^2\langle\eta,G(z)(I-uG(z))^{-1}\eta\rangle]}{(z-\zeta)^2},
\qquad \Delta=u-r ,
$$
其中 \(G(z)=a^{-1/2}[g_+g_+^\mathsf T/\sqrt z+g_-g_-^\mathsf T/\sqrt{z+D}]\)，\(a=4/(W^2+2)^{3/2}\)，\(D=4/\sqrt{W^2+2}\)，复平方根取物理页。最简单的全撤相互作用 u=0 给严格双阈值密度：
$$
\frac{w r^2}{\pi\sqrt a\,(x-\zeta)^2}
\left[\frac{|\langle\eta,g_+\rangle|^2{\bf1}_{x<0}}{\sqrt{-x}}
+\frac{|\langle\eta,g_-\rangle|^2{\bf1}_{x<-D}}{\sqrt{-(x+D)}}\right] .
$$
两项均非零：任何 \(G(\zeta)\) 正根向量都不能与一个 g 向量正交，因为两个 g 独立且内积 W/√(W²+2) 非零。故即使只有同一个初始束缚对，瞬间撤去排斥会在归一谱同时看到两个连续谱边，不能用单个寿命描述。

## 证明

在任意有限 c 的无限纤维用 \(E_r\) 表示制备本征能，\(P\) 为两接触投影，\(v_c=P\Psi_r(c)\)；\(R_u=(E-H_u)^{-1}\)。\(H_u-H_r=dU\,P\) 给严格恒等
$$
\langle\Psi_r,R_u\Psi_r\rangle
=\frac1{E-E_r}+\frac{dU\|v_c\|^2+(dU)^2\langle v_c,R_uv_c\rangle}{(E-E_r)^2}.
$$
可把本征方程分别作用在矩阵元两侧，第二项中接触只出现两次，无拟合。令 \(E=M(c)+cz\)，用前稿 \(E_r=M+c(\zeta+o(1))\)，\(\|v_c\|^2/\sqrt c\to w\)，且其单位方向趋至 η（符号无关）。自由接触 resolvent 在上半平面紧集满足 \(\sqrt c B\to G\)：两峰支配，与正实能量同一证明，分母主导由局部复能紧集保证。接触压缩的实际相互作用 resolvent 为 \(B(I-U_u B)^{-1}\)，所以 \(\sqrt c PR_uP\to G(I-uG)^{-1}\)。G 在上半平面虚部严格负定（g± 构基），逆矩阵合法。代回上述恒等式即导出 m。

m 为自伴谱 Stieltjes 的逐点极限，且 \(iY m(iY)\to 1\)；概率无逃逸，于是特征函数取极限成立。u=0 时在 x=ζ 表面双极点恰消：常项 \(-r+r^2\eta^\mathsf T G(\zeta)\eta=0\)，一次项 \(wr^2\eta^\mathsf T G'(\zeta)\eta=-1\) 消第一个单极点。同样可直接对密度积分，用 \(\int_0^\infty dy/[\sqrt y(s+y)^2]=\pi/(2s^{3/2})\) 与 w 定义得总质量1，证实无隐藏原子。一般 u 的公式为 Stieltjes 表达，不把复极点当实际寿命。只适用 ζ>0 的制备态，不覆盖恰临界时只在 c³ 尺度分离的弱结合态，也不延伸连续谱随时间的固定 c 长时结论。

## 复算

python -B check_quench.py

独立用二次根完成接触角积分，真实有限参数制备束缚根及接触权，逐点比较缩放复 Stieltjes；并核全撤密度两边质量。
