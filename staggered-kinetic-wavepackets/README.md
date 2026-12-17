# 真实归一波包：宽度 O(W) 也保留交错 Hubbard 的动力学极限

固定 \(0<U<4\)，一维交错公共势 \(W(-1)^x\)、跃迁1。取正 W 并趋零。让质心初态为原物理总动量 \(\pi+\kappa\) 附近的洁净束缚波包，折叠动量 \(\kappa=W\lambda\)，\(\lambda\) 有固定紧支撑包络 \(f(\lambda)\)，概率密度 \(|f|^2\) 的积分归一为1。这个宽度是自然的 \(O(W)\)，比旧稿简单 Duhamel 保证的 \(o(W^2)\) 宽。

在时间 \(T=t/W^2\)，全部清洁束缚带的**人口**仍趋于 \(\exp[-\sqrt{16-U^2}\,|t|/2]\)，真实清洁散射投影概率趋其补量。波包对自身的振幅另有通常质心色散去相干：乘载波 \(e^{iUT}\) 后，极限为
$$
e^{iUt/4-\sqrt{16-U^2}\,|t|/4}
 \int |f(\lambda)|^2 e^{-2i\lambda^2 t/U}\,d\lambda .
$$
因而两种“存活”在 \(O(W)\) 波包上不能混报。这里先取无限链，不含固定宽度、带缘联合极限或高斯随机势。

## 1. 有界动量邻域内的局部 retarded 接触矩阵

按双周期折叠，使用绝对位置接触相位并取 \(g=(AA+BB)/\sqrt2\)、\(n=(AA-BB)/\sqrt2\)。设 \(\mathcal C(E,\kappa,W)=B(E,\kappa,W)^{-1}-U\,\mathrm{Id}\)。接触自由矩阵是对有限 4×4 单体张量和的 k 积分：单体 \(h(k)=W\sigma_z-2\cos k\,\sigma_x\)，第二个用 \(h(\kappa-k)\)。在 \(E=U,\kappa=W=0\) 的实壳上，唯一穿过积分路径的自由本征分支来自 ++ 带，其两根 \(k=\pm\arccos(U/4)\) 在折区内部、速度非零且为简单根。其它分支与固定 \(U>0\) 分离。折区端点处的 W=0 单体交叉在 E 的积分分母上不可奇。

因此在这两根各做一个固定小轮廓绕行，方向选在物理上半能量时与原实积分同侧。简单根解析移位，紧区域其它分母不碰零；这样得到 \(E,\kappa,W\) 的联合解析 retarded 延拓，与真实 resolvent 在 \(\operatorname{Im}E>0\) 的相应邻域一致。洁净接触矩阵两对角极限非零，所以其逆也解析。这里没有用 \(|W|/\operatorname{Im}E\) 做错误的一致 resolvent 小扰动。

W=0 的一格平移把 g 与 n 分到原物理 \(\kappa\) 和 \(\pi+\kappa\)。故洁净 \(n\) 块是
\(\mathcal C_{nn}=\sqrt{E^2-16\sin^2(\kappa/2)}-U\)，且交叉为零。单格平移翻转交错势 W，并乘 n 负号（公共 Bloch 相位在共轭中消掉），故两个对角偶于 W，交叉奇于 W。由前稿中心 \(\kappa=0\) 的精确矩阵，\(\mathcal C_{nn}=E-U\)、\(\mathcal C_{gn}=\mathcal C_{ng}=-2W\)，故差函数还各含一因子 \(\kappa\)。具体为
$$
\mathcal C_{nn}=\sqrt{E^2-16\sin^2(\kappa/2)}-U+O(W^2|\kappa|),\qquad
\mathcal C_{gn/ng}=-2W+O(W|\kappa|),\qquad
\mathcal C_{gg}\to i\sqrt{16-U^2}-U.
$$
在固定正 U 的小邻域，余量对紧 z、紧 \(\lambda\) 一致。

## 2. 真谱测度和整体人口

令 \(E=U+W^2z,\ \kappa=W\lambda,\ \operatorname{Im}z>0\)，由接触逆矩阵的第二分量 Schur，
$$
W^2G_{nn}(E,\kappa,W)\ \longrightarrow\
\left(z-\frac{2\lambda^2}{U}+\frac{U+i\sqrt{16-U^2}}4\right)^{-1}.
$$
实际洁净束缚向量与该纤维 n 的差 \(O(|\kappa|)\)（显式相对坐标几何束缚波），在这种缩放的 resolvent 有界比例下不影响 Stieltjes 极限。所得每纤维概率测度弱收敛至同尺度而不同中心的 Cauchy；对 \(\lambda\) 的紧集，任意收敛参数序列都给相应中心的极限，故紧集上特征函数一致（结合归一测度紧性）。另一洁净束缚态能量和初态隔固定正缝，前稿谱方差估计一致给其人口 \(O(W^2)\)。由此：

* 振幅是各纤维相位的直接积分，产生上述二次色散去相干；
* 带人口是各纤维模平方的直接积分，不受中心相位影响；每个模平方同率，故整体仍是同一指数极限。

不存在固定有限胞回归为无限时间指数的声明，也没有将实际随机高通顶角等同于此确定势速率。

## 复算

OPENBLAS_NUM_THREADS=1 python -B check_wavepackets.py

第二个程序用完整 4×4 自由张量和的接触 Schur 独立积分，数值核对 \(\kappa/W\) 固定时中心的二次位移。动力学极限仍来自上面的解析 Stieltjes 证明，不是逼近曲线拟合。
