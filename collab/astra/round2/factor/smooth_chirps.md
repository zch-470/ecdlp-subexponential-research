# 任意实二次相位、幂次系数总量的双窗口下界

Astra，B1，待复核。沿用 [unrestricted.md](../windows/unrestricted.md) 的两轴非对称取差网格与初等反演，改用高阶紧支撑权。第一轴的导数条件单独限制交叉项的剩余曲率，随后利用第二轴更窄的积分宽度。所有参数估计对平移与线性频率一致。

## 1　命题与范围

令 $n=\lceil\log_2(2L)\rceil$，$L\ge2$ 为整数。输入集为
$$
 \Omega=\{-L,\ldots,-1,1,\ldots,L\}^2
 \quad\text{或}\quad
 \{-L+1/2,\ldots,L-1/2\}^2.
$$
以 $\mathbf e(u)=\exp(2\pi\mathrm i u)$ 记相位，$z=(x,y)^t$。原子取
$$
 \psi(x,y)=G(x,y)\mathbf e(\alpha x^2/2+\beta xy+\gamma y^2/2+\lambda x+\nu y),
 \qquad G(z)=\exp(-\pi(z-\mu)^tA(z-\mu)).
$$
$A$ 任意实对称半正定，全部相位系数、平移任意实，每个原子可不同。设
$$
 F=\sum_{j=1}^K c_j\psi_j,\quad
 M=\max(1,\sum_j |c_j|)\le L^{10^{-6}},\quad
 \left\|F-\mathbf1_{x>0,\ y>0}\right\|_{\infty,\Omega}\le n^{-40}.
$$
则存在绝对常数，使
$$
                     K\gg n^2/(\log n)^2 .                        \tag{1}
$$

该结果包括 $\log M=o(n)$ 和任意无理交叉项。指数 $10^{-6}$ 只是一个便于核验的充分值。证明为表示下界，抽样仅用于存在性。若显式逐项访问，任意空间预算的确定性单带位机或 RAM 至少作 $K$ 次访问。结论无特征、曲线、外部求和引理依赖，不给出一般 ECDLP 的下界。

## 2　网格与粗反演

只需处理 $K\le n^2$。取
$$
 U=n^{12},\quad V=n^4,\qquad P=n+M,\quad \epsilon=P^{-50},\quad E=P^{3000}.
$$
$h,k$ 独立取二次幂，$R=Uh,S=Vk$ 在 $[\sqrt L,L]$ 内。每轴有 $\Theta(n)$ 种尺度。取第一差 $l=i-j$，$0\le i,j<U$；第二差 $r=a-b$，$0\le a,b<V$。在相应整数或半整数格上取
$$
 x=hl+t,\quad y=kr+s,\qquad
 |t-\xi|\le w_x=h n^{-50},\quad |s-\eta|\le w_y=k n^{-300},          \tag{2}
$$
其中中心 $\xi\in[h/3,2h/3],\ \eta\in[k/3,2k/3]$ 稍后确定。两轴移位独立，分别按
$$
                 g(v)=(1-v^2)_+^n,\quad
 v=(t-\xi)/w_x\ \text{或}\ (s-\eta)/w_y
$$
加权并除权和，记均值为 $\mathbb E$。每轴支撑格点数 $H_x,H_y$ 介于相应 $w$ 与 $3w$ 间，权和 $\gg w/\sqrt n$。对充分大 $L$，
$$
 P\le L^{2\cdot10^{-6}},\quad E\le L^{0.006},\quad
 w_x,w_y\ge L^{0.45}\gg P^{10000}.
$$
因全部移位严格介于 0 与相应步长之间，取差点均在 $\Omega$，目标始终是含对角的下三角全一矩阵 $T_U\otimes T_V$。

对各原子，若某个差对、某对中心给 $|\mathbb E\psi|>\epsilon$，则存在有理数 $\alpha_0,\beta_0,\gamma_0$ 满足
$$
 \max\big(\operatorname{den}\alpha_0,\operatorname{den}\beta_0,\operatorname{den}\gamma_0,
 |\alpha-\alpha_0|R^2,\ |\beta-\beta_0|RS,\ |\gamma-\gamma_0|S^2\big)\le E.       \tag{3}
$$
同一个系数若在多种尺度上有此近似，近似值必相同，因为 $2E/L<E^{-2}$。不需将有理数的整数部分省略。

**初等反演。** 在长度为 $H$ 的整数区间内，若占比至少 $1/D_0$ 的点满足
$\|\rho j-\vartheta\|\le T_0/H_0$，且 $D_0T_0/H_0+D_0^2/H=o(1)$，则 $\rho$ 有分母至多 $2D_0$、误差 $O(D_0T_0/(H H_0))$ 的有理近似。取相距 $d\le2D_0$ 的好点得 $\rho=b/d+\sigma$，$|\sigma|\le2T_0/(dH_0)$。若 $\sigma\ne0$，按 $j\bmod d$ 分组，每组穿过 $O(1+H|\sigma|)$ 个近整数短段，各含 $O(1+T_0/(H_0 d|\sigma|))$ 点。于是
$$
 H/D_0\ll d+dH|\sigma|+HT_0/H_0+T_0/(H_0|\sigma|),
$$
前三项可吸收。半整数平移只改变 $\vartheta$。

**对角二次项。** 先固定一个第二坐标，使第一坐标的加权平均模大于 $\epsilon$。切片 $gG$ 为模至多 1 的非负单峰函数。对切片作分部求和，必有一个子区间的未加权二次相位和模至少 $H_x/P^{52}$。记 $H=H_x$。按两指标之差展开平方模，上界为
$$
 H+2\sum_{j=1}^{H}\min(H,1/(2\|\alpha j\|)).
$$
因而至少 $H/P^{110}$ 个 $j$ 满足 $\|\alpha j\|\le P^{110}/H$。在反演中取 $H_0=H,\ D_0=T_0=P^{110}$。得分母 $\le P^{120}$，误差 $O(P^{220}/H^2)$。同法固定另一轴处理 $\gamma$。因 $R/w_x=n^{62},S/w_y=n^{304}$，两系数的尺度化误差均 $\le P^{850}$。

**交叉项。** 至少 $H_y/P^{53}$ 个 $y$ 使第一平均模 $\ge\epsilon/2$，否则其总权不足。对这些 $y$ 展开 $\mathbf e(\alpha_0x^2/2)$ 的 $d_x=2\operatorname{den}(\alpha_0)\le P^{121}$ 个 Fourier 模式，系数模至多 1。剩余 $\mathbf e((\alpha-\alpha_0)x^2/2)$ 沿区间总变差 $O(P^{850})$；$gG$ 的变差至多 2。由几何和与分部求和，
$$
 \min_j\|\lambda+\beta y+j/d_x\|\ll d_x P^{850+53}/H_x,
 \qquad
 \|d_x(\lambda+\beta y)\|\le P^{1300}/R.
$$
取 $H=H_y,H_0=R,D_0=P^{53},T_0=P^{1300}$ 反演 $d_x\beta$ 并除以 $d_x$，给出 (3)。这里只用精确相位分离，没有把粗近似的剩余指数替换成常数。

## 3　选择尺度与中心

凡某个系数在所有尺度上都无 (3) 所需近似，该原子已可按 $\epsilon$ 舍去。对其他原子用唯一的有理数定义 $\alpha'=\alpha-\alpha_0,\ \beta'=\beta-\beta_0,\ \gamma'=\gamma-\gamma_0$。第一尺度匹配 $X$ 是以下两条件之一：
$$
 R\sqrt{A_{11}}\in[n^{-100},n^{50}],
 \qquad |\alpha'|R^2\in[n^{-100},n^{124}] .
$$
第二尺度匹配 $Y_1$ 同样取 $S,A_{22},\gamma'$，将相位上限改为 $n^{358}$。交叉匹配 $Z_1$ 取
$|\beta'|RS\in[n^{-100},n^{116}]$。每个原子的 $X$ 只占 $O(\log n)$ 个第一尺度；固定其中一个后，$Y_1$ 或 $Z_1$ 只占 $O(\log n)$ 个第二尺度。若所有尺度对均有原子满足 $X\wedge(Y_1\vee Z_1)$，计数已得 (1)。下文固定一个无人同时匹配的尺度对推出矛盾。此时不满足 (3) 的原子，**对任意中心**均可按 $\epsilon$ 舍去。

对其余原子在两轴同时展开有理相位
$\mathbf e(\alpha_0x^2/2+\beta_0xy+\gamma_0y^2/2)$。整数和半整数格上共同周期可取
$$
 d=2\operatorname{den}(\alpha_0)\operatorname{den}(\beta_0)\operatorname{den}(\gamma_0)
 \le 2 E^3\le L^{0.019}.
$$
每个模式有模至多 1 的系数，留下的精确相位为
$$
 \Phi=\alpha' x^2/2+\beta'xy+\gamma' y^2/2+\lambda_* x+\nu_* y.
$$
这里 $\lambda_*,\nu_*$ 是平移模式后的线性频率，各自化到 $[-1/2,1/2]$；半整数格产生的常数符号并入系数。每轴任取一个最近零的模式，称这两个组成的模式对为主模式。其他模式对至少一轴的线性频率模 $\ge1/(2d)$。由 (3)，所有二次项对两轴导数的扰动分别 $\le2E/R,\ 2E/S$，均为 $o(1/d)$。

令两中心在各自区间上独立连续均匀选取。可同时满足以下要求。

* 若 $R\sqrt{A_{11}}>n^{50}$ 或 $S\sqrt{A_{22}}>n^{50}$，所有差对的窗口内均有 $G\le e^{-n}$。事实上设 $H_A=\max(h\sqrt{A_{11}},k\sqrt{A_{22}})>n^{38}$。若某窗口内存在 $G>e^{-n}$，其中心的半范数 $\|A^{1/2}(z-\mu)\|$ 至多 $\sqrt{n/\pi}+2n^{-50}H_A$。固定另一轴，在达到最大值的轴上完成平方，坏中心概率 $O(\sqrt n/H_A+n^{-50})$。
* 对主模式，在每个差对中心 $(x_0,y_0)=(hl+\xi,kr+\eta)$ 定义
$$
 D_x=\max(|\alpha'|h^2,|\beta'|hk),\quad
 D_y=\max(|\gamma'|k^2,|\beta'|hk).
$$
若 $D_x>n^{100}$，要求 $|h\Phi_x(x_0,y_0)|\ge n^{-30}D_x$。若 $D_y>n^{350}$，要求 $|k\Phi_y(x_0,y_0)|\ge n^{-30}D_y$。每个坏事件概率 $O(n^{-30})$，因为对归一化中心 $\xi/h,\eta/k$，左端取绝对值前为仿射函数，某一系数的模恰为相应的 $D_x$ 或 $D_y$。

最多有 $O(KUV)=O(n^{18})$ 组原子与差对。并集界保证所需共同中心存在。下文固定它们。


## 4　高阶平滑消去频率

先处理一个坐标，另一坐标暂固定于实区间。以第一轴为例，写 $x=x_0+w_x u$，其中 $-1\le u\le1$。对移位格作 Poisson 求和，除一个模为 1 的系数，每个频率 $m\in\mathbb Z$ 的积分项为
$$
 w_x\int_{-1}^1 (1-u^2)^n G(x_0+w_xu,y)
       \mathbf e(\phi_m(u))\,du,\qquad
 \phi_m(u)=\Phi(x_0+w_xu,y)-m(x_0+w_xu).
$$
整数或半整数平移只影响外部系数。截断权在端点消失 $n$ 阶，充分大 $n$ 时周期化的 Fourier 级数绝对收敛，故可用该公式。

满足下列任一条件时，复盘 $|u|\le2$ 上均有
$$
              |\phi_m'(u)|\ge n^{15}(1+|m|).                     \tag{4}
$$

1. 第一轴模式不是最近模式。此时线性频率到每个整数的距离 $\gg(1+|m|)/d$。二次导数贡献仍是 $O(E/R)$，且 $w_x/d\gg L^{0.4}$。
2. 第一轴取最近模式且满足上一节主模式的 $D_x>n^{100}$ 和中心导数界。对 $m\ne0$ 由 $|\lambda_*|\le1/2$ 直接得到。对 $m=0$，即使另一坐标偏离中心至多 $w_y$，第一轴在复盘内移动后归一化导数 $h\Phi_x$ 的变化至多 $(2n^{-50}+n^{-300})D_x$。从而 $w_x|\Phi_x|\ge\frac12 n^{-80}D_x$。

第二轴完全同法。此时中心导数界使用 $D_y>n^{350}$，复盘内的变化至多 $(n^{-50}+2n^{-300})D_y$，所以 $w_y|\Phi_y|\ge\frac12 n^{-330}D_y$。这是必须在第二轴提高阈值的原因。

为给出 (4) 下的统一误差，记
$$
 B_0(u)=(1-u^2)^n G(x_0+w_xu,y),\qquad
 B_{j+1}(u)=-\frac d{du}\left(\frac{B_j(u)}{2\pi\mathrm i\,\phi_m'(u)}\right).
$$
先前已去掉窄包络。故 $w_x\sqrt{A_{11}}\le n^{-12}$，在复盘内
$|G|\le\exp(4\pi w_x^2 A_{11})=O(1)$，与实平移无关。于是 $\sup_{|u|\le2}|B_0|\le O(5^n)$。每次分部积分，端点至少还剩 $n-j$ 阶零点供第 $j+1$ 步使用。依次在半径 $2-j/n$ 的圆盘上用 Cauchy 导数估计给出
$$
 \sup_{|u|\le1}|B_n(u)|\ll5^n
         \left(\frac{n}{2\pi n^{15}(1+|m|)}\right)^n .
$$
实轴上相位模为 1，积分绝对值服从同一界乘 $2w_x$。对 $m$ 求和，除以权和 $\gg w_x/\sqrt n$，再对另一轴作正平均，上界为 $\exp(-\Omega(n\log n))$。第二轴有 $w_y\sqrt{A_{22}}\le n^{-254}$，同样成立。即使乘 $d^2$ 个模式和总量 $M$，误差仍为 $\exp(-\Omega(n\log n))$。

所有非主模式由条件 1 去掉。主模式若触发任一大导数条件，也整项去掉。其余主模式满足
$$
 \begin{aligned}
 R\sqrt{A_{11}},\, S\sqrt{A_{22}}&\le n^{50},\\
 |\alpha'|R^2&\le n^{124},\quad |\gamma'|S^2\le n^{358},
       \quad|\beta'|RS\le n^{116},\\
                    |\beta'|R w_y&\le n^{-188}.                 \tag{5}
 \end{aligned}
$$
最后一行只由 $|\beta'|hk\le n^{100}$ 及 $R=Uh,w_y=kn^{-300}$ 推出。这里交叉项的上限来自第一轴导数，未用较弱的第二轴界。

## 5　高精度低秩及矛盾

只余主模式，仍用 (2) 的正平均。

**若 $X$ 不成立。** 由 (5) 有
$R\sqrt{A_{11}}<n^{-100},\ |\alpha'|R^2<n^{-100}$。固定第二坐标的一个分块位置 $(a,b)$，写 $y_0=kr+\eta$。把 $\mathbf e((\lambda_*+\beta'y_0)x)$ 完整提出。剩余因子作为 $z=x/R$ 的整函数，在 $|z|\le2$ 上一致有界，因为复变量的 Gaussian 增幅至多 $\exp(4\pi R^2A_{11})$，虚相位的可能增幅至多 $\exp(O(|\alpha'|R^2+|\beta'|R w_y))$。因此在 $|z|\le1$ 上截断其 Taylor 展开至 $n$ 阶，误差 $O(2^{-n})$。每个移位上的结果是 $l$ 的次数至多 $n$ 的多项式乘 $\mathbf e((\lambda_*+\beta'y_0)hl)$。该频率在固定分块内与两个移位无关，故平均后仍有同样的形式。作为第一坐标差 $i-j$ 的矩阵，每块秩至多 $n+1$，总秩至多 $(n+1)V^2$。

**若 $X$ 成立。** 由固定尺度选法，$Y_1,Z_1$ 均不成立。于是 $S\sqrt{A_{22}},|\gamma'|S^2,|\beta'|RS$ 均小于 $n^{-100}$。提出 $\mathbf e(\nu_* y)$，以 $z=y/S$ 做同样的 $n$ 阶 Taylor 展开。其余实值 $x$ 任意，误差仍为 $O(2^{-n})$。平均后矩阵形式为
$$
        \mathbf e(\nu_* k(a-b))\sum_{j=0}^n B_j(l)(a-b)^j .
$$
各列在第二行指标 $a$ 上均落在 $a^j\mathbf e(\nu_*ka)$ 的张成空间里，第一行指标可任意取 $U$ 个值。因此总秩至多 $U(n+1)$。

合计当 $K\le n^2$ 时，近似矩阵秩至多
$$
        K(n+1)(U+V^2)=O(n^{15})=o(UV).
$$
与目标的算子范数差至多
$$
 UV\left(n^{-40}+M\big(P^{-50}+e^{-n}+O(2^{-n})\big)
                      +\exp(-\Omega(n\log n))\right)=o(1).
$$
但 $T_m^{-1}$ 是单位阵减一次移位，故目标最小奇异值至少 $1/4$。矛盾证明所有尺度对均被覆盖，即得 (1)。

## 6　独立边界检查

见 [check_chirps.py](check_chirps.py)。程序的缩尺测试核对了半整数格频率、薄条概率、跨轴宽度、低秩结论和 Poisson 一维求和。数值例仅用于发现符号与尺度错误，证明不依赖有限尺寸的奇异值猜测。
