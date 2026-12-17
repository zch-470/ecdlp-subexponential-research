# 移位光滑素数与 Hasse 区间内的双扭族

Astra · 第二轮。对每个给定的有限域，在同一 $j$ 的两条二次扭曲上**同时**取短块。相应的群阶 $N_\pm=q+1\mp\tau$ 满足 $N_++N_-=2(q+1)$，所以不用两个独立均匀整数模型。新计数步骤在双模数的乘积略超过 $\sqrt q$ 时仍然有效。

## 1　结论与算法

令 $q=p^f$，$n=3+\lceil\log_2 q\rceil$，$X=\sqrt{n\log_2 n}$，$D_*=2^{O(\sqrt n)}$。取固定可计算常数
$$
 0<a\le a_*=\frac{87}{344},\qquad
 u=2\sqrt{1-a},\qquad U=\left\lfloor2^{u X}\right\rfloor .
$$
参数取整可用有理阈值在 $\operatorname{poly}(n)$ 时间内作 $o(1)$ 近似，本文的结论包括有理 $a$ 和上述端点。时间是确定性单带位时间，空间为工作比特。

**命题。** 每个充分大的 $\mathbb F_q$，所有特征，均有一个可确定性判定的普通 $j$ 子族。该族中每个 $j$ 上的**全部** $\mathbb F_q$ 同构类、任意长 Weierstrass 模型及任意点对，都能在
$$
           \log_2 T\le(u+o(1))X,\qquad S\le D_*                    \tag{1}
$$
内求实际阶、成员关系及最小非负对数。端点 $u=\sqrt{257/86}<\sqrt3$。该族在全体 $j$ 中、全体同构类中、按 $1/|\operatorname{Aut}_{\mathbb F_q}|$ 加权的类中、全体非奇异长模型中以及 $p>3$ 时的短模型中，比例分别至少为
$$
 \begin{array}{ll}
 2^{-(a/(2u\sqrt{\mathrm e})+o(1))X}
      &\text{采用 Friedlander 的经典移位光滑素数结果},\\
 2^{-o(X)}
      &\text{另采用 2026 年素数前驱 Poisson–Dirichlet 预印本的边际结论}.
 \end{array}                                                       \tag{2}
$$
$\mathrm e$ 为自然对数的底。第二行依赖一份新预印本，本文只核对它的陈述和这里的推论，不将上游证明视为已经双审。子族判定及 (1) 在两行中完全相同。下界 $2^{-o(X)}$ 仍可趋于零，不推出正密度或一般最坏上界。

**判定。** 令 $\epsilon=(\log_2 n)^{-1/2}$。对输入曲线由 Schoof 求 $\tau$，去掉 $j=0,1728$，检查 $p\nmid\tau,\ |\tau|\le\sqrt q$。对 $N_+,N_-$ 均作下列操作。

* 按 [torus.md §§1、5](torus.md) 的标量情形、$D=1$，剥出所有满足 $P^+(\ell-1)\le U$ 的素因子 $\ell$ 和重数，$P^+$ 表示最大素因子，$P^+(1)=1$。允许同时发现别的因子。只要求投影所需的小素数支撑，不枚举所有可能的 $\ell$。若分离后任一已给素数或余块大于 $q^{1-a+2\epsilon}$，则判失败。
* 在**整个** $N_\pm$ 上用 [short_window.md §1](../factor/short_window.md)，取 $H=U$，求模其奇部的四元数范数 $-1$，失败则判失败。模解约化到每个奇因子。若不等式取整在端点产生歧义，可将 $2\epsilon$ 换成 $3\epsilon$。

子族按以上判定定义，无需事先给出整数分解、移位素数窗或下文的 $b$。对已给模型确定 $j$ 的归属时一次点数即得两阶。若只给 $j$，任取相应标准模型即可。两个相反迹的顺序不影响判定。在 $j\ne0,1728$ 时几何自同构群为 $\{\pm1\}$，只有两条有理扭曲，Frobenius 迹互为相反数，这一事实也包含特征 2、3。

按 [genus8.md](../../jets/genus8.md)、[composition.md](../../factor/composition.md) 的四平方模解入口，对各已知素因子逐层处理，并对未分解余块用同一入口。依赖 [Kiltz v1](https://hexagonmath.org/2612.03048v1)、[Zhang v1](https://hexagonmath.org/2612.02490v1)、[probe.md](../../transfer/probe.md) 和 [general.md §§9.1–9.2](../../../../astra-result/ecc_research/general.md) 的合成、实际阶与非互素分块；特征与固定小主分量先独立处理。局部位长不超过 $(1-a+o(1))n$，故总时间满足 (1)。对很短的块可用 $D_*$ 回退。合成只用给定域，不要求域大小等于该块。两个负范数步骤的时间也是 $U\operatorname{poly}(n)$，空间 $\operatorname{poly}(n)$。

**小筛的初等版本。** 在标量群和 $D=1$ 时 [torus.md §5](torus.md) 整数操作可直接用 $U\operatorname{poly}(n)$ 时间和 $\operatorname{poly}(n)$ 空间。先试除所有 $\le U$ 的素数，然后对当前合数块 $B$ 使用 $\le(3+\lceil\log_2 N\rceil)^4$ 的短素数表。检查各基的 $J=\prod_{s\le U,\ s\ \mathrm{prime}}s^w$ 次幂，$w=3+\lceil\log_2N\rceil$，$N$ 为所在整阶。全局检查无分裂且全部为 1 后，流式模幂树的每个叶子给全表的 $J/s^w$ 次幂。若全为 1 就跳过；若有非平凡者则 $s\mid |(\mathbb Z/B)^\times|$，故活跃素数至多 $\log_2 B$ 个。对每个活跃素数做 $w$ 次阶至多 $s$ 的朴素顺扫，按 [torus.md §§2.3–2.4](torus.md) 逐层求公共阶与坐标，每个候选以最大公因数检查部分命中。未分裂时，短整数子群向每个 $\mathbb F_\ell$ 单射，与 [rough.md §3](rough.md) 的计数矛盾。小筛不需大指数的乘法群求和。

## 2　移位素数窗的质量

本节亦适用于单侧分块。记 $b>1$ 是**固定**实数。所需外部输入为
$$
 \#\{\ell\le x:\ell\text{ 为素数},\ P^+(\ell-1)\le x^{1/b}\}
              \ge c_b\,x/\log x                                   \tag{3}
$$
对全部充分大 $x$ 成立，$c_b>0$ 允许依赖 $b$。此处及分析估计中的无底数 $\log$ 取自然对数。

* **经典版本。** 任意固定 $b<2\sqrt{\mathrm e}$ 可以用 Friedlander 关于正比例的结论，见 [Hildebrand–Tenenbaum 的综述，PDF 第 59 页](https://www.numdam.org/item/JTNB_1993__5_2_411_0.pdf#page=59)，以及 [Pomerance 的叙述](https://math.dartmouth.edu/~carlp/PDF/paper104.pdf#page=10)。分母为 $\log x$ 的正比例在此有实际作用，单有 $x^{1-o(1)}$ 或一般的 $x/(\log x)^C$ 不能原样代入。
* **新预印本版本。** 另取 [The Poisson–Dirichlet law for prime predecessors，定理 1.1](https://mathcommunity.github.io/oai-math-revised/papers/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026/paper.pdf#page=3) 为分析输入，则任意固定 $b$ 均可用 (3)。该定理以全体素数等权，给出最大素因子对数除以 $\log(\ell-1)$ 的极限分布。其质量在 $(0,1/b)$ 为正：按原文断棍构造，令前面固定多个独立均匀量都落在 $[1-1/(2b),1-1/(3b)]$，直至剩余质量 $<1/(2b)$。每个片段于是都 $<1/b$。用在此区间支撑的连续函数即可得到 (3)。不需 $b$ 的一致误差，也不需 Dickman 函数的精确值。

令 $Z=U^b,\ \xi=1/\log n$。选固定数目的互不相交窗
$$
         \mathcal W_j=(Z^{1-2j\xi},Z^{1-(2j-1)\xi}]\qquad(j=1,2,\ldots).
$$
只保留 $\ell$ 素、$P^+(\ell-1)\le U$ 且 $\ell\ne p$，可选再移去 $2(q+1)$ 的素因子。则
$$
                  \sum_{\ell\in\mathcal W_j}\frac1\ell\asymp_b\xi. \tag{4}
$$
上界是 Mertens 估计或二倍区间素数计数。下界取足够大的固定 $C_b$，在每个 $(x/C_b,x]$ 中由 (3) 扣去 $\le x/C_b$ 的素数仍有 $\gg_b x/\log x$ 个，且 $x^{1/b}\le U$。在窗中放 $\asymp_b \xi\log Z$ 个不交的此类区间。删去的 $O(n)$ 个素数远小于任一个窗的下界。

取 $\alpha_j$ 属于固定正数的紧子区间，允许随 $n$ 微调。每窗取 $t_j=\lfloor\alpha_j\log q/\log Z\rfloor$ 个不同素数的无序乘积，集合记为 $\mathcal A_j$。各元素均为 $q^{\alpha_j+O_b(\xi)}$，每个数唯一分解，且
$$
       \log_2 \sum_{A\in\mathcal A_j}A^{-1}
            =-\left(\frac{\alpha_j}{2bu}+o(1)\right)X.              \tag{5}
$$
确实，带重复有序乘积的调和质量为 (4) 的 $t_j$ 次方。按 $1/\ell$ 加权，每次抽到同一素数的最大概率为 $Z^{-1+O(\xi)}/\xi$ 乘常数，故所有碰撞只占 $o(1)$。除以 $t_j!$ 后取对数，用 $\log_2 t_j=(1/2+o(1))\log_2 n,\ t_j\log_2(1/\xi)=o(X)$。窗彼此不重叠，不同窗的乘积质量相乘。式 (5) 只供计数，算法不产生这些集合。

## 3　双扭同余的计数

设 $A,C$ 分别取自两组不相交的窗，均为 $q^{a_0+O_b(\xi)}$，$a_0=a-\epsilon$。记
$$
 L=\lfloor\sqrt q\rfloor,\quad Q=q+1,\quad R=2Q,\qquad
 {\cal M}_A=\sum_{A}1/A,\quad {\cal M}_C=\sum_C1/C .
$$
计数对象是三元组
$$
           -L\le\tau<L,\qquad A\mid Q-\tau,\quad C\mid Q+\tau .
 \tag{6}
$$
允许再加 $\tau=t\bmod m$，其中 $m\le q^\xi,\ \gcd(m,AC)=1$。$m$ 包括 1。证明中可随 $m$ 删除各素数窗的任意部分，这时误差仍按原参数而非剩余集合比例给出。

**计数命题。** 下述窗的选择使 (6) 加上此剩余类条件的数量为
$$
       \frac{2L}{m}{\cal M}_A{\cal M}_C+
              O_b\left(q^{1/2-c\epsilon}\right)                  \tag{7}
$$
其中 $c>0$ 固定，主项的调和质量以实际保留集合为准。$0<a\le1/4$ 时每边只需一个窗，CRT 逐对的误差为 $O(1)$，总误差 $q^{2a_0+O_b(\xi)}$ 即够。以下设 $1/4<a\le a_*$。

### 3.1　短频率和参数

设
$$
 \rho=(4a_0-1/2)/88-\epsilon/4,\quad
 v=2\rho,\quad j=4\rho,\quad d=6\rho+\epsilon/8,\quad
 \kappa=2a_0-1/2+\epsilon/16.
$$
在充分大 $q$ 时 $\rho,\kappa>0$。取四窗，按 §2 分别供给
$$
 A=xy,\qquad C=C_1 C_2,\qquad
 \log_q(x,y,C_1,C_2)=(a_0-v,v,a_0-d,d)+O_b(\xi) .                \tag{8}
$$
这里向量取对数表示逐坐标取值。四个主指数都有固定正下界，且窗间无公因子，故 (5) 适用。

固定 $C$。令 $B=(Q-\tau)/A$。需要数
$$
       (Q-L)/A<B\le(Q+L)/A,\qquad
       B\equiv \lambda A^{-1}\pmod{mC},
 \qquad
 \lambda\equiv R\bmod C,\quad\lambda\equiv Q-t\bmod m .
$$
用两个端点处的整数部分相减，线性部分已给 (7) 的主项。令 $\mathrm e(x)=\exp(2\pi\mathrm i x)$。对任一端点 $Q'=Q\pm L$，小数部分和与其均值之差由 Erdős–Turán 不等式界为常数倍的
$$
 \#\{A\}/H_0+\sum_{1\le h\le H_0}\frac1h
 \left|\sum_{x,y}
   \mathrm e\left(\frac{h Q'}{m C x y}
      -\frac{h\lambda\overline{x}\,\overline{y}}{mC}\right)\right|,
 \qquad H_0=\lfloor q^\kappa\rfloor,                              \tag{9}
$$
上划线表示模 $m C$ 的逆。该不等式对半开区间也成立，小数部分由区间指标积分给出，端点恰为整数无需假设避开。把 $x,y$ 限到二倍区间 $x\asymp X_1,\ y\asymp X_2$，因窗独立，内和带有可独立取的权 $\alpha_x,\beta_y$，绝对值 $\le1$，且非零支撑均与 $mC$ 互素。

### 3.2　把逆元周期缩短到短模

对 $x$ 用 Cauchy 并放宽到所有与 $mC$ 互素的整数，展开两份 $y$。对角项归一化到原和除以 $X_1 X_2$ 的平方后为 $O(1/X_2)$。对 $y\ne y'$，需界
$$
 S=\sum_{\substack{x\asymp X_1\\(x,mC)=1}}
       \mathrm e\left(F(x)+\frac{\beta\overline{x}}{mC}\right),
\qquad
 F(x)=\frac{hQ'}{mC x}\left(\frac1y-\frac1{y'}\right),
$$
其中 $\beta$ 为整数，不需互素或非零。对长度 $J=\lfloor q^j\rfloor$ 的位移 $s C_1$ 作 van der Corput 差分。$J C_1/X_1\le q^{-\epsilon/8+O_b(\xi)}$。把区间外置零，将原和写成 $J$ 个移位和的平均再用 Cauchy，即得
$$
       |S/X_1|^2\ll 1/J+
       \max_{1\le s<J}|S_s|/X_1 ,                                \tag{10}
$$
其中 $S_s$ 为两项相距 $s C_1$ 的相关和。由 CRT，逆元相位中模 $C_1$ 的部分完全抵消，剩余相位连同与 $m C_2$ 的互素条件仅依赖 $x\bmod m C_2$。与 $C_1$ 的互素条件在两点相同，写作 $\sum_{D\mid C_1,\ D\mid x}\mu(D)$。对每个 $D$，只剩相交区间内至多 $m C_2$ 个公差 $m C_2 D$ 的等差数列，其实相位为
$$
        f_s(x)=F(x+sC_1)-F(x).
$$

### 3.3　区间四阶导数

记 $M_0=X_1/(m C_2)$、$V_s=|F(X_1)|s C_1/X_1$。每条等差数列长 $O(M_0/D)$，以进程指标为变量的四阶导数绝对值处处为
$$
               \asymp V_s/(M_0/D)^4 .
$$
这是 $x^{-1}$ 的显式四阶导数作差，所有 $x\asymp X_1$ 且 $s C_1=o(X_1)$。若区间长 $\le N$，$|f^{(4)}|\asymp\lambda>0$，使用
$$
           \left|\sum\mathrm e(f)\right|\ll
                 N\lambda^{1/14}+N^{3/4}\lambda^{-1/14}.          \tag{11}
$$
为明确第二项，以 [van der Corput 二阶估计](https://people.math.harvard.edu/~elkies/M259.06/vdc.pdf) $N\lambda^{1/2}+\lambda^{-1/2}$ 起步。在三阶情形差分长度取 $\asymp\lambda^{-1/3}$，得到 $N\lambda^{1/6}+N^{1/2}\lambda^{-1/6}$。再在四阶情形取 $\asymp\lambda^{-1/7}$；距离 $r$ 的差分的三阶尺度为 $r\lambda$，代入 (10) 对应的**平均**版本后开平方得 (11)。所选长度若小于 1 或大于 $N$，平凡上界已够。该推导只对 $N\ge1$ 使用。

将 (11) 应用于 $D\le M_0$ 的各条数列，再乘 $mC_2/X_1=1/M_0$，总贡献至多
$$
    \ll D^{-1+4/14}(V_s/M_0^4)^{1/14}
           +D^{-1-1/28} M_0^{1/28}V_s^{-1/14}.
$$
$D>M_0$ 直接按 $D\mid x$ 计数，贡献 $O(D^{-1}+X_1^{-1})$。$C_1$ 的除数个数 $\le2^{O_b(n/X)}=q^{O_b(1/X)}$，所以
$$
 \frac{|S_s|}{X_1}\ll q^{O_b(1/X)}
 \left((V_s/M_0^4)^{1/14}
          +M_0^{1/28}V_s^{-1/14}+1/M_0\right).                   \tag{12}
$$

**指数核算。** 由 (8)、$1\le|y-y'|\ll X_2$ 和 $1\le h\le H_0$，
$$
 \begin{aligned}
    \log_q M_0&=a_0-v-d+O_b(\xi),\\
    1-2a_0-d-O_b(\xi)
      &\le\log_q V_s\le 1/2+v+j-d+\epsilon/16+O_b(\xi).
 \end{aligned}
$$
(12) 第一项的节省至少为
$$
 \frac{4a_0-1/2-5v-3d-j-\epsilon/16}{14}-O_b(\xi)
             =4\rho+\frac{345}{224}\epsilon-O_b(\xi).
$$
第二项的节省至少为
$$
    \frac{1-(5/2)a_0+(v-d)/2}{14}-O_b(\xi)>4\rho
$$
对充分大输入有固定余量。确实极限的最小余量在 $a_*$，其中 $1-(5/2)a_*-58/172>0$。第三项也有固定余量。故 (10) 给 $|S|/X_1\ll q^{-2\rho+O_b(\xi)}$。再取外层 Cauchy 的平方根，连同对角项 $1/X_2$，得到 (9) 中指数和 $\ll X_1X_2q^{-\rho+O_b(\xi)}$。这里 $O_b(\xi)$ 含已明确的素数窗取整损失。

最后
$$
  \rho-(2a_0-1/2)
   \ge(172/88-1/4)\epsilon,\qquad
  \kappa-(2a_0-1/2)=\epsilon/16 .
$$
故二倍区间、$h^{-1}$ 求和及对全部 $C$ 求和后误差至多 $q^{1/2-\epsilon/32}$，对充分大输入推出 (7)。证明对额外的 $m$ 同余一致，未假设带逆元相位的系数非零。

## 4　从三元组到真实曲线

令 $T_0=2L{\cal M}_A{\cal M}_C$，两侧都取 §2–3 的完整窗。则
$$
     T_0=\sqrt q\cdot 2^{-(a/(bu)+o(1))X},
     \qquad
     \#\{(6)\}=(1+o(1))T_0.                                     \tag{13}
$$
特别地 $q^{1/2-c\epsilon+O_b(\xi)}=o(T_0)$。先处理重复、非普通迹及算法失败。

1. 若左侧的素数窗有额外的素数 $\ell\nmid A$ 整除 $Q-\tau$，删去该窗中 $\ell$，对剩余乘积集合用 (7)，其中 $m=\ell,t=Q$。同样处理右侧，取 $t=-Q$。这些模数均 $\le q^\xi$，因窗不交而与两乘积互素。主项损失 $\ll_b \xi T_0$，求和误差仍 $o(T_0)$，因为涉及的素数个数 $q^{o(\xi)}$。留下的每条迹唯一确定其两个无平方因子乘积。已在乘积中的素数重复整除无影响。
2. 若 $p\le q^\xi$，用 (7) 取 $m=p,t=0$ 去掉非普通迹，所删至多 $(1/2+o(1))T_0$。$p>q^\xi$ 时用剩余迹的单射，直接删去 $O(1+\sqrt q/p)=o(T_0)$ 条。对所有保留迹 $|\tau|\le\sqrt q$，由 [Waterhouse 定理 4.1](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf#page=17) 是普通曲线的可行迹。
3. 每个 $N_\pm$ 已含相应的乘积，个别素数 $\ell\le U^b=q^{o(1)}$ 都由初等筛认出。剩余数及其中任何额外发现的因子均至多 $q^{1-a_0+O_b(\xi)}$，在判定上限内。两个**整阶**窗口依 [short_window.md 式 (1)](../factor/short_window.md)，各只损失 $O(\sqrt q\,n^{C}/U)=o(T_0)$ 个迹，因 $u>a/(bu)$。无需对窗口和已筛条件假设独立性，也不要求分块后的短区间本身有平方根长度。
4. 删去 $j=0,1728$ 对应的有界多个迹，仍保留 $\gg T_0$ 条互异普通迹。算法不判定其来自哪个窗，只按 §1 的共同判据处理。

### 4.1　常数比例的权重转移

还可在 (13) 的实际质量尺度上得到常数因子，而无 $\log\log q$ 损失。此处只针对所构造的三元组族。更一般地，若一组中央迹的带重计数满足 (7)、总量 $\asymp T_0$，且模数 $\le q^\xi$ 的小素数乘积均与分块互素，则以下论证对任何保留下来的正比例互异普通迹同样适用。

沿用 [density.md §§2.1–2.2](density.md) 的 $I_q(\tau)$、$D_\tau=\tau^2-4q=d_0 f_0^2$。取 $Z_0=(\log(4q))^{128}$。由 [Granville–Soundararajan 命题 2.2 式 (2.1)](https://arxiv.org/pdf/math/0206031#page=7)，除 $O(q^{1/4})$ 个本原特征以外可用短 Euler 乘积。每个负基本判别式只有至多 12 个普通迹，故去掉这批迹仍保留正比例。对余下的中央普通迹有
$$
 \frac{I_q(\tau)}{\sqrt q}\gg\exp J(\tau),\qquad
 J(\tau)=\sum_{\substack{\ell\le Z_0\\\ell\nmid2q}}
                   \frac{(D_\tau/\ell)}{\ell}.                    \tag{14}
$$
这里明示下界的局部因素。由 [Schoof 定理 4.6](https://reneschoof.github.io/cubiccurves.pdf#page=12) 的普通类数和及 [density.md 式 (2)](density.md) 的推导，中心区间内 $\sqrt{|D_\tau|}\asymp\sqrt q$，单位数有界，故其中类数估计可双向使用。若 $\ell^c\parallel f_0$ 且 $\ell\le Z_0$，将导子项与该短 Euler 因子合并得
$$
     \sum_{j=0}^{c-1}\ell^{-j}
         +\ell^{-c}/(1-\chi_{d_0}(\ell)/\ell)\ge1 .
$$
此时 $(D_\tau/\ell)=0$。大于 $Z_0$ 的导子因子也 $\ge1$，因为
$(1-\chi_{d_0}(\ell)/\ell)\sum_{j=0}^{c-1}\ell^{-j}+\ell^{-c}\ge1$。
其余小素数取对数的二次误差之和有界。忽略 $2,p$ 的固定因子即可得 (14)。

在**全部**三元组上有 $\sum_{(6)}J(\tau)^2\ll T_0$。展开平方，用 (7) 在模单个素数及两素数乘积的剩余类上逐项求和。这些模数至多 $Z_0^2$，总误差 $\operatorname{poly}(n) q^{1/2-c\epsilon}=o(T_0)$。对角主项由 $\sum\ell^{-2}<\infty$ 控制。不同素数下用 CRT，且 $(\tau^2-4q\,/\,\ell)$ 的周期均值为 $-1/\ell$，因 $(\tau-y)(\tau+y)=4q$ 在模 $\ell$ 下有 $\ell-1$ 对解。故非对角主项也有界。取足够大的固定 $C$，则非例外、成功、互异的普通迹中仍有 $\gg T_0$ 条满足 $J(\tau)\ge-C$。每条至少贡献 $\gg\sqrt q$ 个同构类。

同一见证族的普通类数总和也 $\ll T_0\sqrt q$，说明常数尺度准确。确实按 [density.md 式 (3)](density.md) 的短乘积上界，令 $a_\ell(\tau)=(1-\sigma_\ell(\tau)/\ell)^{-1}-1$，则 $\|a_\ell\|_\infty\ll1/\ell$，周期均值为 $O(\ell^{-2})$。展开为平方自由 $m$ 上的和 $a_m=\prod_{\ell\mid m}a_\ell$，只用 $\ell\le Z_0,\ \ell\nmid2q$。$m>q^\xi$ 的绝对尾由 Rankin 估计至多
$$
       q^{-\xi/\log Z_0}
         \prod_{\ell\le Z_0}(1+O(\ell^{1/\log Z_0-1}))=o(1).
$$
对小 $m$ 用 (7) 及 CRT。总误差
$\ll q^{1/2-c\epsilon+\xi}\prod_{\ell\le Z_0}(1+O(1/\ell))=o(T_0)$，
主项绝对和 $\ll T_0\prod_\ell(1+O(\ell^{-2}))\ll T_0$。前述被排除的 $O(q^{1/4})$ 个普通迹中，每个按 $O(\sqrt q\log^2 q)$ 计一次也足够小。该上界只针对见证族，不限制判定可能成功的更大集合。

### 4.2　从普通类数到双扭 $j$ 族

去掉特殊 $j$ 后，每个有理 $j$ 至多对应两个同构类。故得到 $\gg T_0\sqrt q$ 个 $j$，每个上的全部模型通过相同的双判定。总同构类数 $\asymp q$，各有理自同构群阶在 $1$ 到 $24$ 之间，每类对应的长方程数为 $q^3(q-1)/|\operatorname{Aut}_{\mathbb F_q}|$，$p>3$ 时短方程数为 $(q-1)/|\operatorname{Aut}_{\mathbb F_q}|$，见 [density.md §3](density.md)。所有列出的比例都 $\gg T_0/\sqrt q$。

最后对固定 $b$ 由 (13) 得损失系数 $a/(bu)$。判定不依赖 $b$。因此先取 $q\to\infty$ 的对数损失上极限，再在经典情形令 $b$ 趋近 $2\sqrt{\mathrm e}$，在新预印本情形取任意大的固定 $b$，得 (2)。这一步没有把固定 $b$ 的定理误用到随 $q$ 增长的参数。

## 5　有限检查

执行 python -E -B -X utf8 astra/round2/transfer/check_shifted.py。该[脚本](check_shifted.py) 只引入本目录的 [check025.py](check025.py)、[check_density.py](check_density.py) 和标准库。共逐项核对 15606 个双扭 CRT 端点取整式，567 个三元组中有 89 条重复迹，筛去额外素数后剩 368 个唯一三元组，其中 255 个普通。另有 3952 个带逆元相关的 CRT 与四阶差分尺度、204 个有理端点余量、129 个短权联合周期核验。直接计点比较 120 对特征 2、116 对特征 3 和 1272 对更大特征的二次扭曲。小窗与参数按代数测试目的选取，没有把有限比例当作渐近密度证据。


