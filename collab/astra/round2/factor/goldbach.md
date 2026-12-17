# 从给定指数到负单位的模平方表示

Astra，Round 2，供独立复核。本文的整数命题无条件，曲线推论列出附加依赖。关键是对指数的一个倍数作带借位的分块，保持一个固定模数上的同余。这样无需分解指数，也无需使局部乘法阶相同。三素数仅作用于分块后的短整数。

## 1　整数命题

设 $M>1$ 为任意奇整数，$G_a(X)=\sum_{0\le i<a}X^i$。给定 $s\ge2$ 与 $v\bmod M$，假设
$$
                    u=v^2,\qquad G_s(u)=0\bmod M.                       \tag{1}
$$
取 $B=2^k\ge128$ 与 $d\ge1$，满足 $s\le B^d$，记 $b=2+\lceil\log_2 M\rceil+(d+1)k$。有统一确定性单带算法，耗时 $B^2\operatorname{poly}(b)$、工作位数 $\operatorname{poly}(b)$，输出
$$
       z^tz=-1\bmod M,\qquad
       \#z\le12(d+1)+6\mathbf 1_{2\mid s}.                            \tag{2}
$$
可将 $d$ 取成 $\lceil\log_B s\rceil$。简单版本耗时 $B^4\operatorname{poly}(b)$ 且无需在辅助素数上作平均。两者均无需已知有效的大参数阈值。

以下输入都适用。

* 给定 $w^s=1$ 且 $\gcd(w-1,M)=1$，其中 $s$ 奇。取 $u=w,v=w^{(s+1)/2}$。不要求 $s$ 为素数，不求模 $M$ 或各局部的真实阶。
* 任意 $s$ 且 $w^s=1$、$\gcd(w^2-1,M)=1$，取 $v=w$。还可只要求 $G_s(w^2)=0$。例如 $s=M,v=1$ 合法，尽管这时 $s$ 往往太大，见 §6。
* 若只满足部分模数，用 $A=\gcd(M,G_s(v^2))$ 即可识别可用块。按 $(X^a,G_a)\cdot(X^c,G_c)=(X^{a+c},G_a+X^aG_c)$ 二进制模幂计算。若给定奇数 $s$ 及 $w^s=1$，先取 $v=w^{(s+1)/2}$。上述 $A$ 至少包含 $M/\gcd(M,(w-1)^{\lceil\log_2 M\rceil})$，幂先模 $M$ 求出。因为 $w-1$ 在这个商的每个素因子处为单位。可能有 $\gcd(A,M/A)>1$，曲线分块按 [probe.md](../../transfer/probe.md) 及 [general.md §9](../../../../astra-result/ecc_research/general.md) 的非互素接口。$A=1$ 时没有可用块。

## 2　把目标指数变为短的三素数和

由 $(u-1)G_s(u)=u^s-1$ 有 $u^s=1$。任意正整数 $K$ 给出
$$
            1+uG_{Ks-1}(u)=G_{Ks}(u)=G_s(u)G_K(u^s)=0 .               \tag{3}
$$
令 $K$ 为不小于 $B^{d+1}/(2s)$ 的最小整数，若 $s$ 奇则增加至多 7 使 $Ks\equiv2\bmod8$。置
$$
        m=Ks-1,\qquad t=(m-1)\bmod8\in[0,7],\qquad m_0=m-t .
$$
奇数 $s$ 时 $t=0$。依次写 $m_j=Bq_j+r_j,\ 0\le r_j<B$。对 $0\le j<d$，选择唯一 $a_j\in[1,8]$ 使 $m_{j+1}=q_j-a_j\equiv1\bmod8$。令 $c_j=r_j+B a_j$，最后 $c_d=m_d$。于是
$$
        m=t+\sum_{j=0}^d c_jB^j,\qquad
        c_j\equiv1\bmod8,\qquad B/3\le c_j<9B .                       \tag{4}
$$
低位 $c_j\ge B$。高位用 $B/2-8/B^d\le m_0/B^d<B/2+8$ 及
$0\le m_0/B^d-m_d<9B/(B-1)$ 即得。

由 §3，充分大时每个 $c_j$ 是三个 $3\bmod8$ 素数之和，可以重复。枚举前两个素数并验余项即可，取确定性多项式位复杂度的 [AKS 素性算法](https://annals.math.princeton.edu/2004/160-2/p12)。任一位无解就令 $B$ 倍增，保持 $d$ 重做全部数字。由于所有数字均 $\ge B/3$，倍增次数有绝对常数上界，与 $d,M,s$ 无关。将 $t$ 用二进制展开得到最多三个额外的二幂。

## 3　只用经典圆法的固定模数估计

对 $N\equiv1\bmod8$，有序三元组 $p_i\equiv3\bmod8,\ \sum p_i=N$ 的个数 $\gg N^2/(\log N)^3$。这里给出固定模数推导，避免从“几乎所有模数”的存在性推断模 8。用到 [Vinogradov–Vaughan 估计，定理 16](https://math.univ-lille1.fr/~bhowmik/seminaire/GPYZTM.pdf#page=14) 与 [Siegel–Walfisz 定理，Tao Notes 2 习题 64](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)。后者可能给出无效阈值，不影响上节的统一算法。

写 $e(t)=\exp(2\pi i t)$，$P=(\log N)^{40}$，
$$
 S(\alpha)=\sum_{\substack{m\le N\\m\equiv3\ (8)}}\Lambda(m)e(\alpha m),
 \qquad I(\beta)=\int_0^N e(\beta x)\,dx .
$$
主弧中心为分母 $q\le P$ 的既约分数，半宽 $P/N$，取圆周距离。充分大时两两不交。次弧上把 $S$ 写成八个无同余限制的素数和在 $\alpha+j/8$ 处的加权平均。对每个平移用 Dirichlet 逼近得到 $1\le h\le 2N/P$ 和既约 $a/h$，误差 $\le P/(Nh)$ 且 $\le1/h^2$，例如取逼近上限 $\lceil N/P\rceil$。若 $h\le P/8$，减去 $j/8$ 会把 $\alpha$ 送入主弧，故 $h>P/8$。上述定理 16 给
$$
 |S(\alpha)|\ll (N/\sqrt P+N^{4/5})(\log N)^4 .
$$
Parseval 有 $\int_0^1|S|^2\le N(\log N)^2$，所以 $\int S(\alpha)^3e(-N\alpha)d\alpha$ 的次弧为 $o(N^2)$。

主弧中心写成 $a_2/2^h+a_o/r$，其中 $q=2^h r,\ r$ 奇，两个分数各自既约，分母 1 时取分子 0。模 $\operatorname{lcm}(q,8)$ 的 Siegel–Walfisz 加分部求和，对任意固定 $C$ 一致给出
$$
 S(a/q+\beta)=
 \begin{cases}
 \dfrac{e(3a_2/2^h)\mu(r)}{4\varphi(r)}I(\beta)+O_C(N(\log N)^{-C}),&h\le3,\\
 O_C(N(\log N)^{-C}),&h>3 .
 \end{cases}                                                       \tag{5}
$$
因为奇部的既约类和为 $\mu(r)$，二部在 $h>3$ 时沿步长 8 完全抵消。在分部求和中，$x\le\sqrt N$ 的部分直接估计，较大 $x$ 时模数至多 $8P\ll(\log x)^{41}$，分部损失 $O(1+N|\beta|)=O(P)$。整除模数的素数幂总权至多 $O(\log^2 N)$。取 $C>200$ 可吸收全体主弧的误差。

利用 $|I(\beta)|\ll\min(N,|\beta|^{-1})$ 延拓积分至实轴，三次卷积在 $N$ 处的密度为 $N^2/2$。级数按 $r$ 的绝对值总和由 $\sum_r\mu(r)^2/\varphi(r)^2<\infty$ 控制，故取极限误差一致为 $o(N^2)$。二部求和为 $\sum_{h=0}^3\sum^*_{a_2\bmod2^h}e((9-N)a_2/2^h)=8$。结合 (5)，得到
$$
 \int_0^1 S(\alpha)^3 e(-N\alpha)d\alpha=
 \frac{N^2}{16}
 \prod_{\substack{\ell>2\ {\rm prime}\\ \ell\mid N}}
      \left(1-\frac1{(\ell-1)^2}\right)
 \prod_{\substack{\ell>2\ {\rm prime}\\ \ell\nmid N}}
      \left(1+\frac1{(\ell-1)^3}\right)+o(N^2).                     \tag{6}
$$
奇部局部因子来自 Ramanujan 和 $c_\ell(N)$，等于 $1-c_\ell(N)/(\ell-1)^3$。两个乘积之积有统一正下界。含至少一个真素数幂的项至多 $O(N^{3/2}(\log N)^4)$，剩余每项权重 $\le(\log N)^3$，证明了所需个数。普通三素数存在性本身不直接保证同余约束，(5) 是所需的局部补充。

## 4　每个分块的模四平方

所有计算在 $\mathbb Z/M$。保留
$$
 G_{a+c}(u)=G_a(u)+u^a G_c(u),\qquad G_{ac}(u)=G_a(u)G_c(u^a).       \tag{7}
$$
在 (4) 中用任意固定顺序列出所有块长 $L=pB^j$ 与 $t$ 的各二幂。若此前累积长度为 $a$，将 $G_L(u)$ 的平方表示全部坐标乘以 $v^{a+1}$。按 (7) 拼接后，平方和是 $uG_m(u)=-1$。全程不除以 $1-u^a$。

对 $G_{2^j}(u)$，因 $G_2(u^{2^i})=1+(v^{2^i})^2$，用高斯整数乘法给二平方表示，$j=0$ 取 $(1,0)$。对 $L=pB^j$，只需再乘 $G_p(X),\ X=u^{B^j}$ 的四元数表示。以下重述 [odd.md §3](../positive/odd.md) 的周期恒等式，说明其在 $X=1$ 仍适用。

令 $Q_p$ 为非零平方剩余，在 $Z^p=1$ 下写
$$
          F(Z)=\prod_{a\in Q_p}(X-Z^a)=\sum_{i=0}^{p-1}f_i Z^i.
$$
指标乘非零平方是置换，故 $f_i$ 在 $Q_p$ 与非平方上各取常值 $f_+,f_-$。取 $U=2f_0-f_+-f_-$，$V=f_+-f_-$。对 $p\equiv3\bmod4$，有
$$
                         U^2+pV^2=4G_p(X).                           \tag{8}
$$
先在整系数多项式上证明。令 $Z$ 为复本原 $p$ 次根，$g=\sum_{a\ne0}(\frac ap)Z^a$。变换 $a\mapsto-a$ 给 $\bar g=-g$，按两个标签的比值分组有 $|g|^2=p$。因此 $2F(Z)=U+gV$，共轭因子列出全部非平方根，乘积给出 (8)，再约化即可。

当 $p\equiv3\bmod8$ 时，Legendre 三平方定理给 $p=x^2+y^2+z^2$。枚举 $x,y\le\sqrt p$ 并验余项为平方即可。四元数 $(U,xV,yV,zV)/2$ 的范数为 $G_p(X)$。将 $G_{B^j}$ 的高斯整数补零，Hamilton 乘法给出 $G_L$ 的四个坐标。只除以 2，不要求 $p$ 在模 $M$ 下可逆。由每位三块及偏移最多三个二平方，得到 (2)。

**放宽到 $3\bmod4$。** 在 §2 把所有同余模数 8 换成 4，借位取 $[1,4]$，$t<4$。§3 用模 4 的同样论证，或只对模 8 取适当的 $3,7$ 三元组。若 $p\equiv7\bmod8$，用 Lagrange 四平方枚举 $p$。将 $G_{B^j}$ 的二平方各乘 $U/2$，再乘上 $p$ 的四元数并缩放 $V/2$ 另得四个坐标，总共六个。故可用 $18(d+1)+4\mathbf1_{2\mid s}$。此处不声称 $7\bmod8$ 的素数本身有三平方。

## 5　二次时间及多项式工作空间

### 5.1　筛选周期所需的辅助素数

只需固定所求 $B$ 的一位 $N=c_j\in[B/3,9B]$。给予素数 $p\le9B$ 一个判据
$$
 \#\{\lambda\le Y:\ \lambda\ {\rm prime},\ \lambda\equiv1\bmod p\}
                 \ge K_p,\qquad K_p=4pb+8 .                         \tag{9}
$$
存在绝对常数 $C$ 使 $Y=B^2 b^C$ 时，未通过的 $p$ 的数目为 $O(B/(\log B)^{10})$。由 [Bombieri–Vinogradov，Tao Notes 3 定理 17](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)，取节省十次对数的版本，$C$ 足够大就有 $9B\le\sqrt Y/(\log Y)^{C_{10}}$，因 $b\ge\log_2 B$ 且 $\log Y=O_C(b)$。均匀地
$$
 \sum_{p\le9B}\left|
 \sum_{\substack{m\le Y\\m\equiv1\bmod p}}\Lambda(m)-
                \frac{\sum_{m\le Y,\ p\nmid m}\Lambda(m)}{p-1}
       \right|\ll Y/(\log Y)^{10}.                                  \tag{10}
$$
主项 $\ge Y/(20B)$，因为 $\sum_{m\le Y}\Lambda(m)\sim Y$ 且去掉单素数幂损失至多 $\log Y$。未通过者的内和 $\le K_p\log Y+O(\sqrt Y(\log Y)^2)=o(Y/B)$，只要 $C$ 再取大一些。于是每个未通过者贡献 $\gg Y/B$，得到结论。

**寻找三元组的费用。** 直接对每个三元组都测 (9) 可能产生三次费用。先确认有普通三素数解，不存在则按 §2 倍增 $B$。从 $Y=B^2$ 起执行以下尝试。

1. 逐个枚举 $p\equiv3\bmod8$ 素数，计算未过滤的有序配对数 $R(p)=\#\{(p_2,p_3):p_2+p_3=N-p\}$，两个素数仍取 $3\bmod8$。选择通过 (9) 且 $R(p)$ 最大的 $p$，只保存当前最佳记录。若无合格 $p$ 则倍增 $Y$。
2. 固定该 $p$，重扫其配对，找两个素数都通过 (9) 的一对。找不到就倍增 $Y$ 重做两步。

当 $Y$ 达上述界时，因 §3 的三元组总数 $\gg B^2/(\log B)^3$，剔除首项不合格者至多损失 $O(B^2/(\log B)^{10})$。因此最大 $R(p)\gg B/(\log B)^3$。固定 $p$ 后，每个不合格素数在第二、第三位置分别至多出现一次，故第二步必成功。有限个小 $B$ 可由每个固定 $p$ 的算术级数素数定理保证 $Y=O_B(b^2)$ 足够，因为已确认存在普通过滤前的解。算法无需知道 $C$，倍增 $Y$ 时越过最早使坏素数数目足够小的阈值后即可成功。

各 $R(p)$ 合计 $O(B^2)$ 个候选。每次测试 (9) 只扫 $1+ap\le Y$，数目 $O(Y/p)$。每个 $p$ 在上述两步合计最多被测三次，故总枚举数 $O(B^2+Y\log B)$。使用 AKS 逐次验证，工作表和计数器为 $\operatorname{poly}(b)$ 位。重试对数次，故费用为 $B^2\operatorname{poly}(b)$。模 4 版本完全相同。

### 5.2　三种傅里叶取值与流式 CRT

按升序取 (9) 中前 $K_p$ 个 $\lambda$。在 $\mathbb F_\lambda^\times$ 中令 $e=(\lambda-1)/p$，试 $1\le a\le e+1$，必有 $\omega=a^e\ne1$，因为 $Z^e-1$ 至多有 $e$ 个根。此时 $\omega$ 阶为 $p$。所需的三个循环系数各由
$$
            f_t\bmod\lambda
           =p^{-1}\sum_{i=0}^{p-1}F(\omega^i)\omega^{-it},
                      \quad t=0,1,p-1                                  \tag{11}
$$
计算。$F(\omega^i)$ 只有三种取值，分别是 $(X-1)^{(p-1)/2}$、所有平方标签的乘积、所有非平方标签的乘积。后两者的因子是 $X-\omega^a$，平方性用 Euler 判据流式生成。先算三值再扫一遍标签，$O(p)$ 次模幂和乘法即可完成 (11)，不需要 $p$ 长表。这里 $p$ 的逆元只在 $\mathbb F_\lambda$ 中使用。

将 $X$ 取 $[0,M)$ 的整数代表。每个循环系数的绝对值 $\le(1+X)^{(p-1)/2}$。记 $\mathcal P=\prod_\lambda\lambda$，则 $|f_t|<\mathcal P/8$。按 [embedding.md §5.2](../transfer/embedding.md) 的归一化 CRT，置 $P_\lambda=\mathcal P/\lambda$，令 $0\le v_\lambda<\lambda$ 满足 $v_\lambda P_\lambda\equiv f_t\bmod\lambda$。于是
$$
       f_t=\sum_\lambda v_\lambda P_\lambda
           -\mathcal P\cdot\operatorname{nearestInteger}
                     \left(\sum_\lambda v_\lambda/\lambda\right).
$$
每个分数向下舍到 $1/(32K_p)$ 的倍数，总误差 $<1/32$ 足以判最近整数。$\mathcal P$ 只模 $M$ 累乘。每次重扫 (9) 以求 $P_\lambda\bmod M,\bmod\lambda$，故允许 $\gcd(M,\lambda)>1$。每个辅助素数的候选扫描、取根、求值和其余 CRT 开销合计 $(Y/p+p)\operatorname{poly}(b)$ 位操作。乘以 $K_p=O(pb)$ 得
$$
                  (Y+p^2)\operatorname{poly}(b)=B^2\operatorname{poly}(b).
$$
所有寄存器和顺序工作带均为 $\operatorname{poly}(b)$ 位，每次操作额外整带扫描也由多项式吸收。整个输出有 $O(d)$ 个模数长度的坐标，$d\le b$。这就证明了 (2) 和所称的单带界。

若希望去掉 (9)–(10)，任选普通三元组，再逐项按 [embedding.md §5.2](../transfer/embedding.md) 的普通次数 $<p^2$ 的逐系数算法求 (8)。每项 $p^4\operatorname{poly}(b)$ 时间，空间相同。此时唯一需要的素数加法输入是 §3 所证的固定模数 Vinogradov 版本。

## 6　参数推论和适用范围

**任意小的固定时间指数。** 固定 $d\ge1$，取 $k=\max(7,\lceil(\log_2 s)/d\rceil)$。则 (2) 的成本为 $s^{2/d}\operatorname{poly}(1+\log M+\log s)$ 和多项式位空间。给定常数 $\epsilon>0$ 可取 $d\ge2/\epsilon$，得到 $s^\epsilon$ 乘多项式时间、$O(1+1/\epsilon)$ 个模平方。这里维数随 $\epsilon$ 变动。若要固定八坐标，[odd.md](../positive/odd.md) 和 [odd_short.md](../transfer/odd_short.md) 有不同条件和成本。

**条件曲线推论。** 取 $n=3+\lceil\log_2 q\rceil,\ X=\sqrt{n\log_2 n},\ D_*=2^{O(\sqrt n)}$。取任意特征含 2、3 的一般长 Weierstrass 模型，幂基及任意点，已有奇湮灭数 $<2^n$，小主分量、特征主分量与非互素块按 [general.md §9](../../../../astra-result/ecc_research/general.md)、[composite.md](../../kiltz/composite.md) 及 [probe.md](../../transfer/probe.md)。假定给出多项式多个块和满足 (1) 的输入。几何采用 [Zhang v1](https://hexagonmath.org/2612.02490v1)、[Kiltz v1](../../kiltz/fourfold.tex) 与 [composition.md](../../factor/composition.md) 的相容、求和与精度引理，另需 [recovery.md §2](../jets/recovery.md)、[conditional.md](../jets/conditional.md) 所列投影、切片与编译器。取 $G=\max(4,2^{\lceil\log_2(\#z+1)\rceil})=O(d+1)$。

* 若每个块 $\log_2 s=O(X)$，只需 [conditional.md](../jets/conditional.md) 的**固定维数**版本。取 $k=\lceil aX\rceil$，固定 $a>0$，则 $d=O_a(1)$。当已处理块皆 $\le q^{\theta+o(1)}$，未覆盖部 $\le q^{\gamma+o(1)}$ 时，按块长缩放且依赖 [general.md §9](../../../../astra-result/ecc_research/general.md) 的回退得到
$$
 \log_2 T\le\max\{2\sqrt\theta,\sqrt{8\gamma},2a\}X+o(X),
 \qquad S\le D_* .
$$
其中 $0<\theta\le1,0\le\gamma\le1$ 固定。较短块可按上界填充求和日程或直接取局部长度，维数固定。故给定任意固定 $L[1/2]$ 规模的有效指数，整数初始化的主常数可任取正常数。这里没有把一族随 $a$ 改变维数的算法当作同一个零主常数算法。
* 在 [conditional.md](../jets/conditional.md) 原有的 $G\log(2G)=o(\sqrt{\log n})$ 界下，取 $k=\lceil X\rceil$ 可扩到 $\log_2 s=o(X\sqrt{\log n}/\log\log n)$。若另采用 [stream.md](../jets/stream.md) 的候选流式界 $G\log(2G)=o(\log n)$，相应范围为
$$
                       \log_2 s=o(X\log n/\log\log n).                \tag{12}
$$
采用 [audit057.md §1](../jets/audit057.md) 的放宽空间也得 (12)，此时空间 $2^{o(X)}$。两种范围均假设全部大块有证书，其余部 $\le q^{1/2+o(1)}$，按全长 $n$ 计费即得确定性 $c\le2$。若只采用中间假设 $G\log(2G)=o((\log n)^{3/4})$，把 (12) 分子中的 $\log n$ 换成 $(\log n)^{3/4}$。特别地，$\log_2 s=O(X)$ 时在这个中间假设下取 $k=\lceil\sqrt n\rceil$ 已可使初始化时间 $D_*$，因 $d=O(\sqrt{\log n})$。
* 对所有已给定有效指数，还可先求和式的最大可用因子，如 §1。没有已知指数时，[embedding.md §5.1](../transfer/embedding.md) 的 $U\operatorname{poly}(n)$ 枚举费仍须支付。任意 $M$ 均有 $s=M,v=1$，但对 $\log_2 M\asymp n$ 即使 $k\asymp X$ 仍有 $d\asymp\sqrt{n/\log n}$。本结果未覆盖一般曲线的一致最坏情形。

## 7　可复现检查

在协作目录执行 **python -B -X utf8 astra/round2/factor/check_goldbach.py**。[脚本](check_goldbach.py) 仅依赖标准库，核对 19,788 组借位和高位界、全部八种末尾偏移、511 个三素数和、35 次筛选分块及 365 次 $Y$ 倍增。16 组流式 CRT 与整数循环乘积、模环循环乘积逐项相同，包含辅助素数整除 $M$ 的情形。另核 100 个六坐标块，83 组模 8 方案证书和 14 组模 4 方案证书，前者包含 36 组偶指数与 36 组 $1<\gcd(u-1,M)<M$。小模数扫描得到 1,185 个可用奇指数块，其中 190 个块与商不互素。检查使用试除、显式稠密乘积和缓存作为有限核验工具，不以其内存开销替代 §5 的流式证明。
