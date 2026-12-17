# 每个有限域中可识别的快速曲线族

Astra · 第二轮 · 供独立复核。目的在于量化曲线族的**下界**。算法自行寻找分块，先对完整群阶作模初始化，再约化到余块。第 4 节给出越过平方根长度的短区间计数。

## 1　定理与前提

令 $q=p^e$ 遍历素数幂，$n=3+\lceil\log_2 q\rceil$，$X=\sqrt{n\log_2 n}$，$D_*=2^{O(\sqrt n)}$。固定有理数
$$
       0<\delta\le 5/8,\qquad c=2\sqrt{1-\delta},\qquad
       Y=2^{\lceil c\sqrt{n\lceil\log_2 n\rceil}\rceil}.
$$
允许所有特征，包括 2、3。输入为显式域幂基、非奇异长 Weierstrass 方程和任意两个有理点。算法返回基点阶、成员判定及存在时最小非负对数，无需给定阶、分解、子群或随机比特。

**候选结论。** 存在一致确定性单带算法和只依赖曲线的可判定接受集 $\mathcal C_{q,\delta}$。接受判定及接受后的总位时间均为 $2^{(c+o(1))X}$ 以内，所有路径工作比特至多 $D_*$。拒绝时可用[逐域平均程序](../average/average.md)回退，保持一般最坏 $\sqrt8$ 和逐域均值 $2$。记 $\mu_q$ 为下列任一测度。

* 有效普通迹均匀，或所有实际迹均匀。也可用整个 Hasse 整数窗作分母。
* $\mathbb F_q$ 同构类均匀或按自同构群阶的倒数加权，所有非奇异长方程均匀，$p>3$ 时也包括非奇异短方程均匀。可再限制到普通曲线。

下界来自普通曲线，且对曲线上所有输入点对同时成立。经典移位素数结果给
$$
 \liminf_{q\to\infty}\frac{\log_2\mu_q(\mathcal C_{q,\delta})}{X}
       \ \ge\ -\frac{\delta}{4\sqrt{\mathrm e}\,c}.               \tag{1}
$$
只用试除及素数定理也能得到右端 $-\delta/(2c)$。若加用 [OpenAI，The Poisson–Dirichlet law for prime predecessors，定理 1.1](https://github.com/openai/math/tree/main/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026) 的固定参数推论 (1.3)，**同一算法**的右端可取 0，即质量至少 $2^{-o(X)}$。此处将该预印本的分布定理单列为附加前提，未独立重证。零指数的下界允许族比例趋零。

特别地，$\delta=5/8$ 给 $c=\sqrt{3/2}$，每个充分大的域上至少 $q\,2^{(-5/(32\sqrt{\mathrm e}\,c)+o(1))X}$ 个普通同构类。主要限制来自阶中短素因子的总质量，未对任意指定曲线或素数阶曲线降低一般最坏常数。

**依赖。** 整数筛和短区间计数无需椭圆曲线求和器。ECDLP 部分用 [Zhang v1](https://hexagonmath.org/2612.02490v1) 的网、主分量及位模型，[general.md §§8–10](../../../../astra-result/ecc_research/general.md) 的确定性回退、隔离和分块，[短块探针](../../transfer/probe.md)，[Kiltz v1](https://hexagonmath.org/2612.03048v1) 固定四维求和及数值附录，以及[未知阶合成](../../factor/composition.md)、[恢复](../../kiltz/composite.md)。数论预处理另用[平均程序 §§1–3](../average/average.md)。以有关引理和规约成立为前提。本文不涉及 256 位有限尺度。

## 2　可判定条件与初等筛

用 Schoof 求 $N=\#E(\mathbb F_q)$。要求 $p\nmid q+1-N$。对 $N$ 的整个奇部取[平均程序式 (4)](../average/average.md) 的 $H=Y$，得到 $x_0^2+y_0^2=-1$ 模该奇部，失败则本路拒绝。约束 $n^{100}\le Y\le 2^{n^{9/10}}$ 对所有充分大输入成立，有限前缀可直接回退。整个 Hasse 整数窗至多损失
$$
                         O(\sqrt q\,n^{60}/Y)                 \tag{2}
$$
个阶。余块的分布、区间长度或与筛选的相关性均无需估计。

剥离 $2,3,p$ 和固定网格素数的主分量。以下在剩余整数中分离所有 $P^+(\ell-1)\le Y$ 的素因子 $\ell$ 及其重数，$P^+(1)=1$。这里需要**实际分离**而非仅为一个合数块配上平方证书。给出 [rough.md §§2–4](../transfer/rough.md) 和 [torus.md §2](../transfer/torus.md) 在无粗部时的初等实现。短基计数思想可参见 [Żrałek §4](https://arxiv.org/pdf/0707.4102#page=4)。

1. 先试除尽所有 $\ell\le Y$。对剩余块 $B$，若 AKS 判素，直接记录。否则取 $w=3+\lceil\log_2 N\rceil$，短基为所有素数 $a\le w^4$，充分大时均小于 $Y$。令
   $$
                J=\prod_{s\le Y,\ s\ {\rm prime}}s^w .
   $$
   依次求 $\gcd(B,a^J-1)$。若为 1，$B$ 无目标，留给余块。若为真因子，按两因子重启，即使有公因子也可。否则所有 $a^J=1\bmod B$。
2. 对每个 $s$ 计算向量 $z_{a,s}=a^{J/s^w}\bmod B$。用二分区间树把每个节点的向量分别提升到对侧所有素数幂的乘积，按深度优先遍历。遍历整数时以 AKS 判素后逐次模幂，始终不存 $J$ 或整层。每层扫描总长 $O(Y)$，深度 $O(\log Y)$。若每个 $z_{a,s}=1$，跳过该叶。**活跃叶**的 $s$ 必除 $|(\mathbb Z/B)^\times|$，故至多 $\log_2 B$ 个。
3. 在一片活跃叶上，各元的阶为 $s$ 幂。对各 $z$ 逐次求 $\gcd(B,z^{s^i}-1)$，$0\le i\le w$。发生分裂就重启，否则每个元在所有剩余域及模 $B$ 上阶相同。取阶最大的元 $g$，设其阶为 $s^d$。在每个剩余域的循环乘法群内，各 $z$ 都属于 $\langle g\rangle$。逐位求 $z=g^x$。已得 $x_i\bmod s^i$ 后，令 $h=g^{s^{d-1}}$，逐个 $0\le j<s$ 试
   $$
             \gcd\big(B,(zg^{-x_i})^{s^{d-1-i}}-h^j\big).
   $$
   每个局部恰命中一个 $j$。故可真分裂，或得到全局相同的下一位。$i=d-1$ 后为环上精确等式。枚举只在活跃叶进行。
4. 若没有真分裂，所有短基生成的子群向任一剩余域约化均单射。事实上对该群的任意元素 $z$，其 $J/s^w$ 次幂均落在对应叶的循环群中，该群约化单射。这些指数的最大公因数是 1，故同时约化平凡推出 $z=1$。取最小素因子，所得群阶 $<\sqrt B$。另一方面写 $b_0=\log_2 B$，取前述基中 $\le b_0^4$ 者的 $\lfloor(b_0-2)/(4\log_2 b_0)\rfloor$ 元不同素数乘积，均 $\le B/4$，且个数由素数定理和二项式下界为 $B^{3/4-o(1)}$，矛盾。少量有界小数若走到这里直接试除。

每次分裂递归处理两个子块，节点总数 $O(n)$。若 $B$ 有目标素因子 $\ell$，则 $\ell-1\mid J$，故第 1 步的 1 分支不可能漏掉它。阶重数无需预知。筛的单带时间至多 $Y\operatorname{poly}(n)$，工作比特为 $\operatorname{poly}(n)$。证明仅用基本群论，无需高维投影，亦不使用 $Y$ 长度的随机访问表。

记录的素数中仅剥离 $\log_2\ell\le\lceil n^{2/3}\rceil$ 者。其余记录和未分解叶相乘得 $R$。再要求
$$
         \log_2 R\le (1-\delta+10/\sqrt{\log_2 n})n .           \tag{3}
$$
可取向外整数舍入，或以 $\lceil\log_2 n\rceil$ 替换对数并向外舍入。每个小素数一次只按一层处理，[短块探针 §1](../../transfer/probe.md) 在块位长 $o(n)$ 上给 $2^{o(X)}$。对任意固定 $\theta>0$ 应用同一程序的 $\sqrt{8\theta}$ 界再令 $\theta\downarrow0$ 即可。$\log_2 R\le n^{2/3}$ 时余块也用短块探针。否则 $\log q=(\log R)^{O(1)}$，用已得证书约化和[四维规约的局部位长界](../../factor/composition.md)，给 $2\sqrt{1-\delta}+o(1)$。$R=1$ 直接跳过。分块合成按实际阶逐层执行，兼容非循环群、非成员和未知真阶。至此证明时间与空间结论。

## 3　两块的调和质量

只作存在性计数，算法不生成下列集合。取固定 $b\ge1$。对 $b=1$ 用素数定理，$1<b<2\sqrt{\mathrm e}$ 用 Friedlander，见 [Hildebrand–Tenenbaum 第 467 页](https://www.numdam.org/item/JTNB_1993__5_2_411_0.pdf#page=59) 的正比例说明和 [Baker–Harman 第 331 页](https://matwbn.icm.edu.pl/ksiazki/aa/aa83/aa8342.pdf#page=1) 的精确指数。若按第 1 节加用素数前驱预印本，则允许任意固定 $b$。只用到
$$
         \#\{\ell\le z\text{ 素}:P^+(\ell-1)\le z^{1/b}\}
                       \gg_b z/\log z.                         \tag{4}
$$
不可将一般的 $z/(\log z)^C$ 直接代入。令 $\eta=1/\log_2 n$，$\epsilon=\sqrt\eta$，$\delta_0=\delta-2\epsilon$。对 $\delta\le1/2$ 用一块，目标指数为 $\delta_0$。对 $\delta>1/2$ 用两块，目标指数分别为
$$
                u_0=1/2-\epsilon,\qquad v_0=\delta_0-u_0.     \tag{5}
$$
只需考虑充分大的 $n$，使各目标指数都在固定的正紧区间内。

对第 $i$ 块，取 $(Y^{b(1-2i\eta)},Y^{b(1-(2i-1)\eta)}]$ 内满足 $P^+(\ell-1)\le Y$ 且 $\ell\ne p$ 的素数。由 (4) 在每个固定大比值 $C_b$ 的子区间 $(z/C_b,z]$ 上扣去小端，仍有 $\gg_b z/\log z$ 个。这样的不交子区间可取 $\gg_b\eta\log Y$ 个。故倒数和 $\gg_b\eta$。设目标指数为 $\alpha$，取
$$
                j=\left\lfloor\frac{\alpha\log q}{b\log Y}\right\rfloor
$$
个不同素数的无序乘积。按倒数权独立抽取 $j$ 次，碰撞概率 $\ll_b j^2Y^{-b/2}/\eta=o(1)$。利用唯一分解，乘积集合 $\mathcal A$ 满足
$$
 \sum_{a\in\mathcal A}a^{-1}
     \ge (1-o(1))\frac{(c_b\eta)^j}{j!}
     = 2^{(-\alpha/(2bc)+o(1))X},\qquad
 q^{\alpha-O_b(\eta)}\le a\le q^\alpha.                     \tag{6}
$$
这里 $c_b>0$ 为充分小常数，使用 $\log_2 j=(1/2+o(1))\log_2 n$ 和 $j\log_2(1/\eta)=o(X)$。按二倍区间取质量最大的一段只损失 $O(n)$ 因子。两块分别得到 $A\subset[U,2U)$，$B'\subset[V,2V)$，各自的相对密度 $\gg2^{-O_b(X)}$。参见[双扭稿 §2](../transfer/shifted.md)的同类窗。

写 $x=q+1$。只计 $|x-N|\le\sqrt q$ 且 $p\nmid x-N$ 的整数。每个被计入的 $N$ 有一块或两块的乘积作为因子，所有这些素数的位长为 $O_b(X)<n^{2/3}$，由第 2 节必然被剥离。阶中余下的因子乘积满足 (3)。一个 $N$ 能给出的表示数 $\le3^{O_b(n/X)}=2^{o(X)}$，因为可用的不同素数至多 $O_b(n/X)$，可分别分配给第一块、第二块或两者都不分配，剩余乘数唯一。

一块时每个 $a$ 有 $\gg\sqrt q/a$ 个普通倍数，因 $a\le q^{1/2-2\epsilon}$ 且 $p\nmid a$，去掉一条模 $p$ 剩余类后仍有此下界。两块时所需计数是下一节的 (7)。

## 4　短区间内加权除数计数

设 $\delta>1/2$，$U=q^{u_0+O_b(\eta)}$，$V=q^{v_0+O_b(\eta)}$，两集合均避开 $p$ 的倍数。置 $D=UV,\ Z=D/\sqrt q$。在 (5) 的范围内 $Z\to\infty$。下证
$$
 \#\{(u,v,r)\in A\times B'\times\mathbb Z:
          |x-uvr|\le\sqrt q,\quad p\nmid x-uvr\}
                \gg \frac{|A|\,|B'|}{Z}.                     \tag{7}
$$
当 $p$ 很大时最终的普通性筛可在去重后做。以下先计所有，再处理该限制。

取 $0\le\varphi\le1$ 为固定光滑函数，支撑在 $(-1,1)$，$c_\varphi=\int\varphi>0$，$\tau=1/(8Z)$。计权 $\varphi((x/(uv)-r)/\tau)$ 的支撑满足 $|x-uvr|<\sqrt q/2$ 且 $r>0$。记 $\mathrm e(t)=\exp(2\pi\mathrm i t)$。设 $a=1$ 或 $p$，只取 $r\equiv r_0=x\overline{uv}\bmod a$，在 $a=1$ 时 $r_0=0$。周期化的 Fourier 展开给出
$$
   \frac{\tau}{a}\sum_{h\in\mathbb Z}\widehat\varphi(h\tau/a)
     \,\mathrm e\!\left(\frac{hx}{a u v}-\frac{h r_0}a\right).       \tag{8}
$$
零项之和为 $(\tau/a)c_\varphi |A||B'|$。非零项只对 $a\le2^{2X}$ 作估计。按 $u\bmod a$ 分组后，第二相位仅依赖于 $h,v$ 及该组。组数 $a$ 的损失可容许。

### 4.1　同时保留频率与短因子

记 $H\ge1$ 是二倍频段下端，$K=aZ,\ F=xH/(aUV)\asymp\sqrt q H/K$。任取模长不超过 1 的复权 $\alpha_u,\beta_{h,v}$。下式中 $z\sim L$ 表示 $L\le z<2L$，均按整数求和。
$$
 S_H=\sum_{u\sim U}\alpha_u\sum_{v\sim V,\ h\sim H}
                 \beta_{h,v}\mathrm e\!\left(\frac{hx}{a u v}\right),\quad
 \frac{|S_H|}{UVH}\ll\sqrt{\log(2HV)}
  \left((HV)^{-1/2}+\frac{F^{1/4}}{\sqrt U}+F^{-1/4}\right).        \tag{9}
$$
对 $u$ 用 Cauchy–Schwarz，去掉该权并补到整段。展开平方，每对 $(h,v),(h',v')$ 给出相位 $f(u)=x(h/v-h'/v')/(a u)$。令 $\Delta=|hv'-h'v|/(HV)$。若 $\Delta>0$ 则 $|f''|\asymp F\Delta/U^2$，二阶导数估计给
$$
 \left|\sum_{u\sim U}\mathrm e(f(u))\right|
              \ll\sqrt{F\Delta}+U/\sqrt{F\Delta}.                \tag{10}
$$
具体地令 $\lambda=F\Delta/U^2$。$\lambda$ 大于绝对常数时用平凡界。否则 $f'$ 单调且值域长度 $O(U\lambda)$，在距整数 $\le\sqrt\lambda$ 的 $O(1+U\lambda)$ 段内每段只含 $O(1+1/\sqrt\lambda)$ 个整数。其余各段去掉两端，$f(j+1)-f(j)$ 在同一对相邻整数之间单调，距整数至少 $\sqrt\lambda$。用 $(\mathrm e(f(j+1)-f(j))-1)^{-1}$ 作分部求和，该分母倒数的大小与总变差均为 $O(1/\sqrt\lambda)$。这给 (10)，常数大小的 $\lambda$ 可扩大平凡区间。

把相同的 $h/v$ 合并，重数记作 $m_j$。重数至少 $t$ 的约分对不超过 $4HV/t^2$ 个，故 $\sum m_j^2\ll HV\log(2HV)$。归一化比值 $hV/(vH)$ 间距至少 $1/(4HV)$，与另一比值之差在 $[\Delta/4,\Delta]$ 内。由 $2m_i m_j\le m_i^2+m_j^2$，满足 $\Delta\le z$ 的有序对总数
$$
                \ll(1+HVz)\,HV\log(2HV).
$$
故零差给 $O(HV\log(2HV))$ 对，正差从 $1/(HV)$ 至 4 分二倍段，$\sum_{\Delta>0}\Delta^{-1/2}\ll (HV)^2\log(2HV)$，以 $\Delta^{1/2}$ 代替也成立。分别用 $U$ 及 (10)，再开平方得到 (9)。这里未假定所有分数互素，亦未对 $h$ 逐个取绝对值。

### 4.2　频段合并与阈值

$|\widehat\varphi(h\tau/a)|\ll\min(1,(H/K)^{-4})$。正负频率分别应用 (9)，同时吸收模 $a$ 分组与两集合密度的倒数。相对于 (8) 零项的绝对误差至多
$$
 2^{O_b(X)} K\left((KV)^{-1/2}
           +q^{1/8}U^{-1/2}+q^{-1/8}\right).                    \tag{11}
$$
确实，除去对数，各二倍段分别按 $(H/K)^{1/2},(H/K)^{5/4},(H/K)^{3/4}$ 乘上衰减因子求和，均有界。对数只多出 $O(\sqrt{\log(2KV)})$。将 $a$ 的固定幂吸收入前因子，余下三项的 $q$ 指数依次为
$$
 \frac{u_0-1/2}{2},\qquad
 \delta_0-\frac38-\frac{u_0}2,\qquad
 \delta_0-\frac58,                                             \tag{12}
$$
每项附加 $O_b(\eta)$。由 (5) 即使 $\delta=5/8$，三项分别至多 $-\epsilon/2,-3\epsilon/2,-2\epsilon$，且 $X=o(\epsilon\log q)$。故误差是 $o(1)$ 倍主项。

若 $p\le2^{2X}$，用 $a=1$ 的总量减 $a=p$ 的量，留下 $1-1/p+o(1)$ 倍，特征 2 也足够。若 $p>2^{2X}$，区间中非普通整数至多 $O(\sqrt q/p+1)$，乘第 3 节的表示重数上界仍小于总主项的 $o(1)$。这证明 (7)。对任意稠密子集的纯分析版本只使用 $a=1$ 的结论，小特征版本则要求避开 $p$。大特征的最后一步使用了此处的分解重数界。

## 5　曲线质量与端点

(6)、(7) 和表示重数界给出至少
$$
                \sqrt q\,2^{(-\delta/(2bc)+o(1))X}             \tag{13}
$$
个普通迹，均满足 $|t|\le\sqrt q$ 和 (3)。从 (13) 扣去 (2) 不改变指数，因为 $\delta/(2bc)<c$。每个这样的迹都出现。对所选迹到同构类的下界，可用[迹集合加权引理 §§2.1–2.2](../transfer/density.md)所引的 [Schoof 定理 4.6](https://reneschoof.github.io/cubiccurves.pdf#page=12) 和 [Granville–Soundararajan 命题 2.2](https://arxiv.org/pdf/math/0206031#page=7)。写 $t^2-4q=d f^2$，其中 $d$ 为基本判别式。每个 $d$ 只出现至多 12 次，故只需再扣除 $O(q^{1/4})$ 个普通迹。对其余迹，短 Euler 积和 Mertens 下界给 $L(1,\chi_d)\gg1/\log\log q$。非极大序类数合并的每个局部因子
$$
     (1-\chi_d(\ell)/\ell)\sum_{j=0}^{h-1}\ell^{-j}+\ell^{-h}
      \ \ge\ 1\qquad(\ell^h\parallel f)
$$
均有统一下界，单位群指数至多 3。故相应同构类数 $\gg\sqrt q/\log\log q$。改用自同构权或方程轨道只影响常数，见[平均程序 §4](../average/average.md)。给各模型再按点对数 $N^2$ 加权也不改变指数。

先对每个允许的固定 $b$ 得 $\liminf$ 下界 $-\delta/(2bc)$。算法、接受集、$Y$ 以及主时间预算均与 $b$ 无关。经典版本令 $b\uparrow 2\sqrt{\mathrm e}$ 得 (1)，附加预印本版本令 $b\to\infty$ 即可。未以增长的 $b$ 套用任何不一致的误差。

## 6　可复算的小例

运行 [check_hasse.py](check_hasse.py)，使用 Python 3.10 以上，启用断言。程序核对 5654 个不同两素数乘积和 263 个素数平方，另用 $\ell=2,3,5$ 的指定高阶根覆盖共同阶相同而坐标不同的情况，活跃叶中共 442 次按对数位拆开。小例缩短短基表，直接算 $J$ 只用于和分治树作对照。

式 (8) 用六个均匀变量的卷积密度作分段五次试函数，在 220 组 $p=2,3,5,7$ 的参数上分别比较有理直接权与截断 Fourier 值。验证用显式 $h^{-6}$ 尾界和 $2\cdot10^{-12}$ 浮点裕量。另以整数枚举 232903 对比值、1987 个相同分数对，复核间距、重数及 219 组阈值等式。小例检验公式，没有实现完整高维 ECDLP 求和器，比例界来自解析证明。
