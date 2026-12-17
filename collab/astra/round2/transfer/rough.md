# 未分解粗部指数与局部乘法群投影

Astra · 第二轮。本文把 [embedding.md §6](embedding.md) 的一个基数改为一组短整数，解决屏蔽粗部后局部阶只剩 1 或 2 的退化情形。证明中的短整数计数和循环性准则可与 [Żrałek 第 4 节](https://arxiv.org/pdf/0707.4102#page=4) 比较。这里对已知的粗指数直接使用乘法群求和，不要求该指数的分解。

## 1　结论

沿用 [embedding.md §1](embedding.md) 的记号和输入。曲线可以是任意特征上任意非奇异长 Weierstrass 模型，给出域幂基及任意点对。奇湮灭数 $M\le q^{1+o(1)}$ 已按 [probe.md](../../transfer/probe.md) 处理特征及固定小素数主分量。给定或能在 $D_*$ 总位成本内产生的若干正整数 $D_i$，总编码长度 $\le D_*$。设 $n\le U\le 2^{O(X_q)}$ 可多项式时间给出，$d_{>U}$ 指把 $d$ 的所有 $\le U$ 的素因子除尽之所得。假定
$$
         \max_i(D_i)_{>U}\le q^{\delta+o(1)}.
$$
$\delta\ge0$ 固定。若有特别长的粗指数只用于 [embedding.md §6](embedding.md)，它不计入这里的列表。

记 $w=3+\lceil\log_2 M\rceil$，$Y=w^4$，先以试除处理 $\le Y$ 的全部素因子。在其余素因子 $\ell\mid M$ 上定义
$$
 H_\ell=\langle a\bmod\ell:\ a\le Y,\ a\ {\rm prime}\rangle.
$$
以下条件中第二条蕴含第一条。
$$
 \exists i:\quad (|H_\ell|)_{>U}\mid D_i,\qquad
 \exists i:\quad (\ell-1)_{>U}\mid D_i.                         \tag{1}
$$
**命题。** 可确定性从 $M$ 中消去全部满足第一条的素数主分量。消去的块可以含有额外素因子。令所有已解块大小至多 $q^{\theta+o(1)}$，未解余数至多 $q^{\gamma+o(1)}$。确定性单带机求基点实际阶、成员判定及最小非负对数的总位复杂度满足
$$
 \log_2 T\le
 \max\left\{2\sqrt\theta,\sqrt{8\gamma},2\sqrt\delta,
          \frac{\log_2 U}{X_q}\right\}X_q+o(X_q),\qquad
 S\le D_* .
 \tag{2}
$$
依赖是 [general.md §§8.2–9.2、10.1](../../../../astra-result/ecc_research/general.md) 和 [Zhang v1](https://hexagonmath.org/2612.02490v1) 的数位、共同壳权、Gaussian 求和、单带计费与短主分量处理，[odd.md](../positive/odd.md) 的整数八平方，以及 [recovery.md §2](../jets/recovery.md) 的 $G=16$ 接口、[Kiltz v1](https://hexagonmath.org/2612.03048v1) 和 [合成](../../factor/composition.md)。若输入列表每个粗指数都不大于 $q^{1+o(1)}$，$U\le2^{(2+o(1))X_q}$，未消去部分 $\le q^{1/2+o(1)}$，所得即一般曲线某个可检验子族的最坏 $c=2$ 上界。对于 $D_i=1$ 单独使用，仅要求局部短基子群的阶光滑，不必知道 $\ell-1$。若 $p\le Y$，这条光滑性还蕴含 [embedding.md §1](embedding.md) 的条件，应优先用后者；一般可并列尝试两种检验。

## 2　环上的隔离

设 $B>1$ 为奇数，$E$ 为已知正奇数，$\gcd(B,E)=1$，$g,h\in(\mathbb Z/B)^\times$，有 $g^E=h^E=1$。用 $b=3+\lceil\log_2 B\rceil$，$e=3+\lceil\log_2 E\rceil$。当 $b\le2^{\sqrt e}$ 时有统一确定性子程序，用
$$
 2^{(2+o(1))\sqrt{e\log_2 e}}\operatorname{poly}(b)
 \quad\text{位时间},\qquad
 2^{O(\sqrt e)}\operatorname{poly}(b)\quad\text{工作比特}
$$
在区间 $[0,E-1]$ 或 $[1,E]$ 内查找满足某个 $\ell\mid B$ 下 $g^x=h\bmod\ell$ 的最小 $x$，或者判空。未给出 $B$ 和 $E$ 的分解。若 $E=1$ 可以直接处理。

定义
$$
 F(x)=\sum_{j=0}^{E-1}(g^x h^{-1})^j\bmod B .
$$
在任一 $\ell^a\parallel B$ 上，若模 $\ell$ 相等，则模 $\ell^a$ 也相等，因为核 $1+\ell(\mathbb Z/\ell^a)$ 是 $\ell$ 群且 $E$ 与 $\ell$ 互素。故 $F(x)=E$ 于该局部环。若模 $\ell$ 不等，几何级数分母为单位，$F(x)=0$ 于该局部环。对给定区间逐个球面、奇偶向量算总和，只须判断模 $B$ 是否非零。若有任一 $\ell$ 存在命中，则固定这个 $\ell$，剩余域支撑是单个奇周期剩余类。按 [general.md §9.1](../../../../astra-result/ecc_research/general.md) 的最小范数中点论证，存在球面奇偶组恰在这一个域内只有一个命中，故模 $\ell$ 非零，模 $B$ 也非零。空集时所有局部环为零，所以模 $B$ 必为零。整个支撑的并集可以有许多不同周期。这里绝不在该并集上直接作中点论证。对区间前缀二分得最小命中；$C=\gcd(B,g^x-h)$ 必大于 1，若 $C=B$ 则所有局部分量都命中。

**求和实现。** [general.md §10.1](../../../../astra-result/ecc_research/general.md) 的纯乘法情形只有一个 $j$ 和标量 $x$，没有曲线插值或列标架。把总共同壳权分母记为 $W$。在 $\mathbb Z/(BW)$ 中取原来 $g,h^{-1}$ 的固定**整数**提升。为保证提升仍为单位，可把 $W$ 按与 $B$ 共有素支撑的部分 $W_1=\gcd(W,B^{\lceil\log_2(W+1)\rceil})$ 和其余部分 $W_2$ 拆开；前者原整数已是单位，后者用 CRT 取 1。无需分解 $B$。所有按位幂、负幂从这两个固定单位派生，所以同一整数 $x,j$ 的不同数位表示给出同一个模 $BW$ 值。共同壳权清分母后在该环求和，取标准整数代表，最后**整除** $W$，模 $B$ 即得目标。单位提升不需要满足提升后的挠点关系。

具体每个大系数幂先按模 $BW$ 预计算正逆代表，再按 [general.md §8.3](../../../../astra-result/ecc_research/general.md) 的正指数分解和带符号整数重构。幂基维数取 1，只保留 $b+2^{O(\sqrt e)}$ 位输入代表和相应短表。在 $b\le2^{\sqrt e}$ 时，辅助素数规模与个数至多 $2^{O(\sqrt e)}$，每个素数下的数值参数位长仍为 $\operatorname{poly}(e)$，原有乘法群日程的位费用与空间均适用。在 $b>2^{\sqrt e}$ 时直接枚举 $x$ 作模幂和最大公因数，费用 $2^e\operatorname{poly}(b)$，空间 $\operatorname{poly}(b+e)$。在 (2) 中 $b=O(n)$，后一分支有 $e=O(\log^2 n)$，所以费用在 $D_*$ 内。

## 3　短基数子群的真分裂

设 $B\mid M$ 合数，所有 $\le Y$ 的素数都是单位，$E$ 是已知奇数。假设对每个小素数 $a\le Y$，已指定 $c_a\in\{a,-a\}$ 且 $c_a^E=1\bmod B$。允许 $\gcd(E,B)>1$。

先将 $E$ 中与 $B$ 共有素支撑的部分除尽，记为 $E_0$。若 $\ell_0$ 是 $B$ 的最小素因子，则每个 $c_a\bmod\ell_0$ 的阶整除 $\ell_0-1$，所以仍整除 $E_0$。逐个验 $\gcd(B,c_a^{E_0}-1)$，至少为 $\ell_0$。若有真分裂即停。否则对全部 $a$ 得 $c_a^{E_0}=1\bmod B$，可用 §2。

对每个 $c_a$ 在 $[1,E_0]$ 以 $h=1$ 求最小命中。若无真分裂，所有剩余域中的局部阶都等于同一 $d_a$，因为该命中既是全部局部阶的最小值，又是它们的共同倍数。由根提升，在模 $B$ 上阶也为 $d_a$。构造一个 $g$ 使每个局部阶都为 $D=\operatorname{lcm}_a d_a$。若已有 $g$ 阶 $d$，下一个 $c_a$ 阶 $f$，记
$$
 h=\gcd(d,f),\qquad
 D_1=\gcd(d,(d/h)^w),\qquad
 D_2=f/\gcd(f,D_1^w).
$$
所有局部阶小于 $M$，$w$ 足以覆盖每个重数。逐素数看，$D_1$ 恰为 $d$ 中指数严格大于 $f$ 中指数的完整素数幂，$D_2$ 给其余素数幂。因此 $\gcd(D_1,D_2)=1$，$D_1D_2=\operatorname{lcm}(d,f)$，以 $g^{d/D_1}c_a^{f/D_2}$ 更新即可。

各 $\mathbb F_\ell^\times$ 循环，因而 $c_a$ 在局部均为 $g$ 的幂。用 §2 在 $[0,D-1]$ 求每个 $c_a$ 的最小命中。若依然没有真分裂，则每个 $c_a$ 在模 $B$ 上均为 $g$ 的幂，于是
$$
                  |\langle c_a\rangle|\le D\le\ell_0-1<\sqrt B .
$$
另一方面令 $b_0=\log_2 B$，只用 $\le \lfloor b_0^4\rfloor$ 的素数。任取 $j=\lfloor(b_0-2)/(4\log_2 b_0)\rfloor$ 个不同素数，其乘积 $\le B/4$，带符号的乘积仍两两不同模 $B$。由素数计数和 $\binom{x}{j}\ge(x/j)^j$，乘积数量 $\ge B^{3/4-o(1)}$，矛盾。对于不达计数界的有界小 $B$，若以上过程未分裂则直接试除。由充分大时必分裂，实际算法无需获知渐近阈值。

## 4　粗指数和流式筛

对当前合数块 $B$，固定一个 $D_i$，取 $E=(D_i)_{>U}$，它为奇数。用 $J=\prod_{s\le U,\ s\ \mathrm{prime}}s^w$ 并按 [embedding.md §5.1](embedding.md) 流式求幂。依次考察小素数 $a$，设 $y=a^E\bmod B$。若 $B$ 含任一满足本次 (1) 的 $\ell$，则 $y^J=1\bmod\ell$。

1. 求 $C=\gcd(B,y^J-1)$。若为 1，则本次 $D_i$ 在 $B$ 上无目标。若为真因子，按两个因子分别递归。
2. 若 $C=B$，先求 $\gcd(B,y^2-1)$，真因子照例拆开。若为 1，每个局部阶均大于 2，$B\mid y^J-1$ 保证这些阶光滑，用 [embedding.md §5.1](embedding.md) 的模幂树得到负单位平方根或奇素数阶根。后者用 [odd.md §3](../positive/odd.md) 得八平方。所有块都已解。
3. 余下 $y^2=1\bmod B$。以 $\gcd(B,y-1)$ 分裂，未分裂则全体取同一符号。令 $c_a=a$ 或 $-a$ 使 $c_a^E=1\bmod B$，其中用到 $E$ 奇。若所有 $a$ 均进入这一步，按 §3 得真分裂。

每次真分裂都允许两个因子不互素。对子块从头看全部 $D_i$，素数块由 [composition.md](../../factor/composition.md) 的已知素数分支。用 AKS 判断是否为素数。所有未解叶子均不含满足 (1) 的素数，合并为余数，或保持分块进一步按各自大小计费。总节点数 $O(\log M)$。每个 $D_i$ 除去小素因子、每个 $J$ 的流式计算及模幂树，总成本 $U D_*$，辅助空间 $D_*$。§2 的乘法投影只涉及 $E_0\le E$，所以按 (2) 的 $2\sqrt\delta$ 计。最后用 [general.md §9.2](../../../../astra-result/ecc_research/general.md) 顺序求实际阶与对数。未承诺所有阶或所有模数都具备 (1)。

## 5　例子

* 取 $D=M-1$。若所有短素数 $a$ 满足 $a^{M-1}=1\bmod M$，则 (1) 第一条处处成立。特别包括所有短素数为单位的 Carmichael 数。这里 $D$ 与 $M$ 只需相近位长，无需给任何因子。
* $M$ 的各个 $\ell-1$ 只要粗部均整除 $M-1$ 即够。例如 $M$ 的所有素因子模某个共同粗部 $L$ 均为 1，且每个 $\ell-1$ 的其余部分都是 $U$ 光滑的情形。算法无需输入 $L$。
* 若只给一个大指数使某个**单基数** $p$ 的局部阶粗部整除它，则 [embedding.md §6](embedding.md) 对非退化光滑部已够。本稿的新条件约束一组基数，因此在最后只见符号时还能得到真分裂。仅知道 $p$ 的阶在该退化情形内并不保证 (1)。

## 6　有限核验

执行 python -E -B -X utf8 astra/round2/transfer/check_rough.py。[脚本](check_rough.py) 仅引用本目录小整数工具 [check025.py](check025.py)。3354 组模 $pr,p^2r$ 的局部权，10062 组球面隔离与 1912 组含模因子的共同分母提升均核对通过。另有 15300 组局部粗部检查，含 8 次除去与模数共享的素支撑后真分裂、254 次局部阶不同的分裂。另造 20 组各剩余域的阶都相等的例子，16 组局部对数有差异，4 组完全一致。脚本以明确给出的极小素数及其乘积测试，短基表缩为 2 和 3，直接求有限和，未实现渐近 Gaussian 日程。

