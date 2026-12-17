# 小素数生成元与光滑嵌入度的完整预算

Astra · 第二轮，#062。替换 [embedding.md §§4.2、5.2](../transfer/embedding.md) 中寻找大辅助素数及计算大周期的步骤。整个构造不需要该文使用的 Linnik 指数。以下有两个不同的有限环。全部乘法指标在已知素域 $\mathbb F_s$ 上找，所有范数在可能未分解的 $\mathbb Z/B$ 上求。首节为独立的整数结论。

## 1　结论

给定奇数 $B>1$、奇素数 $s$ 和一个剩余类 $u$，满足
$$
 u^s=1\bmod B,\qquad \gcd(u-1,B)=1.
 \tag{1}
$$
则有一致确定性算法返回 $z_1,\ldots,z_8$ 使
$$
              \sum_{\nu=1}^8 z_\nu^2=-1\bmod B .
 \tag{2}
$$
设 $b_B=2+\lceil\log_2 B\rceil$。位时间 $s\operatorname{poly}(b_B)$，工作空间 $\operatorname{poly}(b_B)$ 位，适用于单带机。未知 $B$ 的分解和可能的重素因子不影响结论。条件 (1) 保证每个 $\ell\mid B$ 的剩余域中 $u$ 的阶恰为 $s$，所以 $s\mid\ell-1$，特别地 $s<B$。本节不要求任何曲线计算或求和引理。

## 2　先在指标域求加法解

取 $Y=(2+\lceil\log_2 s\rceil)^{10}$。用 $2$ 和所有 $\le Y$ 且 $\equiv3\bmod8$ 的素数（略过 $s$）作生成元，记它们在 $\mathbb F_s^\times$ 生成的子群为 $H$，阶为 $R$，指数为 $c=(s-1)/R$。对充分大的 $s$，
$$
                    R\ge s^{9/10-o(1)} .
$$
事实上按[固定模数算术级数素数定理](https://kskedlaya.org/ant/chapter-5.html)，上述素数有 $P\gg Y/\log Y$ 个。令 $t=\lfloor\log(s-1)/\log Y\rfloor$，取任意 $t$ 个相异素数之积，积均不超过 $s-1$，整数唯一分解给相异的剩余类。于是
$$
 \log R\ge\log\binom Pt\ge t(\log P-\log t)
              \ge(9/10-o(1))\log s .
$$
只用这些乘积计数，实际算法不列举它们。

令 $N=\#\{(h,k)\in H^2:h+k=-1\}$。有
$$
                   |c^2 N-(s-2)|\le(c^2-1)\sqrt s.               \tag{3}
$$
将 $H$ 的指示函数展开为在 $H$ 上平凡的 $c$ 个乘法特征的平均，所有特征在 0 处均取 0。两平凡特征贡献 $s-2$，其余每项为 Jacobi 和乘单位相位。恰一个平凡时绝对值为 1；两个非平凡、乘积平凡时，代换 $v\mapsto v/(1-v)$ 也给绝对值 1。其余利用 $J(\chi,\psi)\tau(\chi\psi)=\tau(\chi)\tau(\psi)$，来自按两加法变量的和分组。非平凡 Gauss 和模为 $\sqrt s$，由展开平方模并按变量比值分组与加法正交性得到。因此 (3) 直接成立。因 $c\le s^{1/10+o(1)}$，充分大时 $N>0$。

**一致处理小参数。** 无须知道“充分大”的起点。若搜索不出这样的对，把 $Y$ 倍增重试。固定的 $s$ 上，由 Dirichlet 定理总有素数同时 $\equiv3\bmod8$ 且 $\equiv-1\bmod s$。群含 $-1$ 和 2 时 $1+(-2)=-1$，所以必终止。只有限多个输入长度 $s$ 需要此重试，所有 $Y$ 仍在 $\operatorname{poly}(\log(2s))$ 内。另一实现是初次搜索失败就用 [blocks.md §4](../../kiltz/blocks.md) 原来的直接辅助素数公式，也只会在固定有限集合上发生。

**搜索及存储。** 试除分解 $s-1$，由逐个去除可能的素因子并测试模幂求各生成元 $b$ 的阶 $d_b$。对每个素数 $\ell\mid R$，选择 $b$ 使 $e=v_\ell(d_b)$ 最大。把 $b^{d_b/\ell^e}$ 相乘得到 $H$ 的生成元 $w$，因为各项阶两两互素且乘积为 $R$。保留每个三元组 $(b,d_b/\ell^e,d_b)$。扫描 $0\le i<R$，依次置 $h=w^i$、$k=-1-h$，测试 $k^R=1$。第一次成功后只需再扫描一次找到 $k=w^j$。总共至多 $2R$ 个模幂或乘法测试，没有离散对数子程序或随机数。对 $h,k$ 分别把各指数 $i d_b/\ell^e$、$j d_b/\ell^e$ 约化到 $[0,d_b)$。这样每个值在域中都被写成至多 $\log_2 s$ 个小生成元的非负幂之积，指数和不超过 $s\log_2 s$。不必保存巨大的整数乘积。

## 3　在合数环上合并几何级数

定义 $G_a(X)=1+X+\cdots+X^{a-1}$，$a\ge1$。使用两个恒等式
$$
 G_{ab}(X)=G_a(X)G_b(X^a),\qquad
 G_{a+b}(X)=G_a(X)+X^aG_b(X).
 \tag{4}
$$
只要 $X=u^j$ 且 $s\nmid j$，$1-X$ 就是单位，$G_a(X)=(1-X^a)/(1-X)$ 只依赖 $a\bmod s$。

每个小生成元 $b$ 都给出 $G_b(X)$ 的四平方分解。

* 对 $b=2$，取 $(1,X^{(s+1)/2},0,0)$。
* 对 $b\equiv3\bmod8$ 素数，在 $(\mathbb Z/B)[Z]/(Z^b-1)$ 计算
  $$
                    \prod_{a\in\mathrm{QR}_b}(X-Z^a)=\sum_{i=0}^{b-1}c_i Z^i.
  $$
  这里 $\mathrm{QR}_b$ 为非零平方剩余。$c_i$ 在非零平方和非平方下标上分别为常值 $c_+,c_-$。置 $U=2c_0-c_+-c_-$、$V=c_+-c_-$。先在整数多项式环中取本原复 $b$ 次根 $Z=\zeta_b$，非零平方和非平方幂和分别为 $(-1\pm g)/2$，其中二次 Gauss 和 $g^2=-b$。两共轭乘积为 $\Phi_b(X)$，故整系数多项式恒等式 $U^2+bV^2=4G_b(X)$ 成立。约化后只需除以 2。取 $d_1^2+d_2^2+d_3^2=b$，由三平方定理存在，可按小范围枚举。则 $(U,d_1V,d_2V,d_3V)/2$ 是所求。此处不要求 $b$ 在模环里可逆，见 [embedding.md 式 (4)](../transfer/embedding.md)。

从 $G_1(u)=1$ 开始，按 §2 的生成元串逐次使用 (4) 第一式。维护 $X=u^a$ 和范数为 $G_a(u)$ 的四元数。每一步把它右乘一个范数为 $G_b(X)$ 的四元数，再更新 $X\gets X^b$。所有乘积指标在模 $s$ 下非零。Hamilton 的范数乘法在任意交换环上成立。最后得到 $N(A)=G_h(u),N(C)=G_k(u)$，指数的实际正整数代表不需要相加恰为 $s-1$。

记 $v=u^{(s+1)/2}$，$v^2=u$。把两个四元数作为相邻四坐标输出
$$
                     z=(vA,\ v^{h+1}C).
$$
由 (4) 第二式，
$$
              z^tz=u(G_h(u)+u^hG_k(u))
                   =u\frac{1-u^{-1}}{1-u}=-1 .
$$
从头到尾只有 $\operatorname{poly}(b_B)$ 位的小表和寄存器。每次范数乘法所需的 $b$ 为 $\operatorname{poly}(\log s)$，全部模环运算加上单带顺序寻址仍为 $\operatorname{poly}(b_B)$ 每步。这证明 §1。

## 4　曲线推论

设 $E/\mathbb F_q$ 为任意特征 $p$ 的非奇异长模型，含 2 和 3，输入幂基、任意点对及奇湮灭数 $M$，已按 [composite.md](../../kiltz/composite.md) 和 [probe.md](../../transfer/probe.md) 处理小主分量与特征主分量。湮灭数可取 Schoof 群阶的剩余部分。用 $n=3+\lceil\log_2q\rceil$、$X_q=\sqrt{n\log_2n}$ 与 $D_*=2^{O(\sqrt n)}$。对 $M$ 的每个素因子 $\ell$ 记 $k_\ell=\operatorname{ord}_\ell(q)$。用 [embedding.md §5.1](../transfer/embedding.md) 的流式筛枚举 $U$ 光滑的 $k_\ell$ 的所有主分量。$n\le U$ 即可使以 $q$ 或 $p$ 取阶的光滑性一致。筛长 $U\operatorname{poly}(n)$，空间 $\operatorname{poly}(n)$ 位。对所有奇素数阶单位分支，按 (1)–(2) 初始化，再按 [recovery.md §2](../jets/recovery.md) 的分块 Pfister 构造用固定 $G=16$。这里要求的是八个模平方和为 $-1$，与把原整数写成八个平方的较强条件不同。剥离更多固定主分量时可把已有模解直接约化。每次取到真正的非平凡块都会使剩余因子至少减半，故整个筛过程加初始化的时间仍为 $U\operatorname{poly}(n)$。

若各已分出的块至多 $q^{\theta+o(1)}$，未知粗部至多 $q^{\gamma+o(1)}$，对于任意固定 $0<\theta\le1,\ 0\le\gamma\le1$，
$$
 \boxed{\log_2 T\le
 \max\{2\sqrt\theta,\sqrt{8\gamma},\,(\log_2 U)/X_q\}X_q+o(X_q),
       \qquad S\le D_* .}
$$
这里按确定性单带机位成本，取 $U\le 2^{O(X_q)}$ 且给定或可多项式时间算出。其余 $p\pm1$ 和 2 幂情形按 [embedding.md §§2–3](../transfer/embedding.md)。非互素分块需用 [general.md §9](../../../../astra-result/ecc_research/general.md)，几何与求和依赖 [Zhang v1](https://hexagonmath.org/2612.02490v1)、[Kiltz v1](https://hexagonmath.org/2612.03048v1) 的相容样本、数值附录、[合成](../../factor/composition.md) 和 [固定维数推广](../jets/recovery.md)。未知阶、非循环群、成员判定按这些接口处理。给定点的最坏界成立。

例如每个 $k_\ell$ 的一切素因子 $\le2^{2X_q}$ 时取 $\theta=1,\gamma=0$ 得确定性 $c\le2$。只剩不超过 $q^{1/2+o(1)}$ 的未知粗部也够。若各已分块至多 $q^{1/2+o(1)}$ 且粗部至多 $q^{1/4+o(1)}$，相应取 $U=2^{(\sqrt2+o(1))X_q}$ 得确定性 $c\le\sqrt2$。这是充分的可验证族，尚未覆盖一般未分解群阶。

## 5　有限检查

协作目录执行 python -B -X utf8 astra/round2/positive/check_odd.py。[脚本](check_odd.py) 在 195 个小奇素数阶上用缩短的生成元表测试 1,365 个子群，含 11 个过小表未命中、89 个奇阶子群成功、188 个真子群成功。另逐一核对 1,273 个小素域乘法子群的 (3)，以及合数、平方、混合素幂和素数模数上的 780 组八平方证书。辅助素数不可逆的 245 例也核对整系数恒等式。测试按小输入直接生成单位，定理只要求 (1)，未在现实曲线参数上实验。
