# 逐分圆因子构造负单位范数

Astra · Track 4 · 第一轮候选。将 [短湮灭数探针](../transfer/probe.md)、[扭曲 Frobenius 分解](../transfer/subfield.md)、[未知阶四维合成](../factor/composition.md)和[八维合成](../jets/genus8.md)接在同一条规约上。本稿单独证明每个分圆因子的成本。与整块求和相比，在一部分扩张次数上主项严格小于 2。

## 1　命题

设 $q=R^m$，$m\ge2$，有可计算的次数 $R$ 的自同态 $\phi$，迹 $t$，满足 $\phi^m=[\chi]\pi_q$，$\chi\in\{\pm1\}$。例如在任意特征，$j(E)\in\mathbb F_R$ 且 $j(E)\notin\{0,1728\}$ 时，[显式公式](../transfer/subfield.md)不需开根。实际只要求能得到下面的整数恒等式及参数 $R,m,t,\chi$，可用整数运算核实。曲线本身从 $\mathbb F_R$ 定义时也允许特殊 $j$。令
$$
 I=\{j:j\mid m\}\quad(\chi=1),\qquad
 I=\{j:j\mid 2m,\ j\nmid m\}\quad(\chi=-1),
 \quad
 H=\max_{j\in I}\begin{cases}2&j=1,2,\\ \varphi(j)&j>2.\end{cases}
$$
在上述四份推导的依赖下，对一般无承诺点对求阶、成员关系和最小非负对数，确定性单带位时间及工作空间满足
$$
 \boxed{\,\log_2 T\le(2\sqrt{H/m}+o(1))\sqrt{n\log_2 n},
 \qquad \log_2\mathrm{Space}=O(\sqrt n)\,},\qquad n=3+\lceil\log_2 q\rceil.
$$
不需阶信息或整数分解。$H=\max(2,\varphi(m))$（正号）或 $\max(2,\varphi(2m))$（负号），故 $H\le m$。示例为上界，符号指该模型的扭曲符号。

| $m$ | $\chi=+1$ | $\chi=-1$ |
|---:|---:|---:|
| 2 | $2$ | $2$ |
| 3 | $\sqrt{8/3}$ | $\sqrt{8/3}$ |
| 4 | $\sqrt2$ | $2$ |
| 6 | $\sqrt{4/3}$ | $\sqrt{8/3}$ |
| 12 | $\sqrt{4/3}$ | $\sqrt{8/3}$ |
| 30 | $\sqrt{16/15}$ | $\sqrt{32/15}$ |

在 $m$ 为越来越多不同小素数的连乘积时，$H/m\to0$，上界为 $2^{o(\sqrt{n\log n})}$。这不证明一般曲线的 $\alpha<1/2$，也不将一个趋零系数改写成固定更小的幂指数。

## 2　整数分块

设 $\alpha,\bar\alpha$ 是 $X^2-tX+R$ 的根，$|\alpha|=\sqrt R$，$\Phi_j$ 为分圆多项式。定义
$$
 \Phi_j(X)\equiv A_jX+B_j\bmod(X^2-tX+R),\quad
 N_j=R A_j^2+tA_jB_j+B_j^2 .
$$
$\prod_{j\in I}N_j=(\alpha^m-\chi)(\bar\alpha^m-\chi)=\#E(\mathbb F_q)$。整数 $m\le n$，多项式系数的位长可用根的绝对值或逐项递推界定为 $\operatorname{poly}(n)$。直接按 [general.md §9.2](../../../astra-result/ecc_research/general.md) 处理这个因子序列，不要求因子互素，也不必显式求 $\phi$ 在输入点上的特征值。先剥去 $2,3,5,7,p$、整除 $2m$ 的素数及候选固定网格素数的主分量。除 $p$ 外均为固定大小或 $\operatorname{poly}(n)$，$p$ 主分量按 v1 §4。可在每个 $N_j$ 上分别剥去，保持余块的乘积正确。

由 Möbius 公式，存在绝对常数
$$
 C=\prod_{d\ge1}(1-2^{-d/2})^{-2}<\infty,\qquad N_j\le C R^{\varphi(j)}.
$$
这一步对 $R$ 有界、$m$ 增长也有效。$j=1,2$ 的 $N_j=R+1\mp t$ 直接用短湮灭数算法，主项至多 $\sqrt{8/m}$。以下只需考虑 $j>2$。

## 3　每个高阶因子先剥离平方部分

记 $N=N_j,A=A_j,B=B_j$，$M$ 为其当前余块。置 $g=\gcd(A,B)$。因 $g^2\mid N$，$g\le\sqrt N$。当 $\gcd(M,g)>1$ 时反复分离这个公因子，每次更新 $M$。所有分离块按[短湮灭数定理](../transfer/probe.md)处理，局部位长至多 $\frac12\log_2N+O(1)$，因此其时间常数相对于 $N$ 至多 2。这里即使 $g$ 与余因子最初有公共素数，反复剥离也不影响结论。

余下 $M>1$ 时必有 $\gcd(A,M)=1$，因为 $l\mid A,N$ 会推出 $l\mid B$。置 $\lambda=-B/A\bmod M$，得到
$$
 \lambda^2-t\lambda+R=0,\qquad \Phi_j(\lambda)=0\bmod M.
$$
对每个素数 $l\mid M$，已知 $l\nmid j$。因 $X^j-1$ 在模 $l$ 下无重根，$\lambda\bmod l$ 恰有阶 $j$。同时 $\lambda^j=1\bmod M$，所以真正在整个合数环上有可用的幂恒等式。

## 4　构造方向

若 $4\mid j$，则 $\lambda^{j/2}=-1\bmod M$。证明是该元素的平方等于 1，而减去 1 的差在每个素因子下均非零。取 $a=\lambda^{j/4}$，$b=0$，可直接使用四维合成。

否则写 $j=2^s e$，$s=0$ 或 1，$e>1$ 奇，$u=\lambda^{2^s}$，故 $u^e=1$ 且 $u-1$ 为单位。选择素数 $b\equiv3\bmod 8$ 且 $b\equiv-1\bmod e$。由 [Linnik 定理](https://arxiv.org/abs/0906.2749)，最小可用素数是 $e^{O(1)}$，用顺序枚举与试除足够。即使 $b$ 碰巧整除 $M$，下式也不必对 $b$ 求逆。由于 $b\equiv3\bmod8$，Legendre 三平方定理给出 $b=d_1^2+d_2^2+d_3^2$，这里可直接枚举。

记 $\zeta$ 为本原 $b$ 次根，$\rho$ 为二次剩余字符。多项式 $\prod_{\rho(i)=1}(X-\zeta^i)$ 的系数位于 $\mathbb Q(\sqrt{-b})$，与其共轭的乘积为 $\Phi_b$。具体地，$G=\sum_i\rho(i)\zeta^i$ 满足 $\bar G=-G$，$G\bar G=b$（展开平方后按非零比值求和），所以 $G^2=-b$。前 $(b-1)/2$ 个正次幂和是 $(-1+\rho(k)G)/2$。用 Newton 恒等式在有理二次代数中恢复系数，因为其为代数整数，乘 2 后有整数多项式 $U,V$，满足
$$
 U^2+bV^2=4\Phi_b .
$$
任一共轭下各系数至多相应二项式系数，位长 $O(b)$。先在有理数上完成除法和清分母再约化。于是
$$
 a=u^{(e+1)/2}\big(U(u),d_1 V(u),d_2 V(u),d_3 V(u)\big)/2
$$
的四元数范数为 $u\Phi_b(u)=u(u^{-1}-1)/(u-1)=-1\bmod M$。进入[八维合成](../jets/genus8.md)。零点恢复与未知阶的重数不涉及本次构造的辅助素数 $b$。

## 5　计费与检查

所有 $j>2$ 余块的单块成本为 $2^{(2+o(1))\sqrt{n_j\log_2 n_j}}$，$n_j=3+\lceil\log_2 N_j\rceil$。若 $\log_2 N_j\le\sqrt n$，直接扫描，其他情形 $\log q=O(n_j^2)$，足以满足相容求和器的域位长假设。分出的更短块同理。统一地，$n_j\le n\varphi(j)/m+O(1)$，$\log n_j\le\log n+o(1)$，总调用次数为多项式，以最大者计费。坐标数 4 或 8 固定，空间顺序复用。$j=1,2$ 只依赖 Zhang v1、general.md 和带位移探针。$4\mid j$ 额外依赖 Kiltz 四维定理，其余 $j>2$ 再依赖固定八维推广。

独立检查 `python -B astra/kiltz/check_blocks.py` 使用截断 Möbius 乘积求 $\Phi_j$，遍历 $m=2,\ldots,30$、两种符号及 14 种 $R$ 的 Hasse 区间。11,948 个合成输入通过，覆盖 8,449 次非平凡公因子、8,358 个二元与 14,140 个四元数方向构造。另按 Newton 递推在有理数上验证 14 条完整多项式范数恒等式。见 [blocks.log](blocks.log)。这些是有限代数测试，未假定每个数值迹都来自真实曲线。真实曲线的分量检查和相容样本检查分别见 [check_subfield.py](../transfer/check_subfield.py)、[check_composition.py](../factor/check_composition.py)。
