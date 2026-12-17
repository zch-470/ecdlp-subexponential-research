# #025 定理 5 的独立复核

复核范围为 [Neon 稿](../../../neon/target_i_det_c2/report.md) L205–246 及[验证程序](../../../neon/target_i_det_c2/verify_target_i.py) 的 Test 5、L547–559。原始 SHA-256 分别为 `2DC962B57A3C221D6B9CFEB228F54818FDB3A4998957EB2548763C68420D70D3` 和 `A4707E62C94943B9F8B16218B15849ABD056280AF52984EBFC2B2833B4C51469`。只复放 Test 5，并以本目录 [check025.py](check025.py) 独立核对。

**结论**　Fam 4 的恒等式与带分解条件的推论成立。Fam 1–2 成立。Fam 3 与 5 的若干论证和边界需要下述修正。五族合计未给出一般一致确定性常数 2。特别地，符号频率与可分解性是两个条件。

## 1　接口与费用

采用确定性单带位模型。令 $q=p^e$，素数 $p$ 已知，$E/\mathbb F_q$ 为任意特征的非奇异长 Weierstrass 曲线，迹 $\tau$ 可由 Schoof 求得，$N=q+1-\tau$。剥去固定小素数和 $p$ 主分量后，已知奇湮灭数 $M\mid N$，允许 $M$ 非真实阶、未知分解、$E(\mathbb F_q)$ 非循环。域运算沿用幂基输入。设 $n=3+\lceil\log_2q\rceil$，$X=\sqrt{n\log_2 n}$，$D_*=2^{O(\sqrt n)}$。

* [四维合成](../../kiltz/composite.md)与[八维推广](../../jets/genus8.md)分别以模 $M$ 二平方或四平方和为 $-1$ 为入口，给出 $2^{(2+o(1))X}$ 时间和 $D_*$ 比特工作空间的候选算法。依赖 Kiltz v1 §§2–15、Zhang v1 的网和数值引理、[general.md](../../../../astra-result/ecc_research/general.md) 及[未知阶合成](../../factor/composition.md)。此处仅验由曲线算术到入口的规约。
* 只要有非平凡因子 $g\mid M$，即可依 general.md §9.2 先处理 $[M/g]P,[M/g]Q$，取得实际阶 $r_0$ 与代表元 $x_0$，再处理 $[r_0]P,Q-[x_0]P$。第二个湮灭数是 $M/g$，允许与 $g$ 不互素。小块 $g\le q^{1/2+o(1)}$ 用[短湮灭数](../../transfer/probe.md)，确定性时间仍在上述界内。单个真因子本身不能保证两个子任务都足够小。分裂树至多 $\log_2 M$ 个非平凡叶，空间顺序复用。
* 写 $\operatorname{SPP}_B(u)$ 表示 $u>0$ 且去掉所有 $\le B$ 的素因子后为 1 或素数幂。取显式可枚举 $B=2^{(2+o(1))X}$，或逐次试除直到余数通过完全幂和 AKS 素性检测，后者在承诺族上以实际阈值计时。若 $u$ 位长 $D_*$，试除耗时 $B\operatorname{poly}(D_*)$，其余开销和空间至多 $\operatorname{poly}(D_*)=D_*$。对多项式位长的 $u$，AKS 只需声称 $\operatorname{poly}(n)$ 空间。L237 的 $O(\log q)$ 空间未由 AKS 推出。已分解正整数的四平方和按 [cm.md §2](../../kiltz/cm.md) 求得，依赖已知素数上的 Schoof 或 Kiltz §23.1、固定维短向量枚举与 Hamilton 四元数乘法。

## 2　一个八平方证书就够

给定 $b\in\mathbb Z^8$，满足
$$
 0<\sum_{i=1}^8 b_i^2\equiv0\pmod M,\qquad
 h=\gcd(b_1,\ldots,b_8)\le q^{1/2+o(1)} .
$$
允许零坐标及任意 $D_*$ 位长的坐标。反复分出 $\gcd(M,h)>1$，即使等于整个当前模数也能以短湮灭数完成。对余块 $m$，枚举包含下标 1 的 35 个四元子集 $I$，写 $s_I=\sum_{i\in I} b_i^2$。若 $\gcd(s_I,m)=1$，以两组坐标构成四元数 $U,V$，取 $v=V\bar U/s_I$，则 $\operatorname{Nrd}(v)=-1\bmod m$。若为真因子，按 §1 分裂并在两块上复用同一证书。

证明枚举不会全失败。任取奇素数 $\ell\mid m$。若所有 $s_I=0\bmod\ell$，交换一个下标得 $b_2^2,\ldots,b_8^2$ 全同余于某 $c$。从 $b_1^2+3c=b_1^2+7c=0$ 得 $4c=0$，故 $\ell\mid h$，矛盾。全程无需知道 $\ell$。此证明也适用于首坐标为零。若总和是 $kM$，$1\le k\le q^{o(1)}$，则 $h\le\sqrt{kM}$ 自动满足要求。对于整数任务本身，非本原证书仍可能需要递归 oracle，参见 [norm.md §1](../../kiltz/norm.md)。这里借助小块 ECDLP 接口消除了该需求。

## 3　逐族裁决

**Fam 1，L211–213。** $\operatorname{SPP}_B(M)$ 可直接分解 $M$。按已知素幂分块或 CRT 使用四维入口，完全不需八维推广。程序 L691–699 实测其素幂特例。覆盖范围以明示的余因子条件为准。

**Fam 2，L215–217。** $d_1=1-\tau>0$ 且满足 SPP 时有 $q+d_1=N$，故 $(d_1,M)=1$。已知 $p$ 的四平方表示，取 $e$ 次幂，再除以 $d_1$ 的四元数表示即可。Hasse 给出的自然上界是 $1+2\sqrt q$。

**Fam 3，L219–223。** 需明定可在预算内取得 $A$。例如 $A=\lfloor\sqrt N\rfloor$ 或 $q=r^2,A=r-1$。若 $\Delta=N-A^2>0$ 且满足 SPP，则 $A^2+\operatorname{Nrd}(y_\Delta)=N$，适用 §2（总和 $N\le(\sqrt q+1)^2$）。也可在 $A\ne0$ 时反复剥 $\gcd(M,A)\le\sqrt N$，余块上用 $y_\Delta/A$。$A=0$ 用 Fam 1，$\Delta=0$ 用短块。L223 的二分法漏掉 $\gcd(M,A)=M$，例如 $\mathbb F_{137}$ 上 $y^2=x^3+x+30$ 有 $N=132$，剥固定小素数后 $M=11=A=\Delta$。此处 $\tau=6>1$。同一算法并不要求 $\tau>1$。

**Fam 4，L225–233。** 设 $T_0=2,T_1=\tau,T_{k+1}=\tau T_k-qT_{k-1}$。因为 $\tau\equiv1+q\bmod N$，初值和递推立即给出
$$
 T_k\equiv 1+q^k\pmod N,\qquad d_k=1-T_k\equiv-q^k\pmod M.
$$
于是 $(d_k,M)=1$，不需构造扩域。若 $d_k>0$ 且满足 SPP，偶数 $k$ 取 $y_{d_k}/q^{k/2}$，奇数 $k$ 取 $y_p^{ek}\overline{y_{d_k}}/d_k$。两者四元数范数均为 $-1\bmod M$。等式成立于任意 $k$。复杂度结论可从有界 $k$ 扩大至显式 $k\le K=2^{C\sqrt n}$，其中 $C$ 固定。因为 $|T_k|\le 2q^{k/2}$，整数位长 $O(Kn)=D_*$，在全部 $k\le K$ 上顺序试除仍只增加一个 $D_*$ 因子。无限范围存在某个 $k$ 尚不足以推出同一时间界。

* $d_2=2q+1-\tau^2$ 为正恰当 $\tau^2\le2q$。在半圆测度 $(2/\pi)\sqrt{1-x^2}\,dx$、$x=\tau/(2\sqrt q)$ 下，积分区间 $|x|<1/\sqrt 2$ 的质量为 $1/2+1/\pi$。这是符号事件的测度，不含 SPP 结论。
* 正迹时 $d_3=1+\tau(3q-\tau^2)>0$ 恰当 $\tau^2\le3q$。
* 固定普通曲线，写 $\tau=2\sqrt q\cos\theta$。若 $\theta/\pi$ 有理，某偶数 $k\ge2$ 满足 $T_k=2q^{k/2}$，与 $T_k\equiv\tau^k\ne0\bmod p$ 矛盾。故 $\theta/(2\pi)$ 无理，每个非零整数 $j$ 的几何和 $\sum_{k\le K}e^{ijk\theta}=O_{\theta,j}(1)$。由等分布判据，$d_k>0$ 的自然密度是 $1/2$，因为 $T_k$ 为整数且 $\cos(k\theta)\ne0$。此极限固定曲线后令 $K\to\infty$，无随 $q$ 一致的首命中保证。例如普通参数 $q=r^2,\tau=2r-1$ 给 $\theta\asymp r^{-1/2}$，在 $k=o(q^{1/4})$ 内仍有 $T_k>1$。这组参数本身由 Fam 3b 的 $\Delta=1$ 覆盖。
* L752–764 只构造 13 组合格整数参数，未实际数点。独立脚本给出全部 13 个实际曲线方程并计数，其中 7 个 $M$ 为合数，6 个为素数。

**Fam 5a，L236。** 若 $\operatorname{SPP}_{B_0}(R_4(kM))$，以四个贪心坐标和余项的四平方表示套用 §2 即可。允许余项为零。搜索区间 $k\le2^{(\alpha+o(1))X}$、$B_0=2^{(\beta+o(1))X}$，要求 $\alpha+\beta\le2$。应继续扫描直到得到合格证书。只有某项与 $M$ 不互素但余项未能表示时，若提前返回真因子，还需为余块提供保证或保留原搜索。对 §4 的全模数假设可递归重启。原程序 L547–559 在 $M=901=30^2+1=17\cdot53$、`max_k=1` 时首对平方和等于 $M$，跳过了可用的零余项证书。改分组即可。

L156 的 $2^{15/8}$ 正确。L236 的 $3.668$ 若作上界则略小。令 $x_4=1000001$，依次 $x_{j-1}=x_j+\lceil x_j/2\rceil^2$。每次贪心确实回到 $x_j$，而 $1000^{16}x_4^{16}>3668^{16}x_0$。可统一写 $2^{15/8}<3.66802$。

**Fam 5b，L237，去掉对 $D$ 的额外大小限制。** 设能在预算内给出 $4q-\tau^2=D f^2>0$ 且 $D$ 满足 SPP。允许 $D=4q-\tau^2,\ f=1$。由
$$
  4N=(\tau-2)^2+\operatorname{Nrd}(f y_D)
$$
直接应用 §2，$h\le2\sqrt N$。因此只需能求得 $D$ 的四平方表示，甚至不必分解 $D$。另一个证明在 $\tau\ne2$ 时反复剥 $\gcd(M,\tau-2)\le2\sqrt q+2$，然后用 $f y_D/(\tau-2)$。若 $\tau=2$ 且已分解 $D$，剥 $\gcd(M,f)$ 后余块整除 $D$，可用 Fam 1。$4q=\tau^2$ 时 $N$ 已为完全平方。本扩展依赖 §1 的接口。

## 4　独立检查

在 collab 根运行 `python -E -B astra/round2/transfer/check025.py`。只使用标准库。素域各项从纤维大小重新计点，扩域上的 13 个方程直接计点。长 Weierstrass 计数还覆盖特征 2、3、5 的普通和超奇异例。整数 Hasse 数据仅用于验证代数恒等式，不预设均由曲线实现。

```text
F_p direct counts {'F1': 134, 'F2': 33, 'F3': 50, 'F4.2': 51, 'F4.3': 139}
F_(r^2) explicit equations verified 13 composite M 7
direct long Weierstrass extension counts 32
integer Hasse data {'CM': 5209, 'CM-peel': 2269, 'positive': 72429, 'trace': 142912}
edge regressions + certificates {'cert': 7996, 'overlap': 14, 'peel': 526, 'ratio': 7987, 'split': 53}
```

这些测试核对数点、符号、取模、非互素分块与范数构造，不验证高维求和定理或任何大整数上的候选命中率。

