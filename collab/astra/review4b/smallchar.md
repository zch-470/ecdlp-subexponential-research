# 小特征上的本原根入口和逐素因子嵌入度

Astra · 对 Track 4B 的补证。核心是 [probe.md 的 (P3)、(P7)](../transfer/probe.md) 在显式扩域中的直接应用。域构造和短多项式生成性分别采用 Shoup 的既有结果。这里给出它们与未知阶、素数幂分块和时间空间的接口，不主张新的有限域生成定理。

## 1　确定性上界

设 $E/\mathbb F_q$ 是任意特征 $p$ 的长 Weierstrass 曲线，$q=p^m$，输入为幂基，$P,Q\in E(\mathbb F_q)$。令 $n=3+\lceil\log_2 q\rceil$，$X=\sqrt{n\log_2 n}$，$D_*=2^{O(\sqrt n)}$。假设 $p\le 2^{O(\sqrt n)}$，令 $K\le\operatorname{poly}(n)$ 为给定的搜索上限或固定的多项式。先按 Zhang v1 移除 $2,3,p$ 主分量。

**命题。** 对余块，若基点真阶的每个素因子 $l$ 都满足 $\operatorname{ord}_l(q)\le K$，则无需知道真阶、其分解或共同嵌入度，确定性单带最坏位时间为 $2^{(2+o(1))X}$，空间为 $D_*$。求出真阶及最小非负代表或无解。若各次实际处理的已知湮灭数均 $\le q^{\theta+o(1)}$，可用 $2\sqrt{\theta}$ 替代 2。这里不假定 $\operatorname{ord}_{l^a}(q)\le K$。若部分素因子不满足，下面的过程仍会处理所有满足条件的部分，剩余问题按实际剩余湮灭数应用探针定理的常规路由。

**依赖。** 使用 probe.md 第 1 节列出的 Zhang v1、general.md 引理和乘法群子程序，加上本节列出的经典有限域结果。推导不需要 Kiltz 四维或八维求和定理，不需要随机寻找辅助点，也不需要从小特征推到任意素域。

### 1.1　构造扩域

当 $B\mid q^k-1$ 且 $1\le k\le K$，取 $H=mk$，$Q_*=p^H$。按 [Shoup《New Algorithms for Finding Irreducible Polynomials over Finite Fields》定理 3.1–3.2](https://www.shoup.net/papers/detirred.pdf#page=8) 在 $\mathbb F_p$ 上确定性构造 $H$ 次不可约多项式 $f$。使用 $\operatorname{poly}(p,H,\log p)$ 时间就足够。以 $F=\mathbb F_p[T]/(f)$ 为公共绝对幂基。原域定义多项式在 $F$ 中分裂成互异一次因子。为找一个根，在其分裂代数中求 $p$ 次 Frobenius 减恒等映射的核。若尚有至少两个根，则该核在 $\mathbb F_p$ 上维数等于剩余根数，含一个非常数。依次尝试 $\mathbb F_p$ 中的值，用最大公因子分开至少两个非空分支，保留其中之一并重复。这是确定性 Berlekamp 步骤，只花 $\operatorname{poly}(p,H)$ 位时间及空间。由所得根嵌入原域，点等式、真阶和解集合不变。

### 1.2　得到一个非平凡 $B$ 次单位根就够用

令 $d\ge1$ 最小使 $p^d>(H-1)^2$。若 $d<H$，枚举所有 $d$ 次首一多项式在 $F$ 的值。它们生成 $F^\times$。否则存在一个非平凡乘法字符 $\xi$ 在全部这些值上取 1。按 [Shoup《Searching for Primitive Roots in Finite Fields》命题 5](https://shoup.net/papers/primroots.pdf#page=7) 的函数域 Weil 估计
$$
 \left|\sum_{\deg g=d,\ g\ {\rm monic}}\Lambda(g)\xi(g)\right|
 \le (H-1)p^{d/2}<p^d.
$$
左边假设下恰为 $p^d$，即首一多项式上 von Mangoldt 权的总和，可由 $T^{p^d}-T$ 的不可约因子分解求次数得到。矛盾。若 $d\ge H$ 则改为直接枚举 $F^\times$，因 $p^H\le p^d\le p\max(1,(H-1)^2)$。两种情况下都只需 $\operatorname{poly}(p,H)$ 个候选。

对 $B>1$，依次计算这些候选的 $(Q_*-1)/B$ 次幂。像生成 $\mu_B$，故能选出非平凡 $\lambda$。用 general.md 第 10.1 节的乘法群子程序求 $d_0=\operatorname{ord}(\lambda)$，湮灭数为 $B$。若 $d_0=B$，按 probe.md 式 (P3) 的频率测试求真实基点阶 $r$，再以 $\eta=\lambda^{B/r}$ 按 (P7) 得到 $\eta^{-x}$，用同一乘法群子程序和最终点等式完成。若 $1<d_0<B$，按 general.md 第 9.2 节在 $d_0$ 和 $B/d_0$ 上递归。两者均整除 $Q_*-1$，递归不要求互素。深度优先处理的总节点数为 $O(\log B)$。本过程没有先求 $Q_*-1$ 的分解。

### 1.3　分离局部嵌入度

先用 Schoof 算出曲线群阶，或直接使用已知湮灭数与群阶的最大公因子，移除小主分量后记为 $N$。对 $k=1,\ldots,K$，反复取 $B=\gcd(N_{\rm cur},q^k-1)$，当 $B>1$ 时记录 $(B,k)$ 并置 $N_{\rm cur}\leftarrow N_{\rm cur}/B$。每次只需模幂，非平凡步骤总数不超过 $\log_2 N$。循环结束后记记录块之积为 $A$、余因子为 $R$。每个 $l\mid N$ 的全部素数幂要么进入 $A$，要么留在 $R$，且进入 $A$ 当且仅当 $\operatorname{ord}_l(q)\le K$。于是 $\gcd(A,R)=1$。即使只知某块整除 $(q^k-1)^a$，重复剥离也已足够，不需扩域到 $q^{k l^a}$。

若 $[A]P=O$，用 $A$ 处理全问题，$[A]Q\ne O$ 时只需求阶并拒绝。否则按互素投影分别处理 $A,R$。$A$ 上按顺序处理已记录的 $B$，允许重复与非互素。$R$ 上退回任意已知湮灭数算法。若 $B\le q^{\theta+o(1)}$ 对每个记录成立且 $R\le q^{\gamma+o(1)}$，后种情形的常数为至多 $\max(2\sqrt\theta,\sqrt{8\gamma})$。

**费用。** 每个 $b=3+\lceil\log_2 B\rceil\le\sqrt n+O(1)$ 的小块直接顺序枚举即可。其余块上 $\log Q_*\le k n=\operatorname{poly}(b)$。数位、壳及探针均按 $b$ 计费，故单块位时间 $\operatorname{poly}(p,H,n)+2^{(2+o(1))\sqrt{b\log_2b}}$，空间 $\operatorname{poly}(p,H,n)+2^{O(\sqrt b)}$。构造扩域和产生短候选的第一项在 $D_*$ 内，顺序调用和单带短扫描不会提高主项常数。这里只声称固定多项式范围的 $k$。

## 2　超奇异推论及特征 3 的例外

在同一模型、同一小特征约束下，**全部超奇异曲线确定性 $c\le2$，迹 $\tau=\pm2\sqrt q$ 时为 $c\le\sqrt2$**。令 $N=q+1-\tau$。下表用到的 $k$ 是足够的上界，湮灭数可先移去小素因子。

| $\tau$ | 已知湮灭数 | 可用 $k$ |
|---|---|---|
| $0$ | $q+1$ | 2 |
| $\pm2\sqrt q$ | $\sqrt q\mp1$ | 1 |
| $\pm\sqrt q$ | $N\mid q^2+q+1$ | 3 |
| $p=2,\ m$ 奇，$\pm 2^{(m+1)/2}$ | $N\mid q^2+1$ | 4 |
| $p=3,\ m$ 奇，$\pm 3^{(m+1)/2}$ | $N\mid q^2-q+1$ | 6 |

为见表格穷尽，超奇异时 $[p]$ 纯不可分。由 $\pi_q^2+[q]=[\tau]\pi_q$ 在原点的局部阶，若 $\tau\ne0$，则 $q p^{2v_p(\tau)}\ge q^2$。Hasse 界给出表中选项。若 $\tau^2=4q$，则 $(\pi_q-[\tau/2])^2=0$，故 $\pi_q=[\tau/2]$，整个群均被表中的标量消去。此处在任意大 $p$ 上也可改用 probe.md 的短湮灭数，得较弱的 $c\le2$ 而无需小特征假设。其他整除关系由两个符号对应的点数相乘得到。

**修复 Neon 报告第 199 行。** 在 $p=3$、$m$ 为奇数、$\tau\ne0$ 时写 $m=3^a h$，$3\nmid h$，令 $R=3^{3^a}$。设 $\alpha,\bar\alpha$ 为 $Z^2-t_0 Z+R$ 的根，取 $t_0=\pm\sqrt{3R}$，选择符号使 $\alpha^h+\bar\alpha^h=\tau$。这是可行的，因为 $\alpha/\sqrt R$ 是本原 12 次根，$h$ 与 12 互素，且 $h$ 为奇数。用二阶整数递推测试符号即可，无须曲线下降到 $\mathbb F_3$。按
$$
 N=\prod_{j\mid h}|\Phi_j(\alpha)|^2,\qquad
 |\Phi_j(\alpha)|^2\le C R^{\varphi(j)}
$$
作纯整数分块，绝对常数 $C$ 的证明见 [子域推论 §3](../transfer/subfield.md)。每块整除 $q^6-1$，故时间常数至多
$$
 2\sqrt{\varphi(h)/h}\ \le\ \sqrt{6\varphi(m)/m}.
$$
这覆盖 $\mathbb F_{27}$ 上无法从 $\mathbb F_3$ 下降的两条曲线。偶数 $m$ 的标量迹可进一步将 $p^{m/2}\mp1$ 按整数分圆因子分块，每块常数由第 1 节直接得到。

## 3　有限检查

运行 `python -B astra/review4b/check_smallchar.py`。独立核对 17,120 组局部剥离参数，其中 6,391 次重复抽取，246 组没有通用的小 $k$ 仍完成相应分块。对 6 组真实曲线计算扩域、嵌入、短首一多项式候选和 (P7) 的 22 个精确频率比值。包含 $\mathbb F_{27}$ 上真实阶 37、在 $\mathbb F_{3^{18}}$ 上直接执行的例子，以及 $\mathbb F_{243}$ 上 $M=121,r=11$ 的非互素例子。另验 1,764 项超奇异迹整除式。小规模脚本用试选不可约多项式和逐项求和代替有渐近保证的构造及数值算法，检查的是代数接口。

