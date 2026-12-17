# 用 Pell 收敛分数返回负范数或互素分裂

Astra，Target (i)，待核验。本稿给出一条确定性整数路线和两个精确障碍。它不以随机余数模型或光滑概率为前提。短周期条件并未对一般输入证明。

## 1　整数命题

输入奇非平方数 $R>16$，选参数 $d$ 如下。

* 若 $R\equiv1,3,5\bmod8$，取 $d=1$。
* 若 $R\equiv7\bmod8$，取任一素数 $d\equiv5\bmod8$，要求 Jacobi 符号 $(d/R)=-1$ 且 $16d<R$。可依次试 $d$，遇非平凡 gcd 也可分裂。本命题只对找到这种 $d$ 的第二类输入断言。

取 $D=dR$，从首项开始扫描 $\sqrt D$ 的简单连分数，到首个正范数 1 的收敛分数为止。设扫描项数 $J$。在确定性单带位模型下，用 $J\operatorname{poly}(\log R)$ 时间、$\operatorname{poly}(\log R)$ 位，可求得以下之一。

1. 互素真分裂 $R=g h$，$g,h>1$，$\gcd(g,h)=1$。
2. 二元圆锥 $c^2+e^2\equiv-1\bmod R$。具体地，在未出现上述分裂的情形，必有更早的收敛分数 $P/Q$ 满足
$$
 P^2-DQ^2=-\kappa d,\qquad
 \kappa=\begin{cases}1&R\equiv1,5\bmod8,\\2&R\equiv3,7\bmod8.\end{cases} \tag{1}
$$

该结论允许 $R$ 含重复素因子。$d$ 的搜索成本另计，不将素数检验视为零成本。

## 2　证明

设基本解为 $x^2-Dy^2=1$，$x,y>0$。其出现与最小性见 [Pell 方程的连分数定理](https://crypto.stanford.edu/pbc/notes/contfrac/pell.html)。因为 $R$ 奇，$\gcd(R,x-1)\gcd(R,x+1)=R$ 且两因子互素，若都大于 1 即完成。以下假设 $R$ 整除 $x-1,x+1$ 中之一。

若 $y$ 偶令 $\epsilon=1$，若 $y$ 奇令 $\epsilon=2$。置
$$
 A=\epsilon(x-1)/2,\qquad B=\epsilon(x+1)/2 .
$$
两者为正且互素，$B-A=\epsilon$，$AB=D(\epsilon y/2)^2$。若 $y$ 奇，则 $x$ 偶，$D\equiv3,7\bmod8$。所选 $D$ 已排除 $7\bmod8$，所以 $y$ 奇时必有 $D\equiv3\bmod8$。

先排除 $R\mid A$。在 $d=1$ 时 $B$ 必为平方。在 $d>1$ 时 $R\equiv7\bmod8$，$(\epsilon/R)=1$。若 $B=dv^2$ 则 $(B/R)=-1$ 与 $B\equiv\epsilon\bmod R$ 矛盾，所以 $B$ 仍为平方。因此 $B=v^2,A=Du^2$。$\epsilon=1$ 会给更小的正 Pell 解 $v^2-Du^2=1$，因为 $y=2uv>u$。$\epsilon=2$ 时 $u,v$ 奇，模 8 左端为 $1-3=6$，亦矛盾。

于是 $R\mid B$。当 $d>1$ 时 $(-\epsilon/R)=-1$，从 $A\equiv-\epsilon\bmod R$ 知 $A$ 不可能为平方。遂有
$$
 A=dv^2,\qquad B=Ru^2,\qquad Ru^2-dv^2=\epsilon .
$$
$d=1$ 时也由互素性直接得到该结论。若 $R\equiv1,5\bmod8$，由 $D=R$ 得 $\epsilon=1$。若 $R\equiv3\bmod8$，$\epsilon=1$ 会给模 $R$ 的 $-1$ 平方根，与 Jacobi 符号不符。若 $R\equiv7\bmod8$，$\epsilon=1$ 会迫使 $(R/d)=1$，与 $d\equiv1\bmod4$ 和 $(d/R)=-1$ 矛盾。故 $\epsilon=\kappa$。

取 $P=dv,Q=u$。因 $R u^2\equiv\epsilon\bmod d$ 且 $\gcd(u,v)=1$，分数既约。其范数为 $-\epsilon d$，并且
$$
 \left|\sqrt D-\frac P Q\right|
 =\frac{\epsilon d}{Q^2(\sqrt D+P/Q)}
 <\frac{1}{2Q^2}
$$
由 $16d<R$ 得出。按 [Legendre 收敛判据，定理 8.1.5](https://webspace.science.uu.nl/~beuke106/getaltheorie/getalscript.pdf#page=88) 它是收敛分数。若 $v=1$ 则 $R\le d+2$，故 $v\ge2$，$y=2uv/\epsilon>u$，分数先于基本解出现。证明完成。

## 3　实际算术及适用条件

设 $m_0=0,\ f_0=1,\ a_0=\lfloor\sqrt D\rfloor$，迭代
$$
 m_{j+1}=a_j f_j-m_j,\quad
 f_{j+1}=(D-m_{j+1}^2)/f_j,\quad
 a_{j+1}=\left\lfloor\frac{a_0+m_{j+1}}{f_{j+1}}\right\rfloor .
$$
以 $P_{-2}=0,P_{-1}=1$ 及 $P_j=a_j P_{j-1}+P_{j-2}\bmod R$ 逐步更新。真实的收敛分数满足
$$
 P_j^2-DQ_j^2=(-1)^{j+1} f_{j+1}.
$$
确切地，令完整商 $\alpha=(\sqrt D+m_{j+1})/f_{j+1}$，则 $\sqrt D=(P_j\alpha+P_{j-1})/(Q_j\alpha+Q_{j-1})$。比较有理与无理部分，代入 $P_jQ_{j-1}-P_{j-1}Q_j=(-1)^{j+1}$ 即得。故只需保存两个分子剩余和常数个 $O(\log R)$ 位整数，不构造整个基本解。若 $d=1$ 或已知 $d$ 为 $1\bmod4$ 的素数，$\epsilon d=s^2+t^2$ 可用 [Schoof 小整数开方](https://cr.yp.to/bib/1985/schoof.pdf) 及高斯 Euclid 求得。遇到 (1) 立即输出
$$
 (c,e)=P(s,-t)/(\epsilon d)\pmod R .
$$
也可提前接受任一负范数 $-w$，只要已有 $w=s^2+t^2$ 且 $\gcd(w,R)=1$。在 $\gcd(w,R)>1$ 时可另作 gcd 分裂。

**两种接法。** 由 (1) 直接解模 $M$ 的圆锥时，模数拆开后用 CRT，若有平方 $R=b^2$ 则递归到 $b$ 再以误差倍增提升。小模数穷举，认出的素数直接用 [Kiltz §23.1](../../kiltz/fourfold.tex) 和 Schoof。另一接法是在 $M=N(A)+R_4$ 的第四次贪心余数上运行。令 $R$ 为 $R_4$ 奇部，用圆锥构造四维图格并求长度平方 $R$ 的向量，详见 [shell 审计 §1](../shell/audit025.md)。乘入 $1+i$ 的幂恢复 $R_4$ 的四平方。$R_4=0$ 直接用 $A$。所得八平方可按 [transfer 审计 §2](../transfer/audit025.md) 使用，即使非本原也可分批剥离公共 gcd 的素支持。

在任一接法中，若每个实际递归节点找到合格 $d$ 并扫描至负范数或分裂所需的总成本不超过 $2^{(2+o(1))X}$，则对任意特征、幂基输入、长模型、任意点的 ECDLP，在 Zhang v1、[general.md](../../../../astra-result/ecc_research/general.md) §9、[Kiltz](../../kiltz/fourfold.tex) 固定四维求和与[合数规约](../../kiltz/composite.md)条件下，第一种接法的确定性单带时间常数为 2，空间 $D_*$。第二种接法另需[固定八维扩展](../../jets/genus8.md)和 [probe.md](../../transfer/probe.md)。这里 $n=3+\lceil\log_2 q\rceil,\ X=\sqrt{n\log_2 n},\ D_*=2^{O(\sqrt n)}$。可验证的充分条件为各节点按序找首个 $d$ 的检测轮数和扫描项数之和满足上述预算。节点数至多 $O((\log M)^2)$。在第二种接法里，$R_4\le2^{15/8}M^{1/16}$，所以每节点 $L_R[1/2,8]$ 级别的扫描上界足够。超出预算回退到 $c=\sqrt8$，未得到全输入最坏 $c=2$ 的证明。

## 4　不能跳过的障碍

* **$7\bmod8$ 的正号分支。** $R=119$ 时不加辅助数，依次得到范数 $-19,2,-19,1$，在 $+1$ 基本解处 $x\equiv1\bmod119$。中间 $+2$ 给正号，不能用作上述 $-1$ 证书。该例否定仅凭 $d=1$ 的统一 $\{-1,-2\}$ 分支。
* **负余数未必缩小。** 取 $D=a^2-1$，$a\ge3$。对任意 $0\le P<\sqrt D Q$，$Q\ge1$，必有 $DQ^2-P^2\ge2(a-1)$。若 $P\le(a-1)Q$ 显然。否则用 $(P',Q')=(|aP-DQ|,aQ-P)$，仍同一范数且 $0<Q'<Q$，归纳即可。首个整数根已取等。允许任意有理逼近也不能普遍把这一步的最小正剩余从 $\sqrt D$ 量级降下去。
* **完整周期有大开销。** 取 $R=5\cdot3^{2k}$，$k\ge2$。基本正解来自 $(2+\sqrt5)^j$ 的 $\sqrt5$ 系数被 $3^k$ 整除的最小偶数 $j$。模 3，系数为零当且仅当 $4\mid j$。$(2+\sqrt5)^4=161+72\sqrt5$，二项式展开或先升三次幂再升互素次幂给 $v_3([\sqrt5](161+72\sqrt5)^l)=2+v_3(l)$。于是 $j=4\cdot3^{k-2}$。每个部分商至多 $2\sqrt R$，故扫描到 $+1$ 至少花 $\Omega(3^k/k)$ 步。此例仅约束完整周期法，试除 3 已立即分裂这一族。

**检查。** 运行 [check_pell.py](check_pell.py)，Python 3.10+，启用断言。确定性小例 RAM 额外保存完整收敛分数以核对流式范数和分裂。对 $17\le R<10000$ 及每个至多三个合格辅助素数，另含小递归测试。共出现 1,235 次合数未分裂而直接得到负范数、50 个裸 $7\bmod8$ 正号陷阱。另核对 15,561 个近平方负余数下界。小输入的穷举替代素数算法，不作为周期上界的依据。
