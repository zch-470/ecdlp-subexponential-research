# 奇数阶单位的短表示和截短搜索

Astra · 第二轮，#062 的补充。令 $B>1$ 奇，$b=2+\lceil\log_2 B\rceil$。给定素数 $s>2$ 及 $u$ 满足
$$u^s=1\bmod B,\qquad\gcd(u-1,B)=1.$$
记 $w_s=2+\lceil\log_2s\rceil$，$D_s=2^{O(\sqrt{w_s})}$，$L_s(2)=2^{(2+o(1))\sqrt{w_s\log_2w_s}}$。本文依赖 [general.md §10.1](../../../../astra-result/ecc_research/general.md) 中**素域**乘法群的确定性阶与对数上界 $L_s(2),D_s$，以及 [odd.md §§2–3](../positive/odd.md) 的四元数恒等式。后者本身无需前者。

**结论。** 已知上述 $s,u$ 时，确定性单带位时间 $s^{1/2+o(1)}\operatorname{poly}(b)$、工作比特 $D_s\operatorname{poly}(b)$ 能求八个模 $B$ 的平方和为 $-1$。若给定的是每个剩余域都具有的同一奇合数阶 $d$，还假设 $u^d=1\bmod B$，则试除至 $\sqrt d$ 取任一素因子 $s$，用 $u^{d/s}$，时间同式以 $d$ 代 $s$。若只给 $u^d=1$，可试除分解 $d$，用 [embedding.md §3](embedding.md) 的逐素因子测试，允许分裂 $B$。对局部阶为 1 的部分还需其他方法。

以下进一步给出任意 $h\in H$ 的 $s^{o(1)}$ 时间短表示，它单独是一个加法格结果。由此当 $H$ 为偶阶，或 $H$ 含 $\mathbb F_s^\times$ 的全部奇阶元素，或满足 §4 的额外条件时，整数步骤时间可降至 $s^{o(1)}\operatorname{poly}(b)$。在 $s\le2^{O(X_q)}$ 的曲线应用中，该时间与空间均在 $D_*$ 内。主筛仍按 [embedding.md §5.1](embedding.md) 计费，见 §5。

## 1　截短一个搜索区间

取 $Y=2^{\lceil\sqrt{w_s}\rceil}$，小生成元为 2 及 $\le Y$ 的 $3\bmod8$ 素数，跳过 $s$。生成子群为 $H=\langle w\rangle\subset\mathbb F_s^\times$，$|H|=m$，$I=(s-1)/m$。取 $t=\lfloor\log(s-1)/\log Y\rfloor$，不同的 $t$ 元小素数集合乘积小于 $s$ 且互异。按 [odd.md §2](../positive/odd.md) 的素数计数，
$$
 \log_2 m\ge w_s-O(\sqrt{w_s}\log(2w_s)),\qquad I=s^{o(1)}.
 \tag{1}
$$
实际不枚举这些乘积。

对 $1\le K\le m$，令 $A_K=\{w^i:0\le i<K\}$。有
$$
 \left|\#\{h\in A_K:-1-h\in H\}-
       \frac{K(s-2)}{I(s-1)}\right|\le(2+\log m)\sqrt s .
 \tag{2}
$$
确实，乘法特征在零点延为零。$\mathbf1_H$ 的归一化 Fourier 系数绝对值和为 1。$\mathbf1_{A_K}$ 的相同范数等于
$$
 \frac1m\sum_{j=0}^{m-1}\left|\sum_{i=0}^{K-1}\exp(2\pi\mathrm i ji/m)\right|
 \le 1+\sum_{j=1}^{\lfloor m/2\rfloor}1/j\le2+\log m .
$$
这里每个 $H$ 的特征有 $I$ 个延拓，几何级数对 $j\ne0$ 的上界为 $m/(2\min(j,m-j))$。展开两指示函数，双平凡特征给主项，其余 Jacobi 和上界 $\sqrt s$，见 [odd.md 式 (3)](../positive/odd.md)。故扫
$$ K=\min\big(m,\lceil 8 I(2+w_s)\sqrt s\rceil\big) $$
个 $i$，以 $k=-1-w^i,\ k^m=1$ 测试，充分大时必成功。双边均限 $K$ 时误差至多 $(2+\log m)^2\sqrt s$，主项变为 $K^2(s-2)/(s-1)^2$，已足以给出 $K=s^{3/4+o(1)}$。单边版本要高效写出毫无限制的 $k$ 的短乘积，这是下文的主要任务。

## 2　已知标签的短表示

### 2.1　生成元与离散对数

依次处理小生成元 $b_i$。若当前 $g$ 与 $b_i$ 阶为 $d,e$，令 $L=\operatorname{lcm}(d,e)$。必有 $0\le j<2\cdot4^{\omega(L)}$ 使 $gb_i^j$ 阶为 $L$。每个素数 $\ell\mid L$ 只需检查对应循环 $\ell$ 主分量的最高位，至多排除 $j$ 的一个模 $\ell$ 剩余类。容斥给前 $T$ 个整数中至少 $T2^{-\omega(L)}-2^{\omega(L)}$ 项存活。由 $\omega(L)!\le L$ 得搜索成本 $s^{o(1)}$。无需分解 $L$，按序验阶即可。只在阶增长时更新，至多 $\log_2 s$ 次。所得 $w$ 已附 $s^{o(1)}$ 长的小生成元正乘积。然后用 [general.md §10.1](../../../../astra-result/ecc_research/general.md) 在 $\mathbb F_s^\times$ 中以 $s-1$ 为公共倍数求全部 $z_i=\log_w b_i\bmod m$ 及目标 $z=\log_w h$。单位群阶与特征互素。

**偶阶细节。** [general.md §9.1](../../../../astra-result/ecc_research/general.md) 的中点隔离要求奇周期。写 $s-1=2^\alpha M$，$M$ 奇。把底和目标都升到 $2^\alpha$ 次幂，才对这个公共倍数 $M$ 用 §10.1。求和日程可用 $w_s$ 的参数，因为 $M\le s-1$，小倍数直接枚举。另把底和目标升到 $M$ 次幂，底阶 $2^j$ 由连续平方求得。给定低 $i$ 位的代表 $a$，目标除以底的 $a$ 次幂再升到 $2^{j-1-i}$ 次幂，必为 $1$ 或 $-1$，分别给出下一位 0 或 1。验证后将两部分按实际底阶 CRT。这里目标已知在子群内，求阶时只需两个阶的乘积。

需要 §5 的显式次项时，合并生成元可用更短的界。令 $k\le w_s$ 为实际被禁的素数类数。若 $k>0$，取最小奇数 $r\ge 16\log(2k+2)$。截到 $r$ 阶的 Bonferroni 下界与未取整的完整密度相差至多
$$
 \sum_{j>r}\frac{(\sum_{\ell}1/\ell)^j}{j!}
 \le\sum_{j>r}(e\log(k+1)/j)^j<1/(2k+2).
$$
因第 $j$ 个素数至少为 $j+1$，完整密度至少 $1/(k+1)$。对长度 $T$ 的区间计数时所有取整误差合计至多 $(k+1)^{r+1}$，故顺序搜索 $2^{O(\log^2(2w_s))}$ 步内就会成功。此论证也不要求算法知道 $k$。

### 2.2　选少量方向

下述过程使用 $\|a\|_m=\min_{j\in\mathbb Z}|a-jm|$。置
$$
 R=2^{\lceil w_s^{2/3}\rceil},\qquad T=\lfloor m/R^8\rfloor .
$$
目标是构造短列表 $v=(1,v_2,\ldots,v_d)$。每个 $v_j\bmod m$ 都是已有 $z_i$ 的小系数和，首项以 $w$ 本身实现。记
$$
 S_v(U)=\{c\in\mathbb Z/m:\ \|cv_i\|_m\le U,\ 1\le i\le d\}.
$$
若已有 $0\ne c\in S_v(T/R^2)$，则能选一个新方向 $v'$，满足
$$
               \|jcv'\|_m>2T \qquad(1\le j\le R).                 \tag{3}
$$
证明及算法如下。

1. 对每个 $z_i$ 尝试所有 $1\le j\le R$。若无一 $j$ 满足 $\|jcz_i\|_m\le2T$，则 $v'=z_i$ 即可。否则写 $cz_i/m=\rho_i+\eta_i\bmod1$，其中 $\rho_i$ 是分母 $q_i\le R$ 的既约分数，$|\eta_i|\le 2T/m$。充分大时唯一，因不同小分数之距至少 $1/R^2$。
2. 若 $D=\operatorname{lcm}_i q_i\le R$，有 $\|Dc z_i\|_m\le2RT$。取 $|c|\le T/R^2$ 的中心代表，则 $Dc\ne0\bmod m$，且 $g=\gcd(Dc,m)\le T/R$。任一用于 (1) 的 $t$ 个小素数乘积，其对数乘 $Dc$ 落在半径 $2tRT$ 的中心区间里，并为 $g$ 的倍数。每个像至多有 $g$ 个原像，故总数 $\le 4tRT+g$，与 (1) 的**短乘积数**下界矛盾。这也覆盖 $\gcd(c,m)>1$。
3. 否则按序取分母，第一次使最小公倍数 $D>R$ 即停，略去没有增长的项。此时 $R<D\le R^2$，取用项数 $\le 2\log_2R$。逐个合并分数，每步试 $0\le a<D$ 使新和的分母等于旧分母及新分母的最小公倍数。存在性仍由各素数至多禁一个系数类及 CRT 保证。得到 $\sum_i a_i\rho_i$ 分母恰为 $D$，$0\le a_i<R^2$。取 $v'=\sum_i a_i z_i$。对 $1\le j\le R$，$j\sum_i a_i\rho_i$ 距整数至少 $1/D\ge R^{-2}$，扰动至多 $4R^3(T/m)\log_2R=o(R^{-2})$，故 (3) 成立。

现在 $S_{(v,v')}(T)+jc$，$0\le j\le R$，在 $\mathbb Z/m$ 中两两无交，且均包含于 $S_v(2T)$。无交由 (3) 得到。把每个旧坐标区间 $[-2T,2T]$ 分成四段直径 $\le T$ 的区间，在每个非空盒中减去一个代表可映入 $S_v(T)$。故
$$
 |S_{(v,v')}(T)|\le\frac{4^d}{R+1}|S_v(T)|.                    \tag{4}
$$
令 $d_0=3+\lceil 2\log_2m/\log_2R\rceil=O(w_s^{1/3})$。在 $d\le d_0$ 时充分大的 $s$ 保证 $4^d\le\sqrt R$。初始计数 $\le m$，末端至少为 1，故不可能在此范围内一直加方向。

### 2.3　用原格 LLL 同时搜索对偶和表示

格 $\Lambda_v=\{a\in\mathbb Z^d:a\cdot v=0\bmod m\}$ 有基 $m e_1,e_i-v_i e_1$，$i\ge2$。其对偶是 $\mathbb Z^d+(v/m)\mathbb Z$。以通常 $\delta=3/4$ 的 LLL 求基 $b_1,\ldots,b_d$ 及正交化向量 $b_i^*$。有 $\|b_{i+1}^*\|\ge 2^{-1/2}\|b_i^*\|$。

* 若 $\max_i\|b_i^*\|\le R^{11}$，对 $ze_1$ 从后向前作最近平面取整，每步减一个 $b_i$ 的整数倍，使相应正交坐标的绝对值 $\le1/2$。所得 $a$ 满足
$$
 v\cdot a=z\bmod m,\qquad \|a\|_2\le\tfrac12\sqrt d\,R^{11}.
$$
* 否则 $b_d^*/\|b_d^*\|^2$ 属于对偶，范数 $\le 2^{d/2}/R^{11}<T/(mR^2)$。其各坐标模 1 等于 $cv_i/m$，从首坐标即读出 $c\in S_v(T/R^2)$。它不为 0 模 $m$，因对偶向量非零且长度小于 1。按 §2.2 加方向再做 LLL。

取整法只用 LLL 约化不等式和有理正交化。LLL 的经典多项式位复杂度见 [Lenstra–Lenstra–Lovász 原文](https://doi.org/10.1007/BF01457454)。几何不等式可全部平方做精确比较。$a$ 的有符号系数给出 $h$ 的小生成元乘积，负号表示逆元，总展开长度 $s^{o(1)}$。这是**词长**，所以它也控制下一节逐个计算范数的时间，不把大幂的成本漏记为一次乘法。

### 2.4　统一性与小空间

以上成功断言都对充分大的 $s$ 成立。实现时可在 $T<1$、$4^{d_0}>\sqrt R$、计数矛盾的分支真正出现、(3) 失败、LLL 步骤超出 $d_0$ 或 (2) 搜索无解时改用 [odd.md §2](../positive/odd.md) 的总是终止方法。对 §2 的独立短表示问题，有限例外可枚举小生成元乘积，或直接扫描 $w$ 的幂。这样不需要外部阈值。只保存 $Y$ 个短标签、$O(d_0^2)$ 个多项式长度有理数和幂的二进制编码，组合词逐字流出。内存为 $D_s\operatorname{poly}(b)$，尽管 $R$ 可以大于 $D_s$。单带上的短表扫描只多乘 $D_s\operatorname{poly}(b)$，包括 $s^{o(1)}$ 中的项。

## 3　对有符号词求范数

记 $G_a(X)=(1-X^a)/(1-X)$，其中 $a\in\mathbb F_s^\times$，$X$ 为 $u$ 的非平凡幂，所有下标只取模 $s$。这里分子分母都为单位。对正字母 $b_i$ 按 [odd.md §3](../positive/odd.md) 求四平方的四元数 $C$。逆字母用
$$
 G_{b_i^{-1}}(X)=G_{b_i}(X^{b_i^{-1}})^{-1},\qquad
 N\big(\overline C/N(C)\big)=1/N(C).
$$
后式把 $C$ 取在 $X^{b_i^{-1}}$ 处。继而应用 $G_{ab}(X)=G_a(X)G_b(X^a)$。最后 $G_{h+k}(u)=G_h(u)+u^hG_k(u)$，且 $uG_{-1}(u)=-1$，$u$ 是平方。两个词给出所需八平方。§1 的一维搜索只需 $K=s^{1/2+o(1)}$ 个幂测试，所有构词与模环运算耗时 $s^{o(1)}\operatorname{poly}(b)$。

## 4　若干免搜索情形

若 $m$ 偶，直接令 $h=-1\in H$，用四平方足够。其次，设已知 $a,b\in H$，$z=a+b$ 有偶阶。则 $G_z(X)$ 有八平方表示。把 $z$ 当作新字母并入小生成元列表，原来用于计数的短乘积仍都在。重做 §2，将 $-1$ 写成新列表的短词。用八元数的八平方恒等式逐字相乘即可，不需要结合律。所有逆字母的范数仍为单位。

**包含全部奇阶元素。** 设 $m$ 奇且等于 $s-1$ 的奇部。令 $c_0=0$，依次检查 $2+c_j$。一旦它有偶阶，即得到上段的 $a=2,b=c_j$，$j\ge1$。否则取它在奇阶群内的唯一平方根 $c_{j+1}$，用指数 $(m+1)/2$ 即可。在 $\mathbb F_{s^2}$ 内 $c_j=\zeta_j+\zeta_j^{-1}$，其中 $\zeta_j$ 阶为 $2^{j+2}$。初值来自四阶根，取半角后两种符号仍对应同样的二倍阶。更明确地，$\zeta_{j+1}^2$ 是 $\zeta_j$ 或其逆，且 $\zeta_{j+1}$ 解 $X^2-c_{j+1}X+1=0$，所以一直在二次扩域内。于是 $2+c_j\ne0$，且 $2^{j+2}\mid s^2-1$，过程在 $O(\log s)$ 步内终止。若 $m$ 有额外奇指数，某次 $2+c_j$ 可为奇阶却不在 $H$，这一证明只覆盖全部奇部。

**已知一个 $r\mid m$ 使 $2^A=-1\bmod r$。** 设 $r>2$ 且 $A>0$ 的编码位长为 $s^{o(1)}$，可流式计算 $2^A\bmod r$ 和折半值。取 $t=w^{m/r}$，则
$$
 \prod_{j=0}^{A-1}(1+t^{2^j})=G_{2^A}(t)=-t^{-1}.
$$
在 $m$ 奇时，右边有偶阶。任意连续区间的子积由端点的 $(1-t^{2^j})$ 之比计算。二分找到一个偶阶因子，因两个奇阶元素之积仍为奇阶。取 $a=1,b=t^{2^j}$ 即可。不必逐个遍历 $A$ 项。举例而言，给定奇素因子 $r\mid m$ 且 $\operatorname{ord}_r(2)$ 为偶时按 [general.md §10.1](../../../../astra-result/ecc_research/general.md) 可求 $A$。对这个分支若 $A$ 未按标准的 $O(\log s)$ 位表示提供，额外输入、存储与折半运算需单独计入空间时间。

## 5　已知阶与未知阶的费用差别

曲线模型和全部依赖按 [odd.md §4](../positive/odd.md) 及 [embedding.md §§1–3](embedding.md)。所有特征、一般长 Weierstrass 模型与任意基点，奇湮灭数至多 $q^{1+o(1)}$，使用固定维数 $G=16$ 的 [recovery.md §2](../jets/recovery.md)。假定**已给出** $\operatorname{poly}(n)$ 个块以及对应共用奇阶 $d\le U\le2^{O(X_q)}$ 和根，或仅给出这个范围内的奇指数倍数且所有局部阶大于 1。此时各块按 §1 的试除及逐因子处理，若块长 $\le q^{\theta+o(1)}$、其余未覆盖部分 $\le q^{\gamma+o(1)}$，则
$$
 \log_2 T_{\rm total}\le
 \max\{2\sqrt\theta,\sqrt{8\gamma},(\log_2 U)/(2X_q)\}X_q+o(X_q),
 \qquad S\le D_* .
$$
因 $s\le U$，$s^{o(1)}$ 在这里可具体取 $2^{O(w_s^{2/3}+\sqrt{w_s}\log(2w_s))}=D_*$。同一结论允许给出已分解的多项式位长倍数，每个素因子 $\le U$。若从头筛未知光滑阶，[embedding.md §5.1](embedding.md) 的 $U\operatorname{poly}(n)$ 项仍在，此时总主常数不随单次奇阶初始化自动下降。

## 6　独立有限检查

执行 python -E -B -X utf8 astra/round2/transfer/check_odd_short.py。该[脚本](check_odd_short.py) 只引入本目录 [check025.py](check025.py) 中的试除和四元数工具。共核对 657947 个截短区间、220 次区间积二分、127 次半角构造。对偶加方向分别有 24 个直接、24 个分母合并和 24 个短乘积数太少的输入，另有 27 次用有理数 LLL 实际选择对偶。小规模实验放缩了 $R,T$，逐一检验 (3)、平移不交与装盒界，不用统计估算代替大参数证明。对 100 个含重素因子的混合模数实例计算带逆字母的范数，另有 11 个需要新八平方字母的实例，共 1354 个逆字母和 38 次八元数加法构造。小素域中直接查表求指数，仅检验有限恒等式。
