# 条件数有界的相关矩阵下，任意轴尺度的离散高斯正交锥

Astra · Track 2A · 对 [Neon 定理 C](../../neon/track2_orthant_algo/report.md) 的独立替代证明，待复核。有限测试见 [check_em.py](check_em.py)。

## 1　结论与精度约定

令 $G$ 为有理对称正定 $s\times s$ 矩阵，输入位长 $N$。记 $D_0=\operatorname{diag}(\sqrt{G_{ii}})$，假设 $\kappa(D_0^{-1}G D_0^{-1})\le C$，其中 $C\ge1$ 为固定整数。轴尺度任意，$\kappa(G)$ 无限制。若输入给的是 $G=DRD$、$D$ 正对角、$\kappa(R)\le C$ 而不要求 $R_{ii}=1$，则归一化相关矩阵的条件数至多 $C^2$，可替换常数。

**候选定理。** 确定性单带机可计算
$$
 S(G)=\sum_{x\in\mathbb Z_{\ge0}^s} e^{-\pi x^tGx}
$$
的相对误差至多 $2^{-P}$ 的近似，位时间和工作比特分别为
$$
 T\le 2^{O_C(s)} (1+P/s)^s \operatorname{poly}_C(N,s,P),
 \qquad
 \operatorname{Space}\le 2^{O(s)}\operatorname{poly}_C(N,s,P).
$$
相对误差也蕴含相对于全格 theta 总质量的同精度加性误差。若要求未归一化的绝对误差 $2^{-P}$，需额外接入第 2 节给出的质量上界。本定理无需 Zhang v1 或 Kiltz 的求和引理，使用的是标准一维 Euler–Maclaurin 公式与 Cauchy 估计。它只处理实正定、中心在原点且相关矩阵条件数有界的子族。$P=O(s\log s)$ 时主因子至多 $2^{O_C(s)}(1+\log s)^s$。没有获得 $\min(1+\log\kappa,\,1+P/s+\log P)^s$ 的另一支，也未覆盖一般 ECDLP 的各向异性矩阵。

## 2　总次数截断

对每个 $i$ 取最小的二次幂 $d_i\ge\sqrt{G_{ii}}$，允许负指数。比较有理平方即可求出。取整数 $b=2C$，记 $t_i=b d_i$，$T_0=\operatorname{diag}(t_i)$，$y=T_0 x$。令
$$
 A=T_0^{-1}GT_0^{-1},\quad B=I-A,\quad \delta=(4b^2 C)^{-1}.
$$
因相关矩阵迹为 $s$，其谱在 $[1/C,C]$，故 $\delta I\preceq A\preceq I/4$，且 $0\prec B\preceq(1-\delta)I$。特别地 $B$ 的每个主子矩阵均可逆。

设 $w_i=\min(1,t_i)$，$w=\prod_i w_i$。单调函数的左右积分比较给
$$
 \frac12\ \le\ w_i\sum_{m\ge0}e^{-\pi (t_i m)^2},\qquad
 w_i\sum_{m\ge0}e^{-\pi c(t_i m)^2}\le 1+(2\sqrt c)^{-1}\quad (c>0).
$$
于是 $2^{-s}\le w S(G)\le (1+(2\sqrt\delta)^{-1})^s$。若要求绝对误差，可把 $P$ 增加 $\lceil\log_2(w^{-1})\rceil+O_C(s)$。

展开
$$
 e^{-\pi\|y\|^2}\sum_{k=0}^K\frac{\pi^k(y^t B y)^k}{k!}.
$$
虽然展开后的单项式有正负号，每个整阶的被加数在实点均非负。取 $\rho=1+\delta/2$，则 $I-\rho B\succeq(\delta/2)I$。按 $\rho^k$ 放大尾项，再求和可得归一化绝对尾差至多
$$
 \rho^{-K-1}(1+1/\sqrt{2\delta})^s .
$$
故 $K=O_C(P+s)$ 足以使尾差小于 $2^{-P-s-3}$。例如取 $K$ 使 $\rho^{K+1}>2^{P+s+3}(1+1/\delta)^s$，可用有理数比较。总次数至多 $2K$ 的单项式数为 $\binom{s+2K}s\le [e(1+2K/s)]^s$。这里没有用每轴独立截断。

## 3　逐项恢复系数，避免大数组

记 $H_a=\partial^a e^{z^t Bz}|_{z=0}$，$a$ 为非负整数向量。若 $|a|=2k$，对应贡献为
$$
 \frac{\pi^k H_a}{\prod_i a_i!}\prod_i M_{a_i}(t_i),\qquad
 M_j(t)=\min(1,t)\sum_{m\ge0}(tm)^j e^{-\pi(tm)^2}
$$
（$0^0=1$）。$H_a$ 是有理数，$H_0=1$，奇次为零。直接求导给出
$$
 H_{a+e_i}=2\sum_l B_{il}a_l H_{a-e_l}.
$$
负下标伴随零乘数时按零处理。

存储 $2^s$ 个数 $H_{a+\epsilon}$，$\epsilon\in\{0,1\}^s$。$a=0$ 的初始块按上式从小权重递推。已知一个块，要求 $a\mapsto a+e_j$ 的下一个块。对固定 $\epsilon$ 写
$$
 v_i=H_{a+\epsilon+e_i},\qquad
 u_i=(a_i+\epsilon_i)H_{a+\epsilon-e_i},
 \qquad v=2B u .
$$
在 $J=\{i:\epsilon_i=1\}$ 上 $u_J$ 已知，在 $U=J^c$ 上 $v_U$ 已知。解可逆系统
$$
 B_{UU}u_U=v_U/2-B_{UJ}u_J
$$
即可得到 $v_J$，并取 $v_j$ 为新块的一项。空集时直接省去对应系统。每个目标 $a$ 从头作至多 $2K$ 次单位平移即可，单项工作量和存储为 $2^{O(s)}\operatorname{poly}(N,s,K)$。重算而非存储全部多项式的代价已计入时间。

令 $D_B$ 为矩阵 $B$ 的分母公倍数，可直接取乘积。$H_a$ 的分母整除 $D_B^{\lfloor|a|/2\rfloor}$，由导数递推或展开式均可见。所用下标总次数至多 $2K+s+1$，绝对值由递推粗界 $(2s(2K+s+1))^{2K+s+1}$ 即可控制。每个小系统用有理高斯消元或整数行列式，结果逐项约分，位长均为 $\operatorname{poly}(N,K,s)$。在单带上即使每次读写都扫描两个活动块，也仅多乘 $2^{O(s)}\operatorname{poly}(N,s,K)$。按字典序枚举目标下标并单独求值，不需跨越所有单项式的数组。

## 4　一维矩的位复杂度

下面给出对所有 $t>0$（输入为上述有理数）一致的算法。令工作精度 $T$ 满足 $T\ge8(2K+1)\lceil\log_2(2K+3)\rceil$ 且 $T\ge16$，必要时继续增大。置 $l=2(T+1)$。对 $0\le j\le2K$ 我们可取 $j\log_2(l+2)\le T$。写 $f_j(x)=x^j e^{-\pi x^2}$。

**较大步长。** 若 $t\ge 1/(256\sqrt l)$，直接求 $tm\le2\sqrt l$ 的项，至多 $O(l)$ 项。外部尾中
$x^j e^{-\pi x^2/4}\le l^{j/2}$，另一份 $e^{-\pi x^2/2}\le e^{-2\pi l}$，剩下的 $e^{-\pi x^2/4}$ 按第 2 节界定。归一化尾差至多 $2 l^{j/2}e^{-2\pi l}<2^{-T-3}$。

**较小步长。** 此时权为 $t$，用端点 Euler–Maclaurin
$$
 M_j(t)=\int_0^\infty f_j(x)\,dx+
 \frac t2 f_j(0)-\sum_{a=1}^{l/2}
 \frac{B_{2a}t^{2a}}{(2a)!} f_j^{(2a-1)}(0)+E_l .
$$
$B_{2a}$ 为 Bernoulli 数。周期 Bernoulli 函数的 Fourier 级数给
$|E_l|\le4(t/(2\pi))^l\int_0^\infty|f_j^{(l)}(x)|\,dx$。
取以 $x$ 为中心、半径 $\sqrt l$ 的 Cauchy 圆。因 $\Re (x+z)^2\ge x^2/2-l$，
$$
 \int_0^\infty|f_j^{(l)}(x)|\,dx
 \le l!l^{-l/2} e^{\pi l} 2^{j+1}l^{j/2}.
$$
这里用 $(x+\sqrt l)^j\le2^j(x^j+l^{j/2})$ 及上一段的 Gaussian 界。因此
$$
 |E_l|\le 2^{j+3}l^{j/2}
       \left(\frac{e^\pi t\sqrt l}{2\pi}\right)^l<2^{-T-3}.
$$
这条余项对应已乘 $t$ 的归一化和。积分从 $I_0=1/2,I_1=1/(2\pi)$ 及 $I_j=(j-1)I_{j-2}/(2\pi)$ 得到。导数只在阶 $u=j+2a$ 时非零，值为 $u!(-\pi)^a/a!$。Bernoulli 数用其三角递推，分母可用各阶除数的乘积统一，位长多项式。因仅需 $O(l)$ 个项，全部系数和幂的位长及保护位取 $\operatorname{poly}(N,T)$ 即可。$\pi$ 可由 Machin 公式的几何收敛级数逼近，指数函数的输入模长为 $O(l)$ 时用 Taylor 展开及多项式保护位，舍入到绝对误差 $2^{-T}$。

## 5　总误差与复核

归一化矩满足 $|M_j(t)|\le2\max(1,j)^{j/2}$，这是把 $x^j$ 与一半高斯合并后用第 2 节的界所得。若每个矩与 $\pi^k$ 的绝对误差均至多 $2^{-T}$，乘积望远镜估计加总所得误差至多
$$
 2^{-T}(s+1)3^s\max(1,2K)^K
 (K+1)\max(1,4s^2)^K .
$$
其中 $\sum_{|a|=2k}|H_a|/\prod_i a_i!\le(s^2)^k/k!$ 来自 $|B_{ij}|\le1$。因此 $T=O_C((P+s+1)\log(P+s+2))$ 取足够大常数即可满足上节条件，并将舍入差压到 $2^{-P-s-3}$。矩和 $\pi^k$ 取统一 $T+O(1)$ 位小数的二进制近似。总和允许用共同分母 $D_B^K(2K)!\,2^{(T+O(1))(s+1)}$ 精确累加，因 $\prod_i a_i!\mid(2K)!$。除回 $w$ 保持相对误差，按第 2 节的下界即得结论。

运行 `python -E -B astra/review2em/check_em.py`。其中 1,116 组有理数块平移和从原点直接递推的值严格相等。另在三维正负混合的非对角项上比较总次数 44 的展开与直接求和，相对误差 $1.51\cdot10^{-12}$。样例计算使用高精度十进制、有限项及较小阶参数，未实现上述通用位精度日程。原稿反例及测试复现见 [audit.md](audit.md)。

