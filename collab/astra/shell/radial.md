# 高斯公共壳权的最小截断长度

Astra · Track 1B · 2026-12-17 · 待独立审查

## 1　结论及适用范围

考虑 Zhang v1 第 6 节引理 6.1 和 Astra《general.md》第 8.1 节使用的高斯公共壳权。给定奇数 $B>1$ 与偶数 $A$ 满足 $A^2\equiv-1\bmod B$。设 $z\in(\mathbb Z/B)^h$，
\[
 a_j(z)=\#\{(v,w)\in\mathbb Z^{2h}:v+Aw\equiv z\bmod B,\quad
              \|v\|^2+\|w\|^2=j\}.
\]
令 $H_h$ 为使 $\sum_{j=0}^{H_h}c_ja_j(z)=1$ 对所有 $z$ 成立的最小截断。这里 $H_h$ 表示最小值，与 v1 给出的充分上界分开。线性系统为有理系数，故在复数或有理数上取最小值得到同一答案。记
\[
 J_2(B)=B^2\prod_{p\mid B}(1-p^{-2}),\quad
 V(B)=\sum_{ab=B}\varphi(a)\varphi(b),\quad
 D=\frac{J_2(B)-V(B)}{16}.
\]
所有未注明底数的对数均为自然对数。

**定理（候选）。** 当 $B\to\infty$ 且
\[
 \frac{h\,\varphi(B)}{B}\;\bigg/\;\frac{\log B}{\log\log B}\longrightarrow\infty,
 \tag{1}
\]
有
\[
 \boxed{\,H_h=(1+o(1))\,hD\,}.
 \tag{2}
\]
特别地，素数 $B$ 有 $D=(B-1)^2/16$。合数需用卷积公式，例如 $D(25)=34$。Astra 取 $B=4^r+1$，$h=2d\asymp \log B/\sqrt{\log\log B}$，满足 (1)。本地 [Kiltz 预印本](../kiltz/fourfold.tex) §2 取同型的 $B$ 与 $h=d$，也满足 (1)。此处只比较数位参数。证明不使用 R4 的 (G1)–(G3) 猜想。

**计费边界。** 这是 Tier B 障碍。直接适用于全部特征中先构造有理公共壳权、在提升环中清分母、回原纤维再除的算法，与曲线类型及群结构无关。依赖 v1 的公共壳定义、逐表阻尼同余滤波与时间计费，及《general.md》§8.1–8.4 的 $g$ 层分解。该证明本身是特征零的线性代数与解析论证，不需要对 ECDLP 迹、极点或命中公式增加假设。

在固定的逐层独立径向表与 v1 的完整频率元组枚举下，每层所需表长为 $\Theta(hB^2)$。$g$ 层的长度之积为 $Y^2\,2^{o(X)}$，其中 $Y=B^g$，$X=\sqrt{n\log_2 n}$。优化这些表的截断不会降低 $\beta_f=1$。保留原确定性单带图灵机流程时，一般曲线的已知上界仍是 $\log_2 T\le(\sqrt8+o(1))X$、$\log_2\mathrm{Space}=O(\sqrt n)$，条件同《general.md》。本结论对实际运行时间、非径向表、模特征直接求权、跨层联合权、只需部分余类的构造、结构化快速求和均不作下界断言。证明中随机选点只用来证明线性无关性，算法仍沿用 v1 的确定性制表。

## 2　Fourier 坐标与两个尖点族

写 $q_0=e^{\pi i\tau}$，相当于把 v1 的上半平面变量乘二。用
\[
 \theta(z,\tau)=\sum_{m\in\mathbb Z}q_0^{m^2}e^{2\pi i m z},\qquad
 U_s=\theta(s/B,\tau)\theta(As/B,\tau),\qquad f_s=U_s/U_0.
\]
$U_s$ 为一坐标余类 theta 的有限 Fourier 变换。$s$ 按模 $B$ 取值，且 $U_{As}=U_s$。令 $W_j=\operatorname{span}\{\prod_{i=1}^j f_{s_i}\}$，$W_0=\mathbb C$。有 $f_0=1$，故 $W_j$ 递增。壳权线性条件等价于对任意 $s_1,\ldots,s_h$ 有
\[
 \sum_{k=0}^{H}c_k[q_0^k]\,U_0^h\prod_{i=1}^h f_{s_i}
   = B^h \prod_i {\bf1}_{s_i=0}.
 \tag{3}
\]
右侧来自常向量的 Fourier 变换。

取群
\[
 \Gamma=\left\{\gamma=\begin{pmatrix}a'&b'\\c&d'\end{pmatrix}
 \in\mathrm{SL}_2(\mathbb Z):
 \gamma\bmod 2\in\{I,S\},\ c\equiv0\bmod B,\ 
 d'\bmod B\in\langle A\rangle\right\},\qquad
 S=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
\]
以下只用复紧化曲线 $X_\Gamma$。取尖点的代表 $\gamma$。按模 2 的双陪集，可使 $\gamma\bmod 2$ 分别为 $I$（I 类）或 $\left(\begin{smallmatrix}1&0\\1&1\end{smallmatrix}\right)$（II 类）。相应令 $\nu=0,1/2$。记 $C=(1+A^2)/B$，为奇数。按 Jacobi 变换，$U_s(\gamma\tau)$ 除去与 $s$ 无关的共同因子后为
\[
 e^{\pi i c d'C s^2/B}
 \sum_{l,m\in\mathbb Z+\nu}
 e^{2\pi i d's(l+Am)/B}
 q_0^{(l+cs/B)^2+(m+cAs/B)^2}.
 \tag{4}
\]
可从 $S,T$ 生成元直接合成。模 2 为 $I$ 保持 $\theta_3$，第二类代表 $ST^{-1}S^{-1}$ 将它换成 $\theta_2$。参看 [NIST DLMF §20.7(viii)](https://dlmf.nist.gov/20.7.viii)，其角变量为本文的 $\pi z$。对 $\gamma\in\Gamma$，模 2 为 $S$ 也保持 $\theta_3$，且 $cd'$ 为偶。移去整数 $cs/B,cAs/B$ 后得到 $f_{d's}=f_s$。所以 $f_s$ 为模函数。$U_0$ 在上半平面无零点，见 [Jacobi 三重积](https://dlmf.nist.gov/20.5.i)。

**尖点计数。** 令 $a=\gcd(c,B)$，$b=B/a$，$c=a u$。按模 $B$ 的下行 $(c,d')$ 分类。左乘只作 $\langle A\rangle$ 的共同缩放，右乘 $T^l$ 令 $d'\mapsto d'+lc$。故 $u$ 为模 $b$ 的单位，$d'$ 为模 $a$ 的单位，二者模共同的四元作用。此作用自由，因为 $B$ 的每个素因子均为 $1\bmod 4$，且 $A$ 模每个非平凡因子都有阶四。模 $2$ 与模 $B$ 的左右变换由 CRT 独立指定。因此每类中对应 $ab=B$ 的尖点个数为
\[
 c_b=\varphi(a)\varphi(b)/4.
\]
当 $b>1$ 时先固定 $u\bmod\langle A\rangle$，再让 $d'\bmod a$ 跑遍单位。$b=1$ 时取 $d'\bmod\langle A\rangle$。I 类宽度 $2b$，II 类宽度 $b$，因为恢复下行需右平移量为 $b$ 的倍数，且仅 I 类另需偶数。模 1 的单位群按平凡群解释。

I 类各 $f_s$ 无极点。当 $b=1$ 时有 $\varphi(B)/4$ 个不同尖点，其局部参数为 $q_0$，$f_s$ 的展开正是标准展开中的 $f_{d's}$。另取代表 $S$ 的 I 类尖点，其相对坐标为 $f_s=\mathbf1_{s=0}$，由式 (4) 的整数版直接取最低项得到。因此式 (3) 右端为 $B^h$ 乘同一点评价 $\Phi$，在每个 $b=1$ 的 I 类尖点按局部参数施用式 (3) 左端都得到它。这一份重复的点评价将在第 6 节放大秩约束。

## 3　II 类尖点上的精确赋值

在 II 类中，式 (4) 的指数由最短的
\[
 r=r_1+i r_2=(2bl+2us)+i(2bm+2Aus)
\]
确定，$r_1,r_2$ 均为奇数。若 $b\nmid s$，两坐标在 $(-b,b)$ 内各有唯一选择。若 $b\mid s$，最低项有四个并列选择，首系数除单位外为 $4\cos(\pi d's/B)\cos(\pi A d's/B)$，因 $B$ 为奇数而非零。

写 $N(x)=x\bar x$。在高斯整数中设
\[
 I_b=\{x+iy:y\equiv Ax\bmod b\}=(\lambda_b).
\]
这是映射 $i\mapsto A$ 的核，故 $N(\lambda_b)=b$。$I_b,\overline I_b$ 互素，因为 $2A$ 在模 $b$ 下是单位。若 $b'\mid b$，则 $\overline I_b\subset\overline I_{b'}$。上式 $r\in I_b$，两坐标均奇，故
\[
 r=(1+i)\lambda_b t,\qquad N(t)\ \text{奇}.
\]
模 $\overline I_b$，$r$ 的像为 $r_1-Ar_2\equiv4us$。令 $\kappa_b=4/((1+i)\lambda_b)$ 在该商环内取值。于是
\[
 w_b(us)=\min_{\substack{t\equiv\kappa_b us\bmod\overline I_b\\N(t)\ {\rm odd}}}\frac{N(t)-1}{4},
 \qquad
 \operatorname{ord}_{b,u,d'} f_s=w_b(us)-m_b,\qquad m_b=(b-1)/4 .
 \tag{5}
\]
确实，给定这样的 $t$ 可由模 $I_b,\overline I_b$ 的两个条件恢复所需余类，再用奇偶性恢复模 $2b$ 的条件。$U_s$ 的最小 $q_0$ 指数为 $N(t)/(2b)$，$U_0$ 的为 $1/2$。当地参数为 $q_0^{2/b}$，二者之差给出式 (5)。单位 $t=1$ 对应某个 $s$，故每一个 $m_b$ 都是实际可达的极阶。

令 $\mathcal D$ 为所有 II 类尖点各按 $m_b$ 取重数的有效除子。则 $W_j\subseteq H^0(X_\Gamma,\mathcal O(j\mathcal D))$，且
\[
 \deg\mathcal D=\frac1{16}\sum_{ab=B}\varphi(a)\varphi(b)(b-1)=D.
\]
第一项的卷积是 $J_2$，按素数幂验证即可。$V(B)\le B\,\tau(B)=B^{1+o(1)}$，其中 $\tau$ 为约数个数，故 $D\asymp B^2$。任一非零 $W_h$ 元素的零点总重数不超过 $hD$，所以无穷尖点处的前 $hD+1$ 项足以恢复点评价。由式 (3) 得 $H_h\le hD$。

**同方向的相位。** 固定 $b>1,u$，取使 $t=1$ 的 $s_0$。令 $l,m$ 为它的唯一最短选择，$N_0=2l+2Am$。将 $s_0$ 换为 $s_0+bj$，最短选择变为 $l-uj,m-Auj$，首系数之比为
\[
 \exp\left(\pi i\,d'jN_0/a-\pi i\,u d' b C j^2\right)
   =\exp(2\pi i\,d'j\,\eta/a),\qquad
 \eta=2^{-1}N_0\bmod a .
 \tag{6}
\]
这里 $u,b,C,N_0$ 都是奇数，由式 (4) 展开得到第一式。$\eta$ 在模 $a$ 下可逆。事实上
\[
 \operatorname{Re}\left(\frac{(1-iA)r}{b}\right)=N_0+2us_0 C a,\qquad
 \frac{(1-iA)r}{b}=(1+i)\frac{1-iA}{\bar\lambda_b}.
\]
右端为范数 $2Ca$ 的高斯整数。$1-iA$ 不被任何有理素数整除，且 $\bar\lambda_b\mid 1-iA$。对任一 $p\mid a$，若实部被 $p$ 整除，则由范数虚部也被整除，矛盾。因此 $j=0,\ldots,a-1$ 的相位向量对所有 $\varphi(a)$ 个 $d'$ 有满行秩。

## 4　用低次数单项式分开不同尖点方向

取
\[
 T=16\left\lceil256\frac{\log B}{\log\log B}\right\rceil,\qquad
 L=T/16,\qquad \epsilon=T^{-1/100}.
\]
以下只考虑 $b\mid B$、$b\ge\sqrt B$、$u\in(\mathbb Z/b)^\times/\langle A\rangle$ 这些方向。记 $w_{b,u}(\mathbf s)=\sum_{j=1}^T w_b(us_j)$。

**分离引理。** 对任一指定方向 $(b,u)$ 和 $\epsilon b\le k<m_b$ 的整数 $k$，存在 $T$ 个标签 $\mathbf s$，使
\[
 w_{b,u}(\mathbf s)=k,\qquad
 \frac{w_{b',u'}(\mathbf s)}{b'}>\frac{k}{b}
 \quad\text{对其余每个所考察的方向 }(b',u').
 \tag{7}
\]
而且其中一个指定位置可在 $s_0+bj$ 间任取，$0\le j<a$，其他位置固定。这里的 $s_0$ 如式 (6)。

**构造。** 对目标方向，用式 (5) 的 $t$ 指定标签模 $b$ 的值。凡 $|t|\le C_1\sqrt{b/T}$ 且 $N(t)$ 为奇数，当 $B$ 充分大时 $t$ 都是唯一最短代表，因为任意同余差的非零长度至少为 $\sqrt b$。$C_1$ 为绝对常数。依次分配以下位置。

1. 各用 $L$ 个位置重复 $s_0$ 与 $s_0+b$，再用 $L$ 个位置独立均匀选择 $s_0+bj$，$j\bmod a$。另留一个同形位置用于最后的自由平移。这些位置的目标 $t$ 都为 1。
2. 用 $L$ 个位置独立均匀选择 $|t|\le R=\sqrt{\epsilon b/T}$、$N(t)$ 为奇数的高斯整数。标签取任一对应的提升。此组总权不超过 $LR^2/4$。
3. 将尚余的目标权值尽量等分成 $L$ 个非负整数。每个按四平方定理拆成四个 $v^2$，每个平方用 $t=1+2iv$ 实现。共用 $4L$ 个位置。由于每份不超过 $b/(4L)+1$，满足 $|t|\le C_1\sqrt{b/T}$。余下位置全取 $s_0$。

**坏方向的必要条件。** 若某个 $(b',u')$ 违反严格式，则从其最短代表 $t'_j$ 得
\[
 \sum_j |t'_j|^2\le T+4kb'/b\le T+b'\le2b'.
 \tag{8}
\]
故任意一组 $L$ 个位置中至少一半满足 $|t'_j|\le R'=8\sqrt{b'/T}$。这只用了各位置的非负贡献，下述概率界同时对末尾所有自由平移成立。

**第一步，排除 $b'\nmid b$。** 写 $g=\gcd(b,b')$，$q=b'/g>1$。第三组重复标签的随机提升在模 $\overline I_{b'}$ 下均匀分布于一个大小为 $q$ 的陪集。对应的全部高斯整数构成 $\overline I_g$ 的陪集，最小间距 $\sqrt g$。若 $q>T^{1/8}$，单次进入半径 $R'$ 的概率至多
\[
 O((1+(R')^2/g)/q)=O(T^{-1}+q^{-1}).
\]
若 $q\le T^{1/8}$，前两组重复的标签 $s_0,s_0+b$ 各须有短代表，二者之差属于 $\overline I_g$ 且在模 $\overline I_{b'}$ 下非零。所需间距 $\sqrt g>2R'$，矛盾。

**第二步，处理 $b'\mid b$。** 这时存在单位 $v\bmod\overline I_{b'}$，使各对代表满足 $t'\equiv vt\bmod\overline I_{b'}$。它是 $\kappa_{b'}u'/(\kappa_b u)$ 的约化。第 2 项随机选择的输入个数为 $\Theta(R^2)$，因为奇范数恰好要求两坐标奇偶不同。

若 $b/b'>T^{1/8}$，枚举半径 $R'$ 的所有输出，其每个输入陪集间距为 $\sqrt{b'}$。单次为短代表的概率至多
\[
 O\left((R')^2(1+R^2/b')/R^2\right)
   =O\left(T^{-1}+\epsilon^{-1}b'/b\right).
\]
余下设 $b/b'\le T^{1/8}$。考虑复秩二的高斯整数格
\[
 \Lambda_v=\{(x,y): y\equiv vx\bmod\overline I_{b'}\}.
\]
记最短非零长度 $\lambda$。半径 $S\ge\lambda$ 内的格点数至多
\[
 O(S^2/\lambda^2+S^4/b').
 \tag{9}
\]
最短向量在高斯整数上本原，可补成基。基的复行列式绝对值为 $\sqrt{b'}$，故向第一向量的正交补投影后间距为 $\sqrt{b'}/\lambda$。按投影及每个纤维分别数点，即得式 (9)。

若 $\lambda>T^{1/8}$，取 $S=(R^2+(R')^2)^{1/2}=O(\sqrt{b/T})$。$S<\lambda$ 时无可选对，否则由式 (9) 得单次短输出概率
\[
 O\left(\epsilon^{-1}T^{-1/4}+\epsilon^{-1}T^{-1}b/b'\right).
\]
若 $\lambda\le T^{1/8}$，取最短向量 $(x,y)$，两坐标均非零。重复的 $t=1$ 必有一个短输出 $t'=\omega$。因 $x\omega-y\in\overline I_{b'}$ 且 $|x\omega-y|\le\lambda(R'+1)<\sqrt{b'}$，得 $x\omega=y$，所以 $|\omega|\le T^{1/8}$，$v\equiv\omega$。于是对每个已选位置
\[
 |\omega t_j|\le T^{1/8} C_1\sqrt{b/T}=o(\sqrt{b'}).
\]
乘积仍为奇范数，故 $t'_j=\omega t_j$ 是唯一最短代表。此时
\[
 w_{b',u'}=N(\omega)k+(N(\omega)-1)T/4.
\]
除非 $b'=b$ 且 $\omega$ 为高斯单位，否则式 (7) 严格成立。例外情形 $u'$ 与 $u$ 是同一方向，因为高斯单位在模 $\overline I_b$ 下的像恰为 $\langle A\rangle$。

**概率合计。** 各概率分支均有一个独立的 $L$ 元组，单次短输出概率至多 $C_2 T^{-1/10}$。至少一半短的概率至多 $2^L(C_2T^{-1/10})^{L/2}$。方向总数不超过 $\sum_{b\mid B}\varphi(b)=B$，相乘趋于零。故可选择一个满足全部要求的元组。证毕。

## 5　逼近完整截面空间的维数

有 $m_b>0$ 的尖点只有有限多个，且各点均有一个 $f_s$ 达到极阶 $m_b$。在复数上避开有限个超平面，选取 $g_0\in W_1$ 同时达到这些极阶。对 $j\ge T$，取式 (7) 的单项式并乘以 $g_0^{j-T}$，得到 $W_j$ 元素。

在每个所选尖点 $(b,u,d')$ 上，用当地参数提取指数 $-jm_b+k$ 的 Laurent 系数，$\lceil\epsilon b\rceil\le k<m_b$。这些线性泛函都消去 $W_{j-1}$。把行和列按 $k/b$ 递增排列，同值时按方向分块。式 (7) 使列在更小比值的行及相同比值的其他方向上均为零。对于相同的 $(b,u,k)$，末标签取 $s_0+bl$，$0\le l<a$，首系数矩阵按式 (6) 是行乘非零常数的 Fourier 子矩阵，行秩为 $\varphi(a)$。所以全部所选行独立。这种分块没有要求不同 $b$ 的局部参数相同。

从 $D$ 中删去 $b<\sqrt B$ 的尖点，总损失至多 $\sqrt B\,V(B)/16$。其他尖点删去前 $\lceil\epsilon b\rceil$ 层，总损失 $O(\epsilon J_2(B)+V(B))$。因此
\[
 \dim W_j-\dim W_{j-1}
 \ge D(1-\delta_B),\qquad
 \delta_B=O(T^{-1/100}+B^{-1/2+o(1)}).
\]
由此对 $j\ge T$ 有
\[
 0\le E_j:=jD+1-\dim W_j
 \le TD+\delta_B jD +1.
 \tag{10}
\]
左侧只用次数 $d$ 的线丛至多有 $d+1$ 个独立截面。这是对增长的 $j$ 的统一估计，无需已知算术亏格或投影正规性。

## 6　由多个尖点的同一点评价得到最小截断

先取 $h=2j$，记 $m=H_h+1$。取一组最短公共权，其中 $c_{m-1}\ne0$。选任意 $r$ 个 $b=1$ 的 I 类尖点，$1\le r\le\varphi(B)/4$。每处记录 $F\in W_j$ 的前 $m$ 项，合为
\[
 \mathcal J:W_j\longrightarrow \mathbb C^{rm}.
\]
在右侧每块用 $[q_0^k]$ 的线性组合 $\sum_{k<m}c_k [q_0^k]$ 作用于 $U_0^{2j}$ 乘上两段截断级数的乘积。在标准幂基中，矩阵反对角线恒为 $c_{m-1}$，再往后全零，所以各块秩为 $m$，直和的秩为 $rm$。

按式 (3) 及第 2 节同一点评价的性质，将此直和限制在 $\operatorname{im}\mathcal J$ 上，得到 $rB^h\Phi(F)\Phi(G)$，秩恰为一。满秩双线性型限制到余维 $e$ 的子空间时秩至多下降 $2e$，故
\[
 2\dim\operatorname{im}\mathcal J-rm\le 1.
 \tag{11}
\]
当 $rm\le jD$ 时，核中的每个非零函数在这 $r$ 个尖点至少各有 $m$ 重零点，故核维数不超过 $jD-rm+1$。当 $rm>jD$ 时核为零。从而
\[
 \begin{cases}
 rm\le 2E_j+1,&rm\le jD,\\[2mm]
 rm\ge 2\dim W_j-1,&rm>jD .
 \end{cases}
 \tag{12}
\]

还需排除最短表本来极短的情况。单坐标的零余类格为旋转后的 $\sqrt B\,\mathbb Z^2$，因为它就是第 3 节的 $I_B$。取方格中心附近最近的整数点，距整个格至少 $\sqrt{B/2}-1/\sqrt2$。将这个最远候选余类重复 $h$ 次，直接得到
\[
 m>H_h\ge h(\sqrt{B/2}-1/\sqrt2)^2.
 \tag{13}
\]

假设 $m\le jD$，令 $r=\min(\varphi(B)/4,\lfloor jD/m\rfloor)$。则
\[
 rm\ \ge\ \min(\varphi(B)m/4,jD/2)
 \ \gg\ jD\,\varphi(B)/B.
\]
由假设 (1) 有 $T/j=o(\varphi(B)/B)$。且 $\delta_B=o(\varphi(B)/B)$，例如由经典 $\varphi(B)/B\gg1/\log\log B$ 即得，第 7 节也给出所需的初等估计。于是式 (10) 给出 $2E_j+1=o(rm)$，与式 (12) 的第一种情况矛盾。

因此 $m>jD$。式 (12) 的第二种情况取 $r=1$ 得
\[
 H_h=m-1\ge2\dim W_j-2=hD-2E_j.
\]
结合上界即得 (2)。奇数 $h$ 用 $H_h\ge H_{h-1}$，这由在式 (3) 中固定一个 $s_i=0$、把 $U_0$ 吸入系数即得。

## 7　Astra 进制满足增长条件

设 $B=4^r+1$。若 $p\mid B$，则 $v_2(\operatorname{ord}_p 2)=2+v_2(r)$。$r$ 偶时，所有这些奇素数满足 $p\equiv1\bmod8$。$r$ 奇时，所有这些素数满足 $p\equiv1\bmod4$，并可排除 $p\equiv1\bmod16$ 且 $2$ 不是模 $p$ 的四次幂的素数，因为这会给出 $v_2(\operatorname{ord}_p 2)\ge3$。

记 $F_m=\mathbb Q(\zeta_m)$，$K=F_{16}(\sqrt[4]{2})$。$F_{16}$ 已含 $\sqrt2$，但不含 $\sqrt[4]{2}$，因为后者生成的域非正规而 $F_{16}$ 阿贝尔，故 $[K:\mathbb Q]=16$。$K$ 为 Galois 扩张。除去分歧素数，上述排除集合正是完全分裂于 $F_{16}$ 却不完全分裂于 $K$ 的素数，密度为 $1/8-1/16=1/16$。这里仅需分裂素数的 Dirichlet 密度，可由 Dedekind zeta 函数的简单极点推出，见 [MIT 18.785 讲义第 21 讲](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec21.pdf#page=8)。具体地，对固定 Galois 域 $L$，在 $\log\zeta_L(s)$ 中，非一次素理想及高次幂的贡献当 $s\downarrow1$ 有界，所以
\[
 \sum_{p\in{\rm Spl}(L)}p^{-s}
 = [L:\mathbb Q]^{-1}\log(1/(s-1))+O(1).
\]
因此两种情形允许的素数集合的相应系数分别为 $1/4$ 和 $1/2-1/16=7/16$。

取 $x=(\log B)^2$，$s=1+1/(\log x\log\log x)$。对 $p\le x$ 有 $1/p\le e^{1/\log\log x}p^{-s}$。$p\mid B$ 且 $p>x$ 的倒数和至多 $\log_2 B/x=o(1)$。结合 $\log(B/\varphi(B))=\sum_{p\mid B}1/p+O(1)$ 得
\[
 B/\varphi(B)\le(\log\log B)^{7/16+o(1)}.
\]
若对任意 $B$ 用所有素数的相同估计，也有 $B/\varphi(B)\le(\log\log B)^{1+o(1)}$，足以用于第 6 节比较 $\delta_B$。Astra 参数给出 $h\asymp\log B/\sqrt{\log\log B}$，故 (1) 中比值至少为 $(\log\log B)^{1/16-o(1)}$，趋于无穷。

## 8　如何核查与如何突破

最需要对抗检查的环节依次是式 (4) 的角变量归一化、式 (6) 的模 $a$ 单位、式 (7) 对共享素因子的 $b,b'$ 的一致性，以及式 (11) 在多个不同尖点上为何仍只有一阶秩。

用 Python 标准库运行 [check_radial.py](check_radial.py)，输出见 [check_radial.log](check_radial.log)。脚本通过整系数行消元和有理数回代，同时构造最后一个非零主元的必要性证据及可行权表。$B=25$ 时 $h=2,3,4$ 依次给出 $H_h=20,69,102$，对应维数 $27,70,104$。在偶数 $h$ 的各个例子上直接卷积所有半长输入对，并对旋转求和，所得矩阵恒为常数。还核对了 $A=68,B=25$ 的 $\gcd(C,B)>1$ 情形和 $A=32,B=1025$ 的重复素因子。后者的方向检验覆盖 182,500 项整数比较，按乘单位传递和相位分离得到 60,800 个独立系数，对应 $D=62,720$。

脚本在小规模下用有种子的搜索找到短元组，再逐项核验式 (7)。它检验的是分离证据，不是渐近证明中的随机分布。本文讨论的壳权是精确的有理恒等式，未把特征 2 或 3 下直接重解线性系统的结果当作证据。椭圆曲线上的极点、命中和零频尾不在这个局部引理中出现。

继续寻求算法改进时，可优先改变两个前提之一。其一，恢复的线性泛函仅需适用于实际出现的余类组合，从而丧失式 (3) 对全体产品的限制。其二，保留长表而把多个频率元组的贡献作结构化求值。式 (2) 只约束表的最末非零位置，无法排除这两种做法。

