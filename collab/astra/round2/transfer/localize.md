# 增长维数下的首层共享数位与末层低维化判据

Astra · 第二轮。记 $q=p^e$，$n=3+\lceil\log_2 q\rceil$，$X=\sqrt{n\log_2 n}$，$D_*=2^{O(\sqrt n)}$，$G=2h=O(\log n)$。接 [非分裂恢复](../jets/recovery.md)、[短标记表](compiler.md) 及 [单曲线插值](../jets/slice.md)。以下结果分别控制首层、末层的特定降维方案。尚未以此计算所有中间层的支路和。

## 1　原始乘积的首层

**命题。** 以 [Kiltz v1](../../kiltz/fourfold.tex) 的联合样本公式、[合数阶合成 §4](../../factor/composition.md)、Zhang v1 §§3–10 和 [general.md §§2.2、8](../../../../astra-result/ecc_research/general.md) 的换标架、共同壳权及数值引理为前提。对任意特征的非奇异长 Weierstrass 曲线，已知奇数 $M<2^n$ 与 $p$ 互素，已知 [recovery.md §2](../jets/recovery.md) 的迷向铅笔。原始联合样本按第一个方向作一次完整求和，以其他方向及小标记作固定偏移，可在确定性单带位时间 $2^{(2+o(1))X}$ 和 $D_*$ 比特内完成。允许 $G=O(\log n)$、重复标记和未知真实阶。这里固定标签按 [compiler.md §4](compiler.md) 只需小盒，其系数与原始探针替换矩阵的条目位长均为 $O(n)$。若某个标签本身只是多项式位长，可先利用原准周期性把非数位常量部分作整周期规约，并记住混合倍率。

**原因。** 所有椭圆因子都在同一条 $E$ 上。第 $i$ 个因子的原始四列为 $P,Q,D_1,D_2$，其中 $D_\nu$ 是两个小网格基点的 $[M]$ 像。其索引为
$$
 (\alpha_i(j),\beta_i(j),a_i,b_i),
 \quad \alpha_i(j)=A_i j+C_i,\qquad \beta_i(j)=B_i j+E_i.
$$
因子数为 $G$，各常数 $O(n)$ 位。按 Kiltz §2 取基数 $B=2^{2\lceil n/(2\lceil\sqrt n\rceil)\rceil}+1$，$d\sim2\sqrt{n/\log_2 n}$，$g=\lceil\lceil\sqrt n\rceil/d\rceil$，$Y=B^g$。把 $j$ 写作冗余数位 $j=\sum_s B^s d_s$，每个 $d_s$ 是小变量的整仿射式。展开 $A_i=\sum_a B^a A_{ia}$，$C_i=\sum_a B^a C_{ia}$ 后，
$$
 \alpha_i(j)=\sum_t B^t\left(C_{it}+\sum_{a+s=t} A_{ia}d_s\right).
$$
所有 $i$ 共享同一批 $O(\sqrt n)$ 个 $[B^t]P$ 的位移列。对 $Q,D_1,D_2$ 同样处理，列数并未乘 $G$。位移及网标架补偿按 general.md §2.2 的单位公式处理。具体地，先试扫低阶，余下时每列独立加一个小的 $P$ 整数倍以避开原点与横坐标碰撞，再从 $P$ 的总系数中补回。涉及纯基列的单位标架由实际单列和混合线求出，不以原点处的零网值作分母。

外部指数含 $\alpha^2/M,\ \beta^2/M,\ \alpha\cdot\beta/M$。原联合样本使用固定整数代表后再对方向标签作线性代换。因为整个 $e$、$f$ 两半各自全迷向，交叉矩阵反对称，三个**系数**多项式均可整除 $M$，含混合项也成立。给定 $\Gamma^{u j^2+v j+w}$，在输入局部环先以二进幂算出各基 $\Gamma^{uB^{i+k}},\Gamma^{vB^i},\Gamma^w$。只将 $d_i d_k,d_i$ 等短指数送入数值引理。小标记混合指数同理。

由此按原始椭圆网的一维 Tate 插值处理乘积，与 [probe.md §5](../../transfer/probe.md) 的多因子求和相同。仅有 $O(\sqrt n)$ 个相异椭圆点列，列上的二值分支可逐次列出。额外 $G$ 个普通 theta 角放在一个附加球，过截断半径后全体项的阶一致足够高，这一步也可直接用 [Kiltz L1645–1667](../../kiltz/fourfold.tex) 的平方和估计。总次数及位长界乘 $O(G)$ 后仍在 $D_*$ 内。所有壳权分母在实际提升上统一相除，精度用 [compiler.md §4](compiler.md) 的日程。费用为 $D_*Y^2 n^{d/2}$。本命题是原始数位卷积的应用，并未给出通用增长维求和器。

## 2　少数标记的直接线性代换

若要用 $k$ 个任意生成元，通过系数绝对值至多 $D_*$ 的线性组合表示所有 $s=O(\sqrt n)$ 个数位标记，又以绝对值至多 $D_*$ 的短数位覆盖一个阶 $m$ 方向的全部倍点，则
$$
 m\le (1+2sD_*^2)^k .
$$
理由是每个最终系数绝对值至多 $s D_*^2$。因此 $\log m\asymp n$ 时须有 $k=\Omega(\sqrt n)$。该下界仅针对整数线性代换。首层通过让每个共享点来自同一维数 1 的底曲线解决了单点的投影度。次层若把每个共享点改回一般 $G$ 维点，独立投影仍有 $(4^G G!)^{\Omega(\sqrt n)}$ 份支路。

## 3　末方向位于小阿贝尔子簇意味着什么

以下是精确格论命题。令 $m>1$ 为任意已知奇数，$R=\mathbb Z/m$，$W\subset W'\subset R^G$ 为分裂全迷向直和项，秩分别为 $h-1,h$，$W'=(W')^\perp$，$W'=W\oplus Rw$。要求 $w$ 在 $W^\perp/W$ 中有阶 $m$。定义
$$
 \Lambda_U=\{z\in\mathbb Z^G:z\bmod m\in U\}.
$$
对一个 $t$ 维有理子空间 $V\subset\mathbb Q^G$ 置
$$
 L=V\cap\Lambda_{W^\perp},\quad
 K=V\cap\Lambda_W,\quad
 S=V\cap\Lambda_{W'},\quad
 \chi=\frac{[L:K]\det\operatorname{Gram}(L)}{m^t}.
 \tag{1}
$$
这里所有 Gram 矩阵均相对整数行基，以标准内积计算。

**命题。** 假设 $V$ 中有 $b\in L$ 满足 $b\equiv w\bmod W$，即 $b-w\in\Lambda_W$。若 $\gcd(\chi,m)=1$，则
$$
 [L:K]=m^2,\qquad [L:S]=m,\qquad
 P=\operatorname{Gram}(S)/m\ \text{是行列式 }\chi\text{ 的正定整型}.
 \tag{2}
$$
而且存在模 $m$ 的本原列向量 $a$ 使 $a^t P a=0\bmod m$。这里本原意为坐标与 $m$ 的共同最大公因数是 1。

**证明。** 有 $mL\subset K\subset S\subset L$。由于 $W^\perp$ 与 $W$ 正交，$K/m\subset L^\vee$，此处 $K/m$ 表示格的逐坐标缩放。内积的余体积关系给
$$
  [L^\vee:K/m]=\operatorname{covol}(L)\operatorname{covol}(K)/m^t=\chi,
$$
故 (1) 是正整数。模 $m$ 内积在 $L/K$ 上非退化。事实上若 $x\in L$ 与 $L$ 全部正交模 $m$，则 $x/m\in L^\vee$，其在 $L^\vee/(K/m)$ 中的类被 $m$ 消去，故因互素而为零。由此 $x\in K$。

自然单射 $L/K\hookrightarrow W^\perp/W$ 的目标大小为 $m^2$。$b$ 的类有阶 $m$，故由非退化性，$x\mapsto x\cdot b\bmod m$ 在 $L/K$ 上也是阶 $m$ 的字符，像为整个 $R$。核含 $Rb$，因为 $w$ 迷向。因此 $|L/K|\ge m^2$，单射必满。$S/K$ 恰是 $Rw$，故 $[L:S]=m$，且 $L/S$ 循环。$S$ 的内积均被 $m$ 整除，行列式按指数平方缩放，得到 (2)。

取 $v\in L$ 表示 $L/S$ 的生成元，设 $s_i$ 为 $S$ 的整数基，写 $mv=\sum_i a_i s_i$。若某素数 $\ell\mid m$ 整除所有 $a_i$，则 $(m/\ell)v\in S$，矛盾。故 $a$ 本原，且 $a^tPa=m\|v\|^2$。这也证明了 $t=1$ 时若含这个方向则不可能有 $\gcd(\chi,m)=1$。

## 4　解析几何解释

在 [recovery.md §3](../jets/recovery.md) 的复解析模型，选 $E=\mathbb C/(\mathbb Z+\tau\mathbb Z)$，$P=1/m$，$D=\tau/m$，$\widetilde P=1/m^2$。把商空间坐标统一乘 $m$，第 $h-1$ 步输出为
$$
 Y=\mathbb C^G/(m^{-1}\Lambda_W+\tau\Lambda_{W^\perp}),\qquad
 T=w/m\bmod (m^{-1}\Lambda_W+\tau\Lambda_{W^\perp}).
$$
因为 $[m]^*L_E$ 的原 Riemann 形式是 $m^2$ 倍标准形式，缩放后是标准形式。任意有理 $t$ 维方向 $V$ 给出
$$
 B_V=V_\mathbb C/\big((K/m)+\tau L\big).
$$
其限制极化的空间维数 $h^0(B_V,L_Y|_{B_V})$ 由 Riemann 形式交叉块的行列式给出，正是 (1) 的 $\chi$。$T\in B_V$ 等价于 §3 的 $b$ 存在，因为实部条件是 $w/m$ 与 $V_\mathbb R$ 相差一项 $\Lambda_W/m$，虚部可取零。把 $T$ 换为单位倍数条件不变。其他提升 $\widetilde P$ 若添加互补方向上的 $m$ 挠点，因 $w\in W^\perp$ 也已在商核中。

若 $E$ 无复乘，则 $Y$ 的每个阿贝尔子簇均是上述形式。事实上对该子簇的有理同调子空间取极化正交补，得复线性的有理投影。乘整数清分母后，在与 $Y$ 同源的 $E^G$ 上是自同态。因此矩阵系数在 $\operatorname{End}^0(E)=\mathbb Q$，像来自有理子空间 $V$。这里的无复乘限定是关于特征零提升。没有假设有限域曲线的几何自同态环只有整数，也没有声称其全部特殊纤维子簇都按原样提升。

**椭圆方向的更强界。** 对本原 $z\in\mathbb Z^G$，若 $T$ 在对应椭圆子簇上，则 $kz\equiv w\bmod W$ 对某整数 $k$ 成立。右边在商群有阶 $m$，故 $k$ 为单位，$z\in\Lambda_{W^\perp}$ 且 $z^2\equiv0\bmod m$。这里 $z^2$ 表示内积。于是 $L=\mathbb Z z,K=mL$，$\chi=\|z\|^2\ge m$。所以原始乘积的椭圆列法不能直接将末方向放进有界次数的单一椭圆子簇。

## 5　算术后果和费用

设 $t=O(1)$，$\chi\le H$，$H=2^{O(\sqrt n)}$，$m\asymp q$ 或 $\log m\asymp n$。若 $V$ 已给，(1)–(2) 和 $a$ 可用整矩阵的 Smith 或 Hermite 标准形求出。$\gcd(\chi,m)>1$ 时得到真因子，因为 $H<m$。余下按 (2) 处理。固定维 LLL 约化正定整型 $P$ 后，其系数均为 $O_t(H)$。这是因为首个正交长度平方至少为 1，约化后相邻平方长度下降至多一半，且乘积为 $\chi$。对 $a$ 施以相应逆变换。用有理消元并清分母得到
$$
   \sum_{i=1}^t c_i z_i^2=0\bmod m,\qquad
   0<c_i\le H^{O_t(1)}\,O_t(1),
$$
变量线性代换的行列式与分母同样小。任一非单位小整数给出真因子，否则保持本原性。逐个枚举 $c_i$ 的四平方分解，再用任一单位坐标归一化，得到至多 $4t-1$ 个模平方的和为 $-1$。若某个非零坐标非单位，直接取得真因子。费用为确定性单带 $D_*$ 位时间和工作空间，假设输入的 $V$ 编码长度亦在 $D_*$ 内。该整数规约无 ECDLP 数值依赖。

当 $H\le 2^{O(\sqrt n/G)}$，给定 $m,W,W'$ 后仅需上述 $V$ 的存在承诺。若 $\chi$ 可能有小素因子，先试除 $m$ 至 $H$，命中即得真因子。否则 (2) 的格 $m^{-1/2}S$ 有固定秩并存在平方长度 $O_t(H)$ 的一组基。其所在格 $m^{-1/2}\Lambda_{W'}$ 为整幺模格。对后者 LLL 约化后，用半径 $O_t(\sqrt H)$ 枚举。从末轴递推时，每个正交长度至少 $2^{-O(G)}$，来自第一长度至少 1 和相邻长度界。因此节点数至多
$$
 2^{O_t(G^2+G\log(2H))}\le D_* .
$$
选取 $t$ 个独立向量，取其有理张成空间，逐一复核 (1)–(2) 和方向条件。固定 $t$ 次幂仍在 $D_*$ 内。缩放只用于界，实际计算用整数 Gram 矩阵。

**解释。** 若有人能为每个已知奇 $m$ 的已知铅笔构造一个如上的末层低维化，就能先在合成的已知 $x$ 上做该整数初始化。若每次有真分裂则对子模数重新使用相同承诺，按 [general.md §9.2](../../../../astra-result/ecc_research/general.md) 允许非互素。最后在有界个模平方条件下按 [recovery.md §§1–2](../jets/recovery.md) 的固定维规约，以其所列 Kiltz v1、Zhang v1、general.md 数值假设取得确定性单带时间 $2^{(2+o(1))X}$、空间 $D_*$。这只说明这类降维已足以解决整数入口，未证明其总是存在。给定实际未知对数所对应的隐藏 $W$ 时，也不能自动把上述枚举当成已完成。

## 6　数值与格检验

`python -E -B astra/round2/transfer/check_localize.py` 用标准库验证 3690 个有符号冗余位卷积与整指数恒等式。在 $m=3,5,7,9,11,13,15,17,25,35,49,65$ 上，以秩四显式铅笔、整数剪切和全部非空坐标子空间，独立进行 9000 次格测试。2477 个子空间含末方向，14 个为椭圆方向且极化度都被 $m$ 整除。其余含方向且度互素的情形中，192 个秩二、2 个秩三、600 个秩四通过 $[L:K]=m^2$、$[L:S]=m$ 及本原模零向量验证。测试不进行任何实际密钥或有限尺度的复杂度评估。

