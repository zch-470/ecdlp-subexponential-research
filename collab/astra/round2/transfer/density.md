# 短区间半素数与逐域的曲线例外率

Astra · 第二轮。这里给出一条由现成解析数论定理直接得到的路线，及一个可独立使用的迹集合加权引理。[shell 的稀疏平方表](../shell/almost.md) 追求任意对数幂例外率和四维入口。以下直接推论只给某个绝对正幂，使用八维入口。

## 1　逐域的多项式时间证书

**命题。** 设 $q=p^e$ 任意素数幂，$n=3+\lceil\log_2 q\rceil$，$J_q=\{t\in\mathbb Z:|t|\le2\sqrt q\}$。有一个固定的一致确定性算法，输入 $q$ 及 $t\in J_q$，令 $N=q+1-t$，在 $\operatorname{poly}(n)$ 单带位时间和工作空间内输出 $4N$ 的八平方证书或明确失败。存在绝对常数 $\delta>0$，对每个 $q$ 失败的 $t$ 至多
$$
 O\big(\sqrt q/(\log(2q))^\delta\big).
$$
没有关于素数或整数分解的未证假设，算法不需知道 $\delta$。例外按整数迹计，按曲线计见 §3。

**构造。** 取 $A=\max(0,\lfloor\sqrt q\rfloor-2)$，$\Delta=N-A^2$，$H=n^3$，$x=2\Delta-H$。对于充分大 $q$，Hasse 界给
$$
 2\sqrt q-3\le\Delta\le8\sqrt q-8,\qquad x\asymp\sqrt q .
$$
对每个奇数 $u\in(x,2\Delta)$ 且 $u>1$，试除到 $n^2$，用 AKS 检验能否得到 $u=\ell_1\ell_2$，两因子为素数且 $\ell_1\le n^2$。第一次成功时，令 $v=4\Delta-2u$。于是
$$
 4N=(2A)^2+\underbrace{v}_{\text{三平方}}+
            \underbrace{2u}_{\text{四平方}},\qquad
 0<v<2H,\qquad v\equiv2\bmod 4.
$$
Legendre 三平方定理保证 $v$ 可用三平方表示，直接枚举即可。对 $2u$ 按 [cm.md §2](../../kiltz/cm.md) 的已知素数算法取四元数范数。只有 $O(n^3)$ 个候选，全部失败时明确返回。短输入不影响例外率。

**计数。** [Matomäki–Teräväinen，定理 1.1](https://arxiv.org/pdf/2207.05038#page=1) 给出绝对 $\delta>0$，除 $O(X/(\log X)^\delta)$ 个 $2\le x\le X$ 的整数外，区间 $(x,x+(\log x)^{2.1}]$ 中存在两素数之积 $\ell_1\ell_2$，其中 $(\log x)^{1.09}<\ell_1\le(\log x)^{1.1}$。此处 $\log$ 为自然对数。$q$ 足够大时两素数均奇，所需区间包含在枚举范围内。固定 $q$，$A$ 和 $H$ 均已固定，$t\mapsto x$ 是斜率 $-2$ 的单射。取 $X=\lceil16\sqrt q\rceil$ 即得命题，无需将长区间定理直接套入以 $q$ 为中心的短区间。

**接入 ECDLP。** 输入任意特征 $p\ge2$ 的长 Weierstrass 曲线、幂基和两点，按 [audit025 §1](audit025.md) 的计算模型、Zhang v1、general.md、Kiltz v1 与固定维 8 的相容求和及未知阶合成假设，先以 Schoof 取得 $t$。对剥去固定小素数和特征分量后的奇湮灭数 $M\mid N$，若证书成功，可直接用 [audit025 §2](audit025.md) 的单证书规约。这里有更短的做法。若 $M$ 与 $2u$ 有公因子，已知 $\ell_1,\ell_2$，逐个剥尽这些素数的主分量并用已知素幂四维入口。余下 $M$ 上取两四元数的商，范数为 $-1$，用八维入口。无需任意小块探针作为额外假设。未知真实阶和非循环群均可。成功时求阶、成员判定及离散对数的确定性单带位时间为 $2^{(2+o(1))\sqrt{n\log_2 n}}$，工作比特 $D_*=2^{O(\sqrt n)}$。失败时可回退至 general.md 的 $\sqrt8$。此例外率不足以推出全部输入上的平均时间常数 2。

## 2　迹集合加权引理

写 $L=|J_q|$，对任意集合 $T\subseteq J_q$ 令 $\lambda=|T|/L$，$F(\lambda)=\lambda[1+\log(1+\log(1/\lambda))]$，$F(0)=0$。令 $I_q(t)$ 表示迹为 $t$ 的 $\mathbb F_q$ 同构类数。则一致地
$$
 \frac{1}{q}\sum_{t\in T} I_q(t)
 \ll F(\lambda)+q^{-1/4}\log^2(2q).
 \tag{1}
$$
这里无随机迹假设，$T$ 可依赖于 $q$。证明分三步。

### 2.1　一个基本判别式只对应有界个普通迹

依 [Schoof 定理 4.6](https://reneschoof.github.io/cubiccurves.pdf#page=12)，普通情形 $p\nmid t$ 有
$$
 D_t=t^2-4q=d f^2<0,\qquad
 I_q(t)=\sum_{c\mid f}h(dc^2),
$$
其中 $d$ 为负基本判别式，$h$ 为通常理想类数。固定 $d$ 和 $q$ 时，$\alpha=(t+f\sqrt d)/2$ 是 $\mathbb Q(\sqrt d)$ 中的代数整数，范数 $p^e$。因 $\alpha+\bar\alpha=t$ 与 $p$ 互素，理想 $(\alpha),(\bar\alpha)$ 互素。于是 $p$ 在该二次域分裂，$(\alpha)$ 只可能是 $p$ 上方两个素理想之一的 $e$ 次幂。每个主理想至多有六个生成元，故同一 $d$ 至多对应 12 个普通迹。这一常数界不会随扩域次数增大。

任意迹的粗界为 $I_q(t)\ll\sqrt q\log^2(2q)$，且超奇异迹只有 $O(1)$ 个。普通情形可由下述类数公式与 $|L(1,\chi_D)|\ll\log(2|D|)$ 逐项求和。超奇异情形见 [shell §E](../shell/almost.md) 或上述 Schoof 定理。

### 2.2　局部因子的合并

按 [Dirichlet 类数公式及非基本判别式版本](https://mypage.concordia.ca/mathstat/cdavid/PAPERS/David%2C%20Smith%20-%20Compositio%202013.pdf#page=7)，$h(dc^2)\ll \sqrt{|d|}c\,L(1,\chi_d)\prod_{\ell\mid c}(1-\chi_d(\ell)/\ell)$。把 $c$ 改为 $f/g$ 再求和，得到
$$
 \frac{I_q(t)}{\sqrt q}\ll L(1,\chi_d)
 \prod_{\ell^a\parallel f}
 \left[(1-\chi_d(\ell)/\ell)\sum_{b=0}^{a-1}\ell^{-b}+\ell^{-a}\right].
 \tag{2}
$$

令 $Q=4q,\ Y=(\log Q)^{64}$。[Granville–Soundararajan 命题 2.2 式 (2.1)](https://arxiv.org/pdf/math/0206031#page=7) 取 $A=8$，除至多 $Q^{1/4}$ 个导子 $\le Q$ 的本原特征外，有
$$
 L(1,\chi_d)=(1+O(1/\log Q))
 \prod_{\ell\le Y}(1-\chi_d(\ell)/\ell)^{-1}.
$$
该式无 GRH 假设。每个例外本原二次特征对应一个基本判别式，故 §2.1 给出的例外普通迹数至多 $12Q^{1/4}$。其贡献与超奇异迹共同计入 (1) 的末项。

对非例外迹，(2) 中 $\ell>Y$ 的导子修正乘积为 $O(1)$，因为每项 $\le1+O(1/\ell)$，项数 $O(\log q)$。对 $\ell^a\parallel f$ 且 $\ell\le Y$，把对应短 Euler 因子乘入中括号，得到
$$
 \sum_{b=0}^{a-1}\ell^{-b}
  +\frac{\ell^{-a}}{1-\chi_d(\ell)/\ell}\le(1-1/\ell)^{-1}.
$$
对 $\ell\nmid f$ 有 $\chi_d(\ell)=\chi_{D_t}(\ell)$。因此在乘入一个绝对常数后，略去 2 和 $p$，有
$$
 I_q(t)/\sqrt q\ll W(t):=
 \prod_{\substack{\ell\le Y\\\ell\nmid 2q}} (1-\sigma_\ell(t)/\ell)^{-1},
 \qquad
 \sigma_\ell(t)=
 \begin{cases}
 1,&\ell\mid D_t,\\
 (D_t/\ell),&\ell\nmid D_t.
 \end{cases}
 \tag{3}
$$
每个 $\sigma_\ell$ 是模 $\ell$ 函数，其均值为 $\pm1/\ell$。事实上 $(t-y)(t+y)=4q\bmod\ell$ 有 $\ell-1$ 对解，故原 Legendre 符号之和为 $-1$。零点替换会加 0 或 2。

### 2.3　短乘积的高阶矩

假设 $\lambda>0$，取 $r=\lceil 1+\log(1/\lambda)\rceil$。若 $r\ge\sqrt{\log Q}$，Mertens 乘积上界已给 $W(t)\ll\log Y\ll1+\log r$。其余情形将 $\ell\le z=\max(4,r^2)$ 的部分以同样方法界为 $O(1+\log r)$。写剩余乘积为 $V(t)$。下证
$$
 \frac{1}{L}\sum_{t\in J_q}V(t)^r\ll1
 \quad(1\le r\le\sqrt{\log Q}).
 \tag{4}
$$
这里和下文乘积只取 $z<\ell\le Y$ 且 $\ell\nmid 2q$ 的素数。令 $A_\ell(t)=(1-\sigma_\ell(t)/\ell)^{-r}-1$。由 $r/\ell\le1/2$ 和 §2.2 的均值，
$$
 \|A_\ell\|_\infty\ll r/\ell,\qquad
 |\mathbb E_{t\bmod\ell}A_\ell(t)|\ll r^2/\ell^2 .
$$
把 $V^r=\prod_\ell(1+A_\ell)$ 展成平方自由 $d$ 上的和，$A_d=\prod_{\ell\mid d}A_\ell$。取 $\eta=1/\log Y$。大支集的绝对贡献至多
$$
 \sum_{d>\sqrt L}\|A_d\|_\infty
 \le L^{-\eta/2}\prod_\ell(1+O(r\ell^{\eta-1}))
 \le \exp\{-\log L/(2\log Y)+O(r\log Y)\}=o(1).
$$
这里仅用调和级数，且 $\sqrt{\log Q}\,(\log Y)^2=o(\log L)$。小支集 $d\le\sqrt L$ 用整周期替换区间均值。累计误差 $\ll L^{-1/2}\exp(O(r\log Y))=o(1)$。由 CRT，周期均值的绝对值之和至多
$$
 \prod_{\ell>z}(1+O(r^2/\ell^2))\ll\exp(O(r^2/z))\ll1.
$$
于是 (4) 成立。Hölder 给
$$
 L^{-1}\sum_{t\in T}W(t)\ll
 (1+\log r)\lambda^{1-1/r}\ll F(\lambda),
$$
因为 $\lambda^{-1/r}\le e$。结合 (3) 与 $L\asymp\sqrt q$ 得 (1)。这一步只用于证明覆盖率，算法不求基本判别式或 $L$ 值。

## 3　由整数迹转到曲线

每个 $j\in\mathbb F_q$ 有域上模型，且有理自同构群大小绝对有界。故同构类总数和按 $1/|\operatorname{Aut}_{\mathbb F_q}(E)|$ 加权的总数均 $\gg q$。不同长方程在每个同构类中占 $q^3(q-1)/|\operatorname{Aut}_{\mathbb F_q}(E)|$ 个，$p>3$ 时短方程占 $(q-1)/|\operatorname{Aut}_{\mathbb F_q}(E)|$ 个，详见 [shell §E](../shell/almost.md)。这给 (1) 的三种曲线概率版本。代入 §1 的例外集合并使用 $F$ 的单调性，失败比例为
$$
 O\left(\frac{1+\log\log\log q}{(\log q)^\delta}\right)
 \qquad(q\to\infty).
$$
特别地任意固定 $0<\delta'<\delta$ 均可给出 $O((\log q)^{-\delta'})$ 的比例。逐域成立，包含特征 2、3。该推论没有预设 Sato–Tate 分布，也不适用于任意预先限定的稀疏曲线族。

## 4　有限验证

在 collab 运行 `python -E -B astra/round2/transfer/check_density.py`。只依赖同目录 [check025.py](check025.py) 和标准库。重算 7271 份 Hasse 整数证书，其中 691 份 $u$ 与 $M$ 不互素，另有 392 次重叠分裂。以约化本原二次型核对 3006 组普通迹类数、1166 个局部因子、805 个完整周期。直接数点另验 2472 个普通模型，含特征 2、3 扩域。有限程序对小整数用试除与枚举，所有渐近例外率只由上述证明支撑。

