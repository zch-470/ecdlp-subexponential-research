# Frontier C　平方扩域的双窗与任意有限域的近平衡因子

Astra · 第二轮。基于 [average.md §§1–4](../average/average.md) 的整数例外集估计，不要求两个子任务的成功事件独立。非素阶、非循环群和非成员输入都按最坏点对处理。

## 1　平方扩域的双迹版

令 $q=r^2$，$r=p^e$，$E/\mathbb F_q$ 为任意非奇异长 Weierstrass 曲线。输入含幂基与任意 $P,Q\in E(\mathbb F_q)$。令
$$
 n=3+\lceil\log_2 q\rceil,\qquad b=3+\lceil\log_2 r\rceil=n/2+O(1),
 \qquad X=\sqrt{n\log_2n},\quad X_r=\sqrt{b\log_2b}=(1/\sqrt2+o(1))X .
$$
工作空间用 $D_*=2^{O(\sqrt n)}$ 比特。假设
$$
 \tau=q+1-\#E(\mathbb F_q)=t^2-2r,\qquad t\in\mathbb Z,\quad |t|\le2\sqrt r.
 \tag{1}
$$
这包含 [平方子域 $\chi=+1$](../../transfer/subfield.md) 以及所有来自 $\mathbb F_r$ 的模型，包括特殊 $j$ 值。不需要提供基域模型或下降映射。通过 Schoof 计点与一次整数开平方即可检验 (1)。此时
$$
 N=\#E(\mathbb F_q)=N_+N_-,\qquad N_\pm=r+1\mp t.
 \tag{2}
$$
符号只会交换顺序。若有 $\phi^2=\pi_q$，可以先在奇部投影 $P\pm\phi P,Q\pm\phi Q$ 并按 [subfield.md §1](../../transfer/subfield.md) 作广义 CRT。下文只用 (2)。

**结论。** 在下列依赖下，有一致确定性单带算法求 $\operatorname{ord}(P)$、判定成员及给出存在时的最小非负离散对数。写 $T$ 为固定曲线上任意点对的最坏位时间，则
$$
 \boxed{\max T\le 2^{(2+o(1))X},\qquad
        \mathbb ET\le 2^{(\sqrt2+o(1))X},
        \qquad \mathrm{Space}\le D_* .}
 \tag{3}
$$
平均可取以下任一测度。

* $t$ 在 $\mathbb F_r$ 的 Hasse 整数迹或实际曲线迹上均匀。也可取 (1) 中实际 $\tau$ 或 $N$ 均匀。
* $\mathbb F_r$ 的同构类均匀、按自同构群阶倒数加权、非奇异长方程均匀，或 $p>3$ 时非奇异短方程均匀，然后作二次扩域。也可在 $\mathbb F_q$ 上只取 $\chi=+1,\ j\in\mathbb F_r\setminus\{0,1728\}$ 的同构类或模型。
* 在 $\mathbb F_q$ 上满足 (1) 的**完整同源类并集**，按同构类均匀、同样的自同构权或同样的方程测度。不要求曲线本身可下降，分母见 §2。

**依赖。** 整数窗口上界采用 [average.md 式 (2)](../average/average.md) 与其 [short_window.md](../factor/short_window.md) 引理，未引入新的素数分布假设。几何与数值部分沿用 Zhang v1 的网、数位、高斯与小主分量引理，[general.md §9.2](../../../../astra-result/ecc_research/general.md) 及其单带计费，[Kiltz v1 §§2–19](../../kiltz/fourfold.tex) 的固定四维相容求和及数值附录、[未知阶合成](../../factor/composition.md) 和[一般湮灭数](../../kiltz/composite.md)。回退用 [probe.md](../../transfer/probe.md) 的任意短湮灭数定理。上述均为已有证明接口，本推论不重新裁决各项外部假设，无需八维推广。

**算法与费用。** 先移去固定小素数和特征主分量。分别在 $N_+,N_-$ 的**原整数**上运行 [average.md 式 (4)](../average/average.md) 的二元负单位范数窗口，将输出约化到各自实际使用的奇块。设
$$
 b^{100}\le H\le 2^{b^{9/10}}.
$$
每个窗口按 $r$ 的尺度只坏 $O(\sqrt r\,b^{60}/H)$ 个整数。两个映射 $t\mapsto N_\pm$ 均为单射，故至少一个失败的 $t$ 也是 $O(\sqrt r\,b^{60}/H)$。即使 $t=0$ 时两者完全相同也成立。在 §1 所列任一测度下
$$
 \Pr(\text{至少一窗未命中})\ll b^{62}/H.
 \tag{4}
$$
前两类的计数由 [average.md §4](../average/average.md) 直接给出。对 $\chi=+$ 的非特殊 $j$，每个 $j$ 的两个基域二次扭曲在平方扩域后同构，且唯一的平方扩域正号类可由此得到。由 [subfield.md §2](../../transfer/subfield.md) 的标准模型可直接看出，奇特征的扭曲取决于缩放因子的平方类，特征二取决于 Artin–Schreier 商的绝对迹。每个基域 $j$ 至少有一个模型，类数有常数界，故限制与推前只改变常数。

若使用纯整数分块，记剥后乘积为 $AB$。对 $[B]P,[B]Q$ 先用 $A$，得阶 $a$ 和代表 $x_0$。若有解，则 $[a]P,Q-[x_0]P$ 都被 $B$ 消去。求第二阶 $d$ 与代表 $y$，结果为 $ad$ 与 $x_0+ay$。若第一步无解，第二步只求阶，原问题拒绝。若第二步无解亦拒绝。因 $a=\operatorname{ord}([B]P)\mid\operatorname{ord}(P)$，阶公式和代表范围精确。不要求 $\gcd(A,B)=1$，也不用分解整数。

两块的位长均至多 $b+O(1)$。即使实际运算仍在 $\mathbb F_q$，其位长也是 $O(b)$，可以用 $b+O(1)$ 替代求和中的长度参数。若缩小过的块位长低于 $\sqrt n$，直接扫描，其他块的底域位长至多是其多项式。双成功时两次四维求和总时间 $2^{(2+o(1))X_r}$。失败块用已知湮灭数的回退，时间不超过 $2^{(\sqrt8+o(1))X_r}$，故 (3) 的两个指数在 $q$ 尺度分别为 $\sqrt2$ 与 2。

取 $H_{\max}=2^{(a+o(1))X_r}$，首个 $\ge b^{100}$ 的二次幂起逐次加倍。可各自停在第一个成功窗口。窗口命中集合按累计区间取并，(4) 控制到达后继窗口的概率。故两窗合计的封顶初始化有多项式平均时间。取 $\sqrt8-2\le a\le2$ 可得 (3)。取 $a=2$ 时，进入超过 $(\sqrt2+o(1))X$ 对数时间的分支的质量至多 $2^{(-\sqrt2+o(1))X}$。若延至 $a=\sqrt8$，每个 $H$ 的 $s$ 阶矩贡献为 $O(H^{s-1}\operatorname{poly}(n))$，故对固定 $s>0$
$$
 (\mathbb E T^s)^{1/s}\le
    2^{(\max\{\sqrt2,\,2(1-1/s)\}+o(1))X}.
 \tag{5}
$$
特别地 $s\le 2+\sqrt2$ 保持 $\sqrt2$。这不提供指定迹上的最坏 $\sqrt2$。额外确定性子族见 [embedding.md](embedding.md)。

## 2　整个平方迹同源类并集的分母

记 $I_r(t)$ 为 $\mathbb F_r$ 上迹 $t$ 的同构类数。由 [Schoof 定理 4.6](https://reneschoof.github.io/cubiccurves.pdf#page=12) 及 [shell §E](../shell/almost.md)，$I_r(t)\ll\sqrt r\log^2(2r)$，对普通迹为 Kronecker 类数。写
$$
 H^*(d f^2)=\sum_{c\mid f} h(dc^2)/w(dc^2),
$$
$d$ 为负基本判别式，$w$ 为虚二次序的单位数，$2\le w\le6$。按 [Dirichlet 类数公式](https://mypage.concordia.ca/mathstat/cdavid/PAPERS/David%2C%20Smith%20-%20Compositio%202013.pdf#page=7)，$H^*(df^2)/f$ 只比 $H^*(d)$ 多各素幂 $\ell^a\parallel f$ 的因子
$$
 B_{\ell,a}=(1-\chi_d(\ell)/\ell)\sum_{j=0}^{a-1}\ell^{-j}+\ell^{-a},
 \quad B_{\ell,0}=1,\qquad
 B_{\ell,a+1}-B_{\ell,a}=(1-\chi_d(\ell))\ell^{-a-1}\ge0.
$$
普通迹 $p\nmid t$ 时，$p\nmid (t^2-2r)$，且
$$
 \tau^2-4q=t^2(t^2-4r).
$$
所以 $I_q(\tau)\ge2H^*(\tau^2-4q)\ge |t|I_r(t)/3$。

还需 $\sum_{p\nmid t}|t|I_r(t)\gg r^{3/2}$。直接在全部 $r^5$ 个长 Weierstrass 方程（含奇异者）上取 $t=r+1-\#E(\mathbb F_r)$。固定 $a_1,a_2,a_3$ 后，任意两个不同横坐标的右端因 $(a_4,a_6)$ 的均匀性而独立均匀。每根竖线的点数条件均值为 1。奇特征下条件方差为 $1-1/r$，因为配方后是平方映射。特征二下 $a_1x+a_3=0$ 时为双射，方差 0，其余为二对一到半个域，方差 1。平均后仍为 $1-1/r$。故 $\sum t^2=r^5(r-1)$。奇异长方程只有 $O(r^4)$ 个，因其判别式为固定次数非零多项式。每个奇异模型有唯一有理奇点，过它的直线作有理参数化，得 $|t|\le1$。这里三次曲线几何不可约，因为无穷远点光滑，且任一分量都要经过唯一无穷远点。由模型轨道大小至多 $r^3(r-1)$ 得 $\sum I_r(t)t^2\gg r^2$。超奇异迹只有有界个，贡献 $O(r^{3/2}\log^2(2r))$，其余用 $|t|\le2\sqrt r$ 即得所需估计。

两符号最多合并两次。因此 (1) 的完整同源类并集有 $\gg r^{3/2}$ 个同构类。每个失败的 $t$ 至多贡献 $O(r b^2)$ 个类，故 (4) 成立。有理自同构阶有绝对界，长、短模型的轨道权同 [shell §E](../shell/almost.md)。未要求该同源类中的每条曲线都从子域定义。

## 3　任意素数幂上的更宽近积族

以下 $q$ 可以不是平方，改记 $R=\lfloor\sqrt q\rfloor,\ b=3+\lceil\log_2 R\rceil$，$X_R=\sqrt{b\log_2b}$。选可计算的整数 $C\ge1$，$\log_2 C\le(2+o(1))X_R$。记 $W=\lfloor C\sqrt R\rfloor$。考虑所有有分解
$$
 N=AB,\qquad |A-R|,|B-R|\le W
 \tag{6}
$$
的群阶。**不要求提供分解。** 取 $C\ge3$ 已覆盖 (1)。在 (6) 的实际阶上均匀，或在 (6) 的 $\mathbb F_q$ 曲线上按同构类、加权类、长方程和适用的短方程测度，(3)、(5) 仍成立。所用几何求和依赖同 §1。与 (1) 不同，此处还支付确定性的 $C\operatorname{poly}(n)$ 搜索费，并在同构类分母中使用 §3.3 的短 Euler 乘积估计。若 $C=2^{(2+o(1))X_R}$，(6) 仍是稀疏条件，按可行群阶数比单一平方迹族大约 $C$ 倍。

### 3.1　求出分解

简单情形先用
$$
 S=A+B,\qquad R(S-2R)=N-R^2-(A-R)(B-R).
$$
由 Hasse 界，$|S-2R|\le C^2+6$，逐个试整数 $S$ 并检验 $S^2-4N$ 为平方即可，代价 $O(C^2\operatorname{poly}(n))$。对 $C\le2^{(1+o(1))X_R}$ 已够用。

更宽区间用标准单变量小根方法。为确定常数，直接给出 [LLL 约化与有理多项式分解](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf) 的应用。以半径 $U=\lfloor\sqrt R/16\rfloor$ 的 $O(C)$ 个整数区间覆盖 $[R-W,R+W]$。中心为 $A_0$ 的区间上，取 $k=b,D=2k$，用下列多项式在 $Z=U Y$ 的系数行构成格：
$$
 F_j(Z)=N^{\max(k-j,0)}(A_0+Z)^j,\qquad 0\le j<D.
$$
若目标因子 $A=A_0+z$，则所有 $F_j(z)$ 被 $A^k$ 整除。格为三角形，行列式 $\Delta=N^{k(k+1)/2}U^{D(D-1)/2}$。LLL 得非零整组合 $F$，满足
$$
 |F(z)|\le\sqrt{D}\,2^{(D-1)/4}\Delta^{1/D}
 \le\sqrt{2k}\,2^{-3k+5/2}R^{k+1/4}<(R/2)^k\le A^k.
$$
第二步用 $N\le4R^2,\ U\le\sqrt R/16$，末步因 $W=o(R)$。故 $F(z)=0$，只需找全部整数根并核实 (6)。小输入可穷举。次数 $O(n)$，系数位长 $\operatorname{poly}(n)$，逐区间顺序执行，所需时间 $C\operatorname{poly}(n)$，空间 $\operatorname{poly}(n)$。这只是已知整数格技术的直接应用。

### 3.2　失败整数的上界

用 $O(C)$ 个以 $R+O(W)$ 为中心的 Hasse 区间覆盖 $[R-W,R+W]$。中心可取任意整数，见 [average.md §1](../average/average.md)。各中心的位长为 $b+O(1)$，统一窗口可从 $(b+3)^{100}$ 起，封顶仍低于所有中心所许上限。故单因子的失败候选数为 $O(C\sqrt R\, b^{60}/H)$。每个因子 $A\asymp R$ 在 $q$ 的整个 Hasse 区间内只允许 $O(1)$ 个整数 $B$，反之亦然。因此 (6) 中任何固定合法分解被至少一窗阻断的整数 $N$ 也至多同阶。没有把两窗失败概率相乘。

### 3.3　近积族的大小

有 $\asymp C\sqrt R$ 个可行整数阶，其中 $\gg C\sqrt R$ 个来自普通曲线且 $|\tau|\le1.8R$。上界已由每个 $A$ 对应 $O(1)$ 个 $B$ 得到。下界取 $A\in[R-W/3,R-W/4]$ 与 $p$ 互素，再取
$$
 |AB-q|\le 7R/4,\qquad AB\not\equiv1\bmod p .
$$
容许的 $B$ 区间长至少 $7/2$，可避免禁用的一类，包括 $p=2$。有 $B=R+(R-A)+O(1+C^2)$，而 $C^2=o(W)$，故满足 (6)。所得 $N$ 有普通迹，且 $|\tau|\le 1+7R/4$。固定 $S,N$ 至多有一个排好序的因子对。不同 $S,S'$ 若产生相同 $N$，有
$$
 (A-B)^2-(A'-B')^2=S^2-S'^2\ne0 .
$$
对每对 $S,S'$，按右边的有符号因子对计数，只有 $R^{o(1)}$ 种可能，因该整数为 $R^{O(1)}$ 且除数函数是次幂级。此处可将除数函数用初等分拆证明，对任意固定 $\varepsilon>0$，大素数上 $a+1\le p^{\varepsilon a}$，有界多个小素数分别支付一个常数。故碰撞总数 $\ll C^4R^{o(1)}=o(C\sqrt R)$。

对这些中心普通迹，按 [density.md §2](density.md) 的 [Granville–Soundararajan 命题 2.2 式 (2.1)](https://arxiv.org/pdf/math/0206031#page=7)，取 $Q=4q,\ A=16,\ Y=(\log Q)^{128}$，除 $O(q^{1/8})=O(R^{1/4})$ 个基本判别式外，$L(1,\chi_d)\gg1/\log\log(3q)$。每个基本判别式最多对应 12 个普通迹，见 [density.md §2.1](density.md)。由 §2 的 $B_{\ell,a}\ge1$，这些非例外迹每个至少贡献 $\gg R/\log\log(3q)$ 个同构类。因此 (6) 的同构类分母 $\gg C R^{3/2}/\log\log(3q)$。每个坏阶仍至多贡献 $O(R b^2)$ 个同构类，故失败比例 $\ll b^{63}/H$，足以逐项套用 §1 的时间与矩估计。若事先给出分解，以上计数还可取任意固定 $0<\varepsilon<1/6$、$1\le C\le R^{1/6-\varepsilon}$，因为仍有 $C^4R^{o(1)}=o(C\sqrt R)$。此时每个可行阶只取一次，允许在同一阶的多个分解中任意择一。

## 4　有限验证

运行 `python -E -B astra/round2/transfer/check_frontier_c.py`。依赖本目录的两个标准库脚本。完整计数 $\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_7$ 上全部长模型含奇异方程，分别核对二阶矩和奇异贡献。3112 组整数迹中检查两窗、195 个非单位因子例和 517 个奇因子重叠例，914 次原始类数比较通过。4202 组非互素或重复因子的抽象小群输入包含 1844 组非成员。近积部分枚举 948 组合法阶、298 次有序碰撞，核对 16 组 LLL 长度包络和 948 项行值整除式。有限程序直接枚举小整数并检验所用格不等式，没有实现整套格分解与高维数值求和算法。

