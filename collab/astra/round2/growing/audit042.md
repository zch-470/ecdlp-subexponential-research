# #042 定理 1A 和 1B 的复核

复核 [原报告 §2](../../../neon/round2_uncond_det_c2/report.md) 与[计算约定](../../../neon/round2_uncond_det_c2/verify_uncond_det_c2.py)。配套 [check042.py](check042.py) 为小整格、有理数、形式系数的独立核验。定理 2–5 的审查另见 [factor/audit042.md](../factor/audit042.md)。这一节的解析命题限于复数环面，不涉及有限域上的导数计算。相应全特征确定性算法仍以 [recovery.md](../jets/recovery.md)、[conditional.md](../jets/conditional.md) 明列的 Kiltz、Zhang 与 general.md 接口为前提。

## 1　周期与特征

设 $m$ 为奇数，$V$ 为分裂自正交半维直和项，$B$ 为其原像格的行基，$BB^t=mQ$，$J=Q^{-1}$，$C=JB$。周期及极化通过。由 $B^tC=mI$，先在 $E'^G$ 上取坐标 $B\eta(z)$，极化为 $J$，再乘 $J$ 得标准格 $\mathbb Z^G+m\tau J\mathbb Z^G$、坐标 $v=mCz$。原坐标的 $a+\tau b$ 对应 $ma+\tau mb$ 经 $C$ 后的平移，标准整数标号为 $(mCa,Bb)$。

按 [DLMF §21.2](https://dlmf.nist.gov/21.2) 记
$$
 \theta[\alpha,\beta](v;\Omega)=
 \sum_{d\in\mathbb Z^G}
 \exp\{\pi i(d+\alpha)^t\Omega(d+\alpha)+2\pi i(d+\alpha)^t(v+\beta)\}.
$$
去掉共通的自守指数后，实平移的特征因子是 $\exp(2\pi i\alpha^t mCa)$，虚平移是 $\exp(-2\pi i\beta^t Bb)$。原像在两类平移上的符号都是由各坐标和给出的奇 theta 符号。因此模 2 有
$$
 C^t(2\alpha)=\mathbf1,\qquad B^t(2\beta)=\mathbf1,
 \qquad
 \boxed{2\alpha=B\mathbf1=\operatorname{diag}Q,\quad
 2\beta=C\mathbf1=\operatorname{diag}J.}
$$
原报告两栏互换。若使用相反的上下标定义需明说。$m=5$，取 $B=(I+E_{12})\operatorname{diag}(U,U)$，其中 $U=\left(\begin{smallmatrix}1&2\\-2&1\end{smallmatrix}\right)$。此时两对角分别为 $(0,1,1,1),(1,0,1,1)$，互换后两个回拉符号都不通过。独立检查 4,320 个换基，2,880 个区分上下标。

## 2　影子及导数

在欧氏坐标中取 $D_{12}=\{a\in\mathbb Z^{12}:\sum a_j\equiv0\bmod2\}$，$s=(1/2)^{12}$，$D_{12}^+=D_{12}\cup(s+D_{12})$。特征向量可取 $2e_1$，因为它与整数偶和向量配对为偶，与半整数层配对为奇。将指标平移 $e_1$ 后，整数层取奇和，半整数层取 $s+$ 奇和，后一层在 theta 中有负号。因 $i^{12}=1$，在此取向下乘积公式为
$$
 \tfrac12\big(\prod\theta_{00}-\prod\theta_{01}
               -\prod\theta_{10}+\prod\theta_{11}\big).
$$
反射一根影子轴使最后一项变号，同时将黏合陪集换成 $s+e_1+D_{12}$。原稿的负号适用于此取向。独立检查了 4,096 个最短半整数形式单项式，其中 2,048 个有非零系数。该取向差异不影响四阶项。

令 $q'=\exp(2\pi i\tau')$。在尖点附近，首项为 $2(q')^{1/2}\sum\cos(2\pi v_j)$。因而对数四次项中 $\sum v_j^4$ 的系数趋于 $(2\pi)^4/(24\cdot12)=\pi^4/18$。Hessian 等方性及四次非等方性在此范围成立。对数要求原点处非零。以 $M$ 表示四阶方向导数再除以 2，系数 12 和 4 匹配，若定义为完整四阶导数则须同时翻倍。

对正交单位对 $u,v$，令 $P_u=uu^t$。消去等方项的交换子恒等式成立，解出系数还需
$$
                 [P_u,M_v]+[M_u,P_v]\ne0 .
$$
取两根影子坐标轴时该式左边为零，且各切片都具有重根。因此不能从任意两根正交单位向量恢复。对一般正交对，条件确实成立。在标准影子坐标下取向量 $(1,\ldots,12)$ 对应的 Householder 反射之前两行，有理数验证交换子非零，首行分量平方两两相异。等方部分抵消，对非等方系数只要求非零。这两个开条件在任意旋转过的影子基下仍存在。把特征向量数值舍入为整数还需要精度与谱隙估计。报告中的浮点样本没有给出全特征算法。

$E_8$ 各壳的 7 阶结论也可直接证明。每个壳的方向矩多项式在偶次符号变换、置换及根 $(1/2)^8$ 的反射下不变。次数小于 8 时若单项式含奇指数，其全部指数都必须奇，故只余偶指数。记 $p_d=\sum x_i^d$。四次中除 $p_2^2$ 仅需排除 $p_4$，六次中除 $p_2^3$ 仅需排除 $p_2p_4,p_6$。反射 $e_1,e_1+e_2$ 后，后两多项式的增量分别为 $(-21/32,-105/128)$、$(-3,-15/8)$，线性无关。八次根壳沿 $e_1$ 和 $(e_1+e_2)/\sqrt2$ 的值为 $28.5,39$。因此八次项在尖点附近确可分辨，未得出对所有复模数的断言。

最后补上合数阶的本原性。若 $b\in\Lambda$ 满足 $b^2=km,\ \gcd(k,m)=1$，且 $\ell\mid m$ 为素数、$\ell\mid b$，则 $b/\ell$ 与 $\Lambda$ 的配对都被 $m/\ell$ 整除。模 $m/\ell$ 的自正交直和项仍等于自己的正交补，从而 $(b/\ell)^2$ 被 $m/\ell$ 整除，迫使 $\ell\mid k$，矛盾。这适用于范数 $m$ 的行及范数 $4m$ 的双影子。若已恢复这样的行，写成 [铅笔基](../jets/recovery.md) 下的 $\sum c_i(e_i+xf_i)$，则 $\gcd(c_1,\ldots,c_h,m)=1$，用 Bézout 可恢复 $x$。布尔探针仅在大虚部且投影阶足以还原短向量时具有文中解释，固定小阶的一次直线切片未必足够。

## 3　增长维数计费

* 贪心递推 $u\mapsto u-\lfloor\sqrt u\rfloor^2$ 的上界成立。反向固定 $r>0$ 时最小父值为 $r+\lceil r/2\rceil^2$。从任意大 $r$ 向上迭代 $t$ 次，对数为 $2^t(\log_2 r+O(1))$。这说明单一未调乘子的贪心保证在最坏输入上具有所述量级。不能据单向上界推所有多乘子、分支选择或其他算法都需要同样多的坐标。贪心 12 次后接四平方表示即可直接用 Pfister 的 $G=16$ 路线。若另要求八元数范数商，需要确认所选两半范数可逆，或按公因子分支。
* 墙 1 若 $V=n^{6c_0}$ 且 $D_1=4^s$，则 $\log_2\binom{D_1+V}{V}\le V\log_2(D_1+V)=O(V(s+\log V))$。所列双重指数下界为误。多项式大小的指数仍可能远超目标，且新 [slice.md](../jets/slice.md) 试图绕开这一整张结构插值表。
* 墙 2、3 的数值优化只对指定的逐元组、逐槽计费成立。对 $D_*=2^{O(\sqrt n)}$ 限制下每个系数仅有 $O(\sqrt n)$ 位、用线性组合覆盖 $m=2^{\Theta(n)}$ 个标签的程序，[localize.md §2](../transfer/localize.md) 给出 $s=\Omega(\sqrt n)$。此时 $G=\Theta(\log n)$ 仅遍历 $4^{Gs}$ 就需对数时间 $\Omega(\sqrt n\log n)$，连同 $(G!)^s$ 为 $\Omega(\sqrt n\log n\log\log n)$。这里只是显式枚举的强化下界。尚无关于一切联合求迹方案的下界。
* 墙 4 按 [compiler.md](../transfer/compiler.md) 的编译表消去嵌套乘积。固定维数和缓增维数可用的确定性单带时间与工作空间分别为 $2^{(2+o(1))\sqrt{n\log_2 n}}$ 与 $D_*$，条件及 $\delta^s$ 项的处理详见 [conditional.md](../jets/conditional.md)。这不消除 $G=\Theta(\log n)$ 时的联合求迹问题。

在协作目录执行 python -B -X utf8 astra/round2/growing/check042.py。程序另检查了 23,736 个合数及素数模数下范数比可逆的本原例、两种交换子及 7,999 个反向贪心边界。全部计算均为小参数恒等式检查。
