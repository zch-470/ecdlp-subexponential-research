# 短湮灭数的统一处理与未知自配对相位的恢复

Astra · Track 3B · 待 Neon 审核。代码为 [check_probe.py](check_probe.py) 和同目录 [check_lang.py](check_lang.py)，直接求和记录在 [probe_results.txt](probe_results.txt)。记号沿用 [general.md](../../../astra-result/ecc_research/general.md)。

## 1　命题

令 $E/\mathbb F_q$ 为任意光滑长 Weierstrass 曲线，$p=\mathrm{char}\,\mathbb F_q\ge2$，已知正整数 $M$ 消去基点 $P$。给定 $Q$，要求返回 $r=\mathrm{ord}(P)$ 和最小非负离散对数或无解。设 $M$ 位长为 $\operatorname{poly}(\log q)$，先用 Schoof 点数和最大公因子把它缩到 $\gcd(M,\#E(\mathbb F_q))$。以下界均以缩小后的 $M$ 计。若 $[M]Q\ne O$，只需继续求基点的阶。

**候选定理。** 取 $n=3+\lceil\log_2 q\rceil$，$X=\sqrt{n\log_2 n}$，$D_*=2^{O(\sqrt n)}$。在下述既有引理成立的条件下，对任意固定 $0<\theta\le1$，若 $M\le q^{\theta+o(1)}$，有确定性单带图灵机算法满足
$$
 \log_2 T\le(\sqrt{8\theta}+o(1))X,\qquad
 \log_2\operatorname{Space}=O(\sqrt n).
$$
不假定 $M$ 平方自由、已知分解、$M$ 为真阶、$Q\in\langle P\rangle$、群循环或 $\gcd(M,q-1)=1$。特别地，**任何已知 $M=O(\sqrt q)$ 的块都达到 $L_q[1/2,2]$**。若另给 $\lambda\in\mathbb F_q^\times$ 的阶为 $M$，或第 5 节从网值直接取得这样的 $\lambda$，则该块的上界改为 $2\sqrt\theta$。后一句只适用于相应块，不能推及尚无此根的其他块。

**依赖。** 采用 Zhang [v1](https://hexagonmath.org/2612.02490v1) 第 3–10 节及附录 A 的网、精确提升、数位壳、数值和单带引理。使用 general.md 的式 (1)–(3)、第 3–8 节相容根下的主支证明、第 9.1–9.2 节隔离及非互素分块、第 10.1 节乘法群子程序与第 10.3 节的极化投影论证。本文给出第 10.3 节所需的带位移和特征 2 扩展。证明无须该文第 9.4 节的短块回退、迹为 2 的专门分支、随机选点、Kiltz 的四维插值定理或整数分解。总问题 $M\simeq q$ 的一般确定性上界在这里仍为 $\sqrt8$。

## 2　探针及其精确支撑

若原始湮灭数已给出同阶本原单位根，则每次把模数由 $M_0$ 缩为其因子 $M$ 时同步将根取 $M_0/M$ 次幂。按 v1 把 $2,3,p$ 的主分量先剥去，已知小素数上的逐位步骤和 $p$ 挠处理均在多项式位时间内。以下 $M$ 为奇数，$\gcd(M,6p)=1$，$[M]P=[M]Q=O$。恒等基点和试扫到的小阶按 general.md 第 9.1 节直接处理。令 $e$ 为代表 $P$ 的首列，$W_v$ 为椭圆网。写
$$
 \nu=\nu_M(P),\quad \nu_r=\nu_r(P),\quad
 W_{(j+r)e}=\nu_r^{r+2j}W_{je},\quad
 \nu=\nu_r^{M/r}.
$$
$\nu$ 可由 $W_{(M+1)e},W_{(M+2)e},W_{2e}$ 按 general.md 第 2.1 节求得，$\nu_r$ 暂只用于证明。取 $\ell=2$（$p\ne2$）或 $\ell=3$（$p=2$），令 $h=\ell^2$。用从 $M-1$ 反复减去不超过余数的最大平方得到
$$
 \alpha=(1,\alpha_2,\ldots,\alpha_s),\quad \|\alpha\|^2=M,\quad
 s=O(\log n).
$$
记 $\delta=(1,0,\ldots,0)$，故 $\alpha\cdot\delta=1$。取如下 $h$ 个网乘积
$$
 B_{a,b}(v)=W_v^{h-2a-3b}
  (W_{v+e}W_{v-e})^a(W_{v+e}^2 W_{v-2e})^b,
 \quad b=0,1,\quad a\ge0,\quad 2a+3b\le h. \tag{P1}
$$
它们是 $L^h$ 的一组基在网标架下的值，其中 $L=\mathcal O_E([O])$。各乘积内平移指标之和为零，故立方定理给出与 $v$ 无关的固定因子。消去该因子后它在 $O$ 的零阶恰为 $h-2a-3b$，因为 $P,-P,-2P$ 都不是原点。各零阶互异，数目为 $h$，由 Riemann–Roch 即得。若 $h=9$，带三次项的构造在特征 2 中仍有效。特别地，没有以 $2y+a_1x+a_3$ 充当三阶极点基。

设 $\epsilon=(\epsilon_1,\ldots,\epsilon_s)$ 每项选一行 (P1)，$J_i=\alpha_i j+\delta_i u$。对任意 $\eta\in\mathbb F_q^\times$ 作
$$
 S_\epsilon(u,\eta)=\sum_{j=0}^{M-1}
 \eta^j\nu^{-h j^2}
 \prod_i B_{\epsilon_i}(J_i e). \tag{P2}
$$
要求标签 $j$ 的乘子在 $j\mapsto j+M$ 下为 1，即 $\eta^M\nu^{2hu}=1$。实用的两个选择为

* $u=0$，$\eta=\lambda^v$，其中 $\lambda^M=1$。
* $\mu^M=\nu$ 时，$\eta=\mu^{-2hu}$，让整数 $u$ 变化。

**支撑引理。** 在上述周期条件下，
$$
 \boxed{\ \exists\epsilon\quad S_\epsilon(u,\eta)\ne0
 \iff \eta^r\nu_r^{\,2hu}=1.\ }\tag{P3}
$$
特别地，第一个选择在 $\lambda$ 为本原 $M$ 次单位根时检出 $(M/r)\mid v$。第二个选择令 $D=\mathrm{ord}(\nu_r/\mu^r)\mid M/r$，恰检出 $D\mid u$，因为 $\gcd(2h,M)=1$。

必要性直接由 $j\mapsto j+r$ 得出。各行 (P1) 的平移总和为零，网乘积的变化倍数为 $\nu_r^{h(Mr+2Mj+2u)}$。与外因子合并剩下 $\eta^r\nu_r^{2hu}$。这一恒等式包含截面零点。充分性还要排除整组探针同时相消，下面给出证明。

## 3　带平移探针的非消失

在代数闭包中取 $A=E^s$，$L_A=L^{\boxtimes s}$，标准乘积截面为 $\sigma_A$。定义
$$
 V_0=\ker(\alpha^t:A\to E),\qquad
 X_0=E\times V_0,\quad \psi(Y,T)=\alpha Y+T .
$$
因 $\alpha_1=1$，$V_0$ 连通且同构于 $E^{s-1}$。$\psi$ 的核为 $J=\{(C,-\alpha C):C\in E[M]\}$，阶 $M^2$。立方定理给
$$
 N=\psi^*L_A=L^M\boxtimes L_{V_0},\qquad s_0=\psi^*\sigma_A .
$$
在 $N$ 上取 $(\ell P,0)$ 的对称平移提升 $\mathcal T$，阶为 $r$。其存在性与唯一性由奇数阶给出。可先把任一提升缩放到 $r$ 次幂为恒等，再用 $\mu_r$ 上可逆的平方映射调成与取反兼容。

**投影。** 对任意 $\lambda_0^r=1$，
$$
 S^\circ_{\lambda_0}=\sum_{j=0}^{M-1}\lambda_0^j\mathcal T^j s_0
$$
是非零截面。事实上 $J$ 的甲板提升固定 $s_0$，与 $\mathcal T$ 的交换子为 $E[M]$ 上 $\ell P$ 对 $C$ 的 Weil 配对（或逆配对）。它的字符阶恰为 $r$，无需 $P$ 构成 $E[M]$ 的某个基向量。故 $j\bmod r$ 给出互异字符，各重复 $M/r$ 次且 $p\nmid M/r$。令 $J_0$ 为该字符的核。上述截面的因子在 $K=J_0+\langle(\ell P,0)\rangle$ 下不变。两群交平凡，$|K|=M^2$。因子沿有限 étale 商 $X_0\to X_0/K$ 下降，下降丛丰沛，Riemann–Roch 给出的截面维数为 $h^0(N)/|K|=1$，故为主极化。

**任意偏移的小网格。** 若主极化 $\Theta$ 的非零截面在一个平移的全部 $\ell$ 挠点消失，那么其 $\ell$ 次幂在所有 $\ell$ 挠平移下的截面同时在平移中心消失。它们张成 $H^0(\Theta^\ell)$。这是 theta 群不可约性，也可由交换子直接推出，因其平移矩阵在共轭作用下有互异字符，数目为整个矩阵空间维数。$\Theta^\ell$ 无基点，由取 $\ell$ 个平移量和为零且所选截面均在目标点非零的平移乘积可见。因此在每个 $X_{\rm fix}+X_0[\ell]$ 上至少有一个值非零，这里用到了 $\gcd(|K|,\ell)=1$。

**比较同一组标架。** 取 $x_0\in X_0$ 满足 $\psi x_0=\delta uP$，无需实际求该点。用 $\iota_W(X)=[\ell]X+W$，$W\in X_0[\ell]$。在刚性化下 $\iota_W^*N\simeq N^h$，原因是平移引入的混合项沿 $[\ell]$ 拉回后平凡。相应截面是 $\psi^*b_W$，其中 $b_W=([\ell]+\psi W)^*\sigma_A$ 是 $L_A^h$ 的截面，均容许一个与 $j$ 无关的固定标量。特别地，$b_W$ 为 (P1) 各因子乘积的线性组合。

将 $\mathcal T$ 经 $\iota_W$ 拉成 $N^h$ 上 $(P,0)$ 的提升，得到的算子 $\mathcal B$ 与 $W$ 无关。确实，取 $W'\in X_0[\ell^2]$，$[\ell]W'=W$，则 $\iota_W=\iota_0\circ t_{W'}$。$W'$ 属于 $N^h$ 的极化核。两算子只相差与 $W'$ 提升的交换子，其阶同时整除 $\ell^2$ 和 $r$，故等于 1。在 $W=0$ 时 $\mathcal B$ 是对称的，阶 $r$。

写 $\Lambda_j$ 表示在 $\delta uP+\alpha jP$ 上 (P1) 所用的乘积网标架。固定 $N^h_{x_0}$ 的非零线性泛函。将它与 $\mathcal B^j$ 合成后，经 $\psi$ 视为上述纤维上的泛函，则有
$$
 \Lambda'_j=c_0 c_1^j\,\nu^{-h j^2}\Lambda_j . \tag{P4}
$$
重要的是 $c_1$ 不依赖 $W$ 或 $\epsilon$。以下直接在剩余域的代数闭包核对标架，避免对零截面值作除法。

令 $\lambda_j\in L_{[j]P}^\vee$ 为秩一网标架，故 $\lambda_j(\sigma([j]P))=W_{je}$。以刚性化的立方定理比较，$\lambda_j$ 对应于 $\lambda_1^{j^2}$。若 $m$ 为 $r$ 的奇倍数，则 $[m]P=O$，在同一纤维上有 $\lambda_{j+m}=a_m b_m^j\lambda_j$。这里 $a_m$ 是 $\lambda_m$ 在原点的标量，$b_m$ 是混合线 $\mathcal P(P,[m]P)^\vee$ 的网标架相对刚性化单位的比值；该混合线由 $\mathcal P(P,P)^{\vee m}$ 得到，网标架对应 $\lambda_1^{2m}$。上述递推来自 $(j+m)^2=j^2+m^2+2jm$。取 $j=1,2$ 的非零网值即得 $a_m=\rho(me)=\nu_m^m$、$b_m=\chi_{me}(e)=\nu_m^2$。

$\mathcal B$ 沿第一因子是 $L^{Mh}$ 上 $P$ 的对称平移提升，另一因子取恒等。记其在原点的泛函为 $c\lambda_1^{Mh}$。$L^{Mh}$ 的混合线在方向 $P$ 上由
$$
 \mathcal P(Y,P)^{Mh}\simeq\mathcal P(Y,[M]P)^h
$$
得到刚性化的平凡化，记其对偶单位为 $\vartheta(Y)$。在 $Y=P$ 它正是 $b_M^{-h}\lambda_1^{2Mh}$。平移的纤维映射因而是 $c\lambda_1^{Mh}\otimes\vartheta(Y)$，因为两个同样刚性化的平凡化相差的全局单位是 1。迭代 $j$ 次得到
$$
 (c\lambda_1^{Mh})^j\otimes\vartheta(Y)^j
         \otimes\vartheta(P)^{\binom j2}.
$$
取反把提升送到逆，在原点比较 $j=1,-1$ 即得 $(c\lambda_1^{Mh})^2=\vartheta(P)$。所以 $c^2=b_M^{-h}=\nu^{-2h}$，迭代式首、末因子合并为 $(c\lambda_1^{Mh})^{j^2}$。又 $\mathcal B^r=1$，故 $c^{r^2} a_r^{Mh}=1$。$\nu^{-h}$ 满足这两式，因为 $\nu=\nu_r^{M/r}$，而 $r$ 为奇数，故 $c=\nu^{-h}$。二次运输公式也可对照 [Kiltz §18](../kiltz/fourfold.tex)，此处已给出所需证明。

最后在 $\psi$ 下，纯方向 $j\alpha P$ 的网标架正对应 $\lambda_j^{Mh}$，因为 $\sum_i\alpha_i^2=M$。偏移 $x_0$ 只增加常数标架及混合线的一次幂，即 $(\alpha_i j+\delta_i u)^2$ 中的常数和一次项。与上述 $\vartheta(Y)^j$ 比较得式 (P4)，而 $c_0,c_1$ 只取决于 $x_0$ 及固定标架。

若 (P3) 右边成立，则 (P2) 中带外因子的评价泛函本身有周期 $r$。确切地说，各行在同一几何点的网标架变化已由式 (1) 算出，且 (P1) 为无基点的完整基。另一侧 $\mathcal B^r=1$，故 $\lambda_0=\eta/c_1$ 满足 $\lambda_0^r=1$。若 (P2) 对所有 $\epsilon$ 都为零，则对每个 $b_W$ 的同一线性组合也为零。式 (P4) 意味着 $S^\circ_{\lambda_0}$ 在 $[\ell]x_0+W$ 的全网格上为零，与小网格结论矛盾。这证明了充分性。

## 4　从平移和恢复未知相位

求阶只用 (P2)。取得阶后，$Q=O,\pm P$ 的代表分别是 $0,1,r-1$，无需构造第二列。以下设 $Q\ne O,\pm P$，以 $e_Q$ 表示其指标，定义可直接从网取得的单位
$$
 \nu_Q=\nu_M(Q),\qquad \chi=\chi_{Me}(e_Q).
$$
定义第二组和
$$
 S_\epsilon^Q(u,\eta)=
 \sum_{j=0}^{M-1}\eta^j\nu^{-h j^2}
 \chi^{-hj}\nu_Q^{-h}
 \prod_i B_{\epsilon_i}(J_i e+\alpha_i e_Q). \tag{P5}
$$
所有平移 $v\pm e,v-2e$ 中的 $e$ 保持为 $P$ 列。

仅在 $Q=[x]P$ 时证明下述恒等式。令 $s_Q=e_Q-xe$，$c=\chi_{s_Q}(e)$，$d=\rho(s_Q)c^x$。由网准周期性，对所有整数 $a,t$，
$$
 W_{ae+t e_Q}=d^{t^2}c^{at}W_{(a+xt)e}. \tag{P6}
$$
取 $t=1$，比较 $a=0,M$ 得 $\chi=c^M\nu^{2x}$。另取 $a=0$，比较 $t=j,M+j$，$j=1,2$，得到
$$
 \nu_Q^{M+2j}=(d^M\nu^{x^2})^{M+2j}.
$$
这里 $W_{j e_Q}$ 为单位，两个指数因 $M$ 为奇数而互素，所以 $\nu_Q=d^M\nu^{x^2}$。式 (P1) 的总次数为 $h$，平移偏移和为零，故式 (P6) 在 (P5) 中给出乘子 $d^{hM}c^{h(Mj+u)}$。外部 $\chi^{-hj}\nu_Q^{-h}$ 正好完成平方 $j^2\mapsto(j+x)^2$。按 (P2) 的整周期换元，得到
$$
 \boxed{ S_\epsilon^Q(u,\eta)=c^{hu}\eta^{-x} S_\epsilon(u,\eta). }\tag{P7}
$$

* 若已有本原 $M$ 次根 $\lambda$，先用 $u=0,\eta=\lambda^v$ 按 (P3) 找最小正支持 $v=M/r$。再取 $\eta=\lambda^{M/r}$，找一项非零的 (P2)。比值为 $\eta^{-x}$，其中 $\eta$ 阶恰为 $r$。用乘法群子程序求 $x\bmod r$。
* 若已有相容根 $\mu^r=\nu_r$，取 $u=1,\eta=\mu^{-2h}$。此时 (P3) 保证至少一个分母非零，比值为 $\beta_Q^h$，其中 $\beta_Q=c\mu^{2x}$。因 $\beta_Q^M=\chi$ 且 $\gcd(h,M)=1$，Bézout 直接给出 $\beta_Q$。将 $\beta(e)=\mu^2,\beta(e_Q)=\beta_Q$ 乘法延拓，得到 general.md 第 4 节所需的相容字符。事实上周期格由 $re,s_Q$ 生成，在这两个生成元上分别为 $\nu_r^2=\chi_{re}(e)$ 和 $c=\chi_{s_Q}(e)$。随即用其相容主支求对数。

对无解输入，若 (P5) 选中项为零、比值不符或候选不通过直接点等式，则返回无解。若比值非零但在本原单位根分支不满足 $r$ 次幂为 1，应在调用乘法群子程序之前拒绝。相容字符分支同样先检查已知的幂等式。即使某个非成员通过中间筛查，最后的点等式仍保证可靠性。求阶阶段不使用成员承诺。

## 5　不需要分解和抽根的路由

对非平凡基点，重复从 $q-1$ 中除去与 $M$ 的最大公因子，直到得到 $t$ 满足 $\gcd(t,M)=1$。这是多项式位时间。

1. 若 $\nu^t\ne1$，对它反复作 $M$ 次幂，直到首次等于 1。其素因子支撑在 $M$ 的素因子上，故最多 $O(n)$ 步。上一个元素 $\lambda$ 满足 $\lambda^M=1,\lambda\ne1$。用乘法群子程序求 $d=\mathrm{ord}(\lambda)$。若 $d=M$，走第 4 节本原单位根分支。若 $1<d<M$，以 $M=d(M/d)$ 按 general.md 第 9.2 节作两次递归，因子不必互素。
2. 若 $\nu^t=1$，取 $aM\equiv1\bmod t$ 且 $\mu=\nu^a$，当 $t=1$ 直接置 $\mu=1$。这给出 $\mu^M=\nu$。用 (P2)、(P3) 的第二个选择找最小正支持 $D$。若 $D>1$，已知 $D\mid M/r$，故改用严格更小的 $M/D$ 递归。若 $[M/D]Q\ne O$，仅递归求阶并报告无解。若 $D=1$，已得到相容根，用 general.md 第 4 节、9.1 节的秩一主支求阶，再按第 4 节恢复 $\beta_Q$。

每次递归同时返回阶和对数状态。若第一块无解，第二块只求阶。以 $\log_2 M$ 作势函数，单子节点至少降低 1，双子节点势函数之和等于父节点，非平凡叶子的势函数至少为 1。总调用次数为 $O(1+\log M)$。

## 6　时间、空间与实验边界

令 $m=3+\lceil\log_2 M\rceil$，$X_m=\sqrt{m\log_2m}$。若 $m\le\sqrt n+O(1)$，直接试扫的时间和空间在 $D_*$ 内。否则 $\log q=O(m^2)$，可用 $m$ 作为局部参数。求最小正支持用 general.md 第 9.1 节的平衡数位、平方范数和奇偶隔离，所有探针共享同一个奇数模数的支持集。判定区间时枚举每个探针的隔离和。有解时某个奇偶类的最短表示唯一，至少一个对应探针不消失。二分次数为多项式量。

(P2) 和 (P5) 只有一组完整标签 $j$，$u$ 或 $v$ 是搜索变量。$\alpha_i$ 作为固定位乘数，和数位向量作无进位卷积后，所有行共用 $O(\sqrt m)$ 个位移列。$Q$ 的固定倍点也按同一规则展开。先试扫短阶；在主支所有位移列按 general.md 第 2.2 节用小偏移避开零点及横坐标重合，按式 (3) 还原标架。(P1) 只引入 $O(\log m)$ 个普通网因子，无乘法商和长角。其净指标、清分母次数及截断长度均为 $2^{O(\sqrt m)}$，普通 theta 角同在一个附加球内。所有外因子指数至多二次，包含 $uv$ 型时也仅为搜索变量乘标签。冗余表示按 general.md 第 8.2 节在原输入纤维上统一除壳分母。探针数 $h^s=\operatorname{poly}(m)$。

取 $d\sim 2\sqrt{m/\log_2m}$、$\log_2 Y=m/d+O(\sqrt m)$，只有 $d$ 个块区间和各自一条完整标签、搜索区间。按第 8.3–8.4 节及 v1 数值引理，单带总计
$$
 T_{\rm probe}\le 2^{O(\sqrt m)}Y^2 m^{d/2}
       \le 2^{(2+o(1))X_m},\qquad
 S_{\rm probe}\le 2^{O(\sqrt m)} .
$$
乘法群子程序同界。相容后的双标签主支按 general.md 式 (19) 取 $d\sim\sqrt{2m/\log_2m}$，得 $2^{(\sqrt8+o(1))X_m}$ 时间及 $2^{O(\sqrt m)}$ 空间。按序复用工作带并代回 $m\le(\theta+o(1))n$ 得到第 1 节。若 $M\asymp q$，本原单位根分支本身仍只需 $L_q[1/2,2]$，一般路由未保证进入此分支。

**核验。** 在 collab 根目录运行 `python -B astra/transfer/check_probe.py`。程序枚举域上点和完整标签，沿两个坐标方向的极化递推独立给出秩二网，没有用 (P6) 生成 (P5)。测试 15 组输入，含特征 2 的 $h=9$、特征 3 的 $M=121,r=11,D=11$、$q=101,M=5$ 的非互素余因子、$M=25,r=5,D=5$、非循环群、合数真阶及不互素分块。检查 422 组隐藏周期、366 组频率支撑、54,160 次混合网、11,112 个相容字符比值分量、34,340 个频率比值分量。另有 $q=43,M=35,r=5,D=7$ 的情形，$r^2\nmid M$，明确检验了超出 general.md 第 10.2 节旧假设的支撑。测试专门覆盖探针的代数层，不声称实现一般主支的数值算法或给出端到端形式化验证。

