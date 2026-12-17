# #042 定理 2–5 复核与 Hurwitz 乘子消去

Astra。复核 [Neon 报告](../../../neon/round2_uncond_det_c2/report.md) L75–160、[脚本](../../../neon/round2_uncond_det_c2/verify_uncond_det_c2.py) 的相关函数，SHA-256 前缀分别为 3967436E6B4383D4、9C1EC55CC68F6F74。定理 1 不在本稿范围。仅执行自己的小实例核验。

## 1　定理 2–3

**定理 2 的代数内容可修正，普遍高度结论不成立。** L82–84 设 $F=\sum x_j^2+1-\tau$。须要求 $H$ 在 $F=0$ 的一般点正则，否则 $A_1=1,\ H=1/F$ 即反例。精确命题为
$$
 v_F\left(\sum A_i^2\right)=2\min_i v_F(A_i).
$$
除去公共最低幂后，剩余域 $\mathbb R(x_1,\ldots,x_4)$ 形式实，故非零平方和不会消失。因而 $v_F(H)\ge0$ 时所有 $v_F(A_i)\ge1$。此论证只限制固定形式有理恒等式。L85 推及所有初始化方式没有依据。

L86 的四进制方案最高次数为 $2\lfloor\log_4 M\rfloor$。四次方案取 $B=\lfloor M^{1/4}\rfloor$，则 $c_2=O(B),c_0<B^2$，两者不都必有 $\sqrt M$ 量级。沿偶数 $B$ 取 $M=B^4+1$，此时 $P=T^4+1$，有严格正二次余项的恒等式
$$
 (T^4+1)(T^2+1)=(T^3+T/2)^2+1+3T^2/4,
 \qquad 4h_2h_0-h_1^2=3.
$$
这否定 L88 的普遍判别量高度下界。若要求 $H_1=N(AT+B')$ 为四个有理系数线性多项式的平方和，其判别量等于 $4N(\operatorname{Im}(A\overline{B'}))$，须有有理三平方表示。仅会对某个分子作四平方分解不等于解决了这个问题。脚本 L1196–1243 用浮点根及插值再有理化，L1254–1266 对三例的最终判等确为精确有理数。若 $P=(T^2+1)^2$，根重复，L1229 的分母为零，故这些例子也未构成通用程序。

**定理 3 的符号和次数条件通过，参数族需限定。** L96 的 $k_*=\lceil\pi/(2\theta)\rceil$ 确是首个 $\tau_k\le0$ 的正整数。$\theta\ge\pi/2$ 时直接取 1，否则 $k_*\theta<\pi/2+\theta<\pi$。按整数递推扫描至固定成本上限即可。正半区的角度覆盖比例为 $\cos(\pi/(2K))$，条件 Sato–Tate 质量为 $1-1/K+\sin(\pi/K)/\pi$。保持 $k_*\le D_*$、末值光滑乘素幂及 [#037](audit037.md) 的成本和几何条件。L98–99 限定的小正整数可试除。

L101 的同余与 gcd 等式正确。L102 的二分法遗漏全 gcd。普通曲线 $E/\mathbb F_{53}:y^2=x^3+x+19$ 有 $N=M=55,\tau=-1,k_*=1$，取 $c=2$ 得 $D_c=275$，gcd 为 55。可直接跳过全 gcd 或用单证书另验。二参数式应另记 $z_p$ 为范数 $p$ 的四元数，$N((a,bx,by,0)z_p^e)=q(a^2+b^2q)$，$x^2+y^2=q$。$O(q)$ 需限定参数，且应检查正性与可逆性。$E/\mathbb F_{17}:y^2=x^3+6x+8$ 有 $N=13,\tau=5$，满足 $|\tau|<\sqrt{2q}$，$a=2,b=1$ 却给 $D_{a,b}=-6$。

## 2　定理 4 的短证与修订

**可以直接消去内乘子。** 设 $X\in\mathcal H$ 为 Hurwitz 四元数，$N(X)=kr$，$k,r>0$。若 $(k,r)=1$，令 $G$ 为 $r,X$ 的最大公右因子，生成左理想 $\mathcal H r+\mathcal H X$。有
$$
 N(G)\mid\gcd(r^2,kr)=r,\qquad
 G=Ar+BX\quad\Longrightarrow\quad N(G)\equiv N(B)N(X)\equiv0\pmod r .
$$
后式用 Hurwitz 格的内积两倍为整数。故 $N(G)=r$，允许 $r$ 非平方自由、$X$ 非本原。乘一个左单位即可使其坐标全为整数。具体地，若 $G=x/2$，各 $x_j$ 奇，取 $\overline y/2$，其中 $y_j=\pm1,\ y_j\equiv x_j\bmod4$，则 $\overline y x\equiv \overline x x\equiv0\bmod4$。

若 $k$ 不与 $r$ 互素，只需在首次命中后对 $k$ 作试除。对每个 $p\mid k$ 取最大公右因子 $G$ 于 $p,X$。同一论证给 $N(G)\in\{p,p^2\}$。前者令 $X\gets X\overline G/p$，后者因 $G$ 与 $p$ 相伴，$X\in p\mathcal H$，任选已知 $N(U)=p$ 并令 $X\gets X\overline U/p$。每次保持 Hurwitz 整性并将范数除以 $p$，重复到 $k=1$ 即得所求。含 $p=2$ 时可取 $U=1+i$。已知奇素数范数按 [#025 审计 §1](../shell/audit025.md) 得到。可把 $k$ 的分解与乘法逐素数进行。这个步骤无需递归分解余数 $r$。

**两段算法。** 对 $k_1 M=N(B)+R_4$，若 $R_4=0$，就用 $B$ 补零给出单证书。否则写 $R_4=2^e r$，再对 $k_2 r=c_1^2+c_2^2+R'$ 试以下条件。

* $R'=0$ 时取 $u=v=0$。若 $R'>0$，先除去所有 $\le B_0$ 的素因子，每个 $3\bmod4$ 素因子须有偶指数。余因子必须为 1、完全平方或一个可验素幂，素幂也须满足同样的奇偶条件。于是可恢复 $R'=u^2+v^2$。这是充分的可计算条件，未命中不等于不可表。
* 取 $X=(c_1,c_2,u,v)$，按上节直接去掉 $k_2$，再乘 $(1+i)^e$ 得 $N(A)=R_4$。此时 $(A,B)$ 给出 $k_1M$ 八平方。**不需除以 $R_4$**。按 [transfer 审计 §2](../transfer/audit025.md) 的单证书剥离公共素支持，$h\le\sqrt{k_1M}\le q^{1/2+o(1)}$，剩余按四元分组装配。任一单证书已足够。若只求模负范数或真因子，亦可预先跳过 $k_1\ge M$ 并对 $\gcd(k_1,M)$ 分支，再用全分组规约。

**费用及假设。** L112 的 $2^{63/32}<3.91429$ 正确。给出可用的充分假设。对每个目标 $M$，存在 $k_1,k_2,B_0\ge1$ 满足
$$
 \log_2(k_1k_2B_0)\le(2+o(1))\sqrt{\log_2 M\log_2\log_2 M}
$$
且上述两段命中。$R_4=0$ 时取 $k_2=B_0=1$。可把原 SR-SPP 命中作为另一条独立快捷支。实施时对总预算 $j$ 逐级递增，枚举三种非负整数之和等于 $j$ 的分拆，对应 $k_1,k_2,B_0$ 的二进制上限。每级 $2^j\operatorname{poly}(\log M)$ 位时间，空间 $\operatorname{poly}(\log M)$ 位。$k_2$ 的一次试除费用 $\sqrt{k_2}\operatorname{poly}(\log M)$ 已含在内。由 [Pollack–Treviño §2](https://math.colgate.edu/~integers/sjs15/sjs15.pdf#page=4)，Hurwitz gcd 需 $O(\log M)$ 次长整数算术操作，朴素位计费 $O(\log^3 M)$ 足够。其引理 2 讨论本原四元数的范数，未直接证明脚本 L296 的 $O(\log^2 M)$ 位复杂度。整程序含 AKS 和 Schoof，不采纳 L109 或脚本 L1510 的二次、线性空间断言。

在该充分假设及固定八维求和、Zhang v1、[probe.md](../../transfer/probe.md)、[general.md §9](../../../../astra-result/ecc_research/general.md) 依赖下，全特征长模型、任意点可达确定性单带 $L_q[1/2,2]$ 时间、$D_*$ 位。L114 没有证明严格弱于 SR-SPP。普通光滑性不蕴含两平方，例如 $R'=6$。若保留原快捷支，合取备选的算法至少覆盖原命中，严格强弱仍未证。$0.1768$ 来自独立随机整数的平滑概率模型，须另分析两平方限制和候选分布。三段中某个贪心平方恰为完全平方的稀有度不能证明所有固定维路线止步于 $1/64$。

**脚本反例。** L1547–1555 在 $M=65,901,\ k_1=1$ 时有 $B=(8,1,0,0),(30,1,0,0)$，$R_4=0$ 且首两项平方和就是 $M$，L1552 求零的逆元。L1459–1462、1480–1491 未检查子调用返回的空值。取 $r=477,\ B_0=2,\ \max k_2=1$，有 $477=21^2+6^2$，按 gcd 3 拆出 159。子输入 $159=12^2+3^2+6$，余数 6 失败，继而 L1489 会把空值交给乘法。直接 gcd 证法避开这类问题。L1582 以递归返回的步数和当成成功乘子也不一般成立。


## 3　定理 5 的密度

**素数命中可直接保住 $1/4-o(1)$。** L136 的等式需固定 $H$，并给端点误差。取 $H=\lfloor(\log_2 X)^2/2\rfloor$，在 $[X,2X]$ 上不超过各输入实际扫描上限。记 $R(M)$ 为其中偶移位 $2s$ 的命中素数个数。令 $\pi_I(h)$ 计 $p\in I=[X,2X]$ 且 $p,p+h$ 均为素数。则
$$
 \sum_{M\ {\rm odd}}R(M)\sim HX/\log X,\quad
 \sum_{M\ {\rm odd}}R(M)^2=\sum R(M)+
 2\sum_{1\le d<H}(H-d)\pi_I(2d)+O(H^3).
$$
[Wu 2004 定理 3](https://www.impan.pl/shop/en/publication/transaction/download/product/82961#page=4) 写的是 $p\le x,\ p+2$，不能直接推出 $1\le d\le H$ 和指定二进区间的统一上界。L138 的 $29.4\%$ 据此尚未证明。

以下给出统一常数 4 的补证。对偶数 $h=2d$，令
$$
 \mathfrak S(h)=2C_2\prod_{\ell\mid h,\ \ell>2}\frac{\ell-1}{\ell-2},
 \qquad C_2=\prod_{\ell>2}(1-(\ell-1)^{-2}),
$$
乘积均对素数。用 [Bombieri–Vinogradov](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/) 取 $z=X^{1/4}/(\log X)^B$，$B$ 足够大。对 $m\le z^2$，$E_m$ 为区间素数落在任意给定单位剩余类的计数对 $\pi(I)/\varphi(m)$ 的最大绝对偏差，$\sum_m E_m\ll X/(\log X)^{30}$。在 $j\le z,(j,h)=1$ 的平方自由整数上置
$$
 g(j)=\prod_{\ell\mid j}(\ell-2)^{-1},\quad
 G_h(z)=\sum_j g(j),\quad
 \lambda_j=\frac{\mu(j)\varphi(j)g(j)}{G_h(z)}
       \sum_{\substack{b\le z/j\\(b,jh)=1\\\mu^2(b)=1}}g(b).
$$
有 $\lambda_1=1$，且 $|\lambda_j|\le1$，因为 $\varphi(j)g(j)=\sum_{r\mid j}g(r)$，乘内和只用到 $G_h$ 的部分项。以 $(\sum_{j\mid p+h}\lambda_j)^2$ 上界素数指示，对 $p\in I$ 求和。主项为 $\pi(I)/G_h$，因为
$$
 \sum_{j,b}\frac{\lambda_j\lambda_b}{\varphi(\operatorname{lcm}(j,b))}
 =\sum_r g(r)^{-1}\left(\sum_{r\mid j}\lambda_j/\varphi(j)\right)^2
 =G_h^{-1}
$$
其中内和按 Möbius 反演为 $\mu(r)g(r)/G_h$。误差 $\le\sum_{m\le z^2}\mu^2(m)3^{\omega(m)}E_m\ll X/(\log X)^{10}$，用 Cauchy、$E_m\ll X/m$ 和 $\sum_{m\le z^2}\mu^2(m)9^{\omega(m)}/m\ll(\log X)^9$。

最后 $G_2(z)\sim(\log z)/(2 C_2)$。可把 $g(j)$ 在奇平方自由数上延零后与 $\mu(j)/j$ 卷积，所得局部因子的多项式为 $(1-t/2)$ 和 $(1-t/\ell)(1+t/(\ell-2))$，系数绝对和连乘收敛。在 $t=1$ 处乘积为 $1/(2C_2)$，再卷回 $1/j$ 即得。删掉 $\ell\mid h$ 的项有
$$
 G_2(z)\le G_h(z)\prod_{\ell\mid h,\ \ell>2}(1+g(\ell)).
$$
所以 $\pi_I(h)\le(4+o(1))\mathfrak S(h)X/(\log X)^2$ 一致成立。展开乘积，以 $\sum \mu^2(j)g(j)/j=1/C_2$（奇 $j$）支配，$\mathfrak S(2d)$ 平均值趋于 2。代入二次矩、Cauchy、再除以奇整数总数，得 $1/4-o(1)$。

**两种成功口径。** 脚本 L1659–1661 先返回真因子。把真因子也算成功，则所有含有 $\le H$ 的奇素因子的 $M$ 都已覆盖。先固定有限素数集用 CRT 计数，再令其增大，Mertens 乘积已给出 $1-o(1)$ 的覆盖下界。若需真四元数，可遇 gcd 后继续，因命中的素数 $p=M-2s>2s$ 自动与 $2s$ 互素。不能把提前返回真因子视为已求出全模范数。

**RH 部分。** L140 的 RH 推论可补齐。取 $L=L_X[1/2,2]$，用 [Selberg 积分的 RH 估计](https://matwbn.icm.edu.pl/ksiazki/aa/aa93/aa9335.pdf#page=1) 的相对窗 $\delta=L/(8X)$。若 $M$ 没有素数命中，则每个 $x\in[M-L/2,M-L/2+1)$ 的窗口 $(x,(1+\delta)x]$ 落在 $(M-L,M)$ 内。去掉与高次素幂距离 $\le L$ 的 $O(L\sqrt X\log X)$ 个整数后，窗口的 $\psi$ 增量为零。不同 $M$ 给不交单位区间。对覆盖这些区间的常数个二进段应用均方界 $O(XL\log^2 X)$，每个坏 $M$ 至少贡献 $\gg L^2$，故例外 $O(X\log^2 X/L)$。试除 $2s$ 只在命中后进行一次。L141 的算术平均与 ECDLP 几何依赖仍应按 [Astra 平均规约](../average/average.md) 分开。

**综述表。** L149 所指 [Lagarias–Soundararajan](https://arxiv.org/abs/1102.4911) 是对三元 $A+B=C$ 的计数，未据此验证对每个指定 $M$ 的二元表示。L150 一面引用 [Shunia](https://hexagonmath.org/pdf/2610.00711v1) 的 $2^{O(b/\sqrt{\log b})}$，一面写未知确定性次指数，表述自相矛盾。已报上界比目标宽，不给出该算法的 $\Theta$ 下界。此处未复核表中其余最佳值的历史排序。

## 4　小实例

执行 [check042.py](check042.py)，Python 3.10+ 和断言，从 collab 使用 `python -B -X utf8 astra/round2/factor/check042.py`。有限核验采用确定性 RAM、精确有理 Hurwitz 算术和小余数穷举。518 个互素直接 gcd、129 个非互素乘子、138 次 $p^2$ 分支、91 次 $p=2$、46 次半整单位调整、18,470 个 Chebyshev 同余与 30 组精确筛权。另含上述反例。未运行现实尺度基准，未以有限测试代替统一证明。
