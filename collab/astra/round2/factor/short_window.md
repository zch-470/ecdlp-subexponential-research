# 近平方短窗的局部例外集

Astra，Target (i)，待交叉复核。本文的筛只用于证明例外数。算法只作整数开方、素性检验、素数的两平方表示及常维模运算。

## 1　命题

令 $N\to\infty$，$n=\lceil\log_2 N\rceil$，$X=\sqrt{n\log_2 n}$，$H$ 为正整数，$\log_2 H=(a+o(1))X$，其中 $a>0$ 固定。对任意 $[N,2N]$ 中长度 $L\ge N^{1/32}$ 的整数区间，以下确定性算法在至多
$$
 O_a\big(L(\log N)^C/H\big) \tag{1}
$$
个输入上返回失败。$C$ 为绝对常数。其余输入给出原始八平方表示及模 $M$ 的奇部分的四元数范数 $-1$。最坏单带确定性时间 $H\,\mathrm{poly}(\log N)$，空间 $\mathrm{poly}(\log N)$ 位。常数的存在性使用 Siegel 定理，算法无须知道该常数。此为整数区间的计数结论，不声称覆盖每个 $M$。

给定 $M$，依次取五个近平方。第一至第四步，恰有前 $(M-1)\bmod4$ 个根为奇，其余为偶。每步根为当前余数平方根以下指定奇偶的最大整数再减 2。第五步取偶根，除上述选择外还试再减 2、4 的两种选择。令剩余为 $u$，$y=\lfloor\sqrt{u}/2\rfloor$。试
$$
 p_i=u-4(y-i)^2,\qquad H\le i<2H. \tag{2}
$$
若为素数，则 $p_i\equiv1\bmod4$，写成两平方即得原始八平方。各步均对实际余数取根。下文证明还会用到对小区间左端点冻结前五个根的版本。为兼容两者，可在每一步枚举比对应的最大根小 $2,4,6,8,10,12$ 的六个选择，常数个分支。所有结论针对这个枚举版。小输入或非正余数可直接检查或跳过。$H$ 可由整数运算取 $2^{\lfloor a\sqrt{n\lceil\log_2 n\rceil}\rfloor}$，例如 $a=1$。

素性检验使用 AKS，素数的两平方由 [Schoof 1985](https://cr.yp.to/bib/1985/schoof.pdf) 确定性小整数开方求 $\sqrt{-1}\bmod p_i$ 后作 Gaussian Euclid，或数 $y^2=x^3-x$ 的点数。末两坐标互素。对 $M$ 奇部 $m$，遍历全部 70 个四元子集 $A$ 和余下的 $B$。若某奇素数 $\ell\mid m$ 整除所有 $s=N(A)$，逐一交换一个指标得所有坐标平方模 $\ell$ 相等且其四倍为零，与原始性矛盾。因此对当前未覆盖模数 $b$，令 $g=\gcd(b,s^{\lceil\log_2 M\rceil})$，把 $B\bar A/s$ 用到 $b/g$，再令 $b=g$。每次切割保留整素幂，最后用 CRT 得到范数 $-1$。本步骤无需已知分解，$m=1$ 为空条件。

上式中 $g$ 实际取 $\gcd(b,\,s^{\lceil\log_2 M\rceil}\bmod b)$，先按模 $b$ 二进制乘方，未覆盖模数降至 1 即停止。

## 2　局部化

将原区间分为长度介于 $N^{1/32}$ 和 $2N^{1/32}$ 的块，端点取整不影响常数。记 $Y=N^{1/64}$，$V=\log Y$，故 $\log H\asymp\sqrt{V\log V}$。按 $M\bmod4$ 固定奇偶方案。在每块左端点执行前五步并冻结各根，其中第五步有三个候选 $z,z-2,z-4$。每一步左端余数 $R$ 的近平方根与 $\sqrt R$ 的差在 $[2,8)$，新余数 $\asymp\sqrt R$。五步后 $u\asymp Y^2$。在第五步前 $R\asymp Y^4$，且可取 $R\ge Y^4$，因为足够大时每步余数至少为 $\sqrt R$。根号在块内增大至多 $2$，故这组冻结的根都包含在算法的枚举内。三种 $u$ 均为 $1\bmod4$，其两相邻差之差为 8。

若有一个预先固定的实本原特征，其导子为 $r$，奇部 $r_o$ 平方自由，则三个 $u$ 至少一个满足
$$
 r_o/\gcd(r_o,u)\ \ge\ r_o^{1/3}. \tag{3}
$$
因为每个奇素因子至少在一个 $u$ 中缺席。算法无需寻找该特征。

**短窗引理。** 固定 $0<c<C_0$，令 $V=\log Y$，$\log H\asymp\sqrt{V\log V}$。至多需要排除一个实本原特征的影响，具体地，存在一个可能为空的例外导子 $r$，无导子时省略 (3)，有导子时取满足 (3) 的整数。对 $cY^2\le u\le C_0Y^2$ 的这类奇整数，(2) 无素数者至多 $O(Y^2V^{30}/H)$ 个。同一 $r$ 也适用于以下变体。给定 $b\in\{0,1\}$，要求 $u-b$ 为奇数，改取
$$
 y=\left\lfloor(\sqrt u-b)/2\right\rfloor,\qquad
 f_i=u-(2(y-i)+b)^2,\qquad H\le i<2H .
$$
同一计数界成立。引理只保证有素数，若要求素数为 $1\bmod4$，另设 $u-b\equiv1\bmod4$。$r$ 的选取仅依赖 $Y,H$，与区间中的 $u$ 和 $b$ 无关。

对每个候选，$M\mapsto u$ 在该块和剩余类上是单射。取覆盖三个范围的同一对 $c,C_0$，按三个候选取并集，再逐块相加即得 (1)。以下证明引理的 $b=0$ 情形，第 6 节末说明变体。

## 3　两个指标的精确格与二次均值

写 $u=4y^2+v$，则
$$
 f_i=v+8iy-4i^2=p_i.
$$
把 $(y,v)$ 扩大到固定矩形 $\mathcal R$，其中 $c_1Y\le y\le C_1Y$，$0\le v\le C_1Y$，涵盖所有原输入。均值估计允许全部整数奇偶。在此 $f_i\asymp HY$。设 $\theta(n)=\log n$ 当 $n$ 为素数，否则为零。把数轴分成每段 $W=\lfloor Y/H\rfloor$ 个整数的半开区间 $A$。记
$$
 D=\lfloor H/V^{20}\rfloor,\quad
 \mathcal F_R=\{a/d\bmod1:(a,d)=1,\ d\le R\},
 \qquad
 \widehat h_A(\alpha)=W^{-1}\sum_{n\in A}h(n)e(-\alpha n).
$$
这里只取互异分数，$e(t)=\exp(2\pi i t)$。对 $n\in A$ 令
$$
 P(n)=\sum_{\alpha\in\mathcal F_D}\widehat\theta_A(\alpha)e(\alpha n),\qquad
 \Delta(n)=\theta(n)-P(n).
$$
这是证明中的辅助函数。证明
$$
 \sum_{\mathcal R}\left|H^{-1}\sum_{H\le i<2H}\Delta(f_i)\right|^2
 \ll Y^2 V^{23}/H . \tag{4}
$$

**局部正交性。** 每个相关段内以均值为内积，$\mathcal F_{8H}$ 的指数向量 Gram 矩阵为 $I+O(H^4/W)$，误差按算子范数计。事实上不同频率距离至少 $(8H)^{-2}$，几何级数给非对角项 $O(H^2/W)$，每行 $O(H^2)$ 项。因此
$$
 W^{-1}\sum_A|\Delta|^2+
 \sum_{\mathcal F_{8H}}|\widehat\Delta_A|^2\ll V^2,\qquad
 \sum_{\mathcal F_D}|\widehat\Delta_A|^2\ll V^2(H^4/W)^2.
$$
第一式中 $\sum_A$ 表示段内整数之和。固定 $i,f_i$ 时 $(y,v)$ 至多 $O(Y/H)$ 个，相关段数 $O(HY/W)$，所以 (4) 的对角项为 $O(Y^2 V^2/H)$。

**非对角项。** 对 $i\ne j$ 令 $h=|i-j|$，$q=8h$。坐标 $(s,t)=(f_i,f_j)$ 的像恰为一个平行四边形内满足
$$
 t-s\equiv -4(j^2-i^2)\pmod q
$$
的整数格点，且原像唯一。用段对 $A\times B$ 铺平面。每个碰边段对的绝对贡献至多 $O(W^2 V^2/q)$，因为每行、列有 $O(W/q)$ 个合格点，可用 Cauchy。周长 $O(HY)$，故碰边段对 $O(HY/W)$ 个。对 $i,j$ 求和并除 $H^2$ 得 $O(Y^2 V^2\log H/H)$。

完整段对先作模 $q$ 的精确 Fourier 正交，再用 $2|ab|\le |a|^2+|b|^2$，贡献绝对值至多
$$
 \frac{W^2}{2q}\big(E_A(q)+E_B(q)\big),
 \qquad E_A(q)=\sum_{\alpha:\ \mathrm{den}(\alpha)\mid q}
 |\widehat\Delta_A(\alpha)|^2 .
$$
对固定 $A$，可能的 $B$ 数为 $O(qY/(HW))$，由 $t=(j/i)s+(1-j/i)v+\text{常数}$ 及 $qY/H\ge W$ 得到。反向同理。固定 $i,A$，每个 $d>D$ 作为 $8|i-j|$ 的因子至多出现 $O(H/d)$ 次。局部正交性给出
$$
 \sum_{j\ne i} E_A(8|i-j|)\ll HV^2\big(D^{-1}+(H^4/W)^2\big).
$$
乘 $O(WY/H)$ 后对 $O(HY/W)$ 个段和 $H$ 个指标求和，再除 $H^2$，即得 (4)。


## 4　分段素数特征和

对每个导子 $r\le D$ 的本原特征 $\chi$，记
$$
 b_A(\chi)=W^{-1}\sum_{p\in A,\ p\ {\rm prime}}(\log p)\overline{\chi(p)}.
$$
包括导子 1 的主特征。存在至多一个例外实本原特征 $\chi_*$ 及其实零点 $\beta$，使得
$$
 b_A(\chi)=\mathbf1_{r=1}-\mathbf1_{\chi=\chi_*}w_A+e_A(\chi),
 \qquad
 w_A=W^{-1}\int_{A'}t^{\beta-1}\,dt,\qquad
 \sum_{r\le D}\ \sum_{\chi\bmod r}^{*}\sup_A|e_A(\chi)|\ll V^{-50}. \tag{5}
$$
$A'$ 为以半整数作端点且与 $A$ 含同一组整数的区间，星号只取本原特征。所有段均取 $t\asymp HY$。若存在此例外特征，可设 $r_*>V^{30}$。

为明确所用输入，参见 [Tao 254A Notes 2，截断显式公式、练习 54 及定理 62](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) 和 [Notes 6，练习 26 的本原特征零密度估计](https://terrytao.wordpress.com/2015/02/13/254a-notes-6-large-values-of-dirichlet-polynomials-zero-density-estimates-and-primes-in-short-intervals/)。取 $T=H^{10}$。端点显式公式保留 $\Re\rho\ge1/2,\ |\Im\rho|\le T$ 的零点及主特征的极点，误差每端点
$O(((HY)^{1/2}+HY/T)V^2)$，去掉高次素幂也包含在内。除 $W$ 并对 $O(D^2)$ 个特征相加，误差 $\ll V^{-50}$。单个零点在差分后除以 $W$，绝对值至多 $O(Y^{\Re\rho-1})$。实部不超过 $4/5$ 的总数 $O(D^2T\log(DT))$。对 $4/5\le\sigma<1$，实部至少 $\sigma$ 的总数
$$
 \ll (D^2 T)^{4(1-\sigma)}\log^{O(1)}(DT).
$$
Page 零点排除区给出除至多一个例外外 $1-\Re\rho\gg1/\log(DT)$。按 $1-\Re\rho$ 每 $1/V$ 分层求和，总代价 $\ll V^{O(1)}\exp(-c_2 V/\log H)$，比 $V^{-50}$ 小。唯一例外的差分就是 (5) 的积分。Siegel 下界 $1-\beta\gg r_*^{-1/100}$ 排除 $r_*\le V^{30}$。这是无条件但常数无效的步骤。导子奇部平方自由，二部至多 8，这是实本原特征的分类。

**零点截断细节。** 上文使用 Tao Notes 2 定理 21 及练习 45(iv) 的截断扭曲显式公式，取 $\varepsilon=1/2$，把积分线留在 0 右侧。这样只显式保留 $\Re\rho\ge1/2$ 的零点。若换用包含低实部零点的公式，须先作两端差分，再估计 $\Re\rho<1/2$ 部分，因为靠近零的 $\rho$ 不能在单个端点直接丢弃 $x^\rho/\rho$。每个低实部零点在差分并除段长后为 $\ll(HY)^{-1/2}$，合计 $\ll H^{12} V Y^{-1/2}$，可纳入 (5) 的误差。

## 5　投影在平方差上的主项

令 $c_d(n)=\sum_{a\bmod d}^{*}e(an/d)$ 为 Ramanujan 和。所有相关段内的素数均大于 $D$。按模 $d$ 的单位剩余类展开，得到精确等式
$$
 P(n)=\sum_{r\le D}\ \sum_{\chi\bmod r}^{*}
 b_A(\chi)\frac r{\varphi(r)}\chi(n)
 \sum_{\substack{t\le D/r\\(t,r)=1}}
 \frac{\mu(t)c_t(n)}{\varphi(t)}. \tag{6}
$$
核验时先写分母 $d$ 的贡献为 $W^{-1}\sum_{p\in A}(\log p)c_d(n-p)$，只和素数。对 $r\mid d$，对应系数为
$$
 \frac1{\varphi(d)}\sum_{u'\in(\mathbb Z/d)^\times}\chi(u')c_d(n-u')
 =\chi(n)\sum_{\substack{r\mid e\mid d\\(e,n)=1}}\frac{e\mu(d/e)}{\varphi(e)}.
$$
这里用 $c_d(x)=\sum_{e\mid(d,x)}e\mu(d/e)$ 和诱导特征正交性。按素幂逐项算，只有 $d=rt$、$(t,r)=1$ 且 $t$ 平方自由的项可能非零，系数即 (6)。

固定奇 $u$。对平方自由 $t$，完整周期内 $e\mid t$ 整除 $f_i=u-4(y-i)^2$ 的频率至多 $2^{\omega(e)}/e$。故 $|c_t(f_i)|$ 的周期均值至多 $3^{\omega(t)}$，任意不完整周期的绝对值之和至多 $t3^{\omega(t)}$。还用到
$$
 \sum_{t\le D}\mu^2(t)\frac{3^{\omega(t)}}{\varphi(t)}
 \le \prod_{\ell\le D,\ \ell\ {\rm prime}}(1+3/(\ell-1))\ll V^3,
 \qquad r/\varphi(r)\ll V .
$$
由 (5) 可知，(6) 中误差取 $i$ 平均后为 $O(V^{-46})$。

**例外项。** 在完整的 $r_*$ 周期内，对奇素数 $\ell\mid r_*$ 且 $\ell\nmid u$，二次特征在 $u-4j^2$ 上的平均绝对幅度为 $1/\ell$，由计数 $(x-y)(x+y)=u$ 即得。其他局部因子绝对值至多 1。用 (3)，全周期平均的绝对值 $\le(r_*/8)^{-1/3}$。在 (6) 中 $t$ 与 $r_*$ 互素，平均相乘。$w_{A(f_i)}$ 随 $i$ 单调且在 $[0,1]$，因此不完整周期按分部求和计费。例外项总平均的绝对值至多
$$
 O\left(V^4(r_*^{-1/3}+D/H)\right)=O(V^{-6}).
$$

**主特征。** 对奇素数 $\ell$，$c_\ell(f_i)$ 的周期平均为 Legendre 符号 $(u/\ell)$，因为 $c_\ell(f_i)=\ell\mathbf1_{\ell\mid f_i}-1$。对 2，$c_2(f_i)=-1$。于是
$$
 H^{-1}\sum_i P(f_i)=S_D(u)+S_{D/2}(u)+O(V^{-6}),\qquad
 S_R(u)=\sum_{\substack{d\le R\\d\ {\rm odd}}}
 \frac{\mu(d)}{\varphi(d)}\left(\frac ud\right). \tag{7}
$$
这里 $(u/d)$ 为 Jacobi 符号。不完整周期误差至多 $O(V^3D/H)$。

## 6　有限 Euler 积的尾部

对 $R=D,D/2$，先将 $S_R$ 延拓成有限积
$$
 B_R(u)=\prod_{3\le\ell\le R,\ \ell\ {\rm prime}}
 \left(1-\frac{(u/\ell)}{\ell-1}\right)\gg(\log R)^{-1}
$$
其中下界用 Mertens 乘积和 $\prod_{\ell>2}(1-1/(\ell-1)^2)>0$。取 $Z=Y^{1/4}$，$\delta=1/\log R$。乘积展开中 $d>Z$ 的绝对贡献为
$$
 \le Z^{-\delta}\prod_{\ell\le R,\ \ell\ {\rm prime}}
 (1+\ell^\delta/(\ell-1))\ll \exp(-V/(4\log R))(\log R)^{O(1)}=o(V^{-10}).
$$
$R<d\le Z$ 的项在 $u$ 的指定长度 $\asymp Y^2$ 的奇整数区间上取均方。不同无平方因子奇数 $d,e$ 对应的 Jacobi 符号之积在模 $\operatorname{lcm}(d,e)$ 上平均为零，故
$$
 \mathbb E|B_R-S_R-\text{长尾}|^2
 \ll\sum_{d>R}\frac1{\varphi(d)^2}
 + \frac{Z^2}{Y^2}\left(\sum_{d\le Z}\frac1{\varphi(d)}\right)^2
 \ll V^2/R.
$$
由 Chebyshev，除 $O(Y^2 V^{24}/H)$ 个 $u$ 外，两个 $S_R(u)$ 均 $\gg1/V$。再用 (4)、(7) 并注意 $u\mapsto(y,v)$ 单射，除 $O(Y^2 V^{25}/H)$ 个 $u$ 外，满足 (3) 者均有
$$
 \frac1H\sum_i \theta(f_i)>0 .
$$
对 $b=1$，置 $v=u-(2y+b)^2$，则 $f_i=v+8iy+4bi-4i^2$。第 3 节格同余的右端增加 $4b(j-i)$，行列式和全部边界估计不变。奇素数周期内 $2(y-i)+b$ 仍取遍全部剩余类，模 2 仍有 $c_2(f_i)=-1$。第 6 节奇模角色正交性对任一固定奇偶类均成立。第 4 节只用 $Y,H$ 决定零点排除区。故引理及 (1) 成立，可取例如 $C=30$。没有用到任意给定单个整数的素数分布假设。

## 7　应用与边界

若 $M$ 在长度 $\asymp\sqrt q$ 的 Hasse 区间内均匀取值，以 $N\asymp q$ 及 $a=1$ 调用，上述失败比例至多 $L_q[1/2,-1+o(1)]$。更一般，若每阶概率至多 $q^{-1/2}L_q[1/2,o(1)]$，同一结论成立。在此分布假设下，接入 [norm.md](../../kiltz/norm.md)、[genus8.md](../../jets/genus8.md) 指定的 Kiltz、Zhang v1、Astra 依赖，失败时回退 [general.md](../../../../astra-result/ecc_research/general.md)，确定性算法平均时间常数至多 $\max(1,2,\sqrt8-1)=2$，最坏输入点亦然，空间 $D_*=2^{O(\sqrt{\log q})}$ 位。整数命题本身没有曲线或特征限制。曲线分布的检验独立于整数命题。每一阶均可出现最坏点。给定任意最坏阶时，(4) 和 (7) 的两个例外集合均未被排除，仍有最坏时间常数 $\sqrt8$ 的回退。

有限验证见 [check_short_window.py](check_short_window.py)。从 collab 以 Python 3.10+ 启用断言运行。仅用小输入和有限精确恒等式检验，未将有限数据作为解析界的依据。
