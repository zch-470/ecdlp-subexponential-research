# 固定有限域中几乎全部曲线的确定性二元圆锥初始化

Astra · 第二轮 · 送审稿。以下 A 至 D 为独立整数命题。E 将其接到四维求和规约。这里用字母 \(r\) 表示素数候选，用 \(p\) 表示底域特征。

## A　结论及量词

任取固定整数 \(A\ge1\)。有一个**显式、一致、确定性**算法，输入正整数 \(N\)，在 \(\operatorname{poly}_A(\log(2N))\) 位时间及工作比特内输出
\[
 N=x_1^2+x_2^2+x_3^2+x_4^2,\qquad
 u^2+v^2\equiv-1\pmod {N_{\rm odd}},
 \qquad N_{\rm odd}=N/2^{v_2(N)},
\]
或报告本次枚举失败。模 1 的要求为空。所有返回的等式均可直接验算。按确定性单带图灵机计费，改用位 RAM 也成立。失败集合 \(\mathcal F_A\) 同时满足
\[
 \#(\mathcal F_A\cap[1,Y])\ll_A Y(\log(2Y))^{-A},\qquad
 \#\{N\in\mathcal F_A: |N-q-1|\le2\sqrt q\}
    \ll_A \sqrt q(\log(2q))^{-A}. \tag{1}
\]
第二式对每个整数 \(q\ge2\) 成立。算法不使用随机性、预先给定的因数分解、素数分布猜想或 ECDLP 引理。误差常数采用通常的无效 Siegel–Walfisz 形式，枚举和成功判定完全有效。

对每个固定素数幂 \(q\)，计入所有特征，包括 \(2,3\)。失败曲线在 \(\mathbb F_q\)-同构类、按 \(1/|\operatorname{Aut}_{\mathbb F_q}E|\) 加权的类、均匀非奇异长 Weierstrass 模型中的比例均为 \(O_A((\log(2q))^{-A})\)，这里将整数算法参数取为 \(A+3\)。特征 \(>3\) 时也包括均匀非奇异短模型。下文给出每种计数的分母。

[Pollack–Treviño (2018)，第 14 页](https://zenodo.org/records/10581444/files/sjs15.pdf#page=14) 给出了无条件正下密度及 ERH 下几乎处处的确定性多项式时间四平方结果。下述构造改动了要枚举的平方集。平方根可遍及 \(\asymp\sqrt m\) 的范围，列表长度仍为多对数。这里不要求 \(m\) 下方的多对数长度区间含有素数，也不主张首创性。

## B　稀疏平方表

写 \(e(z)=\exp(2\pi i z)\)，\(\|z\|\) 为到最近整数的距离。给定 \(X=2^n\) 与 \(X/2\le m<X\)，要求 \(m\equiv1,2\bmod4\)。令 \(\delta=0,1\) 分别对应这两个余类，取
\[
 B=n^{A+6},\quad T=B^5,\quad P=nB^2,\quad R=\lfloor\sqrt X/32\rfloor,
 \quad \eta=B/R.
\]
只讨论 \(R\ge100T\) 的情形，其余可直接报告失败或用小例穷举。有限前缀不影响 (1)。以下的均值均为**有限列表的有理权重**。算法只需逐项枚举支持集。

* \(U=\lfloor Rj/\ell\rfloor+t\)。在前 \(P\) 个素数 \(\ell\) 中等权选一个，再在 \(0\le j<\ell\)、\(0\le t<T\) 中分别等权选择。
* \(V\) 为同一列表的独立副本。枚举
  \[
          b=2(U+V)+\delta .
  \]
  允许重复。由 \(b\le4(R+T)+1\) 得 \(b^2\le X/16\)。检验 \(r=m-b^2\) 是否为素数。若为素数，必有 \(r\equiv1\bmod4\)。

素数定理给 \(\ell_P=O(P\log(2P))\)，试除即可列出。表中有 \(O(P^2 T\log(2P))\) 个三元组，嵌套两个循环并用 [AKS](https://annals.math.princeton.edu/2004/160-2/p12) 检验 \(r\)，时间和空间均为 \(\operatorname{poly}_A(n)\)。三元组上的均值权重随 \(\ell\) 而变，无需计算权重。

### B.1　线性相位

令 \(\psi(\xi)=\mathbb E e(\xi U)\)。对 \(\|\xi\|\ge\eta\)，有
\[
                   |\psi(\xi)|\ll B^{-1}. \tag{2}
\]
依周期与共轭取 \(\eta\le\xi\le1/2\)。若 \(\xi>1/B\)，对 \(t\) 求几何级数即得 \(1/(2T\xi)\)。否则用 \(Rj/\ell\) 替换其下取整，误差 \(\le2\pi/B\)。若 \(R\xi\) 与 \(\ell\mathbb Z\) 的距离至少 \(B/2\)，对 \(j\) 的几何级数均值绝对值 \(\le1/B\)。反之 \(\ell\) 必整除区间 \([R\xi-B/2,R\xi+B/2]\) 内一个正整数。该区间有 \(O(B)\) 个整数，均小于 \(X\)，每个至多有 \(n\) 个不同素因子。例外素数比例 \(\ll Bn/P=1/B\)，得证。

### B.2　平方相位

令 \(Q=8B,\ W=B^5\)。在实数模 1 上取主弧
\[
 \mathfrak M=\bigcup_{d\le Q}\ \bigcup_{\substack{a\bmod d\\(a,d)=1}}
       \left\{\alpha:\left\|\alpha-a/d\right\|\le W/X\right\}.
\]
当 \(n\) 足够大时各弧不交。对两个 \(\delta\) 都有
\[
 S_\delta(\alpha)=\mathbb E e(\alpha b^2),\qquad
 \sup_{\alpha\notin\mathfrak M}|S_\delta(\alpha)|^2\ll B^{-1}. \tag{3}
\]
对外层 \(U\) 用 Cauchy，再展开独立的 \(V,V'\)。平方差中 \(U\) 的系数为 \(8(V-V')\)。由 (2)
\[
 |S_\delta|^2\le\mathbb E|\psi(8\alpha(V-V'))|
 \ll B^{-1}+\Pr(\|8\alpha(V-V')\|\le\eta).
\]
令 \(H=\lfloor1/(4\eta)\rfloor\)。当 \(\|z\|\le\eta\) 时，
\(H^{-1}|\sum_{h=0}^{H-1} e(hz)|^2\ge4H/\pi^2\)。展开 Fejér 核，上述概率至多为
\[
 \frac{\pi^2}{4H}\sum_{|h|<H}(1-|h|/H)|\psi(8h\alpha)|^2
       \ll B^{-2}+\frac{1+L}{H},
 \quad L=\#\{1\le h<H:\|8h\alpha\|\le\eta\}.
\]
若 \(L>H/B\)，取所列 \(h\) 及最近整数 \(k\) 于 \(8h\alpha\)。任意两对的行列式绝对值 \(\le2H\eta<1\)，故全是某本原向量 \((u,v)\) 的正整数倍，\(u>0\)。最大倍数至少 \(L\)，所以 \(u\le H/L\le B\) 且
\[
 |\alpha-v/(8u)|\le\eta/(8uL)\ll B^3/X.
\]
这属于主弧。故次弧 \(L\le H/B\)，得到 (3)。这一论证只要求一个平方和两个独立线性列表。

## C　列表命中素数的例外测度

令
\[
 F(\alpha)=\sum_{\substack{r\le2X\\r\ {\rm prime}}}(\log r)e(\alpha r),
 \qquad
 Z_\delta(m)=\int_0^1 F(\alpha)S_\delta(\alpha)e(-m\alpha)\,d\alpha.
\]
则 \(Z_\delta(m)\) 正是列表命中 \(m-b^2\) 为素数的对数加权均值，恒非负。只在这里用积分，两侧在算法中均无需计算。

### C.1　次弧与主弧

将次弧贡献记作 \(E_1(m)\)。Parseval、(3) 与素数计数上界给出
\[
        \sum_{m\in\mathbb Z}|E_1(m)|^2
           \ll B^{-1}\int|F|^2\ll Xn/B.                  \tag{4}
\]
每条主弧写 \(\alpha=a/d+\beta\)。记 \(V_0(\beta)=\int_0^{2X}e(\beta t)\,dt\)。由 [Siegel–Walfisz 定理](https://mathworld.wolfram.com/Siegel-WalfiszTheorem.html)
\[
 F(a/d+\beta)=\frac{\mu(d)}{\varphi(d)}V_0(\beta)+O_A(X B^{-12}),
 \qquad |\beta|\le W/X,\ d\le Q.                          \tag{5}
\]
具体地，对 \(X^{1/2}\le y\le2X\) 和单位余类，带 \(\log r\) 权的素数和为
\(y/\varphi(d)+O_A(X B^{-24})\)。这只用固定的对数幂模数 \(d\le8n^{A+6}\)，由标准形式分部求和即可。较小 \(y\) 用平凡界。再按 \(\beta\) 分部求和损失 \(O(1+W)\)，求和 \(d\) 个余类并将整除 \(d\) 的素数单列，单位余类的指数和为 \(\mu(d)\)。[常数的非有效性](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) 仅出现在失败比例的渐近估计中，不出现在枚举上限中。

在 (5) 的主项里逐个 \(b\) 积分，令 \(y=m-b^2\)。因 \(X/4\le y\le X\)，有
\[
 \int_{-W/X}^{W/X} V_0(\beta)e(-\beta y)\,d\beta
       =1+O(W^{-1}).
\]
这是区间指示函数的截断 Fourier 反演，也可直接用两个端点的正弦积分及分部积分求得。无须将 \(S_\delta(a/d+\beta)\) 近似为 \(S_\delta(a/d)\)。记 \(c_d\) 为 Ramanujan 和，合计得到
\[
 Z_\delta(m)=
     \sum_{d\le Q}\frac{\mu(d)}{\varphi(d)}\mathbb E c_d(m-b^2)
       +E_1(m)+O_A(Q^2 W B^{-12}+Q^2/W).                    \tag{6}
\]

因 \(\mu(d)\) 只保留无平方因子的 \(d\)，写 \(d=2^\epsilon s\)，\(s\) 为奇数。对匹配的 \(m,\delta\)，\(c_2(m-b^2)=-1\)。对任意奇素数 \(\ell\)，
\[
 \ell^{-1}\sum_{z\bmod\ell} c_\ell(m-z^2)
         =\#\{z\bmod\ell:z^2=m\}-1=\left(\frac m\ell\right).
\]
保留 \(U\) 中的 \(t\) 变化便使 \(b\bmod s\) 与均匀分布的全变差 \(\le s/T\)，因为步长 2 可逆。由 CRT 和 \(|c_s|\le s\) 得
\(\mathbb E c_d(m-b^2)=(-1)^\epsilon(\frac m s)+O(d^2/T)\)。
Jacobi 符号在非单位处取 0，分母 1 时取 1。记
\[
 C_Y(m)=\sum_{\substack{d\le Y\\d\ {\rm odd}}}
                   \frac{\mu(d)}{\varphi(d)}\left(\frac m d\right).
\]
式 (6) 化为
\[
 Z_\delta(m)=C_Q(m)+C_{Q/2}(m)+E_1(m)+O_A(B^{-2}).           \tag{7}
\]
这里 \(Q^3/T\ll B^{-2}\)。因 \(\delta\) 仅有两种，分别估计后取并集即可。

### C.2　截断主项远离零

以下在 \(X/2\le m<X\) 的**所有整数**上取二阶矩，记 \(\langle f\rangle=X^{-1}\sum_m f(m)\)。对奇数 \(w\) 含有某奇数指数的素因子，\((m/w)\) 在完整周期均值为零，由剩余不足一个周期的尾部知
\(\big|\langle (m/w)\rangle\big|\le w/X\)。若 \(d,e\) 为相异的奇无平方因子数，\(de\) 满足这一条件。因此
\[
 \left\langle |C_Q-C_{Q/2}|^2\right\rangle\ll Q^{-1+o(1)}+Q^4/X.       \tag{8}
\]
这里只用 \(1/\varphi(d)\le d^{-1+o(1)}\)。由 \(d/\varphi(d)=\sum_{s\mid d}\mu^2(s)/\varphi(s)\le\tau(d)=d^{o(1)}\) 即可，同时有 \(\sum_{d\le Y}1/\varphi(d)\ll\log(2Y)\)。

置 \(Y=Q/2\) 并乘以
\[
 D_Y(m)=\sum_{\substack{d\le Y\\d\ {\rm odd}}}
                   \frac{\mu^2(d)}{\varphi(d)}\left(\frac m d\right),
 \qquad |D_Y(m)|\ll\log(2Y).
\]
在 \(C_Y D_Y\) 中，对角 \(d=e\) 贡献实数 \(G(m)\)，且一致地
\[
 G(m)\ \ge\ 1-\!\!\sum_{\substack{d\ge3\\d\ {\rm odd}}}
        \frac{\mu^2(d)}{\varphi(d)^2}
 \ \ge\ 2-\prod_{\ell>2\ {\rm prime}}\left(1+\frac1{(\ell-1)^2}\right)
 \ \ge\ 2-\exp(\pi^2/24)>0.                                 \tag{9}
\]
非对角写 \(d=ha,e=hb\)，其中 \(h,a,b\) 两两互素且均无平方因子，\(k=ab>1\)。固定 \(h,k\)，若 \(h^2 k\le Y\)，所有分拆 \(ab=k\) 都在范围中，分母 \(\varphi(h)^2\varphi(k)\) 和 Jacobi 符号 \((m/(h^2 k))\) 相同。符号和 \(\mu(h)\sum_{a\mid k}\mu(a)=0\)。

对 \(h^2k>Y\) 留下的项，按 \(k\) 聚合后的系数绝对值之和至多为
\[
 J_k=\frac{2^{\omega(k)}}{\varphi(k)}\!
      \sum_{h>\sqrt{Y/k}}\frac1{\varphi(h)^2}
     \ll k^{-1+o(1)}\min(1,(Y/k)^{-1/2+o(1)}).
\]
不同 \(k\) 的交叉项对应非平方分母，周期 \(\le Y^4\)。相同 \(k\) 时可直接按绝对值估计，故
\[
 \left\langle |C_YD_Y-G|^2\right\rangle
 \ll\sum_{2\le k\le Y^2} J_k^2+
         \frac{Y^4}{X}\left(\sum_{d\le Y}1/\varphi(d)\right)^4
 \ll Y^{-1+o(1)}+Y^4\log^4(2Y)/X.                         \tag{10}
\]
上式第一项按 \(k\le Y\)、\(k>Y\) 分开求和。这里保留了 \(h\) 与 \(m\) 不互素时的零值，没有将 Jacobi 符号形式地约去平方因子。

由 (9)–(10)，除 \(O(X Q^{-1+o(1)})\) 个例外，\(|C_{Q/2}(m)|\gg1/\log Q\)。无需先证明 \(D_Y\) 或 \(C_Y\) 的符号。若 \(Z_\delta(m)=0\)，则 (7) 中 \(2C_{Q/2}\) 的绝对值必由误差抵消。由 (4)、(8) 及二阶矩估计，匹配 \(\delta\) 的失败整数总数上界为
\[
 \ll_A X(\log Q)^2(n/B+Q^{-1+o(1)})\ll_A X n^{-A}.             \tag{11}
\]
对二进区间求和，得到 \(1\le m\le Z\)、\(m\equiv1,2\bmod4\) 中 \(O_A(Z/\log^A(2Z))\) 个例外。

## D　从区间平均到每个 Hasse 区间

写 \(N=4^j N_0\)，\(4\nmid N_0\)。当 \(N_0\equiv1,2\bmod4\) 时令 \(a\) 为 \(\le\sqrt{N_0}\) 的最大非负偶数，当 \(N_0\equiv3\bmod4\) 时改取奇数。则
\[
 m=N_0-a^2\equiv1,2\bmod4,\qquad 1\le m<4\sqrt{N_0}.
\]
用 B 节的枚举。若命中素数 \(r=m-b^2\equiv1\bmod4\)，用 [Schoof (1985)](https://cr.yp.to/bib/1985/schoof.pdf) 确定性多项式时间算 \(y^2=x^3-x\) 在 \(\mathbb F_r\) 的点数，迹为 \(2c\)，于是 \(r=c^2+d^2\)，\(d\) 用整数平方根取得。这里 \(r\ge5\)。该迹与范数关系也见 [Pollack–Treviño，第 14 页](https://zenodo.org/records/10581444/files/sjs15.pdf#page=14)。得到
\[
                N=4^j(a^2+b^2+c^2+d^2).                         \tag{12}
\]
写 \(N_{\rm odd}=r^e H,\ (H,r)=1\)，只需对已知 \(r\) 做精确除法。模 \(H\) 用
\[
             u+iv=(a+ib)(c-id)/r,\qquad i^2=-1
\]
取范数。模 \(r^e\) 若非空，\((c/d)^2\equiv-1\bmod r\)，牛顿迭代 \(z\gets(z-z^{-1})/2\) 每次将精度翻倍，取 \((u,v)=(z,0)\)。最后 CRT 合并。这也处理 \(r\mid N\)、\(H=1\)、高次素幂与合数阶，无需对 \(H\) 分解。

**所有整数。** 固定 \(j\) 后 \(N\le Y\) 给出 \(m<4\sqrt Y/2^j\)。每个 \(m\) 通过 \(N=4^j(a^2+m)\) 至多有 \(1+\sqrt Y/2^j\) 个原像。对 \(4^j\le\sqrt Y\) 用 (11) 并求和得 \(O_A(Y/\log^A(2Y))\)，其余 \(N\) 总共 \(O(\sqrt Y)\) 个。

**每个 Hasse 区间。** 此处 \(N\in[(\sqrt q-1)^2,(\sqrt q+1)^2]\)。对固定 \(j\)，
\[
 \frac{\sqrt q-1}{2^j}-2<a\le\frac{\sqrt q+1}{2^j},\qquad
 m<4\frac{\sqrt q+1}{2^j}.
\]
第一区间至多有 5 个整数。固定 \(a,j\) 后 \(m\mapsto N\) 为单射。对 \(4^j\le\sqrt q\)，(11) 给出的失败个数至多
\[
             \ll_A\sum_j\frac{\sqrt q}{2^j\log^A(2q)}
                \ll_A\frac{\sqrt q}{\log^A(2q)} .
\]
其余 \(N\) 全都被大于 \(\sqrt q\) 的最小 4 幂整除，该区间内共 \(O(1)\) 个。这就证明了 (1)。同一证明适用于任意固定倍数的平方根长度区间，中心为任意整数。

## E　从阶到曲线及 ECDLP

设 \(q=p^f\)。对每个整数迹 \(t\)，令 \(I_q(t)\) 为阶为 \(q+1-t\) 的 \(\mathbb F_q\)-同构类数，\(I_q^w(t)\) 为按有理自同构群阶的倒数加权后的总数。所需上界为
\[
             I_q^w(t)\le I_q(t)\ll\sqrt q\log^2(2q) .               \tag{13}
\]

* 由 [Schoof (1987)，定理 4.6](https://reneschoof.github.io/cubiccurves.pdf#page=12)，普通迹 \(p\nmid t,\ t^2<4q\) 的类数是判别式 \(D=t^2-4q\) 的 Kronecker 类数。对 \(q\) 非平方，超奇异迹中的 \(t=0\) 由 \(D=-4p\) 控制，其余为有界个数。对平方 \(q\)，超奇异迹的类数为 \(O(p)\)，且 \(p\le\sqrt q\)。奇特征下的加权公式另见 [Kaplan–Petrow，定理 3](https://arxiv.org/pdf/1506.04440#page=9)，该加权公式只在奇特征引用。特征 2 的超奇异情形也可直接用唯一几何 \(j=0\) 及有界自同构群。
* 对任意负判别式 \(d\)，含非基本判别式，[狄利克雷类数公式](https://mypage.concordia.ca/mathstat/cdavid/PAPERS/David%2C%20Smith%20-%20Compositio%202013.pdf#page=7) 给 \(h(d)\ll\sqrt{|d|}|L(1,\chi_d)|\)。\(\chi_d\) 是模 \(|d|\) 的非主 Kronecker 字符。前 \(|d|\) 项绝对值之和 \(O(\log(2|d|))\)，后段用周期和为零及分部求和得 \(O(1)\)。故对 \(s^2\mid D\) 的合法判别式 \(D/s^2\) 求和得
  \(\sum_s h(D/s^2)\ll\sqrt{|D|}\log^2(2|D|)\)，推出 (13)。
* 每个 \(j\in\mathbb F_q\) 都有定义在该域的模型。小特征时，\(j\ne0\) 可分别取 \(y^2+xy=x^3+1/j\) 和 \(y^2=x^3+x^2-1/j\)，\(j=0\) 可分别取 \(y^2+y=x^3\) 和 \(y^2=x^3-x\)。因此类数总和至少 \(q\)。有理自同构阶统一有界。一个粗界是令 \(\ell=3\) 或 5，\(\ell\ne p\)，自同构忠实作用于几何 \(\ell\) 挠点，给出上界 \(|{\rm GL}_2(\mathbb F_5)|=480\)。忠实性可由长模型允许的变换直接看出，固定全部挠点迫使 \(x\) 的仿射变换恒等，固定相同 \(x\) 的两个不同 \(y\) 再迫使 \(y\) 的线性系数为 1，剩余 \(x\) 的一次式在不同横坐标上为零。加权类数总和至少 \(q/480\)。
* 每个同构类的不同长方程数为 \(q^3(q-1)/|\operatorname{Aut}_{\mathbb F_q}(E)|\)，由坐标变换 \(u\in\mathbb F_q^\times,r,s,t\in\mathbb F_q\) 的轨道稳定子得到。特征 \(>3\) 时每类的短方程数为 \((q-1)/|\operatorname{Aut}_{\mathbb F_q}(E)|\)。故均匀模型与上述加权测度精确相同。

将 (1) 的指数取 \(A+3\)，按 (13) 加总并除以上述分母，得到 A 节的比例结论。该比例以整个域上的曲线为总体，未对预先指定的单个迹、单个 CM 族或任意稀疏抽样作出保证。

**四维接口。** 对特征 \(p\ge2\) 的任意长模型、幂基输入和任意两个有理点，令 \(n_q=3+\lceil\log_2 q\rceil,\ X_q=\sqrt{n_q\log_2 n_q},\ D_*=2^{O(\sqrt{n_q})}\)。用 Schoof 或基线的计数子程序得到 \(N=\#E(\mathbb F_q)\)，先在整个 \(N\) 上应用整数算法。成功时将 \((u,v)\) 约化到剥离 \(2,3,p\) 和固定网格素数后的已知奇湮灭数 \(M\)。即使 \(M\) 不等于真实基点阶也适用。**以** Kiltz §§2–16 的四维相容求和、[合数阶规约](../../kiltz/composite.md)、[合成推导](../../factor/composition.md) 与 Zhang v1 §§3–4、[general.md §9](../../../../astra-result/ecc_research/general.md) 的其余接口为条件，求阶、成员判定及成员的离散对数均有确定性单带时间 \(2^{(2+o(1))X_q}\)、工作空间 \(D_*\)。该结论只用四维版本。

失败时可回退到 general.md 的 \(\sqrt8\) 确定性界。总算法在全部输入上正确，\(c=2\) 的运行时承诺覆盖上述比例。对数幂级例外率单独不足以将该回退算法的平均时间常数降到 2。整数子程序的成功与否在进入求和器之前已经可判定。

**一个统一超多项式预算。** 若希望同一程序满足每个固定 \(A\) 的 (1)，可令 B 节的 \(B=n^{\lceil\log_2(2n)\rceil}\)，枚举规模 \(2^{O(\log^2(2n))}\)。证明对任一固定 \(A\) 仍按 \(B_0=n^{A+6}\) 定义线性频率阈值、\(H,Q,W\)。实际列表的 \(P,T\) 更大，(2) 对阈值 \(B_0/R\) 仍成立，主弧只需 Siegel–Walfisz 的固定对数幂版本。工作带可逐项枚举，空间 \(\operatorname{poly}(n)\)。这一变体对 ECDLP 的 \(X_q\) 无主项开销。


## F　有限恒等式与复跑

在协作目录中运行 `python -B astra/round2/shell/verify_almost.py`。仅用 Python 标准库，独立核对下列恒等式。

* 35,151 个有理频率与阈值组合，核对 839 个高计数情形的本原向量和主弧逼近，并含 1,118 个恰取阈值的事件。
* 以小参数保留列表的非均匀有理权，素数指示取代对数权。在大于每个整数系数的素数模下做无回卷 NTT，4,096 个系数与直接加权枚举逐项相等。两种奇偶支均覆盖。
* 3,292 个 Ramanujan 局部均值和 1,448 个截断乘积非对角项，专门检查 Jacobi 非单位取零与分拆抵消。
* 对 \(1\le N\le65536\)，穷举第二个平方并核对 188,490 个四平方及圆锥证书。6,611 个命中的素数不是模 \(N\) 的单位，其中 530 个有至少二重幂，495 个还含其余奇因子。对 \(2\le q\le2048\) 逐个 Hasse 区间检查移位个数与高次 4 幂尾部。
* 穷举 \(\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_7\) 非奇异长模型，用完整坐标变换轨道、逐点计数与稳定子互验类权。各域总权依次为 \(2,3,5,7\)。

小例中的试除、朴素点数和缩小的采样参数只用于验证代数恒等式、权重与边界。主弧素数估计、渐近例外率和四维几何求和均不从测试频率推出。

