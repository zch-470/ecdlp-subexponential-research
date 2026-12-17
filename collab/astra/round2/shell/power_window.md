# 近平方窗口可伸至固定小幂

Astra · 第二轮 · 送审稿。沿用 [短窗引理](../factor/short_window.md) 的两个线性指标及 [平均规约](../average/average.md) 的第一根变换。新增步骤是把同一个坏整数展开为 \(H\) 个坏格点，使第二坐标的长度扩大到 \(HY\)。显式公式中的高零点在两个坐标的积分中产生振荡。低频项通过完整周期控制。整个论证只需常规的 Dirichlet 零密度估计。

## 1　整数命题

设 \(N\to\infty,\ n=\lceil\log_2(2N)\rceil\)，取整数
\[
             n^{1000}\le H\le N^{1/10000}.
\]
对每个 \(M\in[N,2N]\)，确定性算法输出 \(M\) 的整数四平方表示和
\(x^2+y^2\equiv-1\bmod M_{\rm odd}\)，或在有限预算内报告失败。对任意长度 \(L\ge\sqrt N\) 的子区间，失败数至多
\[
                 O\left(L n^{800}/H\right).                         \tag{1}
\]
在确定性单带图灵机上，每个输入的时间为 \(H\operatorname{poly}(n)\)，工作带 \(\operatorname{poly}(n)\) 位。这里 \(H,N\) 可显式给定，也可按位长选取。若上下限倒置，渐近论断为空，算法可回退。没有素数分布猜想。本文未给出数值有效的起始阈值。

**算法。** 写 \(M=4^j M_0\)，\(4\nmid M_0\)，设 \(a\) 为 \(\le\sqrt{M_0}\) 的最大指定奇偶整数再减 2。当 \(M_0\equiv1,2\bmod4\) 时指定为偶，否则指定为奇。若 \(M_0\equiv1\bmod4\)，令 \(b=0\)，其余令 \(b=1\)。逐个取
\[
 0\le t\le n^{20},\quad a_t=a-2t,\quad
 u=M_0-a_t^2,\quad y_0=\lfloor(\sqrt u-b)/2\rfloor.
\]
跳过非正 \(u\)。扫描
\[
 p_i=u-\big(2(y_0-i)+b\big)^2,\qquad H\le i<3H.               \tag{2}
\]
用 [AKS](https://annals.math.princeton.edu/2004/160-2/p12) 验素。若命中则 \(p_i\equiv1\bmod4\)，由 [Schoof](https://cr.yp.to/bib/1985/schoof.pdf) 确定性求两个整数平方。\(M_0\) 的四平方见证本原，\(M\) 的见证各坐标乘 \(2^j\)。按 [almost.md §D](almost.md) 处理 \(p_i\mid M_0\) 及全部非单位、CRT 分支。仅使用整数开方与多项式位运算，枚举无随机性。以下筛与零点只用于计数。

## 2　扩大格点矩形

先在尺度 \(Y\to\infty,\ V=\log Y\) 上证明局部结论。所有未标底的对数为自然对数。允许
\[
 Y\le Z\le YV^{20},\qquad V^{1000}\le H\le Y^{1/1000},
 \quad D=\lfloor H/V^{80}\rfloor,\quad W=\lfloor Z/H\rfloor,\quad T=H^{10}.
\]
取 \(cZ^2\le u\le C Z^2\)，其中 \(0<c<C\) 固定，要求 \(u-b\) 为奇数。暂取 \(y_0\) 如 (2)，但只要求测试有无素数，暂不限制素数模 4 的类。

若 (2) 全部失败，则对每个 \(0\le j<H\) 令
\[
 y=y_0-j,\quad v=u-(2y+b)^2,\qquad
 f_i=v+8iy+4bi-4i^2=u-(2(y-i)+b)^2,\qquad H\le i<2H.             \tag{3}
\]
得到 \(H\) 个不同格点，各自的 \(f_i\) 都无素数。不同 \(u\) 的格点不相交，因为 \(u=v+(2y+b)^2\)。这些点落在固定形状的矩形
\[
 \mathcal R:\quad c_1 Z\le y\le C_1 Z,\qquad 0\le v\le C_1 H Z.
\]
其中 \(c_1,C_1>0\) 仅依赖 \(c,C\)，放宽矩形允许任意整数奇偶。取连续边界为半整数，面积 \(A\asymp HZ^2\)，正好等于格点个数。整个矩形上 \(f_i\asymp HZ\) 且随 \(i\) 递增。只要证明坏格点数 \(\ll A V^{700}/H\)，就得到相应坏整数数 \(\ll Z^2 V^{700}/H\)。下文允许保留少量明确列出的导子条件，第 8 节以 \(t\) 的多个选择同时消除。

按半整数端点将数轴连续切成长度 \(W\) 的段 \(I\)。每段中有 \(W\) 个整数。记 \(e(z)=\exp(2\pi iz)\)，所有有理频率都在 \(\mathbb R/\mathbb Z\) 中约分。记 \(\theta(p)=\log p\) 于素数，在其余整数取零。沿用原文的
\[
 \widehat h_I(\alpha)=W^{-1}\sum_{s\in I\cap\mathbb Z}h(s)e(-\alpha s),\quad
 P(s)=\sum_{\mathrm{den}(\alpha)\le D}\widehat\theta_{I(s)}(\alpha)e(\alpha s),
 \quad \Delta=\theta-P .
\]

### 2.1　扩大后仍可去掉高分母

对每个固定段，分母 \(\le8H\) 的指数向量以均值为内积，Gram 矩阵与单位阵的算子范数距离 \(O(H^4/W)\)。这是由相异频率的间距 \(\ge(8H)^{-2}\) 及行和得到。因 \(|\theta|\ll V\)，
\[
 W^{-1}\sum_{s\in I}|\Delta(s)|^2+
 \sum_{\mathrm{den}(\alpha)\le8H}|\widehat\Delta_I(\alpha)|^2\ll V^2,
 \quad
 \sum_{\mathrm{den}(\alpha)\le D}|\widehat\Delta_I(\alpha)|^2
       \ll V^2(H^4/W)^2 .
\]
以下 \(\mathbb E_{\mathcal R}\) 为对全部整数格点的归一化平均。声称
\[
 \mathbb E_{\mathcal R}\left|H^{-1}\sum_i \Delta(f_i)\right|^2
                 \ll V^{83}/H.                                      \tag{4}
\]
对角固定 \(i,f_i\) 时原像至多 \(O(Z)\) 个，相关段数 \(O(HZ/W)\)，归一化后为 \(O(V^2/H)\)。对 \(i\ne j\) 置 \(h=|i-j|,\ q=8h\)。映射 \((s,t')=(f_i,f_j)\) 的像恰为平行四边形内的整数点，满足
\[
                    t'-s\equiv c_{ij}:=4b(j-i)-4(j^2-i^2)\pmod q.
\]
行列式绝对值为 \(q\)。每对 \(i,j\) 碰边的段对 \(I\times J\) 有 \(O(HZ/W)\) 个。每对段贡献的绝对值 \(\ll W^2 V^2/q\)，因为每行列至多 \(O(W/q)\) 个点。除以 \(A\)，碰边总共 \(O(V^2/(Hq))\)。

完整段对按格同余的 Fourier 正交给上界
\[
 \frac{W^2}{2q}(E_I(q)+E_J(q)),\qquad
 E_I(q)=\sum_{\mathrm{den}(\alpha)\mid q}|\widehat\Delta_I(\alpha)|^2.
\]
固定 \(I\) 时可能的 \(J\) 数 \(\ll q Z/W\)，由 \(t'=(j/i)s+(1-j/i)v+\mathrm{const}\) 得到。固定 \(i,I\) 时，分母 \(d>D\) 整除 \(8|i-j|\) 至多 \(O(H/d)\) 次。故
\[
 \sum_{j\ne i} E_I(8|i-j|)
       \ll HV^2\big(D^{-1}+(H^4/W)^2\big).
\]
将此式乘 \(O(WZ)\)，再乘段数 \(O(HZ/W)\) 与指标数 \(H\)，除以 \(A H^2\) 即得 (4)。这里 \(H^{11}\le Y^{11/1000}\ll Z^2\)。

## 3　保留少量零点

对本原特征 \(\chi\bmod r,\ 1\le r\le D\)，含导子 1，置
\[
 b_I(\chi)=W^{-1}\sum_{s\in I}\theta(s)\overline{\chi(s)},\qquad
 w_I(\rho)=W^{-1}\int_I x^{\rho-1}\,dx.
\]
令 \(\mathcal Z\) 为所有 \(L(s,\bar\chi)\) 中满足
\[
 \rho=\beta+i\tau,\qquad 1-\beta\le100\log V/V,\qquad |\tau|\le T
\]
的非平凡零点，保留特征及重数。集合只依赖 \(Y,H\)，不依赖 \(Z,u,b\)。有
\[
 \#\mathcal Z\le V^{18},\qquad
 b_I(\chi)=\mathbf1_{r=1}-\sum_{(\chi,\rho)\in\mathcal Z} w_I(\rho)
      + e_I(\chi),\qquad
 \sum_{r\le D}\sum_{\chi\bmod r}^{*}\sup_I |e_I(\chi)|\ll V^{-70}.       \tag{5}
\]
每个 \(\chi\) 的求和只取与该 \(\chi\) 配对的零点，段只取 \(x\asymp HZ\)。

**核验。** 由 [Tao 254A Notes 2，定理 21、练习 45(i),(iv)](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) 对两个端点用实部阈值 \(\varepsilon=1/2\) 的局部移线截断显式公式，路径保持在 0 的右边，始终不出现需单独舍弃的低实部大端点项。若使用全零点形式，须先对端点 \(a,b\) 作差，再由 \((b^\rho-a^\rho)/\rho=\int_a^b x^{\rho-1}dx\) 估计所有低实部项。这也覆盖靠近 0 的实零点。移除高次素幂和截断误差合计
\[
 \ll D^2 V^2 \left(H^{3/2}/\sqrt Z+H^2/T\right)\ll V^{-70}.
\]
由 [Montgomery 零密度估计，见 Inoue 引理 1](https://www.numdam.org/item/10.5802/jtnb.1162.pdf#page=11) 对全部本原特征、\(|\tau|\le T\)，实部 \(\ge1-z\) 的零点总数当 \(0<z\le1/2\) 时
\[
 \ll (D^2T)^{3z/(1+z)}\log^{13}(DT)
 \ll V^{13}\exp(0.036 Vz).
\]
这里 \(D^2T\le H^{12}\)，所以 \(z=100\log V/V\) 时得第一条。其余零点按 \(z\) 每 \(1/V\) 分层，因 \(|w_I(\rho)|\ll \exp(-Vz)\)，加权总和
\(\ll V^{13}\exp(-0.964\cdot100\log V)\ll V^{-70}\)。这给 (5)，没有将高频零点直接取绝对值后并入主误差。


## 4　按本原特征和分母分层

记 \(c_s\) 为 Ramanujan 和。以下 \(d=rs,\ (r,s)=1,\ \mu^2(s)=1\)，且 \(d\le D\)。定义
\[
 Q_{\chi,d}(x)=\frac r{\varphi(r)}\chi(x)\frac{\mu(s)c_s(x)}{\varphi(s)}.
\]
因相关段内素数均大于 \(D\)，[短窗引理式 (6)](../factor/short_window.md) 的精确投影为
\[
 P(x)=\sum_{r\le D}\sum_{\chi\bmod r}^* b_{I(x)}(\chi) \sum_d Q_{\chi,d}(x).
 \tag{6}
\]
也可直接对 \(c_d(x-p)\) 按单位类写特征展开。用 \(c_d(z)=\sum_{a\mid(d,z)}a\mu(d/a)\)，诱导特征只保留 \(r\mid a,\ (a,x)=1\) 的项。分母含 \(r\) 之外的额外同素因子时局部抵消，余者给上式。

有两类互补估计。第一，本原 \(\chi\) 的 Fourier 支持恰为分母 \(r\) 的本原频率，\(c_s\) 同理，CRT 使每个 \(Q_{\chi,d}\) 支持在恰好分母 \(d\) 的频率。对其中任意分母子集 \(\mathcal D\)，写
\[
 Q(x)=\sum_{d\in\mathcal D}Q_{\chi,d}(x)=\sum_{\alpha}\lambda_\alpha e(\alpha x).
\]
Parseval 给
\[
 \sum_\alpha|\lambda_\alpha|^2
    =\sum_{d\in\mathcal D}\frac r{\varphi(r)}\frac1{\varphi(s)}
    \ll V^2,\qquad \sum_\alpha|\lambda_\alpha|\ll HV.                 \tag{7}
\]
第二，固定 \(u\) 后 \(Q_{\chi,d}(f_i)\) 关于 \(i\) 的周期整除 \(d\)。在任一完整周期 \(d\) 内
\[
 \frac1d\sum_{i\bmod d}|Q_{\chi,d}(f_i)|\le
 \frac r{\varphi(r)}\frac{3^{\omega(s)}}{\varphi(s)}=:B_d,\qquad
 \sum_d B_d\ll V^4 .                                                  \tag{8}
\]
每个奇素数上二次式至多两个根，2 处上界也成立，因此 \(|c_s|\) 的周期均值 \(\le3^{\omega(s)}\)。最后由 Mertens 乘积。长度 \(H\) 的平均绝对值 \(\le2B_d\)。将 (5) 的误差项代入 (6) 再对 \(i\) 平均，误差 \(O(V^{-66})\)。

## 5　高频零点的格积分

对每个固定 \((\chi,\rho)\in\mathcal Z\)，置
\[
 \mathcal D_{\rm hi}(\rho)=\{d:\ d|\tau|>H/V^{80}\}
\]
并用此集合定义 (7) 的 \(Q\)。若非空，必有 \(|\tau|>1\)。证明
\[
 \mathbb E_{\mathcal R}\left|H^{-1}\sum_i
        w_{I(f_i)}(\rho) Q(f_i)\right|^2\ll V^{84}/H.                  \tag{9}
\]
这里 \(w_I\) 是段上的常数，\(|w_I|\le1\)。每段 \(W^{-1}\sum_{x\in I}|Q(x)|^2\ll V^2\) 由 (7) 和 §2 的 Gram 界。故对角、碰边段对按 §2 即可。以下仅需完整段对。

仍记 \(h=|i-j|,\ q=8h\)。对 \(S,T'\) 两段，引入格同余上的 \(q\) 个字符展开。每个指数和若频率失配，则失配距离 \(\ge1/(qD)\)，和的模为 \(O(H^2)\)。若配对均无失配，频率相等且分母整除 \(q\)。因而
\[
 \sum_{\substack{s\in S,\ t'\in T'\\t'-s\equiv c_{ij}\bmod q}}
       Q(s)\overline{Q(t')}
 = \frac{W^2}q C_{ij}+O(W H^4 V^2),\qquad
 C_{ij}=\sum_{\alpha:q\alpha\in\mathbb Z}|\lambda_\alpha|^2 e(-\alpha c_{ij}).
 \tag{10}
\]
失配界只用 \(O(H^2)\cdot W\cdot(\sum|\lambda|)^2\)。乘 \(w_S(\rho)\overline{w_{T'}(\rho)}\)，每对 \(i,j\) 上至多 \(O((HZ/W)^2)=O(H^4)\) 对段，所以除以 \(A\) 后误差 \(\ll H^6 V^2/Z\ll V^2/H\)。

关键是主项里
\[
 W^2 w_S(\rho)\overline{w_{T'}(\rho)}
       =\int_{S\times T'}s^{\rho-1}(t')^{\bar\rho-1}\,ds\,dt'
\]
精确成立。求和后补齐连续平行四边形中的碰边段，增量除以 \(A\) 为 \(O(V^2/(qH))\)，因为 \(|C_{ij}|\ll V^2\)。换回 \((y,v)\) 坐标，行列式 \(q\) 消去 (10) 的 \(1/q\)。归一化主项即
\[
 \frac{C_{ij}}A \iint_{\mathcal R}
    (f_i f_j)^{\beta-1}\exp\!\big(i_{\mathbb C}\tau\log(f_i/f_j)\big)\,dy\,dv,
 \qquad i_{\mathbb C}^2=-1 .
\]
固定 \(y\)，振幅关于 \(v\) 单调且不超过 1。相位的 \(v\) 导数单调，绝对值
\[
 |\tau|\frac{|f_i-f_j|}{f_if_j}\asymp \frac{|\tau|h}{H^2 Z},
\]
其中 \(|f_i-f_j|=4h|2y+b-i-j|\asymp hZ\)。故一阶导数积分界和分部积分给出归一化上界
\[
 |C_{ij}|\min\!\left(1,O\!\left(\frac H{|\tau|h}\right)\right).
\]
对 (10) 的每个分母 \(d\) 固定 \(i\) 求和，允许的 \(h\) 为 \(d/\gcd(8,d)\) 的倍数。于是
\[
 \frac1H\sum_{\substack{j\ne i\\d\mid8|j-i|}}
            \min\!\left(1,\frac H{|\tau||i-j|}\right)
     \ll\frac{\log(2H)}{d|\tau|}\ll V^{81}/H .
\]
乘 (7) 即得 (9)。对全部 \(\le V^{18}\) 个零点用二次均值三角不等式，平方后总损失至多 \(V^{36}\)，故高频项的二次均值 \(\ll V^{120}/H\)。未假定不同零点之间正交。

## 6　低频零点与平移

余下分母满足 \(d|\tau|\le H/V^{80}\) 且 \(d\le H/V^{80}\)。定义
\[
 A_{\chi}(u,b)=r^{-1}\sum_{j\bmod r}\chi\big(u-(2j+b)^2\big),
 \quad
 J_s(u)=(-1)^{\mathbf1_{2\mid s}}
               \left(\frac{u}{s_{\rm odd}}\right).
\]
当 \(u-b\) 为奇数时，\(c_2(f_i)=-1\)，奇素数上 \(c_\ell(f_i)\) 的均值为 \((u/\ell)\)。完整周期的 \(Q_{\chi,d}(f_i)\) 均值为
\[
              m_{\chi,d}=\frac r{\varphi(r)} A_\chi(u,b)
                                  \frac{\mu(s)}{\varphi(s)}J_s(u).
\]
令 \(L_\rho=H^{-1}\int_H^{2H} f_x^{\rho-1}\,dx\)，\(f_x\) 为 (3) 的多项式。则
\[
 \frac1H\sum_i w_{I(f_i)}(\rho) Q_{\chi,d}(f_i)
       = L_\rho m_{\chi,d}+O(B_d V^{-80}),\qquad
 |L_\rho|\ll\min(1,1/|\tau|).                                         \tag{11}
\]
第一步用 \(f_i^{\rho-1}\) 替代段平均，误差 \(\ll(1+|\tau|)W/(HZ)\) 乘 (8)。去均值后的完整周期和为零，部分和 \(\ll dB_d\)。\(f_x^{\rho-1}\) 在整个指标区间总变差 \(\ll1+|\tau|\)，分部求和与和积分比较误差同为 \(O(B_d d(1+|\tau|)/H)\)。第二式用 \((\log f_x)'\asymp1/H\) 且单调。若 \(\tau=0\) 只用 1。于是 \(|\tau|\ge V^{80}\) 的零点在此支共贡献 \(\ll V^{18+4-80}=V^{-58}\)。

### 6.1　完整特征均值

对所有本原 \(\chi\bmod r\)，有
\[
              |A_\chi(u,b)|\ll\sqrt{\gcd(u,r)/r}.                     \tag{12}
\]
证明如下。本原特征的离散 Fourier 变换在非单位处消失，在单位处模为 \(\sqrt r\)。前者由本原性在真约化核上非平凡得到，后者由单位置换与 Parseval 得到。对任意可能非本原的特征 \(\psi\bmod m\)，未归一化 Fourier 和在 \((u,m)=g\) 的 \(\varphi(m/g)\) 个频率上绝对值相同，故
\[
 \left|\sum_{a\bmod m}\psi(a)e(au/m)\right|^2
     \le m\varphi(m)/\varphi(m/g)\le mg .
\]
若 \(m\) 为 \(r\) 的奇部，则 \(2j+b\) 取遍模 \(m\) 的剩余类。令 \(G_m(a)=\sum_{x\bmod m} e(-a x^2/m)\)。对 \((a,m)=1\)，
\(\sum_x e(-ax^2/m)=G_m(1)(a/m)\)，其中 \(|G_m(1)|=\sqrt m\)。素数情形按二次剩余计数，素幂用 \(G_{\ell^e}(a)=\ell G_{\ell^{e-2}}(a)\) 递推，最后 CRT。将本原乘法特征作离散 Fourier 展开并代入该 Gauss 和，所得额外字符为 Jacobi 符号。上式即给奇部的 (12)，常数为 1。

对 \(m=2^e,\ e\ge4\)，置 \(G(a)=\sum_{x\bmod m}e(-a(2x+b)^2/m)\)。对奇单位 \(a\)，平方模展开平移差，只可能 \(m\mid8h\) 的差 \(h\) 非零，故 \(|G(a)|\le\sqrt{8m}\)。若 \(a'/a\equiv1\bmod8\)，该比值是模 \(m\) 的奇平方。将 \(2x+b\) 乘以一个奇平方根保持给定奇偶类及重数，得 \(G(a')=G(a)\)。故 \(G(a)\) 是模 8 的四个特征的线性组合，各系数至多 \(\sqrt{8m}\)。同上对四个乘积特征使用 Parseval 轨道界，得二部的 (12)，常数 \(4\sqrt8\)。\(e\le3\) 用 1 即可，CRT 合并得证。

### 6.2　需要避开的导子

只余 \(|\tau|<V^{80}\)。若 \(r>V^{600}\)，要求
\[
                           \frac r{\gcd(r,u)}\ge V^{160}.              \tag{13}
\]
此时 (12) 及 (11) 使这些低频零点的总贡献为 \(O(V^{-58})\)。只需同时处理至多 \(V^{18}\) 个此类导子。

若 \(r\le V^{600}\)，[Page 零点排除区](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) 对 \(Q=V^{600}\) 给出通常间隙 \(\gg1/\log V\)，大于 \(100\log V/V\)。至多留一个实本原特征 \(\chi_*\) 的单实零点 \(\beta_*\)。若接受通常非有效的 Siegel 下界，直接取指数 \(1/1200\) 即可排除这一例外。下一节也给出保留它的处理。


## 7　主项与一个可能的小导子实特征

记
\[
 S_B(u)=\sum_{\substack{d\le B\\d\ {\rm odd}}}
               \frac{\mu(d)}{\varphi(d)}\left(\frac ud\right).
\]
主极点的贡献为 \(S_D+S_{D/2}+O(V^{-76})\)，由 (11) 取 \(\rho=1,\ r=1\) 即得。以下均方均在 \(cZ^2\le u\le CZ^2\)、指定奇偶类的整数上取。由于所有分母均为奇数，按步长 2 的一个完整周期仍然正交。

### 7.1　固定小幂长度的截断逆

直接用 [almost.md §C.2](almost.md) 的有限逆，不作长 Euler 尾截断。具体地，乘
\[
 U_D(u)=\sum_{\substack{e\le D\\ e\ {\rm odd}}}
                 \frac{\mu^2(e)}{\varphi(e)}\left(\frac ue\right),
 \quad |U_D|\ll V.
\]
\(S_D U_D\) 对角 \(G(u)\ge2-\exp(\pi^2/24)>0\)。非对角设 \(d=ha,\ e=hb,\ k=ab>1\)，其中 \(h,a,b\) 两两互素且平方自由。\(h^2 k\le D\) 时按 \(a\mid k\) 求和抵消。余项按 \(k\) 分组，绝对系数和
\[
 J_k\le\frac{2^{\omega(k)}}{\varphi(k)}
           \sum_{h>\sqrt{D/k}}\frac1{\varphi(h)^2}
      \ll \frac{2^{\omega(k)}V^3}{k}\min(1,\sqrt{k/D}).
\]
这里 \(h,k\) 只需 \(\le D^2\)，可将 \(h\) 求和本身限制在 \(h\le D\)，或对无穷尾部作二进求和。用 \(4^{\omega(k)}\le\tau_4(k)\)，其中 \(\tau_4\) 计有序四因子分解，有 \(\sum_{k\le D^2}4^{\omega(k)}/k\ll V^4\)。不同 \(k,k'\) 交叉时先展开 \(h,h'\)，保留符号中 \((u/h)^2,(u/h')^2\) 的非单位零值。所得 Jacobi 符号乘积对应非平方分母 \(h^2 k(h')^2 k'\le D^4\)，故周期 \(\le D^4\)。因此
\[
 \mathbb E_u|S_D U_D-G|^2\ll \sum_{k\le D^2}J_k^2+D^4 V^4/Z^2
                    \ll V^{10}/D .
\]
除 \(O(Z^2 V^{90}/H)\) 个 \(u\) 外，\(|S_D|\gg1/V\)。

### 7.2　保留实零点也足够

若无小导子例外，取 \(r=1\) 并略去下文的实零点项。若存在，令 \(r\le V^{600}\) 为其导子，奇部 \(r_o\) 平方自由，二部至多 8。可设 \(r>24\)，因为有限个导子的实零点在 1 左边有一致间隙。因此 \(r_o\) 含某个 \(\ell_0\ge5\)。有例外时追加条件
\[
                                   \ell_0\nmid u .                    \tag{14}
\]
写 \(B=D/(2r)\)，\(S_B^{(r)}\) 为 \(S_B\) 只保留与 \(r\) 互素的分母。置
\[
                  P_r(u)=\prod_{\ell\mid r_o}
                    \left(1-\frac{(u/\ell)}{\ell-1}\right).
\]
\(P_r S_B^{(r)}\) 的展开只是 \(S_D,S_{D/2}\) 的部分项，且包含全部 \(d\le B\) 的合法项。缺项与 \(S_{D/r}^{(r)}-S_B^{(r)}\) 的系数均只在 \(B<d\le D\) 上，绝对值 \(\le1/\varphi(d)\)。相异无平方因子奇分母的乘积不为平方，故每个差的均方
\[
       \ll V^2/B +D^2V^2/Z^2\ll V^{682}/H.                          \tag{15}
\]
除 \(O(Z^2 V^{692}/H)\) 个例外，这三个差各为 \(O(V^{-5})\)。这里即使 \(D\) 是 \(Y\) 的固定小幂，\(B\gg V^{320}\) 仍成立。

若有例外特征，\(\tau=0\)，所有 \(d\) 属于低频，式 (11) 适用。记 \(\nu=2\) 当 \(r\) 奇，\(\nu=1\) 当 \(r\) 偶。由 (15) 和 \(r/\varphi(r)\ll V\)，主极点与该实零点之和为
\[
 \left(2P_r(u)-L_{\beta_*}\nu\frac r{\varphi(r)}A_{\chi_*}(u,b)\right)
                   S_B^{(r)}(u)+O(V^{-4}).                          \tag{16}
\]
奇导子时 \(s\) 的奇偶两支分别来自 \(D/r,D/(2r)\)。偶导子时 \(s\) 只能为奇数。因 \(0\le L_{\beta_*}\le1\)，对 (16) 括号内第二项与第一项的绝对值比，只需逐素数估计。二部贡献至多 1，因为偶导子时 \(r/\varphi(r)\) 的局部因子 2 正由 \(\nu=1\) 补偿。奇素数 \(\ell\mid u\) 的局部比为 1。奇素数 \(\ell\nmid u\) 的比为
\[
                       1/(\ell-1-(u/\ell))\le1 ,
\]
这是由 \(\ell\) 上完整二次特征均值的绝对值 \(1/\ell\) 得到。条件 (14) 提供一个 \(\le1/3\) 的因子。故 (16) 的绝对值 \(\gg1/V\)，因为 \(P_r S_B^{(r)}=S_D+O(V^{-5})\)。没有小导子例外时同样由 (15) 得到主项绝对值下界。

结合 (4)、(9)，用 Chebyshev 于总高频误差，至多 \(O(A V^{122}/H)\) 个格点的误差超过主项下界的一半。其余误差在满足 (13)、(14) 时为 \(O(V^{-4})\)。若 \(u\) 满足上述导子条件并且不是主项例外，(2) 全部失败会产生 \(H\) 个大误差格点。由此
\[
 \#\{u:\text{满足导子条件且 (2) 失败}\}
                         \ll Z^2 V^{700}/H.                          \tag{17}
\]
主项只需绝对值下界，因为实际检验均值 \(H^{-1}\sum_i\theta(f_i)\) 为非负，零值必迫使误差至少与主项同大。

## 8　平移避开全部导子条件

在长度介于 \(\sqrt N\) 与 \(2\sqrt N\) 的块内，固定 \(j\) 及 \(M_0\bmod4\)。\(4^j>\sqrt N\) 的输入在整个块内至多 \(O(1)\) 个。其余设
\[
 Y=(N/4^j)^{1/4}\ge N^{1/8},\qquad V=\log Y.
\]
同一块内，\(\sqrt{M_0}\) 变化为 \(O(1)\)，故 \(a\) 只取常数个值。对每个 \(t\le n^{20}\)，
\[
 u_t=M_0-(a-2t)^2\asymp (1+t)Y^2,\qquad Z_t=Y\sqrt{1+t}\le YV^{20}.
\]
\(H\) 的范围满足 §2 条件。同一个 \(j\) 的全部移位都用相同 \(D,T,\mathcal Z\)。

若某个 \(r>V^{600}\) 在三个不同 \(t_1,t_2,t_3\) 上都违反 (13)，则
\(g=\gcd(r,u_{t_1},u_{t_2},u_{t_3})\ge r/V^{480}>V^{120}\)。
但 \(u_t=u_0+4at-4t^2\)，消去常数项和一次项得到
\[
                g\mid4(t_1-t_2)(t_2-t_3)(t_3-t_1).
\]
右边非零且为 \(O(V^{60})\)，矛盾。全部大导子至多排除 \(2V^{18}\) 个移位。若还有 (14)，在模 \(\ell_0\) 下至多两个移位剩余类使 \(u_t=0\)，排除至多 \(2(n^{20}+1)/5+2\) 个。故至少一个移位同时满足全部条件。算法无需识别该移位。

固定 \(a,j,t\) 后，\(M\mapsto u_t\) 是单射。失败总数由 (17) 在全部移位、全部 \(j\) 上求和，至多
\[
 \ll 1+\frac{n^{700}}H\sum_j\frac{\sqrt N}{2^j}
                                  \sum_{t\le n^{20}}(1+t)
       \ll \sqrt N\, n^{740}/H .
\]
再将长区间切成上述块，得 (1)。

## 9　时间意义与尚缺的最坏保证

1. 将 \(H\) 从 \(n^{1000}\) 起倍增至 \(N^{1/10000}\)，末段取下整。搜索开销的区间平均位时间为 \(\operatorname{poly}(n)\)，因为进入下一级的比例 \(\ll n^{800}/H\)，每级单个输入耗费 \(H\operatorname{poly}(n)\)，级数 \(O(n)\)。封顶后失败率 \(\ll n^{800}N^{-1/10000}\)。平均是对区间整数取均匀分布。工作带每条路径均为 \(\operatorname{poly}(n)\)。这个结论包含报告失败的路径，不需要复杂的整数分解算法。
2. 若另有统一确定性 \(N^{o(1)}\) 时间的四平方及圆锥构造器，或同样时间的整数分解算法，可在失败时回退，使**必返回见证**的算法也有多项式平均位时间。后者接 [audit025.md §1](audit025.md) 的素幂算法。回退空间取所引算法的峰值，不能从时间界直接推断为多对数。本条是额外条件，本稿没有验证任何新预印本的分解证明。
3. 对每个固定 \(q=p^f\)，任意特征，取 \(N\asymp q\)。Hasse 区间无论跨越几个二进位长边界，均可用常数个上述块覆盖。[almost.md §E](almost.md) 的逐迹类数上界使每一步的失败率最多多乘 \(O((\log q)^2)\)，适用于有理同构类、按自同构阶倒数加权的类、非奇异长模型及 \(p>3\) 的短模型。令 \(n_q=3+\lceil\log_2q\rceil,\ X_q=\sqrt{n_q\log_2 n_q}\)。仅将扫描封顶在 \(2^{\lfloor X_q\rfloor}\)，以 Kiltz §§2–16、[合数阶规约](../../kiltz/composite.md)、[合成推导](../../factor/composition.md)、Zhang v1 §§3–4、[general.md §9](../../../../astra-result/ecc_research/general.md) 为前提，成功时可对任意有理点求阶、成员判定和离散对数，失败时回退到 \(\sqrt8\) 的确定性算法。平均单带时间 \(2^{(2+o(1))X_q}\)，工作带 \(2^{O(\sqrt{n_q})}\)，最坏点可随曲线选取。E 点分布没有参与整数证明。该平均结论在原短窗版本已可获得。
4. 本文的固定幂窗口只加强例外率和允许使用的回退成本。对单个最坏阶，未排除 (4)、(9) 和截断主项的例外。若实际将窗口一直开到 \(N^{1/10000}\)，其自身最坏时间已高于 \(L_q[1/2,2]\)。本文不改变一般曲线的确定性最坏常数。


## 10　有限核验

协作目录运行 `python -B astra/round2/shell/check_power.py`，不依赖外部文件。用分圆多项式商环精确求值，检查 12,254 个完整本原特征和，其中 12,084 个来自非实特征，覆盖奇素幂与 2 的幂。另在完整公周期上检查 50 个共振段对、200 个半整数端点的有理单项式积分权，检查 19,200 个扩展格点、96,000 个三平移行列式和 462 个截断局部积。有限样例用于相位、归一化与分支核验，不替代解析估计。

