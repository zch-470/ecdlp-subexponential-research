# 三个近平方投影的 Fourier 估计

Astra · 第二轮 · 待对抗核验。目标是突破 [amplify.md §5](amplify.md) 中仅靠基数的二次放大限制。这里用的是素数扫描失败集合的具体结构。保留固定 \(H=L_X[1/2,a]\) 的情形。下面所有 \(H^{o(1)}\) 都对固定的 \(a>0\) 取极限。

## 1　命题和主要步骤

设 \(X\to\infty,\ n=\lceil\log_2(2X)\rceil,\ \log_2 H=(a+o(1))\sqrt{n\log_2 n}\)。取 \(H\) 为给定整数，或令 \(a\) 为固定正有理数并用整数上取整确定这样的预算。对 \(M\in[X,2X]\)，有一致确定性单带位算法，用 \(H^{1+o(1)}\) 时间、\(\operatorname{poly}(\log X)\) 工作位，输出整数四平方与奇部分上的二元圆锥，或报告失败。失败输入总数至多
\[
                             X H^{-3+o(1)} .                           \tag{1}
\]
这是整个二进区间上的定量命题。对于长度只有 \(\sqrt X\) 的区间，下面的三投影论证从第五个平方起才给出新的改善。无素数猜想，渐近常数可用无效的 Siegel 界。

算法沿用 [power_window.md §1](power_window.md) 的 \(M=4^j M_0\)、首根 \(a_0\)、奇偶 \(b\)、\(a_t=a_0-2t\)、\(u_t=M_0-a_t^2\) 和 \(H\le i<3H\) 的素数扫描，只把首根平移预算改成
\[
 0\le t\le J,\qquad
 J=2^{\left\lceil m/\sqrt{\max(1,\lfloor\log_2 m\rfloor)}\right\rceil},
 \quad m=\lceil\log_2(2H)\rceil .                                     \tag{2}
\]
\(J=H^{o(1)}\) 且支配 \(H^{C/\log\log H}\) 与 \((\log X)^C\) 的任意固定幂次成本。枚举只需对数位计数器、[AKS](https://annals.math.princeton.edu/2004/160-2/p12)、[Schoof](https://cr.yp.to/bib/1985/schoof.pdf) 及同一 CRT 分支。

设 \(X_0=X/4^j,\ Y=X_0^{1/4},\ V=\log Y\)。只需 \(4^j\le\sqrt X\)，因其余输入总数 \(O(\sqrt X)\)。于是 \(\log H\asymp\sqrt{V\log V}\)，\(V^{O(1)}=H^{o(1)}\)，\(H^{O(1)}=Y^{o(1)}\)。固定 \(M_0\bmod4\)。每个移位 \(t\) 的平方根尺度记作 \(Z=Y\sqrt{1+t}\)，\(u_t\asymp Z^2\)。下文的参数、需避开的导子列表对所有 \(t\) 相同。

**思路。** 在每个 \(u\asymp Z^2\) 的区间给扫描失败指标构造非负上界 \(G\)。不要求 \(G\) 逐点小，但要使它在所有实频率上的 Fourier 系数极接近另一个均方根 \(H^{-1+o(1)}\) 的函数 \(B\)。三投影满足一个非退化线性关系。将三处 \(G\) 依次换成 \(B\)，Plancherel 给 \(H^{-3+o(1)}\)。只估算 \(\#\mathrm{supp}(G)\) 的方法无法得到这一改进。

## 2　段投影与低频筛

用 [power_window.md §2](power_window.md) 的扩大矩形 \(\mathcal R\)。为免混淆，此处用 \(j\) 表示第二个扫描指标时与输入的 \(4\) 进赋值无关。置
\[
 u=(2y+b)^2+v,\quad
 f_i=u-(2(y-i)+b)^2=v+8iy+4bi-4i^2,\quad H\le i<2H .
\]
矩形边长分别为 \(\asymp Z,\asymp HZ\)，其上 \(f_i\asymp HZ\)。每个 \(u\) 至多有 \(O(H)\) 个格点原像，若扫描在 \(H\le i<3H\) 全失败，则至少有 \(H\) 个原像使所有 \(f_i\) 都非素数。这里 \(y=\lfloor(\sqrt u-b)/2\rfloor-j'\)，\(0\le j'<H\)。

取
\[
 D=\lfloor H/V^{80}\rfloor,\qquad Q=H^{900},\qquad
 W=\lfloor Z/H^{850}\rfloor,\qquad T=H^{5000}.
\]
沿用该文的段 \(I\)、\(\theta\)、\(\widehat h_I\)。令
\[
 P_R(x)=\sum_{\mathrm{den}(\lambda)\le R}
     \widehat\theta_{I(x)}(\lambda)e(\lambda x),\quad
 \Delta=\theta-P_Q,\qquad e(z)=\exp(2\pi iz).
\]
这里 \(P_D,P_Q\) 用**同一段长**。分母 \(r\le Q\) 的本原特征（含导子 1）记为 \(\chi\)，
\[
 b_I(\chi)=W^{-1}\sum_{x\in I}\theta(x)\overline{\chi(x)},\quad
 Q_{\chi,rs}(x)=\frac r{\varphi(r)}\chi(x)\frac{\mu(s)c_s(x)}{\varphi(s)},
 \qquad (s,r)=1,\quad \mu^2(s)=1 .
\]
\(c_s\) 是 Ramanujan 和。由 [短窗引理式 (6)](../factor/short_window.md)
\[
                     P_R(x)=\sum_{\chi} b_{I(x)}(\chi)
                              \sum_{rs\le R} Q_{\chi,rs}(x).           \tag{3}
\]

### 2.1　保留的本原特征

存在集合 \(\mathcal C\) 包含主特征且 \(|\mathcal C|\le V^{O(1)}\)，使
\[
                  \sum_{\chi\notin\mathcal C}\sup_I|b_I(\chi)|
                           \ll H^{-1000}.                            \tag{4}
\]
另外在全部本原特征中，除主极点与至多一个实例外 \((\chi_*,\beta_*)\) 外，全部误差按上述绝对和计算为 \(O(V^{-100})\)。例外若存在，设 \(r_*\) 为其导子，可取 \(r_*>V^{100}\)，其贡献为 \(-W^{-1}\int_I t^{\beta_*-1}dt\)。

逐项按 [power_window.md §3](power_window.md) 的 [Tao 254A Notes 2，定理 21、练习 45](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) 有界高度显式公式与 [Inoue 引理 1 所引 Montgomery 估计](https://www.numdam.org/item/10.5802/jtnb.1162.pdf#page=11)。截断高度 \(T\)，实部阈值 \(1/2\)，局部移线留在 0 右边。每个保留零点 \(\rho\) 的差分贡献是 \(W^{-1}\int_I t^{\rho-1}dt\)，绝对值 \(O(e^{-(1-\Re\rho)V})\)。两个端点误差和高次素幂总计
\[
 \ll Q^2 V^2\big(\sqrt{HZ}+HZ/T\big)/W\ll H^{-2000}.
\]
实部至少 \(1-z\) 的零点数 \(\ll V^{13}\exp(20400 z\log H)\)，对 \(0<z\le1/2\) 一致。保留有 \(z\le1500\log H/V\) 零点的本原特征，总数为 \(V^{O(1)}\)，因为 \((\log H)^2/V=O(\log V)\)。其余按 \(1/V\) 分层得 (4)。若只保留 Page 例外，其他零点的 \(z\gg1/\log H\)，同样分层即得 \(O(V^{-100})\)。由 [Page 与 Siegel，练习 54、定理 62](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) 对小导子取指数 \(1/400\) 可排除 \(r_*\le V^{100}\)。

### 2.2　低投影在失败点上的下界

要求 \(u-b\) 为奇数。若 \(r_*\) 存在，再要求
\[
                           r_*/\gcd(r_*,u)\ge V^{30}.                 \tag{5}
\]
对所有 \(u\asymp Z^2\)，除至多 \(O(Z^2H^{-7})\) 个外，满足上述条件时有
\[
                   \left|H^{-1}\sum_i P_D(f_i)\right|\gg V^{-1}     \tag{6}
\]
对矩形内相应所有 \(y,v\) 同时成立。事实上 [短窗引理 §5](../factor/short_window.md) 的完整周期与分部求和给出
\[
 H^{-1}\sum_i P_D(f_i)
   =S_D(u)+S_{D/2}(u)+O(V^{-6}),\quad
 S_L(u)=\sum_{\substack{d\le L\\d\ {\rm odd}}}
           \frac{\mu(d)}{\varphi(d)}\left(\frac ud\right).
\]
本原实特征在奇导子处的周期均值由 (5) 得绝对值 \(O(V^{-30})\)，二部有界，\(D/H\le V^{-80}\)。周期论证只用 \(f_i\) 随 \(i\) 单调，不使用 \(v\ll Z\)。

这里将原 Euler 积尾估计提高到 16 次矩。对 \(L=D,D/2\) 的有限积 \(\prod_{2<p\le L}(1-(u/p)/(p-1))\gg1/V\)，取 \(Z_0=Y^{1/64}\)。按 [短窗引理 §6](../factor/short_window.md) 的 Rankin 界，用 \(1/\log L\) 的幂，\(d>Z_0\) 的长尾绝对值为 \(o(V^{-20})\)。对 \(L<d\le Z_0\) 的短尾取 16 次矩。乘积非平方时，周期 \(\le Z_0^{16}\)，交叉误差 \(\ll V^{16} Z_0^{16}/Z^2\)。乘积为 \(m^2\) 时，\(m>L^8\)，系数绝对值和至多
\[
 V^{O(1)}\sum_{m>L^8}\frac{\tau_{16}(m^2)}{m^2}\ll H^{-8}V^{O(1)} .
\]
这里 \(\tau_j\) 计有序 \(j\) 因子分解。可用 \(\tau_{16}(m^2)\le\tau_{256}(m)\)，因为给每个素数的 \(2a\) 次方指定 16 个位置的重数后，可顺序配对为 \(a\) 个有序位置对；记录这些位置对的重数可恢复原指定。二进求和及 \(\sum_{m\le R}\tau_j(m)/m\ll_j(1+\log R)^j\) 即得。阈值 \(c/V\) 的 Markov 上界给出所需例外数。

## 3　构造坏集上界

对每个 \(\chi\in\mathcal C\) 另要求
\[
                                \gcd(u,r)\le J.                      \tag{7}
\]
取掩码 \(M_\chi(u)=\mathbf1_{(u,r)\le J}\)。记
\[
 A_{\chi,u}(z)=\sum_{D<rs\le Q} Q_{\chi,rs}\big(u-(2z+b)^2\big),
 \quad
 w_i(y,v;\chi)=b_{I(f_i)}(\chi).
\]
记 \(\mathcal R(u)\) 为矩形内 \(v+(2y+b)^2=u\) 的格点集合。考虑非负函数
\[
 \begin{aligned}
 G_\Delta(u)&=\frac1H\sum_{\mathcal R(u)}
                   \left|\frac1H\sum_i\Delta(f_i)\right|^2,\\
 G_\chi(u)&=\frac{M_\chi(u)}H\sum_{\mathcal R(u)}
            \left|\frac1H\sum_i w_i(y,v;\chi)A_{\chi,u}(y-i)\right|^2 .
 \end{aligned}                                                       \tag{8}
\]
若 \(u\) 扫描失败、满足 (5)、(7) 且不在 §2.2 的例外中，则
\[
                 1\le V^{O(1)}(G_\Delta(u)+\sum_\chi G_\chi(u)).
 \tag{9}
\]
这是由 (6)、\(H\) 个全失败的格点和 Cauchy 得到。未保留特征的总贡献即使按点值 \(|Q_{\chi,rs}|\le r/\varphi(r)\ll V\) 估计也只有 \(O(VQH^{-1000})\)。

定义归一化 \(\widehat F(\alpha)=Z^{-2}\sum_u F(u)e(\alpha u)\)，
\(\|F\|_p=(Z^{-2}\sum_u |F(u)|^p)^{1/p}\)。各函数支持在长 \(O(Z^2)\) 的范围内。对 (8) 中**每个** \(G\)，下面构造 \(B\) 满足
\[
 \|G\|_2\le H^{o(1)},\qquad \|B\|_2\le H^{-1+o(1)},\qquad
          \sup_{\alpha\in\mathbb R}|\widehat G(\alpha)-\widehat B(\alpha)|
               \le H^{-50}.                                       \tag{10}
\]
第一项可直接验证。由 \(|c_s(x)|\le\sum_{d\mid(s,x)}d\)，
\[
       \sum_{s\le Q}\frac{|c_s(x)|}{\varphi(s)}
             \ll V^2\tau(x).
\]
因此 (3)–(4) 给 \(|\Delta(x)|\ll V^{O(1)}\tau(x)\)，\(w_i A_{\chi,u}(y-i)\) 同样成立，右侧取 \(x=f_i\)。对固定 \(i,f_i\) 至多 \(O(Z)\) 个原像，故矩形上四次均值为 \(V^{O(1)}\)，只需 \(\sum_{m\le R}\tau(m)^4\ll R(1+\log R)^{15}\)。由 \(\#\mathcal R(u)\ll H\) 及 Jensen 得第一项。


## 4　大分母残余只留下对角

对 \(G_\Delta\) 取
\[
                B_\Delta(u)=H^{-3}\sum_{\mathcal R(u)}
                                      \sum_i|\Delta(f_i)|^2 .
\]
由 §3 的四次均值界，\(\|B_\Delta\|_2\ll V^{O(1)}/H\)。只需对每个 \(i\ne j\) 证明
\[
 \left|\frac1{HZ^2}\sum_{\mathcal R}
     \Delta(f_i)\overline{\Delta(f_j)}e(\alpha u)\right|\ll H^{-80}     \tag{11}
\]
对 \(\alpha\) 一致。按 [power_window.md §2.1](power_window.md) 取 \(s=f_i,\ t'=f_j,\ q=8|i-j|\)，像为平行四边形内满足 \(t'-s\equiv c_{ij}\bmod q\) 的整数点。对长度 \(W\) 的段，分母 \(\le Q\) 的 Gram 界给
\[
 W^{-1}\sum_{x\in I}|\Delta(x)|^2\ll V^2,\qquad
 |\widehat\Delta_I(\lambda)|\ll V Q^4/W\quad(\operatorname{den}\lambda\le Q).
 \tag{12}
\]
第一条对长度 \(\ge W\) 的任意段同样成立，向两侧扩到完整段即可。

用边长 \(L\ge W\) 的整数方格铺平面。每个方格内按每行、列至多 \(O(L/q)\) 个合格点，绝对值和 \(\ll L^2 V^2/q\)。周长 \(O(HZ)\) 给碰边格归一化总贡献 \(O(V^2 L/(qZ))\)。完整格至多 \(O(q HZ^2/L^2)\) 个。下面分别选择 \(L\)。

### 4.1　主弧

若 \(\alpha=a/r+\beta\bmod1,\ r\le H^{650},\ |\beta|\le H^{650}/Z^2\)，用 \(L=W\)。每完整段对内 \(e(\beta u)\) 的变化 \(\ll H^{650} W/Z\ll H^{-200}\)，因为 \(y=(t'-s-c_{ij})/(8(j-i))\) 以及 \(u=s+(2(y-i)+b)^2\)。这里 \(c_{ij}=4b(j-i)-4(j^2-i^2)\) 取原整数。冻结该慢因子后，格同余指示乘 \(e(au/r)\) 是关于 \(s,t'\) 各自周期为 \(qr\) 的函数，在不合格点取零。两维有限 Fourier 展开至多 \((qr)^2\) 项，各系数模至多 1。两频率的分母均 \(\le qr\le Q\)，由 (12) 每完整段对贡献
\[
                 \ll (qr)^2 V^2 Q^8 .
\]
完整段对数、\(q,r,Q\) 都是 \(H^{O(1)}=Y^{o(1)}\)。归一化后远小于 \(H^{-80}\)。冻结及碰边误差也满足 (11)。

### 4.2　次弧

余下情形取 \(L=\lfloor Z/H^{120}\rfloor\)。每个完整方格内再按 \(s,t'\) 的模 \(q\) 剩余类展开格同余。有 \(q\) 个配对，各写作 \(s=s_0+q S,\ t'=t_0+q T'\)。在该格上 \(y=y_0\pm(T'-S)\)，故 \(e(\alpha u)\) 除单变量因子后恰为 \(e(-8\alpha S T')\)。每个变量长 \(R+O(1)\)，\(R=\lfloor L/q\rfloor\ge Z/H^{122}\)。

此双线性相位矩阵的算子范数 \(\ll R H^{-120}\)。证明如下。若有多于 \(R/H^{260}\) 个 \(1\le h\le R/4\) 满足 \(\|8\alpha h\|\le1/R\)，则各 \((h,k)\)、\(k\) 为最近整数，都与同一本原向量共线，因为任意行列式的绝对值 \(\le1/2\)。最大倍数至少 \(R/H^{260}\)。故 \(\alpha\) 落在分母 \(\le8H^{260}\)、误差 \(O(H^{260}/R^2)\le H^{650}/Z^2\) 的主弧，矛盾。把 \(|h|\le R+2\) 分为常数个长度 \(\le R/4\) 的区间，每个区间内落在同一长度 \(1/R\) 圆弧的 \(8\alpha h\) 至多 \(1+R/H^{260}\) 个，取差即知。双线性相位矩阵乘其伴随的行和由几何级数估计为
\[
  \ll\sum_{|h|\le R+2}\min(R,1/\|8\alpha h\|)
       \ll R^2 H^{-260}\log(2R).
\]
因 \(\log R=O(V)=H^{o(1)}\)，平方根给所需算子界。

按配对的 \(q\) 个余类用 Cauchy，两个单变量向量范数乘积的和 \(\ll LV^2\)。于是每个完整方格贡献 \(\ll L^2 V^2 H^{-120}/q\)。计入碰边格即得 (11)。至此 (10) 对残余成立。

## 5　结构项的独立剩余类比较

固定 \(\chi\)。令 \(z\) 按所有 \(rs\le Q\) 的公周期取均值，记作 \(\mathbb E_z\)。这是有限形式均值，算法不列举该周期。定义
\[
 B_\chi(u)=\frac{M_\chi(u)}H\sum_{\mathcal R(u)}
    \mathbb E_z\left|\frac1H\sum_i w_i(y,v;\chi)A_{\chi,u}(z-i)\right|^2 .
                                                                    \tag{13}
\]
这里仅替换 \(A\) 的自变量，保留 \(u,y,v,w_i\)。证明
\[
             \sup_\alpha|\widehat G_\chi-\widehat B_\chi|(\alpha)
                           \ll Y^{-1/12}.                           \tag{14}
\]

展开平方并固定 \(i,j,s,s'\)。掩码乘上两个对应周期项之积，减去其 \(z\) 均值，是 \((u,y)\) 的周期函数，周期整除 \(\ell=\operatorname{lcm}(rs,rs')\le Q^2\)，对每个 \(u\) 的 \(y\) 均值为零。故它是至多 \(\ell^2\) 个
\(e((a u+c y)/\ell)\) 的线性组合，其中 \(c\not\equiv0\bmod\ell\)。各系数绝对值 \(\ll V^2\)。全部展开项数在 \(H^{O(1)}=Y^{o(1)}\) 内。

将 \(\mathcal R\) 分为边长 \(L=\lfloor Y^{9/10}\rfloor\) 的完整小方格和边界。若方格与任何 \(f_i\) 的段边界相交也一并剔除。段边界为 \(H^{O(1)}\) 条直线，故剔除的比例 \(\ll Y^{-1/10+o(1)}\)，其上即使用 \(H^{O(1)}\) 的点值上界也无妨。每个保留方格中 \(w_i\) 均为常数。令 \(\xi=\alpha+a/\ell\bmod 1\) 取绝对值最小的代表。剩余相位为
\[
                   e\big(\xi v+\xi(2y+b)^2+c y/\ell\big).
\]
* 若 \(|\xi|\ge Y^{-4/5}\)，则 \(v\) 的几何级数均值 \(\ll Y^{-1/10}\)。
* 若 \(Y^{-8/5}\le|\xi|<Y^{-4/5}\)，对 \(y\) 用二阶导数估计，均值
  \(\ll|\xi|^{1/2}+|\xi|^{-1/2}/L\ll Y^{-1/10}\)。该二次式的简证是将相位导数离整数小于 \(\sqrt{|\xi|}\) 的部分直接计数，余下每段用单调一阶差分界。导数变化 \(O(L|\xi|)\)，段数 \(O(1+L|\xi|)\)，每段费用 \(O(|\xi|^{-1/2})\)。
* 若 \(|\xi|<Y^{-8/5}\)，则线性频率 \(c/\ell\) 离整数至少 \(1/\ell\)。二次部分的一阶差分 \(O(Y^{-3/5+o(1)})\)，不足以抵消。由单调一阶差分界，均值 \(O(\ell/L)\)。上述一阶差分界可写 \(e(P(j))=(e(P(j+1))-e(P(j)))/(e(P(j+1)-P(j))-1)\) 后分部求和，分母倒数在离整数至少 \(\eta\) 的单段上总变差 \(O(1/\eta)\)。

合并得 (14)。这一替换是 Fourier 意义的近似，不能据此逐点替换实际的扫描结果。


## 6　本原特征的完整四次矩

对每个 \(r\le Q\) 的本原特征 \(\chi\)、\(b=0,1\) 与频率 \(k\bmod r\)，写
\[
 C_{\chi,u}(k)=r^{-1}\sum_{z\bmod r}\chi(u-(2z+b)^2)e(kz/r).
\]
本节证明对所有 \(k\) 都有
\[
 \mathbb E_{u\bmod r}\mathbf1_{(u,r)\le J}\,
            |C_{\chi,u}(k)|^4 \ \le\ H^{o(1)} r^{-2}.                 \tag{15}
\]
特别需要处理合数和高次素幂。下文 \(e_q(z)=e(z/q)\)，\(q\) 只表示局部素幂。CRT 将未归一化的和分解成局部和，有理频率的局部部分可以任意。导子 1 显然。

### 6.1　局部 Fourier 展开

取 \(q=p^m\)。奇素数上变量 \(2z+b\) 可直接换元，略去单位复因子后考察
\[
            S(u;k)=\sum_{x\bmod q}\chi(u-x^2)e_q(kx).
\]
在 \(u\) 上作归一化 Fourier 展开，非单位频率消失。单位 \(a\) 上系数是
\[
 q^{-1}\sum_{t\bmod q}\chi(t)e_q(-at)\cdot
               \sum_{x\bmod q}e_q(-a x^2+kx).
\]
由 [power_window.md §6.1](power_window.md) 的本原 Fourier 模长及二次 Gauss 和，系数写成
\[
      c_0\,\psi(a)e_q(K/a),\qquad |c_0|=1,\quad
      \psi=\bar\chi(\cdot)(\cdot/q),\quad K=4^{-1}k^2\bmod q.           \tag{16}
\]
若 \(m\ge2\)，则 \(\psi\) 仍本原，因为额外的字符导子至多 \(p\)。

当 \(p=2,m\ge4\)，原来的未归一化和在 \(k\) 为奇数时为零，配对 \(z,z+q/2\) 即可。若 \(k=2l\)，则限制 \(x\equiv b\bmod2\) 并补偿两个原像，得到单位因子乘
\(S(u;l)+(-1)^b S(u;l+q/2)\)。在 \(S(u;k')\) 的 Fourier 展开中，奇 \(k'\) 的二次 Gauss 和同样由平移 \(q/2\) 消失。偶 \(k'\) 可配方，\(K=(k'/2)^2\bmod q\)。\(\sum_x e_q(-ax^2)\) 只依赖 \(a\bmod8\)，绝对值 \(\le\sqrt{2q}\)，由平方模平移差 \(q\mid2h\) 得到。分成四个模 8 特征后，每项仍有 (16) 的形状，\(\psi\) 本原，\(|c_0|\le\sqrt2\)。常数项数的四次矩可分别估计。\(2^m\le8\) 时直接用平凡界。

### 6.2　自相关的模内平均

对 (16) 中去掉 \(c_0\) 的系数，Parseval 将 \(S\) 的四次矩化为
\[
 \mathbb E_{u\bmod q}|S(u;k)|^4=\sum_{h\bmod q}|R_h|^2,\quad
 R_h=\sum_{a\bmod q}^{(a(a+h),q)=1}
       \psi\!\left(\frac a{a+h}\right)e_q\!\left(\frac{K h}{a(a+h)}\right).
 \tag{17}
\]
在 2 的幂上这条恒等式对每个归一化的 (16) 分项使用。\(h=0\) 至多贡献 \(q^2\)。其余写 \(g=(h,q),\ d=q/g,\ h=g h'\)，其中 \(h'\) 取模 \(d\) 全部单位。选任意单位提升并令 \(a=h'z\)。则
\[
 R_{gh'}=g\!\!\sum_{\substack{z\bmod d\\(z(z+g),p)=1}}
       \psi\!\left(\frac z{z+g}\right)
       e_d\!\left(\frac{K(h')^{-1}}{z(z+g)}\right).                  \tag{18}
\]
\(\psi\) 的参数仍按模 \(q\) 计算，因 \(gd=q\)，改变 \(z\) 的模 \(d\) 提升不影响比值。

若 \(p\nmid K\)，则 \(K/h'\) 跑过全部模 \(d\) 单位。增至所有频率并用 Parseval，有
\[
 \sum_{h'\bmod d}^{*}|R_{gh'}|^2\le
  g^2 d\,\#\{z,z'\bmod d:(z-z')(z+z'+g)=0\bmod d\}
 \le 2q^2\tau(d).
\]
最后一步把两个因子当作新坐标，纤维至多 2，且 \(\sum_{x\bmod d}(x,d)\le d\tau(d)\)。对 \(g\) 求和得 \(O(q^2\tau(q)^2)\)。

若 \(p\mid K\) 且 \(m\ge2\)，\(\psi\) 本原。当 \(d\ge p^2\) 时对 (18) 作 \(z\mapsto z+d/p\)。加法相位不变，乘法相位的比值来自
\[
 \frac{(z+d/p)/(z+d/p+g)}{z/(z+g)}
       \equiv1+\frac{q/p}{z(z+g)}\pmod q.
\]
它在每条长度 \(p\) 的轨道上恒定。因本原性，\(\psi\) 在阶 \(p\) 的子群 \(1+(q/p)\mathbb Z/q\) 非平凡，所列非恒等元的值也不等于 1，故整轨抵消。若 \(d=p\)，则 \(g=q/p,\ z/(z+g)=1-g/z\bmod q\)。\(z\) 跑过模 \(p\) 的单位时，\(\psi\) 值之和为 \(-1\)。故这部分对 (17) 贡献 \(\le p g^2\le q^2\)。

最后若 \(m=1,\ p\) 奇且 \(p\mid K\)，当 \(u\not\equiv0\bmod p\) 时直接用 [power_window.md 式 (12)](power_window.md) 的奇部常数 1，得 \(|S|\le\sqrt p\)。当 \(p\mid u\) 只用 \(p\)。这些素数的乘积在掩码 (7) 内至多 \(J\)，所以可将所有此类局部四次幂合计按其 \(\prod p^2\) 乘 \(J^2\) 逐点上界。此后去掉掩码，对其余局部项由 CRT 取独立均值。乘上 \(O(1)^{\omega(r)}\tau(r)^2 J^2=H^{o(1)}\) 并除 \(r^4\)，即得 (15)。

## 7　独立剩余类模型的二次均值

固定 \(\chi\bmod r\)。在 \(z\) 中考虑 \(A_{\chi,u}\) 的有限 Fourier 展开。对每个平方自由 \(d\) 与 \(r\) 互素，且 \(rd\le Q\)，对应频率唯一写作 \(k/r+a/d\bmod1\)，其中 \(k\bmod r\) 任意、\(a\bmod d\) 本原。具体地，在 (3) 中写 \(s=de\)，\(d\) 是 \(s\) 中保留非零局部频率的素数之积，\(e\) 是余下零频率部分。相应系数的绝对值至多
\[
 \frac r{\varphi(r)} |C_{\chi,u}(k)|
       \frac{2^{\omega(d)}}{\varphi(d)}
       |L_{rd}(u)|,\qquad
 L_m(u)=\sum_{\substack{D/m<e\le Q/m\\(e,m)=1}}
                  \frac{\mu(e)}{\varphi(e)}J_e(u).                  \tag{19}
\]
这里 \(J_e(u)=(-1)^{(u-b)\mathbf1_{2\mid e}}(u/e_{\rm odd})\) 对所有奇偶的 \(u\) 都定义。模奇素数 \(p\) 的 \(c_p(u-(2z+b)^2)=p\mathbf1_{(2z+b)^2=u}-1\)，非零频率系数绝对值 \(\le2\)，零频率为 Legendre 符号。模 2 时只有常数项。因此 (19) 中 \(L_m\) 是先取得完整零频系数之和，保留了符号抵消。\(r\) 处的频率可不本原，但对给定频率分解 \(k/r+a/d\) 唯一。傅里叶符号可以整体改取负号，因 (15) 对任意 \(k\) 一致。

在 §5 的每个长 \(Y^{9/10}\) 的完整小方格中，固定 \(y\)，令 \(v\) 在该段变化。则 \(u\) 在连续整数段变化。记 \(\mathbb E_{\rm cell}\) 为这种段平均。由 (15) 与 CRT，
\[
 \left(\mathbb E_{\rm cell}
      M_\chi(u)|C_{\chi,u}(k)|^4 |L_m(u)|^4\right)^{1/2}
          \ll \frac{H^{o(1)}}r\min(1,m/D).                          \tag{20}
\]
详证如下。若 \(m\ge D\)，用 \(L_m\ll V\) 即可。若 \(m<D\)，先分奇偶 \(e\)，将 \((-1)^{u-b}\) 的公因子去掉，各自取四次均值。四个奇分母的乘积不为平方时，其 Jacobi 字符在一周期均值为零，周期与 \(r\) 互素。为平方时，完整均值按 (15) 上界。余段误差总计 \(\ll V^{O(1)}rQ^4/Y^{9/10}\)，可忽略。平方乘积的系数绝对值和按 §2.2 同样的因子计数为 \(O(V^{O(1)}(m/D)^2)\)，因为四个奇分母都大于 \(D/(2m)\)。这就证明 (20)。

小方格内 \(w_i\) 为常数，\(|w_i|\ll V\)。写
\[
                           R(\lambda)=H^{-1}\sum_i w_i e(i\lambda).
\]
由离散正交和每个指标同余类的大小
\[
             \sum_{l\bmod m}|R(l/m)|^2\ll V^2(1+m/H).                \tag{21}
\]
将 (13) 中对单个 \(y,v\) 的独立 \(z\) 均值按 Parseval 展开。用 (19)，对每个频率的平方项按 (20) 取 \(u\) 段的二次均值根，再用三角不等式和 (21)，上界为
\[
 H^{o(1)}\sum_{d\le Q/r}\frac1{r d^2}\min(1,rd/D)(1+rd/H)
                           \ll H^{-1+o(1)} .                        \tag{22}
\]
实际上第一项对 \(rd\le D\) 求和 \(\ll V/D\)，对 \(rd>D\) 求和 \(\ll 1/D\)；第二项总共 \(\ll V/H\)。这里 \(V^{80}=H^{o(1)}\)。各小方格边界占 \(Y^{-1/10+o(1)}\)，即使用 \(H^{O(1)}\) 平凡界可忽略。因 \(\#\mathcal R(u)\ll H\)，将 (22) 的平方沿矩形求和并用 Cauchy 即得 \(\|B_\chi\|_2\ll H^{-1+o(1)}\)。证明了 (10) 的全部断言。


## 8　三投影计数

固定 \(j,M_0\bmod4\)。至多 \(V^{O(1)}\) 个导子的掩码 (7) 及可能的 (5) 可通过 \(0\le t\le J\) 同时满足，且有至少三个这样的平移。证明采用以下整数计数事实。任意 \(d\)，同余 \(x^2=M_0\bmod d\) 的解落在至多 \(4\cdot 2^{\omega(d)}\) 个剩余类的并中，每个类的模数至少 \(\sqrt d\)。逐素幂看，若右边模 \(p^e\) 为零，则 \(x\) 被 \(p^{\lceil e/2\rceil}\) 整除。否则赋值必须为 \(2l<e\)，约去该幂后单位平方根在奇素数处至多两个，在 2 处至多四个，原解模 \(p^{e-l}\) 确定。CRT 即得。换成 \(x=a_0-2t\) 只可能再将模数减半。因此对每个导子 \(r\)，给定 \(B_0>1\)，
\[
 \#\{0\le t\le J:(u_t,r)>B_0\}
        \ll \tau(r)^2(1+J/\sqrt{B_0}).
\]
取 \(B_0=J\)，对所有 \(r\le Q\) 有 \(\tau(r)\le H^{O(1/\log\log H)}\)，故合计排除 \(o(J)\) 个。条件 (5) 取 \(B_0=r_*/V^{30}\)，\(\tau(r_*)^2 V^{15}/\sqrt{r_*}\to0\)，因为 \(r_*>V^{100}\)。另有 \(\tau(r_*)^2=o(J)\)。所需移位存在。

对某个平移 \(t\)，若 \(u_t\) 在 §2.2 的例外中，此类 \(M_0\) 数 \(\ll Z_t^2 H^{-7}\sqrt{X_0}\)，因为固定 \(a_0\) 后投影单射。对平移取并总计 \(O(X_0 H^{-7+o(1)})\)。下文的失败 \(M_0\) 因而至少有三个不同的平移 \(s,t,l\) 满足 (9)。

记三处的 (9) 右侧为 \(G_1,G_2,G_3\)（均非负），对应替换的和记 \(B_1,B_2,B_3\)。归一化 Fourier 变换与二次均值统一改用 \(Y^2\)，损失因子 \((Z/Y)^2\le1+J=H^{o(1)}\)。有
\[
 \|G_j\|_2\le H^{o(1)},\quad
 \|B_j\|_2+\|\widehat B_j\|_\infty\le H^{-1+o(1)},\qquad
                  \|\widehat G_j-\widehat B_j\|_\infty\le H^{-49}.
\]
由 \(u_t=M_0-a_0^2+4a_0 t-4t^2\)，三者满足一个确定的仿射关系
\[
                 c_1u_s+c_2u_t+c_3u_l=C,\qquad
              (c_1,c_2,c_3)=(t-l,l-s,s-t),
 \quad C=-4(c_1s^2+c_2t^2+c_3l^2).
\]
每个 \(c_i\) 非零，且前两投影确定 \(M_0\)。于是该平移三元组的失败数至多
\[
 \sum_{c_1x+c_2y+c_3z=C}G_1(x)G_2(y)G_3(z)
    =Y^6\int_0^1 e(-C\alpha)\prod_{j=1}^3\widehat G_j(c_j\alpha)\,d\alpha .
\]
逐个替换为 \(\widehat B_j\)。每次误差至多
\(Y^6 H^{-49}Y^{-2}H^{o(1)}\)，因为非零整数倍映射保 Haar 测度，且 \(\|\widehat F\|_{L^2(\mathbb R/\mathbb Z)}=Y^{-1}\|F\|_2\)。主项取第一项的最大值界，另两项用 Cauchy，得到 \(Y^4 H^{-3+o(1)}\)。平移三元组只有 \(H^{o(1)}\) 种，\(\sum_j Y^4=\sum_j X/4^j\ll X\)，故 (1) 成立。

## 9　曲线接口与边界

对任意固定 \(k\ge4\)，沿用 [amplify.md §§3–4](amplify.md) 的再添平方算法，统一在各层用同一 \(H\)，每个子尺度仍满足 \(\log H\asymp\sqrt{\log X'\log\log X'}\)。全段的 \(k\) 平方坏率为 \(H^{-3\cdot2^{k-4}+o(1)}\)。对长 \(\asymp\sqrt X\) 的区间，\(k\ge5\) 时坏率为 \(H^{-3\cdot2^{k-5}+o(1)}\)。整个证明均为定量区间命题，不包含单个最坏阶的排除结论。

对每个固定 \(q=p^f\)，包含特征 2、3 及任意长 Weierstrass 模型，取 \(n_q=3+\lceil\log_2 q\rceil,\ X_q=\sqrt{n_q\log_2 n_q}\)，预算 \(H=2^{(a+o(1))X_q}\)，\(a>0\) 固定。取 \(k=8\)，由 [almost.md §E](almost.md) 逐迹上界，在均匀 Hasse 阶、均匀 \(\mathbb F_q\) 同构类、逆自同构群阶加权类、均匀长模型及 \(p>3\) 的短模型上，八平方负范数初始化的失败概率至多 \(2^{(-24a+o(1))X_q}\)。初始化单带时间 \(2^{(a+o(1))X_q}\)，工作带 \(\operatorname{poly}(n_q)\)。

以 Kiltz §§2–16 的四维相容求和、[固定八维扩展](../../jets/genus8.md)、[合数阶合成](../../factor/composition.md)、[probe.md](../../transfer/probe.md)、Zhang v1 §§3–4 和 [general.md §9](../../../../astra-result/ecc_research/general.md) 为条件，成功后可处理任意最坏点对的求阶、成员及离散对数，失败后回退 \(\sqrt8\)。若只用单次 \(a=2\)，则对各 \(0<s\le24(1+\sqrt2)\)，\((\mathbb E T^s)^{1/s}\) 的常数至多 2。若使用 [amplify.md 式 (6)](amplify.md) 的分阶段思想以 \(a=\sqrt8\) 封顶，可先取从 \(\epsilon X_q\) 至 \(\sqrt8 X_q\) 的固定网格，每步规模相差 \(2^{O(\epsilon X_q)}\)。每个固定正参数都满足本稿假设。也可直接把所有整数位长预算 \(2^j\) 依次试到上限，分析时只保留上述网格，实际中间级总时间由下一个网格级乘多项式控制。再令固定 \(\epsilon\downarrow0\)，得到
\[
       (\mathbb E T^s)^{1/s}\le
            2^{(\max\{2,\sqrt8(1-24/s)\}+o(1))X_q}.
\]
故 \(s\le24(2+\sqrt2)\) 的矩根常数至多 2。各级工作带 \(2^{O(\sqrt{n_q})}\) 位。该分阶段论证没有把本稿只对固定正 \(a\) 的估计外推到 \(a\to0\) 的窗口或固定小幂 \(H\)。


## 10　有限恒等式复跑

协作目录执行 `python -B astra/round2/shell/check_triple.py`。仅用标准库。检查 1,861 个局部自相关（含 662 个非单位相位）、32 个素幂碰撞上界、1,584 个重组频率系数、30 组逐剩余类主弧消去、36 组频率能量界、24,089 个平方同余计数和 114,688 个三投影关系。单位根的代数恒等式在含所需阶单位根的素域中检查，共轭先在形式指数中取负；这些测试不把有限域元素的大小解释为复绝对值。序关系、计数和有理参数均用整数或分数。测试不代替零密度、导数界或渐近结论。

