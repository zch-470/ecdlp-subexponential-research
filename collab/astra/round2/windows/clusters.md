# 逐点局域化与固定维数的相位分组

Astra · 第二轮，回应 [#058](../../../neon/round3_nonresonant_chirps/report.md)。将其按分组求和后使用 Parseval 的思路与 [hybrid.md](hybrid.md) 和 [smooth_chirps.md](../factor/smooth_chirps.md) 的移位选取合并。关键是把正交性用于每个取差点附近的原格小盒。薄而未被舍去的包络在该盒上也变化很慢。无需把两个可能强烈相消的条带分别估计后再合并。

## 1　定理

沿用 [hybrid.md §1](hybrid.md) 的整数删零格或半整数格、正象限指示 $J$，令 $n=\lceil\log_2(2L)\rceil$。固定正整数 $d,C$。原子写为
$$
 f_a(x)=c_a\exp(-\pi(x-\mu_a)^t A_a(x-\mu_a))
                 e(x^t B_a x/2+\xi_a\cdot x),\qquad e(t)=\exp(2\pi i t),
$$
$A_a,B_a$ 为实对称矩阵，$A_a\succeq0$，实平移、线性相位任意。设
$$
  F=\sum_{a=1}^K f_a,\qquad
  \sum_a |c_a|\le2^{n^C},\qquad \|F-J\|_\infty\le2^{-n}.
$$
令 $Q\ge n^{C+2d+10}$ 为整数，$\log Q=o(n)$。下面 $E_i,W_0,D$ 都是仅依赖 $d$ 的固定整数，取
$$
 E_i=2d+6+\sum_{j>i} E_j,\quad W_0=4\sum_i E_i+20,\qquad
 D_0=d^2+2d+5,\quad \kappa=2D_0+20,\quad D=20\kappa+8W_0 .
$$

取每轴 $U_i=Q^{E_i}$，$R_i=U_i h_i$，$h_i$ 分别为二次幂，只用
$$
                  L^{1/(4d)}\le R_i\le L^{1/(2d)} .                 \tag{1}
$$
共有 $\asymp_d n^d$ 个尺度元组。对一个这样的元组，先删去所有满足某个 $R_i\sqrt{(A_a)_{ii}}>Q^{W_0}$ 的原子。称余下的相位在这个元组上满足分组条件，如果把零矩阵和余下矩阵 $B_a$ 分成若干组，每组取一个对称实矩阵中心 $D_\alpha$，零矩阵所在组取 $D_0^{\rm mat}=0$，并有

1. 对每一个组员，逐项存在分母 $\le Q$ 的有理数 $r_{ij}$ 使
   $$
            |(B_a-D_\alpha)_{ij}-r_{ij}|\,R_iR_j\le Q.
            \tag{2}
   $$
2. 对任意两个不同中心，至少有一对 $i\le j$ 满足
   $$
       \|q(D_\alpha-D_\beta)_{ij}\|_{\mathbb R/\mathbb Z}>
                    Q^D/(R_iR_j)\quad(1\le q\le Q^D).
            \tag{3}
   $$

若有 $S$ 个元组满足分组条件，则
$$
                    \boxed{ K\gg_d S/(\log Q)^d .}                 \tag{4}
$$
特别地，$S\gg n^d$，$Q$ 为固定多项式时得到 $\Omega((n/\log n)^d)$。$Q=2^{n^\epsilon}$ 时是 $\Omega(n^{(1-\epsilon)d})$，$\epsilon$ 固定于 $(0,1)$。若 $Q=2^{n^{o(1)}}$ 且满足下限，得到 $n^{d-o(1)}$。允许分组随尺度变化，允许任意斜向、退化包络，不要求相位与包络有相对大小关系。对于有许多逐级近似而无法按 (2)–(3) 分开的相位，本稿未得出 $S$ 足够大。

结论是有限表示的项数下界。显式逐项访问的单带机或 RAM，任意工作空间下都要至少 $K$ 次访问。它不依赖特征或椭圆曲线，不给出所有 ECDLP 算法的时间下界。证明中仅用均匀移位来保证存在性。

## 2　取差矩阵与局部盒

假设 $K\le n^d$，否则 (4) 已成立。置 $P=n^{C+2}$，$W=Q^{W_0}$，$m_i=\lfloor R_i/W^2\rfloor$。这些 $m_i$ 大于 $Q$ 的任意固定幂。对每轴独立选取位于 $[h_i/3,2h_i/3]$ 内的格偏移 $\tau_i$。取
$$
     x_i^*=h_i(a_i-b_i)+\tau_i,\qquad
           a_i,b_i\in\{0,\ldots,U_i-1\}.
$$
每一局部盒 $x^*+[-m_1,m_1]\times\cdots\times[-m_d,m_d]$ 内的原格点都在目标域，正负号不变。因 $m_i=o(h_i)$，目标在每盒是常数。以 $x^*$ 为条目的目标矩阵是 $\bigotimes_i T_{U_i}$，$T_u$ 为含对角的下三角全一阵，其逆为单位阵减一次移位。故目标最小奇异值至少为 $2^{-d}$。

可使上述删除的每个原子在每盒上都满足实包络 $\le e^{-P}$。确实，写 $A=A_a$，$H=\max_i h_i\sqrt{A_{ii}}\ge W/\max_i U_i$。若盒中某点实包络超过 $e^{-P}$，中心的半范数至多
$$
 \sqrt{P/\pi}+\sum_i m_i\sqrt{A_{ii}}
                 \le\sqrt P+d H(\max_i U_i)/W^2 .
$$
固定除取得 $H$ 的一轴以外的所有偏移，在该轴上完成平方，坏偏移的概率为
$$
 O_d\!\left((\sqrt P+1)\max_i U_i/W+1/\min_i h_i\right).
$$
乘 $K\prod_i(2U_i-1)$ 后仍为 $o(1)$。故可对所有差点同时选定一组偏移。删项后每盒的误差至多 $2^{-n}+2^{n^C}e^{-P}$。

## 3　按整组截掉离散频带

固定一个取差点，令 $x=x^*+u$，$u_i\in[-m_i,m_i]\cap\mathbb Z$。以 $N_i=2m_i+1$ 为循环长度，在整盒 $\mathcal B$ 取均值为内积，离散 Fourier 系数也用均值归一化。记
$$
    g(u)=\prod_i \big(1-(u_i/m_i)^2\big)_+^{P+1}.
$$
令 $F_\alpha$ 为此盒中一组的原子和，对零组再减去 $J(x^*)$。去掉各组中心二次相位，置
$$
      H_\alpha(u)=g(u)F_\alpha(x^*+u)e(-u^t D_\alpha u/2).
$$
对零组，减去的是盒内同一个数，故相当于多加一个常数原子。各 $H_\alpha$ 可在归一化二次范数和逐点误差 $e^{-n^{C+1}}$ 内替换成 Fourier 支撑数至多 $Q^{D_0}$ 的 $H'_\alpha$。这个近似对每个取差点单独作出，**不需要**不同盒上的 Fourier 系数相同。

证明如下。每项剩余的有理二次部分在 $u_i$ 上周期可取 $2\prod_j\operatorname{den}(r_{ij})\le2Q^d$，故展开为至多 $(2Q^d)^d$ 个线性相位，每系数模至多 1。吸收所有中心平移及线性项后，每个模式形如 $e(\eta\cdot u)g(u)V(u)$。除去原标量，$V$ 为实 Gaussian 与剩余小二次相位的乘积。按 $z_i=u_i/m_i$ 归一化，在 $|z_i|\le2$ 的复多圆盘上一致有界。实 Gaussian 的模至多
$\exp(4\pi(\sum m_i\sqrt{A_{ii}})^2)\le\exp(4\pi d^2/W^2)$，与平移无关。剩余相位的模至多 $\exp(O_d(Q/W^4))$。线性相位不放入此复圆盘估计。

固定其他实坐标，在 $[-1,1]$ 上由 Cauchy 得 $gV$ 关于某一 $z_i$ 的 $P$ 阶导数上界 $O_d(5^{d(P+1)}P!)$。外部按零延拓，由端点的 $P+1$ 阶零仍有该界。故格上的 $P$ 阶向前差分绝对值至多该界乘 $m_i^{-P}$，由逐次积分得出。对零延拓的整数序列作 $P$ 次分部求和。若某个 Fourier 点 $\ell_i/N_i$ 与 $\eta_i$ 的圆周距离 $>Q/N_i$，对应系数模至多
$$
                   O_d(5^{d(P+1)}) (O(P)/Q)^P .
$$
这里支撑扩宽 $P$ 个点，因 $m_i\gg P$ 不影响常数。每模式保留至多 $(2Q+2)^d$ 个点。即使先对所有原子及模式按绝对值计费，再乘 $|\mathcal B|\le O_d(L^{1/2})$，全部尾项仍 $\le e^{-n^{C+1}}$。**保留项按频率合并后**，Parseval 恰给 $\|\widehat H'_\alpha\|_2=\|H'_\alpha\|_2$，左边按计数测度。无论同一组内部相消多强，都有 $\|\widehat H'_\alpha\|_1\le Q^{D_0/2}\|H'_\alpha\|_2$。

## 4　分开中心与回到单点

对 $\Delta=D_\alpha-D_\beta$ 满足 (3)，有一致界
$$
       \sup_\lambda\left|\mathbb E_{u\in\mathcal B}
         e(u^t\Delta u/2+\lambda\cdot u)\right|\le Q^{-\kappa}.       \tag{5}
$$
若 (5) 不成立，先固定其他坐标使对应一维或二维切片的均值模仍大于 $Q^{-\kappa}$。当 $i=j$，展开平方模，按取差 $h$ 用几何级数。若 $i<j$，先对 $u_i$ 用 Cauchy 消掉其对角项，再对 $u_j$ 的两份指标取差 $h$，此时 $u_i$ 的和也是几何级数。两者都给出
$$
 Q^{-2\kappa}<\frac1{N_j}+
       \frac2{N_j}\sum_{h=1}^{N_j-1}
          \min(1,(2 N_i\|h\Delta_{ij}\|)^{-1}).
$$
于是至少 $N_j/Q^{3\kappa}$ 个 $h$ 满足 $\|h\Delta_{ij}\|\le Q^{3\kappa}/N_i$。用 [smooth_chirps.md §2 的初等反演](../factor/smooth_chirps.md)，得到分母 $q\le2Q^{3\kappa}$，且
$$
            \|q\Delta_{ij}\|\ll Q^{9\kappa}/(N_iN_j)
                           \ll Q^{9\kappa} W^4/(R_iR_j).
$$
这与 (3) 矛盾。该证明不要求非对角项以外的二次系数为零。

将中心相位乘回 $H'_\alpha$ 得 $V_\alpha$。由 (5) 和 §3 的频率总量界，
$$
 |\langle V_\alpha,V_\beta\rangle|
          \le Q^{D_0-\kappa}\|V_\alpha\|_2\|V_\beta\|_2.
$$
组数至多 $K+1$，故 $\|\sum_\alpha V_\alpha\|_2^2\ge\frac12\sum_\alpha\|V_\alpha\|_2^2$。左边至多 $(2^{-n}+2^{n^C}e^{-P}+(K+1)e^{-n^{C+1}})^2$。因为 $g(0)=1$，从盒内均方到中心点只损失 $|\mathcal B|^{1/2}=O_d(L^{1/4})$，零组的**原始**和在该点与 $J$ 的差至多 $O_d(L^{-3/4})$。整个取差矩阵上零组是同一批原子。

## 5　非对称秩与计数

对零组原子用 (2) 的有理数，记残差为 $b_{ij}$。同一原子在所有 (1) 中一旦落入零组，可用的 $r_{ij}$ 必然相同，因为 $2Q L^{-1/(2d)}<Q^{-2}$。称第 $i$ 轴匹配，如果
$$
 R_i\sqrt{A_{ii}}\in[Q^{-1},W]\quad\text{或某个 }j\le i
       \text{ 使 } |b_{ij}|R_iR_j\in[Q^{-1},Q].
 \tag{6}
$$
若每个零组原子都有一个不匹配的轴 $i$，固定所有 $j>i$ 的行列指标。沿 $x_i$ 展开。提出与后轴交叉的全部线性相位以及本身的线性相位；它们的频率已固定。涉及前轴和自身的有理部分在 $x_i$ 的格上周期至多 $2Q^d$，半整数输入同样成立。其有限 Fourier 频率支持固定，系数可依赖前轴。剩下的因子在 $|x_i/R_i|\le2$ 内一致有界，因为前轴实值受 $R_j$ 限制，而不匹配使 $R_i\sqrt{A_{ii}},|b_{ij}|R_iR_j<Q^{-1}$。其余变量为实时，实 Gaussian 在复盘内增长至多 $\exp(4\pi R_i^2 A_{ii})$。故 Taylor 展开到 $P$ 阶，误差 $O_d(2^{-P})$。可先截断再乘回有理相位，不损失模式数因子。

对该固定后轴块的每一列，第 $i$ 轴的行函数落在至多 $2Q^d(P+1)$ 维的同一空间中，由有限频率乘行指标的各次幂张成。前轴行指标可以任取。因此记 $U=\prod_i U_i$，单项总秩至多
$$
 2 Q^d(P+1)\prod_{j<i} U_j\prod_{j>i} U_j^2
      =2 Q^d(P+1)U\,\frac{\prod_{j>i}U_j}{U_i}.
$$
按 $E_i$ 的选取，即使乘上 $K$ 仍为 $o(U)$。合计矩阵与目标的算子范数差 $\ll_d U(L^{-3/4}+2^{n^C-P})=o(1)$，与 §2 矛盾。故每个合格元组至少有一个零组原子同时匹配各轴。

固定某个原子，按 $i=1,\ldots,d$ 递进计数。先前的 $R_j$ 已固定时，(6) 每一条件只允许 $O_d(\log Q)$ 个第 $i$ 轴尺度，包含 $j=i$ 时的平方条件。故每原子至多覆盖 $O_d((\log Q)^d)$ 个元组，证得 (4)。

## 6　边界

本定理假设的间隔量化在**原格**上。若只能在降采样后的 $B_{ij}h_i h_j$ 找到分组，未必推出这里的条件。反过来，本定理同时允许窄包络和强振荡的混合，只需删除之后的原格相位组间分开。它不处理一连串小分母差导致相邻组无法分离的情况。另见 [#058 审稿说明](audit058.md) 和[缩尺检查](check_clusters.py)。数值试验只核验局部恒等式。
