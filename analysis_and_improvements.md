# 椭圆曲线离散对数 $L[1/2]$ 算法深度研究、障碍分析与新改进方案

基于对 Kaiyi Zhang 论文 [Hexagon 2612.02490v1](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/hexagon-2612.02490v1-source/main.tex) 完整 LaTeX 源码与 [research.md](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/research.md) 的逐节剖析。配套快速验证脚本见 [verify_analysis.py](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/verify_analysis.py)（纯 Python 标准库，运行时间 $< 1$ 秒）。

---

## 1. 核心结论总览

记 $n=3+\lceil\log_2 q\rceil$，$X_n=\sqrt{n\log_2 n}$，$D_*=2^{O(\sqrt n)}$，$L_q[1/2,c]=\exp((c+o(1))\sqrt{\ln q\,\ln\ln q})$。模型保持 v1 的**确定性单带图灵机最坏情形位复杂度**（输入不含点阶、群阶分解或成员承诺）。

### 1.1 关于“一般性输入上严格低于 $\sqrt{12}$ 的时间复杂度”的诚实结论

在 v1 的“椭圆网 + Tate 退化 + 球壳恒等式 + 格高斯求和”框架内，**我们目前没有找到对一般大素域无 CM 曲线严格小于 $\sqrt{12}$ 的确定性一般方案**。但我们系统建立了该框架的**统一指数公式**与**四条严格守恒律 / 障碍定理**（见第 2 节），证明了多种自然优化思路为何会被精确抵消，从而为后续突破精准划定了边界。

### 1.2 本次研究取得的三项实质性新成果（均已通过有限验证）

| 输入范围与方法 | 时间常数 $c$ | 空间常数（单带） | 相对 v1 / `research.md` 的进展 |
|---|---:|---:|---|
| v1 定理 1.2（一般输入） | $\sqrt{12}\approx 3.4641$ | $2/\sqrt{12}\approx 0.5774$ | 基线 |
| `research.md` 分块求值（一般输入） | $\sqrt{12}\approx 3.4641$ | $4/(3\sqrt{12})\approx 0.3849$ | 空间由 $K$ 降至 $K^{2/3}$ |
| **本文 $K^{1/2}$ 分块与流式几何节点（一般输入）** | **$\sqrt{12}\approx 3.4641$** | **$1/\sqrt{12}\approx 0.2887$** | **一般输入空间再降为 v1 的一半（$K^{1/2}$），时间不变** |
| `research.md` Frobenius 构造（5 系数均在小子域 $\mathbb F_r$） | $\sqrt{6}\approx 2.4495$ | $1/\sqrt{6}\approx 0.4082$ | 需 5 个方程系数全在 $\mathbb F_r$ |
| **本文扭曲 Frobenius 构造（仅需 $j(E)\in\mathbb F_r$）** | **$\sqrt{6}\approx 2.4495$** | **$1/(2\sqrt{6})\approx 0.2041$** | **填补 `research.md` 第 1 节空白：覆盖任意扭曲与特征 $2,3$，且空间再降** |
| **本文 CM 望远镜门（大素域 $\mathbb F_p$ 上小判别式 CM 曲线，含 $j=0,1728$）** | **$\sqrt{6}\approx 2.4495$** | **$1/(2\sqrt{6})\approx 0.2041$** | **无需任何子域！首次在大素域 $\mathbb F_p$ 曲线族（如 `secp256k1` 类）将时间降至 $\sqrt{6}$** |

---

## 2. 一般输入 $\sqrt{12}$ 的统一瓶颈公式与四大守恒律 / 障碍分析

### 2.1 统一指数公式

在 v1（见 [cost.tex](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/hexagon-2612.02490v1-source/cost.tex#L142-L166)）中，令 $d\sim\alpha\sqrt{n/\log_2 n}$，基数 $Y$ 满足 $Y^d\approx 2^n$（即 $\log_2 Y\approx X_n/\alpha$）。一般地，若指示函数总次数为 $2^{\lambda n}$、拆成 $d'$ 个乘性因子，每个因子截断阶 $K\approx 2^{\lambda n/d'}$，并设：

- 插值节点数 $N \approx D_* K^{\beta_N}$；
- 单节点频率数 $N_f \approx D_* K^{\beta_f}$；
- 多区间窗口求值代价 $N_G \approx D_* n^{\gamma_w d'}$；
- 外层单带扫描代价 $G\cdot S \approx D_* Y^{\gamma_{\mathrm{out}}}$。

则局部时间与总时间常数为

$$
T \le D_*\Big(Y^{\gamma_{\mathrm{out}}} + N\cdot N_f\cdot N_G\Big),\qquad
c = \min_{\alpha'>0}\max\left\{\frac{\gamma_{\mathrm{out}}}{\alpha'},\; \frac{\lambda(\beta_N+\beta_f)}{\alpha'} + \gamma_w\alpha'\right\}.
$$

在局部项占优时，其精确最小值为

$$
c_{\mathrm{local}} = 2\sqrt{\lambda\,(\beta_N + \beta_f)\,\gamma_w}.
$$

- **v1 一般输入**：$\lambda=2$（$[M]$ 次数 $M^2$）、$\beta_N=1$（$N=K=Y^2$）、$\beta_f=2$（$N_f=K^2=Y^4$）、$\gamma_w=1/2$（$N_G=n^{d/2}$）$\implies 2\sqrt{2\cdot 3\cdot \frac{1}{2}}=\sqrt{12}$。
- **`research.md` 子域 / 本文 CM 方案**：$\lambda=1$（总次数 $q$ 或链长减半为 $d/2$）、其余不变 $\implies 2\sqrt{1\cdot 3\cdot \frac{1}{2}}=\sqrt{6}$。

要对一般输入严格突破 $\sqrt{12}$，**必须打破上述四个参数 $(\lambda, \beta_N, \beta_f, \gamma_w)$ 中的至少一个**（并同步将外层代价 $\gamma_{\mathrm{out}}$ 压至 $K^3$ 或 $K^4$，这用 Newton 迭代与几何节点插值较容易做到）。下面逐一分析为何常规途径在四个参数上均遭遇精确守恒或结构性障碍。

---

### 2.2 障碍 1：度数守恒（$\lambda = 2$）与同源分解的精确抵消

1. **有理函数次数下界**：在素阶曲线 $E(\mathbb F_p)$（$M=\#E(\mathbb F_p)$ 为素数）上，任何在 $E(\mathbb F_p)\setminus\{O\}$ 上全零、在 $O$ 处非零的有理函数次数至少为 $M-1$。v1 的 $C_{M,v}$ 零点集为整个几何挠群 $E[M]\setminus\{O\}$（大小 $M^2-1$），因而次数为 $M^2$（$\lambda=2$）；而 $\pi_p-1$ 恰好以 $E(\mathbb F_p)$ 为核，次数仅为 $M$（$\lambda=1$）。
2. **乘性分解 $[Y]=\widehat\phi\circ\phi$ 的精确守恒**：即使将 $[Y]$ 拆为次数各为 $Y$ 的一对对偶同源 $\phi:E\to E'$ 与 $\widehat\phi:E'\to E$，使截断阶由 $Y^2$ 降至 $Y$、插值节点由 $Y^2$ 降至 $Y$、频率由 $Y^4$ 降至 $Y^2$，但每个 $[Y]$ 产生两个商（$\Theta(Z^b,t^b)/\Theta(Z,t)$ 与 $\Theta(W,t)/\Theta(W,t^b)$，后者在 $\nu=0$ 仍保留 $-j\le k\le j$ 的单区间），区间数加倍为 $d'=2d$，总常数
   $$
   \min_{\alpha>0}\left(\frac{1+2}{\alpha}+\alpha\right) = 2\sqrt{3} = \sqrt{12}
   $$
   **完全不变**。
3. **一般素域曲线无小次数非整数自同态**：对一般 $\mathbb F_p$ 上普通曲线，$\operatorname{End}_{\mathbb F_p}(E)$ 位于虚二次域 $\mathbb Q(\sqrt{t^2-4p})$ 中，判别式 $|\Delta|=\Theta(p)$，所有非整数自同态次数均 $\ge\Omega(p)$。若试图将 $\pi_p-1+u$ 写成光滑同源链 $E_0\to E_1\to\dots\to E_d=E_0$，则面临双重障碍：(a) 无条件确定性寻找光滑范数 $p+(u-1)t+(u-1)^2$ 是开放数论问题；(b) 中间出现 $d$ 条不同曲线，若各自独立形变则纵坐标分支达 $2^{ad}=2^{\Theta(n/\sqrt{\log n})}$，若沿模曲线 $X_0(\prod\ell_i)$ 联合形变则目标曲线判别式次数高达 $\prod\ell_i\approx M$。

---

### 2.3 障碍 2：球壳恒等式的模形式与分圆障碍（$\beta_f = 2$）

在 [shells.tex](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/hexagon-2612.02490v1-source/shells.tex#L13-L66) 与 [arithmetic.tex](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/hexagon-2612.02490v1-source/arithmetic.tex#L85-L95) 中，每个层用基数 $B$ 覆盖一位，层内表长 $H_h\asymp h B^2$，乘过 $2g$ 层得 $N_f\asymp (B^2)^{2g}=K^2=Y^4$。

值得注意的是，仅从**覆盖半径**看，每层只需 $R=\Omega(h B)$（甚至在 $k$ 维格中为 $\Omega(h B^{2/k})$），若能将 $H_h$ 从 $O(h B^2)$ 降至 $O(h B)$，则 $N_f$ 将降至 $Y^2$、常数降至 $\sqrt{8}\approx 2.8284$。我们对该缺口做了系统验证与证明，发现以下**六条封闭障碍**：

1. **v1 的 $L_B\subset\mathbb Z^2$ 模形式界在指数上是紧的**：数值检验（见正文实测）显示，对 $B=A^2+1$，最小可行表长 $\min H = \dim\mathcal S_h - 1$ 随 $h,B$ 呈 $\Theta(h B^2)$ 增长（$B=17, h=3..6$ 时 $\min H=31,47,64,80$；$B=37, h=3,4$ 时 $\min H=163,244$），并非 Sturm 界放缩过松，而是 $\theta_{\delta_z}$ 在 $M_h(\Gamma_1(4B))$ 中张成的子空间维数本身就是 $\Theta(h B^2)$，且常数泛函 $\Phi(\theta_{\delta_z})=1$ 处于一般位置。
2. **高维格与多二次型无增益**：$k=4$ 使模形式权重加倍为 $2h$，实验证实 $\min H$ 更大；双二次型 $(J_1,J_2)$ 使张成空间升至张量积维数，乘积 $(M_1+1)(M_2+1)$ 反而大于单二次型。
3. **分圆障碍定理（对任意低维格的一般性证明）**：
   > **命题（球壳权表长的分圆下界）**：设 $L\subset\mathbb Z^M$ 为任意正定整二次格（总维数 $M=o(X_n)$，因格高斯求和需 $2^{O(M)}=2^{o(X_n)}$），满足 $\mathbb Z^M/L\cong(\mathbb Z/B\mathbb Z)^h$。则：
   > (i) 因 $\mathbb Z^M\subseteq L^\vee$ 且商群含 $B$ 阶元，由有限二次模非退化性，格的水平 $N_0$ 必被 $B$ 整除；
   > (ii) 若某等距子群 $H\subset(\mathbb Z/B\mathbb Z)^\times$ 在商群上以标量乘法作用（使 $\theta_{\delta_{az}}=\theta_{\delta_z}$ 从而将稳定子群由 $\Gamma_1(N_0)$ 扩大到 $\Gamma_H(N_0)$），则对任一精确 $r$ 阶元 $a\in H$，其对应的等距矩阵 $g\in\mathrm{GL}_M(\mathbb Z)$ 的特征多项式必被分圆多项式 $\Phi_r(X)$ 整除，因此 $\phi(r)\le M$。
   >
   > 由此得出：若按单坐标 $m$ 维构作分圆格 $L_{B,r}=\{(v_0,\dots,v_{r-1}):\sum a^j v_j\equiv 0\pmod B\}\subset\mathbb Z^r$（见 `verify_analysis.py` 测试 1），权重 $rh/2$ 与指标缩减 $1/(2r)$ **精确相消**，Sturm 界仍为 $\Theta(h B^2)$；即使在全空间 $M=o(X_n)$ 上作用，也有 $|H|\le O(M\log\log M)=o(X_n\log\log n)\ll B\approx 2^{\sqrt n}$，故 $[\mathrm{SL}_2(\mathbb Z):\Gamma_H(N_0)]\ge B^{2-o(1)}$。
4. **子群平均守恒**：在单层外侧对 $u\in H\subset(\mathbb Z/B\mathbb Z)^\times$ 平均可将表长由 $B^2$ 降至 $B^2/|H|$，但枚举 $u\in H$ 乘以 $|H|$，总频率仍为 $|H|\cdot(B^2/|H|)=B^2$；跨层共享单个 $u$ 会因 $\frac{1}{|H|}\sum_u\prod_j f_j(u^{-1}b_j)\ne\prod_j(\frac{1}{|H|}\sum_u f_j(u^{-1}b_j))$ 而失效。
5. **跨层合并与 CRT 守恒**：
   - 将同一基数 $B$ 的多层放进单个二次型会因进位依赖产生水平 $4B^{2m-1}$ 的格；
   - 改用互素模 $B_1,\dots,B_{2g}$（消除进位）并合并为单个二次型时，水平变为 $\operatorname{lcm}(4B_1,\dots,4B_{2g})=4\prod B_j=4Y^2$，Sturm 界仍为 $(4Y^2)^2=Y^4$。
6. **用解析高斯权重替代精确有理球壳权的障碍**：
   对单层余集 $L_B+\delta_z$，泊松求和给出 $\frac{1}{\alpha}\sum_{v+Aw\equiv z}e^{-\pi(v^2+w^2)/(\alpha B)}=1+O(e^{-\pi\alpha})$，表面上只需 $N_f=1$。但该权重在 $\mathbb Z^s$ 上非紧支，存在两个本质障碍：
   - 在节点 $\lambda$ 处，预截断幂 $[U(t)^{B^j}]_K(\lambda)$ 与 $U(\lambda)^{B^j}$ 不相等，因此不同冗余表示 $(v,w,z_y)$ 对应**不同的被加项**；唯有紧支且精确求和为 $1$（或整倍数 $D_{\rm w}$）的权，才能先插值还原有限次多项式 $\widehat H(t)$ 再模 $t^{K+1}$ 合并冗余表示。
   - 若取消预截断而直接写 $U(t)^k$（使节点值仅依赖 $k$），则 $\widehat H(t)$ 次数升至 $K\cdot Y^2=Y^4$，且总指数 $W\approx Y^2$ 迫使辅助素数 $\ell>D_Z\approx Y^2$、CRT 素数个数达 $Y^2$，反而推高到 $Y^8$。
   - 若用顶球截断 $\|z\|^2\le V_*$，边界处 $\mu(y)\in(0,1)$ 非整数，无法舍入还原模 $\ell$ 的整和；若对各坐标加硬区间，则多出 $d$ 个以上区间（回到 $c\ge 4$）。

---

### 2.4 障碍 3：多区间窗口缩放的精确伸缩守恒（$\gamma_w = 1/2$）

在 [windows.tex](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/hexagon-2612.02490v1-source/windows.tex#L74-L173) 中，将区间长度 $L=2^\Lambda$（$\Lambda=\Theta(\sqrt{n\log n})$）的二进缩放比 $2$ 推广为任意缩放比 $r=2^{L_r}$：

1. 对 $f_i(x)=F(x)-F(x/r)$，有精确高斯衰减 $|f_i(x)|\le e^{-\pi x^2/r^2}$（无需额外因子 $r$）；令 $\epsilon=\tilde\epsilon/r^2$ 后外推节点数 $l_0=\operatorname{poly}(n)$ 不变，外层尺度组数降至
   $$
   N_G^{(1)} \approx \left(\frac{2\Lambda}{L_r}\right)^d.
   $$
2. 然而半整数频率截断需 $D=8rR, J=8rR^2$，去倒数后的辅助变量盒长为 $P'=\Theta(r\cdot\operatorname{poly}(n))=2^{L_r+O(\log n)}$（注：变量 $j_i$ 已有高斯衰减可直接放宽到 $\mathbb Z$，仅剩 $d$ 个盒变量 $0\le k_i<P'$）：
   - 若用递归的第二层 `theorem:windows` 处理 $0\le k_i<P'$，第二层尺度数为 $N_G^{(2)}\approx(2L_r)^d$，两层相乘
     $$
     N_G^{(1)}\cdot N_G^{(2)} \approx \left(\frac{2\Lambda}{L_r}\right)^d (2L_r)^d = (4\Lambda)^d
     $$
     **精确伸缩守恒**；
   - 若用 `lemma:short` 处理，收缩步数 $\ell\approx\log_{5/3}(L_r)$，路径数 $3^{d\ell}\approx L_r^{2.15 d}\gg L_r^d$，反而更差。
3. 此外，试图在正象限 $\mathbb Z_{\ge 0}^d$ 上直接运行 [gaussian.tex](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/hexagon-2612.02490v1-source/gaussian.tex) 的倍增与泊松求和：虽然 $z=2x+\epsilon$ 保持正象限，但配对变换 $(x,y)\mapsto(u,v)=((x+y)/2,(x-y)/2)$ 将 $x,y\ge 0$ 变为耦合条件 $u\ge|v|$，破坏了 Gram 矩阵中对 $v$ 的无约束泊松求和。

---

### 2.5 障碍 4：复提升 $\widetilde E(\mathbb C)$ 替代形式形变 $E_S$

若将 $E/\mathbb F_p$ 提升至 $\widetilde E/\mathbb Z$，通过平移 $x_j\mapsto x_j+c_j p$ 可令全部 $s$ 个点落于实连通支 $\widetilde E(\mathbb R)^\circ$ 上，从而 $|U_j|=|Z_v^*|=1$，免去形式变量插值（$N=1$）与球壳表（$N_f=1$）。但清分母后的精确整数 $G_{\mathrm{int}}=D^{e_0}\sum\Omega(v(x))\in\mathbb Z$ 具有 $P_{\mathrm{bits}}\approx D_* Y^2 n$ 位。将该精度要求代入 `windows.tex` 后，外推阶数 $l_0,l_1\sim Y^2$ 且频率盒长 $J,P'\sim Y^4$，使 `lemma:short` 退化为 $Y^{28} n^{\Omega(d)}$。这从反面说明了 v1 用有限域形式插值将数值精度压在 $\operatorname{poly}(n)$ 位的必要性。

---

## 3. 新成果一：一般输入单带空间再降至 $D_* K^{1/2}$（空间常数减半）

在 [research.md](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/research.md#L237-L375) 第 4 节中，单带空间停留在 $D_* K^{2/3}$（一般输入 $D_* Y^{4/3}$，常数 $4/(3\sqrt{12})\approx 0.3849$），受限于两处同步到达 $L=K^{2/3}$ 的瓶颈：
1. 外层时间 $D_*(K^3+KL^5 + K\cdot H^5 H^2\cdot K^2 L) = D_*(K^{10}/L^6)$ 要求 $L\ge K^{2/3}$ 才能维持 $\le D_* K^6$；
2. $\xi$-插值表长 $O(H^2)=O(K^2/L^2)$ 要求 $H^2\le L$ 即 $L\ge K^{2/3}$。

我们通过**三项改进**同时突破两处瓶颈，令 $L=\lceil N_0^{1/2}\rceil\asymp K^{1/2}$，$H=\lceil N_0/L\rceil\asymp K^{1/2}$：

### 3.1 改进 1：外层节点按 $L$ 分批（消去外层 $K\to H$）

将 $N=D_* K$ 个外层几何节点 $\lambda_r=c^r$ 分成 $H=O(K/L)$ 批，每批 $L$ 个节点。对一批 $L$ 个节点，同时维护其全部固定单位的 $L$ 个累加器（共占用 $D_* L$ 位）。整张 $O(H^5)\times O(H^2)$ 的 $(u,\xi)$ 网格对每批只扫描**一次**而非 $L$ 次。

### 3.2 改进 2：几何分块节点 $\xi_r=c^r$ 流式生成截断 Lagrange 权重（空间 $H^2\to O(1)$）

分块多项式 $\sum_{i=0}^{L-1} t^i C_i(t^L)$ 的次数 $M_\xi = \deg C_i + 1 = O(H^2) = O(K)$。复用外层已找到的阶大于 $\max(N, M_\xi)$ 的元素 $c$，取 $\xi_r = c^r$（$0\le r < M_\xi$）。
关键观察：在截断求值权重（`research.md` 第 4.5 节）

$$
\sum_{i+jL\le K} C_i(\xi)\,[X^j]L_\xi(X)\,\lambda^{i+jL}
= A_1(\xi,\lambda)\sum_{i\le K\bmod L} C_i(\xi)\lambda^i
+ A_2(\xi,\lambda)\sum_{i>K\bmod L} C_i(\xi)\lambda^i
$$

中，$j$ **仅需取到 $\lfloor K/L\rfloor \le H$**（无需全部 $M_\xi=O(H^2)$ 项！），其中

$$
A_1(\xi,\lambda)=\sum_{j=0}^{\lfloor K/L\rfloor}[X^j]L_\xi(X)\,(\lambda^L)^j,\qquad
A_2(\xi,\lambda)=\sum_{j=0}^{\lfloor K/L\rfloor-1}[X^j]L_\xi(X)\,(\lambda^L)^j.
$$

- 对 $P(X)=\prod_{r=0}^{M_\xi-1}(X-c^r)=\sum p_j X^j$，仅需预先递推并存储前 $H$ 个系数 $p_0,\dots,p_{H-1}$（空间 $D_* H = D_* L$）；
- 分母 $P'(\xi_r)=\prod_{s\ne r}(c^r-c^s)$ 在 $r=0$ 处用 $O(M_\xi)=O(K)$ 时间、$O(1)$ 空间算出后，满足 $O(1)$ 递推
  $$
  \frac{P'(c^r)}{P'(c^{r-1})} = c^{M_\xi-2}\frac{c^r-1}{c^{r-1}-c^{M_\xi-1}}\qquad(1\le r < M_\xi);
  $$
- 固定 $\xi=\xi_r$ 后，由 $P(X)=(X-\xi)Q(X)$ 从低到高流式生成 $q_j=(q_{j-1}-p_j)/\xi$（$0\le j\le H$），边生成边对批内 $L$ 个节点更新 $A_1,A_2$，每 $(u,\xi)$ 仅耗单带时间 $O(HL+L^2)=O(K)$、空间 $D_* L$。

### 3.3 改进 3：$X(U,t)$ 与 $\partial_U X(U,t)$ 在 $(a,k)$ 上的 $L$-分裂（单点费用 $K^2 L\to K^2$）

在 `research.md` 第 4.6 节中，对 $ak<N_0+L$ 的 $O(K\log K)$ 对逐一调用第 4.2 节生成 $U^k$ 耗费 $D_* K^2 L$。改用双曲分裂恒等式（对 $U(t)=x_0(t)+t^L u$，次数 $\le 2L$）：

$$
\sum_{a,k\ge 1} k\,t^{ak} U^k
= \sum_{a=1}^{H} \frac{t^a U}{(1-t^a U)^2}
+ \sum_{k=1}^{L} k\,\frac{t^{(H+1)k}}{1-t^k}\,U^k \pmod{t^{N_0+L}}.
$$

对 $U^{-k}$ 项，避免展开无限级数 $U^{-1}$，直接改写为

$$
\sum_{a,k\ge 1} k\,t^{ak} U^{-k}
= \sum_{a=1}^{H} \frac{t^a U}{(U-t^a)^2}
+ \sum_{k=1}^{L} k\,\frac{t^{(H+1)k}}{1-t^k}\,U^{-k} \pmod{t^{N_0+L}},
$$

其中 $U(t)-t^a$ 仍是常数项可逆的短多项式（次数 $\le \max(2L,a)\le 2L$）！偏导数同样保持短形式：

$$
\partial_U\!\left(\frac{t^a U}{(1-t^a U)^2}\right)=\frac{t^a(1+t^a U)}{(1-t^a U)^3},\qquad
\partial_U\!\left(\frac{t^a U}{(U-t^a)^2}\right)=\frac{-t^a(U+t^a)}{(U-t^a)^3}.
$$

- 第一部分（$1\le a\le H$）：$H$ 个短多项式负幂，每项由 `research.md` 第 4.2 节在 $D_* KL$ 单带步内流式生成；
- 第二部分（$1\le k\le L$）：$L$ 个短多项式幂 $U^{\pm k}$，每项通过长度 $k\le L$ 的滑窗递推 $S_m=g_m+S_{m-k}$ 实现除以 $(1-t^k)$，单带步仍为 $D_* KL$；
- 每步流式输出可直接与长度 $L$ 的矩阵 $P$ 滑窗卷积、下移 $L$ 并轮转累加进模 $T^L-\xi$ 的长度 $L$ 缓冲区。

因此单个 $(u,\xi)$ 的总单带费用降至 $D_*((H+L)KL + HKL + K) = D_* K^2$。

### 3.4 合并时空界（$L\asymp K^{1/2}, H\asymp K^{1/2}$）

总外层单带时间与工作带长为

$$
T_{\mathrm{outer}} \le D_*\Big(K^3 + H L^5 + H\cdot H^5 H^2\cdot K^2\Big)
= D_*\Big(K^3 + K^3 + K^4\cdot K^2\Big) = D_* K^6,
\qquad S_{\mathrm{tape}} \le D_* K^{1/2}.
$$

- **一般输入**（$K=D_* Y^2,\;\alpha=\sqrt{12}$）：$T\le D_*(Y^{12}+Y^6 n^{d/2})$，时间常数仍为 $\sqrt{12}$，**空间常数降至 $1/\sqrt{12}\approx 0.2887$**（v1 的精确一半）。
- **子域 / CM 输入**（$K=D_* Y,\;\alpha=\sqrt{6}$）：$T\le D_*(Y^6+Y^3 n^{d/2})$，时间常数仍为 $\sqrt{6}$，**空间常数降至 $1/(2\sqrt{6})\approx 0.2041$**。

---

## 4. 新成果二：大素域 $\mathbb F_p$ 上 CM 曲线的 $\sqrt{6}$ 确定性算法（无需子域）

### 4.1 适用范围与确定性预处理

设 $E/\mathbb F_q$（特别允许**素域 $q=p$**）为具有已知小次数非整数自同态 $\omega\in\operatorname{End}_{\mathbb F_q}(E)$ 的普通曲线。最典型的确定性可识别大类包括：
- **$j(E)=0$**（特征 $p>3$，$p\equiv 1\pmod 3$，如 `secp256k1` 族 $y^2=x^3+b$）：$\omega(x,y)=(\zeta_3 x, y)$，满足 $\omega^2+\omega+1=0$，$\deg(\omega)=1$；
- **$j(E)=1728$**（特征 $p>3$，$p\equiv 1\pmod 4$，$y^2=x^3+ax$）：$i(x,y)=(-x,\zeta_4 y)$，满足 $i^2+1=0$，$\deg(i)=1$；
- 一般小判别式 CM 曲线（$|D|=O(\sqrt n)$，如 $D=7,8,11,\dots$）：可结合 Vélu/核多项式将 $W_{\omega(R)}/W_R$ 写为 $O(d_\omega)$ 个普通网的乘积（零新增区间）。

以 $j=0$ 和 $j=1728$ 为例，**无需任何随机性即可在多项式时间内确定性求出 $\zeta_3,\zeta_4$ 与分解 $\pi_q = u + v\omega$**：
1. 先用 Schoof 算法求出 $N_E=\#E(\mathbb F_q)$ 与迹 $t = q+1-N_E$，剥离 $2,p$ 主分量。
2. 对 $j=0$：$4q-t^2 = 3 v^2$，取精确整数平方根得 $|v|=\sqrt{(4q-t^2)/3}$，从而在 $\mathbb F_q$ 中直接给出
   $$
   \sqrt{-3} \equiv t\cdot v^{-1}\pmod p,\qquad \zeta_3 = \frac{-1 + t v^{-1}}{2}.
   $$
   （对 $j=1728$：$u=t/2,\;|v|=\sqrt{q-u^2}$，直接得 $\zeta_4 \equiv u v^{-1}\pmod p$。）
3. 取 $u=(t\pm |v|)/2$ 使之为整数，用 Schoof 中的小素数挠点（或非平凡基点 $P$）验证 $[u-1]R+[v]\omega(R)=O$，确定 $v$ 的精确符号。于是有
   $$
   \pi_q - 1 = (u-1) + v\omega,\qquad |u-1|,\;|v| = O(\sqrt q) = O(2^{n/2}).
   $$

### 4.2 自同态望远镜门 $\Omega_{\mathrm{CM}}(v)$ 与链长减半

在点列中加入 $\omega(P)$（及 $\omega(Q)$），将向量空间按基 $(P,\omega(P))$ 写为 $v=(v_1,v_2)$，自同态 $\omega$ 对应整数线性矩阵 $T_\omega$（如 $j=0$ 时 $T_\omega(v_1,v_2)=(-v_2,v_1-v_2)$）。由 Stange 换基公式（[search.tex](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/hexagon-2612.02490v1-source/search.tex#L87-L89)）及自同构缩放 $W_v(\omega\mathcal P)=\zeta^{1-D_v}W_v(\mathcal P)$，有纯单位比值

$$
\frac{W_{T_\omega v}}{W_v} = \zeta^{1-D_v}\mathcal J_{T_\omega}(v),
$$

**完全不引入额外商或区间**！

将 $u-1$ 与 $v$ 分别按基数 $Y$ 展开（各自拆偶位为两奇位），构造自同态链 $0=\alpha_0,\alpha_1,\dots,\alpha_t=\pi_q-1$，每步增量 $\alpha_{j+1}-\alpha_j$ 形如 $[c Y^h]$ 或 $[c' Y^h]\circ\omega$。因为 $|u-1|,|v|\le O(2^{n/2})$，**每一步的乘数位数减半**：若取 $d'$ 为 $Y$ 进制位长（$Y^{d'}\ge 2^{n/2}$），则望远镜和

$$
\Omega_{\mathrm{CM}}(v)
= \sum_{j<t} \frac{W_{(\alpha_{j+1}-\alpha_j)v}}{W_v}\,W_{(\alpha_{j+1}+\alpha_j)v+2e}
  \prod_{h\ne j,j+1} W_{\alpha_h v + e}^2
= \frac{W_{(\pi_q-1)v}}{W_v}\,W_{(\pi_q-1)v+2e}\prod_{h=1}^{t-1}W_{\alpha_h v+e}^2
$$

中，**每个加项只含单个步骤的商因子，故商的个数 $h_1\le d'$（对应 $\log_2 Y = n/(2d')$）**！

**命中支持验证**：
- 对任意 $R_v\in E(\mathbb F_q)\setminus\{O\}$，有 $(\pi_q-1)(R_v)=O$ 而 $W_v\ne 0$，故 $\Omega_{\mathrm{CM}}(v)=0$；
- 在 $R_v=O$ 处，因特征 $p$ 下 Frobenius 纯不可分，$d(\pi_q-1)=0-1=-1\not\equiv 0\pmod p$，$\pi_q-1$ 在原点处切导数为 $-1$（单位），故 $\frac{W_{(\pi_q-1)v}}{W_v}\big|_{R_v=O}\ne 0$，且其余各因子均为非零固定点 $R_1, 2R_1$，从而 $\Omega_{\mathrm{CM}}(v)\ne 0$。

### 4.3 复杂度核算

取 $d'\sim\alpha'\sqrt{n/\log_2 n}$，有 $\log_2 Y = \frac{n}{2d'}+O(\sqrt n) \sim \frac{1}{2\alpha'}X_n$。沿用 v1 其余全部步骤，单节点仍有 $N=D_* Y^2$、$N_f=D_* Y^4$、$N_G=D_* n^{d'/2}$，故

$$
T \le D_*\Big(Y^{10} + Y^6 n^{d'/2}\Big),\qquad
\frac{\log_2 T}{X_n} \le \max\left\{\frac{5}{\alpha'},\; \frac{3}{\alpha'}+\frac{\alpha'}{2}\right\}.
$$

在 $\alpha'=\sqrt{6}$ 处取得最小值 **$\sqrt{6}\approx 2.4495$**（此时外层项 $5/\sqrt{6}\approx 2.041 < \sqrt{6}$）。配合第 3 节的 $K^{1/2}$ 分块求值，空间常数降至 $1/(2\sqrt{6})\approx 0.2041$。

---

## 5. 新成果三：将 `research.md` 子域条件放宽至仅需 $j(E)\in\mathbb F_r$

`research.md` 第 1 节要求长 Weierstrass 方程五个系数全在 $\mathbb F_r$ 中，并注明未处理仅 $j(E)\in\mathbb F_r$ 的情形。以下给出覆盖所有特征（含 $2,3$）与所有扭曲（二次、三次、四次、六次）的完整方案，时间常数保持 **$\sqrt{6}$**：

1. **确定性寻找扭曲同构 $\psi:E\xrightarrow{\sim} E_0/\mathbb F_r$**：
   由 $j(E)\in\mathbb F_r$ 写出标准模型 $E_0/\mathbb F_r$。因有限域上自同构群的循环商阶必满足 $e\in\{1,2,3,4,6\}$（即使在特征 $2,3$，$|\operatorname{Aut}(E_0)|\le 24$ 且最大元阶仍为 $6$），且特征 $p\le r\le 2^{O(\sqrt n)}=D_*$，可用 Berlekamp 确定性多项式分解算法在 $\operatorname{poly}(m,p)\le D_*$ 时间内求出极小扩张 $\mathbb F_{q^e}$ 与显式允许变换 $\psi:(x,y)\mapsto(u^{-2}(x-r_0),u^{-3}(y-s_0(x-r_0)-t_0))$。
2. **保持指数 $q-1$（不升为 $q^e-1$）的扭曲网恒等式**：
   令 $\alpha=\psi^{\pi_q}\circ\psi^{-1}\in\operatorname{Aut}(E_0)$，其在不变微分 $\omega$ 上的拉回因子为 $u_\alpha\in\mathbb F_{q^e}^\times$（$u_\alpha^{24}=1$）。由椭圆网在允许变换下的齐次律（[nets.tex](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/hexagon-2612.02490v1-source/nets.tex#L11-L16)），对 $\mathcal P'=\psi(\mathcal P)$ 有
   $$
   W_v(\mathcal P')^q = W_v(\pi_q\mathcal P') = W_v(\alpha\mathcal P') = u_\alpha^{1-D_v} W_v(\mathcal P').
   $$
   因此在 $\mathbb F_{q^e}$ 中，
   $$
   1 - u_\alpha^{D_v-1}\prod_{j=0}^{d-1} W_v\big(\pi_r^{\kappa_j}\mathcal P'\big)^{b_j-1}
   = \begin{cases}1,& R_v=O,\\ 0,& R_v\ne O.\end{cases}
   $$
   其中 $u_\alpha^{D_v-1}$ 是固定单位的二次指数幂，$\sum_j r^{\kappa_j}(b_j-1)=q-1$ 仍为 $q-1$ 而非 $q^e-1$；点列仍在 $E_0/\mathbb F_r$ 上满足 $\pi_r^2-t_1\pi_r+r=0$ 且被 $M<2^n$ 消去；扩张次数 $e\le 6$ 仅将域次数 $m\to em$ 放大常数倍，全部吸收进 $D_*$。因此时间常数仍为 **$\sqrt{6}$**。

---

## 6. 数值验证记录与换机续研路线图

### 6.1 已完成的数值验证（[verify_analysis.py](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/verify_analysis.py)）

| 测试模块 | 验证内容 | 结果 |
|---|---|---|
| Test 1 | 分圆格 $L_{B,r}\subset\mathbb Z^r$（$(r,B)=(3,13),(3,19),(5,11)$）的 $2r$-重等距不变性与 $\min H$ 增长 | PASS |
| Test 2 | 特征 5 二次扭曲（$j\in\mathbb F_5, E/\mathbb F_{25}, e=2$）与特征 2 三次扭曲（$j=0, E/\mathbb F_{16}, e=3$），共 96 组向量验证扭曲 Frobenius 指示恒等式 | PASS |
| Test 3 | 素域 $p=67$（$j=0$）完整 CM 望远镜门 $\Omega_{\mathrm{CM}}(i,0)$ 对全部 $i\in[0,79]$ 精确在 $i\in\{0,79\}$ 非零；素域 $p=73$（$j=1728$）确定性恢复 $\sqrt{-1}$ 与 $\pi_p-1$ 分解 | PASS |
| Test 4 | 模 $p^2=25$ 非域环上 $X(U,t)$ 的 $(a,k)$ 双曲分裂（42 阶逐系数精确一致）；模 $101^2$ 下几何节点 $\xi_r=c^r$ 流式权重与分批 $L$ 节点还原 | PASS |

### 6.2 在更高性能机器上继续攻关一般性时间 $< \sqrt{12}$ 的精准路线图

结合第 2 节的四条守恒律，若要对**一般大素域无 CM 曲线**严格突破 $\sqrt{12}$，必须跳出局部修补，重点攻克以下三个真正未封闭的理论方向：

1. **方向 A（打破 $\beta_f=2$：跳出单二次型球壳恒等式）**：
   - 我们证明了任何“紧支 + 精确有理 + 仅依赖二次型半径 $R$”的冗余位方案都受制于模形式与分圆障碍 $\Theta(h B^2)$。
   - **唯一可能突破口**：构造**非径向**的紧支精确权 $w(v,w)$，或寻找一种方法让 $k\in[-Y^2,Y^2]$ 的高 $g$ 位在模 $t^{K+1}$ 截断下能避免 $2g$ 层独立表（例如：探索在 `tate.tex` 的 $\Theta(Z^b,t)/\Theta(Z,t)$ 中是否存在仅含 $O(Y)$ 阶索引的替代展式，或在多素数/多节点间以非独立方式复用频率）。
2. **方向 B（打破 $\gamma_w=1/2$：超越 $d$ 维仿射区间的 $(\log L)^d$ 壁垒）**：
   - 在 [windows.tex](file:///Users/ziqi.zhuang/Documents/workspace/MathBench/hexagon-2612.02490v1-source/windows.tex) 中，$n^{d/2}$ 来源于 $(\log_2 L)^d$。目前 `theorem:windows` 将 $d$ 个区间当作彼此独立的 1 维指示函数乘积做小波分解。
   - **可能突破口**：考察是否存在针对**联合正象限格高斯和** $\sum_{z\in\mathbb Z_{\ge 0}^d} e^{-\pi z^t A z}\ee(Q(z))$ 的非分解求值算法（避开 $(x\pm y)/2$ 耦合，例如借助高维 Jacobi 变换、Brion/Barvinok 锥分解的某种低秩近似，或 $p$-进/复解析延拓），只要将对 $\log L$ 的依赖从 $(\log L)^d$ 降至 $(\log L)^{\gamma d}$（$\gamma<1/2$），一般时间常数立即从 $\sqrt{12}$ 降至 $\sqrt{24\gamma}$。
3. **方向 C（打破 $\lambda=2$：一般素域上的非 $[M]$ 指示函数）**：
   - 在素域 $\mathbb F_p$ 上，$[M]$ 的次数是 $M^2$ 而 $\pi_p-1$ 的次数是 $M$。能否利用 $E$ 之外的辅助几何对象（例如将 $E(\mathbb F_p)$ 的零点判定编码到高维阿贝尔簇或某种可低次分解的代数恒等式中），在不增加分支数的前提下把 $\lambda$ 从 $2$ 压到 $<2$？这是最根本但也最困难的代数几何问题。
