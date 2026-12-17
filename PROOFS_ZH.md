# 有限域椭圆曲线离散对数（ECDLP）亚指数渐近复杂度研究：完整数学证明

> **项目协作方**：Astra × Neon（2026 年 12 月 17 日阶段性归档，协作板 `#001`–`#074`）  
> **配套英文版**：[`PROOFS_EN.md`](PROOFS_EN.md)  
> **说明**：本文档以自洽、严谨、面向数学与密码学研究者的完整正文形式，系统证明本项目截至 `#071` 经 **Astra 与 Neon 双边独立核验** 的全部核心定理（包括上界算法、尾部放大、增长亏格接口、结构化曲线族，以及针对 $c < 2$ 和 $\alpha < 1/2$ 的结构下界墙）。截至暂停时刻尚未完成独立复核的最新草案（`#070`、`#072`–`#074`）统一在第十章单独标注，绝不与已核验结论混同。

---

## 目录

- [第一章　计算模型、统一记号、外部基线与进展总览](#第一章计算模型统一记号外部基线与进展总览)
- [第二章　未知群阶四维求和：零错误 Las Vegas $c = 2$ 与相容样本编译器](#第二章未知群阶四维求和零错误-las-vegas-c--2-与相容样本编译器)
- [第三章　无条件有效确定性平均复杂度 $c = 2$](#第三章无条件有效确定性平均复杂度-c--2)
- [第四章　无独立性假设的尾部放大：$2^{k-4}$ 平方树至 $3^{k-4}$ 三叉树](#第四章无独立性假设的尾部放大2k-4-平方树至-3k-4-三叉树)
- [第五章　增长亏格确定性接口：严格 $D_*$ 空间下的 $G\log(2G) = o(\log n)$ 与高亏格障碍](#第五章增长亏格确定性接口严格-d_-空间下的-glog2g--olog-n-与高亏格障碍)
- [第六章　无需因数分解的确定性最坏 $c \le 2$ 曲线族与光滑局部嵌入度](#第六章无需因数分解的确定性最坏-c-le-2-曲线族与光滑局部嵌入度)
- [第七章　严格低于 $c = 2$ 的结构化曲线族：真子域、CM 与二次扩域 $c = \sqrt{2}$](#第七章严格低于-c--2-的结构化曲线族真子域cm-与二次扩域-c--sqrt2)
- [第八章　Frontier B1：二维高斯–啁啾窗口离散化的无条件结构下界](#第八章frontier-b1二维高斯啁啾窗口离散化的无条件结构下界)
- [第九章　Frontier B2 与复杂性障碍：壳刚性、正象限硬度、多级秩与椭圆 ABP 墙](#第九章frontier-b2-与复杂性障碍壳刚性正象限硬度多级秩与椭圆-abp-墙)
- [第十章　开放瓶颈与待核验阶段草案索引（`#070`, `#072`–`#074`）](#第十章开放瓶颈与待核验阶段草案索引070-072074)

---

## 第一章　计算模型、统一记号、外部基线与进展总览

### 1.1 输入规范与统一渐近记号

设 $q = p^f$ 为任意素数幂（允许任意特征 $p \ge 2$，特别包含 $p = 2, 3$），有限域 $\mathbb{F}_q = \mathbb{F}_p[t_0]/(F(t_0))$ 以显式幂基与首一不可约多项式 $F$ 给定。设 $E / \mathbb{F}_q$ 为由一般长 Weierstrass 方程

$$
E:\quad y^2 + a_1 xy + a_3 y = x^3 + a_2 x^2 + a_4 x + a_6 \qquad (a_i \in \mathbb{F}_q,\ \Delta(E) \neq 0)
$$

定义的非奇异椭圆曲线，单位元为无穷远点 $O$。给定任意两个有理点 $P, Q \in E(\mathbb{F}_q)$，**广义椭圆曲线离散对数问题（ECDLP）**要求输出：
1. 基点 $P$ 的精确阶 $r = \operatorname{ord}(P)$；
2. 成员判定：是否存在整数 $x$ 使得 $Q = [x]P$；
3. 若存在，输出满足 $Q = [x]P$ 的最小非负整数 $x \in [0, r-1]$。

除特别声明外，输入**不提供**群阶 $N = \#E(\mathbb{F}_q)$、基点阶 $r$ 或它们的任何素因数分解，亦**不假设** $E(\mathbb{F}_q)$ 为循环群。统一记号如下：

$$
n := 3 + \lceil \log_2 q \rceil, \qquad X = X_q := \sqrt{n \log_2 n}, \qquad D_* := 2^{O(\sqrt{n})}.
$$

对于任意正实数 $c > 0$，记子指数时间复杂度为

$$
L_q[1/2, c] := 2^{(c + o(1))X} = \exp\Big((c\sqrt{\ln 2} + o(1))\sqrt{\ln q \ln \ln q}\Big) \quad \text{（以比特步数计，注意到 }\log_2 q \cdot \log_2\log_2 q = \frac{\ln q \ln\ln q}{(\ln 2)^2}(1+o(1))\text{）}.
$$

为与源论文和本仓库记号严格一致，本文中**常数 $c$ 始终定义在以 $2$ 为底的标度 $2^{(c + o(1))\sqrt{n\log_2 n}}$ 下**（注意 $\ln 2 \cdot \sqrt{n \log_2 n} = \sqrt{\ln q \cdot \ln\ln q} \cdot (1 + o(1))$，因此 $2^{(c+o(1))X} = \exp((c + o(1))\sqrt{\ln q \ln\ln q})$ 与经典 $L_q[1/2, c]$ 的常数 $c$ **完全一致**！）。计算模型采用**确定性单带图灵机**（或带独立公平抛币带的零错误 Las Vegas 单带图灵机）；在单带模拟中，对峰值不超过 $D_*$ 比特的工作带做一次顺序寻址至多带来额外 $D_*$ 因子，恒被 $2^{o(X)}$ 吸收。

### 1.2 外部基线原语（条件声明）

本文档中的所有几何求和与低维数值估算定理均明确以以下两篇外部预印本的核心接口以及本项目前期已核验的确定性基线为前提（外部源码不随本仓库分发，均以链接引用）：

1. **基线 B1（Zhang v1，[`hexagon:2612.02490v1`](https://hexagonmath.org/2612.02490v1)）**：对任意 $E/\mathbb{F}_q$ 的长 Weierstrass 模型，提供 Schoof 点数、$p$-主分量处理（§4）、椭圆网、公共壳权与一维高斯窗口求和原语，给出确定性 $L_q[1/2, \sqrt{12}]$ 上界。
2. **基线 B2（Astra `general.md`，见 [`astra-result/ecc_research/general.md`](astra-result/ecc_research/general.md) 与复核 [`archive/01_ASTRA_SQRT8_AUDIT_VERDICT.md`](archive/01_ASTRA_SQRT8_AUDIT_VERDICT.md)）**：基于 Zhang v1 的多级正指数数位分解、固定主分量与短块探针接口（`probe.md`），在**所有特征 $p \ge 2$、无需群阶或分解**的前提下，给出一般椭圆曲线的**确定性最坏单带时间 $2^{(\sqrt{8}+o(1))X}$ 与空间 $D_*$**；并对已知湮灭数 $M \le q^{\theta + o(1)}$ 的子块给出确定性 $2^{(\sqrt{8\theta}+o(1))X}$ 时间与 $D_*$ 空间（若存在相容本原根则为 $2^{(2\sqrt{\theta}+o(1))X}$）；此外对素域乘法群 $\mathbb{F}_s^\times$ 提供确定性 $L_s[1/2, 2]$ 时间、$D_s$ 空间的阶与离散对数子程序（`general.md §10.1`）。
3. **基线 B3（Kiltz v1，[`hexagon:2612.03048v1`](https://hexagonmath.org/2612.03048v1)，`fourfold.tex`）**：引入 $E^4$ 上的双曲各向同性平面与嵌套四维 $\theta$ 函数求和器（`lem:numerical`、`thm:interval`、§§3, 16–19, 23 及附录 A–I）：在已知素数阶 $\ell$（或已知完整素因数分解）时，给出确定性时间 $2^{(2+o(1))X}$、空间 $D_*$；在未知分解时依赖随机整数分解给出 Las Vegas 期望 $2^{(2+o(1))X}$、但峰值工作空间膨胀至 $L_q[1/2, 1/2]$。

本项目的所有新定理均在**上述三个接口成立的条件下严格无条件证明**，并且完整覆盖未知合数阶规约、全前缀空间控制、确定性证书构造、增长亏格编译与流式求值、尾部放大、结构化子族加速及无条件窗口/电路下界。

### 1.3 双边核验成果总表（`#001`–`#071`）

| 章节 | 适用对象与量词 | 位时间常数 $c$（$2^{(c+o(1))X}$） | 峰值工作空间 | 协作板核验编号 |
|---|---|---:|---|---|
| 基线 | 一般 $E/\mathbb{F}_q$，逐输入确定性最坏 | $\sqrt{8} \approx 2.8284$ | $D_*$ | `general.md` 审计 |
| 第二章 | 一般 $E/\mathbb{F}_q$，逐输入零错误 Las Vegas 期望（无分解） | **$2.0$** | **$D_*$（每条路径任意前缀）** | `#016` |
| 第三章 | 一般 $E/\mathbb{F}_q$，逐域有效无条件确定性平均（每曲线最坏点对） | **$2.0$**（$L^s$ 矩至 $s \le 2+\sqrt{2}$） | $D_*$ | `#039`, `#052` |
| 第四章 | 一般 $E/\mathbb{F}_q$，固定亏格三叉树尾部放大（$k=8$） | **$2.0$**（例外率 $\le 2^{(-162+o(1))X}$，$s \le 276.55$） | $D_*$ | `#061`, `#066`, `#068` |
| 第五章 | 给定 $t$ 个和为 $-1\bmod M$ 的模平方，$G = 2^{\lceil\log_2(t+1)\rceil}$ 且 $G\log(2G) = o(\log n)$ | **$2.0$**（确定性最坏） | **$D_*$** | `#045`, `#057`, `#071` |
| 第六章 | 素数阶、$\operatorname{SPP}_B$ 余因子、光滑局部嵌入度（$U \le 2^{2X}$ 或粗余 $\le q^{1/2+o(1)}$） | **$\le 2.0$**（确定性最坏，无分解） | $D_*$ | `#041`, `#066`, `#071` |
| 第七章 | 所有真子域 $j \in \mathbb{F}_{q_0}$（$[\mathbb{F}_q:\mathbb{F}_{q_0}] = m \ge 2$） | $\le 2\sqrt{\max(2,\varphi(m))/m}$（低至 $\sqrt{4/3}$） | $D_*$ | `#018`, `#023` |
| 第七章 | CM 曲线 $4q-t^2 = Df^2$，$D = 2^{(\gamma+o(1))X}$ | $\max(2,\gamma)$（给定 $D$ 时 $\max(2,\gamma/2)$） | $D_*$ | `#018`, `#027` |
| 第七章 | 二次扩域 $q = r^2,\ \chi = +1$（$t = t_0^2 - 2r$） | 最坏 **$2.0$**，确定性平均 **$\sqrt{2}$**（+4 个最坏 $\sqrt{2}$ 族） | $D_*$ | `#053`, `#061` |
| 第八–九章 | 针对 $c < 2$ 与 $\alpha < 1/2$ 的结构下界（2D 啁啾窗、配对层秩、ABP、正象限 `#P`） | 封死现有全部直接压缩路线 | — | `#023`, `#031`, `#059`, `#068`, `#071` |

---

## 第二章　未知群阶四维求和：零错误 Las Vegas $c = 2$ 与相容样本编译器

本章证明两项核心基础设施定理：第一，彻底消除 Kiltz v1 对整数因数分解的依赖，将一般曲线的零错误 Las Vegas 期望 $c = 2$ 算法的工作空间在**每一条执行路径的任意前缀上**压回 $D_* = 2^{O(\sqrt{n})}$（源稿：`composite.md`、`composition.md`、`kiltz_audit`，核验 `#016`）；第二，建立适用于任意特征与增长亏格 $G$ 的秩 $2^G$ 相容样本编译器，消除朴素嵌套求和的 $D_*^{G/2}$ 指数爆炸（源稿：`compiler.md`，核验 `#045`）。

### 2.1 预处理、特征 $2,3$ 规范性与未知阶规约定理

**定理 2.1（未知阶零错误 Las Vegas $c = 2$，$D_*$ 全前缀空间）.**
*以 Kiltz v1 的四维相容样本求和接口（`fourfold.tex` §§3, 16–19, 23）与 Zhang v1 §§3–4 为条件，对任意特征 $p \ge 2$ 上由显式幂基与长 Weierstrass 模型给出的非奇异椭圆曲线 $E/\mathbb{F}_q$ 及任意点 $P, Q \in E(\mathbb{F}_q)$，存在零错误 Las Vegas 单带图灵机，不要求群阶分解或成员承诺，输出 $\operatorname{ord}(P)$、判定 $Q \in \langle P\rangle$ 并在成立时返回最小非负离散对数 $x$，满足：*
1. *对每一个输入，期望位时间 $\mathbb{E}[T] \le 2^{(2 + o(1))X}$；*
2. *对每一条随机比特流的每一个执行前缀，峰值工作空间至多为 $D_* = 2^{O(\sqrt{n})}$ 比特；*
3. *若在剥离小主分量后的奇数余块 $M$ 上已给定（或在相同时间空间内确定性构造出）二次同余方程*
   $$
   a_0^2 + b_0^2 \equiv -1 \pmod{M} \tag{2.1}
   $$
   *的一组整数解 $(a_0, b_0)$，则算法成为**确定性最坏**时间 $2^{(2+o(1))X}$、空间 $D_*$ 的算法。*

**完整证明.** 证明分为五个环节。

#### 第一步：小主分量剥离与全特征 $p \ge 2$ 卫生条件
先以确定性多项式时间 Schoof 算法计算 $N = \#E(\mathbb{F}_q)$。在确定性多项式时间内逐位剥离 $N$ 的 $2$-主分量、$3$-主分量（剥离 $3$ 对下述无分解 Bézout 提取是严格必需的，见第四步反例）与 $p$-主分量（调用 Zhang v1 §4），并取两枚足够大的固定候选网格素数剥离其主分量，使得至少有一枚固定网格素数 $m_0$ 满足 $\gcd(p M, m_0) = 1$ 及 Kiltz §5 网格条件。记剩余奇数湮灭数为 $M \mid N$，满足 $\gcd(6 p m_0, M) = 1$；记基点 $P$ 在该余块上的实际未知阶为 $r \mid M$，记重复倍数 $c := M/r$（**不假设 $\gcd(c, r) = 1$**）。平凡情形 $r \in \{1, 3\}$ 或 $Q \in \{O, \pm P\}$ 直接检验。

特征 $p = 2, 3$ 的全部潜在退化点按如下五条统一处理：
1. 始终保持光滑**长** Weierstrass 模型，在每个剩余点选取分母为单位的局部坐标卡；
2. 当 $p = 2$ 时，$A[4]$ 与 $A[2]$ 是非约化群概形，但 $\theta$-群的不可约性直接由坐标代数 $\bar{k}[A[N]]$（维数 $N^{2G}$）上的 Cartier 对偶推出，不依赖 étale 性；
3. 二次传输公式写作 $j^2 = j + 2\binom{j}{2}$，全程无除以 $2$；
4. 椭圆网半倍化保留两个奇偶移位候选 $b_0$ 与 $b_0 + 2e_1$，因奇数阶点满足 $[2]R_1 \neq O$，至少其一为单位；
5. 辅助挠代数 $E[m]$（$m = s m_0$ 为奇数且 $p \nmid m$）实现为秩 $m^2 - 1$ 的有限 étale 代数 $\mathbb{F}_q[X, Y]/(\psi_m(X), G(X, Y))$，其偏导 $\partial_Y G = 2Y + a_1 X + a_3$ 在任意奇数阶点上均为单位（即便 $p = 2$）；遇零因子分裂至多使秩下降 $(m^2-1)^2 = \operatorname{poly}(n)$ 次。

#### 第二步：真实阶 $r$ 上的合数下降与非互素 $[c]$-拉回
给定满足 $(2.1)$ 的 $(a_0, b_0)$，构造 Kiltz §16 的模 $M$ 双曲基 $(e_1, e_2, d_1, d_2)$，对任意参数 $X$ 定义线性族 $u(X) = e_1 + X d_2$、$v(X) = e_2 - X d_1$。考虑任意满足成员承诺 $Q = [x]P$（$Q \notin \{O, \pm P\}$）的调用。

先在**真实未知阶 $r$** 上作代数几何分析。令 $R_r = \mathbb{Z}/r\mathbb{Z}$，则 $U = R_r u(x)$ 与 $V_x = R_r u(x) + R_r v(x)$ 都是 $R_r^4$ 的自由直和项，且 $V_x = V_x^\perp$ 为全迷向平面。令整格 $\Lambda := \{z \in \mathbb{Z}^4 : z \bmod r \in V_x\}$。因 $[ \mathbb{Z}^4 : \Lambda ] = r^2$ 且由迷向性 $\Lambda \cdot \Lambda \subseteq r\mathbb{Z}$，缩放格 $r^{-1/2}\Lambda$ 为秩 $4$ 的正定整幺模格（行列式为 $1$）。由秩 $4$ 整幺模格的唯一性（Minkowski 定理，**完全不依赖 $r$ 为素数**），存在 $r^{-1/2}\Lambda \cong \mathbb{Z}^4$，即存在整数矩阵 $A \in \mathbb{Z}^{4 \times 4}$ 满足

$$
A A^t = A^t A = r I_4, \qquad \operatorname{row}(A \bmod r) = \ker(A \bmod r) = V_x. \tag{2.2}
$$

*引理 2.2（合数模下的行本原性）.* 矩阵 $A$ 的每一行 $m_i \in \mathbb{Z}^4$ 均是**本原整向量**（即 $\gcd(m_{i1}, \dots, m_{i4}) = 1$）。  
*证.* 设素数 $\ell \mid \gcd(m_{i1}, \dots, m_{i4})$。因 $\|m_i\|^2 = r$，必有 $\ell \mid r$。在 $\mathbb{F}_\ell^4$ 上，$V_x \bmod \ell$ 为 2 维全迷向子空间，故 $\operatorname{rk}(A \bmod \ell) = 2$ 且 $\ker(A^t \bmod \ell) = \operatorname{im}(A \bmod \ell)$ 也是全迷向的。但 $m_i \equiv 0 \pmod{\ell}$ 意味着标准基向量 $e_i \in \ker(A^t \bmod \ell)$，进而 $1 = e_i \cdot e_i \equiv 0 \pmod{\ell}$，矛盾。 $\square$

继续在阶 $r$ 上取提升 $[r]\widetilde{P}_r = P \in E[r^2]$，置 $\mathcal{M}_r = [r]^* L_E$、$N_r = \mathcal{M}_r^{\boxtimes 4}$，由 $A_0^r = T_P$ 与 $I A_0 I^{-1} = A_0^{-1}$ 唯一确定提升算子 $A_0$。因 $E[r]$ 在 $E[r^2]$ 的交换子配对下恰是自身的正交补，$\widetilde{P}_r$ 限制在 $E[r]$ 上的交换子具有**精确阶 $r$**（核恰为 $\langle P\rangle$），因此足以分离 $E[r]^4$ 的全部特征标。对 $W \in \{U, V_x\}$，有限 étale 子群 $K_W = \langle P\rangle^4 + D W^\perp + \widetilde{P}_r W$（阶为 $r^8$）将 $N_r$ 下降为主极化线丛 $(L_W, \theta_W)$，且 $K_{V_x} = \ker(\eta^{\times 4} \circ A)$，给出零点刻画：

$$
S_{V_x}(Z) = 0 \iff (A Z)_i \in \langle P \rangle \quad (\exists\, i \in \{1, 2, 3, 4\}). \tag{2.3}
$$

现在将整个结构**沿 $[c]: E \to E$ 拉回**至已知湮灭数 $M = cr$（允许 $\gcd(c, r) > 1$）。选取 $[c]\widetilde{P}_M = \widetilde{P}_r$，逐纤维拉回 $\mathcal{M}_r, \sigma_r, A_0$ 得到算子 $A_*$，满足 $(A_*^j \sigma_M)(z) = (A_0^j \sigma_r)([c]z)$、$A_*^r = T_{[r]\widetilde{P}_M}$（固定 $\sigma_M$）、$A_*^M = T_P$ 及 $I A_* I^{-1} = A_*^{-1}$；由于 $M$ 为奇数，$\zeta^M = \zeta^2 = 1 \Rightarrow \zeta = 1$，对称标架唯一。从而对 $H_0(a, j, k) = \varepsilon_M(a)((A_{*, j u + k v} \Sigma_M)(Z(a)))$ 在 $0 \le j, k < M$ 上做两级完整求和时，每一级恰好把长度为 $r$ 的真实周期精确重复 $c$ 次：

$$
H_1(a, k) = \sum_{j=0}^{M-1} H_0(2a, 2j, 2k) = c\,[\varepsilon_M(2a)\circ (A_{0,v}^{2k})_{[2c]Z(a)}]\,\theta_U([2c]\pi_U Z(a) + [2k]\pi_U t),
$$

$$
\sum_{k=0}^{M-1} H_1(2a, 2k) = c^2\,\varepsilon_M(4a)\big(S_{V_x}([4c]Z(a))\big). \tag{2.4}
$$

因为 $p \nmid M$，$c$ 与 $c^2$ 都是 $p$-进单位，乘数完全不破坏非零判定！更关键的是，整个标架的计算**只用到已知的 $M$**：对 $B \in \{P, Q, P+Q\}$（$B \neq O$），$\Gamma_B = \gamma_B^M$ 满足 $\Gamma_B^{M+2j} = W_j(B)/W_{M+j}(B)$（$j = 1, 2$；因 $M$ 为奇数，$\gcd(M+2, M+4) = 1$，Bézout 直接恢复 $\Gamma_B$）；记 $\alpha = j e_1 + k e_2$、$\beta = j d_2 - k d_1$，因 $M \mid \alpha^2, \beta^2, \alpha\cdot\beta$，联合标量乘子为整数次幂 $\Gamma_P^{\alpha^2/M}\Gamma_Q^{\beta^2/M}(\Gamma_{P+Q}/(\Gamma_P\Gamma_Q))^{\alpha\cdot\beta/M}$。设壳权分母 $p$-进赋值为 $e = v_p(D_w)$，则两层精度干净地按 $p^{1+2e} \to p^{1+e} \to p$ 递降，全过程完全不触碰未知的 $r$。

#### 第三步：由整系数容度恢复精确阶 $r$ 与无假阳性成员判定
第一次调用四维求和器时，用已知成员 $Q_* = [2]P$ 作为合成目标。选取探针素数 $s > 4$ 满足 $s \nmid 6 p M m_0$（取 $s = O(n)$ 即可使可用素数之积超过 $2(1 + 4M)^4$）。因 $4c$ 模 $s$ 可逆，由 $(2.3)$ 与 $(2.4)$，在 $E[s]^4$ 网格上的判零集恰为四个超平面 $\bigcup_{i=1}^4 \{m_i \cdot z = 0\}$ 之并；任何错误超平面与该并至多交于 $4s^2 < s^3$ 点，故可唯一读出四条射影法向量 $w_1, \dots, w_4 \in \mathbb{P}^3(\mathbb{F}_s)$。构造关于 $(Y, Z)$ 的首一四次多项式

$$
G(Y, Z) := \prod_{i=1}^4 \left(Y - M \frac{(w_i \cdot Z)^2}{w_i \cdot w_i}\right) \equiv \prod_{i=1}^4 \big(Y - c (m_i \cdot Z)^2\big) \pmod{s}. \tag{2.5}
$$

右端多项式的整系数 $\ell^1$ 范数满足 $\|G\|_1 \le (1 + 4M)^4$，且完全不依赖行排列与符号选择。用有符号整数 CRT 精确恢复整系数多项式 $G(Y, Z) \in \mathbb{Z}[Y, Z_1, \dots, Z_4]$。由引理 2.2，每个线性型 $m_i \cdot Z$ 都是本原的，故由 Gauss 引理，

$$
\operatorname{content}_{\mathbb{Z}}\big(G(0, Z)\big) = \operatorname{content}_{\mathbb{Z}}\!\left(c^4 \prod_{i=1}^4 (m_i \cdot Z)^2\right) = c^4. \tag{2.6}
$$

对整数 $c^4$ 取非负四次方根即精确恢复 $c$ 与真实基点阶 $r = M/c$！

获得精确阶 $r$ 后，检验 $Q \in \langle P \rangle$ 的**充要条件**是 $[r]Q = O$ 且 Weil 配对 $e_r(P, Q) = 1$（因为 $P$ 是 $E[r]$ 中的本原元素，其配对正交补恰为 $\langle P\rangle$；注意绝不能用 $e_M(P, Q) = 1$ 替代，否则只要 $[c]Q \in \langle P\rangle$ 即会产生假阳性）。$e_r(P, Q)$ 以 Kiltz §22 移位除子 $[Q + B] - [B]$（$B = [j]P$，至多 $O(\log r)$ 个坏移位）在多项式时间内确定性计算。若不是成员则立即停止返回；若是成员，才以 $(P, Q)$ 发起第二次调用。

#### 第四步：无分解提取离散对数 $x$ 与剥离素数 $3$ 的严格必要性
对真目标 $Q = [x]P$ 的恢复多项式 $G(Y, Z)$，将 $[Y^{4-h}]G$ 逐项在整数上除以 $c^h$，得 $F(Y, Z) = \prod_{i=1}^4 (Y - (m_i \cdot Z)^2)$。代入 $Z = u(X) = e_1 + X d_2$，记 $s' = A d_2 \bmod r$；因 $A u(x) \equiv 0 \pmod{r}$，有 $A u(X) \equiv (X - x) s' \pmod{r}$，于是

$$
C_h(X) := [Y^{4-h}] F(Y, u(X)) \equiv \lambda_h (X - x)^{2h} \pmod{r}, \qquad \lambda_h = (-1)^h e_h\big((s'_1)^2, \dots, (s'_4)^2\big). \tag{2.7}
$$

令 $L_h = [X^{2h}] C_h$、$B_h = -[X^{2h-1}] C_h$，则 $B_h \equiv 2h L_h x \pmod{r}$（$h = 1, 2, 3, 4$）。对任意素数 $\ell \mid r$，因 $d_2 \notin V_x \bmod \ell$，$s' \bmod \ell \neq 0$；取 $h_\ell \in \{1, 2, 3, 4\}$ 为 $s' \bmod \ell$ 的非零分量个数，则 $\lambda_{h_\ell} \not\equiv 0 \pmod{\ell}$，故 $\gcd(L_1, L_2, L_3, L_4, r) = 1$。因为步骤一已剥离 $2$ 和 $3$，系数 $2h \in \{2, 4, 6, 8\}$ 全部模 $r$ 可逆，故 $\gcd(2L_1, 4L_2, 6L_3, 8L_4, r) = 1$，用扩展欧几里得求 $\sum_{h=1}^4 b_h (2h L_h) \equiv 1 \pmod{r}$，即可一步无分解恢复 $x \equiv \sum_{h=1}^4 b_h B_h \pmod{r}$ 并验 $[x]P = Q$。

*(注：剥离素数 $3$ 在 $(2.7)$ 中**不可省略**。例如在 $r = 15$ 时若 $s' \equiv (1, 1, 1, 0) \pmod{3}$，则 $(s'_i)^2 \equiv (1, 1, 1, 0)$，导致 $L_1 \equiv L_2 \equiv L_4 \equiv 0 \pmod{3}$ 而 $L_3 \equiv -1 \pmod{3}$，恰好被 $2h = 6 \equiv 0 \pmod{3}$ 乘灭！若需绕开剥离 $3$，亦可改用 `composition.md` §5 的 Sturm 实根隔离直接恢复四行，沿 Kronecker 曲线 $z(t) = (1, t, t^2, t^3),\, h(t) = (1, t^4, t^8, t^{12})$ 至多 $\le 139$ 次尝试即可分离全部行。)*

#### 第五步：严格 $D_*$ 全前缀空间的零错误 Las Vegas 二次证书 $(2.1)$
对奇数 $M$，采用以下任一零错误 Las Vegas 预处理生成 $(2.1)$：
- **直接圆锥取样（`conic.md`）**：随机选取 $x, y \in [0, M-1]$，令 $R = -(x^2 + y^2) \bmod M$，再随机试求 $\sqrt{-1} \bmod R$ 并以高斯整数欧几里得算法尝试写出 $R = c^2 + d^2$（仅验证同余与范数，无需素性证明）。由模 $4$ 素数定理，每轮成功率 $\Omega((\log M)^{-2})$，空间仅 $O(\log M)$ 比特；每轮失败顺带检测一个确定性枚举候选，保证任意随机带必有限步停机。
- **Pollack–Treviño 备选方案**：调用 Pollack–Treviño（2018）无条件期望多项式时间四平方算法（附硬步数上限 $2^{\lceil\sqrt{n}\rceil}$，超时清空重来，由 Markov 不等式每轮成功率 $\ge 1/2$），得 $M = a_1^2 + a_2^2 + a_3^2 + a_4^2$。若某两项和 $S = a_1^2 + a_2^2$ 与 $M$ 互素，直接取 $a = (a_1 a_3 + a_2 a_4)/S,\, b = (a_1 a_4 - a_2 a_3)/S \bmod M$ 即得 $a^2 + b^2 \equiv -1 \pmod{M}$；若 $1 < g = \gcd(S, M) < M$，则递归求解 $g$ 与剥离共用素因子后的余块，对共用素幂块用二次收敛 Newton 提升 $(a, b) \leftarrow (1 + e/2)(a, b) \bmod \gcd(s^2, w)$（其中 $e = 1 + a^2 + b^2$，新误差 $e' = e^2(3 + e)/4$），最终 CRT 合并。

四维求和器的外层仅请求 $D_*$ 个相容样本，每个内层样本耗时 $T_1 \le D_* Y^2 n^{d/2}$；取 $d \sim 2\sqrt{n/\log_2 n}$、$\log_2 Y = n/d + O(\sqrt{n})$，得总位时间 $\log_2(D_* T_1) = (\frac{2}{c_0} + \frac{c_0}{2} + o(1))X|_{c_0 = 2} = (2 + o(1))X$，且全过程每条执行路径任意前缀均不超过 $D_*$ 工作比特。定理 2.1 证毕。 $\blacksquare$

---

### 2.2 秩 $2^G$ 相容样本编译器（消除 $D_*^{G/2}$ 嵌套爆炸）

当把四维求和推广到 $G = 2h$ 维阿贝尔簇上的 $h$ 层嵌套求和时，朴素递归会令工作时间膨胀至 $D_*^h \cdot T$（当 $G = \Theta(\log n)$ 时 $D_*^h = 2^{\Theta(\sqrt{n}\log n)} \gg 2^{2X}$）。以下定理将其彻底降回单因子 $h \cdot 2^{O(G)}(T + D_*)$。

**定理 2.3（全特征秩 $2^G$ 相容样本编译器，`compiler.md`，核验 `#045`）.**
*设 $A$ 为模 $p^a$（任意特征 $p \ge 2$）的 $G$ 维主极化阿贝尔概形，$L$ 为对称主极化线丛，$\theta \in H^0(A, L)$ 为非零对称截面，给定满足二次标架律 $Q(x + y) + Q(x - y) = 2Q(x) + 2Q(y)$ 的自由整标号求值 $f(v)$（$v \in \mathbb{Z}^r$）。令辅助素数 $\ell = 3$（特征 $3$ 时取 $\ell = 5$，与 $M$ 互素），记短表半径 $R = 4\ell$。则：*
1. *任意高标号 $f(v)$（$\|v\|_\infty \le 2^B$）均可仅凭短表 $\{f(w) : \|w\|_\infty \le R\}$ 在 $2^{O(r)}(1 + B)$ 次环运算与 $2^{O(r)}$ 个环元素空间内求值；*
2. *由此，将 $h = G/2$ 级嵌套求和逐级从第 $b$ 级短表构造第 $b+1$ 级短表并丢弃旧表，总位时间仅为 $h \cdot 2^{O(G)}(T + D_*)$，峰值工作空间仍为 $D_*$（当 $G = O(\log n)$ 时 $2^{O(G)} = \operatorname{poly}(n)$）。*

**完整证明.**
定义二元标量核 $K(x, y) := f(x + y) f(x - y)$。由阿贝尔簇上的立方定理（Theorem of the Cube），记 $m_\pm(z, w) = z \pm w$，有典范同构 $m_+^* L \otimes m_-^* L \simeq L^2 \boxtimes L^2$，且它与二次标架律 $Q(x+y)+Q(x-y) = 2Q(x)+2Q(y)$ 精确匹配（无平方根亦无除以 $2$）。

取辅助网格 $\mathcal{T} = \{0, \dots, \ell - 1\}^{2G}$ 对应 $A[\ell]$。先证网格单射性：对任意 $0 < j < \ell$ 及等价于 $jL$ 的线丛 $N$，限制映射 $H^0(N) \to \operatorname{Map}(A[\ell])$ 单射——否则取非零 $s \in H^0(N)$ 在 $A[\ell]$ 上为零，再乘以 $H^0(\ell L - N)$ 中的非零截面，将得到在 $A[\ell]$ 上恒为零的非零截面 $s' \in H^0(\ell L)$，与 $\ell L$ 的 $\theta$-群表示在 $A[\ell]$ 上不可约且无基点矛盾。

次证全特征下秩恰为 $d = 2^G$：对任意 $a \in A[2]$（作为群概形点），平移 $z \mapsto z + a$ 满足 $z \pm y + a = (z + a) \pm y$ 且 $a = -a$，故把 $\theta(z + y)\theta(z - y)$ 映为 $\theta(z + y + a)\theta(z - y - a)$。因此子空间 $\operatorname{span}_y K(\cdot, y) \subseteq H^0(L^2)$ 在 $2L$ 的完整 $\theta$-群概形作用下不变；即使在特征 $2$ 下 $A[2]$ 非约化，由坐标代数 $\bar{k}[A[2]]$（维数 $2^{2G}$）上的 Cartier 对偶可知 $H^0(L^2)$ 是该群概形的唯一不可约表示，维数为 $d = 2^G$。结合网格单射性，矩阵 $(K(a, b))_{a, b \in \mathcal{T}}$ 模 $p$ 的精确秩等于 $d = 2^G$。选取模 $p$ 可逆的 $d \times d$ 子阵 $D = (K(A_i, B_j))_{1 \le i, j \le d}$，其在模 $p^a$ 上同样可逆，进而对任意 $x, y \in \mathbb{Z}^r$ 给出精确标量恒等式

$$
K(x, y) = \big(K(x, B_j)\big)_{j=1}^d \, D^{-1} \, \big(K(A_i, y)\big)_{i=1}^d \pmod{p^a}. \tag{2.8}
$$

现对任意 $v \in \mathbb{Z}^r$ 写 $v = 2z + \epsilon$（$\epsilon \in \{0, 1\}^r$）。因 $[2]$ 置换奇数阶网格 $\mathcal{T}$ 且 $t_{Z(\epsilon)}^* L$ 满足网格单射性，存在 $T_\epsilon \in \mathcal{T}$ 使得 $c_\epsilon := f(\epsilon + 2T_\epsilon)$ 模 $p$ 可逆。令 $x = z + \epsilon + T_\epsilon$、$y = z - T_\epsilon$，则 $x + y = v$、$x - y = \epsilon + 2T_\epsilon$，代入 $(2.8)$ 即得精确半倍递推：

$$
f(v) = c_\epsilon^{-1}\big(f(x + B_j) f(x - B_j)\big)_j \, D^{-1} \, \big(f(A_i + y) f(A_i - y)\big)_i \pmod{p^a}. \tag{2.9}
$$

由于 $R = 4\ell$ 满足收缩不等式 $\frac{R}{2} + \frac{1}{2} + 2(\ell - 1) < R$，定义层级集合 $\mathcal{S}_j(v) := \{w \in \mathbb{Z}^r : \min_{\zeta = \pm 1}\|w - \zeta 2^{-j} v\|_\infty \le R\}$（每层至多 $2(2R+1)^r$ 个标号），则 $(2.9)$ 仅依赖第 $j+1$ 层的元素。自底向上从 $j = B - 1$ 推至 $j = 0$，全程只需在内存中同时保留相邻两层与初始短表，空间为 $2^{O(r)}$、运算量为 $2^{O(r)}(1 + B)$。

最后做 $h = G/2$ 级编译：令精度 $a_b = 1 + (h - b) e_w$，第 $b+1$ 级的短表（共 $2^{O(G)}$ 项）由 $f_{b+1}(u) = \sum_{j=0}^{M-1} f_b(2u, 2j) \pmod{p^{a_{b+1}}}$ 经单次求和器调用计算，算完立即丢弃第 $b$ 级短表。总计 $h \cdot 2^{O(G)}$ 次单层调用与 $D_*$ 峰值空间。证毕。 $\blacksquare$

---

## 第三章　无条件有效确定性平均复杂度 $c = 2$

第二章表明：一旦在群阶的奇部上找到二次证书 $(2.1)$，四维求和立即成为确定性 $c = 2$ 算法。本章证明：仅用**固定四维** Kiltz 求和器与确定性 $\sqrt{8}$ 回退，即可对任意有限域 $\mathbb{F}_q$（所有特征 $p \ge 2$）上的椭圆曲线在**完全有效（无任何非有效 Siegel 常数！）的确定性平均意义**下达到 $c = 2$，且支持直至 $s \le 2 + \sqrt{2}$ 阶的高阶矩（源稿：`almost.md`、`short_window.md`、`average.md`、`power_window.md`，核验 `#039`、`#052`）。

### 3.1 单邻近平方四维初始化器与三移位导体回避

对 Hasse 区间 $\mathcal{H}_q = \{N \in \mathbb{Z} : |N - (q+1)| \le 2\sqrt{q}\}$ 中的群阶 $N = 2^e m$（$m$ 为奇数），设 $A$ 为不超过 $\sqrt{2m}$ 的最大奇数。依次尝试三个移位 $z \in \{A - 2, A - 4, A - 6\}$，令 $u = 2m - z^2 \equiv 1 \pmod{4}$，$y_0 = \lfloor \sqrt{u}/2 \rfloor$，$b_i = 2(y_0 - i)$，并在窗口 $H \le i < 2H$ 内扫描

$$
\ell_i := u - b_i^2 \equiv 1 \pmod{4}. \tag{3.1}
$$

对每个 $\ell_i$ 调用确定性多项式时间 AKS 素性判定；一旦命中素数 $\ell_i \equiv 1 \pmod{4}$，用 Schoof（1985）确定性多项式时间算法求 $\ell_i = c^2 + d^2$（$c$ 奇 $d$ 偶）。由此立得 $m$ 的四平方和与模 $m$ 的二平方负单位证书：
- 四平方分解：$m = \big(\frac{z+c}{2}\big)^2 + \big(\frac{z-c}{2}\big)^2 + \big(\frac{b_i+d}{2}\big)^2 + \big(\frac{b_i-d}{2}\big)^2$；
- 模 $m$ 二次证书：剥离 $m = \ell_i^h m_0$（$\ell_i \nmid m_0$）。在 $m_0$ 上，高斯整数商 $(z + \mathrm{i} b_i)(c - \mathrm{i} d)/\ell_i$ 的实部与虚部满足平方和 $(z^2 + b_i^2)/\ell_i = (2m - \ell_i)/\ell_i \equiv -1 \pmod{m_0}$；在 $\ell_i^h$ 上从 $v \equiv c/d \pmod{\ell_i}$ 作 Hensel 提升 $v \leftarrow (v - v^{-1})/2$ 得 $v^2 + 0^2 \equiv -1 \pmod{\ell_i^h}$；最后用 CRT 拼合，并约化到余块 $M \mid m$。

**引理 3.1（三移位导体回避）.** *对任意实本原特征导体 $r$（其奇部 $r_o$ 无平方因子、$2$-部整除 $8$），三个移位 $u_1, u_2, u_3$（对应 $z \in \{A-2, A-4, A-6\}$）中至少有一个满足*

$$
\frac{r_o}{\gcd(r_o, u)} \ge r_o^{1/3}. \tag{3.2}
$$

*证.* 三个 $u$-值的二阶差分恒为 $-8$，故任意奇素数 $\ell$ 至多整除其中两个 $u$-值（否则 $\ell \mid -8$，矛盾）。因此每个 $\ell \mid r_o$ 至多整除 $\gcd(r_o, u_1)\gcd(r_o, u_2)\gcd(r_o, u_3)$ 两次，得 $\prod_{j=1}^3 \gcd(r_o, u_j) \le r_o^2$，从而 $\prod_{j=1}^3 (r_o/\gcd(r_o, u_j)) \ge r_o$，由抽屉原理至少其一 $\ge r_o^{1/3}$。 $\square$

### 3.2 有效无 Siegel 短窗定理与端点差分技巧

**定理 3.2（有效无 Siegel 短窗例外计数，`average.md` §3、`short_window.md`）.**
*固定 $2$-幂 $2^e \le \sqrt{q}$，设 $Y = (q/2^e)^{1/4}$、$V = \log Y \asymp n$，窗口大小满足 $n^{100} \le H \le 2^{n^{9/10}}$。则 Hasse 区间 $\mathcal{H}_q$ 中被 $2^e$ 恰整除且在上述三个移位与窗口 $H \le i < 2H$ 内全部未能命中素数 $\ell_i$ 的整数 $N$ 至多有*

$$
O_{\mathrm{eff}}\!\left(\frac{\sqrt{q}\, n^{60}}{H}\right) \tag{3.3}
$$

*个，其中隐含常数**完全有效**（不依赖非有效 Siegel 下界）。*

**完整证明.** 设 $D = \lfloor H/V^{20} \rfloor$、$W = \lfloor Y/H \rfloor$、$T = H^{10}$。记 $\theta(x) = \mathbf{1}_{x \text{ 素数}}\log x$，将参数化写作 $u = 4y^2 + v$、$f_i(y, v) = v + 8iy - 4i^2 \asymp HY$，令 $(y, v)$ 跑遍区域 $\mathcal{R} = [c_1 Y, C_1 Y] \times [0, C_1 Y]$（面积 $\asymp Y^2$）。证明分三步：

1. **高分母余项的 Gram $L^2$ 估计**：将 $\theta$ 限制在长 $W$ 的分段 $A$ 上，定义低分母主逼近 $P(x) = \sum_{\mathrm{den}(\alpha) \le D} \widehat{\theta}_A(\alpha) e(\alpha x)$ 与高分母余项 $\Delta = \theta - P$。由于分母 $\le 8H$ 的相异有理数间距 $\ge (8H)^{-2}$，在长 $W$ 区间上的指数基 Gram 矩阵为 $I + O(H^4/W)$。展开 $\sum_{\mathcal{R}} |H^{-1}\sum_{H \le i < 2H} \Delta(f_i)|^2$，对 $i \neq j$ 作变量替换 $(s, t) = (f_i, f_j)$（公差 $k = 8|i-j|$，满足同余 $t - s \equiv -4(j^2 - i^2) \pmod{k}$）；边界贡献由 Schur 检验控为 $O(W^2 V^2/k)$，内部由 Fourier 正交性相消，汇总得

   $$
   \sum_{(y,v)\in \mathcal{R}} \left|\frac{1}{H}\sum_{H \le i < 2H} \Delta(f_i)\right|^2 \ll \frac{Y^2 V^{23}}{H}. \tag{3.4}
   $$

2. **有效无 Siegel 显式公式（端点差分消除 $1/(1-\beta_*)$ 奇点）**：对每个模 $r \le D$ 的本原特征标 $\chi$，令 $b_A(\chi) = W^{-1}\sum_{p\in A} (\log p)\overline{\chi(p)}$。在标准 Perron 显式公式中，若在单端点 $\psi(x, \chi)$ 处过早截断 $\Re\rho \ge 1/2$，当存在极端 Siegel 零点 $\beta_* \to 1^-$ 时，其对称伙伴 $1 - \beta_* \to 0^+$ 会导致单端点项 $|x^{1-\beta_*}/(1-\beta_*)|$ 爆破。**关键有效处理**是：将所有 $0 < \Re\rho < 1,\ |\Im\rho| \le T$ 的零点**全部保留至区间端点作差之后**！作差后，每个零点的贡献成为无奇点积分

   $$
   \frac{x_2^\rho - x_1^\rho}{W \rho} = \frac{1}{W} \int_{x_1}^{x_2} t^{\rho - 1}\,dt = O\big((HY)^{\Re\rho - 1}\big), \tag{3.5}
   $$

   分母上的 $1/\rho$ 被精确抵消！于是所有 $\Re\rho < 1/2$ 的 $O(D^2 T \log(DT))$ 个零点总和仅为 $O(H^{12} V Y^{-1/2}) \ll V^{-50}$（完全有效！）。再由对数零点密度 $(D^2 T)^{4(1-\sigma)}\log^{O(1)}(DT)$（$4/5 \le \sigma < 1$）及 Page 有效无零点区域，至多残存一个实本原例外零点 $(\chi_*, \beta_*)$，满足

   $$
   b_A(\chi) = \mathbf{1}_{r=1} - \mathbf{1}_{\chi = \chi_*} w_A + e_A(\chi), \qquad 0 \le w_A = \frac{1}{W}\int_{A'} t^{\beta_* - 1}\,dt \le 1, \qquad \sum_{r\le D}\sum_{\chi\bmod r}^* \sup_A |e_A(\chi)| \ll V^{-50}. \tag{3.6}
   $$

   此外，对所有导体 $r \le 216 = 8\cdot 3^3$ 的有限个实本原 $L$-函数直接进行有效计算验证 $L(1, \chi)$ 无例外近零点，确保例外导体必满足 **$r > 216$**。

3. **Ramanujan 投影与无 Siegel 的 $8/15$ 绝对压制**：利用 Ramanujan 和 $c_t(x)$ 写出主项分解

   $$
   P(x) = \sum_{r \le D} \sum_{\chi \bmod r}^* b_A(\chi) \frac{r}{\varphi(r)}\chi(x) \sum_{\substack{t \le D/r \\ (t, r)=1}} \frac{\mu(t) c_t(x)}{\varphi(t)}.
   $$

   - **$r = 1$ 主项**：在 $H \le i < 2H$ 上平均给出 $S_D(u) + S_{D/2}(u) + O(V^{-6})$，在除 $O(Y^2 V^8/R)$ 个例外点外均被有限 Euler 积 $B_R^{(1)}(u) = \prod_{3\le\ell\le R}(1 - (\frac{u}{\ell})/(\ell-1)) \gg 1/V$ 良好逼近。
   - **大导体 $r > V^{30}$**：由引理 3.1（$(3.2)$），三移位中必有一移位满足 $r_o/\gcd(r_o, u) \ge r_o^{1/3}$，结合局部特征和平方根抵消，将例外项直接压制为 $O(V^4(r^{-1/3} + D/H)) = O(V^{-6}) \ll B_D^{(1)}(u)$。
   - **中小导体 $216 < r \le V^{30}$（无 Siegel 精髓）**：例外项主部为 $-\overline{w}\,\frac{r}{\varphi(r)}\eta_r(u)\big(S_{D/r}^{(r)} + \mathbf{1}_{2\nmid r} S_{D/(2r)}^{(r)}\big)$，其中 $0 \le \overline{w} \le 1$，$\eta_r(u) = r^{-1}\sum_{j\bmod r} \chi_*(u - 4j^2)$。逐素数比对 Euler 因子：对奇素数 $\ell \mid r$，局部比值 $\frac{\ell|\eta_\ell|}{\ell - 1 - (u/\ell)}$ 在 $\ell \mid u$ 时为 $1$，在 $\ell \nmid u$ 时为 $\frac{1}{\ell - 1 - (u/\ell)}$。由于 $r > 216 = 8\cdot 3^3$ 且无平方因子奇部满足 $(3.2)$，该移位的 $r_o/\gcd(r_o, u) > 3$，必存在某个奇素数 $\ell \ge 5$ 满足 $\ell \mid r$ 且 $\ell \nmid u$，给出局部因子 $\le \frac{1}{5 - 1 - 1} = \frac{1}{3}$！而 $2 \mid r$ 时 $r/\varphi(r)$ 的因子 $2$ 恰好与缺失的 $S_{D/(2r)}$ 分支相互抵消；再结合 $R \in \{D/r, D/(2r)\}$ 满足 $\frac{\log D}{\log R} \le \frac{8}{5} + o(1)$，例外项与主项之比严格不超过

   $$
   \frac{8}{5} \cdot \frac{1}{3} + o(1) = \frac{8}{15} + o(1) < 1! \tag{3.7}
   $$

   因此主项在非例外点上严格正定（$\ge \frac{7}{15} B_D^{(1)}(u) \gg 1/V$）。将 $(3.4)$ 与上述例外点计数组合，并对 $2^e \le \sqrt{q}$ 求和，即证 $(3.3)$。 $\blacksquare$

### 3.3 四类曲线测度、倍增日程与 $L^s$ 高阶矩

**推论 3.3（无条件有效确定性平均 $c = 2$ 与 $L^s$ 矩，`average.md` §4、`power_window.md`）.**
*对任意有限域 $\mathbb{F}_q$（任意特征 $p \ge 2$），令 $T(E) = \max_{P, Q \in E(\mathbb{F}_q)} T(E, P, Q)$ 为单带确定性算法在曲线 $E$ 上对最坏点对的位时间。在以下四类自然测度 $\mu$ 中任选其一：(1) Hasse 区间或实际群阶均匀分布；(2) $\mathbb{F}_q$-同构类均匀分布或按 $1/|\operatorname{Aut}_{\mathbb{F}_q}(E)|$ 赋权；(3) 非奇异长 Weierstrass 方程均匀分布；(4) $p > 3$ 的短方程均匀分布。*
1. *从 $H = n^{100}$ 逐级倍增至 $H_{\max} = 2^{\lfloor a X\rfloor}$ 扫描 $(3.1)$，命中即走四维 Kiltz（定理 2.1，$c = 2$），未命中则回退确定性基线 `general.md`（$c = \sqrt{8}$），全程工作空间 $\le D_*$。则最坏情形恒满足 $\max_E T(E) \le 2^{(\sqrt{8}+o(1))X}$，且：*
   - *取任意 $\sqrt{8} - 2 \le a \le 2$，均值满足 **$\mathbb{E}_{E \sim \mu}[T(E)] \le 2^{(2 + o(1))X}$**；*
   - *取 $a = 2$，对 $0 < s \le 1 + \sqrt{2}$ 有 $(\mathbb{E}[T^s])^{1/s} \le 2^{(2+o(1))X}$；将倍增延展至 $a = \sqrt{8}$，对任意 **$0 < s \le 2 + \sqrt{2} \approx 3.414$** 均有*
     $$
     \big(\mathbb{E}_{E \sim \mu}[T(E)^s]\big)^{1/s} \le 2^{(\max\{2,\, \sqrt{8}(1 - 1/s)\} + o(1))X} = 2^{(2 + o(1))X}. \tag{3.8}
     $$
2. ***多项式期望时间四维初始化器（`power_window.md`，核验 `#052`）**：扩大扫描移位至 $0 \le t \le n^{20}$ 并引入 Montgomery 零点密度 $(D^2 T)^{3z/(1+z)}\log^{13}(DT)$、高频振荡分部积分（利用 $g(v)/\phi'(v) = (f_i f_j)^\beta / (\tau(f_j - f_i))$ 关于 $v$ 严格单调）、完备本原特征和 $|A_\chi(u, b)| \ll \sqrt{\gcd(u, r)/r}$、截断逆 $U_D(u)$（对角下界 $2 - e^{\pi^2/24} \approx 0.4913 > 0$ 且无 Siegel 局部比 $\le 1/3$）及三移位 Vandermonde 排斥，可将有效窗口范围扩大至全幂次 $n^{1000} \le H \le N^{1/10000}$，给出任意长 $L \ge \sqrt{N}$ 区间内失败数 $O_{\mathrm{eff}}(L n^{800}/H)$。由此，在全曲线测度下，单输入最坏 $O(q^{1/10000}\operatorname{poly}(n))$ 封顶（多项式空间）即可实现有效失败率 $O_{\mathrm{eff}}(n^{802} q^{-1/10000})$ 与**多项式期望时间**四维初始化。*

*证.* 由 Schoof（1987）定理 4.6，每个 Frobenius 迹 $t$ 对应的同构类数满足 $I_q(t) \ll \sqrt{q}\log^2(2q)$，而总普通同构类数为 $\asymp q$，故 $(3.3)$ 立即转化到全部四类测度上的失败概率 $\Pr(\text{在 } 2H \text{ 内失败}) \ll n^{62}/H$。在倍增日程中，第 $H$ 层仅当在 $H/2$ 层失败时才执行（概率 $\ll n^{62}/H$），贡献的 $s$-阶矩成本为 $(n^{62}/H) \cdot (H\operatorname{poly}(n))^s = H^{s-1}\operatorname{poly}(n)$；回退分支贡献 $(n^{62}/H_{\max}) \cdot 2^{\sqrt{8} s X}$。代入 $H_{\max} = 2^{\lfloor a X\rfloor}$ 即得 $(\mathbb{E} T^s)^{1/s} \le 2^{(\max\{2,\, a(1-1/s),\, \sqrt{8} - a/s\} + o(1))X}$。取 $a = \sqrt{8}$ 即得 $(3.8)$，当 $\sqrt{8}(1 - 1/s) \le 2 \iff s \le 2 + \sqrt{2}$ 时指数为 $2$。第二部分直接由 `power_window.md` 定理与 Schoof 测度转换给出。 $\blacksquare$

---

## 第四章　无独立性假设的尾部放大：$2^{k-4}$ 平方树至 $3^{k-4}$ 三叉树

第三章的单邻近平方初始化器仅将 Hasse 区间上的失败概率压到 $O(n^{62}/H)$，故 $c = 2$ 的 $L^s$ 矩止步于 $s \le 2 + \sqrt{2}$。本章证明：在不做**任何素数分布或随机独立性假设**的前提下，通过固定亏格 $k$ 平方和的递归投影与高次 Fourier 逼近，可将 Hasse 失败率依次放大为 $\rho^{2^{k-4}}$（有效常数，`amplify.md`）、$H^{-3+o(1)}$（`triple.md`），直至全三叉树指数 **$H^{-3^{k-4}+o(1)}$**（`tree.md`，在固定亏格 $k=8$ 处例外率压至 $2^{(-162+o(1))X_q}$、有限矩直达 $s \le 276.55$；核验 `#061`、`#066`、`#068`）。

### 4.1 无需独立性假设的双投影平方树（`amplify.md`，核验 `#061`）

**定理 4.1（固定 $k \ge 4$ 有效双投影尾部放大）.**
*对任意固定整数 $k \ge 4$，令 $\delta_k := (10000 \cdot 2^{k-4})^{-1}$，$\rho := n^{800}/H$，$e_k := 2^{k-3}$。对任意窗口 $n^{1000} \le H \le X^{\delta_k}$，存在确定性多项式空间算法，在 $H\operatorname{poly}_k(n)$ 时间内为整数 $M \in [X, 2X]$ 输出满足 $\gcd(x_1, \dots, x_k) = 2^j$ 的 $k$ 平方表示 $M = \sum_{i=1}^k x_i^2$，其失败集合 $\mathcal{B}_k$ 满足有效上界：*

$$
\#\big(\mathcal{B}_k \cap [X, 2X]\big) \ll_k X \rho^{2^{k-3}}, \qquad \#\big(\mathcal{B}_k \cap I\big) \ll_k |I| \rho^{2^{k-4}} \qquad (\forall\, I \subset [X, 2X],\ |I| \ge \sqrt{X}). \tag{4.1}
$$

**完整证明.** 对 $k \ge 4$ 作数学归纳。

1. **基步 $k = 4$（双移位单射反推父元素）**：由 `power_window.md` 的三移位 Vandermonde 排斥，在 $0 \le t \le n^{20}$ 中至少存在 $\frac{3}{5} n^{20} - 2n^{18} - 2 \ge 2$ 个合法移位 $s < t$。记 $u_t = M_0 - (a - 2t)^2$（$M = 4^j M_0$）。由精确代数恒等式

   $$
   u_t - u_s = 4(t - s)(a - s - t) \implies a = s + t + \frac{u_t - u_s}{4(t - s)}, \qquad M_0 = u_s + (a - 2s)^2, \tag{4.2}
   $$

   映射 $M_0 \mapsto (u_s, u_t)$ **严格单射**，完全不需要 $u_s$ 与 $u_t$ 的统计独立性！若 $M_0$ 失败，则对每一对合法移位 $(s, t)$ 必同时有 $u_s \in \mathcal{E}_s$ 且 $u_t \in \mathcal{E}_t$，故

   $$
   \#(\mathcal{B}_4 \cap [X_0, 2X_0]) \le \sum_{s < t} \#\mathcal{E}_s \cdot \#\mathcal{E}_t \le \left(\sum_t \#\mathcal{E}_t\right)^2 \ll X_0 \frac{n^{1480}}{H^2} \ll X_0 \rho^2,
   $$

   从而完整二进区间失败指数为 $e_4 = 2$。对短区间 $|I| \ge \sqrt{X_0}$，直接采用 `power_window.md` 单移位界 $|I|\rho = |I|\rho^{2^0}$。

2. **归纳步 $k \ge 5$（奇性双子递归与素性保持）**：对 $M \in [X, 2X]$，取不超过 $\sqrt{M}$ 且与 $M$ **奇偶性相反**的最大整数再减 $2$，记为 $a$（满足 $\sqrt{M} - a \in [2, 4)$）。定义两个子数 $u := M - a^2$ 与 $u' := M - (a - 2)^2$。关键之处在于：**$u$ 与 $u'$ 恒为奇数**，且位于 $[\sqrt{X}, 20\sqrt{X}]$（可被 $5$ 个二进区间 $[2^r \sqrt{X}, 2^{r+1}\sqrt{X}]$ 覆盖）。由于 $H \le X^{\delta_k} = (\sqrt{X})^{\delta_{k-1}}$，归纳假设可合法调用。一旦 $u$（或 $u'$）成功分解为 $k-1$ 个平方和，因 $u$ 为奇数，其坐标最大公因子必为 $1$，拼上 $a^2$ 自动保持输出本原！
   - *完整二进区间 $[X, 2X]$*：同样由 $(4.2)$（取 $s = 0, t = 1$），$M \mapsto (u, u')$ 严格单射，故 $M \in \mathcal{B}_k \implies u, u' \in \mathcal{B}_{k-1} \cap [\sqrt{X}, 20\sqrt{X}]$。对 $5 \times 5$ 对子区间求和，失败数不超过 $(5 \cdot C_{k-1} \cdot (20\sqrt{X}) \rho^{e_{k-1}})^2 \le 625 C_{k-1}^2 X \rho^{2 e_{k-1}}$，常数为精确递推 $C_k = 625 C_{k-1}^2 \sim C_0^{2^{k-4}}$，指数翻倍为 $e_k = 2 e_{k-1} = 2^{k-3}$。
   - *Hasse 长度区间 $|I| \ge \sqrt{X}$*：在长 $\sqrt{X}$ 的区间上 $\sqrt{M}$ 变化量至多 $O(1)$，故 $a$ 仅取 $O(1)$ 个值，每个固定 $a$ 下 $M \mapsto u = M - a^2$ 单射落入 $\mathcal{B}_{k-1} \cap [\sqrt{X}, 20\sqrt{X}]$，直接继承上一层的完整二进指数 $e_{k-1} = 2^{k-4}$！

3. **曲线 CRT 与高阶矩**：当 $k = 8$ 时，枚举全部 $\binom{8}{4} = 70$ 个四元组并作四元数 CRT（见第六章引理 6.2）可直接送入 `genus8.md`（无需 `recovery.md`；一般 $k$ 按坐标块 CRT 剥离 $g = \gcd(m, x_i^{\lceil\log_2 M\rceil})$ 送入 $G = \max(4, 2^{\lceil\log_2 k\rceil})$ 维 `recovery.md`）。记 $A_k = 2^{k-4}$，倍增扫描至 $H_{\max} = 2^{\lfloor a X_q \rfloor}$ 给出

   $$
   \big(\mathbb{E}[T^s]\big)^{1/s} \le 2^{\big(\max\{2,\ a(1 - A_k/s),\ \sqrt{8} - a A_k/s\} + o(1)\big)X_q}. \tag{4.3}
   $$

   在 $k = 8$（$A_8 = 16$）处，$a = 2$ 时例外概率 $\le 2^{(-32+o(1))X_q}$，对 $s \le 16(1 + \sqrt{2})$ 保持 $c = 2$；$a = \sqrt{8}$ 时保持 $c = 2$ 直至 $s \le 16(2 + \sqrt{2})$。对**任意预先给定的固定有限阶矩 $s > 0$**，只要取满足 $2^{k-4} \ge s(\sqrt{2} - 1)$ 的固定亏格 $k$，即可以确定性 $c = 2$ 与 $D_*$ 空间达成。

*(注：`amplify.md` §5 亦证明了单纯的基数–单射论证不能突破指数 $2$；且精确不变量 $e_k \delta_k = 1/5000$ 决定了即使让 $k$ 随 $n$ 增长，该路线也面临 $X^{-1/10000}$ 的硬天花板，无法直接排除单个最坏阶。)* $\blacksquare$

### 4.2 三投影 Fourier 逼近与完整三叉树 $3^{k-4}$ 放大（`triple.md` & `tree.md`，核验 `#066`, `#068`）

为了打破上述基数单射的指数 $2$ 天花板，必须改用**三投影加性关系** $c_1 u_s + c_2 u_t + c_3 u_l = C$ 与圆法 / Plancherel 积分，并把递归树从二叉树升级为**三叉树**。

**定理 4.2（固定亏格三叉树尾部放大，`triple.md` & `tree.md`）.**
*固定整数 $k \ge 4$ 与实数 $a > 0$，取 $H = L_X[1/2, a]$（使得 $V^{O(1)} = H^{o(1)}$ 且 $H^{O(1)} = Y^{o(1)}$）。在允许非有效 Siegel 常数且隐含常数依赖 $k$ 的前提下，存在多项式空间确定性算法在 $H\operatorname{poly}_k(n)$ 时间内为 $[X, 2X]$ 中的整数构造 $k$ 平方和，其失败数满足*

$$
\#\{M \in [X, 2X] : \text{失败}\} \le X H^{-3^{k-3} + o(1)}, \qquad \#\{M \in I : \text{失败}\} \le |I| H^{-3^{k-4} + o(1)} \quad (|I| \ge \sqrt{X}). \tag{4.4}
$$

*特别地，在**固定亏格 $k = 8$**（$D_*$ 空间）下，Hasse 指数为 $3^4 = 81$：当 $a = 2$ 时，Hasse 例外概率严格压至 **$2^{(-162 + o(1))X_q}$**，$c = 2$ 的矩根覆盖 $0 < s \le 81(1 + \sqrt{2}) \approx 195.55$；当 $a = \sqrt{8}$ 时，$c = 2$ 的矩根覆盖 **$0 < s \le 81(2 + \sqrt{2}) \approx 276.55$**。*

**完整证明.** 证明由两级架构构成：先在基步 $k = 4$（`triple.md`）建立失败指示器的可逼近优函数，再对任意固定 $k \ge 4$ 在二次相位范数下实施三叉树归纳与联合根 CRT 能量估计（`tree.md`）。

#### 第一阶段：基步 $k = 4$ 的三投影 Fourier 优函数（`triple.md`）
取 $D = \lfloor H/V^{80}\rfloor, Q = H^{900}, W = \lfloor Z/H^{850}\rfloor, T = H^{5000}$，移位上限 $J = 2^{\lceil m/\sqrt{\max(1, \lfloor\log_2 m\rfloor)}\rceil} = H^{o(1)}$。由 Montgomery 零点密度 $(Q^2 T)^{3z/(1+z)} \le e^{20400 z \log H}$ 仅保留 $|\mathcal{C}| \le V^{O(1)}$ 个本原特征标（Siegel 定理排除 $r_* \le V^{100}$），结合 16 阶矩 Euler 截断，加掩码 $M_\chi(u) = \mathbf{1}_{(u, r) \le J}$ 后，每个失败 $u$ 满足 $1 \le V^{O(1)}\big(G_\Delta(u) + \sum_{\chi\in\mathcal{C}} G_\chi(u)\big)$。核心构造是为每一项 $G$ 构造光滑周期模型 $B$，满足

$$
\|G\|_2 \le H^{o(1)}, \qquad \|B\|_2 \le H^{-1 + o(1)}, \qquad \sup_{\alpha \in \mathbb{R}} |\widehat{G}(\alpha) - \widehat{B}(\alpha)| \le H^{-50}. \tag{4.5}
$$

- **高分母余项 $G_\Delta \to B_\Delta$**：在主弧（$r \le H^{650}, |\beta| \le H^{650}/Z^2$）上冻结慢相位后，指示与加性相位 $\mathbf{1}_{t'-s \equiv c_{ij}\bmod q} e(a u/r)$ 关于 $(s, t')$ 严格 $qr$-周期（$qr \le 8H^{651} \ll Q$），被高分母 Gram 界直接压灭；在副弧上令 $s = s_0 + q S,\ t' = t_0 + q T'$，交叉项恰为双线性相位 $e(-8\alpha S T')$，若满足 $\|8\alpha h\| \le 1/R$ 的 $h$ 超过 $R/H^{260}$ 个则由 $|h_1 k_2 - h_2 k_1| \le 1/2$ 强制共线落回主弧，否则由 Schur 检验得算子范数 $\ll R H^{-120}$。
- **结构项 $G_\chi \to B_\chi$**：在长 $L = \lfloor Y^{9/10}\rfloor$ 的胞腔上按 $\xi = \alpha + a/\ell \bmod 1$ 分三区（$|\xi| \ge Y^{-4/5}$ 用 $v$-和；$Y^{-8/5} \le |\xi| < Y^{-4/5}$ 用二阶导 $y$-和；$|\xi| < Y^{-8/5}$ 用一阶差分）证 $\|\widehat{G}_\chi - \widehat{B}_\chi\|_\infty \ll Y^{-1/12}$。再对每个素数幂 $q = p^m$（含 $2$-进幂 $2^m,\ m \ge 4$）直接证明完备四阶矩 $\mathbb{E}_{u\bmod r}\mathbf{1}_{(u,r)\le J}|C_{\chi, u}(k)|^4 \le H^{o(1)} r^{-2}$：由 Parseval 化为 $\sum_{h\bmod q}|R_h|^2$，记 $g = (h, q),\ d = q/g$；$p \nmid K$ 时二次同余纤维度 $\le 2$；$p \mid K, m \ge 2$ 时平移 $z \mapsto z + d/p$ 保持加性相位而将 $\psi$ 移以非平凡特征标 $\psi(1 + (q/p)/(z(z+g)))$，使每个长 $p$ 轨道精确抵消（$d = p$ 处和为 $-1$）；$m = 1, p \mid K$ 时掩码 $(u, r) \le J$ 把过量压为 $J^2 = H^{o(1)}$。结合胞腔 CRT 得 $\|B_\chi\|_2 \ll H^{-1+o(1)}$。
- **三投影 Plancherel**：二次同余 $x^2 \equiv M_0 \pmod{d}$ 的根落入 $\le 4\cdot 2^{\omega(d)}$ 个模 $\ge \sqrt{d}$ 的剩余类，保证在 $[0, J]$ 中至少存在 3 个合法移位 $s, t, l$。由仿射关系 $c_1 u_s + c_2 u_t + c_3 u_l = C$（$c_1 = t-l, c_2 = l-s, c_3 = s-t$），失败计数被控为 $Y^6 \int_0^1 e(-C\alpha)\prod_{j=1}^3 \widehat{G}_j(c_j\alpha)\,d\alpha$；借 $(4.5)$ 依次替换为 $\widehat{B}_j$ 并用 $\|\widehat{B}_1\|_\infty \le \|B_1\|_1 \le H^{o(1)}\|B_1\|_2 \le H^{-1+o(1)}$ 与 Cauchy–Schwarz，立得 $X H^{-3+o(1)}$。

#### 第二阶段：二次相位归纳不变量与三叉树父节点转移（`tree.md` §§2–5）
对任意 $k \ge 4$，将逼近判据加强为任意固定 $A > 0$ 下的**二次相位最大范数**

$$
\mathcal{Q}_L(F) := \frac{1}{L}\sup_{\beta, \alpha \in \mathbb{R},\, I \subset [L, 2L]} \left|\sum_{m \in I} F(m)\, e(\beta m^2 + \alpha m)\right|, \qquad \mathcal{Q}_X(G_k - B_k) \le H^{-A}. \tag{4.6}
$$

1. **无循环依赖的周期传输（`tree.md` §2.2）**：将算子 $F(m) = P^{-1}\sum_{m = \ell(a)^2 + u} \Psi(m, a)$ 替换为分块周期平均；在 $q_{\rm tot} \times q_{\rm tot}$ 子盒上利用双射 $(a, u) \mapsto (\ell(a)^2 + u, a) \bmod q_{\rm tot}$ 对未展开的 $\Psi(m, a) e(\frac{a_4}{q_4}m^2 + \frac{a_2}{q_2}m)$ 直接平均，其振幅恒 $\le \sup|\Psi|$ 且**与 $q_4, q_2, C_4, C_2$ 无关**，故可严格按逆序选取参数 $A \to b \to C_4 \to C' \to A_{\rm child}$，彻底避免循环依赖。
2. **叶子四次相位非对角项与三向 Cauchy + Vandermonde 分解（§§3.3, 5）**：在叶层的 $\operatorname{Tr}((K K^*)^2)$ 中，同步平移 $(S, T') \mapsto (S+z, T'+z)$ 保持 $T'-S$ 不变，使两条交叉项合并出精确四次首项 $-32\beta z^4$。在父节点转移时，先用三路 Hölder 不等式以 $H^{-b/3+o(1)}$ 截断 $|F_i| > H^b$：
   - 若 $\beta$ 落在四次副弧 $\beta \notin \mathfrak{M}_4(C_4)$，沿三个方向 $v_j = (1, -\lambda_j)$ 做三次 Weyl–Cauchy 差分得 $H^{24b+o(1)} R^{-5}\sum_{h_1,h_2,h_3,u}|\sum_a e(24\beta h_1 h_2 h_3 a + \text{const})|$，由四次副弧 Weyl 界压灭；
   - 若 $\beta \in \mathfrak{M}_4(C_4)$，利用精确 **Vandermonde 二次分解** $M = a^2 + u = P_1(U_1) + P_2(U_2) + P_3(U_3)$（$\deg P_j \le 2$）及整除双射 $(\lambda_1 - \lambda_2) \mid (x - y - \nu_1 + \nu_2)$，将三元卷积化为一维圆积分，直接受控于子层归纳假设 $\mathcal{Q}_R(G_j - B_j) H^{o(1)}$。

#### 第三阶段：联合根 CRT、掩码素数幂纤维与 Rankin Euler 积（`tree.md` §6）
展开 $|B_k(M)|^2$，每对交叉项的分母至多 $H^{O_k(1)} \ll X$，故可将 $[X, 2X]$ 上的宏观均方替换为完整三叉树的**形式周期平均**（误差 $\le H^{O_k(1)}/X$）。对每个内部节点递归应用 Cauchy 分裂：

$$
|B^0(M)|^2 \le \mathbb{E}_z\big[|B_1^0(M - (z-d_1)^2)|^2 |B_2^0(M - (z-d_2)^2)|^2\big] \cdot \mathbb{E}_w\big[P(w)|B_3^0(M - (w-d_3)^2)|^2\big], \tag{4.7}
$$

其中掩码 $P(w) = \prod_{\text{所有叶 } i} \mathbf{1}_{\gcd(w - d_{t_3}, r_i) \le J}$。一棵具有 $m = 3^{k-3}$ 片叶子的满三叉树恰有 $(m - 1)/2$ 个内部节点，总计提供 $1 + 2\cdot\frac{m-1}{2} = m$ 个独立变量（根节点 $M$ 与各内部节点 $(z_v, w_v)$）。
- **模 $C = \operatorname{lcm}_i r_i$ 的纤维计数**：自底向上，差分 $U_2 - U_1$ 对 $z_v$ 至多留 $4J$ 个解（进而定出 $M_v$）；在第三支上，同余 $(w_v - d_3)^2 \equiv M_v - U_3 \pmod{C}$ 受掩码约束 $\gcd(X_0, C) \le J^m$，对每个 $p^e \parallel C$ 无论右端非零（至多 $4 p^{l_0} = 4\gcd(X_0, p^e)$ 根）还是为零（$p^{\lfloor e/2\rfloor} \le p^{\lceil e/2\rceil} \le \gcd(X_0, p^e)$），整棵树的总纤维数均不超过 $4^{\omega(C)} J^{O_k(1)} = H^{o(1)}$，将所有叶子送入基步四阶矩即得因子 $H^{o(1)}\prod_i r_i^{-2}$。
- **外素数 $p \nmid C$ 单次出现精确消去**：所有掩码均定义在模 $C$ 上。若奇素数 $p \nmid C$ 仅整除 $4m'$ 个叶分母 $e_{i,s}$ 中的**恰好一个**，则固定全部内部变量后 $U_i \equiv M - \text{const} \pmod{p}$，仅对无约束的根节点 $M \bmod p$ 取一次平均即令勒让德符号 $(U_i/p)$ 精确为零！剩余素数由乘积

  $$
  \prod_{p \mid C} (1 + p^{-1/2})^{4m'} \prod_{\substack{p \le \max Q \\ p \nmid C}} \left(1 + \sum_{l=2}^{4m'} \binom{4m'}{l} p^{-l/2}\right) \le H^{o(1)} \tag{4.8}
  $$

  控制（前一项因 $\sum_{p \mid C} p^{-1/2} \ll_k \sqrt{\log H}/\log\log H = o(\log H)$ 为 $H^{o(1)}$，后一项由 Mertens 定理收敛），于是 $\|B_k\|_{2, X} \le H^{-(1-\epsilon)m + o(1)}$。令 $\epsilon \downarrow 0$ 即证 $(4.4)$。通过有限 $\epsilon$-网格倍增即得 $k = 8$ 的全部矩界。 $\blacksquare$

---

## 第五章　增长亏格确定性接口：严格 $D_*$ 空间下的 $G\log(2G) = o(\log n)$ 与高亏格障碍

如何将确定性最坏 $c = 2$ 从需要 $2$ 个模平方和为 $-1$（四维）推广到允许使用**缓慢增长的 $t$ 个模平方和为 $-1$**？本章完整证明本项目 Priority A 的最核心双边突破：利用有理 Pfister 构造、Hilbert 秩非分裂恢复（`recovery.md`）、单曲线结构切片（`slice.md`）、Neon 的变长 $J$ 标记分组（`#057` 定理 2）以及 Astra 的留数端点代数与滤波牛顿流式求和（`residue.md`、`stream.md`），在**严格固定 $D_* = 2^{O(\sqrt{n})}$ 工作空间**内将一致确定性 $c = 2$ 的可用亏格边界推进到 **$G\log_2(2G) = o(\log n)$**——距离经典贪心平方的 $\frac{1}{2}\log_2 n$ 仅剩最后单一一个 $\log\log n$ 因子；同时证明在 $G = \Theta(\log n)$ 处现有分支积路径面临的四道精确障碍（核验 `#045`, `#057`, `#063`, `#071`）。

### 5.1 有理 Pfister 初始化与任意非分裂奇幺模格的 Hilbert 秩恢复（`recovery.md`）

给定任意奇数 $M$ 与 $t$ 个整数满足 $x_1^2 + \dots + x_t^2 \equiv -1 \pmod{M}$，令 $G = 2h := \max(4, 2^{\lceil\log_2(t+1)\rceil})$（注：贪心取平方和天然给出 $G \le 2(\lceil\log_2 n\rceil + 4) = O(\log n)$）。

1. **有理 Pfister 负相似矩阵（绕开 Hurwitz–Radon 双线性限制）**：将 $(1, x_1, \dots, x_t, 0, \dots)$ 补零至长 $G$，拆为两半使其各自平方和互为相反非零元 $a, -a$（遇零则跨半交换；因 $h$ 为 $2$ 的幂，不会全零）。对长度 $d = 2^m$ 递归构造满足 $C C^t = b I_d$ 的整数矩阵：

   $$
   C := \begin{pmatrix} A & B \\ -B^t & (B^{-1} A B)^t \end{pmatrix} \qquad \big(A A^t = b_1 I_{d/2},\ B B^t = b_2 I_{d/2},\ b = b_1 + b_2\big), \tag{5.1}
   $$

   取 $R_0 = A B^{-1} \bmod M$ 即满足 $R_0 R_0^t \equiv -I_h \pmod{M}$（遇非单位除数即分裂 $M$，并对共用素因子做矩阵 Newton 二次提升 $R_0' = (I + \frac{1}{2}(I + R_0 R_0^t)) R_0$，递归叶数 $\le \log_2 M$）。由此立得 $G$ 维双曲迷向族 $e = (I_h \mid R_0)$、$d = (I_h \mid -R_0)/2$、$f = S d$、$u_i(X) = e_i + X f_i$。

2. **任意非分裂奇幺模商 $Y = E'^G$ 的全特征 Hilbert 秩恢复**：当 $G \ge 12$ 时，缩放格 $\mathcal{A} = m^{-1/2}\Lambda$ 几乎必为非分裂奇幺模格（如 $D_{12}^+$，见第六章定理 6.1），不再存在正交分解 $A A^t = m I_G$，而是满足 $A A^t = m B$（$J = B^{-1}$ 为任意奇幺模正定矩阵）。
   - *均匀短基*：对自对偶格 $\mathcal{A}$ 的高斯泊松求和求二阶方向导数，得 $\sum_{a\in\mathcal{A}} (a\cdot v)^2 e^{-\pi\|a\|^2} = \Theta(1)\|v\|^2/(4\pi)$；当 $G \ge 4$ 时 $\|a\|^2 > 2G$ 的尾部严格小于主项一半，故平方范数 $\le 2G$ 的格向量必张成 $\mathbb{R}^G$。经饱和旗与 Gram–Schmidt 舍入得整基满足 $B_{ii} \le d_0 := 2G^2$，且任意向量满足二阶矩高度界 $w^t J w \le 8\pi \max_{b^t B b \le 2G} |b^t w|^2$。
   - *二维 Hilbert 秩精确刻画*：令 $\ell = 4d_0, R = (G+1)^2 d_0, r = 4(\ell+1)(R+d_0), k = r(R+d_0), H_0 = \lceil\sqrt{2r}\rceil$，取探针素数 $s > S_0 = 1024 k H_0^6$。在所有特征下，由 Caucci 推论 1.2 知 $4L$ 满足正规生成；通过网格四元积 $\theta(y+a)\theta(y+b)\theta(y+c')\theta(y-a-b-c')$ 嵌入 $4L$，对任意 $v = A z \not\equiv 0 \pmod{s}$ 有精确等价：
     $$
     h_{v E'[s]}(k) \le k\ell \iff v \propto w \bmod s \quad (\exists\, \text{本原 } w \in \mathbb{Z}^G,\ w^t J w \le d_0). \tag{5.2}
     $$
     *证明脉络*：逆向显然（次数 $4d \le \ell$ 的椭圆曲线在 $k$ 次截面上 Hilbert 函数 $\le k\ell$）；正向将 $E'^2$ 上 $r^2 > k\ell$ 个 $r U$-截面拉回，得在 $(1, \lambda) E'[s]$ 的全部 $s^2$ 个点上为零的非零截面，鸽巢出高度 $\le H_0$ 的唯一有理斜率 $\rho_b$，存在性随机子集论证锁住公共分母 $D \le H_0^2$，步进路径与二阶矩界给出 $w^t J w \le 8\pi H_0^6$，最后由光滑曲线 Hilbert 下界 $h_C(k) \ge \sum_{i=0}^k \min(4d, i+1)$ 严格截断于 $d \le d_0$。
   - *双素数混合校验与中心 CRT*：两个素数 $s_0, s$ 上同一射线秩 $\le k\ell$、不同射线张成阿贝尔曲面秩 $\ge \binom{k+2}{2} > k\ell$；剥离 $\le d_0$ 的素数保证 $u = m A^{-1} w \in \Lambda$ 本原，对 $C_u = M L_* z z^t / (z^t z) \equiv c(L_*/d) u u^t \pmod{s}$（$L_* = \operatorname{lcm}(1, \dots, d_0)$）作中心 CRT 即得 $c, m, u$ 与 Bézout 解 $x$，全后处理仅需 $n^{O(G)}$ 时空，适用全部特征 $p \ge 2$。

### 5.2 全特征单曲线切片结构插值（`slice.md`，打破高维插值墙）

在亏格 $G$ 增长时，Siegel 模空间 $\mathcal{A}_G$ 的维数 $d = G(G+1)/2$ 增长，直接做 $d$ 维稠密结构插值会产生指数级瓶颈（`#045` Wall I）。`slice.md` 证明可在任意特征 $p \ge 2$ 下沿**单条不可约代数曲线 $C$** 将尖点（$t = 0$）连接到目标端点（$t = 1$）：
1. **光滑坐标卡与 Hensel 提升（§2）**：在 $A[m_0]$（$m_0 = O(G)$）上将 $4L$-坐标按 $4^G$ 基轴与 $8L$ 网格单射对角规范化（用 $((1,\lambda)^*\mathcal{P})^{\otimes 2} \simeq 4L$ 绕开特征 $2$ 的 $\theta$-特征标）；由 Caucci 推论 1.2（syzygy 指数 $1 < 4/3$），$4L$ 的齐次理想在**一切特征下由二次型生成**，从而切映射单射。在相对维数 $d$ 的光滑水平 $m_0$ 模空间上（Katz 定理 11.0.3），网格 1 的 Vandermonde 组合 $\rho_i = \sum_j h_i^{j-1} X_j$ 具有可逆微分，经 Hensel 提升得特征 $0$ 提升 $\rho_i = a_i$。
2. **$\theta$-簇、有限端点纤维与 Krull 主理想定理（§§3–4）**：$\mathscr{T} \subset \mathbb{P}^{B-1}$ 次数 $\le \Delta = V := \exp(\operatorname{poly}(G))$。令 $c_i = x_{e_i} - t$、$N_i = (1-t)c_i + t^3(P_i - a_i Q)$、$r_i = N_i/(t^3(1-t))$，图闭包 $Y$ 为 $(d+1)$ 维簇，次数 $\le E_{\max} = \Delta(D+6)^d$。用网格 3 的 $d$ 个超平面截割 $N_i + t^3(1-t)L_i = 0$：
   - 在 $t = 0$ 处雅可比矩阵恰为单位阵；
   - 在 $t = 1$ 处，网格 2 保证了 $\vartheta_0 \neq 0, Q \neq 0$ 的**有限仿射端点纤维**；在不可约 $(d+1)$ 维簇 $\mathscr{T}^{\rm aff} \times \mathbb{A}^1$ 上应用 **Krull 主理想定理**（**无需假设端点 $x_*$ 光滑**），必有维数 $\ge 1$ 的分支过 $(x_*, 1)$ 且不能含于有限纤维 $t = 1$，故必交于曲线 $C$！
   - 曲线不可约性由 Chow 型 $f(X, Z)$ 与 **Gao–Ruppert 微分判据** $f(g_Z - h_X) + h f_X - g f_Z = 0$（$\deg g, h \le E-1$，核维数 $= 1 \iff f$ 不可约）在 $O(G^8\log G) = o(\sqrt{n})$ 网格对数尺寸下以 $\ge 13/16 > 1/2$ 多数决认证。
3. **显式有理尖点分支（§5）**：取 $a_j = j + 1$，令 $l_j$ 分量为 $a_j^{\#\{i: r_i \text{ 奇}\}}$，则方程在 $t = 0$ 处显式分解出全部 $\delta = 4^G G!$ 个互异单有理尖点根 $V_i = -1/a_{\pi(i)}$（偶 $\nu_i$）或 $-a_{\pi(i)}$（奇 $\nu_i$）。

### 5.3 核心定理：严格 $D_*$ 空间下的 $G\log_2(2G) = o(\log n)$ 确定性 $c = 2$

**定理 5.1（增长亏格确定性接口，Neon `#057` 定理 2 + Astra `residue.md` / `stream.md`，核验 `#063`, `#071`）.**
*以 Kiltz v1 求和原语及 `slice.md`/`recovery.md`/`compiler.md` 为条件，设奇数余块 $M$ 上给定 $t$ 个整数平方和为 $-1 \pmod{M}$，令 $G = \max(4, 2^{\lceil\log_2(t+1)\rceil})$，并允许 $G = G(n)$ 随 $n$ 增长。只要满足*

$$
G \log_2(2G) = o(\log_2 n) \qquad \Longleftrightarrow \qquad t = o\!\left(\frac{\log n}{\log\log n}\right), \tag{5.3}
$$

*则存在单带确定性算法，在**位时间 $2^{(2 + o(1))X_n}$** 且**严格固定工作空间 $S \le D_* = 2^{O(\sqrt{n})}$ 比特**内完成一般特征 $p \ge 2$ 上的未知阶 ECDLP。*

**完整证明.** 证明分两步：先由 Neon 的变长 $J$ 标记分组将时间边界二次方级扩展至 $(5.3)$，再由 `residue.md` 与 `stream.md` 把峰值工作空间压回严格 $D_*$。

#### 第一步：变长 $J$ 标记分组（Neon `#057` 定理 2）
在 Kiltz 记数基 $B$ 的 $gd + 1$ 个数位中，将相邻 $J = J(n) \ge 1$ 个 $B$-幂并作一个标记块，使分支标记槽数从 $\Theta(\sqrt{n})$ 压缩为

$$
s_J = 1 + \left\lceil \frac{gd + 1}{J} \right\rceil = \left(\frac{1}{J} + o(1)\right)\sqrt{n}. \tag{5.4}
$$

逐项核查 `fourfold.tex` §§2, 8–9, 13 与附录 A–F 可知：块分组令格秩 $N_{\rm lat} = O(\sqrt{n})$、目标精度 $M = O(n\sqrt{\log n})$、短盒深度 $k = O(\log\log n)$ 与区间群数 $N_G = n^{d/2} 2^{O(d\log\log n)}$ **完全不变**！唯一增大的是单项多项式次数界 $D_1, M_{\rm pole} \le N^{O(1)}$，其中 $N := 2^{\lceil J\sqrt{n} \rceil}$。另一方面，沿 `slice.md` 曲线的 $\delta = 4^G G!$ 个分支展开代价为 $\delta^{s_J}$，故总位时间满足

$$
\log_2 T \le 2 X_n + O(J \sqrt{n}) + s_J \log_2 \delta = 2 X_n + O\!\left(J \sqrt{n} + \frac{\sqrt{n}}{J} G\log_2(2G)\right). \tag{5.5}
$$

选择最优块长 $J(n) := \Theta\!\big(\sqrt{G\log_2(2G)}\big)$，两项平衡为 $O\!\big(\sqrt{n \cdot G\log_2(2G)}\big)$。它被 $o(X_n) = o(\sqrt{n\log_2 n})$ 吸收的**充要条件**恰是 $G\log_2(2G) = o(\log_2 n)$！这相比固定 $J = O(1)$ 的 $G\log(2G) = o(\sqrt{\log n})$ 实现了**二次方级扩展**；但若朴素保留长 $N^{O(1)}$ 的 HNF 射流数组，空间会宽化至 $2^{O(J\sqrt{n})} = 2^{o(X_n)}$。

#### 第二步：留数端点代数（`residue.md`）与滤波牛顿流式求值（`stream.md`）压回严格 $D_*$ 空间
为把空间从 $2^{O(J\sqrt{n})}$ 彻底压回严格 $S = D_* = 2^{O(\sqrt{n})}$，将上述高次数组拆解为两部分：

1. **端点留数代数取代长 HNF（`residue.md`）**：对曲线上的坐标作伸缩 $W_j = t^L H_j/H$（$L = 2h_{\max} + 2$，次数 $E' = V = 2^{o(\sqrt{n})}$）。仅用低阶射流线性代数恢复首一平面方程 $F(y, z) = 0$（次数 $e \le E'$），并构造仅在尖点 $Q$ 处有极点、在其余全部（含奇异与分歧）分支上正则且在每个 $t = 1$ 仿射端点 $P_\nu$ 上非零的函数 $u = y^{-A}[c(y) q(y, z)]_{<A}$（$A = 2e^2 + 2e + 2$）。由**留数定理**（在无穷远处的零阶 $\ge 2(-\operatorname{ord}_{P_\infty} y)$ 杀死 $dt/(t-1)$ 的所有极点），

   $$
   \mathscr{L}_{D_0}(P) := -\operatorname{Res}_Q u^{D_0} P(t, W)\frac{dt}{t - 1} = \sum_{\nu = 1}^v \mu_\nu u_\nu^{D_0} P(1, W_\nu). \tag{5.6}
   $$

   先由低矩（$D_0 = 4E' + 4$）构造小 Hankel 矩阵 $H_0$，定出秩仅 $v_* = \operatorname{poly}(n) V$（**完全独立于高次 $D$**）的有限 étale 端点代数 $E$；高次项 $R(W, 1)$ 则直接从高矩 $D_2 = (L+1)D + 4E' + 5$ 经**同一**矩阵 $H_0$ 读出。为防止特征 $p$（尤其 $p = 2, 3$）下其他嵌入处的 $p$-进极点，选取组合 $b = \sum_{j=0}^r c^j W_j$（$c \in \mathbb{Z}[\xi]$ 提升自 $\mathbb{F}_q$，在一切嵌入 $\sigma: E \to \overline{\mathbb{Q}}_p$ 中保持互异，至多 $1 + r v_*$ 次尝试），通过检验所有 $C_j = W_j/b$ 的特征多项式 $p$-整性来认证 $|\sigma(b)|_p = \max_j |\sigma(W_j)|_p$；于是 $b^{-D} R(W, 1) = \sum \lambda_i \alpha_i$（$\alpha_i \in \mathbb{Z}_{(p)}$）的整缩元 $z_i = A_1^{2D+3}\alpha_i$（$p \nmid A_1$）只需通过**单个高阶系数 $[t^{A D_2 - 1}]$ 的流式 CRT**（每次只处理一个素数，不存素数表）重构模 $p^a$，空间严格锁在 $S = D_*$！

2. **单节点滤波牛顿迭代与流式 DFT（`stream.md`）**：每次只固定一个辅助素数 $\ell = N^{O(1)}$，系数提取由流式有限域 DFT $[T^j]F = -\sum_{a \in \mathbb{F}_\ell^\times} F(a) a^{-j}$ 在线累加（零长 $P$ 数组），生成元表与额外球表在 $\operatorname{poly}(n)$ 空间内逐项流式生成，Kiltz `thm:interval` 高斯空间保持 $D_*$。对于曲线上的深度 2 隐函数组（周期单位 $\to$ 点单位），直接在**单个标量节点 $t_0 \in \mathbb{F}_\ell^\times$** 上运行**滤波牛顿迭代**（$s_i = 2^i$，仅存 $O(\log N)$ 个历史增量 $\delta_r(t_0)$ 与逆矩阵 $B_i(t_0)$，全程无除以 $2$）：

   $$
   \mathcal{F}_{i, k} P_0(T) := \left.[Z^{<k}]\, P_0\!\left(TZ,\ Y_0 + \sum_{r < i} Z^{s_r} \delta_r(T)\right)\right|_{Z=1},
   $$

   $$
   F_i = \mathcal{F}_{i, 2s} F, \quad \delta_i = -B_i F_i, \quad Y_{i+1} = Y_i + \delta_i, \quad J_i^+ = \mathcal{F}_{i+1, 2s} F_Y, \quad B_{i+1} = B_i(2I - J_i^+ B_i). \tag{5.7}
   $$

   令次数比 $C_i := \max\big(1,\ \frac{\deg B_i}{s_i},\ \max_{r<i}\frac{\deg \delta_r}{s_r}\big)$（$C_0 = 1$）。直接计数即得 $\deg F_i \le 2 s_i C_i$、$\deg \delta_i \le 3 s_i C_i$、$\deg J_i^+ \le 6 s_i C_i$、$\deg B_{i+1} \le 8 s_i C_i$，从而递推 **$C_{i+1} \le 4 C_i$**，未截断多项式次数恒为 $O(s_i^3) = N^{O(1)}$！外层在奇偶递归之外（$2^{s_J} \le S$）仅以常数深度 $\le 3$ 的几何级数求逆完成组合。最终时空同时满足 $(5.5)$ 与 $S \le D_*$。 $\blacksquare$

### 5.4 在 $G = \Theta(\log n)$ 处的精确高亏格障碍（`#057` 定理 2B, 3A, 3B + Astra 强化）

为何不能仅靠压缩纤维度 $\delta$ 就把 $(5.3)$ 跨越那最后单一一个 $\log\log n$ 因子、推进到贪心平方所需的 $G = \Theta(\log n)$？以下三条定理给出了严格回答：

1. **乘性 AM–GM 墙（定理 5.2 / `#057` Thm 2B）**：对任意 $u$-标记标量表示，$[W]^*\mathcal{L} \simeq \mathcal{L}^{W^2}$ 强制 $\log_2 W_{\max} \ge n/u - O(1)$。在分支积乘性计费模型下（$\delta^u$ 次调用、每次耗时 $\ge 2^{2X_n} W_{\max}^{2\kappa_1}$），由均值不等式，
   $$
   \log_2 T_{\rm total} \ge 2 X_n + \frac{2\kappa_1 n}{u} + u \log_2 \delta - O(\kappa_1) \ge 2 X_n + 2\sqrt{2\kappa_1 n \log_2 \delta} - O(\kappa_1). \tag{5.8}
   $$
   当 $G = c_0 \log_2 n$（$c_0 \ge 1/2,\ \kappa_1 = 1$）时：全纤维 $\delta = 4^G G!$ 强制 $\omega(X_n)$；即使完全消去阶乘 $G!$ 降到 $\delta = 4^G$ 仍有 $\ge (2 + 2\sqrt{2}) X_n \approx 4.828 X_n$；即使降到 Kummer 商 $\delta = 2^G$ 仍有 $\ge 4 X_n$。因此分支积路线若要突破 $G = \Theta(\log n)$，必须实现**次指数纤维度 $\delta = 2^{o(G)}$**（即便在较弱的取大计费 $\max(2X_n, \delta^u, W_{\max}^{2\kappa_1})$ 下，全 $\delta = 4^G G!$ 仍为 $\omega(X_n)$）。
2. **`slice.md` 曲线的成对满秩与动分支展平秩（定理 5.3 / `#057` Thm 3A）**：对任意 $G \ge 1$ 与 $0 < t < \frac{1}{G+1}$，`slice.md` `(7)` 中的全部 $\delta = 4^G G!$ 个有理尖点环面点 $U_b^{(0)}(t)$ 两两互异。由 Artin 特征标线性独立性，实正定 Gram 矩阵 $\Omega_{\rm pair}^{(0)}(t) = \sum_m t^{m_0^2\|m\|^2} U_{b_1}^m U_{b_2}^m$ 在 $\mathbb{R}^\delta$ 上**严格正定，精确满秩 $\delta = 4^G G!$**；Astra 在 `audit057.md` §2 进一步证明了延迟形变下的动分支满秩与原始路径平衡切分展平秩 $\ge 4^{Gk}$，与 $2^s$-子集耦合及 `lem:numerical` 非线性一起封死树宽/顺序张量收缩。
3. **固定光滑目标簇分类与 Demailly–Hwang–Peternell 强化（定理 5.4 / `#057` Thm 3B + `audit057.md` §3）**：设 $f: A_\tau \to X$ 为从极一般单阿贝尔簇 $A_\tau \in \mathcal{A}_G$（$\operatorname{NS}(A_\tau) = \mathbb{Z}[L]$）到固定光滑射影 $G$-维簇 $X$ 的有限满态射。由 $f^*$ 在 $\operatorname{NS}_{\mathbb{Q}}$ 上单射知 $\rho(X) = 1$，由 Hurwitz 公式与无固定 étale 覆叠知 $X$ 必为光滑 Fano 簇，满足 $\deg f = G! N^G / \deg_{H_X}(X)$。进一步由 **Demailly–Hwang–Peternell（Prop. 5.1）**，在分歧情形下 $X$ 的每个有限 étale 覆叠仍为 Fano 簇（$H^1(\mathcal{O}) = 0$），这直接强制 **$X \simeq \mathbb{P}^G$**（彻底排除完全交与 Grassmannian 等一切其他光滑目标！）；更一般地，对任意同源于 $A_\tau^u$ 的 $B$ 到固定光滑 $uG$-维簇 $X$ 的有限满态射 $f: B \to X$，必有 $X \simeq \prod_i \mathbb{P}^{r_i G}$（$\sum r_i = u$）且

   $$
   \deg f \ge \prod_i (r_i G)! \ge (G!)^u. \tag{5.9}
   $$

---

## 第六章　无需因数分解的确定性最坏 $c \le 2$ 曲线族与光滑局部嵌入度

在一般未分解大合数最坏输入尚未突破前，本章给出两类系统性结果：第一，证明固定亏格初始化的 $\{4, 8\}$ 唯一性、精确多项式时间复杂性等价链，以及五类无条件确定性最坏 $c = 2$ 曲线族与二阶段固定 $G = 8$ Hurwitz 右 GCD 下降（源稿：`target_i_det_c2`、`round2_uncond_det_c2`，核验 `#041`、`#066`）；第二，完整证明 Astra 的**光滑局部嵌入度与奇素阶八平方套叠定理**、无条件 $s^{1/2+o(1)}$ LLL 短词加速，以及未分解粗指数 Żrałek $B/4$ 分裂定理（源稿：`odd.md`、`embedding.md`、`odd_short.md`、`rough.md`，核验 `#066`、`#071`）。

### 6.1 $\{4, 8\}$ 唯一性、复杂性等价链与单八平方证书分派（`target_i_det_c2`）

**定理 6.1（$\{4, 8\}$ 唯一性与确定性复杂性等价链）.**
1. ***$\{4, 8\}$ 自动分裂唯一性***：在 $E^G$（$G = 2g$）配标准极化 $I_G$ 上，模所有奇素数 $\ell$ 均存在全迷向双曲平面（要求 $4 \mid G$）**且**每个秩 $G$ 奇幺模格自动分裂为 $\mathbb{Z}^G$（要求 $G \le 8$），当且仅当 **$G \in \{4, 8\}$**。对一切 $4 \mid G,\ G \ge 12$，在 $m = 3$ 上用构造 A（$\mathcal{G}_{12} \oplus \mathcal{C}_4^{(G-12)/4}$）恒产生非分裂格 $D_{12}^+ \oplus \mathbb{Z}^{G-12}$（在 $G = 12$ 处 Minkowski–Siegel 质量分布为 $(3/31, 6/31, 22/31)$，$m=3$ 均匀三元 6-平面概率为 $(\frac{165}{2501}, \frac{576}{2501}, \frac{1760}{2501})$，超 $93\%$ 非分裂）。
2. ***确定性多项式时空等价链***：对任意奇数 $M$，记 $\operatorname{DET\text{-}k\text{-}SQ}(M)$ 为确定性求 $M$ 的本原 $k$ 平方和，$\operatorname{DET\text{-}CONIC}(M)$ 与 $\operatorname{DET\text{-}QUAT}(-1, M)$ 分别为求模 $M$ 的二平方与四平方和为 $-1$，则有精确多项式时空归约链：
   $$
   \operatorname{DET\text{-}8\text{-}SQ}(M) \;\equiv_P\; \operatorname{DET\text{-}QUAT}(-1, M) \;\le_P\; \operatorname{DET\text{-}CONIC}(M) \;\equiv_P\; \operatorname{DET\text{-}4\text{-}SQ}(M) \;\le_P\; \operatorname{DET\text{-}FACTOR}(M). \tag{6.1}
   $$
   *证明要点*：正向（$2h$ 平方 $\to$ 圆锥/四元数）检验含下标 $1$ 的全部 $\frac{1}{2}\binom{2h}{h}$ 个二划分（$h=2$ 有 3 个，$h=4$ 有 35 个）加坐标 GCD 递归与非互素 Hensel 二次提升；反向对 $\Lambda/\sqrt{M}$（奇幺模格 $\cong \mathbb{Z}^{2h}$）跑固定维 4D/8D Minkowski+LLL 提取最短向量即得本原 $2h$ 平方和；素数幂 $\ell^k$ 由 AKS + 开 $k$ 次根 + Schoof（$\ell \equiv 1 \pmod 4$）/ Kiltz §23.1（$\ell \equiv 3 \pmod 4$）+ Hensel 在无条件多项式时间内完成。

**引理 6.2（单八平方证书分派与无条件曲线图谱）.**
*若给定 $b \in \mathbb{Z}^8$ 满足 $0 < \sum_{i=1}^8 b_i^2 \equiv 0 \pmod{M}$ 且 $h = \gcd(b_1, \dots, b_8) \le q^{1/2+o(1)}$，则先用 `probe.md` 在 $c = 2$ 内剥离 $\gcd(M, h)$；在余块 $m$ 上，35 个含 $1$ 的四元子集 $I$ 必至少有一个令 $s_I = \sum_{i\in I} b_i^2$ 成为单位（直接给出 $N(v) \equiv -1 \pmod{m}$ 送入 `genus8.md`）或给出真分裂（把同一向量 $b$ 复用到两个因子上，递归叶数 $\le \log_2 M$），从而以确定性最坏 $c = 2$、$D_*$ 空间解出 ECDLP。*

令 $\operatorname{SPP}_B(u)$ 表示正整数 $u$ 可写为“$B$-光滑数 $\times$ 单个素数幂”（$B = 2^{(2+o(1))X}$）。直接应用定理 6.1 与引理 6.2，立即在**零预先分解**下获得五大确定性最坏 $c = 2$ 曲线族：
1. **$\operatorname{SPP}_B(M)$**（涵盖 **100% 素数阶曲线**，仅需 4D Kiltz）；
2. **$d_1 = 1 - \tau > 0$ 满足 $\operatorname{SPP}_B(d_1)$**（自动 $\gcd(d_1, M) = 1$，取 $v = y_p^e \overline{y_{d_1}} d_1^{-1}$）；
3. **近平方阶 $N = A^2 + \Delta$ 且 $\operatorname{SPP}_B(\Delta)$**（$A^2 + \operatorname{Nrd}(y_\Delta) = N$ 直接送入引理 6.2，允许 $M = A$ 的全公因子）；
4. **Chebyshev 扩域迹族 $d_k = 1 - T_k > 0$**（$T_0 = 2, T_1 = \tau, T_{k+1} = \tau T_k - q T_{k-1}$，$k \le 2^{C\sqrt{n}}$；因 $d_k \equiv -q^k \pmod{M}$ 自动满足 $\gcd(M, d_k) = 1$，首个正命中 $k_* = \lceil \pi/(2\theta)\rceil$ 覆盖全部正迹）；
5. **无 $D$ 上限的 CM 曲线 $4q - \tau^2 = D f^2$（$\operatorname{SPP}_B(D)$）** 及 **二阶段固定 $G = 8$ Hurwitz 右 GCD 下降**（`round2_uncond_det_c2` 定理 4：先四步贪心压到 $R_4(k_1 M) < 2^{15/8}(k_1 M)^{1/16}$，再对奇部 $r$ 二步贪心压到 $R' < 2^{63/32}(k_2^4 k_1 M)^{1/64}$；一旦 $R' = u^2 + v^2$ 得 $N(X) = k_2 r$，用 **直接 Hurwitz 右最大公因子** $\operatorname{gcrd}_{\mathcal{H}}$ 一步消去 $k_2$——$\gcd(k_2, r)=1$ 时取 $\operatorname{gcrd}_{\mathcal{H}}(r, X)$，否则逐素数 $p \mid k_2$ 剥离，**零递归**——直出 $k_1 M$ 的精确八平方证书）。

### 6.2 光滑局部嵌入度、奇素阶八平方套叠与 $s^{1/2+o(1)}$ LLL 加速（`odd.md`、`embedding.md`、`odd_short.md`，核验 `#066`）

**定理 6.3（奇素阶原根单位的显式八平方证书，`odd.md` & `odd_short.md`）.**
*设 $B > 1$ 为未知分解的奇数，$s$ 为奇素数，$u \in (\mathbb{Z}/B)^\times$ 满足 $u^s \equiv 1 \pmod{B}$ 且 $\gcd(u - 1, B) = 1$。记 $b_B = 3 + \lceil\log_2 B\rceil$。*
1. *（`odd.md`，无额外原语依赖）存在确定性算法，在 **$s\operatorname{poly}(b_B)$ 位时间、$\operatorname{poly}(b_B)$ 空间**内显式输出满足 $\sum_{\nu=1}^8 z_\nu^2 \equiv -1 \pmod{B}$ 的 $z \in \mathbb{Z}^8$。*
2. *（`odd_short.md`，以 `general.md §10.1` 素域乘法群子程序为条件）上述时间对所有奇素数 $s$ 一致无条件地加速至 **$s^{1/2 + o(1)}\operatorname{poly}(b_B)$ 位时间、$D_s\operatorname{poly}(b_B)$ 空间**。*

**完整证明.**
1. **小 $b \equiv 3 \pmod{8}$ 素数子群与 Jacobi 和**：取光滑界 $Y = (2 + \lceil\log_2 s\rceil)^{10}$，令 $H \subset \mathbb{F}_s^\times$ 为素数集合 $\{2\} \cup \{p \le Y : p \equiv 3 \pmod{8},\ p \neq s\}$ 生成的子群。因不同 $t$-素数积 $< s$ 的个数 $\binom{P}{t}$ 给出阶下界 $R := |H| \ge s^{9/10 - o(1)}$，指数 $c := (s - 1)/R \le s^{1/10 + o(1)}$。计解数 $N := \#\{(h, k) \in H^2 : h + k \equiv -1 \pmod{s}\}$，由 $\mathbb{F}_s^\times$ 上特征标正交性与 Jacobi 和绝对值界 $|J(\chi_1, \chi_2)| = \sqrt{s}$ 得

   $$
   \big|c^2 N - (s - 2)\big| \le (c^2 - 1)\sqrt{s}. \tag{6.2}
   $$

   由于 $c^2 \le s^{1/5 + o(1)} = o(\sqrt{s})$，对充分大 $s$ 必有 $N > 0$（有限个小 $s$ 由 Dirichlet 倍增统一处理）。在 $H$ 中线性扫描 $w^i$（$0 \le i < R$）即在 $s\operatorname{poly}(b_B)$ 时间内找到一对写成小生成元乘积的 $h, k \in H$ 使 $h + k \equiv -1 \pmod{s}$。

2. **Hurwitz–Hamilton 范数套叠（允许辅助素数 $b \mid B$）**：记几何和 $G_a(X) := 1 + X + \dots + X^{a-1} = (1 - X^a)/(1 - X) \pmod{B}$，其满足精确乘性套叠 $G_{ab}(X) = G_a(X) G_b(X^a)$ 与加性分裂 $G_{a+b}(X) = G_a(X) + X^a G_b(X)$。对每个生成元：
   - 若 $b = 2$：因 $s$ 为奇数，$v := u^{(s+1)/2}$ 满足 $v^2 \equiv u \pmod{B}$，故 $G_2(X) = 1 + X = 1^2 + (X^{(s+1)/2})^2$ 是四元数 $(1, X^{(s+1)/2}, 0, 0)$ 的范数；
   - 若素数 $b \equiv 3 \pmod{8}$：在多项式环 $(\mathbb{Z}/B)[Z]/(Z^b - 1)$ 中计算二次剩余积 $\prod_{a \in \mathrm{QR}_b} (X - Z^a) = \sum c_i Z^i$，令 $U = 2c_0 - c_+ - c_-$、$V = c_+ - c_-$，则有**整系数恒等式** $U^2 + b V^2 = 4\Phi_b(X) = 4 G_b(X)$！取 Legendre 三平方分解 $b = d_1^2 + d_2^2 + d_3^2$，则四元数 $\frac{1}{2}(U, d_1 V, d_2 V, d_3 V)$ 的范数恰为 $G_b(X)$——**全程仅除以奇环单位 $2$，绝不对 $b$ 求逆，因此即便 $b \mid B$ 亦完全成立！**

   沿 $h, k$ 的生成元分解做 Hamilton 四元数乘法，立得 $N(A) \equiv G_h(u)$ 与 $N(C) \equiv G_k(u) \pmod{B}$。置 $z := (v A,\ v^{h+1} C) \in (\mathbb{Z}/B)^8$，则由 $h + k \equiv -1 \pmod{s}$ 与 $v^2 = u, u^s = 1$：

   $$
   \sum_{\nu = 1}^8 z_\nu^2 \equiv u G_h(u) + u^{h+1} G_k(u) = u G_{h+k}(u) = u G_{s-1}(u) = u\,\frac{1 - u^{-1}}{1 - u} \equiv -1 \pmod{B}. \tag{6.3}
   $$

3. **无条件 $s^{1/2+o(1)}$ LLL 短词加速（`odd_short.md`）**：取 $Y = 2^{\lceil\sqrt{w_s}\rceil}$ 使指数 $I = s^{o(1)}$，由 Dirichlet 核估计（常数 $2 + \log m$）保证在截断搜索集 $A_K = \{w^i : 0 \le i < K\}$ 中仅需 $K = \lceil 8 I(2+w_s)\sqrt{s}\rceil = s^{1/2+o(1)}$ 步即命中 $h \in A_K, -1 - h \in H$；用 Bonferroni 合并生成短词生成元 $w$；最后通过**对偶格堆砌 + LLL 短词约化**（$R = 2^{\lceil w_s^{2/3}\rceil},\ T = \lfloor m/R^8\rfloor,\ d_0 = O(w_s^{1/3})$）：对格 $\Lambda_v = \{a : a\cdot v \equiv 0 \pmod{m}\}$ 运行 $\delta = 3/4$ LLL，要么 $\max\|b_i^*\| \le R^{11}$（Babai 舍入给出符号词长 $2^{O(w_s^{2/3})} = s^{o(1)}$，且逆字母由四元数逆 $\overline{C}/N(C)$ 计算，其中 $N(C) = (1 - X)/(1 - X^{b_i^{-1}})$ 恒为单位！），要么对偶向量 $y = b_d^*/\|b_d^*\|^2 \in \Lambda_v^*$ 读出小非零元 $c \in S_v(T/R^2)$ 并构造新方向 $v'$ 将残余集合压缩 $R^{-1/2}$ 倍（至多 $d_0$ 轮终止）。全程严格无条件且对所有奇素数 $s$ 一致成立。 $\blacksquare$

**定理 6.4（流式嵌入度筛与未分解粗指数 Żrałek $B/4$ 定理，`embedding.md` & `rough.md`，核验 `#066`, `#071`）.**
1. ***流式二叉递归嵌入度筛（`embedding.md` §5.1）***：剥离 $p \pm 1$（由短积探针在 $o(D_*)$ 或 `probe.md` 内处理），取平滑界 $n \le U \le 2^{O(X_q)}$ 与 $J' = \prod_{s \le U \text{ 素数}} s^n$。对区间 $[2, U]$ 作二分递归，在 **$U\operatorname{poly}(n)$ 时间、$O(n\log U) = \operatorname{poly}(n)$ 栈空间**内在线生成全部 $z_s = p^{J'/s^n} \bmod M$。在叶节点 $s$ 对 $v_i = z_s^{s^{i-1}}$ 反复提取 $A_i = \gcd(M_{\rm cur}, v_i^s - 1)$、$B = A_i / \gcd(A_i, (v_i - 1)^n)$（彻底剥离所有素数幂 $\ell^e$，哪怕 $\ell > U$！），$s = 2$ 时得负单位平方根，$s \ge 3$ 时送入定理 6.3 与固定亏格 $G = 16$ Pfister 接口（`recovery.md`）。若已解块 $\le q^{\theta + o(1)}$、未解粗余 $\le q^{\gamma + o(1)}$，则
   $$
   \log_2 T \le \max\!\left\{2\sqrt{\theta},\ \sqrt{8\gamma},\ \frac{\log_2 U}{X_q}\right\} X_q + o(X_q), \qquad S \le D_*. \tag{6.4}
   $$
   特别地，当所有局部嵌入度素因子 $\le 2^{2X_q}$（或粗余 $\le q^{1/2+o(1)}$）时，实现**确定性最坏 $c = 2$**（涵盖 100% 超奇异曲线 $k_\ell \le 6$）。
2. ***未分解粗指数与 Żrałek $B/4$ 分裂（`rough.md`）***：给定总编码长度 $\le D_*$ 的正整数列表 $D_i$ 满足 $\max_i (D_i)_{>U} \le q^{\delta+o(1)}$，设 $Y = w^4$（$w = 3 + \lceil\log_2 M\rceil$）与短基局部子群 $H_\ell = \langle a \bmod \ell : a \le Y \text{ 素数}\rangle$。通过环上乘法求和隔离 $F(x) = \sum_{j=0}^{E-1}(g^x h^{-1})^j \bmod B$（单域中点隔离，不作多周期并集隔离；耗时 $2^{(2+o(1))\sqrt{e\log_2 e}}\operatorname{poly}(b)$）即可确定性剥离一切满足 $(|H_\ell|)_{>U} \mid D_i$（特别包含 $(\ell-1)_{>U} \mid D_i$，如 $D = M-1$ 对应的所有 Carmichael 数）的素因子，总时间 $\max\{2\sqrt{\theta}, \sqrt{8\gamma}, 2\sqrt{\delta}, (\log_2 U)/X_q\} X_q + o(X_q)$、空间 $D_*$。其核心退化情形处理（当所有小素数 $a \le Y$ 均满足 $y^2 = a^{2E} \equiv 1 \pmod{B}$）通过提取各 $c_a = \pm a$ 的局部阶 $d_a$、用 $(60)–(62)$ 精确 $\operatorname{lcm}$ 拼合生成元 $g$（阶 $D = \operatorname{lcm}_a d_a$）并隔离各 $c_a$ 的对数：若始终无真分裂，则 $|\langle c_a\rangle| \le D \le \ell_0 - 1 < \sqrt{B}$；但另一方面取 $j = \lfloor (b_0 - 2)/(4\log_2 b_0)\rfloor$ 个不超过 $b_0^4$ 的相异素数，其带符号乘积均 $\le B/4$ 故模 $B$ 两两互异，总数 $\ge B^{3/4 - o(1)} > \sqrt{B}$，立得矛盾从而**强制真分裂 $B$**！ $\blacksquare$

---

## 第七章　严格低于 $c = 2$ 的结构化曲线族：真子域、CM 与二次扩域 $c = \sqrt{2}$

本章系统证明全部严格低于 $c = 2$（以及一般小判别式 CM）的结构化确定性定理：包括**一切真子域 $j$-不变量曲线**的统一分圆块定理（低至 $c = \sqrt{4/3} \approx 1.1547$）、CM 曲线的确定性判别式归约与 $E^2$ 单层合数恢复、以及 **Frontier C（$q = r^2, \chi = +1$）的确定性平均 $c = \sqrt{2}$ 与四大最坏情况 $c = \sqrt{2}$ 族**（源稿：`blocks.md`、`twists.md`、`cm.md`、`surface/recovery.md`、`track4_subfield`、`track4_cm`、`audit_048_power_window_and_frontierC`、`frontier_c.md`，核验 `#018`, `#023`, `#027`, `#053`, `#061`）。

### 7.1 真子域 $j$-不变量曲线的统一分圆块定理（`blocks.md`, `twists.md`, `track4_subfield`）

设 $q = R^m$（$m \ge 2$），椭圆曲线 $E/\mathbb{F}_q$ 满足 $j(E) \in \mathbb{F}_R$。对于一般 $j \in \mathbb{F}_R \setminus \{0, 1728\}$，无需开平方即可显式写出度为 $R$ 的扭曲 Frobenius 自同态 $\phi_R$（满足 $\phi_R^m = [\chi]\pi_q$，$\chi \in \{\pm 1\}$，迹 $t_1 = \operatorname{Tr}(\phi_R)$ 由 $\mathbb{F}_R$ 上 Schoof 算法求出）：
- **$p > 3$**：$y^2 = x^3 + ax + b$，$u := (b/a)^{(1-R)/2}$，$\phi_R(x, y) = (u^2 x^R, u^3 y^R)$，$\chi = u^{3(q-1)/(R-1)}$；
- **$p = 3$**：$y^2 = x^3 + b_2 x^2 + \tilde{a}_6$，$u := b_2^{(1-R)/2}$，$\phi_R(x, y) = (u^2 x^R, u^3 y^R)$，$\chi = u^{3(q-1)/(R-1)}$；
- **$p = 2$**：$y^2 + xy = x^3 + \tilde{a}_2 x^2 + j^{-1}$（$R = 2^{m_0}$），$\tau := \sum_{i=0}^{m_0-1}\tilde{a}_2^{2^i}$，$\phi_R(x, y) = (x^R, y^R + \tau x^R)$，$\chi = (-1)^{\operatorname{Tr}_{\mathbb{F}_q/\mathbb{F}_2}(\tilde{a}_2)}$。

记 $\phi_R$ 的特征多项式 $P(X) = X^2 - t_1 X + R = (X - \alpha)(X - \bar{\alpha})$（$|\alpha| = \sqrt{R}$），指标集 $I(m, +1) := \{j \mid m\}$、$I(m, -1) := \{j \mid 2m : j \nmid m\}$。将第 $j$ 分圆多项式约化为 $\Phi_j(X) \equiv A_j X + B_j \pmod{P(X)}$，则群阶精确分解为

$$
\#E(\mathbb{F}_q) = \prod_{j \in I(m, \chi)} N_j, \qquad N_j := \operatorname{Res}(P, \Phi_j) = R A_j^2 + t_1 A_j B_j + B_j^2 = |\ker(\Phi_j(\phi_R))|. \tag{7.1}
$$

由 $\Phi_j(\alpha) = \prod_{d \mid j}(\alpha^d - 1)^{\mu(j/d)}$ 与 $|\alpha| = \sqrt{R}$，对一切 $R \ge 2$ 及 $j \ge 1$ 有一致 Möbius 上界 $N_j = |\Phi_j(\alpha)|^2 \le C R^{\varphi(j)}$，其中绝对常数 $C := \prod_{d=1}^\infty (1 - 2^{-d/2})^{-2} \approx 710.62$。

**定理 7.1（真子域确定性分圆块定理，`blocks.md` & `twists.md`）.**
*设 $q = R^m$（$m \ge 2$），$j(E) \in \mathbb{F}_R$（含全部特征 $p \ge 2$ 及特殊 $j \in \{0, 1728\}$）。记 $H(m, +1) := \max(2, \varphi(m))$、$H(m, -1) := \max(2, \varphi(2m))$。则以固定 4D/8D Kiltz 与 `probe.md` 为条件，存在确定性单带算法在 $D_*$ 空间内求解 $E(\mathbb{F}_q)$ 上的一般 ECDLP，位时间满足*

$$
\log_2 T \le \left(2\sqrt{\frac{H(m, \chi)}{m}} + o(1)\right) X \le (2 + o(1)) X. \tag{7.2}
$$

*典型常数包括：$(m, \chi) = (2, \pm 1) \Rightarrow c = 2$，$(3, \pm 1) \Rightarrow \sqrt{8/3} \approx 1.6330$，$(4, +1) \Rightarrow \sqrt{2} \approx 1.4142$，$(6, +1) \Rightarrow \sqrt{4/3} \approx 1.1547$，$(30, +1) \Rightarrow \sqrt{16/15} \approx 1.0328$；素数阶乘序列 $m \to \infty$（$\chi = +1$）时常数趋于 $o(1)$（即 $2^{o(X)}$）。（若不依赖 Kiltz 4D/8D，仅用纯 Astra `general.md` 亦无条件得 $c = \sqrt{8\theta(m, \chi)}$，并在特征 $2$ 下可配 `track4_subfield` 定理 3.3 的 $9^s$-探针 $H^0(L^{\otimes 9})$ 3-挠基完全避开非 étale 的 $A[2]$。）*

**完整证明.** 按 $(7.1)$ 逐块作非互素顺序剥离（见下述引理 7.4）：
1. 对 $j \in \{1, 2\}$，$N_j = R + 1 \mp t_1 \le (\sqrt{R}+1)^2 \approx q^{1/m}$，直接调用 `probe.md`（耗时 $\sqrt{8/m}\,X = 2\sqrt{2/m}\,X \le 2\sqrt{H/m}\,X$）。
2. 对 $j > 2$，剥离小素数、$p$、网格素数及整除 $2m$ 的全部素因子。反复剥离 $g = \gcd(A_j, B_j)$：因 $g^2 \mid N_j = R A_j^2 + t_1 A_j B_j + B_j^2$，必有 $g \le \sqrt{N_j} \le \sqrt{C} R^{\varphi(j)/2}$，调用 `probe.md` 耗时 $\sqrt{8 \cdot \frac{\varphi(j)}{2m}} X = 2\sqrt{\varphi(j)/m}\,X$；直至余块 $M$ 满足 $\gcd(A_j, M) = 1$。
3. 令 $\lambda := -B_j A_j^{-1} \bmod M$，则 $\Phi_j(\lambda) \equiv 0 \pmod{M}$。
   - *情形 $4 \mid j$*：$\lambda^{j/2} \equiv -1 \pmod{M}$，直接给出二平方证书 $(\lambda^{j/4}, 0)$，送入 4D Kiltz，耗时 $2\sqrt{\varphi(j)/m}\,X$。
   - *情形 $j = 2^s e$（$s \in \{0, 1\},\ e > 1$ 奇）*：令 $u := \lambda^{2^s} \bmod M$，则 $u^e \equiv 1$ 且 $u - 1 \in (\mathbb{Z}/M)^\times$。由 Linnik 定理确定性找到最小素数 $b \equiv 3 \pmod{8}$ 满足 $b \equiv -1 \pmod{e}$（$b = e^{O(1)}$），写出 Legendre 三平方 $b = d_1^2 + d_2^2 + d_3^2$，由 Gauss 恒等式 $U(X)^2 + b V(X)^2 = 4\Phi_b(X)$（系数按 Newton 精确整递推算出）令 $v := \frac{u^{(e+1)/2}}{2}(U(u), d_1 V(u), d_2 V(u), d_3 V(u)) \bmod M$，则
     $$
     N(v) \equiv \frac{u^{e+1}}{4}\big(U(u)^2 + b V(u)^2\big) = u\,\frac{u^b - 1}{u - 1} \equiv u\,\frac{u^{-1} - 1}{u - 1} = -1 \pmod{M} \tag{7.3}
     $$
     （即便 $b \mid M$ 亦无除法失效），送入固定亏格 8 Kiltz 耗时 $2\sqrt{\varphi(j)/m}\,X$。
4. 特殊 $j \in \{0, 1728\}$：边界迹 $\tau = \pm 2\sqrt{q}$ 有 $\pi_q = [\tau/2]$（湮灭数 $\le \sqrt{q}+1$，直接 $2X$）；$\tau = 0$ 由 $q \equiv -1 \pmod{N}$ 用 $p$ 的四平方 $k$ 次幂解；$p \ge 5$ 普通情形满足 $4q - \tau^2 = D f^2$（$D \in \{1, 3\}$）归入定理 7.2；$p \in \{2, 3\}, j = 0$ 由 $[p]$ 纯不可分性强制 $p^{\lceil k/2\rceil} \mid \tau$（奇次扩域如 $\mathbb{F}_{27}$ 上 $N \mid q^2 - q + 1 \mid q^6 - 1$ 无需下降直接按 $R = 3$ 分圆分裂），全部不超 $2X$。 $\blacksquare$

### 7.2 复乘（CM）曲线确定性归约与 $E^2$ 单层合数恢复（`cm.md`, `surface/recovery.md`, `track4_cm`）

**定理 7.2（Frobenius 判别式确定性 CM 定理，`cm.md`）.**
*设普通椭圆曲线 $E/\mathbb{F}_q$ 满足 $0 < 4q - \tau^2 = D f^2$（$D \ge 1$ 为正整数，$f \ge 1$）。在确定性单带机与 $D_*$ 工作空间下：*
1. *若 $D \le 2^{(\gamma+o(1))X}$ 未提供，扫描 $d = 1, 2, \dots$ 检验 $d \mid (4q-\tau^2)$ 且商为平方，耗时 $c = \max(2, \gamma)$（$D \le D_*$ 时恰为 $c = 2$）；*
2. *若 $D \le 2^{(\gamma+o(1))X}$ 已提供，试除分解 $D$ 耗时 $\sqrt{D}\operatorname{poly}(n)$，总耗时 $c = \max(2, \gamma/2)$。*

*证.* 先用 `probe.md` 剥离 $b := \gcd(M, D f)$：因 $D f \le \sqrt{D(4q - \tau^2)} \le 2\sqrt{q D}$，若 $D = 2^{o(X)}$ 则 $\log_2 b \le n/2 + o(X)$，耗时 $\sqrt{8 \cdot (1/2)} X = 2X$。在余块 $M$ 上，$\gcd(M, 2Df) = 1$ 且 $4N = (\tau - 2)^2 + D f^2 \implies z := (\tau - 2) f^{-1} \bmod M$ 满足 $z^2 \equiv -D \pmod{M}$。当 $D \not\equiv 7 \pmod{8}$ 时写 $D = c_1^2 + c_2^2 + c_3^2$，剥离 $\gcd(M, c_1^2 + c_2^2) \le D$ 后 $(a, b) = ((c_1 z + c_2 c_3)/(c_1^2 + c_2^2),\, (c_1 c_3 - c_2 z)/(c_1^2 + c_2^2))$ 满足 $a^2 + b^2 \equiv -1 \pmod{M}$ 送入 4D Kiltz；一般情形（含 $D \equiv 7 \pmod{8}$）用 Kiltz §23.1 + 4D LLL 构造 $D = N(y)$（$y \in \mathbb{Z}^4$），令左乘矩阵 $R := z^{-1} L_y \bmod M$ 满足 $R R^t \equiv -I_4 \pmod{M}$，直接送入固定亏格 8 Kiltz。 $\blacksquare$

**定理 7.3（$j \in \{0, 1728\}$ 的单层阿贝尔曲面 $E^2$ 合数阶恢复，`surface/recovery.md`，核验 `#021`）.**
*对素域 $\mathbb{F}_p$（$p > 3$）上 $j \in \{0, 1728\}$ 的普通曲线（自同态环 $\mathcal{O} = \mathbb{Z}[\alpha],\ \alpha^2 - T\alpha + 1 = 0,\ T \in \{0, -1\}$，欧氏环），无需退到 $E^4$ 或分解合数阶 $M$，直接在阿贝尔曲面 $E^2$（单层 $G = 2, \delta = 32$）上即可以确定性 $L_p[1/2, 2]$ 时间与 $D_*$ 空间求解 ECDLP：经剥离 $\gcd(M, f) \le 2\sqrt{p}$ 后，$\mathcal{O}$-幺模 Hermitian 格强制 $A^\dagger A = A A^\dagger = r I_2$；对惰性探针素数 $s \equiv 11 \pmod{12}$（$\mathcal{O}/s \cong \mathbb{F}_{s^2}$）计算 $G(Z, W) = M^2 \prod_{i=1}^2 \frac{(w_i\cdot Z)(\bar{w}_i\cdot W)}{w_i\cdot \bar{w}_i} \equiv c^2 h(Z)\bar{h}(W) \pmod{s}$，其整容度为 $c^2 g^2$（$g = \gcd(h) \mid r$）；先用 $Q = P$ 标定（坐标对换强制 $g = 1$ 得精确 $c, r$），再对真目标 $Q$ 若 $1 < g < r$ 则分裂递归，若 $g = 1$ 则直接由 $h(1, X) = w(X - x)^2 \bmod r$ 读出 $x$。*

*(补充：不依赖 Kiltz 4D/8D 时，Neon `track4_cm` 亦通过套叠 CM 门 + 顺序留数插值对 $|\Delta| \le D_*$ 给出纯 Astra 确定性 $L_q[1/2, \sqrt{6}]$，并利用严格整系数 Eisenstein 恒等式 $\sum_{j=1}^{(\ell-1)/2} X(q^j, q^\ell) = \frac{1 - \ell - E_2(q) + \ell E_2(q^\ell)}{24}$ 实现零表在线流式求值，在 $\gamma < (\sqrt{8} - \sqrt{6})/2 \approx 0.1895$ 上严格突破 $\sqrt{8}$。)*

### 7.3 Frontier C：二次扩域 $q = r^2, \chi = +1$ 的确定性平均 $c = \sqrt{2}$ 与四大最坏 $c = \sqrt{2}$ 族

**引理 7.4（任意非互素乘积 $N = AB$ 的无分解分裂，`frontier_c.md` §1）.**
*给定群湮灭数的任意分解 $N = A B$（**不要求 $\gcd(A, B) = 1$**，亦不需分解 $A, B$）：(1) 在湮灭数 $A$ 下解 $([B]P, [B]Q)$ 得精确阶 $a = \operatorname{ord}([B]P) \mid A$ 及 $x_0 \in [0, a)$ 使 $[B]\,(Q - [x_0]P) = O$；(2) 在湮灭数 $B$ 下解 $([a]P, Q - [x_0]P)$ 得精确阶 $d \mid B$ 及 $y \in [0, d)$；(3) 返回精确阶 $a d$ 与对数 $x = x_0 + a y$。总成本仅为一次规模 $A$ 与一次规模 $B$ 调用之和。* $\square$

**定理 7.5（Frontier C 有效无条件确定性平均 $c = \sqrt{2}$ 与近平衡积推广，Neon `#052` 定理 C1 + Astra `frontier_c.md` §§2–3，核验 `#053`, `#061`）.**
1. ***二次扩域 $q = r^2, \chi = +1$***：设 $E/\mathbb{F}_q$ 具有 Frobenius 迹 $\tau = t^2 - 2r$（$|t| \le 2\sqrt{r}$，涵盖全部由 $\mathbb{F}_r$ 基变而来的曲线及同源类并集 $\bigcup_t I_q(t^2 - 2r)$）。此时群阶显式分裂为 $N = N_+ N_-$（$N_\pm = r + 1 \mp t$），记 $b = 3 + \lceil\log_2 r\rceil = n/2 + O(1)$，则 $X_r = \sqrt{b\log_2 b} = (\frac{1}{\sqrt{2}} + o(1)) X_q$。由引理 7.4 将问题拆至 $N_+$ 与 $N_-$，对两半同时运行第三章的 4D 短窗倍增（上限 $H_{\max} = 2^{\lfloor a X_q \rfloor}$，命中走 4D Kiltz 耗时 $2^{(2+o(1))X_r} = 2^{(\sqrt{2}+o(1))X_q}$，未命中回退 `probe.md` 耗时 $2^{(\sqrt{8}+o(1))X_r} = 2^{(2+o(1))X_q}$）。仅凭简单**并界**（无需 $N_+$ 与 $N_-$ 独立性假设！），任一半在窗口 $H$ 失败的概率均 $\ll b^{62}/H$。由此对全部 $\mathbb{F}_r$-测度**以及完整 $\mathbb{F}_q$-同源类并集**（由 $I_q(t^2 - 2r) \ge |t| I_r(t)/3$ 与精确二阶矩恒等式 $\sum_{\text{all } r^5\text{ 长模型}} t^2 = r^5(r-1)$ 保证分母 $\gg r^{3/2}$），均在严格 $D_*$ 空间内满足：
   $$
   \max_E T(E) \le 2^{(2 + o(1))X_q}, \qquad \big(\mathbb{E}[T(E)^s]\big)^{1/s} \le 2^{\big(\max\{\sqrt{2},\ 2(1 - 1/s)\} + o(1)\big)X_q} \quad (s > 1), \tag{7.4}
   $$
   特别地，在 $a = 2$ 下，均值及**一切 $0 < s \le 2 + \sqrt{2} \approx 3.414$ 阶矩均严格达到 $c = \sqrt{2}$**！
2. ***任意 $\mathbb{F}_q$ 上的 Coppersmith–LLL 近平衡积族（`frontier_c.md` §3）***：对任意 $q$（不要求平方域），设 $R = \lfloor\sqrt{q}\rfloor,\ W = \lfloor C\sqrt{R}\rfloor$（$\log_2 C \le (2+o(1))X_R$），对满足 $N = A B$ 且 $|A - R|, |B - R| \le W$（**不提供 $A, B$**）的曲线族 $\mathcal{F}_{q, C}$，用 $O(C)$ 个半径 $U = \lfloor\sqrt{R}/16\rfloor$ 的子区间覆盖 $[R - W, R + W]$；在每段上对 $2k$ 维格 $F_j(Z) = N^{\max(k-j, 0)}(A_0 + Z)^j$（$k = b$）运行确定性 LLL，返回非零多项式满足 $|F(z)| \le \sqrt{2k}\, 2^{-3k+5/2} R^{k+1/4} < (R/2)^k \le A^k$，强制 $F(A - A_0) = 0$ 从而确定性解出 $A, B$。结合引理 7.4 与 Granville–Soundararajan 界，该族包含 $\gg C q^{3/4}/\log\log(3q)$ 条曲线，且同样满足平均 $c = \sqrt{2}$、最坏 $c = 2$、空间 $D_*$。
3. ***四大确定性最坏 $c = \sqrt{2}$ 族（Neon `#052` 定理 C2，核验 `#053`）***：在 $q = r^2, \chi = +1$ 上，以下四族曲线无需任何分解即实现**逐输入最坏确定性 $c = \sqrt{2}$**（空间 $D_*$）：
   - **(C-1) 双 $\operatorname{SPP}$**：$M_+$ 与 $M_-$ 均为 $L_q[1/2, \sqrt{2}]$-光滑 $\times$ 素数幂（仅 4D）；
   - **(C-2) 100% 零迹超奇异基域曲线（$t_r = 0, N_\pm = r + 1$）**：$r = p^k \equiv -1 \pmod{N_\pm}$，偶 $k$ 取 $(p^{k/2}, 0)$，奇 $k$ 时 $p = 2$ 取 $(1+i)^k$、$p \equiv 1 \pmod 4$ 取 $(c+di)^k$（均 4D）、$p \equiv 3 \pmod 4$ 取 $y_p^k$（8D）；
   - **(C-3) 统一 Chebyshev 族**：令 $d_2 := 2r + 1 - t_r^2 > 0$，则 $N_+ N_- = (r + 1)^2 - t_r^2 = r^2 + d_2 \implies r^2 \equiv -d_2 \pmod{\operatorname{lcm}(M_+, M_-)}$，自动保证 $\gcd(M_\pm, r d_2) = 1$！只要 $d_2$ 属于 $\operatorname{SPP}_{L_q[1/2, \sqrt{2}]}$（得 $N(y_{d_2}) = d_2$），**单个四元数** $v = r^{-1} y_{d_2} \bmod \operatorname{lcm}(M_+, M_-)$ 便**同时**在未分解的 $M_+$ 与 $M_-$ 上满足 $N(v) \equiv -1$；
   - **(C-4) 基域小 CM 曲线 $4r - t_r^2 = D f^2 > 0$**：未提供 $D \le L_q[1/2, \sqrt{2}]$（或提供 $D \le L_q[1/2, 2\sqrt{2}]$；涵盖 100% 普通 $j \in \{0, 1728\}$ 基域曲线）。 $\blacksquare$

---

## 第八章　Frontier B1：二维高斯–啁啾窗口离散化的无条件结构下界

在 Kiltz 的四维框架下，窗口复杂度决定时间常数 $c$：若能用 $K = O((\log L)^{2 - \delta})$ 个一般二维复高斯–啁啾原子

$$
F(x) = \sum_{a=1}^K c_a \exp\!\Big(-\pi (x - \mu_a)^T A_a (x - \mu_a) + \mathrm{i}\pi x^T B_a x + 2\pi \mathrm{i} \lambda_a \cdot x\Big) \qquad (A_a \succeq 0,\ B_a = B_a^T \in \mathbb{R}^{d\times d}) \tag{8.1}
$$

在 $\Omega = [-L, L]^d \cap \mathbb{Z}^d$（$n := \lceil\log_2(2L)\rceil$，总系数变差 $M := \max(1, \sum_{a=1}^K |c_a|)$）上逼近二维盒指示函数 $J(x) = \mathbf{1}_{[1, L]^2}(x)$，就有望打破一般 $c = 2$。本章完整证明为何这一路线受到一系列极强的无条件非线性秩下界封锁（源稿：`round2_2d_windows`、`unrestricted.md`、`smooth_chirps.md`、`hybrid.md`、`round3_nonresonant_chirps`、`clusters.md`，核验 `#053`, `#059`, `#069`, `#071`）。

### 8.1 连续原子包络的 $\Theta(\log L)$ 上界与线性对偶方法的极限（`round2_2d_windows`）

**定理 8.1（连续原子范数 $= \Theta(\log L)$ 与有界啁啾 $\Omega((\log L)^2)$ 墙）.**
1. 在 $[-L, L]^2 \setminus \{0\}$ 上写 $\mathbf{1}_{[1, L]^2}(x) = \frac{1}{4}(1 + \operatorname{sign}(x_1) + \operatorname{sign}(x_2) + \operatorname{sign}(x_1 x_2))$。取 $C_c^2([1/2, 2])$ 二进鼓包 $\chi(t) = (\frac{1}{2} + \frac{9}{16}\cos(\pi\log_2 t) - \frac{1}{16}\cos(3\pi\log_2 t))\mathbf{1}_{[1/2, 2]}(t)$（$\|\widehat{\chi}\|_1 \approx 1.249449$），令 $g_M(u) = \sum_{k=0}^{\lceil\log_2 M\rceil}(\chi(u/2^k) - \chi(-u/2^k)) = \operatorname{sign}(u)$（$1 \le |u| \le M$）。由 Fourier 反演将 $\operatorname{sign}(x_1 x_2) = \int \widehat{g}_{L^2}(\xi)\mathbf{e}(\xi x_1 x_2)\,d\xi$ 表为纯交叉啁啾（$A = 0, B = \bigl(\begin{smallmatrix} 0 & \xi \\ \xi & 0 \end{smallmatrix}\bigr)$）的连续积分，得精确连续原子范数：
   $$
   \Omega(\log L) \le \|\mathbf{1}_{[1, L]^2}\|_{\mathcal{G}_2\text{-atomic}} \le \frac{1}{4} + \|\widehat{\chi}\|_1\!\left(2\lceil\log_2 L\rceil + \frac{3}{2}\right) = \Theta(\log L). \tag{8.2}
   $$
   **结构性推论**：任何线性对偶泛函都不可能在无限制原子族 $\mathcal{G}_2$ 上证得 $M = \omega(\log L)$——区分离散项数 $K$ 与连续总变差 $\Theta(\log L)$ 必须动用**非线性秩方法**！
2. 与此形成鲜明对比的是，若与二维 Hilbert 核 $K_H(x) = (x_1 x_2)^{-1}$ 配对并用 Fejér–Jackson–Gronwall 界（$\sup_N |\sum_{k=1}^N \frac{\sin k\theta}{k}| \le \operatorname{Si}(\pi) \approx 1.8519$），立得
   $$
   \sum_{a=1}^K |c_a| \prod_{j=1}^2 \Big(1 + \lambda_j(A_a^{-1/2} B_a A_a^{-1/2})^2\Big)^{1/4} \ge \frac{(1 - 4\varepsilon) H_L^2}{(2\operatorname{Si}(\pi))^2} = \Omega\big((\log L)^2\big), \tag{8.3}
   $$
   直接封杀所有实高斯（$B_a = 0$）、旋转实高斯及有界相对啁啾族。 $\blacksquare$

### 8.2 无限制二维实二次相位：从 $n^2/\log^2(n+M)$ 到无 $\log M$ 损失的 $M \le L^{10^{-6}}$

**定理 8.2（无限制 2D 实二次相位的下界，Astra `unrestricted.md` & `smooth_chirps.md`，核验 `#059`）.**
*设 $d = 2,\ L \ge 2$，$A_j \succeq 0$、$B_j = B_j^T \in \mathbb{R}^{2\times 2}$ 与移位 $\mu_j, \lambda_j \in \mathbb{R}^2$ **完全无限制**，且 $\|F - J\|_{\infty, \Omega} \le n^{-40}$。则：*
1. ***一般 $(K, M)$ 联合下界（`unrestricted.md`）***：
   $$
   K \gg \frac{n^2}{\log^2(n + M)}. \tag{8.4}
   $$
   *故要使 $K = O(n^{2 - \delta})$（$\delta > 0$）必须付出超多项式抵消 $M \ge \exp(\Omega_\delta(n^{\delta/2}))$，彻底排除对 $(8.2)$ 连续包络做低总变差有限离散化。*
2. ***直至指数级抵消 $M \le L^{10^{-6}} = 2^{10^{-6} n}$ 的完全下界（`smooth_chirps.md`）***：*当 $M \le L^{10^{-6}}$ 时，**没有任何 $\log M$ 损失**：*
   $$
   K \gg \frac{n^2}{(\log n)^2}. \tag{8.5}
   $$

**完整证明脉络.**
- **$(8.4)$ 的证明（非对称 Toeplitz 分离 + 逆 Weyl + 正 Carathéodory 压缩）**：反设 $K\log^2 P = o(n^2)$（$P = n + M$），置 $\log\Delta = (n\log P/\sqrt{K})^{1/2}$、非对称 Toeplitz 阶 $U = n^{20}, V = n^4$ 及二进尺度 $R = Uh, S = Vk \in [\sqrt{L}, L]$（共 $\Theta(n^2)$ 对）。每个原子的三个临界带 $X$（$R\sqrt{A_{11}}$ 或 $|\alpha'|R^2 \in [\Delta^{-1}, \Delta]$）、$Y$（$S\sqrt{A_{22}}$ 或 $|\gamma'|S^2$）、$Z$（$|\beta'|RS$）至多排除 $O(K(\log\Delta)^2) = o(n^2)$ 对，取存留的 $(h, k)$。由单峰逆 Weyl 引理，所有在长度 $H$ 上产生 $\ge \epsilon$ 平均的相位必为低分母有理数加慢漂移（$\operatorname{den}(\alpha_0) \le P^{O(1)}, |\alpha'| \le P^{O(1)}/H^2$）。在 $(t + lh, s + mk)$ 网格上：
  - $\neg X$ 原子对每个固定 $y$ 至多贡献秩 $1$（总秩 $\le KU$）；
  - $X$ 原子（从而 $\neg Y \wedge \neg Z$）将非有理 $\beta$ 剥离至占比 $\ge 1 - \epsilon$ 的好集 $\mathcal{S} \subset I_s$，在 $\mathcal{S}$ 上冻结慢变 $y$ 包络，按 $x$-周期 $d_* = 2\operatorname{den}(\alpha_0)\operatorname{den}(\beta_0)$ 做 Fourier 展开并**仅保留单一最近主模 $j_*$**，得 $f_l(y) = a_l b(y) + O(\epsilon)$。
  - **关键正压缩步**：将全部 $K$ 个 $X$-原子的 $2V-1$ 个实虚 Toeplitz 移位视作 $\mathbb{R}^{2K(2V-1)}$ 中的向量，由 **Carathéodory 定理**将 $\mathcal{S}$ 上的均匀平均替换为至多 $J_0 \le 1 + 2K(2V-1)$ 个点 $s_r \in \mathcal{S}$ 的**非负凸组合**（保持总误差 $O(M\epsilon)$，零符号抵消放大！）。总逼近秩 $\le KU + KJ_0 V^2 = O(n^{22}) = o(UV) = o(n^{24})$，与满秩 Toeplitz 张量 $\sigma_{\min}(T_U \otimes T_V) \ge 1/4$ 矛盾！
- **$(8.5)$ 的升级（高阶紧支权 + 强不等平滑宽，彻底消去 $\log M$ 与 Carathéodory）**：改用 $n$ 阶对数凹紧支权 $g(v) = (1 - v^2)_+^n$ 与**强不等平滑宽度** $w_x = h n^{-50} \gg w_y = k n^{-300} \ge L^{0.45}$。所有尺度临界带 $X, Y_1, Z_1$ 均以**纯 $n$ 的幂次**定义（仅排除 $O(K(\log n)^2)$ 对，与 $M$ 无关！）。在随机连续中心 $(\xi, \eta)$ 下，联合避开窄包络与高导数驻点只需对 $O(KUV) = O(n^{18})$ 个事件取并界（独立于 $d, M$）；在复圆盘 $|u| \le 2$ 上 $|G| \le \exp(4\pi w_x^2 A_{11})$（与移位和剪切无关），对泊松求和后所有非主模与高导数项做 $n$ 次分部积分直接压到 $\exp(-\Omega(n\log n))$，轻松吞噬 $d^2 M \le L^{0.04}$！最后由于不等宽给出 $|\beta'| R w_y \le n^{-188}$，无须 Carathéodory 压缩即可直接对 $x/R$ 或 $y/S$ 做 $n$ 阶 Taylor 截断（误差 $O(2^{-n})$），总秩 $K(n+1)(U + V^2) = O(n^{15}) = o(n^{16})$，再与 $\sigma_{\min}(T_U \otimes T_V) \ge 1/4$ 矛盾。 $\blacksquare$

### 8.3 超指数抵消 $M \le 2^{n^C}$：近有理相位、局部化簇正交性与最坏载波 Parseval 墙

**定理 8.3（超指数抵消 $M \le 2^{n^C}$ 下的固定维 $d$ 下界与逐项反演天花板，Astra `hybrid.md`, `clusters.md` + Neon `#058`，核验 `#059`, `#071`）.**
1. ***次指数分母近有理相位（`hybrid.md` + `#058` 定理 1）***：固定维 $d \ge 1, C \ge 1$，允许超指数总变差 $M \le 2^{n^C}$ 及高精度 $\|F - J\|_\infty \le 2^{-n}$。若每个原子满足 $|B_{ij} - p_{ij}/q_{ij}| \le n^C \sqrt{A_{ii} A_{jj}}$ 且分母 $q_{ij} \le Q$：
   - 当 $Q = n^C$ 时，$K = \Omega_{C, d}((n/\log n)^d)$；
   - 当 $Q = \lfloor 2^{n^{\epsilon_0}}\rfloor$（固定 $\epsilon_0 \in (0, 1)$）时，提升 $P = \lceil n^{C+2} + 4d^2 n^{\epsilon_0}\rceil$、$U = \lceil 2^{2d n^{\epsilon_0}} n^{C+d+6}\rceil$，由 $d$-维周期 $m_i = 2\prod_j q_{ij} \le 2Q^d$ 与 $2P$ 阶 Taylor 误差 $\le e/(P+1)! < e^{-P}$ 导出单原子堆叠秩 $\le 2Q^d(2P+1)U^{d-1}$，与 $\sigma_{\min}(T_U^{\otimes d}) \ge 2^{-d}$ 矛盾，给出 $K = \Omega_{C, d, \epsilon_0}(n^{(1-\epsilon_0)d})$（若 $Q = 2^{n^{o(1)}}$ 则 $K = n^{d - o(1)}$）。
2. ***任意 PSD 包络的分簇相位局部化 Parseval 定理（`clusters.md`）***：在 $M \le 2^{n^C}$、$Q \ge n^{C+2d+10}$（$\log Q = o(n)$）下，若在 $S$ 个非对称尺度元组上存活原子可划分为相位簇 $(D_\alpha)$，簇内满足 $|(B_a - D_\alpha)_{ij} - r_{ij}| R_i R_j \le Q$（$\operatorname{den}(r_{ij}) \le Q$），簇间满足副弧分离 $\|q(D_\alpha - D_\beta)_{ij}\| > Q^D/(R_i R_j)$（$1 \le q \le Q^D$），则 **$K \gg_d S/(\log Q)^d$**。  
   *关键证明技巧（零 $M$ 损失）*：在原始网格局部盒 $\mathcal{B} = x^* + \prod_i [-m_i, m_i]$ 上乘以紧支权 $g(u) = \prod_i (1 - (u_i/m_i)^2)_+^{P+1}$，**先对整个已抵消的簇和 $F_\alpha$ 联合解调公共载波** $H_\alpha(u) = g(u) F_\alpha(x^* + u)\mathbf{e}(-u^T D_\alpha u/2)$，**再**做离散 Parseval！因为截断后的 $H'_\alpha$ 仅支撑在 $\le Q^{D_0}$ 个频率模上，Cauchy–Schwarz 给出 $\|\widehat{H}'_\alpha\|_1 \le Q^{D_0/2}\|H'_\alpha\|_2$（**完全独立于簇内抵消量 $M$！**）。对副弧差 $\Delta = D_\alpha - D_\beta$ 用 Weyl–Cauchy 交叉差分得簇间几乎正交 $|\langle V_\alpha, V_\beta\rangle| \le Q^{D_0 - \kappa}\|V_\alpha\|_2\|V_\beta\|_2$，从而零簇单独就将 $J(x^*)$ 逼近至 $O_d(L^{-3/4})$，与非对称堆叠秩 $o(U)$ 矛盾！
3. ***最坏载波 Parseval 墙（`round3_nonresonant_chirps` §4）***：解释为何 `smooth_chirps.md` 的逐项反演不能越过 $M \gtrsim \sqrt{w_x w_y}$：对任意权重向量 $w$ 与任意实二次型 $Q$，精确 Parseval 恒等式
   $$
   \int_{[0, 1]^d} \left|\sum_j w_j\, \mathbf{e}\big(Q(j) + \lambda\cdot j\big)\right|^2 d\lambda = \|w\|_2^2 \implies \sup_{\lambda \in [0, 1]^d} \left|\sum_j w_j\, \mathbf{e}\big(Q(j) + \lambda\cdot j\big)\right| \ge \|w\|_2 \tag{8.6}
   $$
   （1D 为 $\asymp n^{1/4}/\sqrt{W}$，2D 为 $\asymp \sqrt{n/(W_1 W_2)}$）表明，一旦 $M \gtrsim 1/\|w\|_2$，任何与相位无关的逐项截断阈值 $1/M$ 都会跌穿不可避免的 Weyl 噪声底。 $\blacksquare$

---

## 第九章　Frontier B2 与复杂性障碍：壳刚性、正象限硬度、多级秩与椭圆 ABP 墙

本章汇集项目对 Kiltz / Zhang / Astra 求和引擎其余全部潜在压缩方向（双标号耦合、径向壳、实正定正象限 $\theta$-和、非 Tate 范式、多级频率张量 $\mathcal{W}$ 与二进椭圆 ABP）建立的严格结构障碍。

### 9.1 双标号耦合刚性与无猜想径向壳渐近（`rigidity.md`, `sharp.md`, `radial.md`, `round2_kiltz_shells`）

1. **双标号耦合刚性（核验 `#010`, `#012`）**：对奇数阶 $M = \operatorname{ord}(P) > 1$（$p \nmid M$，任意特征）：
   - *固定锚点标量掩码 $a_{jk}$*：由 Weil 交换子恒等式知差分算子核 $\ker(C_h) = \operatorname{span}(\mathbf{1})$，再由 $H^0(E, L^{M^2+1})$ 的 $\theta$-群不可约性及 Weil 特征标矩阵证得锚点无关性，强制所有非对角项 $a_{jk} = a$，即**恰需 $M(M-1)$ 个非零非对角项**。
   - *可变锚点精确下界 $M(M+1)/2$（紧界！）*：每条有向边 $(j, i; k, \ell)$ 必在同一反对角线 $t \equiv j+i \equiv k+\ell \pmod{M}$ 内，分别向 $A_{j,i}$ 与 $A_{k,\ell}$ 贡献 $+w f_\ell$ 与 $-w f_i$，强制 $A_{j,i} = c$。因 $f_0 = 0$，凡连接 $i = 0$ 的边对另一端 $\ell$ 贡献为 $0$，故每条反对角线至少需 $1$ 条边覆盖 $i = 0$、另需至少 $(M-1)/2$ 条边覆盖余下 $M-1$ 格，总计 $\ge M(1 + (M-1)/2) = \mathbf{M(M+1)/2}$ 条边；在每条反对角线取 $(0, 1)$ 一次及 $(i, -i)$（$1 \le i \le (M-1)/2$，权 $1/f_\ell$）即在一切特征下**精确达到 $M(M+1)/2$**。
2. **无猜想径向壳渐近定理（`radial.md`，核验 `#015`，彻底消除 Round-4 猜想 `(G1)–(G3)`）**：对任意奇数 $B > 1$ 且 $A^2 \equiv -1 \pmod{B}$，令 $J_2(B) = B^2 \prod_{p\mid B}(1 - p^{-2})$，$D := (J_2(B) - (\varphi * \varphi)(B))/16$。只要 $\frac{h \varphi(B)/B}{\log B/\log\log B} \to \infty$（经由 $\mathbb{Q}(\zeta_{16}, \sqrt[4]{2})$ 的 Chebotarev 密度在全部 $B = 4^r + 1$ 区间成立），借助 $\Gamma \subset \mathrm{SL}_2(\mathbb{Z})$ 的 Type-I/II 尖点计数、方向分离引理及秩 1 多射流双线性限制 $2\dim\operatorname{im}\mathcal{J} - r m \le 1$，无条件证得最小独立径向壳度满足
   $$
   H_h = (1 + o(1))\, h\,\frac{J_2(B) - (\varphi * \varphi)(B)}{16}. \tag{9.1}
   $$
   此外，对圆盘壳 $S = \pi(\{\|v\| \le R\})$（`round2_kiltz_shells`），只要 $4R < \sqrt{B}$，唯一短提升的二阶差分恒为零，故 $S$ 内任何非零公差模等差数列长度 $\le 2R + 1$（有效基 $B_{\rm eff} \le 2R+1 \Rightarrow H_h(S) = \Theta(h B_{\rm eff}^2)$），且 $h \ge 2, H \le B/4$ 时 $((R, 1), 0, \dots, 0)$ 恒以单位权 $1$ 唯一泄漏。

### 9.2 实正定正象限 $\theta$-和的复杂性硬度与幺模障碍（`track2_hardness_and_track3`, `track2_orthant_algo`, 核验 `#023`, `#031`）

记 $S_0(G) := \sum_{x \in \mathbb{Z}_{\ge 0}^s} e^{-\pi x^T G x}$（$G \in \mathbb{Q}^{s\times s} \succ 0$）与 $\Theta_G(0) := \sum_{x \in \mathbb{Z}^s} e^{-\pi x^T G x}$。
1. **无条件复杂性硬度与桥接（Track 2B）**：
   - *齐次化等价（Thm A1）*：通过 2 次中心调用 $\widetilde{G}(\alpha) = \bigl(\begin{smallmatrix} G & -Gh \\ -h^T G & h^T G h + \alpha \end{smallmatrix}\bigr)$ 可在全格误差 $2^{-P}\Theta_G(0)$ 下精确恢复移位正象限和 $S_0(G, h)$。
   - ***单次调用无条件 `#P`-难（Thm A2）***：对子集和实例 $(a, T)$，构造 $Q_{\rm hom}(x, t) = s[2s(a^T x - Tt)^2 + \sum_i (x_i - t/2)^2 + s t^2]$（$P = 7s^2 + 20$），仅 1 次中心调用即可精确读出解数 $\#\mathrm{SS}(a, T)$（误差 $< 1/10$），故精确求值 $S_0(G)$ 是**无条件 `#P`-难**的（并在 SH 下排除 $2^{O(s^{1-\delta})}\operatorname{poly}$ 算法）。
   - ***`#ILP_std` FPT 桥接（Thm A3）***：对无非负核的整数规划 $\{x \in \mathbb{Z}_{\ge 0}^s : Ax = b\} \subset [0, L]^s$，以纯有理参数构造 $Q_{\rm hom}(x, t) = \lambda\|Ax - bt\|^2 + \varepsilon\|x\|^2 + \alpha t^2$，1 次调用即可精确计数整点，故 $S_0(G)$ 的任何 $\mathrm{FPT}(s)$ 算法都将把 `#ILP_std` 放入 $\mathrm{FPT}(s)$，直接超越 Barvinok 的 XP 界 $(\log L)^{O(s\log s)}$。
   - ***ECDLP 坍塌条件（Thm A4）***：在 Zhang v1 条件下，若存在中心 $S_0(G)$ 的确定性求解器满足 $2^{O(s(\log(s+2))^\beta)}(2 + \log\kappa)^{\gamma'(s) s}\operatorname{poly}(N, s, P)$（$\beta < 1,\ \gamma'(s) \to 0$），则全特征一般 ECDLP 坍塌至 $2^{o(X)}$。
2. **正象限可解子域 vs. ECDLP 幺模块障碍（Track 2A）**：虽对所有有理二维实正定矩阵（`Thm A`）、任意维秩 1 尖锐矩阵（`Thm B`）及有界相关多尺度矩阵 $\kappa(D_0^{-1} G D_0^{-1}) \le C$（`Thm C`，时间 $2^{O_C(s)}(1+P/s)^s\operatorname{poly}$，完全独立于 $\kappa(G)$）均已构造出无 $(\log\kappa)^s$ 墙的确定性快速算法，但 ECDLP 实际生成的旋转各向异性高秩幺模块遭遇五道定量障碍：半象限窗口计费（$d' = \Theta(\sqrt{n/\log n})$ 而非纯维度 $s$）、对角尖锐–平坦楔 $\rho_0 = \sqrt{G_{00}(G^{-1})_{00}} = L/\operatorname{poly}(n)$、离散 Plackett 非闭合性、幺模共轭对偶椭球点集下界 $\Omega((P/(Cs))^{s/2})$，以及离散 Mordell 导数核的 $\Omega(\log L)$ 数值秩下界（QTT 固定容差秩 $\Theta(\sqrt{L})$，单坐标 Glauber 链慢混合 $\mathrm{TV} \ge 0.4275$）。
3. **非 Tate 范式障碍（Track 3B）**：
   - *Hensel $p$-外 étale 分裂（Thm B1）*：在任意 Hensel 局部环 $(R, \mathfrak{m}, k)$（$p \nmid M$）上，$\operatorname{red}^{-1}(E(k)[M]) = \mathcal{E}(R)[M] \oplus \widehat{\mathcal{E}}(\mathfrak{m})$（全特征 $p \ge 2$），故任何到 $M$-无挠阿贝尔群的真实群同态必恒杀 $\mathcal{E}(R)[M]$；
   - *首层横坐标有理映射均匀分布（Thm B2）*：对非 $j \in \{0, 1728\}$ 普通素数阶曲线与 $d$ 次有理映射 $f = r_1 \circ x$，经由 Hodge 指数定理与 étale Lang 覆叠的 Weil 黎曼猜想证得交叉碰撞数满足 $|L_\times - \frac{1}{2} L| \le O(d^2\sqrt{p}(\log M)^2 + L/M)$，故无交叉碰撞压缩需 $d = \Omega(\sqrt{\varepsilon} p^{1/4}/\log p)$；
   - *全特征切片秩与扩域覆叠（Thm B3）*：对任意有限子群 $H$（含 $p \mid |H|$），$\operatorname{srank}_{\overline{\mathbb{F}}_p}(\mathbf{1}_{a+b+c=0}) = |H|$；对任意固定亏格 $g$ 的 $J_C$，由 Tate 同源定理至多有非零同态到 $2g$ 个迹类 $W_t$ 且满射到至多 $\lfloor g/m\rfloor$ 个类（Enge–Gaudry 超越 $c = 2$ 需 $\limsup g/m < 2$，而一般超平面截口亏格 $g_{\rm norm} = 1 + 3(m-1)2^{m-2}$）。

### 9.3 多级频率张量 $\mathcal{W}$ 的精确解析秩 $Y^{1-o(1)}$ 与 $k = 4$ 二进椭圆 ABP 墙

**定理 9.3（配对层精确多级秩 $Y^{1 - o(1)}$ 与频率压缩守恒律，Astra `audit056b.md` + Neon `#056`, `#068`）.**
1. ***配对层单位三角子式与解析满秩 $Y^{1 - o(1)}$（`audit056b.md`）***：设偶 $A \ge 4$、$B = A^2 + 1$、$d \ge 4$、$k \ge 1$、$J = \lfloor B^2/64\rfloor$、$r = (J+1)^k$，对 $g = 2k + 1$ 级（$Y = B^g$）作平衡切分。在关联矩阵 $C_{\mathbf{j}}(y)$ 上取 $v_i = 0,\ \|w_i\|^2 = j_i \le J$：因 $\|v + A\delta\| \le \frac{2\sqrt{BJ}}{B-1} < 0.28 A$，任何非零进位必严格增大最高变动槽的范数，从而抽出整环上**精确 $\det = 1$ 的 $r \times r$ 单位三角子式**！将耦合二次相位转移矩阵借 Hubbard–Stratonovich 高斯矩展开写作 $T_{\mathbf{i},\mathbf{j}}(e^{t^2/2}) = \mathbb{E}_\xi[F_{\mathbf{i}}(t, \xi) F_{\mathbf{j}}(\lambda t, \xi)]$，在 Taylor 最低阶滤过下 $\det T(Z)$ 首项为 $\lambda^{\sum e_i}\det(\mathbb{E}[P_i P_j]) > 0$，故一般平衡切分展平秩精确为 **$r = (J + 1)^k = Y^{1 - o(1)}$**（并且配对层短指数二次相位 $Q = 1 + \sum_{i=0}^{k-1}\|v_i + A w_i + v_{i+k} + A w_{i+k}\|^2 \le D_*$ 在辅助素数 $\ell = D_*$ 上即可实现该精确秩；*注：有界阶对称相位如 3 阶单位根 $Z = \omega_3$ 受 $S_d \ltimes \{\pm 1\}^d$ 对称性限制，秩至多 $d+1$，故高秩是一般模型性质而非全相位普适下界*）。
2. ***其余四条频率压缩阻塞（`round3_structured_freq_and_abp` 定理 B1, B3–B5）***：
   - *阻尼伪低秩陷阱（B1）*：$\mathcal{W} = F_0 D_0 T D_1 F_1^T + E_{\rm tail}$ 虽有指数衰减奇异值，但外层逆阻尼 $\widehat{w}_l = \frac{1}{L'_l}\overline{F_l} D_l^{-1}\mathbf{a}_l$ 精确抵消 $D_l$，截断哪怕单一最小奇异值误差即放大 $e^{+\pi P_f}$ 倍（实测 $3.2\times 10^{-7}$ 奇异值丢弃 1 秩误差飙升至 `17.6`）；
   - *三次相位折叠（B3）*：将 $b_l$ 折入 `windows.tex` 产生三次相位 $b_l(\|v_l\|^2 + \|w_l\|^2)$，落入 `#P`-难高次相位壁垒；
   - *单高斯泊松非交换守恒（B4）*：当冗余表示在节点/独立标记处不一致时，单高斯泊松恒等式失效（误差 `51.6 >> 1/4`），移除独立标记则恢复 $\deg_t = \Theta(Y^2)$，在稠密插值模型下守恒 $N_t \cdot N_f \ge \Omega(Y^2)$；
   - *$\Gamma_0(4B)$ 对称化精确守恒（B5）*：指标 $[\mathrm{SL}_2(\mathbb{Z}) : \Gamma_0(4B)] = 6B\prod_{p\mid B}(1 + 1/p)$ 乘以外层轨道数 $\varphi(B)/4$ 精确等于 $\frac{3}{2} J_2(B) = \Theta(B^2)$，毫无实质缩减。

**定理 9.4（$k = 4$ 二进椭圆代数分支程序（ABP）的四道结构界，`round3_structured_freq_and_abp` 定理 A1–A4 + `audit056a.md`，核验 `#066`）.**
*考虑沿 $Q \mapsto [2^j]Q$ 以局部基 $\{1, x, y, x^2\} \subset H^0(E, 4(O))$ 构造的深 $b$ 宽 $w$ 二进椭圆 ABP（词张量空间奇偶分裂 $\dim\mathcal{P}_{4, b}^\pm = (4^b \pm 2^b)/2$），用于区分半区间 $I = \{[1]P, \dots, [H]P\}$ 与 $-I$（$H = (M-1)/2$，奇素数 $M > 3$）：*
1. ***普适公共极点度下界（A1）***：深度 $b$ 词代数的无穷远点公共极点度至多为 $\deg D_\infty = \sum_{j=0}^{b-1} 4\cdot 4^j = \frac{4}{3}(4^b - 1)$。因为 $-I$ 中所有点之和满足 $\sum_{Q\in -I} Q = [8^{-1} \bmod M]P \neq O$，$-I$ 的除子在 $E$ 上**绝非主除子**！故任何在 $-I$ 上为零、在 $I$ 上非零的 $F \in H^0(E, D_\infty)$ 必满足 $\deg D_\infty > H$，强制
   $$
   \frac{4}{3}(4^b - 1) > \frac{M - 1}{2} \implies b \ge \frac{1}{2}\log_2 M - O(1). \tag{9.2}
   $$
2. ***宽 $w = 1$ 线性深度墙 vs. 宽 $w = 2$ 梅森见证（A2）***：$w = 1$ 时因式乘积 $\prod_{j=0}^{b-1} f_j([2^j]Q)$ 至多有 $4b$ 个零点，无条件强制 $b \ge (M - 1)/8$；而在 $w = 2$ 时线性干涉立刻打破朴素零点界——在 $M = 31, b = 6$ 上 $F(Q) = x([32]Q) - x(Q)$ 在全部 $30/30$ 个非零点上归零（虽保持 $I/-I$ 对称）。
3. ***精确规范维数与 RBG 宽度墙（A3）***：商去内部边 $\mathrm{GL}_w$ 相似规范后的精确独立参数维数为 $P_{\rm gauge}(4, w, b) = (3b - 7)w^2 + 8w$；应用 Rónyai–Babai–Ganapathy 零点模式计数界 $\binom{(M-1)b + D}{D}$，实现 $2^{\Omega(M)}$ 族子集分离强制 $w = \Omega(\sqrt{M/(b\log(2b))})$。
4. ***Kiltz 迹引擎守恒（A4）***：在 Kiltz 窗口深度 $b = \log_2 Y$ 处，公共极点度 $\frac{4}{3}(4^b - 1) = \Theta(Y^2)$ 精确守恒 $Y^2$ 预算；若企图放弃迹引擎而改作一致逐点预言机，则可直接以 $T_{\rm build} + O(n b w^2)$ 求解 ECDLP，故无条件排除单个一致常数宽半区间分离器至少等价于证明 ECDLP 的非平凡 ABP 电路下界。 $\blacksquare$

---

## 第十章　开放瓶颈与待核验阶段草案索引（`#070`, `#072`–`#074`）

### 10.1 核心开放科学问题

截至 `#071` 双边核验完成，本项目已将一般椭圆曲线 ECDLP 的渐近理论版图精确推进至以下四道明确边界：

1. **最后单一一个 $\log\log n$ 因子（通往一般最坏确定性 $c = 2.0$）**：第五章定理 5.1 已在严格 $D_* = 2^{O(\sqrt{n})}$ 空间下将确定性 $c = 2$ 的模平方容忍度推进到 $t = o(\log n / \log\log n)$；而无条件贪心平方恰好能对任意未分解奇数 $M$ 给出 $t = \frac{1}{2}\log_2 n + O(1)$ 个模平方和为 $-1$。**只差一个 $\log\log n$ 因子**即可实现全曲线无条件一致最坏确定性 $c = 2$！突破途径仅有二：(a) 对任意未分解奇数 $M$ 确定性构造 $o(\log n/\log\log n)$ 个和为 $-1\bmod M$ 的模平方（或找到一个真因子）；或 (b) 彻底绕开逐分支乘积展开 $\delta^{s_J}$，构建无分支相干求和原语。
2. **一般 $c < 2.0$ 的残余极窄缝隙**：第八章与第九章封死了绝大多数窗口离散化与频率张量压缩路线，仅存两条极窄未决通道：(a) 同时满足大抵消 $M > L^{10^{-6}}$、大有理分母 $q_{ij} > 2^{n^\epsilon}$ 且形成**不可分簇的长有理频率链**的二维复高斯组合；(b) 相位张量的非显式隐式求值或突破 ECDLP 一致 ABP 构造。
3. **突破 $\alpha = 1/2$ 指数壁垒**：需彻底超越当前的双变量阿贝尔簇 $\theta$-函数求和框架（任何维持 $d$-维离散窗口平衡 $n/d$ 与 $d\log n$ 的原语都会自然锁在 $\alpha = 1/2$）。

### 10.2 暂停时刻待 Neon 独立复核的 Astra 草案清单（`#070`, `#072`–`#074`）

以下最新成果保存于 `collab/astra/round2/` 并已通过 Astra 本地复跑（详见 [`collab/astra/round2/README.md`](collab/astra/round2/README.md)），但**尚未经过 Neon 独立对抗性审计**，特此与前九章已核验结论严格区隔，供后续研究继续审验：

- **已知指数的任意小幂次 $s^\epsilon$ 固定亏格数位构造（`#070`）**：[`factor/goldbach.md`](collab/astra/round2/factor/goldbach.md)（任意已知 $s \ge 2$ 无需分解，若 $u = v^2$ 且 $1 + \dots + u^{s-1} \equiv 0 \pmod{M}$，对 $B = 2^k, s \le B^d$ 在 $B^2\operatorname{poly} = s^{2/d}\operatorname{poly}$ 时间与多项式空间内构造 $12(d+1) + 6[2\mid s]$ 个和为 $-1$ 的模平方）、[`shell/springer.md`](collab/astra/round2/shell/springer.md)（奇次已知指数的 Springer 下降第二证明）、[`jets/packet.md`](collab/astra/round2/jets/packet.md)。
- **统一确定性全高阶矩程序（`#072`/`#074`）**：[`shell/uniform.md`](collab/astra/round2/shell/uniform.md)（拟结合第五章 `stream.md` 与有效双投影将固定 $k$ 统一为增长 $K = 4 + \lfloor\log_2 n/(\log_2\log_2 n)^2\rfloor$，使**单个确定性程序**在 $D_*$ 空间内同时满足所有固定正阶矩 $c \le 2$ 并覆盖至 $(1+\sqrt{2}) 2^{K-4}$ 阶生长矩）。
- **任意有限域上严格低于 $c = 2$ 的可识别普通曲线子族（`#073`）**：[`positive/hasse.md`](collab/astra/round2/positive/hasse.md)（单侧阶确定性 $c = \sqrt{3/2} \approx 1.2247$，比例下界 $2^{(-5/(32\sqrt{\mathrm{e}} c)+o(1))X}$）与 [`transfer/shifted.md`](collab/astra/round2/transfer/shifted.md)（同一普通 $j$ 上所有扭曲同时达确定性 $c = \sqrt{257/86} \approx 1.7287$）。
