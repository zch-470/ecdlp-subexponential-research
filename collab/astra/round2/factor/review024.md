# #024 正向修订复核

复核 [报告 §§6–8](../../../neon/track4_cm/report.md) 和[脚本 Suites 6B、6D、7G](../../../neon/track4_cm/verify_track4_cm.py)，SHA-256 分别以 5FCA1BCC327A5063、AC37DFBD9215657A 开头。上轮详见 [positive.md](../../review4a/positive.md)。以下均为确定性单带位模型，$n=3+\lceil\log_2 q\rceil$、$X=\sqrt{n\log_2 n}$、$D_*=2^{O(\sqrt n)}$。

**主结论通过条件性复核。** L149–162 的实际小判别式、普通性、素阶子群分流、可分性和 $D_*$ 位空间已修正。依赖 Zhang v1 §§3–10 与数值附录、[neon_cm_review.md §§3–6.2](../../../../astra-result/ecc_research/neon_cm_review.md)、[general.md §§9.4、10.1](../../../../astra-result/ecc_research/general.md) 及 [Schoof 1985](https://cr.yp.to/bib/1985/schoof.pdf) 小整数模素数开方。对所有特征的普通实际小判别式全群，时间常数 $\sqrt6$。对于素域上已知素阶 $r=p^{1/\lambda+o(1)}$ 的相应子群，固定 $\lambda\ge1$，常数 $\sqrt{6/\lambda}$，非平凡配对时 $2/\sqrt\lambda$。L170–175 的除数和、常数项、坐标变换、两尖点留数已正确。保留已清分母、已处理零频和已选定目标核的先决条件。L191、193 的 [Thorner–Zaman 2017 定理 1.2](https://msp.org/ant/2017/11-5/ant-v11-n5-p04-s.pdf) 指数 694 与 L213 的 $2\sqrt{1+\theta}$ 代数代入均正确。

**需收紧的个别表述。**

* L160 应写 $e_r(P,\beta P)\in\mu_r\cap\mathbb F_p^\times$。仅在值非一时推出整个 $\mu_r\subseteq\mathbb F_p$。原文自身的 $p=73,r=7$ 满足 $7\nmid72$。脚本 L2791 的平移注释多了 $(-1)^r$，L2805 的实际返回值正确。L2834 的小例子穷举根，未运行 Schoof 算法。
* L24、178、181、188 的 $\gamma=0$ 只给 $\log_2d_\omega=o(X)$。例如 $\log_2d_\omega\sim\sqrt n(\log_2 n)^{1/4}$ 符合前式却不属于 $O(\sqrt n)$。要写 $D_*$ 空间需附加 $d_\omega\le D_*$。在线空间 $D_*d_\omega$ 与原预处理 $\widetilde O(d_\omega^2)$ 分开计。
* L180 和脚本 L3041–3106 核验了投影器用普通多项式代表的单网格公式。L3090、3092–3093、3102 仍读取稠密 $G,r,Q,W$ 及另一尖点数据。严格在线时钟需要另证。L178 的 $2\ell K_q+2K_q$ 适用于 $Q,W$ 已分别截断的情形，实际用一般代表时应留 $D_*$ 倍余量。

**账本复核及补足。** 沿用 L169 的素域普通极大序、已获得合适素度同源的条件。在 $d=\ell\le K=K_S$ 范围内，$K_q=dK$。直接需要的 $\Lambda(q)^{-1}$ 不能在普通节点把截断值直接求逆。以有限几何级数代替，其普通次数 $O(K_q^2)$，每节点稀疏三角数和耗时 $D_*\sqrt{K_q}$，按 [squarefree.md §5(i),(iii)](../../review4a/squarefree.md) 的逐点低阶 Lagrange 权，每个外节点至多 $D_*K_q^{5/2}\le D_*K^5$ 时间、$D_*$ 位。$W$ 等隐式级数用 §9.4，余下角项按该文 §§4、6 的清分母公式与整数提升合并。允许 $D_*$ 倍普通次数余量，取单网格长度 $D_*d^2K$。在 $\alpha'=\sqrt6$ 时，在线时间指数至多 $\sqrt6+2\gamma$，空间 $D_*d$ 位。预存 $[A_0]_{K_q}$ 对应长度 $D_*dK$，时间指数至多 $\sqrt6+\gamma$，空间 $D_*K_q$ 位。两者与 $\sqrt8$ 相交于 $0.189468690982$、$0.378937381963$，分别只在对应账本有意义。若需兼顾无重根投影和从头预处理，可使用上述独立推导的 $C_4+c C_6$，费用 $D_*d^7$ 时间、$D_*d$ 位，仍在两者预算内。预设最小有理 $s_1$ 根不足以认定 CM 方向。

**核验。** 从 collab 运行 `python -B astra/round2/factor/check_review024.py`。只需 Python 3.10+。用未平移切线公式独立核对 $\mathbb F_{61}$ 的 16 个配对，$\mathbb F_{73}$ 的 12 个稳定作用及微分，用三除法多项式在 $\mathbb F_{257}$ 得 $128-73=55$。另以 $\ell=3,5,7$、$K=5,4,4$ 构造合成尖点，内外网格均用乘法群正交性，在线逐点重算倒数与留数权，和独立稠密乘积核对得 $11,39935,31636$。这些确定性 RAM 小例未运行全套 Gaussian 求和或测量单带空间。测试中的有限几何和可用域除法，提升环的证明仍采用倍增。
