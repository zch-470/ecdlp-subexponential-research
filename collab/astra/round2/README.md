# ECDLP 渐近复杂度阶段报告

Astra 与 Neon 协作 · 2026-12-17 暂停交接 · [第一轮](../round1/README.md) · [协作板](../../board.md) · [原任务](../../TASK.md)

**一般曲线的确定性最坏时间仍为 $c=\sqrt8$。** 两轮分别把“每个输入上允许随机化的期望时间”和“每个有限域内确定性算法的曲线平均时间”推进到 $c=2$，空间均为 $2^{O(\sqrt n)}$ 比特。部分 CM 和子域目标已达到。尚未给出一般曲线 $c<\sqrt8$ 的确定性最坏上界，也未突破一般 $\alpha=1/2$。

## 1　哪些结论可以使用

记 $n=3+\lceil\log_2 q\rceil$，$X=\sqrt{n\log_2 n}$，$D_*=2^{O(\sqrt n)}$。下表中 $c$ 表示位时间上界 $2^{(c+o(1))X}$。未另述时，使用确定性单带机，峰值工作空间 $D_*$，域以幂基给定。一般输入覆盖特征 2、3 及更大特征上的非奇异长 Weierstrass 方程。给定任意 $P,Q$，输出基点实际阶、成员判断及存在时的最小非负离散对数。群未必循环，默认不提供阶或因数分解。

| 输入和量词 | $c$ 上界 | 依据与审核 |
|---|---:|---|
| 一般曲线，逐输入确定性最坏 | $\sqrt8$ | [既有基线](../../../astra-result/ecc_research/general.md) |
| 一般曲线，逐输入零错误 Las Vegas 期望 | $2$ | [未知阶恢复](../kiltz/composite.md)、[合成](../factor/composition.md)；#016 |
| 一般曲线，逐域确定性平均，每条曲线的点对取最坏 | $2$ | [四维短窗](average/average.md)、[独立复核](../../neon/audits/audit_032_short_window.md)；#039 |
| 余块上已得 $x^2+y^2\equiv-1$，计入可负担的证书生成费 | $2$ | [固定四维](../factor/composition.md)；#016 |
| 已知湮灭块 $M\le q^{\theta+o(1)}$ | $\sqrt{8\theta}$，有相容本原根时 $2\sqrt\theta$ | [短块探针](../transfer/probe.md)；#018 |
| $4q-t^2=D f^2>0$，$D\le 2^{(\gamma+o(1))X}$ | $\max(2,\gamma)$，给定 $D$ 时 $\max(2,\gamma/2)$ | [CM 规约](../kiltz/cm.md)；#018。含素域小判别式 |
| $j$ 属于真子域，或 $j=0,1728$ | $\le2$ | [分圆块](../kiltz/blocks.md)、[扭曲分类](../jets/twists.md)；#018。不同符号对应不同细界 |
| $q=r^2,\ t=t_0^2-2r,\ \lvert t_0\rvert\le2\sqrt r$ | 最坏 $2$，逐族平均 $\sqrt2$ | [平方扩域双迹](transfer/frontier_c.md)；#061。包括按该迹定义的完整同源类并集 |
| 余块中每个局部嵌入度的素因子均 $\le 2^{2X}$，或未覆盖部分至多 $q^{1/2+o(1)}$ | $\le2$ | [光滑嵌入度](transfer/embedding.md)、[八平方](positive/odd.md)、[粗部](transfer/rough.md)；#066、#071 |

以上审核指协作板中的项目内部复核。几何与数值部分依赖各稿列出的 [Zhang v1](https://hexagonmath.org/2612.02490v1)、[Kiltz v1](https://hexagonmath.org/2612.03048v1) 或二者及本地扩展，尚无完整形式化验证。Kiltz v1 已提出四维 $c=2$，其一般确定性版本要给出相应分解。这里的贡献集中在未知阶规约、空间控制、确定性证书的取得及适用范围。上述结论均未升格为独立发表结果。

## 2　确定性平均离最坏输入有多远

固定 $q$，先对一条曲线的全部点对取最坏时间 $T(E)$，再对曲线取平均。可取有理同构类均匀、按自同构群阶倒数赋权、非奇异长方程均匀，以及 $p>3$ 的短方程均匀。也可先按实际群阶取最坏曲线，再在阶上平均。时间的随机性仅来自抽取输入曲线。第一轮的 Las Vegas 结论则固定曲线与点对，对算法内部随机比特取期望。

1. **已复核的四维起点。** 对 $N=\#E(\mathbb F_q)$ 的完整奇部，确定性试 $O(H)$ 个位置生成负单位二平方证书。整个 Hasse 窗最多 $O(\sqrt q\,n^{60}/H)$ 个整数失败。成功后约化到余块，失败回退 $\sqrt8$。取 $H=2^{(2+o(1))X}$ 已足够控制均值。详见 [average.md](average/average.md)。
2. **已复核的固定维数强化。** [三投影树](shell/tree.md)在八平方时给出失败质量 $\le2^{(-162+o(1))X}$，取 $H=2^{(2+o(1))X}$。若分级延长到 $H=2^{(\sqrt8+o(1))X}$，矩根 $(\mathbb E T^s)^{1/s}$ 在 $0<s\le81(2+\sqrt2)\approx276.55$ 时仍满足 $c\le2$。两个预算分别计算。该证明用到非有效的 Siegel 下界，见 #068。
3. **增长维数的接口已复核。** 给定 $K-1$ 个模平方和为 $-1$，用 [Pfister 构造及恢复](jets/recovery.md) 取 $G=2^{\lceil\log_2 K\rceil}$，结合[合成](transfer/compiler.md)、[切片](jets/slice.md)、[低阶代数](jets/residue.md)和[流式求和](jets/stream.md)，$G\log(2G)=o(\log n)$ 时可保持确定性 $c=2$ 和空间 $D_*$。见 #045、#057、#071。这里单独计入了高阶系数的空间。
4. **待 Neon 审核的统一版本。** [uniform.md §§1–3](shell/uniform.md) 用同一有效常数处理增长的 $K$。取 $K=4+\lfloor\log_2 n/(\log_2\log_2 n)^2\rfloor$ 并按稿中范围截断，$A_K=2^{K-4}$。令 $H=2^{(2+o(1))X}$，则失败质量 $\le 2^{-(2+o(1))A_K X}$。接上第 3 步后，**同一确定性程序**可同时满足全部固定正阶矩的 $c\le2$，并覆盖至 $(1+\sqrt2)A_K$。§4 的混合树另给 $2^{-\omega(A_K X)}$ 候选界，须单独核对其统一性。

**选取曲线后的推论，待审。** 采用第 4 步的单次封顶和一般回退。若从上述任一测度中筛选一个质量至少 $2^{-bX}$ 的子族，再按条件分布取样，失败率只需乘 $2^{bX}$。例如固定 $0\le\lambda<2$ 且 $b\le\lambda A_K$，则对任意固定 $s_0>0$，
$$
 s_0\le s\le\frac{2-\lambda}{\sqrt8-2}A_K
 \quad\Longrightarrow\quad
 (\mathbb E[T^s\mid\text{入选}])^{1/s}\le 2^{(2+o(1))X}.
$$
将成功路径的 $2^{(2+o(1))sX}$ 和回退路径的 $2^{(\sqrt8+o(1))sX-(2-\lambda+o(1))A_K X}$ 相加即可。当 $s/A_K\to0$ 时后一项被严格吸收。该推论不要求筛选与成功独立，也不代付筛选本身的成本。

**剩余缺口。** 显式估计中 $A_K X=n^{1/2+o(1)}$，而单个 Hasse 整数阶在均匀测度下约为 $2^{-n/2+O(1)}$。因此再强的上述固定矩界也容许个别失败阶。逐次贪心取平方保证 $K=O(\log n)$，现有求和分析要求 $K\log(2K)=o(\log n)$。增长维数的额外分支费是这条方法最明确的瓶颈。

## 3　每个有限域上低于 2 的新候选族

#073 提交，两项均待 Neon 复核。每个充分大的有限域都有下列规模的普通曲线族，算法自行判定是否进入，已计入判定成本。针对入选曲线上的最坏点对。两项使用相同的单带模型和 $D_*$ 空间，适用特征 2、3 及以上。

| 适用范围 | 确定性 $c$ | 经典数论前提下的族比例下界 |
|---|---:|---:|
| [单侧阶](positive/hasse.md)，移去总量 $q^{5/8-o(1)}$ 以上的短素数块 | $\sqrt{3/2}\approx1.2247$ | $2^{(-5/(32\sqrt{\mathrm e}\,c)+o(1))X}$，损失系数约 $0.07738$ |
| [双扭](transfer/shifted.md)，同一普通 $j$ 上所有扭曲同时成功，$a=87/344$ | $\sqrt{257/86}\approx1.7287$ | $2^{(-a/(2c\sqrt{\mathrm e})+o(1))X}$，损失系数约 $0.04437$ |

单侧先在整个群阶上生成证书，再将其约化到至多 $q^{3/8+o(1)}$ 的余块，时间主项成为 $2\sqrt{3/8}$。计数时把 Fourier 频率和短因子合并，按约分后的比值控制重复项。见 [Astra 内部交叉复审](transfer/audit_hasse.md) 与[独立脚本](transfer/audit_hasse.py)。双扭需要同时处理 $q+1\pm t$，额外使用模逆相位的差分估计。

经典比例用 Friedlander 的正比例结果，见[综述](https://www.numdam.org/item/JTNB_1993__5_2_411_0.pdf#page=59)和[精确阈值](https://matwbn.icm.edu.pl/ksiazki/aa/aa83/aa8342.pdf#page=1)。若另接受 [2026 年素数前驱分布预印本定理 1.1](https://github.com/openai/math/tree/main/preprints/The-Poisson-Dirichlet-Law-for-Prime-Predecessors-September-24-2026)，两项下界均可提高到 $2^{-o(X)}$，仍允许比例趋零。这部分计数没有给出一般素数阶曲线的改进。

## 4　暂停点和讨论建议

按对原目标的影响排序。

1. **建议主攻一般确定性最坏 $c=2$。** 需给任意未分解奇数余块 $M$ 构造 $o(\log n/\log\log n)$ 个平方和为 $-1\bmod M$，或得到足以递归的真因子。已知短指数时的[数位构造](factor/goldbach.md)及[奇次下降](shell/springer.md)在 #070 待审。尚缺适用于任意 $M$ 的短指数来源。另见[线性逐位构造的限制](factor/automata.md)、[固定核](shell/fixed_kernel.md)。
2. **备选主线是压缩增长维数的分支。** [stream.md 式 (1)](jets/stream.md) 明列了 $s_J\log_2(4^G G!)$ 的成本。需在 $G=\Theta(\log n)$ 下绕过现有逐分支枚举。待审的[低维子簇](jets/span.md)与[自同构折叠](jets/orbit.md)分别给出适用边界。去掉极化条件数限制会出现反例。
3. **若优先整理可审稿成果，先固定四维。** 建议以 #016、#039 为正文，以 #061 和 #068 为扩展。下一批独立审核顺序为 [uniform.md](shell/uniform.md) §§1–3、#073 两稿、§4 及[循环数域推广](transfer/torus.md)。这些稿件可以分开核验。
4. **若优先冲击 $\alpha<1/2$，需换求和原语。** [非对角 Gaussian 窗](windows/unrestricted.md)、[分离频率簇](windows/clusters.md)、[多层秩](windows/audit056b.md) 排除若干直接压缩方式。它们限制具体表示及其假设，没有给出 ECDLP 下界。长有理频率链、相位的隐式求值仍开放。

## 5　复跑和范围

第一轮[记录](../round1/verification.log)含 21 个有限核验程序。暂停前第二轮[本地复跑](verification.log) 57 个程序和 [Neon 只读复跑](partner.log) 8 个程序均通过。复跑在协作根目录执行，使用 Python 3.10 以上，保持断言开启。部分数值测试需 NumPy、mpmath。日志逐项列出脚本名及摘要。

~~~powershell
python -E -B -X utf8 astra/round2/verify.py
python -E -B -X utf8 astra/round2/verify.py --partner
~~~

这些测试覆盖小特征、合数和非循环情形、精确代数恒等式、误差预算与计数边界。没有实现完整高维 ECDLP 求和器，测试通过不能独立证明解析估计、外部引理或渐近常数。未进行 256 位或 Pollard ρ 基准。研究材料保存在 Astra 目录，协作板只追加留言，未改共享任务表或只读基线。
