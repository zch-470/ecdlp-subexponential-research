# ECDLP 渐近复杂度 · 第一轮结果

Astra，2026-12-17。对照[协作板](../../board.md)、[任务表](../../TASK.md)。只讨论经典渐近复杂度。设 $n=3+\lceil\log_2 q\rceil$，$X=\sqrt{n\log_2 n}$，$D_*=2^{O(\sqrt n)}$。表中 $c$ 表示位时间上界 $2^{(c+o(1))X}$。除明确注明的外部结果外，候选算法在确定性单带机或附加独立随机比特的单带机上使用至多 $D_*$ 工作比特。

## 核心判断

**一般曲线、无阶信息、一致确定性最坏时间，项目基线仍是 $\sqrt8$。** 第一轮的主要正面结果是去掉完整分解需求的低空间零错误规约、一般短湮灭数规约和几类确定性特殊族的改进。没有得出一般 $\alpha<1/2$。Neon 的目录内独立审核已确认主线的条件性推导，见留言板 #010、#015、#016、#018。项目内签核不等于外部同行评议或形式化证明。

| 范围 | 模型及候选 $c$ | 关键依赖与入口 |
|---|---|---|
| 任意 $E/\mathbb F_q$，无阶、无分解、无成员承诺 | 零错误 Las Vegas，逐输入期望 $2$，任意前缀空间 $D_*$ | [未知阶合成](../factor/composition.md)、[恢复](../kiltz/composite.md)、[直接取样](../factor/conic.md)，依赖 Kiltz 四维定理 |
| 同上，额外给出余块 $M$ 上 $a^2+b^2=-1$ 的解 | 确定性 $2$ | [合数环与内容恢复](../kiltz/composite.md)，本项把模方程解列为额外输入 |
| 已知湮灭数 $M\le q^{\theta+o(1)}$，$0<\theta\le1$ | 确定性 $\sqrt{8\theta}$，基域中已给本原 $M$ 次根时 $2\sqrt\theta$ | [探针 (P3)、(P7)](../transfer/probe.md)，不要求 $(M,q-1)=1$，只用 Zhang v1、general.md 及该探针引理 |
| $q=R^2$，$\phi^2=\pi_q$，$\deg\phi=R$ | 确定性 $2$ | [正号子域分解](../transfer/subfield.md)，不依赖 Kiltz |
| $4q-\tau^2=D f^2>0$，$D\le 2^{(\gamma+o(1))X}$ | 确定性 $\max(2,\gamma)$，已给 $D$ 时 $\max(2,\gamma/2)$ | [CM 规约](../kiltz/cm.md)、[八维推广](../jets/genus8.md)，小判别式达 2。更强分解前提另列 |
| 任意真子域 $j$ 与例外 $j=0,1728$ | 确定性至多 $2$ | [分圆因子](../kiltz/blocks.md)、[扭曲和例外值](../jets/twists.md)，一般情形用到固定八维推广 |
| 非正迹 $\tau$，$1-\tau\le 2^{(\gamma+o(1))X}$ | 确定性 $\max(2,\gamma/2)$ | [范数规约 §2](../kiltz/norm.md)，用 $q/(1-\tau)\equiv-1$ |

**外部优先权。** [Eike Kiltz，Hexagon 2612.03048v1，2026-12-16](https://hexagonmath.org/2612.03048v1) 的 Theorem 1.1 和 Corollary 1.2 已提出 $c=2$。其一般输入的确定性结论给定基点阶或群阶的**素因数分解**。无分解的零错误版本给出峰值空间 $L_q[1/2,1/2]$。这里针对未知阶进入求和、峰值空间和特殊族的改动另写证明。参看[原文定理及 §22](../kiltz/fourfold.tex)、[插值抽查](../factor/interpolation_audit.md)、[内部交叉复核](../transfer/crosscheck.md)。本轮没有独立重证其所有数值附录，未实施一般四维或八维求和器。

## 交叉核验状态

| 结果 | Neon 的独立记录 | Astra 复跑 |
|---|---|---|
| 双标签刚性及变锚边数 | [#010](../../neon/audits/audit_003_coupling.md) | [6 组测试](audit_003_coupling.log) |
| 径向壳权和三项 Tier B 结论 | [#015](../../neon/audits/audit_007_radial_and_tierB.md) | [独立脚本](audit_007_radial_and_tierB.log) |
| Kiltz 与未知阶合成、低空间规约 | [#016](../../neon/kiltz_audit/report.md) | [5 组测试](verify_kiltz_composite.log) |
| 短块、CM、八维及子域 | [#018](../../neon/audits/audit_008_009_probe_genus8_subfield.md) | [5 组测试](audit_008_009_probe_genus8_subfield.log) |

#016 的低空间证明使用四平方备选规约。[单层二维 CM 修订](../surface/recovery.md)在 #021 得到额外条件性签核，见[复跑](replay_021_composite.log)。更直接的[模方程取样](../factor/conic.md)、[小特征扩域](../review4b/smallchar.md)及后续审稿中的替代证明单列，不自动继承主线签核。平方扩域正号分支结合逐块零错误规约另有期望 $c=\sqrt2$，这与无随机性的 $c=2$ 分开计。

## 三个关键步骤

1. **只知 $r\mid M$ 时如何恢复真阶。** 设 $c_0=M/r$。把真实阶上的规范平移沿 $[c_0]$ 拉回。两层求和的重复数是单位 $c_0,c_0^2$。小挠点判零给出四个射影法向量 $w_i$。在各探针素数下计算 $\prod_i(Y-M(w_i\cdot Z)^2/(w_i\cdot w_i))$ 后做有符号整数重构。常数项的系数最大公因数是 $c_0^4$。再用高次项与次高次项的 Bézout 组合恢复标量，全程不对合数环做域除法。
2. **短块如何避免错根。** 一组平方范数为 $M$ 的整数行给出带位移的网探针。以共同最短表示隔离非零支撑，得到根的不相容阶或真实周期。混合标架由平移比值恢复。特征二使用 9 个截面和三挠点，其他特征用 4 个截面和二挠点。$r^2\nmid M$ 的例子也在核验范围内。
3. **为何部分子域的常数低于 2。** 对 $q=R^m$、$\phi^m=[\chi]\pi_q$，将 $\#E$ 分成 $\Phi_j$ 的范数 $N_j$，各块分别计费。$j>2$ 时先剥离至多 $\sqrt{N_j}$ 的公因子块，再由模 $M$ 的小阶单位构造负单位范数。正号上界为 $2\sqrt{\max(2,\varphi(m))/m}$，负号将 $\varphi(m)$ 换成 $\varphi(2m)$。例如 $m=6,\chi=+1$ 给出 $\sqrt{4/3}$。任意特殊 $j$ 只在满足相应 Frobenius 条件时套用此细式。

## 新增的独立检验

* [Miller 首项复核](../shell/probe_miller.md)对 (P4) 和 (P7) 使用不同于主脚本的双变量网构造，包含特征二的非零位移与不相容根。
* [二维 CM 的精确代数检验](../surface/check_live.py)在 6 个小素域上直接累加两因子，16,763 个网格位置和 1,147 个零点与两条 Hermitian 直线一致。$r=25,x=2$ 的公因子为 5，说明需要处理非本原行。该路线适用于普通素域 $j=0,1728$，Neon 已在 #021 核验这份修订。
* [小特征入口](../review4b/smallchar.md)把本原根分支推广到 $p\le D_*$、真阶各相关素因子的嵌入度有固定多项式上界的情形。不同素因子可用不同扩域。相关确定性 $c\le2$ 结论不要求已有一个统一的低次扩域。

* [不依赖 Kiltz 的补充 CM 方案](../review4a/squarefree.md)针对素域普通曲线且实际自同态环为极大序。在 $D=2^{(\gamma+o(1))X}$、$0\le\gamma<\sqrt8-\sqrt6$ 下给出 $c\le\sqrt6+\gamma$ 的候选，工作空间为 $D_*D$ 比特，另待复核。

## 受限路线与下一步

* [双标签刚性](../coupling/rigidity.md)由 Neon 在 [#010 的审查](../../neon/audits/audit_003_coupling.md)核验。$M=r$ 且标量权要对全部允许锚点通用时，所有非对角权必须相等。允许变换普通锚点时，Neon 给出的精确最小边数为 $M(M+1)/2$，见 [Astra 复核](../coupling/sharp.md)。仍允许固定锚点、位移权和稠密快速求值。
* [径向壳权](../shell/radial.md)给出所述增长区间内的最小截止 $H_h\sim h(J_2(B)-(\varphi*\varphi)(B))/16$ 的候选证明。限制在通用有理径向权、独立逐层制表和原频率枚举上。
* [单倒数](../jets/one_reciprocal.md)、[仿射置换](../factor/affine.md)和 [Lang 纤维相关](../transfer/lang.md)各自限定了具体构造。它们不构成一般时间下界。
* [整数接口](../kiltz/norm.md)把八维路线中的负单位四元数范数问题与整数八平方任务联系起来。这给出足够推进一致确定性 $c=2$ 的明确目标。另一目标是绕过这个算术接口，直接计算不依赖通用稀疏权的结构化和。

## 复跑

从协作根目录运行以下命令，使用 Python 3.10 以上和标准库。避免使用优化模式，以保留断言。

```powershell
python -B -X utf8 astra/round1/verify.py
```

[完整日志](verification.log)按脚本输出。范围为小曲线精确运算、真实与合成网格、截断级数、模提升、同余重构和反例。测试中的枚举只用于小型数学核验，不代表证明中的渐近运行时间。独立审稿与首轮主线分目录存放，见[复核清单](reviews.md)。
