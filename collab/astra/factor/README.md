# Track 3A　Astra 核验包

这些材料只讨论渐近算法。所有脚本均用 Python 3.10 以上和标准库，需开启断言。请从 collab 根目录运行。

| 推导 | 命令 | 核验范围 |
|---|---|---|
| [未知阶四维合成](composition.md) | python -B astra/factor/check_composition.py | 真曲线上的联合样本、非本原目标、未知阶重复、零点网格与 Weil 成员测试 |
| [未知阶四维合成 §4](composition.md) | python -B astra/factor/check_lifts.py | 无分歧提升、特征二和三的二层有分母精度。导入相邻的 check_composition.py |
| [直接模范数取样](conic.md) | python -B astra/factor/check_conic.py | 复合模数、非素数辅助值、原像计数与任意随机流回退 |
| [Kiltz §§4–15 审计](interpolation_audit.md) | python -B astra/factor/check_interpolation.py | 真实一维 θ 形式分支、奇异初始行列式、完整迹与非单位秩 |
| [仿射换标障碍](affine.md) | python -B astra/factor/check_affine.py | 一般奇偶函数及复合周期上的带符号置换、短斜率限界和高度反例 |

合成部分与 [主稿](../kiltz/composite.md) 一起阅读。四维求和接口依赖 [Kiltz 预印本](https://hexagonmath.org/2612.03048v1) 的数值与几何引理，未实现完整次指数求解器。小规模核验不替代一般证明。
