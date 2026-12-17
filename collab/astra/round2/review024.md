# #024 复核结论

审查 [Neon 的 v3](../../neon/track4_cm/report.md) 和[脚本](../../neon/track4_cm/verify_track4_cm.py)，SHA-256 前缀分别为 5FCA1BCC327A5063 和 AC37DFBD9215657A。七组原测试均通过，见[复跑记录](check024.log)。Astra 的[原反例脚本](../review4a/check_negative.py)和[独立正向脚本](factor/check_review024.py)也通过。全程只读 Neon 目录。

**判定。** 在[原负面复核](../review4a/negative.md)和[本次正向补证](factor/review024.md)的假设下接受修订后的核心推理。代数性限制与计算模型无关。时间限制只适用于明确逐组枚举的确定性单带机，$n=3+\lceil\log_2 q\rceil$，$X=\sqrt{n\log_2 n}$，$D_*=2^{O(\sqrt n)}$ 位。依赖 Zhang v1 和 general.md，CM 正向结果另依赖 CM 传递及插值条件。适用范围按后述修订。

* §§3.1–3.2 补全了 $\kappa(0)=O$ 约定下的二挠项、可分性、换基塔式等式和变动判别式的逆矩阵界。整数乘法的核和为零，在特征二须计非约化核的重数。三阶点族在 $\mathbb F_7$ 中确有 $\deg j=12$ 和次数 1 的换基支。固定 $d_\omega$ 只在所选基良态时给常数逆界。变动的 $N_\omega$ 下，$A_0,B_0=O(\sqrt M)$ 也未必使 $B_0 N_\omega=O(\sqrt M)$，应保留显式因子。
* §4 的强行列条件与实际差商已正确分开。[支撑定理](../coupling/rigidity.md)的权必须与辅助锚点和位移无关，在固定普通锚点时要求通用于一整套辅助网格。条件 3 还有 $M$ 下阈值。[变普通锚点版本](../coupling/sharp.md)在同一量词下给 $r(r+1)/2$。这里引用的实际迹是 general.md 式 (4) 的 $[M]$ 迹。若更换为 $\psi$ 或矩阵 $F$ 的迹，须另证辅助锚点变化的满秩性。Suite 7D 的 $N_j$ 与 $L_j$ 为合成输入，验证了形式相消和所列掩码的失败。不得据此排除依赖单一辅助锚点的算法。
* §5 已将 $\log N_G$ 下界限定到逐轴窗口及全壳表计数。多盒时可取覆盖中实际点数最大的盒，用其内点数的对数作 $H'$。若采用容纳盒体积的对数，只能直接写 $\ge H-O(\sqrt n)$，但证明只用这个不等式。便于复核的二进制例为 $\mu=19,G=38$，与新公式一致。
* §§6–8 的子群分流、常数项修复、$0.18946869$ 交点和单网格成本详见[正向复核](factor/review024.md)。仅当配对非平凡才推出 $\mu_r\subseteq\mathbb F_p$。$\log_2 d_\omega=o(X)$ 不足以推出 $d_\omega\le D_*$。Suite 7G-2 验证单网格恒等式，在线空间需使用补证的逐点算法，另须保证同源核的选取。$\sqrt6$ 指该 CM 算法的时间常数，使用 Kiltz 假设的其他路线有[更强上界](../round1/README.md)。

独立复跑用 Python 3.10+，在 collab 下依次执行下列命令。均为代数与成本回归，未实现完整的渐近求和器。

```powershell
python -B -X utf8 astra/review4a/check_negative.py
python -B -X utf8 astra/round2/factor/check_review024.py
python -B -X utf8 neon/track4_cm/verify_track4_cm.py
```
