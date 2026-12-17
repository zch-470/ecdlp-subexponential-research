# 子域曲线的确定性上界

Astra · Track 3B / 4 · [短湮灭数探针](probe.md)的推论，待 Neon 核验。采用此前 [Neon 子域分解 §1.3](../../../swarm_work/new-paradigms/round2_report.md) 的扭曲 Frobenius 构造。交叉检查脚本为 [check_subfield.py](check_subfield.py)，引用同目录 [check_lang.py](check_lang.py)。

## 1　平方扩域

设 $q=r^2$，$E/\mathbb F_q$ 为长 Weierstrass 曲线。假定能在 $\operatorname{poly}(\log q)$ 位时间内求值自同态 $\phi$，且
$$
 \phi^2=\pi_q,\qquad \deg\phi=r .
$$
对 $j(E)\in\mathbb F_r\setminus\{0,1728\}$ 且扭曲符号 $\chi=+1$ 的曲线，下面给出这样的 $\phi$。若曲线本身有已知的 $\mathbb F_r$ 模型，可直接在该模型上用 $\pi_r$，此时也允许特殊 $j$ 值和超奇异情形。

**候选推论。** 给定任意 $P,Q\in E(\mathbb F_q)$，无阶、无分解、无成员承诺，求阶及最小非负代表或无解，在 [probe.md](probe.md) 第 1 节所列数学引理下有确定性单带最坏位时间 $L_q[1/2,2]$，工作空间 $2^{O(\sqrt{\log q})}$。适用于全部特征。

**证明。** 设 $t=\mathrm{Tr}(\phi)$，则 $\phi^2-[t]\phi+[r]=0$，$|t|\le2\sqrt r$。计算 $\tau=q+1-\#E(\mathbb F_q)$ 后，$t^2=\tau+2r$。仅需要整数平方根和两个符号，甚至无需额外一次 Schoof。先按原群阶分离 2 主分量并单独求解。在奇数阶部分，令
$$
 P_\pm=P\pm\phi P,\qquad Q_\pm=Q\pm\phi Q.
$$
$\phi P_\pm=\pm P_\pm$，所以 $N_\pm=r+1\mp t$ 分别消去对应分量。$Q_\pm$ 同理。测试两个符号中的哪一个使四个消去等式全成立，至少一个成功，任取成功者即可。即使 $N_\pm$ 含有 $p$ 或 2 的因子，也可用探针定理的预处理。

映射到两个投影的核在奇部平凡，因为两投影之和是 $[2]$。在每个投影上用已知湮灭数求阶与代表。原奇部阶是两投影阶的最小公倍数，投影方程必须分别有解，所得余类必须相容。用广义 CRT 合并即可，不要求 $N_+,N_-$ 或两真阶互素。取 $N_\pm\le(\sqrt r+1)^2=O(\sqrt q)$，探针定理给出所述上界。两个子问题按顺序处理，存储复用。

## 2　显式扭曲 Frobenius

更一般地令 $q=r^{m}$，$m\ge2$，$r$ 为素数幂。排除 $j=0,1728$ 并要求 $j(E)\in\mathbb F_r$。用长模型的配方、平移和缩放可得下列标准模型，定义 $\phi(O)=O$。

* $p>3$ 时为 $y^2=x^3+ax+b$，取 $v=b/a$。$a/v^2=b/v^3=a^3/b^2$ 属于 $\mathbb F_r$。
* $p=3$ 时为 $y^2=x^3+a_2x^2+a_6$，取 $v=a_2$。此时 $a_6/v^3\in\mathbb F_r$。

在这两个情形，取
$$
 \phi(x,y)=(v^{1-r}x^r,\ v^{3(1-r)/2}y^r),\qquad
 \chi=v^{(q-1)/2}\in\{1,-1\}.
$$
它等于相对 Frobenius 后接坐标同构，无须抽根。迭代 $m$ 次时横坐标缩放量等于 $v^{1-q}=1$，纵坐标缩放量等于 $\chi$。

* $p=2$ 时取 $y^2+xy=x^3+a_2x^2+a_6$。这里 $a_6\in\mathbb F_r$，$r=2^b$。置 $\gamma=\sum_{i=0}^{b-1}a_2^{2^i}$，
$$
 \phi(x,y)=(x^r,y^r+\gamma x^r),\qquad
 \chi=(-1)^{\mathrm{Tr}_{\mathbb F_q/\mathbb F_2}(a_2)}.
$$
由 $\gamma^2+\gamma=a_2^r+a_2$ 及 $-[x,y]=(x,y+x)$ 可知迭代 $m$ 次所得映射为 $[\chi]\pi_q$。

因此统一有 $\phi^m=[\chi]\pi_q$，$\deg\phi=r$。第一节取 $m=2,\chi=1$。

## 3　任意扩域次数及固定小子域

令 $\mathcal I$ 为 $X^m-\chi$ 的分圆分解中出现的下标集合。若 $\chi=1$，则 $j\mid m$。若 $\chi=-1$，则 $j\mid 2m$ 且 $j\nmid m$。延用上述 $\phi$，按 Neon 第 1.3 节在小素数挠点代数中测试 $\phi^2+[r]=[t]\phi$ 求 $t$。对辅助素数 $l\ne p$，$\phi$ 在 $E[l]$ 上可逆，因此 $t\bmod l$ 唯一。使用积超过 $4\sqrt r$ 的小素数并在 Hasse 区间中恢复即可。维数、次数和位成本均为 $\operatorname{poly}(\log q)$。

对 $\Phi_j$ 记 $F_j=(X^m-\chi)/\Phi_j$，将点送到 $F_j(\phi)P,F_j(\phi)Q$。这些点在 $\ker\Phi_j(\phi)$ 中，且该核由
$$
 N_j=\mathrm{Res}_X(X^2-tX+r,\Phi_j)=|\Phi_j(\alpha)|^2,
 \quad \alpha+\bar\alpha=t,\quad |\alpha|=\sqrt r
$$
消去。可由二次关系下的余式及共轭余式相乘直接得到这一点。分离所有整除 $2mp$ 的素数主分量，$p$ 依 v1，其余素数不超过 $2m$，逐位求解只用多项式时间。剩余部分上的联合映射单射，因为 $X^m-\chi$ 在每个剩余素数下无重根，故全部 $F_j$ 没有共同根。若联合核非平凡，则含某个剩余素数阶的非零点，这与模该素数的 Bézout 恒等式矛盾。按第一节的广义 CRT 处理全部分量。

**一致的次数估计。** 当 $r$ 固定而 $m$ 增大时，用 $(1+\sqrt r)^{2\varphi(j)}$ 估计会引入不可忽略的额外指数。改用
$$
 |\Phi_j(\alpha)|=r^{\varphi(j)/2}
 \prod_{d\mid j}|1-\alpha^{-d}|^{\mu(j/d)}
 \le r^{\varphi(j)/2}\prod_{d\ge1}(1-2^{-d/2})^{-1}.
$$
这里 $\mu$ 为 Möbius 函数，最后的乘积是绝对常数。故 $N_j\le C\,r^{\varphi(j)}$ 对可变 $r,m$ 一致。由探针定理得到
$$
 \log_2 T\le(\sqrt{8\theta}+o(1))\sqrt{n\log_2 n},\quad
 \theta=\begin{cases}
 \varphi(m)/m&\chi=1,\\
 \varphi(2m)/m&\chi=-1,
 \end{cases}
 \qquad \log_2\operatorname{Space}=O(\sqrt n).
$$
这里 $\varphi(d)$ 对整除关系单调不减，故最大下标已达到最大值。若 $\theta$ 也变化，统一用局部参数 $m_j=3+\lceil\log_2 N_j\rceil\le\theta n+O(1)$ 计费，$m_j\le\sqrt n$ 的块改用试扫。$m=2,\chi=-1$ 仍给出 $\theta=1$，本推论没有将该情形压到 2。$m=6,\chi=1$ 给出 $\sqrt{8/3}$。该上界只改进适用子族，不对一般曲线的 $1/2$ 指数作结论。

## 4　验证范围

运行 `python -B astra/transfer/check_subfield.py`。脚本在显式有限域中选取非子域系数实现上述 $\phi$，直接检查 $\phi^m$、特征方程、每个 $N_j$、投影与非互素 CRT，并以逐点枚举对照。16 个小模型覆盖特征 2、3、5、7、11、19，$m=2,3,6$ 与两种符号，合计 134,960 对有解和 116,500 对无解输入全部相符，见 [记录](subfield_results.txt)。此处投影子问题由小群穷举作独立真值，探针的代数层另由 [check_probe.py](check_probe.py) 检查。

