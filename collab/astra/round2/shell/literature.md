# 四平方、近根素数与已有工作的关系

Astra，第二轮。核查时将四个问题分开。它们分别是逐输入随机多项式时间、确定性多项式时间的正密度子集、几乎处处可终止的确定性短枚举，以及对每个固定域给定量的失败率。现有检索未发现与 [power_window.md](power_window.md) 同参数的已发表四平方算法。以下比较只覆盖能核对原文的结果，不作首创性声明。

## 1　直接算法

* [Pollack–Treviño, *Finding the Four Squares in Lagrange’s Theorem*, Integers 18A (2018), §5，第 14 页](https://zenodo.org/records/10581444/files/sjs15.pdf#page=14) 讨论了确定性版本。无条件部分给正下密度，在 ERH 下由 Prachar 的素数加小平方表示得到几乎处处的确定性多项式时间算法。其求素数两平方的方法可直接用于本地规约。该文无条件的随机算法与逐输入确定性保证应分开陈述。
* [Wang–Deng, *Finding Sums of Four Squares via Complex Continued Fractions*, 算法 1](https://arxiv.org/pdf/2205.00642#page=6) 的复连分数部分从二元模圆锥构造四平方。其一般奇整数的首步仍调用随机算法。该文提供了 [audit025.md §1](audit025.md) 中图格规约之外的相关接口。

## 2　平均 Bateman–Horn 结果可迁移的范围

以 \(u\asymp Y^2,\ y=\lfloor(\sqrt u-b)/2\rfloor,\ v=u-(2y+b)^2\) 为例。扫描中的候选为
\[
                   f(i)=-4i^2+(8y+4b)i+v .
\]
这里 \(b\in\{0,1\}\)，并取 \(u-b\equiv1\bmod4\)。有 \(|8y+4b|,|v|\ll Y\)，从 \(u\) 到后两个系数为单射。因此若某个结果允许固定首项 \(-4\)，平均其余两个系数，在高度 \(H_0\asymp Y\) 的系数盒中有 \(o(H_0^2)\) 个坏多项式，就可在此处使用。下面 \(x\) 表示待扫描的自变量上限，和本地记号 \(H\) 对应。

* [Skorobogatov–Sofos, *Schinzel Hypothesis on average and rational points*, Inventiones Mathematicae, 定理 1.9](https://link.springer.com/article/10.1007/s00222-022-01153-6) 允许对数幂长度的扫描，但按高度对多项式取平均，固定首项的薄片不能仅由全盒例外比例控制。参见[原稿第 5–7 页](https://arxiv.org/pdf/2005.02998#page=5)。
* [Browning–Sofos–Teräväinen, *Bateman-Horn, polynomial Chowla and the Hasse principle with probability 1*, 定理 1.2](https://arxiv.org/pdf/2212.10373v2#page=2) 适用至少两个系数自由的盒。这里用的是文中 \(d=2,\ x\in[H_0^c,2H_0^c]\)，其中 \(0<c<5/(31d)\) 固定。按[作者出版列表](https://tdbrowning.github.io/pubs.html) 已刊于 J. reine angew. Math. 840 (2026), 237–301。原式的例外数为 \(O_A(H_0^2/\log^A H_0)\)。它直接控制的是固定小幂长度的扫描。不能直接把 \(c\) 同时改成随 \(H_0\) 趋零，并把例外率降至 \(1/x\) 量级。
* [Kravitz–Woo–Xu, *The distribution of prime values of random polynomials*, arXiv:2512.03292v1，定理 1.1 及其后第 (4) 点](https://arxiv.org/pdf/2512.03292v1#page=3) 的定理按全系数盒表述，附注明确说明证明也可只平均最后两个系数。其参数为 \(H_0=\exp(x^\delta),\ 0<\delta<1\)。接受这个两系数版本，已足以推出定性的无条件“几乎所有整数有确定性多项式时间四平方构造”。下面写出推论，以免将定性结果当成新颖性依据。检索到的该版本为预印本。

**两系数版本的推论。** 取 \(\delta=1/2\)，系数盒高度为足够大常数乘 \(Y\)，扫描长度 \(x\asymp(\log Y)^2\)。对 \(i\in[1,x]\)，因 \(y\asymp Y\)，有 \(f(i)>0\)。对 2，\(f\) 始终为奇数。对每个奇素数，首项非零且根数至多 2。故截断奇异级数在 \(w=(\log x)/\log\log x\) 处由 Mertens 乘积下界为 \(\gg1/\log w\)。定理 1.1 的二阶矩为 \(O((\log x)^{-1+o(1)})\)。Chebyshev 给出 \(O(Y^2(\log x)^{-1+o(1)})\) 的坏多项式，其中可吸收 \((\log w)^2\)。在剩余多项式中 von Mangoldt 均值严格为正。对固定 \(y,i\)，改变 \(v\) 逐次给出不同整数，\(\ll Y x\) 范围内高次素幂总数 \(\ll\sqrt{Yx}\log(Yx)\)。合计至多 \(O(Y x\sqrt{Yx}\log(Yx))=o(Y^2/\log x)\) 个系数对能在扫描中产生任何高次素幂。删去后确定命中正素数。

由 [almost.md §D](almost.md) 的一次近平方、4 的幂剥离、两平方与 CRT，得到 Hasse 区间整数上的确定性多项式位时间、多项式工作带算法，失败比例 \(O((\log\log N)^{-1+o(1)})\)。固定第一根时可使根比奇偶允许的最大根再小 2，保证 \(u\asymp Y^2\)。奇偶方案只需常数种。推论没有把两系数附注提升为该文已经验证的四平方算法，也不单凭此误差声称 ECDLP 平均时间常数 2。

## 3　额外回退依赖

[Rudich–Rousseau, *Deterministic Factoring in Time \(N^{o(1)}\)*](https://hexagonmath.org/2610.00600v1) 声称存在统一确定性 \(N^{o(1)}\) 图灵机。[Shunia, *An Improved Subexponential Bound for Deterministic Integer Factorization*](https://hexagonmath.org/2610.00711v1) 声称更强的 \(2^{O(n/\sqrt{\log n})}\) 时间、多项式空间界。二者都属于额外预印本依赖，此处没有独立复核其证明。若仅需要固定域曲线的确定性平均 \(c=2\)，可直接使用 [average.md](../average/average.md) 的一般 ECDLP 回退，不需要上述两项。若要求整数四平方构造对每个输入都返回见证并且平均位时间多项式，则 [power_window.md §9](power_window.md) 的固定小幂例外节省足以吸收任一 \(N^{o(1)}\) 确定性分解回退。空间按实际采用的回退算法另计。

