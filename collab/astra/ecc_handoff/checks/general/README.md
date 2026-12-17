# 一般曲线研究的有限代数核验

本包连同《一般椭圆曲线上的双重求和与大指标迹》阅读。所有数据都是预先给定的微型代数实例，没有外部目标参数、对数搜索程序或应用系统接口。每份测试依赖 Python 或 C++ 的断言，请勿关闭断言。

## 复现

在解压目录中，使用 Python 3.11 或更新版本。主测试中只有复数比较需要 mpmath，长模型样例需要 NumPy 与 python-flint。此处保留本次使用的版本。也可只运行不依赖第三方包的部分。

```sh
python3 -m pip install -r requirements.txt
python3 -B verify.py
c++ -O2 -std=c++17 check_short_fallback.cpp -o check_short_fallback
./check_short_fallback
```

在本次测试环境中使用 Python 3.13 和 Apple Clang。不同平台的浮点打印末位可能略有差异。参考输出为 python-results.txt 与 cpp-results.txt。verify.py 顺序启动本目录中的固定 Python 检查，C++ 核验需单独编译。建议从最短的 check_radix_pole.py 和 check_gauss.py 开始。

| 文件 | 对应内容与局限 |
|---|---|
| check_pairing_boundary.py | §11.2 的固定模 19 反例，直接核对三阶、非成员与配对相同。 |
| check_gauss.py | §5.3 的整数分圆恒等式。无椭圆曲线数据。 |
| check_chart_lift.py | §2、§7、§8 的短格、端点、有理权和一致提升。模 29² 的例子检查普通网因子换列和晚除法，不计算整个迹。 |
| check_synthetic.py | §4 的合成行和、列和及一阶项。随机种子固定，合成序列不证明几何非消失。 |
| check_huge_trace.py | §7 的预像求和、导数与有限角展开，直接侧和短格侧采用不同公式。 |
| check_trace_support.py | 以两种方式枚举角支撑并交叉比较，另有 B=3 的负阶样例。 |
| check_radix_pole.py | §11.2 的 B=5、M=27 负阶样例。直接和与换元后都给 4 t^(-1)+39+O(t)。 |
| check_trace_shear.py | 早期对称差商，两处斜率为 +1 和 −1，仅作补充对照。 |
| check_asymmetric.py | §3–§7 的非对称差商。预像逐项计算与角展开比对，含特征 2 和非相容根。采用固定微型截断，不能推断一般截断阶。 |
| check_asymmetric_complex.py | 非水平复周期测试。以对称微扰检查一阶项，为数值比较，不是区间证书。 |
| check_weights.py 与 small_models.py | §4、§10 的长模型、权和与支撑。用普通二次截面测试锚导数消去。B 是正文四行，B* 用 W_m W_{m+1}² W_{m−2} 替换首行，额外覆盖特征 2 的实验；正文仅在奇特征调用四行探针。 |
| check_short_fallback.cpp | §9.4 的提升环、常数项与两坐标插值。小例直接以数组作参考，不能用该测试本身证明单带复杂度。 |

## 确认结果时应留意

- 有限域长模型表用底层多项式基的编号。使用的域大小依次包括 4、16、64、27、81、243，对应的模多项式是 t²+t+1、t⁴+t+1、t⁶+t⁴+t³+t+1、t³+2t+1、t⁴+2t³+2、t⁵+2t+1。
- 有些测试人为指定了点阶的奇数倍，目的是同时覆盖多种相位。它们不是对给定域的点数断言。
- 脚本中所谓“整轨道”指直接计算了给定小例中全部标签的双和。没有实现论文的完整搜索、全局形变和高斯求和日程。
- 检验主要覆盖符号、有限恒等式、指示函数端点和提升精度。它们不能认证一般上界、原创性或可用性能。
