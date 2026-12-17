# 方向覆盖与受限二元和的固定数学核验

此包与 projection.html 和 projection.md 配套。全部检查只用 Python 标准库，已用 Python 3.9.6 和 3.14.7 分别测试，无网络依赖。在解压目录中运行

```sh
python3 -B verify.py
```

开启断言，正常结束时会列出检查通过数。results.txt 是本次实际输出。macOS 可用 `shasum -a 256 -c SHA256SUMS` 复核文件。

| 文件 | 核验内容 |
|---|---|
| check_formal_07b.py | 单差到双差的有理修正、最终 1.05754 和相对 15.62% 的数值检查 |
| check_direction_stability.py | 方向覆盖的秩与缺口等式，一组固定小平面 |
| check_lift_area.py | 双差提升的 37 片多边形精确积分、取整和单边误差，得到式 (Q4) |
| check_lift_phase.py | 小域的有向差映射、坏差、相位交叠与普通乘法字符和 |
| check_second_lift.py | 独立分段求积，核对增加第二个差代表时精确减去 1/(192β) |
| check_resonance.py | 特殊三倍周期的端点、精确积分和有限余量，不适用于一般 N |
| check_window_sqrt.py | 第 9 节单代表连续积分的加强下界 |
| check_critical_gap.py | 小循环群临界集合、尾面积和重复覆盖量。微型样例只验证有限计数，不确认渐近余量 |
| moving_profile.py | 第 7 节同步移动积分，按径向断点用 Simpson 与 Boole 公式作有理精确求积。另列几个辅助方案作对照 |
| area_certificate.py | 对同一积分直接构造二元多项式原函数，核对 22 个外层分点与 150 个内层片 |
| polygon_certificate.py | 独立裁剪仿射多边形，按三角形重心矩核对两个主方案的积分，移动方案得到 35 片 |
| finite_certificate.py | 正文取素数、逐频率误差、居中平移误差、网格误差、尾和、平均节省比例与加减下界的有理核算 |
| fixed_profile.py | 固定中心积分与周期 13 的去重计数 |
| moving_checks.py | 移动中心下 999 个几何窗口与 35,041 组窗口、平移组合，包含恰在边界的点与奇偶模数 |
| small_checks.py | 对称双端方案的 12,264 组组合核查及 126 组奇偶阶傅里叶恒等式 |
| saturated_check.py | 对另外几种截断的饱和计数及早期方案的独立余量检查 |
| check_vectors.py | 小素域平面的弦、三点关系、平移交点与代数不等式 |
| large_h.py | 四个微型平面上核方向、割线点重数、方向事件与条件化误差 |
| check_window_integral.py | 式 (P16) 的导数、端点与常数核算 |
| check_family_arcs.py | 随机弧的积分、截断矩与平衡族平均下界 |
| check_three_aux.py | 三辅助类的图、空位改派与弦和自倍的交叠 |
| check_six_aux.py | 六、七辅助类的有符号图、短环、逐点计数和有理系数 |
| check_critical_paths.py | 微型受限和的三步计数、差重数和临界指数 |
| check_five_aux.py | 双差随机族反向误差、短窗尾和与五个辅助类的有限下界 |

出现多个不同系数有两类原因。固定中心和移动中心采用不同的增长顺序。早期版本还独立使用了不同的平滑平均或更保守的余量。式 (Q4) 是最终双差计数。正文中式 (P8)、(P12) 的有限界由 finite_certificate.py 与 polygon_certificate.py 核对。

上述脚本只验证既定数学公式、固定小例和不等式。微型复指数检验使用浮点容差，数值积分的证书使用有理数。程序没有实现椭圆曲线运算、实际系统测试或时间基准。未对一般数学证明做形式化验证。
