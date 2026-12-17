# 时间余项的固定数学核验

配合《时间上界中的趋零余项》阅读。全部是预先给定的参数、有限格、小多项式和高斯恒等式。没有曲线目标、实际密钥或计时预测。

在解压目录用 Python 3.11 或以上、保持断言开启。原核验环境使用 Python 3.13。依赖版本见 requirements.txt。check_budget.py、check_e8.py、check_directions.py 只用标准库。check_bivariate.py 需要 python-flint，check_timing_gaussian.py 用 mpmath。

## 检查内容

- check_budget.py 核对式 (R3) 的三项、两列取整、式 (R8) 的进位矩阵、负二项式相对误差界、补平方和最终常数。取整例只检查参数恒等式。
- check_e8.py 检查 B=5 的 E8 陪集，按反射轨道合并计数，比较总 theta 系数，检验十个许可小特征。p=5 是有意保留的反例。
- check_bivariate.py 检查 48 组固定小多项式在双余式格中的解码，包含模 p 的低阶系数。该测试选择了预先给定的移位，没有检验一般素数计数。
- check_directions.py 用六个二维正定度量和四种分母直接枚举真实最近距离，逐步核对式 (R13) 后的收缩不等式。
- check_timing_gaussian.py 独立比较两种半格相位和四个直接的一维 Gram 值。有限截断误差是数值证据，无区间认证。

## 复现

在装有对应依赖的独立环境下运行以下两行。

    python3 -m pip install -r requirements.txt
    python3 -B verify.py

results.txt 是一次运行的参考输出。SHA256SUMS 列出文件校验值。有限核查既不证明无穷族命题，也不测量完整算法的时间或空间。

