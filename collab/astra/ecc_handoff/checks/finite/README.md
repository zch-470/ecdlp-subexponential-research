# 有限规模审计的离线核验

配套文稿为 finite_scale.md 与 finite_scale.html。此包不读外部输入，也不访问网络。已用 Python 3.9.6 和 3.14.7 分别测试，全部依赖均来自标准库。解压后在目录中运行

```sh
python3 -B verify.py
```

可在 macOS 使用 `shasum -a 256 -c SHA256SUMS` 核对文件。results.txt 保存本次运行的输出。请保持 Python 的断言开启。

| 脚本 | 验证范围 |
|---|---|
| count_windows.py | 四组主路径及几个对照的尺度、两个外推层、终端立方体和完整频率数 |
| check_finite_counts.py | 另一套固定计数、取整、幂表与维数检查 |
| check_budget.py | 第 3、4、7 节的阈值，使用整数乘幂比较验证第 4.3 节向下保留的四位小数 |
| check_readonly.py | 小素数下的相遇位置计数、无放回元组、互信息与 Fano 估计 |
| check_stream_review.py | 固定顺序尾积分、独立生日分布的有限核算 |
| check_branch_stream.py | 强制路径与条件化时的单侧概率比较，另含早期版本的系数核对 |
| check_entropy_stream.py | 预留块和排列下的条件熵链，另含凸和控制 |
| check_entropy_adaptive.py | 独立小例上的自适应重读与受限检验保留率 |
| check_zero_error_capacity.py | 第 6.6 节两种零错误容量门槛、二元熵和尾积分 |
| check_joint_budget.py | 第 6.5 节的跨组相对熵、参考实验、单一模拟答案与字节换算 |
| check_two_hits.py | 第 8 节总相关、分组损失、平方不等式和尾和的有理常数 |
| check_adaptive_many.py | 第 7.6 节的最近前端与多层触发，另算均匀键未分段时的六层对照 |
| check_adaptive_rank.py | 式 (F18) 五层双表赋分、对数界、历史熵阈值与有限尾和 |
| check_adaptive_chain.py | 式 (F19) 的随机排列、单向参照误差、层数和有限系数 |
| check_adaptive_power.py | 式 (F19f) 的 Taylor 积分和幂次系数 |
| check_adaptive_power_all.py | 式 (F19h) 的 250 段线性权重、27 个格点和统一下界 |
| check_chain_power.py | 式 (F15)–(F16) 的分量链、排列、互信息、有限积分和 1 TiB 推论 |
| check_formal_f17.py | 式 (F17) 的二色分段、早停、同段其他源与倒序条件密度比 |
| check_replay_pass_power.py | 式 (F20) 的多遍读入、部分放回、后验独立与有限常数 |
| check_local_replay_finite.py | 第 11 节的出现段集合、重放日程、局部后验和有理系数 |

`unpruned` 是三个指定循环都逐次嵌套且不共享时的乘积，非独立下界的自动相乘。报告中按单独的循环列出。部分脚本还输出更宽松的辅助界以及另一些窗口配置。

整数、分数检查使用精确算术。少数标作 log2 的显示值和小型熵表使用浮点计算及数值容差。这些样例用于检出常数或推导错误，不是一般定理的形式化证明，亦非加密曲线运算或耗时测试。
