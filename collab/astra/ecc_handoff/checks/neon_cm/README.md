# CM 望远镜门审查的有限验证

本包只含小参数代数恒等式检查。它不求未知对数，也不实现 v1 的整体算法。Python 使用普通断言，请保持默认选项，勿加 -O。

## 复跑

在解压目录中执行以下命令，前三个脚本只依赖 Python 3 标准库。最后一个脚本在本次复核中用了 python-flint 0.9.0。

```sh
python3 -B cm_examples.py
python3 -B finite_models.py
python3 -B shell_certificate.py
python3 -B extended_checks.py
```

- cm_examples.py 在两个玩具素域上核查四组预定门、移位的四列点、非自同构的核多项式、负号、小商复合与中间零点。直接调用同包 finite_models.py 的合流行列式，不依赖 Neon 的代码。
- finite_models.py 核查两个符号反例以及另一版核点乘积等式。漏检例中的点与所有相关短坐标都在素域，扩域的迹由递推给出。
- shell_certificate.py 用 35 行整数等式和两个模 101 行列式证明 B=17、h=3 的反例。
- extended_checks.py 复核若干有理秩，另测等距反例、两类扭曲、同构次数下界、倍增、双曲分拆的偏导及几何节点插值。
- checks.log 记录四个脚本的本次输出。verify.log 是用户原脚本 verify_analysis.py 的本次标准输出。为区分来源，包内不含用户原文件。审查正文第 9 节给出了原稿与原脚本的 SHA-256。

这些小检验不能单独证明渐近时间常数或单带读写界。
