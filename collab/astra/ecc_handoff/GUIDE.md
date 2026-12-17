# 交接包的来源与复核方法

[先读交接摘要](HANDOFF.md) · [新会话提示](START.txt) · [五篇报告的离线入口](outputs/index.html)

## 在新环境使用

- **桌面或代码工作区**　解压后把包含 `HANDOFF.md` 的目录作为工作目录，将 `START.txt` 的内容粘贴给新会话。另建目录记录新推导，便于与本次快照对照。
- **只能上传少数文档的聊天环境**　先传 `HANDOFF.md`、`outputs/finite_scale.md` 和 `outputs/projection.md`。讨论原文路线时补 `outputs/general.md`、`outputs/remainder.md` 和 `outputs/neon_cm_review.md`。如果只能传一份文件，`HANDOFF.md` 本身已含结论和下一轮问题，但不含完整证明。
- **不执行代码的环境**　直接阅读 Markdown。检查结果另见 [方向覆盖记录](checks/projection/results.txt)、[有限成本记录](checks/finite/results.txt)。请标明引用的是记录，没有在该环境重新运行。

## 文件如何对应

| 路径 | 用途 |
|---|---|
| [outputs/](outputs/index.html) | 前一轮发布的五份中文研究稿、五个原核验包、两份索引及原有校验清单。HTML 可离线查看，Markdown 便于局部检索 |
| [sources/zhang-v1/](sources/zhang-v1/main.tex) | 论文 v1 的全部 14 个 TeX 源文件。入口为 main.tex，定义与常数见 introduction.tex 与 cost.tex |
| [sources/neon/](sources/neon/analysis_and_improvements.md) | 用户指定的 Neon 报告与验证脚本，另含原报告引用的历史 research.md 和配套 check_identities.py。历史稿只用来解释早期路线，正式结论优先查看 outputs |
| [checks/](checks/finite/README.md) | 已分目录展开的五个核验包。与 outputs 内核验 ZIP 逐文件一致，CM 包仅去掉一层目录名 |
| [work/](work/package.json) | 从五份 Markdown 重新生成 HTML 所需的五个渲染脚本、两份交互图源码和 npm 依赖锁。阅读、校验都不依赖 Node.js |
| [verify_handoff.py](verify_handoff.py)、[SHA256SUMS](SHA256SUMS) | 检查传输是否完整，并可选运行 44 项标准库测试。清单校验文件一致性，不提供外部数字签名 |

旧发布包中的 `outputs/README.md` 说明旧合订包未含上游材料。这次交接另外补入了 `sources/`。没有复制虚拟环境、浏览器缓存、未整理的代理草稿、会话记录或用户的其他工作区文件。

## 从精确位置恢复证明

下列行号按快照中的 Markdown 文件计，编辑后可搜索括号内的式号。每项核验的范围以相应目录的 README 为准。

| 关注点 | 证明 | 首选核验 |
|---|---|---|
| 双差平均、有限上界、存在性 | [projection.md](outputs/projection.md) 第 418–576 行，Q2–Q4 | [小域相位](checks/projection/check_lift_phase.py)、[有理分片](checks/projection/check_lift_area.py) |
| 三个固定辅助类和七类的族平均 | [projection.md](outputs/projection.md) 第 667–895 行，P13a–P13j | [三类图](checks/projection/check_three_aux.py)、[六七类图](checks/projection/check_six_aux.py) |
| 临界方向覆盖、反射中心、局部必要条件 | [projection.md](outputs/projection.md) 第 1108–1235 行及第 1276 行起，P17–P19 | [临界集合](checks/projection/check_critical_gap.py)、[三步路径](checks/projection/check_critical_paths.py) |
| 固定顺序下的容量必要条件 | [finite_scale.md](outputs/finite_scale.md) 第 419–551 行，F14 使用第 6.6 节的零错误强化 | [容量证书](checks/finite/check_zero_error_capacity.py) |
| 自适应顺序、前缀历史与互信息 | [finite_scale.md](outputs/finite_scale.md) 第 756 行起，F18c、F18、F19h | [动态轨迹](checks/finite/check_adaptive_many.py)、[赋分](checks/finite/check_adaptive_rank.py)、[统一界](checks/finite/check_adaptive_power_all.py) |
| 无重读、任意交错重读、多遍重读 | [finite_scale.md](outputs/finite_scale.md) 第 1320–1684 行附近，F16、F17、F20 | [链式信息](checks/finite/check_chain_power.py)、[后验与重放](checks/finite/check_formal_f17.py)、[多遍](checks/finite/check_replay_pass_power.py) |
| 一般证明与余项 | [general.md](outputs/general.md) 式 (19) 及 §11.4，[remainder.md](outputs/remainder.md) R1、R2、§8.3 | [一般核验说明](checks/general/README.md)、[余项核验说明](checks/remainder/README.md) |
| 原稿主张、修正与适用曲线类型 | [neon_cm_review.md](outputs/neon_cm_review.md) §2、§6–9 | [CM 核验说明](checks/neon_cm/README.md)、[原脚本记录](checks/neon_cm/verify.log) |

保留了原发布文件的章节顺序。方向稿中 §9.6 在 §10.1 后面，可用 [§9.6 直达链接](outputs/projection.html#p9-6) 或搜索 P19 定位。部分 Markdown 阅读器不识别 TeX 文件的行号片段，可在编辑器中跳到相应行。

## 校验和复跑

在根目录执行以下一行，只检查哈希和内外两份核验文件的一致性。

~~~sh
python3 -B verify_handoff.py
~~~

同时运行 24 项方向覆盖与 20 项有限成本检查时使用以下一行。脚本在临时目录执行，正常退出后清理临时文件，不安装软件、不联网。

~~~sh
python3 -B verify_handoff.py --core
~~~

Windows 安装了 Python 启动器时可用 `py -3 -B verify_handoff.py --core`。本次实际运行环境为 macOS，Python 3.9.6 和 3.14.7。保留 Python 断言。输出中的末位浮点数、字典展示顺序等可能随环境变化，若有差异，需区分显示差异与断言失败。

其余三包的复核在先前研究环境使用 Python 3.13 和 C++17。依赖见 [通用包版本表](checks/general/requirements.txt) 与 [余项包版本表](checks/remainder/requirements.txt)，CM 的 extended_checks.py 需要 python-flint。进入各自目录，按各自 README 运行。原稿 `sources/neon/verify_analysis.py` 只用于重现原稿的检查，其输出与独立审稿结论分开理解。

## 如需修改正文和重建 HTML

建议保留一份原始快照用于复核。对副本编辑 `outputs/*.md`。若修改交互图，另改 `work/direction/chart.html` 或 `work/secondary/param_plot.html`。从交接包根目录运行以下命令，生成的 HTML 会覆盖副本中对应的页面。

~~~sh
npm ci --prefix work --ignore-scripts --no-audit --no-fund
node work/build-finite_scale.mjs
node work/build-projection.mjs
node work/build-general.mjs
node work/build-remainder.mjs
node work/build-neon_cm_review.mjs
~~~

依赖要求 Node.js 22 及以上。本次使用 Node.js 26.14.0 和 npm 11.21.3 离线缓存重建，五个页面与快照逐字节相同。其他环境若没有缓存，npm 安装可能联网。总览 `outputs/index.html` 为独立页面。改动结论时应同步检查总览和对应的核验脚本，改过的文件不再匹配原 SHA-256 清单。

## 来源与改动记录

- Kaiyi Zhang，*Elliptic Curve Discrete Logarithms in L[1/2] Time*，2026-12-16，[Hexagon v1](https://hexagonmath.org/2612.02490v1)，[源文件下载页](https://hexagonmath.org/src/2612.02490v1)，[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。本包保留原来的 14 个 TeX 文件内容，修改的只有放置目录。没有打包或重建作者的 Lean 项目。
- [2017 年表 3](https://www.aimsciences.org/article/doi/10.3934/amc.2017038#Table3) 的比较来自公开表格和摘要。[2013 年第 105–106 页](https://msp.org/obs/2013/1-1/obs-v1-n1-p05-p.pdf#page=21) 区分了固定预算成功率与期望时间。其他外部论文按正文链接查阅。
- Neon 原报告的 13 个本机文件链接均改为包内相对路径。此改动保留文字与行号，文件摘要因此变化。独立审稿 §9 的 A 对应原报告，V 对应未改动的原脚本。包内包含用户提供的研究材料，未在外部发布。

| 对照对象 | SHA-256 |
|---|---|
| 先前发布的 ecc_research.zip，内容已在 outputs 展开 | `68b35e3684292242a11810e3bdd009f7d23f7671d1c3a4e851fa20468c29e837` |
| v1 原始源码压缩文件，内容已在 sources/zhang-v1 展开 | `266e214fb4e560bc30d895ac9547cc8f6e7a0b048ae623df3c9f458898c9b8d9` |
| Neon 原稿 A | `2b12f191c6a6dedef7809ce4e7b80108274d78ee12d33f92b4e7be45eaec5708` |
| Neon 报告的便携副本 | `00e4d6877ab78e0391c124180e3ce3b2ffce805033e727dd8a4aae01eb614c24` |
| 原脚本 V | `512d9f9d29486c42427c4169a98487b835ef53f8bf8ca9bd09a237975ac5e889` |
