# Polymer crystal reconstruction and refinement workflow

聚合物晶体结构重建、分层优化与独立数值验收的论文配套源码准备仓库。

项目面向聚合物晶体。PE（聚乙烯）已完成分层优化和数值验证。α-PA6（尼龙 6）已完成有序分支 108 个候选的固定晶胞周期 GFN2-xTB 优化、末态复核和首轮聚类。具体材料的化学拓扑、对称性、搜索范围和收敛参数需分别确定。

v0.1 准备快照于 2026 年 12 月 2 日同步 PA6 的计算记录、末态结构、聚类和科研图。PE 的 2026 年 10 月 30 日冻结快照与 PA6 数据分别存放在 `snapshot/` 和 `snapshot_pa6/`。复现入口和验证范围见[复现说明](docs/REPRODUCING.md)。

This repository develops a workflow for prior-constrained polymer crystal reconstruction and hierarchical refinement. Four polyethylene (PE) representatives converge to one tolerance group after tight fixed-cell DFT refinement. Its representative subsequently undergoes zero-pressure relaxation under orthorhombic and Pnam constraints. The ordered α-PA6 campaign contains 108 accepted fixed-cell GFN2-xTB endpoints. A joint periodic-geometry and simulated-powder-XRD criterion groups these endpoints into 106 clusters. The PA6 results cover the GFN2-xTB stage of the workflow.

**PA6 首轮聚类**比较 5,778 对末态，共得到 104 个单成员组和两对合并成员（0577 与 1363，2316 与 4476）。[结果与复现入口](docs/PA6_PROGRESS_20261202.md) · [科研图和源数据](snapshot_pa6/reports/PA6_108_20261202/README.md)

**PA6 按 PE 方法复核（2026-12-02）**：对同一批 108 个末态使用 PE 历史 GFN2 的能量排序代表分组，要求同一周期映射 RMS ≤ 0.02 Å、最大位移 ≤ 0.05 Å、能差 ≤ 1 meV/C₆H₁₁NO，得到 **108 个单成员组**。重新筛查全部 5,778 对，并对满足距离必要条件的 53 对从 CIF 重新配准。旧 106 组采用的“最大位移＋XRD”判据保留为独立历史结果。[方法、结果与代表结构](analyses/pa6_pe_clustering_20261202/README.md)

**PA6 放宽门槛与具体结构比较**：2316–4476 的重原子 RMSD 为 0.02237 Å，共价与周期氢键连接保持一致，可作为近似候选组。扫描 42 档阈值，并实算确认 RMS≤0.05 Å、最大位移≤0.10 Å、能差≤5 meV/重复单元时为 **78 个代表组**；该档的完全链接对照为83组。[结构叠合图、敏感性与完整成员表](analyses/pa6_relaxed_clustering_20261202/README.md)

**PA6 第一轮结构小组（当前工作分组）**：优先保持完整共价骨架、8 条周期氢键及两个 ac 片层，再要求同一全局配准 RMSD≤0.10 Å、最大位移≤0.20 Å，采用组内任意两成员均通过的完全链接，能量用于选代表。108 个候选属于一个周期拓扑家族，本轮进一步得到 **33 个小组（25 个多成员组、8 个单成员组）**。对 1,224 个必要条件通过对重新配准，456 对同时通过几何与周期图检查，最终196对组内关系全部独立核验。[标准、完整成员表、33 个代表结构与核验](analyses/pa6_structural_round1_20261202/README.md)

## 计算流程与当前验证实例

当前 PE 验证实例为含两条沿 c 轴全反式链的 C4H8 周期胞，共 12 原子、4 个 CH2。生成输入采用实验晶胞及 Pnam 对称性先验；候选坐标由化学几何构造，不读取文献精修坐标。

```text
输入与先验冻结
  → 对称性约束候选生成
  → 周期接触检查与等价去重
  → GFN2 预优化与代表确认
  → 同几何 DFT 标定
  → 四代表固定胞 DFT 精修与严格力验收
  → 全体两两比较及终态合并
  → 代表零压正交变胞
  → 独立冷启动、数值加严、实验对照
```

DFT 方法和数值验证是正式标定及精修的前置条件。完整定义见[方法说明](docs/METHODS.md)及原始[PE 技术路线 v1.0](snapshot/reports/PE技术路线_v1_0_20261029/技术路线.md)。

## 当前 PE 实例的已完成结果

| 项目 | 已验收结果 |
| --- | --- |
| 候选数量链 | 288 枚举 → 248 接触通过 → 16 不等价初态 |
| GFN2 | 16 个初态完成优化；排除 1 个方向不稳定驻点；15 个保留终态归为 4 个代表 |
| 同几何标定 | 21 套冻结几何，29 个 DFT 生产配对；主统计只使用 16 个初态 |
| 严格固定胞 DFT | 4/4 代表通过原始 Fmax ≤ 0.0002 eV/Å；全部 6 对通过合并条件，归为 1 个容差组 |
| g4 变胞 | 原始 Fmax ≤ 0.002 eV/Å、六应力分量最大绝对值 ≤ 0.05 kbar；独立冷启动和三项数值加严通过 |

固定胞和变胞是两个不同结果。固定胞为 a/b/c = 7.432/4.929/2.545 Å；变胞为约 7.129506/4.908356/2.555579 Å。固定胞原子精修不等于零压平衡胞，变胞终态也不能沿用固定胞更严的力阈值。

经验 σ = 1.920698、3σ = 5.762093 meV/CH2，仅描述声明的 16 初态样本域。本轮未设置能量窗口，**依据 3σ 自动淘汰的候选数为 0**；四个 GFN2 代表均进入 DFT 精修。

## 仓库入口

| 路径 | 用途 |
| --- | --- |
| [docs/METHODS.md](docs/METHODS.md) | 科学流程、参数、单位及验收规则 |
| [docs/REPRODUCING.md](docs/REPRODUCING.md) | 安装、可执行入口、验证范围与运行边界 |
| [docs/STATUS.md](docs/STATUS.md) | 已完成、取消和未开展工作的明确区分 |
| [docs/PUBLICATION.md](docs/PUBLICATION.md) | 正式论文版本与引用准备 |
| [snapshot/](snapshot/) | 保持项目相对目录结构的原始文件精选快照 |
| [snapshot_pa6/](snapshot_pa6/) | PA6 先导、108 个固定胞末态、复核数据、首轮聚类与科研图 |
| [PA6 首轮结果与复现](docs/PA6_PROGRESS_20261202.md) | 聚类判据、合并成员、末态审计和绘图命令 |
| [PA6 按 PE 方法聚类](analyses/pa6_pe_clustering_20261202/README.md) | 历史 PE 规则在 108 个 PA6 末态上的复算、同映射证据和 108 个代表 |
| [PA6 第一轮结构小组](analyses/pa6_structural_round1_20261202/README.md) | 共同周期拓扑下的 33 个近似结构小组、108 个成员、判据和代表 CIF |
| [PA6 单候选先导](docs/PA6_PROGRESS_20261031.md) | 2026 年 10 月 31 日的历史结果、诊断与后续实验设计 |
| [GPT Pro 咨询与本地评议](docs/reviews/20261031-gpt-pro/README.md) | 2026-10-31 已完成的网页咨询、回复原文及建议边界；不构成新增计算 |
| [scripts/verify_snapshot.py](scripts/verify_snapshot.py) | 文件完整性和科学计数核对；不启动量化计算 |
| [scripts/reproduce_candidates.py](scripts/reproduce_candidates.py) | 在独立输出目录复现候选生成 |
| [requirements-analysis.txt](requirements-analysis.txt) | 轻量分析与候选生成依赖 |
| [PA6 计算实验方案](snapshot/reports/PA6计算实验设计_20261029/计算实验方案.md) | 有序与无序 PA6 的计算实验设计 |

快速核对与候选生成：

```bash
python scripts/verify_snapshot.py
python -m pip install -r requirements-analysis.txt
python scripts/reproduce_candidates.py --output work/candidates
```

这些命令不代表已重新完成 GFN2、DFT 或全部实验对照。量化计算所需的外部软件、PAW 数据、环境与历史脚本路径要求请先阅读[复现说明](docs/REPRODUCING.md)。

## 结果适用范围

目前证据支持：在给定 PE 化学拓扑、晶胞、Pnam 先验及有限搜索域内，多起点经分层优化收敛到一个严格固定胞容差组，其代表完成零压正交变胞及数值验收。

未完成周期声子、完整 Hessian、零点能、有限温度核自由能或最终 g4 的跨泛函几何优化。索引 XRD 峰位比较不是连续强度谱拟合；不报告 Rwp、整谱匹配率或全局最低能证明。PA6 首轮结果适用于给定晶胞、对称性、候选集合和 GFN2-xTB 优化门槛。更紧几何优化、代表结构的色散 DFT、无序分支及 WAXD/WAND 实验验证属于后续阶段。

仓库公开不等于已授予开源许可；当前未附授权许可证，也未登记论文 DOI、归档 DOI 或正式作者名单。使用和引用状态见[发表准备说明](docs/PUBLICATION.md)。
