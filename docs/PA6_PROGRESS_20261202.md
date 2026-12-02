# α-尼龙 6 首轮聚类与科研图

**后续按 PE 方法复核：** 同一批 108 个末态另按历史 PE GFN2 的能量排序代表分组，以同映射 RMS ≤ 0.02 Å、最大位移 ≤ 0.05 Å、能差 ≤ 1 meV/C₆H₁₁NO 得到 108 个单成员组。新结果、周期配准证据及代表 CIF 见 [PA6 按 PE 方法聚类](../analyses/pa6_pe_clustering_20261202/README.md)。下文继续记录原“最大位移＋XRD”的首轮 106 组结果。

2026 年 12 月 2 日完成有序 α-PA6 的 108 个固定胞周期 GFN2-xTB 候选计算。所有末态通过 A/D 两档复核。在 5,778 对末态中，49 对通过模拟粉末 XRD 门槛，两对同时通过几何门槛。完全链接聚类得到 106 组，其中 104 个单成员组和两个双成员组。

对含 152 个原子的晶胞做全原子周期配准，要求最大单原子位移严格小于 0.05 Å，模拟粉末 XRD 曲线的余弦相似度严格大于 0.9999。每组所有成员对均须通过两项判据。表中代表采用组内最低 A 档能量。最低能量的末态 2306 为本批相对能量零点，每晶胞按 8 个 C₆H₁₁NO 重复单元归一化。

| 组号 | 合并成员 | 最大位移（Å） | XRD 余弦 | 组内代表 |
| --- | --- | ---: | ---: | --- |
| 16 | 0577、1363 | 0.04441 | 0.99992429 | 0577 |
| 43 | 2316、4476 | 0.04687 | 0.99997221 | 2316 |

## 归档内容

- [科研图与图注](../snapshot_pa6/reports/PA6_108_20261202/README.md)包含联合聚类判据、能量与末态复核、堆垛与模拟衍射三张图。每张图提供 PNG、SVG、PDF 和绘图源数据。
- [固定胞计算结果](../snapshot_pa6/calculations/nylon6_external_108_gfn2/results/)包含 108 个生成末态 CIF、优化汇总、逐候选 A/D 复核汇总及 216 份单点 `point.json`。归档范围限于本项目的结果和必要记录，未纳入第三方提供的起始候选包、量化软件二进制、完整优化轨迹和重启文件。
- [首轮聚类结果](../snapshot_pa6/calculations/nylon6_first_round_clustering/results/)包含全部末态及成对结果、分组、阈值与展宽敏感性、模拟峰与全谱、堆垛诊断。需要查单个结构时可用[成员表](../snapshot_pa6/reports/PA6_108_20261202/source/cluster_members.csv)和[代表表](../snapshot_pa6/reports/PA6_108_20261202/source/cluster_representatives.csv)中的四位候选编号。

当前结论适用于给定 100 K 晶胞、已计算的有序候选和 0.05 eV/Å 投影力停止门槛。更紧几何优化、代表结构的色散 DFT、无序分支及 WAXD/WAND 实验对照属于后续阶段。[计算实验方案](../snapshot/reports/PA6计算实验设计_20261029/计算实验方案.md) · [2026 年 10 月单候选先导](PA6_PROGRESS_20261031.md)

## 末态审计、聚类复算与绘图

从仓库根目录用 Python 3.12 运行以下命令。末态审计核对 CIF 哈希、A/D 单点能量和力、验收结果，并用归档的两两距离与模拟曲线复核组数和敏感性。聚类复算从已优化的 CIF 出发，重新配准结构、模拟粉末衍射并应用完全链接。绘图直接读取随包 CSV。各命令的输出都写入 `work/`。

```bash
python -m pip install -r requirements-pa6-analysis.txt
python snapshot_pa6/reports/PA6_108_20261202/source/audit_clusters.py --pa6-root snapshot_pa6 --output work/pa6-audit
python snapshot_pa6/calculations/nylon6_first_round_clustering/cluster.py --output work/pa6-recluster
python -c "from shutil import copytree; copytree('snapshot_pa6/reports/PA6_108_20261202/source', 'work/pa6-figures/source', dirs_exist_ok=True)"
python work/pa6-figures/source/plot_clusters.py
python work/pa6-figures/source/plot_energy.py
python work/pa6-figures/source/plot_packing_xrd.py
```
