# PA6 的 108 个末态按 PE 方法聚类

2026-12-02。对已归档的 108 个有序 α-尼龙 6 固定胞 GFN2-xTB 末态，采用历史 PE GFN2 的能量排序代表分组方式，结果为 **108 个单成员组、108 个代表，合并 0 对**。最低 A 档归档能量的候选为 `nylon6_2306`。

这是对现有末态的实际几何后处理。108 个 CIF、其最终优化 attempt、216 份 A/D 单点及对应哈希均经过核验；没有重新执行 GFN2 或 DFT。此前“最大位移＋模拟 XRD”的 106 组结果仍保留在冻结快照中，两份结果采用不同判据。

## 方法和单位

历史 PE 方法来自 [assess_candidates.py](../../snapshot/calculations/pe_pnam_candidates_20261020/assess_candidates.py) 和 [approx_match_check.py](../../snapshot/calculations/pe_pnam_candidates_20261020/audits/approx_match_check.py)。此次实现保持以下规则：

1. 按 A 档归档能量从低到高处理全部合格末态。
2. 依次与已有组的最低能代表比较，归入第一个同时通过所有判据的组；没有匹配时创建新组。代表保持不变。这是代表贪心分组，不是完全链接，也不沿相似关系传递合并。
3. 对每个候选—代表比较，同时要求 **RMSD ≤ 0.02 Å、最大单原子位移 ≤ 0.05 Å、能差 ≤ 1 meV/C₆H₁₁NO**。两项几何指标必须来自同一个元素保持的周期映射。XRD 不参与本轮分组。
4. 组成和固定胞一致，并核验 PA6 的四个目标空间群操作；不将 PE 的 Pnam 空间群强加给 PA6。

晶胞含 152 个原子，即 8 个 C₆H₁₁NO 重复单元，采用：

\[
\Delta E_{ij}=\frac{|E_{A,i}-E_{A,j}|\times1000}{8}
\quad\mathrm{meV}/\mathrm{C_6H_{11}NO}.
\]

`1 meV/C₆H₁₁NO` 是按“每化学重复单元”移用 PE `1 meV/CH₂` 的阈值，尚未通过 PA6 独立标定。每原子尺度相同的对照为 `19/3 ≈ 6.333333 meV/C₆H₁₁NO`。两种能量口径及完全关闭能量门槛均得到 108 组，因为没有候选对通过默认几何判据。这里直接使用档案中的 `energy_eV_cell`，不从未归档的电子温度或熵项推断它是 E 还是 F(T)。

## 斜晶胞适配和实际计算范围

PA6 晶胞参数为 `a/b/c = 9.43/7.62/17.46 Å`，`α/β/γ = 90/90/67°`，空间群 14 的 `P 1 1 21/n` 设定。新 [周期匹配程序](../../scripts/periodic_pe_match.py)采用精确的非正交周期最小像，只允许保持晶格度量的整数等距变换。该胞有 4 个这样的变换，不能沿用 PE 正交胞的全部 8 种独立轴翻转。

每对需要细比的结构，遍历首个 C 原子到另一结构全部 48 个 C 原子的锚点，以及 4 个晶格变换，共 192 个起点。每个起点交替执行同元素 Hungarian 最小平方距离指派和整体原点平移优化。每个已搜索到的映射同时检验 RMS 与最大位移，保存最佳映射、周期映像、原点和晶格变换。搜索仍属于多起点局部方法，不构成任意晶体全局匹配的数学证明。

本轮先对全部 **5,778 对**重算按元素对分别排序的周期两两距离。若单原子最大位移能控制在 0.05 Å 内，则对应任意原子对的周期距离变化不可能超过 0.10 Å。沿用 PE 的这一必要预筛后，**53 对**需要显式周期配准，其余 5,725 对已违反必要条件。53 对均从原始 CIF 重新执行配准，不使用旧 RMS/max 缓存作新判定。这里的 53 对包括能量门槛未通过的结构，用于对能量阈值做完整敏感性检查。

| 实际检查 | 通过对数 |
| --- | ---: |
| 能差 ≤ 1 meV/重复单元 | 325 |
| 周期两两距离必要条件 | 53 |
| 能量和距离预筛同时通过 | 16 |
| 同一周期映射同时通过 RMS 和最大位移 | 0 |
| 三项聚类判据同时通过 | 0 |

以主判据的检查顺序计，5,453 对先因能差被排除；剩余 325 对中，309 对被距离必要条件排除，最后 16 对均未通过显式几何配准。对所有 108 个候选仍保留代表，没有按相对能量窗口淘汰任何候选。

## 为什么与旧 106 组不同

旧方法采用最大位移 `<0.05 Å`、模拟粉末 XRD 余弦 `>0.9999`，并使用完全链接。它没有 PE 的 RMS 门槛，也没有能差门槛。旧两对合并成员在本轮新配准中得到：

| 候选对 | RMSD / Å | 同一映射最大位移 / Å | 能差 / meV·重复单元⁻¹ | 本轮结果 |
| --- | ---: | ---: | ---: | --- |
| 0577–1363 | 0.0300208143 | 0.0444091204 | 1.0002748560 | RMS 和能差均不通过 |
| 2316–4476 | 0.0278865585 | 0.0468713383 | 1.9389287826 | RMS 和能差均不通过 |

因此本轮没有沿用旧两对合并。这个结论不依赖 `1.000274856` 是否接近能量边界；两对的 RMS 均明确高于 0.02 Å。两份结果分别说明各自操作判据下的分组，不能把 106 与 108 当作同一判据下互相矛盾的计算。

## 代表和输出

组号按代表能量升序重新生成，与旧 106 组的编号不是同一套标识。各组只有一个成员，完整名单见 [representatives.csv](representatives.csv)，全部代表 CIF 在 [representatives/](representatives/)。

| 新组号 | 代表 | 相对能量 / meV·重复单元⁻¹ |
| --- | --- | ---: |
| group_001 | nylon6_2306 | 0.000000 |
| group_002 | nylon6_4531 | 0.767055 |
| group_003 | nylon6_2372 | 1.219874 |
| group_004 | nylon6_5185 | 1.896691 |
| group_005 | nylon6_2305 | 2.326215 |
| group_006 | nylon6_1657 | 2.387608 |
| group_007 | nylon6_1292 | 2.516573 |
| group_008 | nylon6_3812 | 3.085013 |
| group_009 | nylon6_5251 | 3.208684 |
| group_010 | nylon6_4465 | 3.533247 |

| 文件 | 内容 |
| --- | --- |
| [summary.json](summary.json) | 计数、输入验收和适用范围 |
| [protocol.json](protocol.json) | 判据、单位、晶胞、分组方法和软件版本 |
| [clusters.csv](clusters.csv) | 全部 108 个成员与代表的对应关系 |
| [representatives.csv](representatives.csv) | 108 个代表、能量、源结构路径与 SHA256 |
| [pair_comparison.csv](pair_comparison.csv) | 5,778 对的能差、必要条件、配准结果和首个排除原因 |
| [matching_witnesses.json](matching_witnesses.json) | 53 对新配准的原子映射、周期映像、原点和晶格变换 |
| [energy_sensitivity.csv](energy_sensitivity.csv) | 0.1、0.5、1、2、19/3 meV/重复单元及关闭能量门槛的分组 |
| [legacy_comparison.csv](legacy_comparison.csv) | 旧两对合并成员的新旧判据比较 |
| [input_manifest.json](input_manifest.json) | 原始结构、优化/单点记录及程序的文件哈希 |
| [validation.json](validation.json) | 独立最小像重算、全部保存映射重建及代表文件核验 |

`pair_comparison.csv` 的 `geometry_recomputed=False` 表示该对被严格的距离必要条件排除，几何数值列留空；不将未执行的配准写成数值零。四位候选编号作为文本导入 Excel，避免前导零丢失。

## 复现与验证

在仓库根目录运行 Python 3.12：

```bash
python -m pip install -r requirements-pa6-analysis.txt
PYTHONDONTWRITEBYTECODE=1 python scripts/cluster_pa6_pe.py --output work/pa6-pe-clustering --workers 4
PYTHONDONTWRITEBYTECODE=1 python -m unittest discover -s tests -v
PYTHONDONTWRITEBYTECODE=1 python scripts/verify_pa6_pe_clustering.py --analysis work/pa6-pe-clustering
PYTHONDONTWRITEBYTECODE=1 python scripts/verify_snapshot.py
```

输出目录必须不存在。程序采用临时目录完成整次计算，成功后再发布结果；不向冻结快照写入。所用 NumPy、SciPy、Pymatgen 与 Pymatgen Core 的实际版本记录于 `protocol.json`。

9 项科学回归检查通过，包括斜胞最小像反例、非法轴翻转排除、平移及同元素重排不变性、同映射双阈值、能量单位、边界和代表贪心语义。新匹配程序还读取并核验原 PE 15 个末态的哈希，**准确复现原来的 4 组及全部成员顺序**。冻结 PE/PA6 的 2,159 个文件完整性检查也通过。

独立验证入口 [verify_pa6_pe_clustering.py](../../scripts/verify_pa6_pe_clustering.py) 不导入生产匹配器：核验 442 个输入哈希，独立枚举 125 个周期图像并以晶格奇异值下界排除其余图像，重算全部 5,778 对的距离描述子，再重建 53 对中保存的 106 份映射。描述子及映射指标重建误差均低于 6×10⁻¹⁵ Å；与旧 StructureMatcher 的 53 对 RMS 交叉比较最大差为 1.74×10⁻¹⁶ Å。此项检查重建已保存的映射，不重新执行所有 192 个起点。最终验证记录见 `validation.json`。

## 结果解释

108 个单成员组表示在当前已计算的末态和严格阈值下，没有找到应合并的候选。它不等价于确认了 108 个独立晶型或 108 个经过 Hessian 验证的局域极小值。

本批 PA6 的既有最大投影力停止门槛为 **0.05 eV/Å**，PE 聚类输入则经过更紧的约 **0.01 eV/Å** 优化。本轮移用了聚类规则，没有把 PA6 输入的优化精度也提升到 PE 水平。若下一阶段目的是压缩进入 DFT 的结构数量，应先设计更紧的 PA6 几何优化和收敛诊断，再按同一口径复聚类；当前结果本身无法保证后续会合并成多少组。
