# PBMC Marker Gap

**在抗体标签计数靠前的细胞中，有多少没有检出对应基因的 RNA？**

按 CD14 抗体标签计数排序，排名前 10% 的 787 个细胞中，有 **15 个（1.9%）** 未检出 CD14 RNA。按 CD19 标签计数重新排序后，787 个细胞中有 **477 个（60.6%）** 未检出 CD19 RNA。两组来自同一名供者，入组细胞可以不同。

[English](README.md) · [数据来源](data/README.md) · [主要结果](results/markers.tsv) · [五种分析设置](results/sensitivity.tsv)

![9 个标志物在高标签组与全部合格细胞中的 RNA 未检出率](results/overview.svg)

橙点代表高标签组的 RNA 未检出率，绿圈代表全部合格细胞的未检出率。全部细胞中包含高标签组，因此线段两端的群体有重叠。

## 分组门槛会怎样影响结论？

| 每个标签的目标排名 | CD14 未检出数 / 入组数 | CD19 未检出数 / 入组数 |
|---|---:|---:|
| 前 5% | 7 / 394（1.8%） | 212 / 394（53.8%） |
| 前 10% | 15 / 787（1.9%） | 477 / 787（60.6%） |
| 前 20% | 32 / 1,574（2.0%） | 1,554 / 1,866（83.3%） |

CD14 的未检出率一直在 2% 左右。CD19 的计数门槛从 550 降到 32，再降到 8，未检出率明显升高。最后一档有大量细胞并列，比预定的 1,573 个多纳入 293 个，实际覆盖了 **23.7%** 的合格细胞。因此，解读百分比时也要看实际分母。

另外两种设置下，CD19 的结果接近主分析。改按标签占比排名时，未检出率为 60.4%（475/787）。先做严格质控再按原始计数排名，未检出率为 60.8%（452/744）。

## 在本地复现

在项目根目录使用 Python 3.9 或更新版本和 Make。默认流程只用 Python 标准库，数据已随项目保存，可以断网运行。

~~~sh
make verify
~~~

这条命令会检查输入、运行测试、重建 5 个文件并与[参考结果](results/)比对。在浏览器打开 **build/explore.html**，可直接切换分组和质控条件。

| build/ 下的文件 | 内容 |
|---|---|
| cohort.json | 细胞数、文库统计和分析参数 |
| markers.tsv | 每个标志物的主分析 |
| sensitivity.tsv | 9 个标志物在 5 种设置下的全部结果 |
| overview.svg | 统一横轴的主图 |
| explore.html | 双语交互图表、门槛、并列情况和秩统计量 |

要尝试其他门槛，可修改 [analysis.json](config/analysis.json)，再执行 `make analyze`。参考文件会保持不变。恢复默认设置后可重新执行 `make verify`。

### 用 Snakemake 分步复现

[Snakefile](Snakefile) 先生成统计表，再分别生成图和报告。可选环境使用 Python 3.12 和 Snakemake 9.27.2，安装范围限于项目虚拟环境。

~~~sh
python3.12 -m venv .venv-workflow
.venv-workflow/bin/python -m pip install --require-hashes -r requirements-workflow-py312.lock
.venv-workflow/bin/python -m pip check
make reproduce PYTHON=.venv-workflow/bin/python
.venv-workflow/bin/python scripts/check_workflow.py
~~~

最后一条命令在临时目录中验证三种情况，分别是从零运行、输入不变时跳过已完成的步骤，以及只重建缺失的图或报告。[GitHub Actions](.github/workflows/reproduce.yml) 配置了 Python 3.11、3.13 的离线测试和 3.12 的工作流测试。

### 从原始矩阵独立核验

~~~sh
python3.12 -m venv .venv-audit
.venv-audit/bin/python -m pip install -r requirements-audit.txt
make audit PYTHON=.venv-audit/bin/python
~~~

核验流程通过 curl 下载 10x 的 HDF5 矩阵。如已有本地副本，可在最后一条命令末尾加上 `SOURCE=/path/to/filtered.h5`。脚本检查 SHA-256，重建计数表并逐字节比对。另一套 [SciPy 实现](scripts/audit.py) 直接读取原始稀疏矩阵，独立核对细胞筛选结果和全部 45 组统计量。手动触发 GitHub Actions 也会执行这项核验。

## 分析方法和局限

1. **分析对象。** [10x Genomics 数据集](https://www.10xgenomics.com/datasets/10-k-pbm-cs-from-a-healthy-donor-gene-expression-and-cell-surface-protein-3-standard-3-0-0) 来自一名健康供者的外周血单个核细胞（PBMC）。在 7,865 个细胞条形码中，1 个没有抗体标签计数。其余 7,864 个同时有 RNA 和非对照抗体标签（ADT）计数。严格质控要求至少检出 500 个基因，线粒体 RNA 占比不超过 10%，共保留 7,411 个细胞。
2. **配对与排名。** [配对表](config/panel.tsv) 将 9 个抗体标签分别对应到一个基因。[数据说明](data/README.md) 记录了其余标签的排除理由。每种标签单独排序，先将细胞数乘以目标比例并向上取整，再纳入门槛处全部并列细胞。“标签占比”以该细胞全部 14 种非对照标签的计数之和为分母。
3. **RNA 未检出。** 主要指标是对应基因 RNA 的唯一分子标识符（UMI）计数为零的细胞比例。分析保留原始零计数。测序抽样可能造成零计数，不能据此判定基因没有表达。标签信号可能含有背景，仅凭排名也无法判定蛋白阳性。
4. **排序一致性。** Spearman ρ 比较所有合格细胞中标签信号与相应基因 RNA 占比的排名，并列取平均秩。AUC 表示从高标签组和组外各随机抽取一个细胞时，组内细胞的 RNA 占比更高的概率，并列按一半计。主分析中 CD14 为 0.906，CD4 为 0.557。这个指标描述当前样本内的表现。

细胞类型构成、测序深度、背景信号和双细胞都可能影响结果。过滤后的矩阵缺少用于估计环境背景的空液滴。该分析无法确定分子调控机制，也无法估计供者之间的差异。

## 数据与文献

数据和衍生计数来自 **10x Genomics（2018）**，由 Cell Ranger 3.0.0 处理，采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 许可。[源文件记录](data/source.json) 包含下载链接和校验值。有关联合测量、RNA 零计数与抗体背景的文献见[英文版](README.md#data-and-reading)。
