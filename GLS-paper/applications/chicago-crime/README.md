# Chicago burglary：完整数据、pilot 与 EDA

本目录与 [`../divvy/`](../divvy/) 同级，包含 PNAR 公开数据中的芝加哥南部 **552 个 census blocks、2010–2015 年共 72 个月**的入室盗窃计数，以及当前 GLS pilot 和已有 EDA。区域名 `area_001` 等表示原始矩阵的列索引，不是已核实的行政区名称。

先查看 [EDA 完整报告](eda/eda_report.html)（下载后用浏览器打开），或直接查看下面的总览图。HTML 内嵌全部五组图，离线可读。

![数据分布与时间变化总览](eda/figures/overview.png)

## 文件位置

| 路径 | 内容 |
| --- | --- |
| [`data/full/`](data/full/) | 未修改的 PNAR `crime.rda`、`crime_W.rda`；72×552 计数 CSV、552×552 原始行归一化权重及二元邻接、无向边表 |
| [`data/pilot12/`](data/pilot12/) | 当前 12 区域完整六年计数、原始 benchmark `input.rds`、2010 真实历史、2011–2015 响应、日历变量、区域索引、图、候选关系和切分 |
| [`data/panel144/`](data/panel144/) | EDA 对照使用的固定 144 区域子集、计数、邻接及索引；仅作参照，不是新的完整推断结果 |
| [`pilot/current_configuration.json`](pilot/current_configuration.json) | 当前 lag、discount 网格及 MCMC 设置 |
| [`pilot/discount050_099/`](pilot/discount050_099/) | 当前 discount 网格下已完成的 GLS/GLSS pilot：拟合、预测、诊断、收缩摘要、尾部审计及原运行脚本 |
| [`pilot/benchmark_discount090_099/`](pilot/benchmark_discount090_099/) | 先前较窄 discount 网格下的 PNAR、sa-PGSS、Graph WaveNet、STGCN 与 GLS/GLSS 对比、逐单元预测及原运行代码 |
| [`eda/`](eda/) | 完整 HTML、五组 PNG、统计 CSV、独立审计及分析代码 |
| [`scripts/`](scripts/) | 可从本目录重新导出数据、生成 EDA 和独立核验的脚本，不启动模型拟合 |
| [`provenance/`](provenance/) | PNAR 固定版本来源、数据说明、许可证及原工作站 EDA 代码 |

## 数据与 pilot 约定

12 区域来自以原始列 1 为起点、按邻居原索引排序的图遍历。区域依次为 `1, 10, 15, 511, 9, 516, 512, 537, 540, 16, 517, 518`。选择只使用图，不使用计数或预测成绩；这是连续图子集，**不是随机抽样**。

| 区间 | 用途 | 月数 | 12 区域总计数 |
| --- | --- | ---: | ---: |
| 2010 | lag 特征的真实历史输入 | 12 | 133 |
| 2011–2013 | 训练响应 | 36 | 317 |
| 2014 | 验证 | 12 | 68 |
| 2015 | 探索性测试 | 12 | 50 |

`input.rds$Y` 为 60×12 的 2011–2015 响应，`pre_history` 为 12×12 的 2010 年真实历史；`split` 的行号相对这 60 行响应定义。多个 lag **分别进入模型**，不是先取均值：`{1,3,12}`。当前 discount 为 `seq(0.50,0.99,length.out=10)`、等概率先验。4 链、每链 12,000 次迭代、4,000 次 warmup、thin=1；χ 每个外层迭代更新 5 次，共保留 32,000 个抽样。

当前 χ 的 R-hat 约 1.192、bulk ESS 约 15.3，且已发现预测尾部不稳定；这些是探索性 pilot 结果。2015 年已在先前分析和 EDA 中查看，不是未触碰的最终测试集。旧 benchmark 中的 GLS/GLSS 使用较窄的 0.90–0.99 discount 网格；比较当前模型时请使用当前目录中的 `benchmark_comparison_2015.csv`，不要混淆两个配置。该表复用已有竞争方法结果，没有重新训练竞争方法。

当前 pilot 与完整数据的代表性差异明显：训练均值为 0.734 对 1.319；2015 年 pilot 零计数比例为 72.9%。控制趋势和季节项后，候选 lag 与邻接信号整体较弱。详细解释、模型预测尾部与数据稀疏的区分，见 EDA 报告。

## 检查和重新生成 EDA

从仓库根目录执行。只检查下载文件完整性需要 Python 3，且无第三方依赖：

```sh
python GLS-paper/applications/chicago-crime/scripts/verify_bundle.py
```

重新导出可读数据及 EDA，需要 R（`jsonlite`）和 Python（`numpy`）；不需要安装 PNAR 或 bdynets，也不需要重新拟合模型。EDA 读取已归档的拟合对象，仅用于检查训练设计和引用已有预测。

```sh
Rscript -e 'install.packages("jsonlite", repos="https://cloud.r-project.org")'
python -m pip install numpy
Rscript GLS-paper/applications/chicago-crime/scripts/prepare_data.R
Rscript GLS-paper/applications/chicago-crime/scripts/eda_crime_gls_pilot.R --refresh
python GLS-paper/applications/chicago-crime/scripts/build_crime_eda_report.py
```

重新生成后，顶层清单仍代表发布时的文件字节；重新生成的 RDS 压缩或含本机路径的审计 JSON 可能与原 SHA256 不同。`eda/audit.json` 检查重新生成统计之间的一致性，`manifest_sha256.json` 用于验证未改动的发布副本。

`pilot/*/code/` 和 `provenance/original_eda_code/` 保留实际工作站运行脚本，包含原工作站路径、局部 R 库和特定 bdynets 开发版本依赖，**不作为可直接跨机器重跑所有模型的启动器**。神经网络代码旁保留了 Graph WaveNet 与 STGCN 的原许可证。这里归档数据、已有结果与 EDA，不将未混合充分的 pilot 宣称为最终推断。

## 来源与许可

数据和原始行归一化权重来自 [CRAN PNAR 镜像](https://github.com/cran/PNAR)，原始来源为 [Clark 与 Dixon 的 Chicago-Data](https://github.com/nick3703/Chicago-Data)。数据含义见固定版本的 [`crime.Rd`](provenance/PNAR/man/crime.Rd) 和 [`crime_W.Rd`](provenance/PNAR/man/crime_W.Rd)。上游 PNAR 包声明 **GPL (>=2)**；保留了 [`DESCRIPTION`](provenance/PNAR/DESCRIPTION) 和 [GPL-2 文本](provenance/PNAR-GPL-2.txt)，未将上游材料重新许可为本仓库的其他许可。精确上游 commit、下载地址和校验信息见 [`source.json`](provenance/source.json)。发布前已逐字节核验两个原始 R 数据文件与该固定版本一致。

原始参考文献：Clark, N. J. and Dixon, P. M. (2021), *A class of spatially correlated self-exciting statistical models*, Spatial Statistics, 43。
