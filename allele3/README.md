# allele3　现代人群多等位基因频谱与过去一万年

用本包的完整 allele3/ 替换 scripts/allele3/，保留同级 scripts/0f/。包内没有 0f，不需要替换其他项目。使用原有 allele3-evolution 环境和已经准备好的 1–4 号扫描及 PCA 数据。在 scripts/allele3/ 目录依次运行。

```bash
./allele3.sh run
./allele3.paper.sh run
```

LSF 默认异步提交。第一条返回时分析可能仍在排队。等第一条全部作业成功，包括 spectrum 和最后的 study_inventory，再运行第二条。第二条也可异步提交。无需单独再跑 hypotheses、ng 或 manuscript。保留 0f/0os.sh 设置的路径。无需移动、清空 main 或重做跨队列数据准备。

## 运行层次

- 原有入口继续安排高密度区、HERV、历史面板、区域富集、预测分数、跨队列锚定、人群分解和两项假设检验。按原有约定检查完成记录。完整且兼容的上游结果可以复用。
- 新增 spectrum，集成在默认 run 内。用 C++17、zlib 编译 f/spectrum_stream.cpp。每条染色体一次顺序归并 gnomAD、All of Us 和 AlphaGenome Atlas，后台并行最多 20 条染色体，一个调度作业。需要可用的 g++ 或 CXX、原始 Atlas 单染色体 merged VCF 和 3.allele3_scan 的 ALL 分组 shards。窗口均分无法替代逐核苷酸分数。
- 古代分析沿用 GRCh38 PGEN/PVAR/PSAM、GRCh37 高质量表、双向链、两份 FASTA 和共享 PCA 的来源核验。模型需要 10 个共享 PC。单独验证同位点多 ALT 的 native joint 支持。古代缺测保留为缺测。
- 原始分析写入 analysis/allele3/main/spectrum/。可恢复的分染色体检查点在 main/.spectrum_cache/。输入路径、大小、修改时间、扫描器代码与抽样上限控制复用，同时核验缓存输出 SHA-256。仅更改文件时间即可使缓存失效。若手工原地替换输入且保留文件大小与时间，应主动要求重算。
- 论文产物直接在 analysis/allele3/paper/main/。已有的旧版 paper/ng/ 不会被读取用于新计算，也不会被清理。旧版程序管理的 paper/main/ 在成功生成并核验新图表后整体更换，因此自编文件请保存在该目录之外。旧版归档有独立读取方式。logs、jobs、qc、tmp 是运行记录，主图表均为平铺文件。

## 读结果

| 最先看什么 | 含义 |
|---|---|
| Results.md、Availability.tsv | 核心估计以及仍未测得的项目 |
| Table1.tsv、TableS1.tsv 至 TableS10.tsv | 1 张主表和 10 张补表，可直接由 Excel 导入 |
| Fig1–Fig5、FigS1–FigS10、allele3_GraphicalAbstract | 每图各有 PNG 与 PDF |
| SourceData.zip、SourceIndex.tsv | 平铺的聚合源表及 SHA-256，不包含个体标识或基因型 |
| spectrum_qc.tsv | Atlas 中实际列出的有效 SNV 位置、理论替换数、已列出数、PHRED 完整数、并列或不完整频率等 |
| af_avi.tsv、af_contrasts.tsv | 分人群、分 rank 的频谱，及同染色体、同替换、同 AF 段内的均分差，以两组较小样本量加权 |
| age_audit.tsv、age_support.tsv | 每一级匹配损失、同位点双重检测与原生联合记录的支持数 |
| epoch_rank.tsv、age_models.tsv | 固定核苷酸的年代曲线与调整斜率，估计单位为频率/千年，乘 100 才是百分点/千年 |
| erv1_arms.tsv | ERV1 靶位点、匹配对照及差值的回归，分别使用过去 10,000、8,000、6,000 年。全时段差值还与已有 HERV 模型核对 |

## 估计口径

1. 表 1 使用原扫描全部报告位点，gnomAD 按 AC 排，All of Us 按 AF 排。三个秩计数是支持至少 1、2、3 个合格 ALT 的位置数。三者之和等于合格替代碱基总数。REF 的存在需要另有联合计数支持。
2. 新扫描对 gnomAD 用各自 AC/AN，对 All of Us 用所报 AF。剔除缺失、非法或正 AF 并列的位点。按准确 REF、ALT 加载 AG_AVI_PHRED。AF 横坐标是有分数观测的几何均值。图中每点至少 20 条带分数记录，至少 3 条有贡献染色体才给区间。AF 分箱为左闭右开，首箱仅正值，末箱包括 1。主曲线是常染色体，X/Y 仅在两队列和 Atlas 都提供时分开报告。可打分的可能替代与人群实际携带分开计数。
3. 按常染色体和现代 ALT 数目 1、2、3 分层，每层以固定种子蓄水池抽样最多 12,000 个位点。所有正 ALT 均要求 AC≥5，顺序在查古代面板前冻结。默认上限可用 ALLELE_PANEL_CAP 配置。描述均值代表分层样本，不直接外推全基因组。agree=1 要求两目录正 ALT 数和排序完全一致。时间轴不表示突变发生顺序。
4. 每个古代千年区间至少 20 人、每个保留碱基在各期可调用率至少 90%。个体斜率只用完整测量的位点，采用原有 HC3 线性模型调整区域、数据来源、覆盖信息和 PC。单独报告同位点对比、原生联合记录对比、跨位点同染色体同替换同 AF 小区间对比、双目录一致性分析。AF 匹配以 floor(4 × log₂(AF)) 分层，按 AF 分位点无放回平衡两侧。各秩内的 PHRED≥10 与较低分数比较采用相同匹配变量。染色体区间与个体区间分别给出。新增时间模型单独进行 BH 校正。
5. 频率差的时间斜率不直接给出选择系数。基因组区间重叠不证明某个 ALT 来自古人类基因渗入。HERV 是已有重复序列注释。AVI 是预测分数，不能代替 GWAS β 或有方向的四碱基功能实验。

## 复核与排错

仅为复核旧结果，可用包内 f/paper_workflow.py 的 archive 参数读取稿件包 SourceData.zip 并写入一个新空目录。常规运行不需要这个步骤。源码保留历史模型和辅助程序，两个公共 run 入口不再调用旧版的分层出版流程。

已用真实归档检查全套图表，并以短 VCF、人工生成的真实格式 PGEN 及小型汇总目录验证编译、合并、缺失、并列、核苷酸方向、时间模型、拆分斜率和论文发布。完整大数据运行需要课题组 HPC。主文与补充稿由作者在新结果出来后定稿，脚本不会自动改写 Word 中的结论。

本包以先前包含 hypotheses 的完整版本为基础。当前归档来自 jielab/analysis 的 b4ed22ca5445be054a5078f805f23d902ccc2b36。更新未推送 GitHub。
