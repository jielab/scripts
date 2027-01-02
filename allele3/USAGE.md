# allele3 三个假设与论文复核

2027-01-01。基于 jielab/scripts 的 c9467c13a8e97bbd5779b174e2d44a11cc280552。解压得到一个完整的 allele3 目录，放在 /work/sph-huangj/scripts 下，与现有 0f 和 gu 并列。保留服务器现有共享工具、数据和科学计算环境。主分析为 GRCh38 常染色体 SNV。原转换脚本及原有分析模块均保留。

## 已经跑过第 1 到 4 步

```bash
cd /work/sph-huangj/scripts/allele3
./0.replicate.sh check
./allele3.sh check
./0.replicate.sh run --wait TRUE &&
./allele3.sh run --wait TRUE &&
./allele3.paper.sh run --wait TRUE
```

队列默认为 38。LSF 作业以单节点运行。主程序默认并行扫描 4 条染色体，调整可加 --cores 8。串联使用 --wait TRUE，由 bsub -K 等待结束。节点无需联网。裸命令或 -h 显示帮助。检查命令在当前节点仅预览路径与可用性。真正的合法性校验发生在读取时。自选解释器使用 --python /absolute/path/to/python。非集群环境加入 --submit local 并显式提供本地目录。

- 论文正对照固定输出到 /work/sph-huangj/analysis/allele5/0.replicate/{reich,willerslev,sds}/。先看各模块 Summary.tsv，再看 reich/PanelChecks.tsv、LeadChecks.tsv 和 Fig3_error.tsv。
- 主流程输出到 /work/sph-huangj/analysis/allele3/main/three/results/。单染色体缓存位于相邻的 cache/。输入文件的路径、大小、修改时间，以及程序、掩膜、区间、HQ 和各分片结果摘要用于检查可复用性。需要重算可传 --replace TRUE。不要把 --replace TRUE 用在只想重画图的场景。
- 论文结果在 /work/sph-huangj/analysis/allele3/paper/，包含 Results.md、Main_Results.tsv、Coverage.tsv、Figures/、Source_Data/。生成前检查结果表摘要。已有旧版 paper/ 含 Results.md 和 Source_Data/ 时，成功出图后将其移到 paper.before_three.<时间戳>/。不处理 ng投稿/ 中的文档。要同时保留当前路径的旧图，给出图命令加 --out /work/sph-huangj/analysis/allele3/paper.three。
- 第 1 到 4 步的产物齐全时无需重做。若缺失，按下节补齐后再启动主程序。未提供古代数据时主程序默认终止，不会自动改读旧 CSV。确实只做 H2 和 H3 时指定 --ancient off。--ancient auto 允许部分输入缺失，缺失项目在 Coverage.tsv 中不会被标为完成。
- 部分染色体测试可使用 ./allele3.sh run --chr 1,2 --wait TRUE，随后运行 ./allele3.paper.sh run --chr 1,2 --out /work/sph-huangj/analysis/allele3/partial12 --wait TRUE。小面板不作显著性推断。
- 旧版频率合并、构成、排序转换、选择交集等代码通过 ./allele3.sh legacy -h 查看。原 Code/ 用于旧版投稿附带的 Source_Data。新版主程序只保留与主问题直接有关的辅助表，旧版的大型分析可用 ./allele3.sh legacy run 单独运行。

## 各步骤和输入

| 脚本 | 读取或生成的内容 |
|---|---|
| 0.split_ancient.sh | 保留行顺序的 GRCh38 ancient.pgen、PVAR 和 PSAM。按原始变异 ID、染色体和 REF/ALT 对接 HQ 清单，拒绝模糊重复 |
| 0.split_allofus.sh 和 0.split_alphag.sh | 前者拆分站点。后者调用仓库现有 0.split_alphag.py，合并 Atlas 三类数据 |
| 1.ancient_pca.sh | PCA 和样本元数据。默认读 data/gen/ancient/38/pca3d/tables/sample_metadata.tsv，也识别 metadata/ 和 files/Nature.xlsx |
| 2.herv_scan.sh run | 重建 HERV 并汇总。新命令 stability 检查 locus_stability.tsv.gz 和分组覆盖 |
| 3.allele3_scan.sh run | gnomAD、All of Us 汇总和原详细扫描。新命令 catalogues 检查 manifest、分片表头和染色体 |
| 4.avi_scan.sh run | 保留 AVI 窗口和热点。新命令 scores --targets FILE 按 1-based chrom、pos 两列 TSV 查询每个候选碱基。可直接传 H1_priorities.tsv |
| allele3.sh run | 使用前述两库的 summary shards、Atlas chr*.vcf.bgz、HERV 区间、可用的 GU IBDmix 轨迹和古代面板。按碱基解析 Number=A，窗口平均值不能代替该输入 |
| allele3.paper.sh run | 按 H1、H2、H3 顺序汇总，输出主表、补充表、矢量 PDF 和 PNG |

诊断命令如下。常规主程序自动完成相应检查。

```bash
cd /work/sph-huangj/scripts/allele3
./2.herv_scan.sh stability --wait TRUE
./3.allele3_scan.sh catalogues --wait TRUE
./4.avi_scan.sh scores --targets /work/sph-huangj/analysis/allele3/paper/H1_priorities.tsv --wait TRUE
```

## 论文复核的边界

- ./0.replicate.sh reich 核对 Akbari 等的图 3 六条轨迹、479 个 lead 的九个时间窗、选择统计量和已有 LD 分组。蓝色为 HQ，橙色限诊断。输入 selection 文件缺失时只做可计算项目。取自项目 config/akbari*.tsv 的近似图值用于对比。原文 GLMM 和全套现代样本的 LD 分析超出该复核。关联研究见 https://doi.org/10.1038/s41586-026-10358-1 。
- ./0.replicate.sh willerslev 复核 2024 年系列的 MS 标签位点、乳糖酶持续表达和 FADS 频率。2026 年研究修订了 MS 地理差异的解释。若有图 5 的祖源评分表，加 --ars FILE 重绘。每个 phenotype 要有 WHG、EHG、CHG、Neolithic farmer、Steppe 五行，含 ancestry、mean 和 std。按 mean ± 1.96 std 显示近似区间。祖源特异性风险需要染色体祖源涂色、GWAS 效应和个体数据。原文见 https://doi.org/10.1038/s41586-023-06618-z 和 https://doi.org/10.1038/s41586-023-06705-1 。
- ./0.replicate.sh sds 以 Field 等图 1 模拟数据拟合 gamma 末端分支似然。config/field2016_fig1.tsv.gz 是从 https://github.com/yairf/SDS/tree/11675d28216d4fec9c0248550c781ac8e50ebbe2 的 example.testsnp、example.singletons、example.observability 与边界整理出的数值输入。形状参数取 example.gamma_shapes，目标 rSDS 取 example.output。先重算后核对。不能由频率汇总反推出每个人的 singleton 间距。
- 若取得 https://doi.org/10.5061/dryad.kd58f 的 SDS_UK10K_n3195_release_Sep_19_2016.tab.gz，放在 data/gen/ancient/files、files/sds 或 data/gen/sds 下，或传 --sds-file FILE。按染色体、位置、rsID、祖先碱基、衍生碱基、DAF、SDS 七列读取。另出图 3 的 50 kb 峰值图和局部表。历史 UK10K 统计量只在独立目录按发布坐标展示，不与 GRCh38 主分析拼接。原文见 https://doi.org/10.1126/science.aag0776 。

## 三个假设怎样检验

1. 始终固定 REF。两个现代库分别用正频率排序，gnomAD 用 AC/AN，All of Us 用已发布的 AF。ALT1、ALT2、ALT3 指非参考频率顺序。剔除并列、冲突和非 SNV。ALT2 是第 3 个碱基，ALT3 是第 4 个碱基。H1 和 H2 分开报告两者，H3 主分析合并，另列需要两种额外碱基都存在的四等位位点。
2. H1 按同一个碱基追踪年代。8–10 和 5–8 千年前两个时间窗各要求至少 5 名携带者、至少 2 个地区、shotgun 与 capture 各至少 2 名携带者。要求至少 30 人且该期检出率达 95%，每种技术至少 20 个可用样本。缺失不作零。以超几何分布在共同位点上等量抽样，区分检测概率和真实频率。另对同染色体、相同非参考种数、三核苷酸、目标碱基和两库 AF 分箱匹配的 ALT1 比较。时间顺序按 5–8、2–5、0–2 千年前以及现代固定。古代低谷和回升至现代是两个独立定义。主变化阈值为两段均严格超过 1 个百分点，同时输出 2 和 5 个百分点。
3. H1 的固定人群构成敏感性在三个古代时段均至少有 20 人的地区与测序技术组合内计算，权重取三期最小样本量。现代终点分别使用 503 人面板、两库总体及可测的 NFE/EUR。后两项用于敏感性检验。H1_priorities.tsv 为早期证据与三个现代终点的交集，按两段变化最小值排序。H1_carrier_screen.tsv 是独立的探索性携带率筛查，两段单侧 Fisher 检验取较大 P 值，跨两个秩一起做 BH。频率与携带率分母不同。
4. H2 的主问题是同位点两个剩余候选里，高 AVI PHRED 那个在更接近 ALT1 时是否更常成为观测到的 ALT2。匹配染色体、三核苷酸、ALT1 身份和两库频率分箱、两个候选的身份和 PHRED 分箱。剔除等距。另提供同位点直接距离、未观测替代碱基和 ALT3 对照，以及 AVI RAW、剪接绝对值和 8 类 SHAP 贡献的余弦距离。SHAP 只衡量模型贡献。缺失剪接分数不补零。
5. H2 的可选有符号分析传 --profiles FILE --feature-schema FILE。前者按位点连续排列，列为 chrom、pos、ref、allele、feature_id、value、semantics、background_id、model_version。semantics 允许 signed_delta_to_ref 或 allele_activity。后者列为 feature_id、modality、scale、active_threshold、provenance。以同背景同模型的四个碱基计算标准化 RMS 距离，D(额外碱基,REF) 减 D(额外碱基,ALT1) 为正代表更接近 ALT1。另与同位点未观测的碱基做差。示例见 tests/test_three.py。
6. H3 以两库 ALT1 相同且 AF 均至少 0.0001 的共同锚点为分母。要求两库同一个额外碱基均达阈值，另比较 0.001 和不同检出定义。在同一 1 Mb 窗口、三核苷酸、ALT1 身份与两库 ALT1 频率分箱内匹配。去除 chr6 25–35 Mb 及可用的低可比对、片段重复掩膜，可追加 --exclude-bed。查看 manifest.json 确认实际可用掩膜。
7. H3 区分各 HERV 家族、全部 HERV、同家族内保留率较低与较高区段，以及 1KG、YGB 各自的 IBDmix 区间。完整样本面板中至少 90% 样本、全部计划群体可评估且参考区间可判读比例至少 95%，以 95% 单倍型保留率分组。重叠冲突排除。GU 片段要求至少 2 个携带者、LOD 至少 4、长度至少 50 kb。没有可用区间时保留缺项。低保留率与古人类片段重叠均不能单独证明突变率升高。
8. 主表使用逐染色体剔除的 jackknife 区间，主表内所有有 P 值的检验统一 BH。status=supported 表示满足推断所需的数据覆盖。q 值对应当前这组检验，正式重跑加入新终点后会有所变化。匹配权重不等于互不重复的个体数或位点总数。每个假设的补充分析各自说明比较和可用范围。

## 只复核现有汇总

原稿的 Source_Data 路径和新版输出目录需要分开。以下命令应在旧版 paper/ 仍在原路径时使用。归档模式只读取旧 CSV，不会重算旧匹配或原始基因型。

```bash
cd /work/sph-huangj/scripts/allele3
A=/work/sph-huangj/analysis
S="$A/allele3/paper/Source_Data"
./0.replicate.sh run --source-data "$S" --out "$A/allele5/0.replicate/archived" --wait TRUE &&
./allele3.sh archive --source-data "$S" --wait TRUE &&
./allele3.paper.sh run --results "$A/allele3/main/three/archive" --out "$A/allele3/paper.archive" --wait TRUE
```

若只想从随附结果包重画主图，在解压后的目录中将 --results 指向 analysis/allele3/main/three/archive，并使用新的 --out。测试命令为 python -B tests/test_three.py。测试包括受控合成数据的顺序、掩膜与区间、ALT3、未评分、正负效应、固定时段、载体计数、模拟读入及出图。测试不依赖真实人类个体文件。
