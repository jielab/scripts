# FLT 教育年限与饮品偏好

这份代码可整体替换 scripts/flt。基于 jielab/scripts 的 e7ddda33 版。图形、饮食相关、PLACO+ 加速和区域分析参考 Wenyan Xian 的 wenyanxian/flt_edu 0e2b02a7 版。保留原有其他模块。新分析从标准化 GWAS、YGB 个体数据和本地参考库开始，不包含重新开展原始 GWAS 或生成 YGB 插补基因型的步骤。

## 安装和运行

将压缩包上传到 /work/sph-huangj/scripts/。确认旧的 FLT 作业已经结束，先保留旧代码，再解压。脚本继续使用同级的 0f、diet、gwas 及原有软件环境。计算节点无需访问外网。

```bash
cd /work/sph-huangj/scripts
tar -tzf FLT_NHB_code_v2.tar.gz >/dev/null &&
mv flt "flt.before_nhb_$(date +%Y%m%d_%H%M%S)" &&
tar -xzf FLT_NHB_code_v2.tar.gz
```

建议用独立输出目录。新一轮 run 会重建该目录下 FLT 管理的 main 和 tmp。不要在旧数据仍有作业运行时替换代码。请保留 tmp 到论文输出完成。

```bash
cd /work/sph-huangj/scripts/flt
A=/work/sph-huangj/analysis/flt_nhb
G=/work/sph-huangj/data/gen/ygb/38/imp

./flt.sh run --dir-output "$A" --gwas-Y ad,asthma,dementia,edu,mdd --adjustments none --submit hpc --queue 38 --cores 20 &&
./flt.paper.sh run --dir-output "$A" --submit hpc --queue 38 --cores 8 --geno "$G" --svg
```

第一条命令在提交前检查数据目录、GWAS 表头、软件和参考材料。它返回时表示作业已提交。第二条命令通过 LSF done 依赖等待本轮完成。作业提交记录在 jobs 和 paper/jobs。仅检查上游输入可给第一条命令加 --check-inputs，此时不会提交。仅查看任务关系用 --dry-run。独立核查基因型、PLINK 2 路径与字段时可运行以下命令。

```bash
./flt.paper.sh focus --plan-only --dir-output "$A" --geno "$G" --submit hpc
```

此时 paper/main 的两个归档若尚未生成，预览会提示 not found。它们将在正式第二步生成。未指定 --geno 时优先读 FLT_GENO，其次为 DIR_GEN/ygb/38/imp。若改用更新的 imp.2，请确认所需染色体均已完整生成。

## 默认结局与 YGB

当前默认运行 ad,asthma,dementia,edu,mdd。更换好代码且旧结果已经备份时，可以在 scripts/flt 中直接使用以下命令。

```bash
./flt.sh run && ./flt.paper.sh run
```

未指定输出目录时，默认使用 analysis/flt。上面的 flt_nhb 目录和 8 核绘图示例是可选设置。首次核对可先运行 ./flt.sh run --check-inputs。

ad、asthma、dementia、mdd 分别读取 common/icd10.lst 中的同名终点。ad 和 dementia 的定义有重叠，汇报时应分别标明。edu 的 EA4、eduYcog、eduNcog 设置保留。同一条文件查找规则适用于所有 GWAS，包括结局、食品、协变量和教育成分。给定 XX，程序在对应根目录先找 XX/gwas/XX.gz，缺失时再找 XX.EUR/gwas/XX.EUR.gz。两者都存在时使用前者。两者都缺失时报告尝试过的路径。已有文件未通过格式或版本检查时直接报错。无需创建链接或重命名文件。结局配置中的 release_id 只用于原始研究元数据匹配。程序在检查时打印结局文件路径，运行后可在 main/design/gwas-inputs.tsv 的 id、file_id、path 三列核对逻辑性状、真实文件 ID 和路径。

## 必要数据

- 标准化 GWAS 放在 data/gwas/flt/common 和 data/gwas/main/common，各性状按上面的顺序查找原名及 .EUR 文件。检查 GRCh38 坐标、rsID、EA、NEA、BETA、SE、P、N 和 EAF。食物清单默认取 files/diet/flt.xlsx 的 item182。主分析按 182 项 × 5 结局设计，主分析结局为 edu。edu 对应 EA4 受教育年限，两个成分文件 ID 分别为 eduYcog 与 eduNcog。
- YGB 从 DIR_YGB 下的 Rdata/all.rds、diet.fudan.rds、问卷和临床表等读取。需保留 rap/vip.tab.gz、rap/diet.tab.gz 以及 20643、20644、20734、20735、20016、32229、32231、22006 和 22021 等字段的分表或 rap/raw/pheno.tab.gz。845 用于无学位者离校年龄敏感性分析。遗传效应分析需要 chrN.pgen、chrN.psam 及 chrN.pvar 或 chrN.pvar.zst，每条染色体只用一份 PVAR。
- 复用项目里的 PLINK 1.9、PLINK 2、SMR、MAGMA、LDSC HM3、EUR LD、GWAS Catalog、eQTLGen、GTEx、BrainMeta、MSigDB、MRI 与蛋白参考文件。GRCh37 EUR LD 参考通过 rsID 匹配，论文位点使用 GRCh38。HDL 参考面板或 R 包缺失时报告缺测。PLINK 2 不在 PATH 可在提交前 export PLINK2_BIN=/绝对路径/plink2。
- Python 环境沿用原项目，需 numpy、pandas、scipy ≥ 1.11、matplotlib ≥ 3.8、openpyxl ≥ 3.1。R 包沿用 f/install.R 的检查，包括 R.utils、data.table、GenomicSEM、TwoSampleMR 和支持本地 PLINK 的 MRlap。无须给已配置好的机器重复安装。若有 Times New Roman，可在提交前 export FLT_FONT_DIR=/字体目录，否则依次选择 Liberation Serif、Nimbus Roman、STIXGeneral、DejaVu Serif，全部图使用同一字体。

## 主表和图版

Table 1 只保留四个单项评分，展示食物 GWAS 样本量和各自与 EA、Cog EA、NonCog EA 的边际 LDSC 估计及 95% CI。联合模型差异见 Fig. 3d。程序将同一张表输出到 Results/Table1.csv。表型标签和模型内部字段分开处理，源数据中的键名保持稳定，便于重新读取。

Fig. 1 标出各分析两端前三项及四个饮品评分。G853 是咖啡店甜味饮品（UKB 20731），与普通咖啡加糖（G740，20643）分别测量。图 2c 在四个评分中按最大绝对相关值选出十行，保留原始多重检验校正，另存 Results/Fig2c_top10.csv。图 3 为遗传相关，图 4 为双向 MR，图 5 为共享位点、基因映射和区域分析。S6 补充 Cog EA 扫描和两组成分的注释。文稿中注明历史版本使用的五个结局。新计算后请据实际输出更新 S1 的图注、样本和分析结果。

## 结果与核对

将 paper/nhb/FLT_results.zip 用于论文更新。压缩包包含 PDF、FLT_Tables.xlsx、数据表及重绘所需的汇总输入。高分辨率 PNG 和可选 SVG 在同级 Figures。个体表、完整基因型和全基因组逐变异扫描均留在服务器。paper/main 为第一层汇总，旧版命令 focus 和 review 仍可用。新版无需另行运行这些命令。

- 先读 Results/STATUS.txt、Results/Coverage.csv、Results/Years_QC.csv。review 代表观察数与计划不符，应核对数据覆盖、工具变量和 QC。估计数与预设检验行数分开报告。各模块的日志保留原始错误。数据未通过方向或同一批次检查会停止导出。
- Fig. 1 使用 182 项偏好的三套 LDSC 和四种饮品评分的行为矩阵。Fig. 2a 主模型的结局为 YGB edu 教育年限，系数对应每增加 1 s.d. 的喜好变化，采用 HC1 标准误，调整年龄、年龄平方、性别和中心。对比最高对应年限、推理调整、无学位者离校年龄、反向模型和匹配样本配对斜率。主分析、行为模型和位点分析采用年限。学位分组保留用于回顾性加糖报告、分解与旧版敏感性对照。
- Fig. 3、S1–S2 汇总遗传相关及联合比较。饮品 GWAS 的 G738 和 G855 原方向为加糖减无糖。凡标记 U − S 的效应和置信区间均按无糖减加糖方向展示。保留直接 GWAS 和四项评分重构结果，二者对应的遗传模型不同。条件相关来自九性状联合 LDSC 的遗传协方差与抽样协方差，不可解释为中介效应。
- Fig. 4 包括 6 × 3 × 2 个双向 MR 计划检验和 MRlap，按方向各 18 项做 BH 校正。原始方向见 S16 和 MRlap 36。统一方向见 MR U minus S 和 MRlap U minus S。工具不足按缺失或失败原因报告。Fig. 5、S6 将两种无糖饮品分别与三种教育性状进行 PLACO+，全量结果在 main/nhb 下的配对目录。Miami 图保留全部 P ≤ 1e-5 的点，背景按位置和显著性分箱抽稀，仅给达到阈值且有映射证据的指定基因加标注。位点统计另报排除扩展 MHC 和六组校正的敏感性。
- Fig. 5、S7 用本地 LD 聚类、位置与 eQTL 映射、SMR/HEIDI、MAGMA 及 MSigDB 富集。网页 FUMA 与 Metascape 的原有输出未混入新结果。参考库版本和算法可导致位点数、基因数、富集排序变化。每组 03placo 里另存 *_FUMA.txt.gz，供需要时单独复核。映射基因不代表已证实的因果基因。
- S3–S5 分别展示加糖报告与分解、行为与配对模型、候选及领先变异。学校改革、MR 敏感性等仍保留在附表。主表和 S01–S18 后附各方法明细。年龄、报告加糖和喜好分别建模，不能据此推断人格特征或个体动机。

## 续跑和重绘

上游作业失败，排除输入、软件或资源问题后，用同一分析目录续跑。若变更了 GWAS 版本或研究定义，改用新目录整轮运行。

```bash
./flt.sh resume --dir-output "$A" --submit hpc --queue 38
```

若 LSF 中旧的论文作业仍依赖已失败的任务，先检查 bjobs，避免重复提交。上游已完成而绘图步骤失败，可单独重提上面的 flt.paper.sh run。仅需调整版式时，用以下命令从现有汇总包重绘到 paper/redraw。

```bash
./flt.paper.sh figures --dir-output "$A" --svg
```

此次在本地用历史汇总重绘、模拟数据核对教育模型、摄入及行为相关、等位基因、PLACO+ 和表格衔接，检查 LSF 任务计划。真实 YGB 全流程、集群资源和外部分析软件需要在服务器验证。历史预览保留原始任务评分与部分学位指标，不代表新版年限估计。
