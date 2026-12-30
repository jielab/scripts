# LE8 与蛋白遗传评分 · YGB GRCh38 · 2026-12-30

压缩包在 scripts/ 下解压，同时更新 le8/ 和 0f/trait_runner.py，保留同级 0f/ 其余文件。入口无参数或 -h 只显示帮助。计算节点无需联网。HPC 继承 0f/0os.sh 及 trait_runner.py，默认队列 38、24 核。可用 --submit hpc 或 --submit local 指定环境。替换前等旧版作业结束，避免运行中修改文件造成不同任务版本不一致。

## 本轮更新

已有 1.pQTL 结果时优先读 [METHODS.md](METHODS.md)。先运行 ./1.pQTL.sh plot 更新图片，运行 ./le8.sh run，待全部完成后运行 ./le8.paper.sh run。plot 只读原有工作簿。需刷新所有 Excel 和计分质控时，直接用 ./1.pQTL.sh run --primary cojo 替代 plot。

六模型中的 M4 去掉训练集估计的疾病 PGS 线性成分。真正的蛋白级遗传校正使用每个蛋白自己的评分。新主图保留分项和调整模型比较，新增双尺度交互、多级分子分析和 Reactome。外部权重暂不必下载。仅有历史结果时可运行 f/snapshot.py 做复查，不能从汇总表推算 M4。

## 从头运行

本版基于 [jielab/scripts 8745977](https://github.com/jielab/scripts/commit/8745977fd5ebd845b74c3dd28bd88acb94276299)。命令行统一写 `--primary cojo`。图表、结果文件的来源列与工作表名保留 COJO。已有个体评分和 LE8 汇总结果可继续使用。

第一步建议用现有的 all.rds、prot.raw.rds 和各蛋白的评分计算 R²。无需下载外部权重或准备疾病 CSx。结果写入 `/work/sph-huangj/analysis/le8/1.pQTL/`。

~~~bash
cd /work/sph-huangj/scripts/le8
./1.pQTL.sh r2 --primary cojo
~~~

- 只验证 ABO 可用 `./1.pQTL.sh r2 --primary cojo --protein ABO`。输出以 Subset_R2 开头，不覆盖全蛋白的 R2 文件。
- 需要 18 个性状的全流程时，用 `./1.pQTL.sh check --primary cojo` 检查全流程输入和依赖，随后用 `./1.pQTL.sh run --primary cojo`。run 已包含 R²，并分析已提供的其他来源。先运行 r2 无需通过全流程检查。
- `./pQTL.sh` 与 `./1.pQTL.sh` 调用同一实现。同一结果目录一次只能运行一个 pQTL 写入任务。要保留多轮结果，可用 --analysis-root 区分不同的根目录。
- 缺少外部数据时，现有 COJO 仍可用于探索性分析。run.json 会记录覆盖情况。使用同一队列估计蛋白权重和评价评分时需考虑样本重叠。

## 输入路径

| 用途 | HPC 默认路径 |
|---|---|
| 结局权重，由 gen/gen.sh 使用 | /work/sph-huangj/data/gwas/main/common/ad/gwas/ad.csx.gz |
| LE8 和 pQTL 共同读取的结局个体评分 | /work/sph-huangj/data/gwas/main/common/ad/pgs/csx/ad.csx.pgs.gz |
| 蛋白个体评分 | /work/sph-huangj/data/gwas/prot/common/ABO/pgs/cojo/ABO.cojo.pgs.gz |
| 可选的外部评分、权重清单和辅助表 | /work/sph-huangj/data/gwas/prot/pQTL/ |
| 仅从外部权重重新计分时用的基因型 | /work/sph-huangj/data/gen/ygb/38/imp/ |

两个入口的 --dir-pgs 都指向 main/common 这一层。--cojo-root 指向 prot/common，--inputs 指向可选外部文件目录。共享环境中的 DIR_GWAS 控制 GWAS 根目录。脚本不会去旧基因型目录搜索个体 PGS。仅识别目标蛋白或性状的精确文件名，接受 .pgs 或 .pgs.gz。两者同时存在时报告冲突。无需手动筛掉 .done、.tsv 等伴随文件。

### 以后准备 NG2026 外部输入

在联网节点运行下载命令。0.ng2026.url 包含 INTERVAL SomaScan 及 Olink 的 GRCh38 权重、两套元数据、论文附表和补充材料，共 6 个可下载文件。权限入口作为注释保留。

~~~bash
cd /work/sph-huangj/scripts/le8
D=/work/sph-huangj/data/gwas/prot/pQTL
mkdir -p "$D"
aria2c -c -j 2 -x 1 -s 1 --auto-file-renaming=false -d "$D" -i 0.ng2026.url
/work/sph-huangj/.conda/envs/le8/bin/python3 0.ng2026.py "$D"
~~~

最后一条命令离线执行，校验文件并生成 weights.tsv、published_R2.tsv、ST8_fields.tsv、ST12_GWAS.tsv 和 OmicsPred_excluded.tsv。遇到不同的已有文件时停止，避免覆盖人工编辑的清单。当前版本的 2,692 个模型中，有 49 个未能对应单一基因符号，另有 1 个含重复 GRCh38 位点及等位基因组合。其余 2,642 个模型进入清单。候选模型的筛选独立于附表 1 报告的 R²。

之后可用 `./1.pQTL.sh r2 --primary OmicsPred` 比较外部评分与现有 COJO，或用 `./1.pQTL.sh run --primary OmicsPred` 做全流程。外部权重计分需要本地 PLINK2 和 GRCh38 基因型。若使用 imp.2，请添加 `--pfile /work/sph-huangj/data/gen/ygb/38/imp.2`。

- Fig3b 的 MAN2B2 敏感性分析按附表 12 使用 FinnGen R12 与 UK Biobank 两队列荟萃分析的 G6_AD_WIDE，见 [FinnGen 申请入口](https://www.finngen.fi/en/access_results)。提供逐位点统计或已按原标准过滤的评分。Fig3a 和 Fig4c 需要 ckd 随访列。
- Fig4 的 ST8_fields.tsv 只列出变量。请用本地个体数据准备 exposures.tsv.gz。另核对 BMI、肌酐、血小板计数、欧洲遗传祖源及遗传性别。
- Fig6 的 [FinnGen 权重](https://zenodo.org/records/22109936) 标为 Restricted。获得授权后再补入清单或提供预计算的 FinnGen.tsv.gz。

### 软件

已有环境先检查，不用重复安装。Python 依赖见 requirements.txt。R 读取表型要 data.table，某些版本读取 vip.tab.gz 还需 R.utils。默认相关性筛选要 caret，Fig5 另需 stabs、glmnet、pROC。仅当提供 weights.tsv 进行变异计分时需要 PLINK2，.pvar.zst 另需 zstd。准备依赖时请在有网络或本地包源的环境操作，计算节点不下载资源。

~~~bash
cd /work/sph-huangj/scripts/le8
./1.pQTL.sh check
# 需要补包时，使用作业实际使用的 Python 和 R 环境
/work/sph-huangj/.conda/envs/le8/bin/python3 -m pip install -r requirements.txt
bash ../0f/0os.sh -e 'pk <- c("data.table","R.utils","caret","stabs","glmnet","pROC"); miss <- setdiff(pk, rownames(installed.packages())); if(length(miss)) install.packages(miss, repos="https://cloud.r-project.org")'
~~~


## LE8 主分析与出图

要重跑新版模型，先完成全部 18 个任务，再单独提交汇总。旧结果不能生成新模型和新交互结果。不要把两种分析版本混合。

~~~bash
cd /work/sph-huangj/scripts/le8
./le8.sh run --plan-only
./le8.sh run
# 等 18 个 le8 作业成功结束
./le8.paper.sh run
~~~

## 目录

| 目录（在 /work/sph-huangj/analysis/le8 下） | 内容 |
|---|---|
| 1.pQTL/ | R2.xlsx、R2.summary.tsv、R2.tsv.gz、R2.pdf/png/svg、R2.json、Fig2–Fig6 的 PDF/PNG/SVG 和单图 Excel、Fig2-6.xlsx、PGS_protein.tsv.gz、run.json、LSF 日志 |
| main/性状/ | 该任务的中间统计和运行记录。仅保留 prot/、met/ 两个必需的同名平台结果目录 |
| paper/ | 直接写入全部汇总 CSV、design.csv、Tables.xlsx、Fig1–7（取决于输入和支持度）、Figs1–2、每图 .out.xlsx、PDF、PNG、SVG、Results.md、index.html、sources.json 和 run.json |
| checks/性状/ | 仅在 le8.sh run --check-only 时出现 |
| logs/、previous/ | 共享调度日志、替换前的结果备份。没有逐图子目录 |

新版 paper/ 不再生成 distal/。原输出中由 run.json 标记的旧分析移入 previous/ 的快照，未托管文件原样保留。同名非托管文件冲突时中止发布，避免覆盖。重复汇总会备份旧目录，注意磁盘容量。--tables-only 仅合并 CSV 和元数据。

## 1. pPGS → 实测蛋白

参考 [Fusco et al., Nat Genet 2026](https://doi.org/10.1038/s41588-026-02822-5) 和 [作者代码](https://github.com/dsgelab/protein-outlier/tree/8f0c7545a3c312c7c45daa68b811f65cc1c70b4c)。本项目为 YGB 适配实现。

- 直接发现 /work/sph-huangj/data/gwas/prot/common/ABO/pgs/cojo/ABO.cojo.pgs.gz 及同构文件。可指定 --cojo-root。只读上述已计分文件，已有评分无需重跑 format.sh、COJO 或 PLINK。三列表头严格依次为 #IID、ABO.ALLELE_CT、ABO.SCORE_SUM，其他蛋白用各自名称。保留字符 IID，按 eid 连接，不按行号。非正计数中的零记为缺失，负值、非整数或重复 ID 报错。计分用 SCORE_SUM，不除以 ALLELE_CT。
- --data 默认为 /work/sph-huangj/phe/ygb，使用 Rdata/all.rds 和 Rdata/prot.raw.rds。BMI、LE8 完整性和疾病状态不参与蛋白 R² 筛选。基线测得至少 2,500 项，蛋白缺失比例不超过 20%。默认用 ethnic.c 的 White 类别近似，优先使用 --inputs 内 eur.tsv 的 eid 名单。优先核对遗传性别与自报性别；没有 field 22001 时在 Readme 披露。基线限制年龄 18 至未满 80 岁。
- 对每个蛋白的原始非缺失配对，带截距拟合 protein ~ pPGS。R² 等于 Pearson r 的平方，无协变量，未填补。报告样本量、斜率、截距、SE、P、R²、调整 R² 和负斜率标记。至少 20 个有效配对，可用 --min-pairs 修改。负斜率提示核查等位基因及测量平台。先保留 R² > 0.20，重复平台取较高者，再按实测蛋白 pairwise complete 绝对相关 >0.5 用 caret::findCorrelation 去冗余。与原程序 genetic_adjustment/R2_pPGSprot.R 和 proteins_olinksoma_filtering.R 对应。
- R2.xlsx 的 Summary 报告全部可估计模型、每蛋白最佳平台、过 0.20 和去相关后四个阶段的蛋白数、范围、中位数、最大蛋白和高于 0.81 的个数。All_models 和 COJO_files 分别记录估计与文件覆盖。Comparison 按蛋白对齐来源。可放入 published_R2.tsv，列 protein、R2，R2 用 0 到 1 的比例，自动计算与原表的差。原文 1,108 个候选蛋白中最终 94 个的范围约为 20%–81%。下限来自入选标准，0.81 没有用于截断，也没有指定保留 94 个。
- 原文主权重来自 INTERVAL 训练的 OmicsPred，另用 FinnGen LDpred2 权重。以本队列蛋白 GWAS 的 COJO 分数评估本队列时，选 SNP 和估效应可能已经使用目标个体。标为 apparent，不能当作外部验证。仅将结局模型再拆分一次或重估回归斜率不能消除上游重叠。可通过 --disjoint-ids 文件.tsv 提供确知未参与发现的 eid，按相同蛋白另报 disjoint_R2 等。筛选仍基于主样本，独立名单本身需核实。若用 OOF.tsv.gz，应在每个外层训练折从头做 GWAS、LD/COJO 选择及权重估计，家系不跨折，仅给排除的折计分，合并为逐人矩阵。代码接收该矩阵，不声称可以从全样本结果重建折外分数。

## 2. Fig2–6 与 SNP/PGS → protein 的补充分析

默认 --primary cojo。可显式指定 --primary auto 按 OmicsPred、OOF、cojo 顺序选择可用主来源，明确指定可锁定来源。外部辅助输入 --inputs 默认为 /work/sph-huangj/data/gwas/prot/pQTL。接受 .tsv 或 .tsv.gz，首列 eid，每人一行。皮尔逊筛选先于插补，入选后才计算标准化蛋白对其标准化 pPGS 的回归残差。下游各评分来源分别取面板共有完整样本。使用 --impute provided 时提供 imputed.tsv.gz 的同名蛋白列；默认 forest 用一万人的训练子样本和五轮随机森林，只更新入选目标，属于对原始全矩阵插补的近似。median 与 complete 供敏感性分析。

| 图或数据 | 模型及额外输入 |
|---|---|
| Fig2 | 16 疾病，排除前半年，随访至 80 岁或记录终点，分别检验实测蛋白、校正残差、pPGS，控制年龄、性别。按原始或校正任一 FDR < 0.05 入图。edu 和 height 用独立线性模型表。All_pairs 保留全部检验 |
| Fig3 | CCL15–CKD 和 MAN2B2–AD。ckd 仅作额外例子。ADfiltered.tsv.gz 提供按 AD P < 1e-5 删除相关变异后的 MAN2B2 评分，或为 OmicsPred 权重模式提供 --ad-gwas。缺少相应输入时标明缺项 |
| Fig4 | 优先读取 exposures.tsv.gz，列为基线暴露，不要放随访、疾病或技术 ID。无文件时仅扫描可用字段。补充 1239、6146、1538、680 及吸烟、CCL15、CKD 三组关系。没有原始完整暴露集时覆盖与原文不同 |
| Fig5 | R caret 70/30 同一分割，stabs 100 轮、cutoff 0.6、PFER 3。glmnet 五折 200 λ，默认按源代码优化 AUC，可用 --cv deviance 对照正文。输出权重、稳定选择概率、AUC、CI、15 箱 ECE、单侧 z 检验、配对 DeLong。零稳定特征报告缺失。筛选和蛋白残差估计在蛋白样本整体上进行，属内部评估 |
| Fig6 | 独立 FinnGen 权重，在 YGB 评价。排除主面板及相关蛋白，缺少 FinnGen 时明确标为 unavailable，不能把 COJO 当作独立复制。未重估 FinnGen 受限数据的 GREML 和 LDpred2 |
| PGS_protein.tsv.gz | 每个疾病或连续性状的 CSx PGS 与每个实测蛋白的关联，调整年龄、性别及可用的 PC1–10，输出 beta、SE、partial R²、P、全局及性状内 FDR。该表不用于计算蛋白自身的 R² |

原文的蛋白效应变化检验使用两个标准误的平方和，本程序另报同一受试者的配对稳健敏感性统计。症例定义按 YGB 的 .t2e/.Yt2e，并保留与原文不同的 18 性状。--history icd 为 pQTL 默认值，--history linked 加入可用既往史。没有独立输入时 run.json 与各图明确显示 partial_adaptation。--strict 要求关键示例、外部评分和 R 模型覆盖，否则用 partial_ 前缀保留不完整结果并返回 3。covered_adaptation 只描述流程覆盖，并不表示得到与论文相同的数值。公开上传前检查运行日志、临时目录和 run.json 中的路径。

### 外部评分或权重二选一

可直接提供 OmicsPred.tsv.gz、FinnGen.tsv.gz、OOF.tsv.gz。列名示例为 CCL15@Olink、CCL15@SomaLogic、MAN2B2，蛋白名与实测列对应。格式为已经在 YGB 上生成的逐人分数。需要原始权重时，在能联网的机器准备 [OmicsPred](https://www.omicspred.org/downloads) 和 [获得授权的 FinnGen 权重](https://zenodo.org/records/22109936)，离线放置 weights.tsv。表头与示例行如下，分隔符为制表符，示例文件名需换成实际文件名。

~~~text
source	protein	platform	file	build	format
OmicsPred	MAN2B2	SomaScan_OPGS000851	SomaScan/OPGS000851_hmPOS_GRCh38.txt.gz	GRCh38	standard
FinnGen	LECT2	LDpred2	LDpred.MAF01.LECT2.txt	GRCh38	rsid3
~~~

standard 支持 CHR BP38 EA NEA BETA rsID，或 GRCh38 harmonised hm_chr、hm_pos、effect_allele、other_allele、effect_weight。rsid3 支持 FinnGen 无表头 rsID、EA、beta 三列，同时提供 rsid38.tsv.gz，表头 rsID CHR BP38 REF ALT，唯一、正向、双等位映射。避免同源矩阵和原始权重重复。按 GRCh38 位置和双等位集合匹配 --pfile 目录 chr1 至 chr22 的 .pgen/.pvar[.zst]/.psam，默认 /work/sph-huangj/data/gen/ygb/38/imp，若使用 imp.2 请显式指定。对齐 ALT 剂量后批量调用 PLINK2，检查实际计分位点。--min-match 默认 0.8，分母为有效非零常染色体权重，rsid3 无映射行计入损失。外来权重需先确认正链、版本、INFO 过滤和平台一致性。AD GWAS 需有 P 及 rsID 或 GRCh38 双等位坐标。未匹配变异不视为已知无关联，查看 Weight_QC 的 AD_overlap 和 AD_removed。

## 3. LE8 主研究

18 个表型为 ad, asthma, bip, ca_breast, ca_prostate, cd, cvd_afib, cvd_cad, dementia, edu, gout, height, mdd, poag, ra, stroke_i, t2dm, uc。以 cvd_cad 为主，cvd_afib 和 stroke_i 为次。文件来自 scripts/gen/gen.sh pgs 生成的 /work/sph-huangj/data/gwas/main/common/[Y]/pgs/csx/[Y].csx.pgs.gz。每个结局只取自身评分。预测按家系拆分，十年竞争风险、IPCW、校准和配对重抽样。使用 --pgs-provenance 标明可核实的来源，未知时保留 unknown。

主模型不加入任何蛋白和代谢物。新增 soft_zero 仅作敏感性分析，对八个缺损、至少一项零分、至少两项零分、BMI 与 BP 同为零分估计非负权重，并与 weighted 和 equal_pgs 做配对比较。16 个疾病默认均做 prot 和 met，无 AUC 门槛。YS 是按健康及遗传变量引导选择并聚类的面板，NS 是无监督对照，YS_blind 采用相同特征做盲聚类，YSP 是整个合格池之外的等量面板。新增 reserve 只排除已选择的标志物，单列报告，不替代 YSP。旧匹配分析中可能有单人分层，汇总时仅保留描述性差值。新版各臂至少两人。横断面分组结合前瞻事件不能直接确定中介效应。

## 依赖与测试

- Python 3.11/3.12 及 requirements.txt。RDS 导出使用 R、data.table、R.utils。Fig5 另需 caret、stabs、glmnet、pROC。--engine python 是近似的敏感性分析，不能视为原始 R 方法的数值复现。仅原始变异计分需要 PLINK2 和按需 zstd。
- ./1.pQTL.sh check 检查全流程路径与依赖。./1.pQTL.sh run --plan-only 可检查提交参数。使用非默认 Python 或 R 时可设置 LE8_PYTHON、LE8_RSCRIPT 指向已安装的程序。集群作业内不调用在线安装。
- 测试均在临时目录使用模拟数据。执行 python3 tests/locking.py、python3 tests/discovery.py、python3 tests/guards.py、python3 tests/cojo_r2.py、python3 tests/score_check.py、python3 tests/pqtl_smoke.py、python3 tests/smoke.py --full。score_check 采用 PLINK 接口替身，不能代替真实二进制验证。
- 本次已在 Python 环境验证上述流程和真实汇总数据的出图。尚未在南科大运行 YGB 个体数据、R/PLINK2 实际执行和 LSF 调度。
