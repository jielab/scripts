# BRiCS 批量生成权重与分析

将本包的 `brics/` 放在现有的 `/work/sph-huangj/scripts/` 下，与仓库的 `0f/` 并列。沿用现有 BRiCS 环境、GRCh38 基因型和 LD 参考。作业运行期间无需联网。本包仅更新 BRiCS，保留已有 GWAS、QC 和 PGS 文件。

## 已发布 CS / CSx 权重时

进入 `/work/sph-huangj/scripts/brics`。已有独立的 DiscoDivas 输出时，直接执行以下两条命令。在 LSF 上加 `--wait TRUE` 可确保前一步成功结束后再提交下一步。

```bash
./brics.sh run --submit hpc --queue 38 --wait TRUE &&
./brics.paper.sh run --submit hpc --queue 38 --wait TRUE
```

需要首次生成或重新生成外部对照时，在上述流程之前单独执行以下命令。

```bash
./3.disco.sh run --submit hpc --queue 38 --wait TRUE
```

[DiscoDivas](https://github.com/YunfengRuan/DiscoDivas) 是独立的第三方方法。本项目沿用仓库中的 Python 实现和 TRAIN 冻结的预处理规则，详见 [来源说明](disco/PROVENANCE.txt)。独立入口在 `3.disco/` 内准备队列、计算 CSx 分数、交叉拟合、导出预测及逐人权重。作业、日志、质量检查与状态记录同样保存在该目录。目标表型文件由队列准备程序拆分，独立目录不保存 TEST 结局。

BRiCS 和论文入口不会拟合 DiscoDivas，也不会写入 `3.disco/`。BRiCS 用主分析自己的输入重新创建队列和基线，比对版本、个体、家系、折号、开发集标签和分数重构。缺少独立结果或锚点不足时，保留可用分析，在汇总表中列明限制。发现两个已完成的队列或分数冲突时停止对应比较，避免混用。单来源表型无需外部对照。

## 1. 在登录节点运行

默认扫描 `/work/sph-huangj/data/gwas/main/common/` 中的 GWAS。省略 `--traits` 会在每次运行时重新发现表型。下面的预览会读取 GWAS 表头，核对 LD 参考和目标 PVAR，写出作业计划，不提交计算。

```bash
cd /work/sph-huangj/scripts/brics
./2.csx.sh run --submit hpc --queue 38 --plan-only
```

先检查屏幕打印的作业目录内的 `traits.tsv`，每行给出表型、方法、原标签、LD 面板、输入及输出。正式运行以下命令时，每一步成功后再提交下一步。只生成权重可单独运行第一行。

```bash
./2.csx.sh run --submit hpc --queue 38 --wait TRUE &&
./3.disco.sh run --submit hpc --queue 38 --wait TRUE &&
./brics.sh run --submit hpc --queue 38 --wait TRUE &&
./brics.paper.sh run --submit hpc --queue 38 --wait TRUE
```

每个首次计算的表型有一次准备、22 个独立染色体任务和一次合并。19 个表型首次推断共 456 个任务。省略 `--wait TRUE` 会在提交后返回。校验通过的同一版本权重会复用。推断的作业、日志、中间文件分别存放在 `analysis/brics/2.csx/{jobs,logs,tmp}/`。更改输入目录请在各入口传入同一个 `--dir-gwas`，例如 `--dir-gwas gwas/main/common` 或绝对路径。若需要将模型单独保存，在推断时指定 `--dir-weights DIR`，下游 BRiCS 和论文命令也传入该目录。

本轮论文分析使用以下 19 个表型。只分析部分表型时可在各步骤分别附加 `--traits ad,cd,cvd_cad,mdd`。

```bash
./2.csx.sh run --traits ad,asthma,bip,ca_breast,ca_prostate,cd,cvd_afib,cvd_cad,dementia,edu,gout,height,ldl,mdd,poag,ra,stroke_i,t2dm,uc
```

## 2. 根据实际输入选择模型

读取 `<id>/gwas/<id>.gz`。无后缀的单一来源默认 EUR。`.ALL`、`.META`、`.MULTI` 和 `.DIV` 文件不参与推断，单独存在的 `.ALL` 也不会创建任务。只读原始 GWAS，重跑时不将已生成的 META 计入祖源。

| 有效 GWAS 数 | 本次表型 | 默认方法 |
|---|---|---|
| 1 | ad, dementia, edu, eduNcog, eduYcog, mdd, sleep | PRS-CS-auto |
| 2 | cd, cvd_afib, gout, ra, sle, uc | PRS-CSx |
| 3 | bip, ca_breast, cvd_cad, poag | PRS-CSx |
| 4 | ca_prostate | PRS-CSx |
| 5 | asthma, height, ldl, stroke_i, t2dm | PRS-CSx |

| 相对于 common 的路径 | 内容 |
|---|---|
| `mdd/gwas/mdd.gz` → `mdd/gwas/mdd.csx.gz` | 单祖源 PRS-CS。即便有 mdd.ALL 也不增加来源 |
| `cvd_cad.AFR/gwas/cvd_cad.AFR.csx.gz`、`cvd_cad.EUR/gwas/cvd_cad.EUR.csx.gz`、`cvd_cad.HIS/gwas/cvd_cad.HIS.csx.gz` | PRS-CSx 分祖源权重 |
| `cvd_cad.ALL/gwas/cvd_cad.ALL.csx.gz` | 上述三个来源的联合 META。保留现有 cvd_cad.ALL/gwas/ 原件 |
| `<id>/gwas/<id>.csx.tsv` | 来源、样本量口径、LD、模型和位点信息 |
| `<id>/gwas/<id>.csx.raw/` | 实体目录，含 manifest.tsv、posterior.json、分染色体权重和汇总文件的硬链接。下游需保留 |

缺失的输出目录自动建立。单一来源的主文件采用 auto，联合模型的主文件采用 `benchmark.input_phi`，默认 0.01。联合模型的 auto 和固定 phi 分染色体权重也会保留。支持 EUR、AFR、EAS、SAS、AMR。HIS 使用 AMR 参考，AFA 使用 AFR 参考，输出仍用原始标签。同一表型中两个来源映射到相同 LD 面板时会报错。请核对各 GWAS 的独立性、LD 参考适配情况，以及发现与验证样本是否重叠。

使用全部来源需准备五套 LD 文件和对应的 HM3 元数据。若有意限制推断范围可指定 `--panels EUR,AFR,EAS,SAS`。该操作会排除 HIS 和 AMR，可能改变联合估计，以筛选后保留的祖源数决定模型。手动限制时请同时指定合适的表型清单。

## 3. 输入数据与样本量

使用 format.sh 输出的完整 GWAS。SNP 应含能与 HM3 参考匹配的 rsID，EA/NEA 表示效应和另一等位基因。保留 BETA、SE、P 和 N。只有坐标形式的 SNP 时先用 format.sh 的 `--rsid TRUE` 做映射。只有显著位点、COJO 或 thin 子集的文件不适合作为全基因组输入。

样本量优先使用配置的 `inference.n_gwas`，其次为有效 N 列、病例和对照人数推导的有效 N，最后才是文件中按原定义提供的 N。取参考 HM3 位点的中位数，传给采样程序时四舍五入为整数。N 为总样本量时不会自动变成有效样本量。病例对照研究请核实 N 定义。若原文件在格式化后丢失有效样本量，在 YAML 的原有 inference 段内配置 `n_gwas`，单文件使用 SINGLE，分祖源文件按 EUR、AFR、EAS 等标签分别给出经核实的数值。不要把整篇论文的总 N 填给每个祖源。

权重使用 GRCh38 目标 PVAR 的 ALT 作为 A1，保留 REF_BP37 与 BP38。默认使用原有 `data/gen/ygb/38/imp.LIFT`，该目录不存在且有 `38/imp` 时使用后者。两版并存时如需选择自行插补版，推断和下游均明确传入 `--genotype-dir /work/sph-huangj/data/gen/ygb/38/imp`。推断不读取目标表型或个体基因型剂量。

## 4. 使用权重

主文件采用制表符分隔，带一个表头。第 1 列 SNP 是参考 rsID，第 2 列 A1 是效应等位基因，第 4 列 BETA 是每个效应等位基因的权重，第 11 列为实际目标 TARGET_ID。下例演示对一个目标染色体使用全基因组权重。若 PVAR 使用标准 rsID，也可按需改用列号 1、2、4。

```bash
G=/work/sph-huangj/data/gen/ygb/38/imp
W=/work/sph-huangj/data/gwas/main/common/height.EUR/gwas/height.EUR.csx.gz
plink2 --pfile "$G/chr1" --score "$W" 11 2 4 header-read cols=+scoresums --out height.EUR.chr1
```

该例假定 PVAR 未压缩，若为 `.pvar.zst` 在前缀后加 `vzs`。跨染色体累加 BETA_SUM。进行正式比较时还需保持缺失剂量填补、等位基因及样本口径一致。

## 5. 下游模型与论文结果

DiscoDivas 由独立入口负责。多祖源分析先执行 `./3.disco.sh run --submit hpc --queue 38 --wait TRUE`。再运行 `./brics.sh run`。DiscoDivas 自动跳过单来源表型。联合模型按实际可用的 2 至 5 个祖源分数拟合。目标队列中若没有至少两个达到要求的祖源锚点，将记录原因并跳过依赖 DiscoDivas 的模型，保留可估计的 CSx 和区域模型。

目标分析依赖 YGB 表型、协变量、亲缘关系、PCA、祖源和统一 LD 分区。请核对 `config/brics.yml` 中的 `cohort.phenotype_columns`、`cohort.baseline_endpoints` 和 `outcome_types`。优先使用明确指定的表型列。缺少同名疾病列时按已配置的 YGB 基线定义读取，例如 cvd_cad 使用同名 ICD-10 终点。ca_prostate 按 DOSE 的规则只将 sex=1 的参与者纳入结局分析。edu 使用教育年限，edu.raw 保留学历编码。eduNcog、eduYcog 仍生成独立权重，没有匹配实测值时不开展队列验证。批量运行缺少对应表型时，记录跳过原因，其他表型继续执行。指定单个缺失表型时会报错，方便排查。仅生成权重不需要 YGB 结局。

PRSformer 是独立的可选比较。根据 `config/brics.yml` 设置 `prsformer.upstream_dir`，先估算空间及 GPU 需求。每个表型各有准备和训练任务。要纳入比较，请在运行 `brics.paper.sh` 前完成训练。

```bash
./4.prsformer.sh run --submit hpc --queue 38 --plan-only
./4.prsformer.sh run --submit hpc --queue 38 --wait TRUE
./brics.paper.sh check-prsformer
```

| 相对于 analysis/brics 的路径 | 内容 |
|---|---|
| `3.disco/<trait>/` | 独立 DiscoDivas 队列、模型、预测、插值、逐人权重、状态和 QC |
| `paper/synthesis/` | 本次运行的跨性状配对结果、图表、消融汇总和对照 |
| `locus_ablation/<trait>/` | 可重新生成的区域消融汇总 |
| `main/<trait>/` | 目标队列、模型、预测、完成状态 |
| `4.prsformer/` | PRSformer 缓存、模型和验证记录 |
| `paper/<trait>/` | 对应模型的图、源数据工作簿、指标和比较结果 |
| `paper/summary/status.tsv` | 历次提交的表型、完成或跳过原因、祖源、DiscoDivas 可用性 |
| `paper/summary/performance.tsv`、`contrasts.tsv` | 累计各表型指标和模型差异。新表型追加，重跑成功时替换该表型的全部记录，跳过时保留上次成功结果 |

## 6. 默认分析的范围

- 单来源 CS 路径包含分块与全局配对比较、匹配预测、边界对照和位点消融。联合 CSx 路径增加 META 分块消融。有独立 DiscoDivas 输出时另外运行区域模型、恒定权重对照、全局神经网络对照和组合模型。组合模型属于 BRiCS，输出在 `main/`。
- 对同时具有五个面板的 height、ldl、t2dm，在原始输入和版本可匹配时，另用 EUR、AFR、EAS、SAS 做四面板敏感性分析。它会在 `cache/four/` 另行计算后验权重，不改动主权重，不运行 DiscoDivas。会增加时间和磁盘占用。在 `config/brics.yml` 将 `publication.panel_control` 设为 `false` 可关闭。
- `paper/synthesis/Table1_matched.tsv` 是相同分数来源的成对主比较。连续性状报告预测 R²，二分类报告 AUROC。两侧名义 P 值与逐项 95% 区间按家系聚类。跨性状汇总只针对本次成功的表型，`paper/summary/` 则累积历次成功结果。已查看过的 TEST 按探索性内部验证解释。未设置发现样本重叠筛查或固定性状数门槛。
- 原三表型模板 `paper/BRICS/` 需要三个主分析同时有独立 CS、联合模型和相应对照。新版整合表格与图不依赖该模板。个体级文件、分数和模型需留在受控计算环境。

`config/brics.yml` 沿用 `${DIR_GEN}/ygb/38/imp.LIFT`。需要其他基因型版本时应保持与已发布权重一致，并给两个拟合入口传入同一 `--genotype-dir`。
