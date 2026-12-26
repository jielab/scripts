# BRiCS 权重生成与下游分析

本目录基于 jielab/scripts 的 [32bbc858](https://github.com/jielab/scripts/tree/32bbc8581be7dc0aebcd0325fc09c5ee6d70533e/brics) 整理。将整个 `brics/` 替换到现有的 `scripts/` 目录下，与同一仓库的 `0f/` 并列。保留现有 brics 环境和 LD 参考。整个推断过程不联网。

## 1. 生成权重

在能看到正式 GWAS 文件和 LD 参考的登录节点运行。第一条命令只写计划，正式运行可直接使用第二条。已通过校验的相同结果会复用。

```bash
cd /work/sph-huangj/scripts/brics
traits=ad,anxiety,cad,dementia,edu,height,ldl,mdd,sleep,stroke_i,t2dm

./2.csx.sh run --traits "$traits" --submit hpc --queue 38 --plan-only
./2.csx.sh run --traits "$traits" --submit hpc --queue 38
```

每个新表型按 prepare、22 个独立染色体任务和最终合并任务依次执行。默认提交后即返回。命令尾部加 `--wait TRUE` 可以等待完成。若暂时缺少需要手动下载的 GWAS，请在 `--traits` 中只列已完成格式化的表型。省略该参数会扫描输入目录下的所有可识别表型，不限于这 11 个。

默认根目录为 `/work/sph-huangj/data/gwas/main/common`。使用 `--dir-gwas` 更改输入根目录时，输出默认跟随。可用 `--dir-weights` 单独指定输出根目录。相对路径相对于 `DIR_WORK`。

| 文件 | 用途 |
|---|---|
| `height/gwas/height.EUR.gz` | 按表型归类的输入 |
| `height.EUR/gwas/height.EUR.gz` | format.sh 以完整名称创建目录时的输入 |
| `height.EUR.gz` | 平铺输入，主要用于自定义目录 |
| `height/pgs/height.EUR.gz` | 可独立复制的全基因组评分权重 |
| `height/pgs/height.weights.tsv` | 输入文件、研究标签、LD 参考、样本量及取值规则、模型、phi 和 SNP 数 |
| `height/pgs/brics/manifest.tsv` | 下游 BRiCS 需要的分染色体模型清单 |
| `height/pgs/.runs/` | 按输入和参数隔离的计算结果，包含当前权重所指向的版本 |
| `.brics/jobs/` 与 `.brics/logs/` | 任务计划及 LSF 日志 |

同一输入存在多个不同副本时，程序会报出所有候选路径。不要将不同研究的分层 GWAS 混放在同一组。例如，Aragam 与 MVP 的 CAD 结果应各用一个根目录。程序保留 format.sh 已生成的 `<trait>.pgs.gz` 和其他文件。更换模型时，程序只更新自己管理的权重。请保留 `pgs/` 内的隐藏目录以及 `brics` 链接，方便下游分析及断点续跑。单独做 PLINK 评分只需复制目标 gzip 文件。

## 2. 自动选择规则

- 至少有两个不同 LD 面板对应的祖源文件时，PRS-CSx 只读取这些分层文件。无后缀文件、MULTI、ALL、DIV、META 不作为额外祖源。原有固定 phi 和 auto 结果均保留。主导出文件使用 `benchmark.input_phi`，默认 0.01，与 Disco 的预设输入一致。
- 其余情形只对无后缀的 `<trait>.gz` 运行 PRS-CS-auto。即使另有一个 `<trait>.EUR.gz`，也只读无后缀文件。缺少无后缀输入时明确报错。可用 `--method cs` 或 `--method csx` 强制选择。
- 单一输入的默认 LD 面板为 EUR，故 AD 的主版输出 `ad/pgs/ad.EUR.gz`。此后缀标注使用的 LD 参考。若无后缀文件本身为多祖源合并结果，后缀不能证明研究样本属于单一祖源。使用前核对原研究与 LD 参考是否匹配，可通过 `single_gwas.population_by_trait` 修改。
- 原生面板包括 EUR、AFR、EAS、SAS、AMR。配置中 HIS 借用 AMR LD，AFA 借用 AFR LD。输出保留原标签，这种近似不代表两个人群等同。同一 LD 面板若同时有 HIS 和 AMR 或 AFA 和 AFR 两个来源，程序会停止，避免重复纳入。
- 默认检查所选各面板的 LD 和 PVAR。若只有原来的四套参考，使用 `--panels EUR,AFR,EAS,SAS` 明确限制联合推断。限制会改变参与联合估计的数据，故即使输出同名也可能得到不同权重。

## 3. 输入数据与样本量

使用 format.sh 输出的完整 GWAS。SNP 应含能与 HM3 参考匹配的 rsID，EA/NEA 表示效应和另一等位基因。保留 BETA、SE、P 和 N。只有坐标形式的 SNP 时先用 format.sh 的 `--rsid TRUE` 做映射。只有显著位点、COJO 或 thin 子集的文件不适合作为全基因组输入。

样本量优先使用配置的 `inference.n_gwas`，其次为有效 N 列、病例和对照人数推导的有效 N，最后才是文件中按原定义提供的 N。取参考 HM3 位点的中位数，传给采样程序时四舍五入为整数。N 为总样本量时不会自动变成有效样本量。病例对照研究请核实 N 定义。若原文件在格式化后丢失有效样本量，在 YAML 的原有 inference 段内配置 `n_gwas`，单文件使用 SINGLE，分祖源文件按 EUR、AFR、EAS 等标签分别给出经核实的数值。不要把整篇论文的总 N 填给每个祖源。

权重使用 GRCh38 目标 PVAR 的 ALT 作为 A1，保留 REF_BP37 与 BP38。默认使用原有 `data/gen/ygb/38/imp.LIFT`，该目录不存在且有 `38/imp` 时使用后者。两版并存时如需选择自行插补版，推断和下游均明确传入 `--genotype-dir /work/sph-huangj/data/gen/ygb/38/imp`。推断不读取目标表型或个体基因型剂量。

## 4. 使用权重

主文件采用制表符分隔，带一个表头。第 1 列 SNP 是参考 rsID，第 2 列 A1 是效应等位基因，第 4 列 BETA 是每个效应等位基因的权重，第 11 列为实际目标 TARGET_ID。下例演示对一个目标染色体使用全基因组权重。若 PVAR 使用标准 rsID，也可按需改用列号 1、2、4。

```bash
G=/work/sph-huangj/data/gen/ygb/38/imp
W=/work/sph-huangj/data/gwas/main/common/height/pgs/height.EUR.gz
plink2 --pfile "$G/chr1" --score "$W" 11 2 4 header-read cols=+scoresums --out height.EUR.chr1
```

该例假定 PVAR 未压缩，若为 `.pvar.zst` 在前缀后加 `vzs`。跨染色体累加 BETA_SUM。进行正式比较时还需保持缺失剂量填补、等位基因及样本口径一致。

## 5. Disco、BRiCS 与论文流程

生成权重不需要运行下游命令。至少两个面板即可进行 CSx 全基因组评分和拟合。原有 Disco、四通道分块分析固定取 EUR、AFR、EAS、SAS。第五面板参与五祖源推断时会影响联合后验及 META，Disco 仍只取四个指定的通道。复现原四祖源设计时在推断阶段使用 `--panels EUR,AFR,EAS,SAS`。

只需要多祖源 Disco 时，等权重生成后执行以下命令。

```bash
cd /work/sph-huangj/scripts/brics
./3.disco.sh run --traits height,ldl,t2dm --submit hpc --queue 38
```

普通 CSx 模式不另跑独立 CS。若需要原有的独立对照、single.stack、ABM、单来源分析及完整论文图表，建议首次运行时直接使用下面这组命令。这样只需为对应表型生成一次所需模型。独立对照采用各祖源自己的 GWAS，默认以 EUR 作为单来源基准。无后缀合并文件不进入联合模型。

```bash
cd /work/sph-huangj/scripts/brics
traits=height,ldl,t2dm
./2.csx.sh run --traits "$traits" --panels EUR,AFR,EAS,SAS --cs-controls TRUE --submit hpc --queue 38 --wait TRUE
./brics.sh run --traits "$traits" --submit hpc --queue 38 --wait TRUE
./brics.paper.sh run --traits "$traits" --submit hpc --queue 38 --wait TRUE
```

下游仍需 YGB 的真实表型、协变量、样本亲缘数据、PCA、祖源及对应的 LD 分区。推断成功本身不能验证这些资源，也不能排除发现 GWAS 与目标样本重叠。对其他表型开展下游分析前应核对 `cohort.phenotype_columns` 和 `outcome_types`。各入口支持 `-h`。
