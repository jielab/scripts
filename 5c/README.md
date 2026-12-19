# 5C 疾病间遗传证据

## 运行

目录放在 `/work/sph-huangj/scripts/5c`，使用相邻的共享 `0f/0os.sh` 识别本地或 LSF 环境。本项目仅分析疾病 GWAS 及外部参考注释，不读取参与者表型、个人遗传评分或实测组学，也不依赖另一研究项目的输出目录。

```bash
cd /work/sph-huangj/scripts/5c
./5c.sh run
```

默认分析 cvd_afib、cvd_cad、cvd_hfail、cvd_pad、mi 和 stroke，形成 15 个无向配对、30 个 MR 方向。默认共 1 个 LSF 作业，20 核，同一分配内最多 4 个 GWAS 整理进程及最多 4 个并发 LDSC 任务，不为每个配对另投作业。本地可用 `--submit local`。`./5c.sh run --plan-only` 可核对配置。`./5c.sh -h` 查看参数。

首先查看 `analysis/5c/main/status.json` 和 `analysis/5c/main/evidence.csv`。每行对应一个疾病对。forward 为第一列疾病指向第二列，reverse 为相反方向。表中并列展示证据，未构造任意加权的综合分。若要收集主要表格，可在完成后运行 `./5c.paper.sh run`，输出在 `analysis/5c/paper/`。汇总不重复拟合。失败不会覆盖上一套完整结果，成功重跑将本程序管理的上一版保留在 `previous/`。已有不属于本程序的同名输出时，用 `--analysis-root` 另设项目根目录。

## 输入约定

- 默认根目录 `/work/sph-huangj/data/gwas/brain/common`。可用 `--dir-gwas-Y` 或 `--gwas` 改写。以 CAD 为例，读取 `cvd_cad/gwas/cvd_cad.gz` 及同级辅助文件。沿用 jielab/scripts 的 GWAS 标准格式，参考代码版本 a2830c7。
- 主表需要 `SNP CHR POS EA NEA BETA SE P`。EA 对应有符号效应。建议同时提供 EAF 和 N，重新构造 LDSC 输入需要 N。请用全量汇总统计，不要提供仅保留显著点的文件。坐标版本读取 `<Y>.gz.grch` 或 `../qc/<Y>.grch`，文本应为 37 或 38。缺失时可在核实全部版本后传 `--build 38` 或 `--build 37`。不同版本或元数据冲突将中止。
- 默认 `--effect-scale unknown --overlap unknown`，此时仅作探索性结果。若各 GWAS 均已确认是 log OR，可指定 `--effect-scale logOR`。`linear` 限于标准化的连续效应。真实效应尺度混合时分批运行，不能用一个先验覆盖所有不同量纲。样本重叠可记为 `known`、`possible` 或 `none`。这些选项记录来源与假设，不对重叠样本自动校正。
- MR 和共定位按染色体、位置与等位基因协调，只分析常染色体、双等位 SNV。去掉 A/T、C/G、重复位置、6 号染色体 25–34 Mb，以及已知频率小于 0.01 或大于 0.99 的位点。允许非回文互补链和效应等位基因交换，同步转换效应及频率。协调后 EAF 差大于 0.20 的位点剔除。缺失 EAF 会明确计数。`input.csv`、`harmonization.csv` 记录输入和逐染色体检查。
- 程序将分染色体临时表写在输出盘的暂存目录。请为未压缩的精简列留出空间。完成每条染色体后清除相应暂存表。目录中保留参数、代码散列和软件版本。Python 依赖见 `requirements.txt`。可用 `FIVEC_PYTHON` 指定分析解释器，LDSC 使用单独解释器。

## 各模块回答什么问题

### C1　全基因组相关

`c1_correlate/rg.csv` 保留 rg、标准误、P、对全部计划配对校正的 BH q 值及上游提供的截距。调用官方 [LDSC](https://github.com/bulik/ldsc/wiki/Heritability-and-Genetic-Correlation)，不固定截距。优先读取不早于主 GWAS 的同目录 `<Y>.sumstats.gz`，要求 SNP、A1、A2、N、Z。若不能核实缓存来源，用 `--remunge`。重新生成时用 HM3 等位基因列表和正式 munge_sumstats.py。每对 log 和命令输出均保留。超出理论范围的估计单独标注，须结合标准误和遗传力质量审核。

| 选项 | 默认路径或语义 |
|---|---|
| `--ldsc-dir` | `$DIR_SOFTWARE/ldsc`，包含 ldsc.py 和 munge_sumstats.py |
| `--ldsc-python` | 首选现有 ldsc 环境，也可传兼容解释器的绝对路径。兼容旧 Python 2 版上游 |
| `--hm3` | `$DIR_LD/ldsc/hm3/w_hm3.snplist` |
| `--ref-ld` | `$DIR_LD/ldsc/1000G/1000G_Phase3_ldscores/LDscore.` |
| `--weights` | `$DIR_LD/ldsc/1000G/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.` |

上表的点号是文件名前缀的一部分。参考群体须与 GWAS 祖源匹配。软件、权重、签名数据不足或回归失败时，查看 `inputs.csv`、`rg.csv` 及控制台记录。此时 C2 和 C3 仍可独立执行。`--no-ldsc` 会同时关闭 SEG。rg 缺失不填零。

### C2　双向 MR

优先使用同目录 `<Y>.clumps2`，项目通常按 r² 0.01、50 Mb 生成。随后依次尝试 `.clumps`、`.jma.cojo2`、`.jma.cojo`。也可指定 `--instruments clumps2` 锁定来源。仅使用匹配的 lead ID 进行工具筛选，效应值重新取自协调后的边际汇总统计。没有 LD 筛选文件时标明缺失，不用物理距离假定独立。源文件较旧、非严格 clump 或少于三个工具的结果仅作为敏感性证据。

默认 P ≤ 5×10⁻⁸，F ≥ 10。单一工具使用 Wald 比值，多个工具采用乘性随机效应 IVW，方差膨胀因子不低于一。提供 Q 检验、最大工具权重、逐一排除、加权中位数点估计与可估计时的 MR-Egger。`c2_cause/mr.csv` 的 q 值覆盖全部计划方向，`instruments.csv` 和 `leave_one_out.csv` 便于追查工具。效应是原 GWAS 系数尺度的比值。二分类疾病遗传倾向、样本重叠、横向多效性和嵌套诊断都会影响解释。尤其 CAD 与 MI 之间，双向信号不能单独支持两病互为病因。

### C3　共享位点与可信集

任一性状达到显著的位点向两侧各延伸 500 kb 并合并重叠区域。默认要求至少 100 个协调 SNP，覆盖较密一侧的 70% 以上，且两侧局部最强 SNP 都保留。超过 3 Mb 的合并区单列为待条件分析。对每个合格区域计算 Wakefield ABF 及 H0–H4 后验。H3 在对数尺度显式求不同因果 SNP 组合的和。每性状先验为 10⁻⁴，共享先验为 10⁻⁵，敏感性分析取 10⁻⁶ 和 5×10⁻⁵。效应先验 SD 对二分类为 0.20，对标准化连续性状为 0.15，未知尺度暂按 0.20，亦可用 `--prior-sd` 指定。

`c3_coloc/loci.csv` 含所有提名区域及不可估计原因。`pairs.csv` 为配对计数。PP4 ≥ 0.50 时，`credible_sets.csv` 列出以 H4 成立为条件的 95% 共享可信集。priority 要求双方达到全基因组显著、PP4 ≥ 0.80、更保守共享先验下 PP4 ≥ 0.50，且未观察到单个性状多个已选 lead。缺少 clump 时无法排除多信号。单信号假设下的结果应优先用于提名，复杂区域需独立条件分析或多信号精细定位。共享变异不能指定因果方向。

### C4　保留接口

`c4_connect/STATUS.txt` 仅标记 placeholder，没有生成网络边、综合评分或中介结果。

### C5　细胞定位

`c5_cell/status.json` 分别报告两个分支的状态。

1. **疾病相关的细胞注释富集**。向 `./5c.sh run` 追加 `--cts 清单 --baseline-ld 基线前缀 --frq 频率前缀` 后调用 [LDSC-SEG](https://github.com/bulik/ldsc/blob/master/ldsc.py)。清单无表头，第一列细胞名称，第二列为该细胞及对照的逗号分隔 LD score 前缀。提供匹配的参考 LD、频率与注释。`seg.csv` 保留各病估计，`joint_cells.csv` 要求两病系数均为正，以两侧较大 P 值做联合检验并跨配对和细胞校正。
2. **已发表 CIGMA 的注释**。优先 `--cigma-cells`，否则在 `$DIR_ANNOT/5c/cigma/chen2026/cigma.cell_types.csv` 或注释根目录下唯一匹配的 `*/cigma/chen2026/cigma.cell_types.csv` 查找。需要 gene、cell_type、specific_variance、FDR_cell_manifest 以及多队列时的 cohort。基因坐标优先 `--genes`，表头为 gene、chr、start、end、build，按 1-based 闭区间读取。也识别共享 genes 文件夹或 `$DIR_FILES` 的 `NCBI.<build>.gene.loc`，预期第六列为基因名。将 H4 条件最强点与 50 kb 内的最近基因连接。等距离多基因保留注释但不作富集。以其他可分析区域中已映射且受检的基因为背景，优先与其他组均至少五个基因时进行单侧 Fisher 检验和 BH 校正。缺失细胞 q 值的记录只作映射。该分支复用外部方差估计，未在本队列重拟合 CIGMA，距离映射也不能证明致病基因。

## 验证边界

`python3 tests/smoke.py` 在独立临时目录生成六份模拟 GWAS，检查 15 个配对、30 个方向、链互补、效应翻转、共定位概率、基因映射、缺失工具及坐标冲突。LDSC 和 SEG 在此测试中使用只验证接口的模拟程序，真实运行路径不会调用测试程序。正式分析须检查各模块的状态、祖源、病例定义、效应单位、样本交叉和上游文件版本。
