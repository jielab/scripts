# FLT 从头运行 · 2026-12-18

基于 [jielab/scripts 的 flt 目录](https://github.com/jielab/scripts/tree/f3d5d39f1228ea520b8b7fcec361c406e7e4ce60/flt)。压缩包包含完整 `flt/` 和测试。保留同一仓库现有的 `0f/`、`diet/`、`gwas/`、已安装的软件、LD 面板和上游表型文件。

## 更新代码

新版将分析结果和报告直接写到 `main/`。每次正式 run（含单模块）都会替换本项目管理的 main 和 tmp 内容，保留 cache 中通过校验的缓存。检查输入和预览计划不会重置分析。恢复中断的作业请用 resume。旧版目录没有管理标记，请使用专用的空输出目录。

将 tar.gz 放入 `/work/sph-huangj/scripts/`，执行以下命令备份并替换原代码。Linux 推荐使用 tar.gz 保留执行权限。

```bash
cd /work/sph-huangj/scripts
tar -tzf flt_clean_20261218.tar.gz >/dev/null &&
mv flt "flt_backup_$(date +%Y%m%d_%H%M%S)" &&
tar -xzf flt_clean_20261218.tar.gz
```

## 运行

登录节点提交。第一条命令完成预检并提交 7 个分析作业，主要计算作业默认各使用 20 核。第二条另提交 1 个论文作业，依赖本轮 `flt-finish` 成功结束，生成各结局报告和 edu 稿件。

```bash
cd /work/sph-huangj/scripts/flt
./flt.sh run --gwas-Y anxiety,bald0,bmi,edu,mdd &&
./flt.paper.sh each,nhb --paper-Y edu
```

如果只想检查输入和软件，不提交作业，可单独运行下列命令。

```bash
./flt.sh run --gwas-Y anxiety,bald0,bmi,edu,mdd --check-inputs
```

现有环境通过预检后无需重新安装。不用旧版提交计划。只有重试本版同一轮失败任务时才用 `./flt.sh resume`。

## 固定的参考目录

以下路径相对于 `/work/sph-huangj/`。两个目录各有固定用途，主流程只读源文件，查不到所需文件时会报告路径。

| 目录 | 读取的输入 |
|---|---|
| `files/flt/` | `gwas-catalog.tsv`、`ea2.xlsx`、`curated.gmt`、`ontology.gmt`、`gencode.gtf.gz` |
| `files/flt/ygb_tracts27/` | 3 个 NIfTI 文件用于 MRI 解剖图 |
| `files/eqtl/` | `cis-eQTL-FDR0.05.gz`，使用 SNP、Gene 和 FDR 列，筛选 FDR ≤ 0.05 |
| `files/eqtl/cis-eQTL-brain/` | BrainMeta 的 chr1 至 chr22，各需 .besd、.epi、.esi |
| `files/eqtl/cis-eQTL-SMR/` | eQTLGen 20191212 发布版的 .besd、.epi、.esi |
| `files/eqtl/gtex/gtex_v8_whole_blood/Whole_Blood/` | Whole_Blood 的 .besd、.epi、.esi |
| `files/eqtl/gtex/` | GTEx v8 的 gene_tpm.gct、lookup_table.txt、sample-attributes.tsv |
| `files/eqtl/gtex/GTEx_Analysis_v8_eQTL/` | 下列 5 份显著配对表 |

在 `files/eqtl/cis-eQTL-SMR/` 中仅需已解压的三个文件，共同前缀为 `cis-eQTLs-full_eQTLGen_AF_incl_nr_formatted_20191212.new.txt_besd-dense`。程序直接读取原文件，不依赖对应的压缩副本，也不另外解压。此规则仅适用于这个子目录。请保留上一级的 `cis-eQTL-FDR0.05.gz` 和 GTEx 目录中的压缩文件。

保留共享 GTEx 目录的全部内容。程序仅按名称打开以下 5 个文件，其余文件可留给其他项目。

- `Whole_Blood.v8.signif_variant_gene_pairs.txt.gz`
- `Brain_Cortex.v8.signif_variant_gene_pairs.txt.gz`
- `Brain_Cerebellum.v8.signif_variant_gene_pairs.txt.gz`
- `Brain_Cerebellar_Hemisphere.v8.signif_variant_gene_pairs.txt.gz`
- `Esophagus_Muscularis.v8.signif_variant_gene_pairs.txt.gz`

## GWAS Catalog 与 PheWAS

完整分析读取 `/work/sph-huangj/files/flt/gwas-catalog.tsv`。预检核对制表符、必需字段和首条数据列数。每轮准备阶段从该 TSV 新建一次 SQLite 索引，放在当轮的 `tmp/references/`。SQLite 由 Python 标准库提供，无需准备索引文件。旧压缩包和其他项目的结果不会作为输入。

对 PLACO 筛选后通过 LD 筛选的 lead SNP，按 rsID 查询 SNPS 与 SNP_ID_CURRENT，保留 P < 1×10⁻⁵ 的关联，排除明确标记为交互的记录。同一行在两个字段中匹配同一个 rsID 只计一次。结果保留研究编号、PMID、表型和原始样本量说明。每对结果在 `followup/<结局>/<食物>/03phewas/`，含关联明细、分类汇总和查询覆盖表。PheWAS 仅使用当前本地 GWAS Catalog，不调用 OpenGWAS 或 GWAS Atlas，也不读取其旧缓存。零命中仅代表这一版 Catalog 在指定条件下没有匹配。

## 教育成分和其他输入

Y 目录默认为 `data/gwas/main/common/`。在包含 `edu` 的完整分析中，教育模块自动读取 `eduYcog/gwas/eduYcog.gz`（Cog）和 `eduNcog/gwas/eduNcog.gz`（NonCog）。无需把它们另加到 `--gwas-Y`。预检检查各自的样本量和变异字段。有 `.gz.grch` 时验证为 GRCh38，缺少该文件时记录为用户声明的 GRCh38。

其他依赖沿用现有的 `data/gwas/flt/common/`、`data/gwas/covs/common/`、`phe/ygb/` 下的新版 ICD-44 及相应表型、`files/diet/` 中的 FLT 和 MRI 字典、PLINK EUR、LDSC HM3 和软件环境。HDL 按面板可用性运行。SingleBrain OPC、星形胶质细胞和 GTEx Cortex 全量 nominal 数据是额外的可选分析。缺少 SingleBrain 时，补图 S7c 标注数据不可用。AlphaGenome 在线调用默认关闭。

分析结果在 `analysis/flt/main/`。其中 `design/reference-inputs.json` 记录原始参考文件路径、SHA256 和 Catalog 索引统计。`design/education-components.json` 与 `design/gwas-inputs.tsv` 记录 GWAS 来源。论文输出在 `analysis/flt/paper/each/` 和 `analysis/flt/paper/nhb/edu/`。

### FLT R runtime on HPC

Run `bash f/r_runtime.sh --vanilla -e 'print(R.version.string); print(Sys.which(c("R","Rscript"))); print(.libPaths())'` from the FLT directory.
The workflow, SMR preparation, sweet analyses and Catalog test share this launcher.
HPC uses the fixed R and Rscript in 0f/0os.sh. The FLT library takes precedence. --rscript and --r-bin are local overrides only.
