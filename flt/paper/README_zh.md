# FLT 论文输出 · 不用协变量 GWAS

**Shared genetic influences on educational attainment and preference for unsweetened coffee and tea**

基于 jielab/scripts 的 77d2e00807bdad3ba7766772eee46f34aea31132。本包包含完整 flt/ 目录和最新版论文分析代码。直接替换 scripts/flt/ 即可。保留 scripts/0f/、scripts/diet/ 和已安装的运行环境。flt.sh 保持原样。

## 直接复核已经完成的一次运行

本包的 flt.sh 与上一版完全一致。只需读取已经生成的 paper/main/Source_Data.zip。若同目录有 FLT_manifest.json 和 Supplementary_Tables.xlsx，程序还会检查输入文件的散列与工作簿中的 D33。无需 R、联网、LSF 或重新运行任何 GWAS。使用已有的 publication-python 环境，依赖 numpy、scipy、pandas、matplotlib 和 openpyxl。

将完整包放在 HPC 的个人主目录。可以先在独立目录测试，不必改动现有 scripts/flt。

    review_dir=$(mktemp -d "$HOME/flt_review.XXXXXX") &&
    tar -xzf "$HOME/FLT_full_D33_20261223.tar.gz" -C "$review_dir" &&
    cd "$review_dir/flt" &&
    ./flt.paper.sh highlights --dir-output /work/sph-huangj/analysis/flt

结果写到 /work/sph-huangj/analysis/flt/paper/review。已有 paper/main 不变。每次只替换 review 中同名的受管文件。也可从任意本地副本读取文件，运行 ./flt.paper.sh highlights --source /path/to/Source_Data.zip --out /path/to/review 即可。

- FLT_D33_Graphical_Abstract.pdf 和 PNG 为四联图。A 展示不同加糖方式下的方向，B 展示个体评分差值 GWAS 的遗传相关，C 比较四个单项 GWAS 构建的差与和，D 比较与 Cog 和 NonCog 的遗传相关。
- D33_recalculated.csv 和 D33_verification.json 是全部 24 项独立复算和一致性记录，D01_beverages.csv 列出面板 A 数据。
- D35_cross_drink_exploratory.csv 报告两项事后配对检验。P 值按 2 项、26 项两种范围分别做 Holm 校正。原 D33 的 3 项和 24 项校正保留不变。95% 区间未做多重校正。所有比较均用完整抽样协方差。
- D36_documented_sugar.csv 汇总 D06 中四组饮用者至少一次报告加糖的人数和比例，按人数合并两种学历分层，排除评分相同者。用量缺失不能认作零，故结果是下限。D06 不完整时不生成 D36，并在复核记录中说明。

## 将来自动生成全部论文结果

确认需要替换代码时用完整 flt 目录，保留同级 0f 和 diet。保留 /work/sph-huangj/analysis/flt/main/ 里的完成回执和所有输入。第一组命令先解压检查，通过后才备份原脚本并换入新目录。目录名如有本地改动请先对照备份。不要在旧任务运行期间替换代码。

    cd /work/sph-huangj/scripts &&
    stage=$(mktemp -d "$PWD/.flt_stage.XXXXXX") &&
    tar -xzf "$HOME/FLT_full_D33_20261223.tar.gz" -C "$stage" &&
    test -x "$stage/flt/flt.paper.sh" &&
    previous="flt_backup_$(date +%Y%m%d_%H%M%S)" &&
    test ! -e "$previous" &&
    mv flt "$previous" &&
    { mv "$stage/flt" flt || mv "$previous" flt; }

如需从已有分析完整发布论文输出，使用原命令即可。

    cd /work/sph-huangj/scripts/flt
    ./flt.paper.sh run --adjustments none --joint-gwas required

三套模型均通过时，run 直接从当次生成的协方差和汇总表计算 D35 和 D36，自动写入 Source_Data.zip，并生成同一版四联图，命名为 FLT_Graphical_Abstract.pdf 和 PNG。run 不读取已发表的图或旧版 paper 输出。补充工作簿继续保留原有精简结构，D35 和 D36 留在源数据包。若希望单独查看结果，再执行 highlights。仅有缺失模型时，auto 模式保留基础图并写明状态。required 模式遇到缺失输入会报错。

更新后的 run、review 和 tables 默认采用 --adjustments none。这一选项固定为 none。脚本复用已完成的原始遗传相关、Cog 和 NonCog、单变量 MR、EA2 及 MRlap。对旧主目录的完整性校验会检查完成回执中的文件散列，不把历史条件模型的结果用于新计算。不要删除旧收入结果，否则旧回执的校验会失败。

默认输出是 /work/sph-huangj/analysis/flt/paper/main/ 中的 Table1.xlsx、Supplementary_Tables.xlsx、Source_Data.zip、flt_sweet_edu.tar.gz、FLT_Graphical_Abstract.pdf、FLT_Graphical_Abstract.png 和 FLT_manifest.json。仅替换这些受管文件，上一版转存至 paper/previous/。旧稿与旧图可能仍在同一目录，按清单识别本次输出。作业日志在 paper/jobs/。提交后等作业成功再看清单。确认 analysis_status 中 gwas_adjustments 是空数组，mvmr_used 为 false。

```bash
cd /work/sph-huangj/analysis/flt/paper/main
unzip -p Source_Data.zip status.json
```

## 原始结果和新增分析

教育、咖啡和茶的双变量遗传相关原本就没有以家庭收入或体力活动 GWAS 为条件。原版的多变量 MR 和收入偏遗传相关是另外的分析。本版不读取它们的效应估计，不运行以收入为条件的五性状模型。样本重叠的 MRlap 敏感性结果保留在 D20。MRlap 与遗传相关不在同一效应尺度。

本版从 main/sweet/edu/genetics 中的 ldsc_sampling.rds、education/ldsc_sampling.rds 和 preparation_items/{S,V}.csv 读取已有联合模型，分别计算两种无糖偏好之间的直接遗传相关、共同偏好的 NonCog 与 Cog 之差、以及相对偏好与总体喜好两种关联之差。它们都是边际相关或其对比。计算前复核原估计值和标准误。不使用外部协变量 GWAS，不另跑全基因组 LD score 回归。读取 RDS 需要原有的 HPC R 环境。

--joint-gwas auto 在完整模型存在时计算，缺失时记录 unavailable。--joint-gwas required 要求三组输入齐全。--joint-gwas off 仅导出已有的核心估计及其配对汇总。验证失败或输入损坏时会停止并保留旧结果。未运行的 D33 项目不能解读成阴性结果。

论文中的 D02 只展示按年龄、性别和中心校正的观测模型，原始样本仍由上游共同完整病例定义。选用 --exact-ratings required 时，另外从原始记录对有共同评分组合的参与者估计行为补充结果，基础协变量同为年龄、性别和中心。默认关闭。原队列中的其他回归模型和研究项目保留，不会因这次调整而被重拟合。自动生成的 sweet 压缩包采用指定列表，仅包括本文有关的汇总数据。完整的原始结果仍在 main/ 下。以往已查看的探索性条件分析应在研究记录中保留，并在投稿时透明披露。

## 如需全流程从零重跑

这一步对当前教育文章不是必需的。只有希望未来全流程连两个协变量 GWAS 都不再纳入时才需要。上游原版命令省略 --adjustments none 时仍使用原有默认值。请在独立目录运行以保护既有结果，不要同时传 --gwas-cov。不要用 resume 改动已冻结的分析设计。

```bash
cd /work/sph-huangj/scripts/flt
OUT=/work/sph-huangj/analysis/flt_no_cov
./flt.sh run --gwas-Y anxiety,bald0,bmi,edu,mdd --adjustments none --dir-output "$OUT" --submit hpc --queue 38 --cores 20
```

等分析作业成功完成后，从同一个根目录导出。

```bash
cd /work/sph-huangj/scripts/flt
./flt.paper.sh run --adjustments none --dir-output /work/sph-huangj/analysis/flt_no_cov --submit hpc --queue 38 --cores 4
```

已有的 --adjustments none 选用只有表头的 config/no-adjustments.tsv。调度计划仍有 mvmr 步骤，它在没有协变量时写空结果。原筛查代码的 clinical_selected 要求多变量 MR 通过，关闭后这条临床筛选路径不再产生阳性结果。依赖该规则的其他结局的配对数量会改变。两项饮料偏好由 sweet_planned 单独指定。上述选项只针对协变量 GWAS，不改变原队列回归中实际测得的变量。旧 each、nhb 和 pooled 流程沿用旧规则，不用于此次导出。

## 本地验证

运行 python3 paper/test_focus.py 检查合成协方差、配对标准误、原估计复算、可选评分模型和 LSF 依赖。实际上传的源数据已用于 highlights 验证。完整 run 在本地汇总数据测试目录中验证。没有在远端提交作业，也未重新拟合上游 GWAS。复核命令仅适用于包含三套成功联合模型的无额外 GWAS 调整版本。
