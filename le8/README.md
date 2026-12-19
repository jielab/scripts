# 从相同总分出发，检验 LE8 组合和遗传风险

## 运行

把本目录放在 `/work/sph-huangj/scripts/le8`。建议先将旧代码目录改名保留，避免新旧脚本混放。无需删除旧分析结果。默认复用相邻的 `0f` 和已安装的 Python、R 环境，不改共享代码。旧版 C4 中的分组、分子解释和组间对照在 `f/c4_connect.py` 重新实现，旧的实测组学风险模型不再调用。

```bash
cd /work/sph-huangj/scripts/le8
./le8.sh run
```

默认每个疾病 1 个 LSF 作业，每个作业 20 核，两种组学在同一作业内顺序处理。识别本地环境时顺序运行。待作业完成，运行下列命令合并结果。

```bash
./le8.paper.sh run
```

默认先做预测。只有调优集胜出模型的未舍入 AUC 严格大于 0.80，才启动组学解释。若希望第一轮就对六个疾病都检验解释能力，把第一条分析命令改成 `./le8.sh run --explain always`。这会保留每个疾病的过关标志。选择 `--explain off` 可只跑第一阶段。不要以测试集表现决定是否更换种子或再次选择模型。

| 常用设置 | 用法 |
|---|---|
| 查看提交计划，不读大文件 | `./le8.sh run --plan-only` |
| 仅做 CAD，仍使用六个 PGS | `./le8.sh run --Y cvd_cad --pgs cvd_afib,cvd_cad,cvd_hfail,cvd_pad,mi,stroke --explain always` |
| 只合并 CAD | `./le8.paper.sh run --Y cvd_cad` |
| 独立敏感性分析 | `--analysis-root /work/sph-huangj/analysis/le8_sensitivity`，汇总时使用同一路径 |
| 并行与资源 | `--cores 20 --queue 33` 或 `--submit local` |
| 组学设置 | `--biom prot,met --budget 50 --modules 6` |
| 其他选项 | `./le8.sh -h` |

默认结局为 cvd_afib、cvd_cad、cvd_hfail、cvd_pad、mi、stroke。`--Y` 决定本次结局及默认遗传评分列表，`--pgs` 可另指定包含目标疾病在内的更大集合。PGS 不加后缀，代码自动读取 `[Y].pgs`。

## 首先查看哪些结果

每个结局输出到 `analysis/le8/main/<Y>/`，合并表放在 `analysis/le8/paper/distal/`。汇总脚本检查字段、代码版本与主要参数是否一致。已完成的同版本目录重跑时存入 `previous/`，未完成的计算不会替换上一版。若遇已有非本程序管理的同名目录，另选输出根目录。LSF 日志位于 `jobs/`。

| 文件 | 判读 |
|---|---|
| `overview.csv`、`primary.csv` | 查看入选模型、调优与测试标记、历史变量对照、等权加全部 PGS、同信息量对照与纯组分模型。overview 只在汇总后产生 |
| `cohort.csv`、`partitions.csv`、`missing.csv`、`pgs_audit.csv` | 逐层排除人数、各组事件和删失、变量缺失、PGS 有效性 |
| `clinical_test.csv`、`clinical_contrasts.csv` | 测试 AUC 与区间、成对 ΔAUC 与区间、校准截距及斜率、Brier 分数。`lower_reaches_005` 表示区间下限也达门槛 |
| `weights.csv`、`development.csv`、`selection.json` | 训练集学习的非负权重、候选模型、锁定选择与校准状态。未收敛或斜率非正的校准回退到原概率 |
| `within_score_auc.csv` | 仅比较总分相同的异家系病例和对照。第二行还限定同性别、同 5 岁年龄段和同目标 PGS 档。每个可比对按 IPCW 加权 |
| `equal_score_matched.csv`、`equal_score_strata.csv` | 同分人群零分项与实际风险。前者按可比层两组人数的较小值加权，后者按 0、1、≥2 个零分项分层 |
| `interaction_tests.csv`、`interaction_joint.csv` | 单个乘积项及成组检验，开发与验证分别估计。汇总单项表附跨疾病验证 q 值 |
| `interaction_absolute.csv`、`health_pgs_grid.csv` | 四格绝对风险差的差和遗传风险 × 健康分档的 3×3 表，包括真实观察风险及两种预测风险。稀疏格不作推断 |
| `status.csv` | 事件不足、未过门槛、缺平台数据、可重复标志物不足等状态。缺失或跳过不能计作零效应。若 risk_complete_platform_error 出现，主风险结果仍可用，查看作业错误日志并修复相应平台输入 |

**判定规则**  所有 AUC、ΔAUC 和相关区间在 CSV 中均显示两位小数。0.80 与 0.05 是本项目预设的目标。用未舍入值判断 AUC > 0.80、增益 ≥ 0.05 和下降 ≤ −0.05。`0.049` 显示为 `0.05` 时，过关标志仍为 False。小差异只保留以便审计。旧报告中的 0.7425 和 0.7552 不会写进基线或用于选模。

## 第一阶段如何区分评分规则与新增信息

1. 从 `DIR_YGB/Rdata/all.rds` 读取基线变量和日期，默认根目录为 `/work/sph-huangj/phe/ygb`。基线当天或更早有 ICD-10 或已定年 REF 记录者排除，避免既往 REF 阳性者因较晚住院而进入新发病例。剔除时间未解、无效随访与仅 REF 阳性对照。随访事件按 ICD 日期分类。死亡、失访及行政终点中最早的日期用于删失，默认截止日期来自共享表型脚本，独立运行回退到 2023-04-01。该定义估计删失假设下的风险，不能直接解释为死亡竞争风险累积发生率。
2. 默认 White 分层，`--all-ancestries` 可解除。要求八项积分、全部选中 PGS、年龄、性别、TDI、可用的 PC1–10 完整，至少需要 PC1–2。按 KING 完整连通图把家系固定分为训练 60%、调优 10%、校准 10%、测试 20%。默认读取 `rap/raw/ygb_kinship_groups.tsv` 或由 `rap/raw/ygb_rel.dat` 重建。也可传 `--groups`，表头为 eid 和 group。禁止用随机个体拆分替代缺失家系。
3. 训练集估计删失生存函数。在给定时限前发病者取事件前逆概率权重，时限后仍受观察者取时限逆概率权重，时限内删失者对分类损失权重为零。训练至少 40 个病例、40 个对照，其他各组分别至少 10 个。主 AUC 为固定时限的累积病例与动态对照 AUC。500 次同一家系成对抽样的区间以已拟合模型为条件。
4. `pure_*` 模型只使用等权分、组分及遗传评分的相应子集，排除年龄、性别等背景变量。`clinical` 使用年龄、性别、TDI、遗传主成分和年龄非线性项。`pgs_only` 在该背景上加全部疾病 PGS。`equal`、`equal_own_pgs`、`equal_all_pgs` 依次拆解新增单病及跨病遗传信息。`clinical_measured_raw` 采用早期基本变量、八项积分、BMI、收缩压、HbA1c 和 non-HDL 的变量对照，新人群与新估计方法下需重新计算。
5. 令缺损 d = 1 − 积分/100。比较等权均值、非负且和为一的疾病特异性权重、自由权重、最大缺损、任一或至少两项零分使总健康分清零、每个零分扣 20 分及其他 ≤20 分项扣 5 分的重罚模型。清零是对综合健康分的编码，风险概率仍由模型估计。并行比较分段线性函数、含交互的岭惩罚 logistic 模型和深度 1、3、5 的直方图梯度提升树。原始连续组分扩展另有深度 4 的树及同输入对照，避免把额外测量信息归给权重。树使用 scikit-learn。
6. 仅在调优集按 AUC 选择预列组分模型，另用校准集进行 logistic 重校准。测试集只做冻结模型的比较。`matched_control` 按入选模型所用的酒精信息、PGS 与原始组分匹配。`both_targets_vs_matched` 要求测试 AUC 和同信息量增益均达标。另对照旧临床变量集。若 PGS 来源未核实，所有结果仅作探索。

## 交互和解释

八项缺损的 28 个交互、8×6 个组分与遗传交互、15 个遗传评分间交互，以及睡眠与当前饮酒、既往饮酒、可用剂量的交互逐项检验。以非线性主效应作为零模型，对乘积项进行加权投影，用家系聚类稳健方差做得分检验。β 为一步估计。训练和测试分别进行 BH 校正，方向一致且两侧均通过者才标记复现。联合检验还逐个评估各 PGS 与八项指标的交互。绝对尺度报告 R11 − R10 − R01 + R00。既往饮酒者从当前与从不饮酒的四格对照中移出。分组风险是描述性观察结果，不能据此建议吸烟或饮酒。

在 `prot/` 和 `met/` 各自独立进行组学解释。实测分子数据只作发现、拟合分子映射的目标和验证读数。测试时疾病概率只能由基线远端变量及其函数产生。

- 训练人群中前 30% 全队列份额用于分子发现，再分为两半，筛选时每个家系取一人。基线协变量残差化后筛选单项，组合另控制非线性主效应。两半方向一致，以较大 P 值对全部 pillar × 标志物做 BH 校正，q < 0.05 才进入监督池。
- YS 按最强 pillar 分组轮流选取，以多维有符号相关谱聚类。NS 仅按组学主成分共同度选取和聚类。YS_blind 在与 YS 相同的分子清单上做无监督聚类。YSP 从完整监督池外取样，未入选的合格 YS 候选不进入 YSP。hybrid 在固定预算下以约 20% 的池外标志物替换。允许时加入 LE8_main、LE8_pairs 和 PGS_only，分别限定健康单项、单项加健康组合、遗传单项。每个可比面板的分子数和模块数均相同，无法凑齐时跳过。每组第一主成分的载荷仅在发现集估计。
- `pillar_edges.csv`、`marker_pool.csv`、`module_members.csv` 给出关联、成员、载荷与方向。`exposure_profiles.csv` 和 `matched_profiles.csv` 将基线组合与分子模块对应，包含体力活动满分且吸烟和 BMI ≥50 且睡眠 8 小时的严格示例。缺乏共同支持时标记不足。体力活动满分不代表竞技运动员身份。
- `pillar_recovery.csv` 和 `paired_recovery.csv` 评估测试集模块重建单项、PGS 和组合作用的 R² 及成对差异，允许负 R²。区间以家系为单位做影响函数近似。`proxy_fidelity.csv` 从相反方向评估远端信息推算分子模块的精度。
- 发现集训练 ExtraTrees 映射到模块，另 30% 全队列份额用于训练辅助风险模型。辅助模型使用共同临床背景、等权 LE8、PGS、可用饮酒变量与推算的模块，不读实测组学。`inferred_proxy_contrasts.csv` 对照 NS、共同背景和第一阶段冻结模型，最后一项的训练样本量与算法不同。`proxy_verdict.csv` 分别给出 ΔAUC ≥0.05，以及八个健康单项平均 ΔR² 区间下限 >0 且平台内 q <0.05 的判定。两者同时满足才标记 both_criteria。该解释标准是本版的操作定义。侧重 YS 对 NS、YS 对 YS_blind 和 LE8_pairs 对 LE8_main。
- `group_paths.csv` 及 `module_risk_residual.csv` 连接远端 pillar、分子模块及未解释风险。输出验证集的偏相关式对齐程度、模块残差与结局残差的加权协方差及描述性乘积。同一时间测量的暴露与组学不足以识别因果中介比例。推算代理是原输入的函数，其潜在收益来自学习结构，不能视为获得新的独立生物测量。

## 输入与验证

默认重建首次访视的 BMI、血压、血糖和血脂评分。原始用药表优先取 `rap/vip.tab.gz` 的 p6153/p6177 首访字段，也可设 `LE8_BASELINE_MED_FILE`。已有八项基线得分经核实后可指定 `--scores stored`。优先 `prot.raw.rds`、`met.raw.rds`，回退到 `prot.rds`、`met.rds` 时在 design.json 标记可能存在上游填补。蛋白 NPX 可为负，代谢物负值视为缺失。每人至少 70% 有效，发现集每个标志物至少 80% 有效。RDS 需 R、data.table 和读取压缩表时的 R.utils。可指定 `LE8_PYTHON`。测试 TSV 的列结构见 `tests/smoke.py`。

只有核实所有 PGS 的训练来源后才使用 `--pgs-provenance external` 或 `out_of_fold`。已知入样用 `in_sample`，默认 `unknown`。如果外部 GWAS 包含测试对象，当前家系拆分不能修复既有的权重泄漏。跨疾病 PGS 尤其要核实 CAD 与 MI 的病例定义和样本重叠。

```bash
python3 tests/smoke.py
Rscript tests/baseline.R
```

Python 测试在临时目录内生成虚构数据，覆盖六病、两平台、家系隔离、门槛、稀疏事件和删除组学后的预测一致性。R 测试用于当地核验首访处理与二进制导出。测试数据、个体预测、参考资料均不随代码发布。
