#!/usr/bin/env python3
"""Summarize an existing allele3 result snapshot without re-running discovery.

Only explicit table contents are summarized. Empty annotations, unmatched
windows and an incomplete GWAS report remain visible. No HERV fraction or
ancient-origin finding is inferred from missing files.
"""
from __future__ import annotations

# Four-allele mechanism simulations; these are NOT fitted human selection tests.
import argparse
import csv
import json
import math
from pathlib import Path
import numpy as np
from analysis_integrity import transactional, identity

BASES = "ACGT"


def additive_matrix(values):
    a = np.asarray(values, dtype=float)
    return (a[:, None] + a[None, :]) / 2


def builtin_scenarios():
    common = dict(initial=[.51, .49, 0, 0],
                  introductions=[dict(generation=200, base="G", frequency=.001),
                                 dict(generation=400, base="T", frequency=.001)])
    def item(name, description, **settings):
        return dict(common, name=name, description=description, **settings)
    over = np.full((4, 4), .75)
    over[0, 0], over[1, 1], over[0, 1], over[1, 0] = .9, .8, 1., 1.
    # The same antagonistic fitness table is used under hard and soft selection.
    environments = [dict(weight=.55, fitness=additive_matrix([1.2, .8, .85, .8]).tolist()),
                    dict(weight=.45, fitness=additive_matrix([.8, 1.2, .85, .8]).tolist())]
    return [
        item("neutral", "Neutral drift; no restoring force", fitness=np.ones((4, 4)).tolist()),
        item("directional", "Constant net fitness advantage", fitness=additive_matrix([1.04, 1, .97, .96]).tolist()),
        item("positive_feedback", "Common alleles receive a frequency advantage", frequency_feedback=.4),
        item("negative_feedback", "Rare alleles receive a frequency advantage", frequency_feedback=-.4),
        item("overdominance", "A/C equilibrium does not protect a less-fit G/T entrant", fitness=over.tolist()),
        item("pleiotropy_directional", "Multiple concordant effects can still produce fixation",
             trait_effects=[[.025, .015, .01], [0, 0, 0], [-.01, -.01, 0], [-.01, -.01, -.01]]),
        item("antagonism_hard", "Opposing effects with globally weighted reproductive output",
             environments=environments, environment_mode="hard"),
        item("antagonism_soft", "Same opposing effects with fixed habitat contributions",
             environments=environments, environment_mode="soft"),
    ]


def probability_vector(value, label):
    a = np.asarray(value, dtype=float)
    if a.shape != (4,) or not np.all(np.isfinite(a)) or np.any(a < 0) or not np.isclose(a.sum(), 1):
        raise ValueError(label + " must be four nonnegative probabilities summing to 1")
    return a / a.sum()


def fitness_matrix(value):
    a = np.asarray(value, dtype=float)
    if a.shape != (4, 4) or not np.all(np.isfinite(a)) or np.any(a <= 0) or not np.allclose(a, a.T):
        raise ValueError("Fitness must be a positive, finite, symmetric 4x4 genotype matrix")
    return a


def validate_scenario(raw, generations):
    s = dict(raw)
    if not s.get("name") or any(c not in "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-" for c in s["name"]):
        raise ValueError("Scenario name must be a simple unique identifier")
    s["initial_array"] = probability_vector(s.get("initial", [.51, .49, 0, 0]), "initial")
    specified = sum(k in s for k in ("fitness", "trait_effects", "environments"))
    if specified > 1:
        raise ValueError("Choose fitness, trait_effects or environments; do not combine them")
    if "trait_effects" in s:
        effects = np.asarray(s["trait_effects"], dtype=float)
        if effects.ndim != 2 or effects.shape[0] != 4 or effects.shape[1] < 1 or not np.all(np.isfinite(effects)):
            raise ValueError("trait_effects must contain four rows of finite log-fitness effects")
        # An explicit toy assumption, not a biological claim about GWAS beta values.
        s["matrices"] = [fitness_matrix(additive_matrix(np.exp(effects.sum(axis=1))))]
        s["weights"] = np.array([1.])
    elif "environments" in s:
        env = s["environments"]
        if not isinstance(env, list) or not env:
            raise ValueError("environments must be a nonempty list")
        s["matrices"] = [fitness_matrix(e["fitness"]) for e in env]
        w = np.asarray([e["weight"] for e in env], float)
        if not np.all(np.isfinite(w)) or np.any(w <= 0) or not np.isclose(w.sum(), 1):
            raise ValueError("Environment weights must be positive and sum to 1")
        s["weights"] = w / w.sum()
    else:
        s["matrices"] = [fitness_matrix(s.get("fitness", np.ones((4, 4))))]
        s["weights"] = np.array([1.])
    s["environment_mode"] = s.get("environment_mode", "hard")
    if s["environment_mode"] not in {"hard", "soft"}:
        raise ValueError("environment_mode must be hard or soft")
    feedback = float(s.get("frequency_feedback", 0))
    if not math.isfinite(feedback) or abs(feedback) > 100:
        raise ValueError("frequency_feedback must be finite in [-100,100]")
    s["frequency_feedback"] = feedback
    mutation = np.asarray(s.get("mutation", np.eye(4)), float)
    if mutation.shape != (4, 4) or not np.all(np.isfinite(mutation)) or np.any(mutation < 0) or not np.allclose(mutation.sum(axis=1), 1):
        raise ValueError("Mutation matrix rows (source->destination) must sum to 1")
    s["mutation_array"] = mutation
    pulses = {}
    for pulse in s.get("introductions", []):
        g, b, f = pulse["generation"], pulse["base"], float(pulse["frequency"])
        if not isinstance(g, int) or g < 1 or not isinstance(b, str) or len(b) != 1 or b not in BASES or not math.isfinite(f) or not 0 < f < 1:
            raise ValueError("Invalid introduction generation/base/frequency")
        if g in pulses:
            raise ValueError("At most one introduction is allowed per generation")
        pulses[g] = (BASES.index(b), f)
    s["pulses"] = pulses
    return s


def expected_after_selection(p, scenario):
    """Random mating, diploid viability selection, then explicit frequency feedback."""
    marginals = np.array([matrix @ p for matrix in scenario["matrices"]])
    means = marginals @ p
    if scenario["environment_mode"] == "soft":
        q = np.sum(scenario["weights"][:, None] * (p * marginals / means[:, None]), axis=0)
    else:
        marginal = scenario["weights"] @ marginals
        q = p * marginal / (p @ marginal)
    # This is a separate viability component with an explicit feedback sign.
    q *= np.exp(scenario["frequency_feedback"] * p)
    q /= q.sum()
    return q


def rare_invasion_ratio(p, index, scenario):
    """Local deterministic growth ratio when an allele is infinitesimally rare.

    Mutation, introduction and drift are intentionally excluded. A ratio > 1
    permits initial invasion in this toy model, not guaranteed establishment.
    """
    p = np.array(p, float)
    p[index] = 0
    if p.sum() <= 0:
        return None
    p /= p.sum()
    marginal = np.array([matrix @ p for matrix in scenario["matrices"]])
    means = marginal @ p
    if scenario["environment_mode"] == "soft":
        factors = np.sum(scenario["weights"][:, None] * marginal / means[:, None], axis=0)
    else:
        m = scenario["weights"] @ marginal
        factors = m / (p @ m)
    factors *= np.exp(scenario["frequency_feedback"] * p)
    return float(factors[index] / (p @ factors))


def simulate(scenario, generations, population_size, rng, record_every):
    p = scenario["initial_array"].copy()
    rows, pulses = [], []
    for generation in range(generations + 1):
        event = ""
        if generation:
            if generation in scenario["pulses"]:
                index, frequency = scenario["pulses"][generation]
                ratio = rare_invasion_ratio(p, index, scenario)
                p *= 1 - frequency
                p[index] += frequency
                event = "external_introduction_" + BASES[index]
                pulses.append(dict(generation=generation, base=BASES[index], introduced_fraction=frequency,
                                   rare_invasion_ratio=ratio, actual_post_pulse_frequency=float(p[index])))
            q = expected_after_selection(p, scenario) @ scenario["mutation_array"]
            q /= q.sum()
            p = rng.multinomial(2 * population_size, q) / (2 * population_size) if population_size else q
        if generation % record_every == 0 or generation == generations or event:
            rows.append(dict(generation=generation, event=event,
                             **{b: float(p[i]) for i, b in enumerate(BASES)},
                             heterozygosity=float(1 - p @ p)))
    return rows, pulses, p


def write_tsv(path, rows, fields):
    with Path(path).open("w", newline="") as f:
        writer = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "NA" if row.get(k) is None else row.get(k, "") for k in fields})


@transactional("qc/manifest.json", input_files=("config",))
def run_simulation(args):
    if args.generations < 1 or args.population_size < 0 or args.replicates < 1 or args.record_every < 1:
        raise ValueError("Invalid generations, population size, replicates or recording interval")
    if not 0 < args.persistence_frequency < .25:
        raise ValueError("persistence-frequency must be in (0,.25)")
    before = identity(args.config, full=True) if args.config else None
    raw = json.loads(Path(args.config).read_text())["scenarios"] if args.config else builtin_scenarios()
    if args.scenarios:
        chosen = set(args.scenarios.split(","))
        known = {s["name"] for s in raw}
        if chosen - known:
            raise ValueError("Unknown scenarios: " + ",".join(sorted(chosen - known)))
        raw = [s for s in raw if s["name"] in chosen]
    if not raw or len({s["name"] for s in raw}) != len(raw):
        raise ValueError("Scenarios must be nonempty and uniquely named")
    checked = [validate_scenario(s, args.generations) for s in raw]
    out = Path(args.out)
    for folder in (".", "qc"):
        (out/folder).mkdir(parents=True, exist_ok=True)
    seed = np.random.SeedSequence(args.seed)
    seeds = iter(seed.spawn(len(raw) * args.replicates))
    summaries, introductions, plotting = [], [], {}
    path = out / "trajectories.tsv"
    fields = ["scenario", "replicate", "generation", "event", *BASES, "heterozygosity"]
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n"); writer.writeheader()
        for scenario in checked:
            for replicate in range(args.replicates):
                rows, pulses, p = simulate(scenario, args.generations, args.population_size,
                                          np.random.default_rng(next(seeds)), args.record_every)
                for row in rows:
                    writer.writerow(dict(scenario=scenario["name"], replicate=replicate, **row))
                introductions += [dict(scenario=scenario["name"], replicate=replicate, **r) for r in pulses]
                summaries.append(dict(scenario=scenario["name"], replicate=replicate,
                    **{b+"_final": float(p[i]) for i, b in enumerate(BASES)},
                    n_above_persistence_threshold=int((p >= args.persistence_frequency).sum()),
                    persistence_frequency=args.persistence_frequency,
                    fixation_at_least_99pct=int(p.max() >= .99),
                    interpretation="mechanism_simulation_not_human_selection_inference"))
                if replicate == 0:
                    plotting[scenario["name"]] = rows
    write_tsv(out/"summary.tsv", summaries, list(summaries[0]))
    write_tsv(out/"introductions.tsv", introductions, ["scenario", "replicate", "generation", "base", "introduced_fraction", "rare_invasion_ratio", "actual_post_pulse_frequency"])
    (out/"qc/scenarios.json").write_text(json.dumps(dict(scenarios=raw), indent=2)+"\n")
    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        n = len(plotting); fig, axes = plt.subplots(math.ceil(n/2), 2, figsize=(13, 3.1*math.ceil(n/2)), squeeze=False)
        colors = ["#2864A2", "#D86542", "#2D956D", "#9160AC"]
        for ax, (name, rows) in zip(axes.flat, plotting.items()):
            for b, color in zip(BASES, colors):
                ax.plot([r["generation"] for r in rows], [r[b] for r in rows], label=b, color=color)
            ax.set(title=name.replace("_", " "), ylim=(-.02, 1.02), xlabel="Generation", ylabel="Allele frequency")
            ax.spines[["top", "right"]].set_visible(False)
        for ax in list(axes.flat)[n:]: ax.set_visible(False)
        axes.flat[0].legend(ncol=4)
        fig.suptitle("Four-allele mechanism simulations (replicate 0; illustrative parameters)", fontsize=14)
        fig.tight_layout(); fig.savefig(out/"base_simulation.png", dpi=180); plt.close(fig)
    if before and before != identity(args.config, full=True):
        raise ValueError("Simulation config changed while running")
    manifest = dict(status="complete", settings=vars(args), input=before,
                    hypotheses="Fixed net advantage, frequency feedback, dominance and environmental trade-offs are distinct mechanisms",
                    model="diploid random mating; viability selection; explicit feedback; mutation; optional Wright-Fisher drift",
                    interpretation="Simulation only; no estimated human parameters, no proof of pleiotropy or balancing selection",
                    introduction="Scheduled external mutation/migration pulses; never triggered by 50:50 frequencies",
                    unobserved_future_pulses="Scheduled introductions after --generations remain in scenarios.json and do not occur in this run",
                    assumptions="trait_effects are additive log-fitness contributions for a toy model, never GWAS or AVI values",
                    population_size="diploid Ne; 0 means deterministic infinite-population recursion",
                    output_rows=len(summaries))
    (out/"qc/manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
    return manifest


def simulation_parser():
    p = argparse.ArgumentParser(description='Four-allele mechanism simulations; these are NOT fitted human selection tests.\n\nAlleles are nucleotide identities A/C/G/T. An externally specified introduction\nis a mutation/migration pulse, not a response to two resident frequencies.\nGenotype fitness, frequency feedback, mutation and drift are separate inputs.\n')
    p.add_argument("--config", help="Optional JSON with scenarios; defaults compare eight mechanisms")
    p.add_argument("--scenarios", help="Comma-separated subset of scenario names")
    p.add_argument("--out", required=True)
    p.add_argument("--generations", type=int, default=1000)
    p.add_argument("--population-size", type=int, default=0, help="Diploid Ne; 0 for deterministic recursion")
    p.add_argument("--replicates", type=int, default=1)
    p.add_argument("--record-every", type=int, default=5)
    p.add_argument("--seed", type=int, default=20261110)
    p.add_argument("--persistence-frequency", type=float, default=.01)
    p.add_argument("--plot", action="store_true")
    return p


def simulation_main(argv=None):
    result = run_simulation(simulation_parser().parse_args(argv))
    print(json.dumps(dict(status=result["status"], output_rows=result["output_rows"])))
    return 0


# Study summary
from collections import Counter, defaultdict
import html
import re


def read_table(path):
    if not path.is_file():
        return []
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_table(path, rows, fields):
    with path.open("w", newline="") as f:
        w=csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n"); w.writeheader()
        for row in rows: w.writerow({k:row.get(k, "NA") for k in fields})


def html_table(rows, fields):
    return '<table><thead><tr>'+''.join('<th>'+html.escape(label)+'</th>' for key,label in fields)+'</tr></thead><tbody>'+''.join(
        '<tr>'+''.join('<td>'+html.escape(str(row.get(key, 'NA')))+'</td>' for key,label in fields)+'</tr>' for row in rows)+'</tbody></table>'


@transactional("qc/manifest.json", input_dirs=("analysis_dir",))
def run(args):
    root=Path(args.analysis_dir)
    files={
        'occupancy':__import__('product_paths').defaults()['detailed']/'occupancy_thresholds.tsv',
        'singletons':__import__('product_paths').defaults()['detailed']/'singleton_sensitivity.tsv',
        'nominated':root/'hotspots/windows.nominated_windows.tsv',
        'selected':root/'hotspots/characterize.selected_windows.tsv',
        'matches':root/'hotspots/characterize.window_matches.tsv',
        'annotations':root/'hotspots/characterize.annotation_contrasts.tsv',
        'atlas':root/'hotspots/impact.window_atlas_summary.tsv',
        'selection':root/'hotspots/selection.window_selection_summary.tsv',
        'assoc_report':root/'assoc/index.html',
    }
    before={key:identity(path) for key,path in files.items()}
    data={key:read_table(path) for key,path in files.items() if key!='assoc_report'}
    if not data['occupancy'] and not data['nominated']:
        raise ValueError('No scan occupancy or nominated window results in this snapshot')
    primary=sorted([r for r in data['nominated'] if r.get('is_primary')=='1'], key=lambda r:-float(r['oe']))
    counts=Counter(r['threshold'] for r in data['nominated'])
    atlas={}
    for row in data['atlas']:
        if row['metric']=='AVI_PHRED' and row['allele_scope']=='all_three_possible':
            if row['window_id'] in atlas:
                raise ValueError('Duplicate window AVI summary')
            atlas[row['window_id']]=row
    controls=defaultdict(list); unmatched=set()
    for row in data['matches']:
        if row['status']=='unmatched': unmatched.add(row['case_window_id'])
        elif row['status'] in {'matched','partial_match'}:
            controls[row['case_window_id']].append(row['control_window_id'])
    contrasts=[]
    for case, members in controls.items():
        if len(set(members))!=len(members): raise ValueError('Duplicate matched control')
        usable=[float(atlas[c]['mean']) for c in members if c in atlas]
        if case not in atlas or len(usable)!=len(members): continue
        control=sum(usable)/len(usable); case_mean=float(atlas[case]['mean'])
        contrasts.append(dict(case_window=case,n_controls=len(usable),case_avi_mean=case_mean,
                              matched_control_avi_mean=control,difference=case_mean-control,
                              inference='descriptive_selected_multialt_targets_not_independent_selection_test'))
    singleton=next((r for r in data['singletons'] if r.get('chrom')=='autosomes_observed'),{})
    status=[dict(module='gnomAD scan',status='table_available' if data['occupancy'] else 'not_in_snapshot',
                 evidence='Nonreference ALT occupancy; not joint REF/ALT frequency ranks'),
            dict(module='hotspots',status=f"{len(primary)} primary windows; {len(data['nominated'])} AC-tier records",
                 evidence='Working-model nominations; not independent replication'),
            dict(module='HERV/regulatory contrasts',status=f"{len(data['annotations'])} contrast rows",
                 evidence='Zero rows means no reported enrichment result'),
            dict(module='HERV personal census',status='not_summarized_by_these_tables',
                 evidence='Requires individual genome_fraction.json and denominator audit'),
            dict(module='ancient trajectories',status='not_summarized_by_these_tables',
                 evidence='Published selection lookups are not individual trajectories')]
    assoc_text=files['assoc_report'].read_text() if files['assoc_report'].is_file() else ''
    if re.search(r'incomplete legacy run|not final results',assoc_text,re.I):
        assoc_status='incomplete_legacy_run'
    elif assoc_text:
        assoc_status='report_present_completion_not_inferred'
    else: assoc_status='not_in_snapshot'
    status.append(dict(module='YGB association',status=assoc_status,evidence='Imputed GWAS is distinct from a native WGS rank3/4 burden test'))
    facts=dict(nominated_by_ac=dict(counts),primary_windows=len(primary),
               primary_strict_2x=sum(r.get('strict_2x_supported')=='1' for r in primary),
               primary_masks= dict(Counter(r.get('mask_status','NA') for r in primary)),
               selected_window_rows=len(data['selected']),atlas_window_rows=len(atlas),
               matched_avi_cases=len(contrasts),unmatched_cases=len(unmatched),
               matched_avi_negative=sum(r['difference']<0 for r in contrasts),
               matched_avi_mean_difference=sum(r['difference'] for r in contrasts)/len(contrasts) if contrasts else None,
               annotation_contrast_rows=len(data['annotations']),singleton_sensitivity=singleton,
               association_status=assoc_status)
    out=Path(args.out)
    for folder in ('.', 'qc'): (out/folder).mkdir(parents=True,exist_ok=True)
    write_table(out/'module_status.tsv',status,['module','status','evidence'])
    write_table(out/'matched_avi_descriptive.tsv',contrasts,['case_window','n_controls','case_avi_mean','matched_control_avi_mean','difference','inference'])
    winfields=['chrom','start0','end0','threshold','n_eligible','observed_multi','oe','q_value','strict_2x_supported','mask_status']
    write_table(out/'primary_hotspots.tsv',primary,winfields)
    display=[]
    for r in data['occupancy']:
        display.append(dict(ac=r['threshold'],eligible=f"{int(r['n_sites']):,}",multi=f"{int(r['n_multi']):,}",
                            three=f"{int(r['n_three']):,}",percent=f"{100*float(r['multi_fraction']):.3f}%"))
    peaks=[dict(region=f"{r['chrom']}:{int(r['start0']):,}–{int(r['end0']):,}",oe=f"{float(r['oe']):.3f}",
                q=f"{float(r['q_value']):.3g}",mask=r.get('mask_status','NA')) for r in primary[:10]]
    parts=['<!doctype html><meta charset="utf-8"><title>allele3 result review</title>',
           '<style>body{font:16px/1.6 Arial,"Noto Sans CJK SC",sans-serif;max-width:1100px;margin:40px auto;color:#1c3447;padding:0 25px}h1,h2{color:#173b58}table{border-collapse:collapse;width:100%;font-size:14px}th,td{border-bottom:1px solid #dbe3e8;text-align:left;padding:9px}th{background:#edf3f6}aside{background:#fff5e8;padding:18px;border-left:4px solid #d79531}code{background:#edf3f6;padding:2px 5px}</style>',
           '<h1>allele3：当前结果与可检验假设</h1>',
           '<p>这是对现有结果快照的重新汇总；没有运行全基因组扫描、个体 HERV 检测或 YGB 关联。坐标区间为 GRCh38、0-based half-open。</p>',
           f'<p>代码快照：<code>{html.escape(args.scripts_revision)}</code>；结果快照：<code>{html.escape(args.analysis_revision)}</code>。</p>',
           '<h2>1. 已完成与未完成</h2>',html_table(status,[('module','模块'),('status','状态'),('evidence','解释')]),
           '<h2>2. AC 阈值敏感性</h2>',
           '<p>分母是至少一个非 REF 碱基达到 AC 阈值的已观察 SNV 位点；multi 指至少两个非 REF 碱基达到阈值，three 指三个非 REF 碱基。不能据此断言 REF 仍被观察或把 ALT 次序称为 R1–R4。</p>',
           html_table(display,[('ac','AC 阈值'),('eligible','分母位点'),('multi','≥2 非 REF'),('three','3 非 REF'),('percent','≥2 非 REF 比例')]),
           '<h2>3. 主分析候选热点</h2>',
           f'<p>AC≥5 主分析 {len(primary)} 个；所有 AC 分层合计 {len(data["nominated"])} 条提名记录。同一数据的不同 AC 阈值不是独立复现。主分析严格“下界超过 2 倍”标记有 {facts["primary_strict_2x"]} 个。</p>',
           html_table(peaks,[('region','区间'),('oe','观察/预期'),('q','原报告 q'),('mask','技术掩膜')]),
           '<aside>极低 q 值仍依赖工作模型和输入质量。未应用技术掩膜时，应先检查低可比对、重复序列、片段重复、着丝粒邻近等问题，再讨论生物学富集。</aside>',
           '<h2>4. AlphaGenome 描述性线索</h2>',
           f'<p>有 {len(contrasts)} 个带匹配对照的 case 窗口，另有 {len(unmatched)} 个未匹配 case；{facts["matched_avi_negative"]}/{len(contrasts)} 组的 case 平均 AVI-PHRED 低于其对照。每组 case−对照均值后，再跨组平均为 {facts["matched_avi_mean_difference"] if contrasts else "NA"}。</p>',
           '<p>这一结果来自每窗口有限抽样的 multi-ALT 位点，只能作为待验证的功能容忍度线索。AVI 用 gnomAD 频率标签训练，并含保守性信息；不能作为多态性或选择的独立验证。18 维 SHAP 贡献也不是 18 种已测生物功能。</p>',
           '<h2>5. 科学问题的四个层次</h2><ol><li>产生：独立突变、复发突变或基因流何时带来某个碱基？</li><li>被观察：样本量、覆盖度和分型能力能否检测到它？</li><li>维持：漂变、净适应度、显隐性及频率依赖是否维持多态？</li><li>后果：分子功能与疾病关联是否在独立数据中得到支持？</li></ol>',
           '<p>“功能多”不是稳定平衡的充分条件。新版动态模拟分别比较固定净优势、正/负频率依赖、杂合优势与环境权衡；不能把模拟参数称为真实人类选择系数。</p>',
           '<h2>参考来源</h2><ul><li><a href="https://doi.org/10.64898/2026.09.16.26363192">AlphaGenome Atlas（预印本）</a></li><li><a href="https://doi.org/10.1038/s41586-026-10358-1">Akbari et al., Nature 2026</a></li><li><a href="https://doi.org/10.1534/genetics.109.110510">Human Triallelic Sites, Genetics 2010</a></li><li><a href="https://doi.org/10.1093/molbev/msag188">Beyond fixation, MBE 2026</a></li></ul>',
           '<p>结果数据来源：<a href="https://github.com/jielab/analysis/tree/'+html.escape(args.analysis_revision)+'/allele3">固定 GitHub 结果快照</a>。</p>']
    (out/'study_review.html').write_text('\n'.join(parts),encoding='utf-8')
    if any(identity(files[k])!=v for k,v in before.items()): raise ValueError('Result snapshot changed during summary')
    manifest=dict(status='complete',settings=vars(args),source_files=before,facts=facts,
                  interpretation='Descriptive audit of supplied snapshot; no genomic rerun or confirmation of biological hypotheses')
    (out/'qc/manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
    return manifest


def parser():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--analysis-dir',required=True,help='Existing allele3 result directory')
    p.add_argument('--scripts-revision',default='unspecified')
    p.add_argument('--analysis-revision',default='main')
    p.add_argument('--out',required=True)
    return p


def main(argv=None):
    result=run(parser().parse_args(argv));print(json.dumps(result['facts'],ensure_ascii=False));return 0


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["base-simulation"]:
        del sys.argv[1]
        raise SystemExit(simulation_main())
    else:
        raise SystemExit(main())
