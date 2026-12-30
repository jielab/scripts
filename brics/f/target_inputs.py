"""Common target and CSx routines. Each caller owns a separate output root."""
from pathlib import Path
from types import SimpleNamespace
from core2 import stamp

def external(cfg,t,k):
    from genomics import pfile
    inputs=cfg["inputs"];s=cfg["discovery"];ch=cfg["chromosomes"]
    files=[]
    if k=="cohort":
        files.append(inputs.get("cohort_file") or inputs["phenotype_file"])
        for a in ("group_file","relationship_file","pca_file","ancestry_file","split_file"):
            if inputs.get(a) and Path(inputs[a]).is_file():files.append(inputs[a])
        files += [Path(inputs["genotype_dir"])/f"chr{i}.psam" for i in ch]
    if k in {"single.blocks","regions","csx.score","single.stack"}:
        for c in ch:
            p=Path(inputs["genotype_dir"])/f"chr{c}"
            files.extend([pfile(p)[1],p.with_suffix(".pgen")])
        if inputs.get("rsid_map"):files.append(inputs["rsid_map"])
        if k in {"single.blocks","regions"}:
            from genomics import consensus_files
            files+=consensus_files(cfg["regions"]["bed_files"]["shared"])
    if k in {"single.blocks","single.stack","csx.score","regions","universal.prepare.auto","universal.prepare.fixed"}:
        from driver2 import read_manifest_weights
        folder = Path(s["path"]).parent
        models = read_manifest_weights(None,t,ch,folder=folder)
        if k in {"single.blocks","single.stack"}:
            models = models[models.score_name == s["score_name"]]
        files += [folder/"manifest.tsv", *(f for group in models.weight_files for f in group)]
    return [stamp(p) for p in dict.fromkeys(files)]

def prepare_stage(cfg,root,t,k):
    from driver2 import execute as upstream
    home=root/t;ch=cfg["chromosomes"];args=SimpleNamespace(replace=True)
    def stages(stage,files,local=None):
        upstream(local or cfg,root,stage,t,args)
        return [home/f for f in files]
    if k=="cohort":
        from cohort2 import prepare
        out=home/"cohort"
        keep_test=root.name!="3.disco"
        prepare(cfg,root,[t],out=out,save_test=keep_test)
        products=[out/p for p in ("participants.tsv.gz",f"{t}.development.tsv.gz","counts.tsv","cohort.json")]
        if keep_test:products.append(out/"_private"/f"{t}.test.tsv.gz")
        return products
    if k=="csx.score":return stages("score",["scores.tsv.gz"])
    if k=="csx":return stages("fit",["baseline.predictions.tsv.gz","benchmark.json","benchmark_models.joblib","oof_folds.tsv.gz"])
    raise ValueError(f"Unexpected common input stage: {k}")
