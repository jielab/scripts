import json,sys
from pathlib import Path
root=Path(sys.argv[1]); found=[]
for f in sorted((root/"main/results").glob("*/completed.json")):
    run=json.loads(f.read_text())["run"]
    t=root/"tmp"/f.parent.name/run/"cohort/fpq-cross-section.rds"
    if t.is_file():found.append(t)
preferred=[p for p in found if p.relative_to(root).parts[1]=="available"]
if len(preferred)==1:print(preferred[0])
elif len(found)==1:print(found[0])
elif not found:
    plan=root/"jobs/run/plan.json"
    archive=None
    if plan.is_file():
        env=json.loads(plan.read_text()).get("env",{})
        if "edu" in env.get("FLT_GWAS_Y","").split(",") and env.get("FLT_COHORT"):
            raw=Path(env["FLT_COHORT"])
            try: archive=root/raw.relative_to(env["FLT_PROJECT"])/"fpq-cross-section.rds"
            except (ValueError,KeyError): archive=raw/"fpq-cross-section.rds"
    if archive and archive.is_file():print(archive)
    elif (root/"tmp/cohort/fpq-cross-section.rds").is_file():print(root/"tmp/cohort/fpq-cross-section.rds")
    else:sys.exit("No completed cross-sectional cache located. Set SWEET_COHORT to the education panel fpq-cross-section.rds.")
else:sys.exit("Set SWEET_COHORT to the intended completed fpq-cross-section.rds (available panel). Candidates: "+str(found))
