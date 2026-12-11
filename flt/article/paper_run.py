"""Pin live publication to the active analysis and its LSF completion receipt."""
import json
import os
import re
import shlex
import sys
import tempfile
from pathlib import Path

def select_run(args, argv):
    base=args.dir_output.resolve()/"main/results"/args.panel
    active=base/"active.json"
    if active.is_file():
        meta=json.loads(active.read_text())
        source=base/meta["run"]
    else:
        completed=base/"completed.json"
        if not completed.is_file():raise ValueError("No analysis run in "+str(base))
        source=base/json.loads(completed.read_text())["run"]
        meta={}
    if os.getenv("submit","local")!="hpc":
        return source
    shared=Path(os.getenv("FLT_SHARED",str(Path(__file__).resolve().parents[2]/"0f")))
    sys.path.insert(0,str(shared))
    from lsf_submit import submit_attempt,require_submitted
    from submission_io import atomic_json
    dep=[]
    if not (source/"complete.json").is_file():
        if not meta.get("plan"):raise RuntimeError("Missing submission plan for "+str(source))
        plan=Path(meta["plan"])
        snapshot=json.loads(plan.read_text())
        if Path(snapshot["env"]["FLT_OUT"]).resolve()!=source.resolve():raise ValueError("Active run and submission plan disagree")
        owner=next((k for k,v in snapshot["jobs"].items() if k=="flt-complete" or "flt-complete" in v.get("tasks",{})),None)
        receipt=plan.parent/"submission.json"
        rows=json.loads(receipt.read_text()) if receipt.is_file() else {}
        job=rows.get(owner,{})
        if job.get("status")!="submitted" or not str(job.get("job_id","")).isdigit():
            raise RuntimeError("Analysis completion job not yet submitted; inspect "+str(receipt))
        dep=["-w","done("+str(int(job["job_id"]))+")"]
    root=args.output_dir.resolve()/"jobs";root.mkdir(parents=True,exist_ok=True)
    directory=Path(tempfile.mkdtemp(prefix="article-",dir=root))
    cfg=directory/"submission.json"
    jobname="flt-paper-"+args.paper_Y
    if not re.fullmatch(r"[A-Za-z0-9_-]+",jobname):raise ValueError("Invalid outcome ID")
    opts=["bsub","-J",jobname,"-q",os.getenv("HPC_CPU_QUEUE","33"),"-n",str(args.jobs),"-R","span[hosts=1]",
          "-oo",str(directory/"%J.out"),"-eo",str(directory/"%J.err"),*dep]
    cmd=[sys.executable,str(Path(__file__).with_name("publish.py")),*argv,"--run-dir",str(source)]
    # Pinned explicit run bypasses pointer lookup and submission on the worker.
    body="#!/bin/bash\nset -eu\ncd "+shlex.quote(os.getcwd())+"\nexec "+shlex.join(cmd)+"\n"
    result=submit_attempt(opts,script=body,persist=lambda row: atomic_json(cfg,dict(row,run=str(source))))
    print(f"[SUBMITTED] {jobname} {require_submitted(result,cfg)} | {source} | {directory}",flush=True)
    return None
