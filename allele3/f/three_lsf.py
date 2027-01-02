"""Submit one preparation, independent autosomal workers and one checked reduction."""
import os
import json
from pathlib import Path
import re
import shlex
import sys
import time
import tempfile
from research_common import atomic_json


def layout(chroms,slots):
    return [{"name":"allele3.prepare","stage":"prepare","parents":[],"slots":slots},
            *[{"name":"allele3."+c,"stage":c,"parents":["prepare"],"slots":1} for c in chroms],
            {"name":"allele3.merge","stage":"merge","parents":list(chroms),"slots":slots}]


def schedule(a,entry,code):
    from lsf_submit import submit_graph
    from submit_jobs import wait_lsf
    if not re.fullmatch(r"[a-zA-Z0-9_.-]+",a.queue):
        raise ValueError("Invalid LSF queue")
    if os.getenv("LSB_JOBID"):
        raise RuntimeError("Launch the chromosome graph on the submission host.")
    root=a.root/"jobs/three"
    root.mkdir(parents=True,exist_ok=True)
    session=Path(tempfile.mkdtemp(prefix=time.strftime("%Y%m%d-%H%M%S-"),dir=root))
    logs=session/"logs"
    logs.mkdir()
    schedule=layout(a.chrs,a.cores)
    atomic_json(session/"plan.json",dict(jobs=schedule,chromosomes=a.chrs,output=str(a.out),
                                        queue=a.queue,code=code,working_directory=os.getcwd()))
    print("Plan",session/"plan.json",flush=True)
    # Freeze path choices once. Each new invocation has its own scripts and acknowledgements.
    keys={"WORKFLOW_NEEDS_R","DIR_GEN","DIR_WORK","DIR_ANNOT","DIR_FILES","DIR_DATA","ANALYSIS_ROOT","SCRIPTS_ROOT",
          "CXX","ZLIB_ROOT","ZLIB_PREFIX","ZLIB_INCLUDE_DIR","ZLIB_LIBRARY_DIR","PATH","MPLBACKEND",
          "OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","PYTHONDONTWRITEBYTECODE"}
    keys.update(k for k in os.environ if k.startswith(("ALLELE_","PCA3D_")) and re.fullmatch(r"\w+",k))
    prelude=["#!/usr/bin/env bash","set -euo pipefail","cd -- "+shlex.quote(os.getcwd())]
    prelude+=["export "+k+"="+shlex.quote(os.environ[k]) for k in sorted(keys) if k in os.environ]
    tasks=[]
    for j in schedule:
        name=j["name"]
        stage=j["stage"]
        path=session/(stage+".cmd")
        command=[sys.executable,"-u",str(entry),*sys.argv[1:],"--session",str(session),"--stage",stage]
        path.write_text("\n".join(prelude+["exec "+shlex.join(command)])+"\n")
        argv=["bsub","-J",name,"-q",a.queue,"-n",str(j["slots"]),"-R","span[hosts=1]",
              "-oo",str(logs/(stage+".%J.out")),"-eo",str(logs/(stage+".%J.err"))]
        # ended() releases failed chains too. Workers require the matching successful
        # parent receipts, so an error propagates instead of leaving merge pending forever.
        tasks.append(dict(key=name,path=path,argv=argv,depends=[("allele3."+p,"ended") for p in j["parents"]]))
    receipt=session/"submitted.json"
    records={}
    def persist(key,row):
        records[key]=row
        atomic_json(receipt,records)
    os.environ.pop("WORKFLOW_JOB_NAME",None)
    result=submit_graph(tasks,{},persist=persist,receipt=receipt)
    last=str(result["allele3.merge"]["job_id"])
    print("Submitted",len(result),"jobs. Merge",last,"  Logs",logs,flush=True)
    if a.wait=="TRUE":
        if wait_lsf([last])[last]!="DONE" or not (session/"merge.ok").is_file():
            raise RuntimeError("Incomplete chromosome graph. Inspect "+str(logs))
        print("All requested chromosomes merged successfully.",flush=True)
