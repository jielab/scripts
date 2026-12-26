"""Preserve selected paper outputs before the next scheduled publication run."""
import argparse
from contextlib import ExitStack
from datetime import datetime, timezone
from pathlib import Path
import os
import shutil
import tempfile
import uuid
from file_lock import file_lock


def preserve(root,sections):
    paper=root/"paper"
    sources=[paper/s for s in sorted(set(sections)) if (paper/s).is_dir()]
    if not sources:return
    archive=paper/"archive";archive.mkdir(parents=True,exist_ok=True)
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")+"_"+uuid.uuid4().hex[:6]
    with ExitStack() as locks,tempfile.TemporaryDirectory(dir=archive) as tmp:
        if any(p.name=="ehj" for p in sources):locks.enter_context(file_lock(paper/"jobs/ehj_article.lock"))
        for src in sources:
            if src.name!="ehj":
                locks.enter_context(file_lock(root/src.name/"qc/paper.lock"))
                locks.enter_context(file_lock(root/src.name/"qc/c1_timing_twins/study.lock"))
        stage=Path(tmp)/"prior";stage.mkdir()
        for src in sources:
            # Copy file contents so that later in-place changes to live files cannot alter this version.
            shutil.copytree(src,stage/src.name,symlinks=True,ignore=shutil.ignore_patterns("*.lock","__pycache__"))
        os.replace(stage,archive/stamp)
    print("Preserved previous paper outputs:",archive/stamp,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True);p.add_argument("sections",nargs="+")
    a=p.parse_args();preserve(a.root,a.sections)
