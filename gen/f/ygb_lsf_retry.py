"""Reconcile interrupted YGB submissions under the planner's submit lock."""
import json
import os
import re
import subprocess
import time

from submission_io import atomic_json


def active_ids(argv):
    name = argv[argv.index("-J") + 1].split("[", 1)[0]
    output = argv[argv.index("-o") + 1]
    fmt = "jobid stat job_name:160 output_file:1024 delimiter='|'"
    result = subprocess.run(["bjobs", "-a", "-noheader", "-o", fmt],
                            capture_output=True, text=True, timeout=60,
                            env={**os.environ, "LC_ALL": "C"})
    reply = (result.stdout + result.stderr).strip()
    if reply in ("No job found", "No unfinished job found", "No matching job found"):
        return set()
    if result.returncode or result.stderr.strip() or not result.stdout.strip():
        raise RuntimeError(f"Cannot verify LSF jobs for {name}: {reply}")
    ids = set()
    for line in result.stdout.splitlines():
        fields = [v.strip() for v in line.split("|", 3)]
        if len(fields) != 4 or not fields[0].isdigit():
            raise RuntimeError(f"Unexpected bjobs row: {line}")
        jid, state, label, path = fields
        if state in ("DONE", "EXIT") or label.split("[", 1)[0] != name:
            continue
        expected = re.escape(output.replace("%J", jid)).replace("%I", r"\d+")
        if path == output or re.fullmatch(expected, path):
            ids.add(jid)
        else:
            raise RuntimeError(f"Check active job {jid} with same name and different log: {path}")
    return ids


def reconcile(path):
    if not path.is_file():
        return
    record = json.loads(path.read_text())
    if record["status"] not in ("unknown", "submitting", "failed"):
        return
    ids = active_ids(record["argv"])
    if len(ids) > 1:
        raise RuntimeError(f"Multiple active jobs for {path}: {sorted(ids)}")
    if ids:
        jid = ids.pop()
        atomic_json(path, dict(record, status="submitted", job_id=jid))
        print(f"Recovered LSF job {jid} for {path.parent.name}", flush=True)
    else:
        backup = path.with_name(f"submission.{time.time_ns()}.bak")
        path.rename(backup)
        print(f"No active LSF job. Archived interrupted receipt: {backup}", flush=True)
