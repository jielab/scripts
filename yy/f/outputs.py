from pathlib import Path

def default_cohort_path(root, seed=2026):
    name = f"c1_outer_roster_seed{seed}.tsv"
    return Path(root)/"tmp/freeze"/name

def resolve_cohort_path(path):
    """Use the requested current path; no old-output relocation is performed."""
    return Path(path).expanduser()

def cohort_lock_path(path):
    path = resolve_cohort_path(path)
    return Path(str(path) + ".lock")
