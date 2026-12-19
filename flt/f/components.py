"""Labels in the statistical models differ from the release IDs on disk."""
from pathlib import Path

RELEASE = {"Cog": "eduYcog", "NonCog": "eduNcog"}


def component_paths(env):
    root = Path(env.get("FLT_OUTCOME_COMMON") or Path(env["FLT_GWAS"])/"main/common")
    return {label: root/name/"gwas"/(name+".gz") for label, name in RELEASE.items()}


def selected_components(env):
    paths = component_paths(env)
    missing = [p for p in paths.values() if not p.is_file()]
    if missing:
        if len(missing) == 1 or env.get("FLT_REQUIRE_COMPONENTS") == "1":
            raise FileNotFoundError("Missing education component GWAS: " + ", ".join(map(str, missing)))
        return {}
    if paths["Cog"].samefile(paths["NonCog"]):
        raise ValueError("eduYcog and eduNcog resolve to the same file")
    return paths


def signature(paths):
    result = {}
    for label, path in paths.items():
        stat = path.stat()
        result[label] = dict(release_id=RELEASE[label], path=str(path.resolve()),
                             size=stat.st_size, mtime_ns=stat.st_mtime_ns)
    return result
