"""Publish standalone, paired KING and phased PFILE directories. No links into runtime trees."""

import fcntl
import json
import os
import shutil
import tempfile
import uuid
from pathlib import Path

from poe import SEX_CHRS, A, dump, require

CHIP = ["chip.bed", "chip.bim", "chip.fam"]
COHORT = ["meta.tsv", "fields.json", "cohort.qc.json", "keep.txt", "chip.ready.json"] + [
    f"ids/{c}" for c in A + ["X"]
]
FAMILY = ["families.json", "ped", "sibs", "hole", "groups", "groups.X", "pairs.tsv"]
KING_QC = ["king.qc.json", "king/jobs.tsv", "king/plan.tsv", "king/batches.tsv"]
QC = [
    "coverage.tsv",
    "validation.tsv",
    "heldout.tsv",
    "pedigree_qc.tsv",
    "eligible",
    "orientation.json",
    "batches.tsv",
]


def read(path):
    return json.loads(path.read_text())


def stats(path):
    require(path.is_file() and not path.is_symlink(), f"Missing or unsafe file: {path}")
    st = path.stat()
    return [st.st_size, st.st_mtime_ns]


def copy_product(src, dest):
    """Copy without links. The large chip BED is written directly to its destination on new runs."""
    before = stats(src)
    dest.parent.mkdir(parents=True, exist_ok=True)
    require(not dest.is_symlink(), f"Unsafe output: {dest}")
    with tempfile.TemporaryDirectory(dir=dest.parent, prefix=".publish.") as tmp:
        path = Path(tmp) / dest.name
        shutil.copyfile(src, path)
        path.chmod(0o600)
        os.utime(path, ns=(before[1], before[1]))
        require(stats(src) == before and stats(path)[0] == before[0], f"Input changed: {src}")
        path.replace(dest)


def target(o):
    return o.dir_king if o.stage == "king" else o.dir_hap


def claim(o):
    # A different run, including a fresh runtime using the same path, cannot adopt partial output.
    dest = target(o)
    dest.mkdir(parents=True, exist_ok=True)
    lock = os.open(dest, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX)
        uid = o.w / "release.id"
        if not uid.exists():
            uid.write_text(uuid.uuid4().hex)
        release = dest / "RELEASE.json"
        if not release.exists():
            done = o.w / "done"
            require(
                not done.is_dir() or not any(f for f in done.iterdir() if not f.name.endswith(".lock")),
                "The release directory disappeared during a run. Restore it or use a new runtime and output.",
            )
            require(not any(dest.iterdir()), f"Preserving nonempty directory {dest}. Use an empty output.")
            spec = read(o.w / "run.json")
            keep = ["stage", "dir_in", "dir_king", "traits", "sources", "code"]
            keep += (
                ["phenotypes", "kinship"]
                if o.stage == "king"
                else ["mt_vcf", "dir_hap", "king_id", "group_batch"]
            )
            dump(release, {**{k: spec[k] for k in keep}, "id": uid.read_text(), "build": "38"})
        owner(o)
        if o.stage == "phase":
            (dest / "poe").mkdir(mode=0o700, exist_ok=True)
        final = (
            "king.publish"
            if getattr(o, "from_origin", None)
            else "king.merge"
            if o.stage == "king"
            else "ready"
        )
        require(
            not (o.w / "done" / final).is_file() or (dest / "READY.json").is_file(),
            "Missing READY.json for a completed run. Restore the original release.",
        )
    finally:
        os.close(lock)


def owner(o):
    release = read(target(o) / "RELEASE.json")
    require(
        release["stage"] == o.stage and release["id"] == (o.w / "release.id").read_text(),
        f"Different run owns {target(o)}. Resume its original work directory or select new output.",
    )
    return release


def sex_products():
    return (
        [f"chr{c}.{ext}" for c in SEX_CHRS for ext in ("pgen", "pvar", "psam")]
        + [f"poe/chr{c}.{ext}" for c in SEX_CHRS for ext in ("call.tsv", "json", "transmissions.tsv.gz")]
        + ["poe/sex.qc.tsv"]
    )


def products(meta):
    if meta["stage"] == "king":
        return (
            CHIP
            + COHORT
            + FAMILY
            + (KING_QC if not meta["kinship"] else [])
            + ["king.kin0.gz" if str(meta["kinship"]).endswith(".gz") else "king.kin0"]
        )
    return (
        [f"chr{c}.{ext}" for c in A for ext in ("pgen", "pvar", "psam")]
        + [f"poe/chr{c}.{ext}" for c in A for ext in ("call.tsv", "json")]
        + ["poe/" + name for name in QC + (["mt.qc.json"] if meta["mt_vcf"] else [])]
        + sex_products()
    )


def commit(o):
    base = target(o)
    meta = owner(o)
    for path, stamp in meta["sources"].items():
        st = Path(path).stat()
        require([st.st_size, st.st_mtime_ns] == stamp, f"Source changed during {o.stage}: {path}")
    files = {name: stats(base / name) for name in ["RELEASE.json", *products(meta)]}
    for name, (size, _) in files.items():
        require(size or name in ("sibs", "groups", "groups.X"), f"Empty product: {name}")
    record = {"id": meta["id"], "files": files}
    if o.stage == "phase":
        record["sex_chromosomes"] = SEX_CHRS
    dump(base / "READY.json", record)
    print("Published", base / "READY.json", flush=True)


def verify(base, stage):
    flag = base / "READY.json"
    entry = "./1.king.sh run" if stage == "king" else "./2.phase.sh run"
    require(flag.is_file(), f"Run {entry} first and wait for {flag}")
    ready, meta = read(flag), read(base / "RELEASE.json")
    require(
        meta["stage"] == stage and meta["build"] == "38" and meta["id"] == ready["id"],
        f"Invalid {stage} release: {base}",
    )
    names = ["RELEASE.json", *products(meta)]
    if stage == "phase":
        if "sex_chromosomes" not in ready:
            names = [name for name in names if name not in sex_products()]
        else:
            require(ready["sex_chromosomes"] == SEX_CHRS, "Invalid X/XY release")
            if ready.get("extended"):
                names.append("poe/batches.all.tsv")
    require(set(names) == set(ready["files"]), f"Incomplete release manifest: {base}")
    for name in names:
        require(stats(base / name) == ready["files"][name], f"Release file changed: {base / name}")
    return meta


def bind(o):
    """Check the immutable KING inputs used by phase, or the paired releases used by association."""
    king = verify(o.dir_king, "king")
    o.king_id = king["id"]
    if o.stage == "phase":
        from poe import chip_inputs

        require(str(o.dir_in) == king["dir_in"], "Use the same hap.2 input as 1.king.sh")
        for p in chip_inputs(o):
            st = p.stat()
            require([st.st_size, st.st_mtime_ns] == king["sources"].get(str(p)), f"Changed chip input: {p}")
    elif o.stage == "run":
        phase = verify(o.dir_hap, "phase")
        o.phase_id = phase["id"]
        require(
            phase["king_id"] == king["id"], "king.poe and hap.poe do not belong to the same cohort release"
        )
        require(str(o.dir_hap) == phase["dir_hap"], "Unexpected hap.poe path")
        require(set(o.traits) <= set(king["traits"]), "Traits missing from KING cohort metadata")
        o.kinship, o.mt_vcf = king["kinship"], phase["mt_vcf"]
        o.phenotypes, o.dir_in = king["phenotypes"], Path(king["dir_in"])
    return king


def publish_king(o):
    from cohort import chip_stamp

    require(read(o.w / "chip.ready.json")["files"] == chip_stamp(o.dir_king / "chip"), "Chip changed")
    for name in COHORT + FAMILY + ([] if o.kinship else KING_QC):
        copy_product(o.w / name, o.dir_king / name)
    name = "king.kin0.gz" if str(o.kinship).endswith(".gz") else "king.kin0"
    copy_product(o.kinship or o.w / "king.kin0", o.dir_king / name)
    commit(o)


def check_origin(o):
    """Read-only import from the previous 5-batch version. Never adopt an unfinished run."""
    from cohort import chip_stamp
    from king5 import BLOCKS
    from poe import chip_inputs

    old = o.from_origin
    for task in ["chip", "king.merge", *(f"king.{i}.{j}" for i, j in BLOCKS)]:
        require((old / "done" / task).is_file(), f"Incomplete old run: {old}/done/{task}")
    spec = read(old / "run.json")
    require(not spec["kinship"] and spec["traits"] == o.traits, "Unexpected old KING setup")
    for p in [o.phenotypes, *chip_inputs(o)]:
        st = p.stat()
        require(spec["sources"].get(str(p)) == [st.st_size, st.st_mtime_ns], f"Different old input: {p}")
    require(read(old / "chip.ready.json")["files"] == chip_stamp(old / "chip"), "Old chip changed")
    require((old / "king.kin0").stat().st_size > 0, "Missing previous KING result")


def import_origin(o):
    from cohort import chip_stamp, finish_king
    from king5 import BLOCKS, checksum, prepare_plan

    check_origin(o)
    src = o.from_origin
    for name in CHIP:
        copy_product(src / name, o.dir_king / name)
    for name in COHORT + ["king.qc.json"]:
        copy_product(src / name, o.w / name)
    checkpoint = o.w / "chip.ready.json"
    dump(checkpoint, {**read(checkpoint), "files": chip_stamp(o.dir_king / "chip")})
    prepare_plan(o)
    for i, j in BLOCKS:
        for ext in ("log", "json", "kin0"):
            name = f"king/{i}.{j}.{ext}"
            copy_product(src / name, o.w / name)
    # Revalidate membership, projection, digest and all 15 blocks, without running KING.
    finish_king(o)
    require(checksum(o.w / "king.kin0") == checksum(src / "king.kin0"), "Old KING merge differs")
    require(read(o.w / "families.json") == read(src / "families.json"), "Old family summary differs")
    check_origin(o)
    publish_king(o)
