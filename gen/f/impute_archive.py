"""Optional POE release for gen/impute.sh. Also used by the downstream association reader."""

import hashlib
import json
import os
import shutil
import tempfile
from pathlib import Path

EXT = (".pgen", ".pvar", ".psam")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def stats(path):
    require(path.is_file() and not path.is_symlink(), f"Missing or unsafe file: {path}")
    st = path.stat()
    require(st.st_size, f"Empty file: {path}")
    return [st.st_size, st.st_mtime_ns]


def digest(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
        return h.hexdigest()


def read(path):
    return json.loads(path.read_text())


def phase_files(name):
    base = ("RELEASE.json", "READY.json", f"poe/{name}.json", f"poe/{name}.call.tsv")
    if name in ("chrX", "chrXY"):
        return (*base, "poe/eligible", "poe/sex.qc.tsv", f"poe/{name}.transmissions.tsv.gz")
    return base


def phase_release(source, chroms):
    """Validate every requested chromosome before planning any submissions."""
    require((source / "READY.json").is_file(), f"Wait for 2.phase.sh to finish: {source}/READY.json")
    ready = read(source / "READY.json")
    phase = read(source / "RELEASE.json")
    require(
        phase.get("stage") == "phase"
        and phase.get("build") == "38"
        and phase.get("dir_hap") == str(source)
        and phase.get("king_id")
        and phase.get("id")
        and ready.get("id") == phase["id"],
        f"Invalid phase release: {source}",
    )
    for chrom in chroms:
        name = "chr" + chrom
        files = phase_files(name)
        if chrom in ("X", "XY"):
            require(
                ready.get("sex_chromosomes") == ["X", "XY"],
                "Run ./2.phase.sh run to publish X and XY, then wait for poe.extend.sex or poe.ready",
            )
        for rel in [files[0], *files[2:], *(name + e for e in EXT)]:
            require(stats(source / rel) == ready["files"].get(rel), f"Phase file changed: {source / rel}")
        manifest = read(source / files[2])
        require(
            manifest["files"] == {e: [str(source / (name + e)), *stats(source / (name + e))] for e in EXT}
            and manifest["n"] > 0
            and digest(source / files[3]) == manifest["calls"],
            f"{name}: parental haplotypes or calls changed",
        )
        if chrom in ("X", "XY"):
            expected = {"X"} if chrom == "X" else {"PAR1", "PAR2"}
            require(
                manifest.get("phase_readback")
                and manifest.get("scope") == "typed_sites_only"
                and set(manifest["segments"]) == expected
                and digest(source / files[-1]) == manifest["transmissions"],
                f"{name}: incomplete X or PAR evidence",
            )
            with (source / (name + ".psam")).open() as f:
                require(next(f).split() == ["#IID", "SEX"], f"{name}: invalid POE sample header")
                samples = [row.split() for row in f]
            require(
                len(samples) == manifest["n"]
                and all(len(row) == 2 and row[1] in ("1", "2") for row in samples)
                and [row[0] for row in samples] == (source / "poe/eligible").read_text().split(),
                f"{name}: eligible sample, order or sex mismatch",
            )
    return {"phase_id": phase["id"], "king_id": phase["king_id"]}


def release_path(out):
    """One stable inode per POE output for gen's cross-node OFD lock."""
    root = out / "qc"
    if not root.exists() and any(x.name != "qc" for x in out.iterdir()):
        raise ValueError(f"Preserving existing data in {out}. Use a fresh POE output directory.")
    root.mkdir(mode=0o700, exist_ok=True)
    path = root / "RELEASE.json"
    require(not root.is_symlink() and not path.is_symlink(), f"Unsafe POE archive: {root}")
    if path.exists():
        require(path.is_file() and path.stat().st_nlink == 1, f"Unsafe POE release: {path}")
    return path


def check_owner(out, cfg, *, initialize=False):
    path = out / "qc/RELEASE.json"
    owner = {key: cfg[key] for key in ("source", "output", "build", "poe_release")}
    if initialize and path.stat().st_size == 0:
        # Called under the output lock. Keep this inode across all chromosomes and retries.
        path.write_text(json.dumps(owner, indent=2) + "\n")
    require(read(path) == owner, f"{out}: imputation and phase release differ")


def metadata(c, name):
    """Map final metadata names to the original preparation and batch reports."""
    segments = ["PAR1", "PAR2"] if name == "chrXY" else [name.removeprefix("chr")]
    require(c["segments"] == segments and c["tasks"] and c["batch_jobs"], f"{name}: invalid batch plan")
    paths = {
        "config.json": "config.json",
        "qc.json": f"{name}.finished/qc.json",
        "batches.tsv": "batches.tsv",
    }
    labels = {seg: [] for seg in segments}
    for seg in segments:
        prefix = f"{seg}/" if name == "chrXY" else ""
        paths[prefix + "prepare.qc.json"] = f"{seg}/prepared/qc.json"
        paths[prefix + "windows.json"] = f"{seg}/prepared/windows.json"
    for seg, batch, ploidy in c["tasks"]:
        require(
            seg in segments and Path(batch).name == batch and batch.startswith("batch"),
            f"{name}: invalid batch",
        )
        prefix = f"{seg}/" if name == "chrXY" else ""
        key = f"{prefix}batch/{batch}.json"
        require(key not in paths, f"{name}: duplicate report {key}")
        paths[key] = f"{seg}/{batch}/qc.json"
        labels[seg].append((batch, ploidy))
    if name == "chrXY":
        require(
            labels["PAR1"] == labels["PAR2"] and all(p == "diploid" for _, p in labels["PAR1"]),
            "chrXY: PAR1 and PAR2 must use identical diploid partitions",
        )
    return paths


def validate(out, name, folder, source=None, identity=None):
    record = read(folder / "READY.json")
    cfg = read(folder / "config.json")
    qc = read(folder / "qc.json")
    check_owner(out, cfg)
    require(
        record.get("format") == 1 and set(record["files"]) == set(metadata(cfg, name)) | {"audit.json"},
        f"{name}: incomplete POE archive",
    )
    for rel, expected in record["files"].items():
        path = folder / rel
        stats(path)
        require(digest(path) == expected, f"Archived report changed: {path}")
    token = cfg.get("poe_release")
    require(
        token
        and token.get("phase_id")
        and token.get("king_id")
        and (identity is None or token == identity)
        and (source is None or cfg["source"] == str(source))
        and cfg["output"] == str(out)
        and cfg["names"] == [name]
        and cfg["build"] == "38"
        and cfg["pilot_samples"] == 0
        and cfg["check_hds"] is True,
        f"{name}: imputation does not match this POE release",
    )
    hds = read(folder / "audit.json")["hds"]["stats"]
    if name in ("chrX", "chrXY"):
        require(
            cfg.get("poe_scope") == "typed_sites_only"
            and not cfg.get("genotype_source")
            and cfg["sample_counts"]["selected"] == qc["samples"]
            and (name != "chrX" or hds.get("haploid", 0) > 0),
            f"{name}: sample subset or ploidy audit failed",
        )

    require(
        all(hds.get(k, 0) > 0 for k in ("compared", "fractional_informative", "confident_het"))
        and not any(
            hds.get(k) for k in ("missing_mismatch", "direction_bad", "over_tolerance", "confident_GT_bad")
        ),
        f"{name}: ordered HDS check incomplete or failed",
    )
    require(
        qc["samples"] > 0
        and qc["verified_info_rows"] == qc["variants"] == qc["verified_ref_alt"] > 0
        and qc["native_info_columns"]
        and qc["pfile"] == {e: stats(out / (name + e)) for e in EXT},
        f"{name}: imputed files do not match publication QC",
    )
    return cfg, qc


def load(out, name, source=None, identity=None):
    folder = out / "qc" / name
    require(
        folder.resolve() == folder and (folder / "READY.json").is_file(),
        f"{name}: waiting for a complete 3.impute.sh release at {folder}",
    )
    try:
        return validate(out, name, folder, source, identity)
    except (KeyError, TypeError) as exc:
        raise ValueError(f"{folder}: malformed POE archive ({exc})") from exc


def save(plan, c, qc, audit):
    """Called under the gen output lock after PFILE validation, before removal of staging files."""
    out, name = Path(c["output"]), plan.name
    root = out / "qc"
    dest = root / name
    source = Path(c["source"])
    token = c["poe_release"]
    if os.path.lexists(dest):
        cfg, saved = load(out, name, source, token)
        require(
            cfg == c and saved == qc and read(dest / "audit.json") == audit, f"Preserving existing {dest}"
        )
        return
    with tempfile.TemporaryDirectory(dir=root, prefix=".publishing.") as tmp:
        stage = Path(tmp) / name
        stage.mkdir()
        files = metadata(c, name)
        for rel, original in files.items():
            (stage / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(plan / original, stage / rel)
        (stage / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
        checks = {key: digest(stage / key) for key in [*files, "audit.json"]}
        (stage / "READY.json").write_text(json.dumps({"format": 1, "files": checks}, indent=2) + "\n")
        cfg, saved = validate(out, name, stage, source, token)
        require(cfg == c and saved == qc, f"{name}: plan or QC changed during publication")
        stage.rename(dest)
