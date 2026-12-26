"""Publish standalone PLINK files and archive artifacts of the former links-based layout."""
import errno
import fcntl
import filecmp
import json
import os
import re
import shutil
import tempfile
from pathlib import Path

EXTS = ("pgen", "psam", "pgen.pgi", "pvar")  # publish PVAR last
OLD_LINKS = {"pgen": "data.pgen", "psam": "data.psam", "pgen.pgi": "data.pgen.pgi",
             "pvar": "37.pvar", "lift-qc.tsv": "qc.tsv"}


def link_or_copy(src, dst):
    try:
        os.link(src, dst)
    except OSError as exc:
        if exc.errno not in (errno.EXDEV, errno.EPERM, errno.EOPNOTSUPP, errno.EMLINK):
            raise
        shutil.copy2(src, dst)


def link_target(path):
    return Path(os.path.abspath(path.parent / os.readlink(path)))


def relative_link(dst, target, final_parent=None):
    dst.symlink_to(os.path.relpath(target, final_parent or dst.parent))


def remove_empty(path):
    if path.is_symlink() or not path.is_dir():
        return
    try:
        path.rmdir()
    except OSError as exc:
        if exc.errno not in (errno.ENOENT, errno.ENOTEMPTY, errno.EEXIST):
            raise


def recover(folder, stem):
    txn = folder / ("." + stem + ".lift-publish")
    if not txn.exists():
        return
    marker = txn / "format"
    if txn.is_symlink() or not marker.is_file() or marker.read_text() != "ygb-pfile-v1\n":
        raise ValueError(f"Unrecognized staging directory: {txn}")
    if (txn/"ready").exists():
        # A pre-commit interruption. Keep the rollback files until every old name is restored.
        (folder/(stem+".pvar")).unlink(missing_ok=True)
        for ext in EXTS:
            src, out = txn/"old"/ext, folder/(stem+"."+ext)
            if os.path.lexists(src):
                restore = txn/"restore"
                restore.unlink(missing_ok=True)
                if src.is_symlink():
                    restore.symlink_to(os.readlink(src))
                else:
                    os.link(src, restore)
                os.replace(restore, out)
            else:
                out.unlink(missing_ok=True)
    shutil.rmtree(txn)


def publish_pfile(src, generation, folder):
    stem = src.name
    folder.mkdir(parents=True, exist_ok=True)
    txn = folder / ("." + stem + ".lift-publish")
    # The recognizable staging directory appears atomically on the destination filesystem.
    with tempfile.TemporaryDirectory(dir=folder, prefix=".publish-") as temp:
        directory = Path(temp)/"publish"
        directory.mkdir()
        (directory/"format").write_text("ygb-pfile-v1\n")
        directory.rename(txn)
    try:
        (txn/"old").mkdir()
        (txn/"new").mkdir()
        for ext in EXTS:
            public = folder/(stem+"."+ext)
            old = txn/"old"/ext
            if public.is_symlink():
                old.symlink_to(os.readlink(public))
            elif public.exists():
                if not public.is_file():
                    raise ValueError(f"Unexpected output: {public}")
                os.link(public, old)
            item = generation/("38.pvar" if ext == "pvar" else "data."+ext)
            if ext == "pgen.pgi" and not item.is_file():
                continue
            raw = src.parent/(stem+"."+ext)
            new = txn/"new"/ext
            if ext != "pvar" and raw.exists() and item.samefile(raw):
                relative_link(new, raw, folder)
            else:
                link_or_copy(item.resolve(strict=True), new)
        (txn/"ready").touch()
        (folder/(stem+".pvar")).unlink(missing_ok=True)
        for ext in EXTS:
            out, new = folder/(stem+"."+ext), txn/"new"/ext
            if os.path.lexists(new):
                os.replace(new, out)
            else:
                out.unlink(missing_ok=True)
        (txn/"ready").rename(txn/"committed")
    finally:
        recover(folder, stem)


def mapped_old_target(target, data, archive):
    for group in ("hap", "typ", "imp"):
        for rel in (group+"-lift", "37/"+group+".ref", "38/"+group+".lift-backup"):
            if target.is_relative_to(data/rel):
                return archive / target.relative_to(data)
    return target


def archive_entry(src, dst, data, archive, *, move):
    """Only unlink an old file after its archived counterpart is present and equivalent."""
    if src.is_symlink():
        dst.parent.mkdir(parents=True, exist_ok=True)
        target = mapped_old_target(link_target(src), data, archive)
        if os.path.lexists(dst):
            if not dst.is_symlink() or link_target(dst) != target:
                raise ValueError(f"Archive link conflict: {dst}")
        else:
            relative_link(dst, target)
    elif src.is_dir():
        if dst.is_symlink():
            raise ValueError(f"Archive directory conflict: {dst}")
        dst.mkdir(parents=True, exist_ok=True)
        for child in sorted(src.iterdir()):
            archive_entry(child, dst/child.name, data, archive, move=move)
        if move:
            remove_empty(src)
        return
    elif src.is_file():
        dst.parent.mkdir(parents=True, exist_ok=True)
        if os.path.lexists(dst):
            if dst.is_symlink() or not dst.is_file() or not (
                src.samefile(dst) or filecmp.cmp(src, dst, shallow=False)
            ):
                raise ValueError(f"Archive file conflict: {dst}")
        else:
            with tempfile.TemporaryDirectory(dir=dst.parent) as tmp:
                new = Path(tmp)/"file"
                link_or_copy(src, new)
                os.replace(new, dst)
    else:
        raise ValueError(f"Unexpected file type: {src}")
    if move:
        src.unlink()


def archive_previous_view(folder, stem, state, data, archive):
    dst = state/"previous-38"
    if dst.is_dir():
        return
    paths = [folder/(stem+"."+ext) for ext in EXTS]
    if not any(os.path.lexists(p) for p in paths):
        return
    with tempfile.TemporaryDirectory(dir=state) as tmp:
        saved = Path(tmp)/"view"
        saved.mkdir()
        for p in paths:
            if not os.path.lexists(p):
                continue
            if p.is_symlink():
                # Base the new relative link on its final location, not the temporary path.
                relative_link(saved/p.name, mapped_old_target(link_target(p), data, archive), dst)
            else:
                link_or_copy(p, saved/p.name)
        saved.rename(dst)


def archive_old_item(data, group, stem, runtime):
    archive = runtime/"legacy"
    storage = data/(group+"-lift")/stem
    current = storage/"current"
    for base, files in [(data/"37"/(group+".ref"), OLD_LINKS),
                        (data/"38"/group, {"lift-qc.tsv": "qc.tsv"})]:
        for ext, name in files.items():
            p = base/(stem+"."+ext)
            if p.is_symlink() and link_target(p) == current/name:
                archive_entry(p, archive/p.relative_to(data), data, archive, move=True)
    remove_empty(data/"37"/(group+".ref"))
    backup = data/"38"/(group+".lift-backup")/stem
    manifest = backup/"files.json"
    archived = archive/backup.relative_to(data)
    # Look in the archive too, so a cross-filesystem move can resume after an interruption.
    m = manifest if manifest.is_file() else archived/"files.json"
    if backup.is_dir() and not backup.is_symlink() and m.is_file():
        allowed = {stem+"."+ext for ext in (*EXTS, "lift-qc.tsv")}
        recorded = set(json.loads(m.read_text()))
        if recorded <= allowed:
            for child in list(backup.iterdir()):
                if child.name in recorded | {"files.json"} and (child.is_file() or child.is_symlink()):
                    archive_entry(child, archived/child.name, data, archive, move=True)
            remove_empty(backup)
    remove_empty(backup.parent)
    if storage.is_dir() and not storage.is_symlink():
        archived = archive/storage.relative_to(data)
        curr = current if current.is_symlink() else archived/"current"
        if curr.is_symlink() and re.fullmatch(r"[0-9a-f]{64}", os.readlink(curr)):
            allowed = {"37.pvar", "38.pvar", "data.pgen", "data.pgen.pgi", "data.psam",
                       "qc.tsv", "plink.log", "fingerprint.json"}
            for version in list(storage.iterdir()):
                if not re.fullmatch(r"[0-9a-f]{64}", version.name) or version.is_symlink() or not version.is_dir():
                    continue
                saved = archived/version.name
                if not ((version/"fingerprint.json").is_file() or (saved/"fingerprint.json").is_file()):
                    continue
                for child in list(version.iterdir()):
                    if child.name in allowed and (child.is_file() or child.is_symlink()):
                        archive_entry(child, saved/child.name, data, archive, move=True)
                remove_empty(version)
            if (archived/os.readlink(curr)/"fingerprint.json").exists():
                for child in (current, storage/"lock"):
                    if child.is_symlink() or child.is_file():
                        archive_entry(child, archived/child.name, data, archive, move=True)
            remove_empty(storage)
        if storage.exists():
            print(f"Retained unrecognized legacy entries in {storage}", flush=True)
    remove_empty(storage.parent)
    # Older explicit projection commands sometimes wrote per-PVAR logs in the product dir.
    for p in (data/"38"/group/(stem+".pvar.liftOver.log"),
              data/"38"/group/"logs"/(stem+".pvar.liftOver.log")):
        if p.is_file() and not p.is_symlink():
            with p.open() as f:
                lines = f.read(16384).splitlines()
            if "input\t"+str(data/"37"/group/(stem+".pvar")) in lines:
                archive_entry(p, archive/p.relative_to(data), data, archive, move=True)
    remove_empty(data/"38"/group/"logs")


def archive_old_jobs(data, runtime):
    base = data/"38/lift-jobs"
    if not base.is_dir() or base.is_symlink():
        return
    with (runtime/"legacy-jobs.lock").open("a") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        # Mixed journals belong to the whole previous run. Move them only after every old set is detached.
        if not base.exists() or any(p.is_symlink() for g in ("hap", "typ", "imp")
                                    for p in (data/(g+"-lift")).glob("*/current")):
            return
        archive = runtime/"legacy"
        for run in list(base.iterdir()):
            if run.is_symlink() or not run.is_dir() or not run.name.startswith("run."):
                continue
            dst = archive/run.relative_to(data)
            entries = list(run.iterdir())
            job_re = r"lift\.(hap|typ|imp)\.[A-Za-z0-9][A-Za-z0-9._-]*"
            if not all(p.name == "submission.jsonl" or re.fullmatch(job_re, p.name) for p in entries):
                continue
            cmds = [*run.glob("lift.*/run*/*.cmd"), *dst.glob("lift.*/run*/*.cmd")]
            if cmds and all("--lift-item " in p.read_text() for p in cmds):
                archive_entry(run, dst, data, archive, move=True)
        remove_empty(base)
