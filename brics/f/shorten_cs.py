#!/usr/bin/env python3
"""Shorten lowercase prscs in BRICS output names. Run while the tree is idle."""
import argparse
import csv
import fcntl
import hashlib
import io
import json
import os
from pathlib import Path
import stat
import sys
import tempfile


def short(name):
    return str(name).replace("prscs", "cs")


def lexists(path):
    return os.path.lexists(str(path))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def encoded(obj):
    return (json.dumps(obj, ensure_ascii=False, indent=2) + "\n").encode()


def atomic(path, data, mode=None):
    fd, tmp = tempfile.mkstemp(prefix=".cs-name-", dir=str(path.parent))
    try:
        with os.fdopen(fd, "wb") as out:
            if mode is not None:
                os.fchmod(out.fileno(), stat.S_IMODE(mode))
            out.write(data)
            out.flush()
            os.fsync(out.fileno())
        os.replace(tmp, str(path))
    finally:
        if os.path.lexists(tmp):
            os.unlink(tmp)


def relocated(path, base):
    return base / short(path.relative_to(base))


def link_target(base, path):
    raw = os.readlink(str(path))
    target = Path(os.path.normpath(str(path.parent / raw)))
    if target != base and base not in target.parents:
        return None
    moved = relocated(target, base)
    parent = relocated(path.parent, base)
    if os.path.normpath(str(parent / raw)) == str(moved):
        return None
    new = str(moved) if os.path.isabs(raw) else os.path.relpath(str(moved), str(parent))
    return [str(relocated(path, base).relative_to(base)), raw, new]


def table_edit(path):
    """Change identifiers and their file patterns in machine-readable weight indexes."""
    data = path.read_bytes()
    stream = io.StringIO(data.decode("utf-8"), newline="")
    reader = csv.DictReader(stream, delimiter="\t")
    fields = reader.fieldnames or []
    is_manifest = path.name == "manifest.tsv"
    if "score_name" not in fields or (is_manifest and not {"family", "weight_pattern"} <= set(fields)):
        return None
    rows = list(reader)
    old_names = set()
    new_names = set()
    changed = False
    for row in rows:
        name = row["score_name"]
        new = short(name)
        old_names.add(name)
        new_names.add(new)
        if name != new:
            row["score_name"] = new
            changed = True
        if is_manifest:
            if row["family"] == "prscs":
                row["family"] = "cs"
                changed = True
            pattern = row["weight_pattern"]
            if "prscs" in pattern:
                filename = Path(pattern).name
                if filename != name+".chr*.tsv":
                    raise ValueError(f"Unexpected posterior pattern in {path}: {pattern}")
                row["weight_pattern"] = new+".chr*.tsv"
                changed = True
    if not changed:
        return None
    if len(old_names) != len(new_names) or (is_manifest and len(new_names) != len(rows)):
        raise ValueError(f"Duplicate score names after renaming in {path}")
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return [digest(data), out.getvalue()]


def plan(base):
    moves, links, edits, receipts = [], [], {}, {}
    old_edits = set()
    catalog_files = set()
    receipt_files = set()
    def fail(error):
        raise error
    for current, dirs, files in os.walk(str(base), onerror=fail, followlinks=False):
        parent = Path(current)
        names = dirs + files
        if len(set(map(short, names))) != len(names):
            raise FileExistsError(f"Two entries would have the same name in {parent}. No changes made.")
        for name in names:
            path = parent / name
            if name != short(name):
                moves.append(str(path.relative_to(base)))
            if path.is_symlink():
                change = link_target(base, path)
                if change:
                    links.append(change)
            if base/"2.csx" not in path.parents:
                continue
            if name in {"posterior.json", "manifest.tsv", "snp_counts.tsv"} and path.is_file():
                if name=="posterior.json":
                    receipt_files.add(path)
                else:
                    catalog_files.add(path)
    for path in sorted(catalog_files):
        change = table_edit(path)
        if change:
            real = path.resolve()
            if base not in real.parents:
                raise ValueError(f"Weight index is stored outside the requested tree: {path}")
            edits[str(relocated(real,base).relative_to(base))] = change
            old_edits.add(real)
    for path in sorted(receipt_files):
        original = path.read_bytes()
        doc = json.loads(original)
        exports = doc.get("exports", []) if isinstance(doc,dict) else []
        if not any("prscs" in e["name"] or (path.parent/e["name"]).resolve() in old_edits for e in exports):
            continue
        refresh = []
        for e in exports:
            name = e["name"]
            if Path(name).name != name:
                raise ValueError(f"Invalid export name in {path}: {name}")
            member = path.parent/name
            s = member.stat()
            if (s.st_size,s.st_mtime_ns)!=(e["size"],e["mtime_ns"]):
                raise ValueError(f"Previous checks already fail for {member}. No changes made.")
            e["name"] = short(name)
            if member.resolve() in old_edits:
                refresh.append(e["name"])
        real = path.resolve()
        if base not in real.parents:
            raise ValueError(f"Weight receipt is stored outside the requested tree: {path}")
        receipts[str(relocated(real,base).relative_to(base))] = [digest(original),doc,refresh,str(relocated(path.parent,base).relative_to(base))]
    return dict(root=str(base), moves=sorted(moves,key=lambda p:len(Path(p).parts)),
                links=links, edits=edits, receipts=receipts, stage=0)


def update(path, before, after):
    present = path.read_bytes()
    if present == after:
        return
    if digest(present) != before:
        raise ValueError(f"File changed during migration: {path}")
    atomic(path, after, path.stat().st_mode)


def migrate(base):
    marker = base/".brics-cs-rename.json"
    if marker.exists():
        p = json.loads(marker.read_bytes())
        if p.get("root") != str(base):
            raise ValueError(f"Unrecognized interrupted migration: {marker}")
    else:
        p = plan(base)
        if not any(p[k] for k in ("moves","links","edits","receipts")):
            print("No changes needed.")
            return
        atomic(marker, encoded(p))
    if p["stage"]==0:
        for old in p["moves"]:
            original = Path(old)
            parent = base/short(original.parent)
            src = parent/original.name
            dst = parent/short(original.name)
            if lexists(src):
                if lexists(dst):
                    raise FileExistsError(f"Name collision: {dst}")
                os.rename(str(src),str(dst))
            elif not lexists(dst):
                raise FileNotFoundError(src)
        p["stage"]=1
        atomic(marker, encoded(p))
    if p["stage"]==1:
        for name, old, new in p["links"]:
            path = base/name
            current = os.readlink(str(path))
            if current == new:
                continue
            if current != old:
                raise ValueError(f"Link changed during migration: {path}")
            with tempfile.TemporaryDirectory(prefix=".cs-link-",dir=str(path.parent)) as tmp:
                link = Path(tmp)/"link"
                link.symlink_to(new)
                os.replace(str(link),str(path))
        for name,(before,contents) in p["edits"].items():
            update(base/name, before, contents.encode())
        p["stage"]=2
        atomic(marker, encoded(p))
    for name,(before,document,refresh,folder) in p["receipts"].items():
        selected = set(refresh)
        for entry in document["exports"]:
            if entry["name"] in selected:
                s = (base/folder/entry["name"]).stat()
                entry.update(size=s.st_size,mtime_ns=s.st_mtime_ns)
        update(base/name, before, encoded(document))
    marker.unlink()
    print(f"Renamed {len(p['moves'])} entries, retargeted {len(p['links'])} links, updated "
          f"{len(p['edits'])} weight indexes and {len(p['receipts'])} weight receipts.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("analysis_directory", type=Path)
    base = ap.parse_args().analysis_directory.resolve(strict=True)
    if not (base/"2.csx").is_dir():
        raise ValueError(f"Expected the BRICS output root containing 2.csx/: {base}")
    fd = os.open(str(base), os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX|fcntl.LOCK_NB)
        migrate(base)
    finally:
        os.close(fd)


if __name__=="__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as error:
        sys.exit(str(error))
