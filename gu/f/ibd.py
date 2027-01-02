"""GRCh38 IBDmix preparation, exact pooled-frequency scoring and validated publication."""

import ctypes
from array import array
import masks as maskio
import gzip
import os
import shutil
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from common import (
    DT,
    HERE,
    LENGTH,
    dump,
    index_pvar,
    load,
    need,
    panel_join,
    part,
    reader,
    roster,
    stamp,
    tsv,
)


def build(folder):
    folder.mkdir(parents=True, exist_ok=True)
    src = HERE.parent / "IBDmix"
    compiler = os.environ.get("CXX") or shutil.which("g++") or shutil.which("x86_64-conda-linux-gnu-c++")
    need(compiler, "C++17 compiler required (g++ or set CXX)")
    cmd = ["bash", str(HERE.parents[1] / "0f/0os.sh"), "--zlib-cxx", compiler, "-std=c++17", "-O3", "-fopenmp", "-I" + str(src / "include"), str(HERE / "score.cc")]
    for name, extra in [
        ("pack.so", ["-DPACK_ONLY", "-fPIC", "-shared"]),
        (
            "score",
            [
                str(src / "src" / (f + ".cc"))
                for f in ("IBD_Segment", "IBD_Stack", "Segment_Recorders", "lod_calculator")
            ],
        ),
    ]:
        temp = folder / (name + ".tmp")
        subprocess.run(cmd + extra + ["-o", str(temp)], check=True)
        os.replace(temp, folder / name)
    ctypes.CDLL(str(folder / "pack.so"))


def bed(path, c):
    intervals = array("I")
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            ch, l, r = line.split()[:3]
            l, r = int(l), int(r)
            need(
                ch.removeprefix("chr") in ({"X", "23", c} if c in ("X", "XY") else {c})
                and 0 <= l < r <= LENGTH[c]
                and (not intervals or intervals[-1] <= l),
                f"expected sorted non-overlapping BED0, chr{c}: {path}",
            )
            intervals.extend((l, r))
    return np.frombuffer(intervals, dtype=np.uint32).reshape(-1, 2)


def layout(cfg, c, take, groups):
    if cfg["target"] == "1kg":
        return [(1, p, np.asarray(idx, dtype=np.intp)) for p, idx in sorted(groups.items())]
    size = cfg["batch_size"]
    # Preserve the PSAM row partition across chromosomes, including male-only X.
    starts = np.searchsorted(take, np.arange(0, cfg["sizes"][c] + size, size))
    return [
        (i + 1, "YGB", slice(int(l), int(r))) for i, (l, r) in enumerate(zip(starts, starts[1:])) if r > l
    ]


def prepare(cfg, c, d):
    labels, take, groups, meta = roster(cfg, c)
    parts = layout(cfg, c, take, groups)
    pack = ctypes.CDLL(str(Path(cfg["out"]) / "bin/pack.so")).pack38
    pack.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_void_p,
        ctypes.c_int,
        ctypes.c_int,
    ]
    pack.restype = ctypes.c_int
    if cfg["inputs"][c].get("mask_qc"):
        maskio.receipt(cfg["mask_dir"], c, cfg["refs"], True)
    ar = index_pvar(cfg, c, d)
    indel = np.load(d / "indel.npy", mmap_mode="r")
    (d / "ids.txt").write_text("".join(i + "\n" for i in labels))
    files = {}
    entries = []
    for batch, p, idx in parts:
        name = f"batch{batch:03d}.{p}"
        members = labels[idx] if isinstance(idx, slice) else [labels[j] for j in idx]
        (d / (name + ".ids")).write_text("".join(i + "\n" for i in members))
        entries.append(dict(batch=batch, pop=p, name=name, n=len(members)))
        files[name] = gzip.open(d / (name + ".bin.gz"), "wb", compresslevel=1)
    nr = len(cfg["refs"])
    masks = [bed(m, c) for m in cfg["inputs"][c]["masks"]]
    qc = Counter()
    tally = np.zeros(nr, dtype=np.int64)
    masked = np.zeros(nr, dtype=np.int64)

    def encode(g):
        out = np.empty((len(g), 8 + (g.shape[1] + 3) // 4), np.uint8)
        bad = pack(g.ctypes.data, len(g), g.shape[1], out.ctypes.data, cfg["cores"], int(c == "X"))
        need(not bad, f"{bad} unexpected genotypes (heterozygous male non-PAR X or invalid dosage)")
        return out

    # A shard row is POS, AC, AN, X partition, archaic codes and packed GT.
    def emit(task):
        k, head, payload, idx = task
        if isinstance(idx, slice):
            l, r = idx.start, idx.stop
            data = payload[:, 8 + l // 4 : 8 + (r + 3) // 4]
            if l % 4:
                # Withdrawn PSAM rows and X selection can move a batch into a byte.
                shifted = data >> (2 * (l % 4))
                shifted[:, :-1] |= data[:, 1:] << (8 - 2 * (l % 4))
                data = shifted[:, : (r - l + 3) // 4]
        else:
            data = payload[:, 8:]
        files[k].write(np.concatenate((head[:, :4], payload[:, :8], head[:, 4:], data), axis=1).tobytes())

    def block(records, pgen, pool):
        sites = np.array([s for s, g in records], dtype=DT)
        gt = np.array([g for s, g in records], dtype=np.uint8)
        g = np.empty((len(sites), len(labels)), dtype=np.int8)
        pgen.read_list(np.ascontiguousarray(sites["idx"]), g)
        keep = np.count_nonzero(g != -9, axis=1) >= cfg["min_call"] * len(labels)
        qc["low_call"] += int((~keep).sum())
        if not keep.any():
            return
        if not keep.all():
            sites, gt, g = sites[keep], gt[keep], g[keep]
        tally[:] += (gt < 3).sum(axis=0)
        i0 = sites["pos"] - 1
        near_indel = ((indel[i0 // 8] >> (i0 % 8)) & 1).astype(bool)
        qc["modern_indel_flank_shared_snvs"] += int(near_indel.sum())
        for j, b in enumerate(masks):
            m = np.searchsorted(b[:, 0], sites["pos"], side="left") > np.searchsorted(
                b[:, 1], sites["pos"], side="left"
            )
            m = (m | near_indel) & (gt[:, j] < 3)
            gt[m, j] += 4
            masked[j] += m.sum()
        h = np.zeros((len(sites), 5 + nr), dtype=np.uint8)
        h[:, :4] = sites["pos"].copy().view(np.uint8).reshape(-1, 4)
        h[:, 5:] = gt
        if c in ("X", "XY"):
            h[:, 4] = [part(p) for p in sites["pos"]]
        qc["shard_sites"] += len(sites)
        if cfg["target"] == "ygb":
            packed = encode(g)
            list(pool.map(emit, [(e["name"], h, packed, idx) for e, (_, _, idx) in zip(entries, parts)]))
        else:
            # Population-specific counts; 1KG groups are never divided among shards.
            for e, (_, _, idx) in zip(entries, parts):
                emit((e["name"], h, encode(np.ascontiguousarray(g[:, idx])), idx))

    try:
        with reader(cfg, c, d, take) as pg, ThreadPoolExecutor(max_workers=cfg["cores"]) as pool:
            nblock = min(4096, max(16, (96 * 1024**2) // len(labels)))
            buf = []
            for pair in panel_join(cfg, c, ar, qc):
                buf.append(pair)
                if len(buf) == nblock:
                    block(buf, pg, pool)
                    buf = []
            if buf:
                block(buf, pg, pool)
    finally:
        for f in files.values():
            f.close()
    need(
        all(tally > masked),
        f"zero unmasked shared SNVs for at least one reference {cfg['refs']}: {tally}, masked {masked}",
    )
    qc["per_reference"] = dict(zip(cfg["refs"], tally.tolist()))
    qc["masked"] = dict(zip(cfg["refs"], masked.tolist()))
    qc["excluded_or_absent"] = len(ar) - qc["panel_overlap"]
    qc["n"] = len(labels)
    qc["entries"] = entries
    qc["mask_mode"] = cfg["mask_mode"]
    qc["frequencies"] = "all selected YGB" if cfg["target"] == "ygb" else "within 1KG population"
    dump(d / "prepare.json", dict(qc))
    # IBD scoring consumes only the compact shards and the roster.
    for x in ("sites.npy", "offsets.npy", "indel.npy"):
        (d / x).unlink(missing_ok=True)


def name(c, p, r):
    return f"chr{c}.{r}" + ("" if p == "YGB" else "." + p) + ".txt.gz"


def score(cfg, c, batch, d):
    base = Path(cfg["out"])
    src = base / "work" / ("chr" + c) / "prepare"
    qc = load(src / "prepare.json")
    inventory = {}
    for e in qc["entries"]:
        if e["batch"] != batch:
            continue
        stem = e["name"]
        prefix = str(d / (stem + "."))
        cmd = [
            str(base / "bin/score"),
            str(src / (stem + ".bin.gz")),
            str(src / (stem + ".ids")),
            "23" if c in ("X", "XY") else c,
            str(cfg["lod"]),
            str(cfg["mac"]),
            str(cfg["cores"]),
            str(qc["shard_sites"]),
            prefix,
            *cfg["refs"],
        ]
        subprocess.run(cmd, check=True)
        for r in cfg["refs"]:
            raw = Path(prefix + r + ".txt")
            filename = name(c, e["pop"], r)
            with raw.open("rb") as f, gzip.open(d / filename, "wb", compresslevel=2) as out:
                shutil.copyfileobj(f, out, 1024 * 1024)
            raw.unlink()
            inventory[filename] = stamp(d / filename)
    need(inventory, "no such scoring batch")
    dump(d / "inventory.json", inventory)


def merge(cfg, c, d):
    base = Path(cfg["out"])
    work = base / "work" / ("chr" + c)
    src = work / "prepare"
    qc = load(src / "prepare.json")
    paths = defaultdict(list)
    roster_ids = (src / "ids.txt").read_text().splitlines()
    need(sorted({e["batch"] for e in qc["entries"]}) == cfg["batches"][c],
         f"Prepared batches disagree with plan for chr{c}")
    allids = []
    inventories = {}
    for e in qc["entries"]:
        labels = (src / (e["name"] + ".ids")).read_text().splitlines()
        need(len(labels) == e["n"], "wrong batch size")
        allids.extend(labels)
        batch = work / ("batch%03d" % e["batch"])
        if batch not in inventories:
            inventories[batch] = load(batch / "inventory.json")
        inv = inventories[batch]
        for ref in cfg["refs"]:
            filename = name(c, e["pop"], ref)
            path = batch / filename
            need(stamp(path) == inv[filename], f"changed raw file {path}")
            paths[filename].append(path)
    need(
        len(set(allids)) == len(allids) and sorted(allids) == sorted(roster_ids),
        "incomplete/duplicate batches",
    )
    if cfg["target"] == "ygb":
        need(allids == roster_ids, "YGB batch order differs from the selected PSAM order")
    stats = []
    for filename, items in paths.items():
        header = None
        n = passed = 0
        with gzip.open(d / filename, "wb", compresslevel=2) as out:
            for path in items:
                with gzip.open(path, "rb") as f:
                    h = f.readline()
                    if header is None:
                        need(
                            h.startswith(b"ID\tchrom\tstart\tend\tslod\tsites\t"),
                            f"invalid header {path}",
                        )
                        header = h
                        out.write(h)
                    need(h == header, "inconsistent raw headers")
                    for row in f:
                        x = row.split(b"\t", 5)
                        n += 1
                        if int(x[3]) - int(x[2]) >= cfg["min_length"] and float(x[4]) >= cfg["lod"]:
                            passed += 1
                        out.write(row)
        stats.append((filename, n, passed))
    tsv(d / "segments.tsv", "file native_segments passing_lod_length", stats)
    meta = dict(
        background_filter=0,
        export_denisovan=1,
        genome_build="b38",
        refs=" ".join(cfg["refs"]),
        coordinate_system="1-based-exclusive-end",
        lod_cut=cfg["lod"],
        len_cut=cfg["min_length"],
        minor_allele_count=cfg["mac"],
        x_mode="male_haploid_nonpar" if c == "X" else "diploid",
        profile="shared_callable_snv",
        mask_mode=cfg["mask_mode"],
        frequency=qc["frequencies"],
    )
    (d / "run.meta.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in meta.items()))
    dump(d / "published.json", dict(n=len(allids), files=list(paths), stats=stats,
         raw_stamps={fn: stamp(d / fn) for fn in paths}))
    for sub in ("raw", "jobs", "samples", "qc"):
        (base / sub).mkdir(exist_ok=True)
    tag = "chr" + c
    for fn in paths:
        os.replace(d / fn, base / "raw" / fn)
    for original, sub, suffix in [
        (src / "ids.txt", "samples", ".txt"),
        (d / "run.meta.tsv", "jobs", ".run.meta.tsv"),
        (src / "prepare.json", "qc", ".prepare.json"),
        (src / "index.json", "qc", ".index.json"),
        (d / "segments.tsv", "qc", ".segments.tsv"),
    ]:
        shutil.copyfile(original, base / sub / (tag + suffix))
    (base / "jobs" / (tag + ".complete")).write_text("GRCh38\n")


def published(cfg):
    """Reuse only an intact publication for this exact cohort, selection and plan."""
    dest = Path(cfg["publish"])
    if not dest.exists() or (dest.is_dir() and not any(dest.iterdir())):
        return False
    marker = dest / "READY.json"
    need(marker.is_file() and load(dest / "plan.json") == cfg,
         f"Different or incomplete IBDmix results at {dest}. Choose a separate --dir-publish.")
    record = load(marker)
    need(record["chroms"] == cfg["chroms"] and record["target"] == cfg["target"]
         and record["grch"] == "38" and record["files"], f"Invalid {marker}")
    for rel, expected in record["files"].items():
        need(stamp(dest / rel) == expected, f"Changed published file: {dest / rel}")
    return True


def publish(cfg):
    """Install a self-contained directory only after all chromosome merges pass."""
    from tempfile import TemporaryDirectory

    base = Path(cfg["out"])
    dest = Path(cfg["publish"])
    if published(cfg):
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".ibdmix.", dir=dest.parent) as tmp:
        stage = Path(tmp)
        inventory = {}

        def save(rel, expected=None):
            src = base / rel
            out = stage / rel
            before = stamp(src)
            need(expected is None or expected == before, f"Changed merged calls: {src}")
            out.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, out)
            need(stamp(src) == before and stamp(out)[0] == before[0], f"Copy failed: {src}")
            inventory[rel] = stamp(out)

        save("plan.json")
        save("summary.tsv")
        need(load(stage / "plan.json") == cfg, "The active GU plan changed")
        for c in cfg["chroms"]:
            tag = "chr" + c
            merge = base / "work" / tag / "merge"
            meta = load(merge / "published.json")
            need(load(merge / "done.json")["stage"] == "merge", f"Missing {tag} merge")
            need(meta["n"] == load(base / "qc" / (tag + ".prepare.json"))["n"]
                 and set(meta["raw_stamps"]) == set(meta["files"]) == {row[0] for row in meta["stats"]},
                 f"Invalid {tag} inventory")
            for name_, st in meta["raw_stamps"].items():
                save("raw/" + name_, st)
            for sub, suffix in [("jobs", ".complete"), ("jobs", ".run.meta.tsv"),
                                ("samples", ".txt"), ("qc", ".prepare.json"),
                                ("qc", ".index.json"), ("qc", ".segments.tsv")]:
                save(f"{sub}/{tag}{suffix}")
            save(f"work/{tag}/merge/published.json")
        dump(stage / "READY.json", dict(grch="38", target=cfg["target"],
             chroms=cfg["chroms"], files=inventory))
        # The staging directory and its destination are on the same filesystem.
        # A concurrent publication into a nonempty destination cannot be replaced.
        os.rename(stage, dest)
    need(published(cfg), f"Cannot verify {dest}")
    print("Published", dest, flush=True)
