"""Cohort and genotype-only family inference. All identifiers stay under the run root."""

import gzip
import json
import math
import random
import re
import shutil
import subprocess as sp
import tempfile
from collections import Counter, defaultdict
from itertools import zip_longest
from pathlib import Path

from poe import FIELDS, A, dump, plink, require, write

PC = ["PC" + str(i) for i in range(1, 21)]
COV = ["age", "sex"] + PC


def columns(o, verbose=False):
    opener = gzip.open if str(o.phenotypes).endswith(".gz") else open
    with opener(o.phenotypes, "rt", encoding="utf-8-sig") as f:
        h = next(f).rstrip("\r\n").replace('"', "").split("\t")
    keys = defaultdict(list)
    # RAP headers can start at a1. Preserve zero-based exports when a0 exists.
    pc_base = 0 if any(re.fullmatch(r"p?22009(?:_i\d+)?_a0", x) for x in h) else 1
    for i, name in enumerate(h):
        if name in ["eid", "age", "sex", *PC, "ancestry"]:
            keys[name].append(i)
        m = re.fullmatch(r"p?(\d+)(?:_i(\d+))?(?:_a(\d+))?", name)
        if not m:
            continue
        k, inst, array = m.groups()
        if k == "22009" and array is not None and pc_base <= int(array) < pc_base + len(PC):
            keys[PC[int(array) - pc_base]].append(i)
        elif k == "21003" and inst not in ("0", None):
            continue
        else:
            keys[k].append(i)
    selected = {}
    for name, choices in dict(
        eid=["eid"],
        age=["21022", "21003", "age"],
        sex=["22001", "31", "sex"],
        ancestry=["22006", "ancestry"],
        **{k: [k] for k in PC},
    ).items():
        idx = next((keys[k] for k in choices if keys[k]), [])
        require(
            len(idx) == 1,
            "Missing or ambiguous " + name + " in " + str(o.phenotypes) + " | " + str(choices),
        )
        selected[name] = idx
    for name, k in [("aneuploid", "22019"), ("outlier", "22027")]:
        selected[name] = keys[k]
    for t in o.traits:
        selected[t] = [i for k in FIELDS[t] for i in keys[k]]
    missing = [t for t in o.traits if not selected[t]]
    if verbose:
        for k, v in selected.items():
            print(k, " ".join(h[i] for i in v[:6]), "..." if len(v) > 6 else "")
        if missing:
            print("Unavailable (reported, never replaced by zeros):", ",".join(missing))
    require(len(missing) < len(o.traits), "No requested trait fields found")
    indices = sorted({i for a in selected.values() for i in a})
    return h, indices, {k: [indices.index(i) for i in v] for k, v in selected.items()}


def read_psam(p):
    d = {}
    with p.open() as f:
        h = next(row for row in f if row.strip() and not row.startswith("##")).lstrip("#").split()
        i = h.index("IID")
        j = h.index("SEX") if "SEX" in h else None
        for row in f:
            v = row.split()
            if not v:
                continue
            x = v[i]
            if (
                x.startswith("-")
                or x in ("0", "NA", ".")
                or any(s.lower().startswith("redacted") for s in v)
            ):
                continue
            require(x not in d and re.fullmatch("[A-Za-z0-9_]+", x), "Duplicate or invalid IID")
            d[x] = {"1": "1", "2": "2", "M": "1", "F": "2"}.get(v[j].upper(), "0") if j is not None else "0"
    return d


def metadata(o, people):
    h, ids, col = columns(o)
    dump(o.w / "fields.json", {k: [h[ids[i]] for i in v] for k, v in col.items()})
    read = ["gzip", "-dc", o.phenotypes] if str(o.phenotypes).endswith(".gz") else ["cat", o.phenotypes]
    demo = {}
    excluded = Counter()

    def num(s):
        if s in ("", "NA", "NaN", ".", "-Inf", "Inf"):
            return math.nan
        return float(s)

    with (
        sp.Popen(read, stdout=sp.PIPE) as a,
        sp.Popen(
            ["cut", "-f", ",".join(str(i + 1) for i in ids)], stdin=a.stdout, stdout=sp.PIPE, text=True
        ) as b,
        (o.w / "meta.tsv").open("w") as out,
    ):
        a.stdout.close()
        require(
            next(b.stdout).rstrip("\r\n").replace('"', "").lstrip("\ufeff").split("\t")
            == [h[i] for i in ids],
            "RAP projection mismatch",
        )
        print("eid", "ancestry", *COV, *o.traits, sep="\t", file=out)
        for row in b.stdout:
            v = row.rstrip("\r\n").replace('"', "").split("\t")
            require(len(v) == len(ids), "Malformed RAP row")
            x = v[col["eid"][0]]
            if x not in people:
                continue
            require(x not in demo, "Duplicate phenotype ID")
            age = num(v[col["age"][0]])
            sex = num(v[col["sex"][0]])
            if (
                sex not in (0, 1)
                or not 0 < age < 120
                or any(num(v[i]) == 1 for k in ["aneuploid", "outlier"] for i in col[k])
            ):
                excluded["metadata_or_genetic_qc"] += 1
                continue
            if people[x] not in ("0", str(2 - int(sex))):
                excluded["sex_discordance"] += 1
                continue
            demo[x] = (age, int(sex))
            values = []
            for t in o.traits:
                if t == "t2d" and col[t]:
                    codes = " ".join(v[i].upper() for i in col[t])
                    values.append(
                        "NA" if re.search(r"E10|E1[234]|O24", codes) else str(int("E11" in codes))
                    )
                else:
                    nums = [num(v[i]) for i in col[t]]
                    nums = [n for n in nums if math.isfinite(n) and n >= 0]
                    values.append(str(sum(nums) / len(nums)) if nums else "NA")
            print(
                x,
                int(num(v[col["ancestry"][0]]) == 1),
                age,
                int(sex),
                *[num(v[col[k][0]]) for k in PC],
                *values,
                sep="\t",
                file=out,
            )
        require(b.wait() == 0 and a.wait() == 0, "RAP read failed")
    require(len(demo) > 100, "Check YGB IDs and coding, insufficient matched genotypes")
    return demo, dict(excluded)


def build_chip(o, demo):
    # Force one FID per IID for KING. Keep each BED in precisely the same order.
    order = o.w / "keep.txt"
    ids = sorted(demo)
    write(order, ["#IID", *ids])
    merged = o.dir_king / "chip"
    tmp = o.w / "part"
    with merged.with_suffix(".bed").open("wb") as bed, merged.with_suffix(".bim").open("wb") as bim:
        bed.write(b"\x6c\x1b\x01")
        for c in A:
            plink(
                o,
                tmp,
                "--pgen",
                o.dir_in / f"chr{c}.pgen",
                "--pvar",
                o.dir_in / f"chr{c}.pvar",
                "--psam",
                o.w / "ids" / c,
                "--keep",
                order,
                "--indiv-sort",
                "file",
                order,
                "--snps-only",
                "just-acgt",
                "--max-alleles",
                "2",
                "--maf",
                "0.01",
                "--geno",
                "0.02",
                "--set-all-var-ids",
                "@:#:$r:$a",
                # KING expects BIM A2 to be the major allele. Only this
                # working BED changes. IDs still refer to source alleles.
                "--maj-ref",
                "force",
                "--make-bed",
            )
            with tmp.with_suffix(".fam").open() as f:
                require([r.split()[1] for r in f] == ids, "FAM order differs on chr" + c)
            for ext, dst in [("bed", bed), ("bim", bim)]:
                p = tmp.with_suffix("." + ext)
                with p.open("rb") as src:
                    if ext == "bed":
                        require(src.read(3) == b"\x6c\x1b\x01", "BED not SNP-major")
                    shutil.copyfileobj(src, dst, 8 << 20)
                p.unlink()
    write(merged.with_suffix(".fam"), (f"{x} {x} 0 0 {2 - demo[x][1]} -9" for x in sorted(demo)))


def chip_stamp(base):
    result = {}
    for ext in (".bed", ".bim", ".fam"):
        path = base.with_suffix(ext)
        require(path.is_file() and not path.is_symlink(), f"Missing or unsafe chip input: {path}")
        st = path.stat()
        require(st.st_size > 0, f"Empty chip input: {path}")
        result[ext] = [st.st_size, st.st_mtime_ns]
    return result


def check_bed(base, demo):
    # Validate all three files before making the common checkpoint available.
    with base.with_suffix(".fam").open() as f:
        for x, line in zip_longest(sorted(demo), f):
            require(
                x is not None
                and line is not None
                and line.split() == [x, x, "0", "0", str(2 - demo[x][1]), "-9"],
                f"{base}: FAM/sample order mismatch",
            )
    seen = []
    variants = 0
    with base.with_suffix(".bim").open() as f:
        for line in f:
            row = line.split()
            require(
                len(row) == 6 and row[4] != row[5] and all(a in ("A", "C", "G", "T") for a in row[4:]),
                f"{base}: invalid BIM at row {variants + 1}",
            )
            if not seen or seen[-1] != row[0]:
                seen.append(row[0])
            variants += 1
    require(seen == A, f"{base}: expected chromosomes 1..22 in order")
    bed = base.with_suffix(".bed")
    with bed.open("rb") as f:
        require(
            f.read(3) == b"\x6c\x1b\x01" and bed.stat().st_size == 3 + ((len(demo) + 3) // 4) * variants,
            f"{base}: corrupt or incomplete BED",
        )
    return variants


def king_qc(o, base, counts, n, variants, source, reused):
    # Read back the BED, not PGEN frequencies. Reference orientation of the
    # source does not establish which allele is major among the retained rows.
    plink(o, counts, "--bfile", base, "--freq", "counts")
    major = ties = swapped = rows = 0
    with (
        counts.with_suffix(".acount").open() as f,
        base.with_suffix(".bim").open() as bim,
        source.with_suffix(".bim").open() as before,
    ):
        h = next(f).lstrip("#").split()
        col = [h.index(k) for k in ("CHROM", "ID", "REF", "ALT", "ALT_CTS", "OBS_CT")]
        for line, v, old in zip_longest(f, bim, before):
            require(line and v and old, "KING BED and frequency rows differ")
            values = line.split()
            chrom, vid, ref, alt, ac, num = [values[k] for k in col]
            x, y = v.split(), old.split()
            require(
                (x[0], x[1], x[5], x[4]) == (chrom, vid, ref, alt)
                and x[:2] == y[:2]
                and x[3] == y[3]
                and (x[4:] == y[4:] or x[4:] == y[4:][::-1]),
                f"KING BED: variant or alleles changed at {vid}",
            )
            ac, num = int(ac), int(num)
            require(0 <= ac <= num and 0 < num <= 2 * n, f"Invalid hard-call counts at {vid}")
            swapped += x[4] != y[4]
            major += 2 * ac > num
            ties += 2 * ac == num
            rows += 1
    report = {
        "samples": n,
        "variants": rows,
        "a1_major": major,
        "ties": ties,
        "reused_chip": reused,
        "swaps_on_retry": swapped,
        "normalization": "plink2 --maj-ref force",
    }
    dump(o.w / "king.qc.json", report)
    print(
        f"KING BED QC: samples={n} variants={rows} A1_major={major} ties={ties} reused={reused}", flush=True
    )
    require(rows == variants and major == 0, "KING BED QC failed. See king.qc.json")


def chip(o, demo):
    merged = o.dir_king / "chip"
    checkpoint = o.w / "chip.ready.json"
    reuse = checkpoint.is_file()
    if reuse:
        prev = json.loads(checkpoint.read_text())
        require(prev["files"] == chip_stamp(merged), "Cached chip files changed. Preserving files.")
    else:
        build_chip(o, demo)
    variants = check_bed(merged, demo)
    if not o.kinship:
        with tempfile.TemporaryDirectory(dir=o.w, prefix="chip.qc.") as directory:
            king_qc(o, merged, Path(directory) / "check", len(demo), variants, merged, reuse)
    dump(checkpoint, {"files": chip_stamp(merged), "samples": len(demo), "variants": variants})


def families(o, demo, kin):
    adj = defaultdict(dict)
    pa = defaultdict(list)
    sib = defaultdict(list)
    mz = set()
    with gzip.open(kin, "rt") if str(kin).endswith(".gz") else open(kin) as f:
        h = next(f).lstrip("#").split()
        idx = [h.index(k) for k in ("ID1", "ID2", "Kinship", "IBS0")]
        for row in f:
            if not row.strip():
                continue
            v = row.split()
            x, y, k, ibs = [v[i] for i in idx]
            k = float(k)
            ibs = float(ibs)
            require(math.isfinite(k) and 0 <= ibs <= 1, "Invalid KING values")
            if k < 0.0221 or x not in demo or y not in demo:
                continue
            require(x != y and y not in adj[x], "Self or duplicate KING pair")
            adj[x][y] = adj[y][x] = k
            delta = demo[x][0] - demo[y][0]
            if k >= 0.3535:
                mz.add(max(x, y))
            elif k >= 0.1767:
                if ibs < 0.0012 and abs(delta) > 15:
                    child, parent = (y, x) if delta > 0 else (x, y)
                    pa[child].append(parent)
                elif ibs > 0.0012 and abs(delta) < 15:
                    sib[x].append(y)
                    sib[y].append(x)
    require(len(adj) > 0, "No KING pairs matched YGB IDs")
    hole = sorted(set(demo) - set(adj))
    require(len(hole) >= 100, "Need 100 unrelated THORIN reference individuals")
    write(o.w / "hole", random.Random(15052011).sample(hole, 100))
    ped = {}
    sibs = {}
    count = Counter()
    with (
        (o.w / "groups").open("w") as g,
        (o.w / "groups.X").open("w") as gx,
        (o.w / "pairs.tsv").open("w") as pairs,
    ):
        print("eid", "relative", "group", "degree", sep="\t", file=pairs)
        for x in sorted(adj):
            if x in mz:
                continue
            parents = [y for y in pa.get(x, []) if y not in mz]
            if parents and len(parents) == len({demo[y][1] for y in parents}):
                p = {demo[y][1]: y for y in parents}
                ped[x] = p.get(1, "NA"), p.get(0, "NA")
                count["duos" if len(p) == 1 else "trios"] += 1
            if s := sorted(set(sib.get(x, [])) - mz):
                sibs[x] = s[0]
            pool = {
                y
                for y, k in adj[x].items()
                if y not in mz and k < 0.1767 and not (k >= 0.0884 and demo[x][0] - demo[y][0] > 20)
            }
            if not pool:
                continue
            # Only edges induced by this target's second to fourth degree relatives.
            todo = pool.copy()
            groups = []
            while todo:
                stack = [min(todo)]
                component = set()
                while stack:
                    y = stack.pop()
                    if y not in todo:
                        continue
                    todo.remove(y)
                    component.add(y)
                    stack.extend(todo.intersection(adj[y]))
                groups.append(sorted(component))
            if len(groups) > 2:
                groups = [[min(pool, key=lambda y: (-adj[x][y], y))]]
                count["complex_reduced"] += 1
            labels = [x] + [f"G{i + 1}=" + ";".join(ys) for i, ys in enumerate(groups)]
            print(*labels, file=g)
            if demo[x][1] == 1:
                print(*labels, file=gx)
            count["surrogate_targets"] += 1
            for i, ys in enumerate(groups):
                for y in ys:
                    k = adj[x][y]
                    print(x, y, i, 2 if k >= 0.0884 else 3 if k >= 0.0442 else 4, sep="\t", file=pairs)
    write(o.w / "ped", (f"{x} {f} {m}" for x, (f, m) in ped.items()))
    write(o.w / "sibs", (f"{x} G1={y}" for x, y in sibs.items()))
    require(ped, "No usable duos/trios. Check KING IBS0 scale and age/sex coding.")
    count.update(
        {
            "chip_cohort": len(demo),
            "mz_removed_targets": len(mz),
            "siblings": len(sibs),
            "sibling_pairs": sum(map(len, sib.values())) // 2,
            "degree4_edges": sum(k < 0.0442 for d in adj.values() for k in d.values()) // 2,
        }
    )
    return dict(count)


def prepare_chip(o):
    people = read_psam(o.dir_in / "chrX.psam")
    (o.w / "ids").mkdir(exist_ok=True)
    for c in A + ["X"]:
        with (o.dir_in / f"chr{c}.psam").open() as src, (o.w / "ids" / c).open("w") as out:
            h = next(r for r in src if r.strip() and not r.startswith("##")).lstrip("#").split()
            i = h.index("IID")
            j = h.index("SEX") if "SEX" in h else None
            print("#IID SEX", file=out)
            for n, row in enumerate(src):
                v = row.split()
                if not v:
                    continue
                x = v[i] if v[i] in people else "excluded." + str(n)
                print(x, v[j] if j is not None else "0", file=out)
        d = read_psam(o.dir_in / f"chr{c}.psam")
        people = {x: s for x, s in people.items() if x in d and (s == "0" or d[x] in (s, "0"))}
    demo, qc = metadata(o, people)
    dump(o.w / "cohort.qc.json", qc)
    chip(o, demo)
    if not o.kinship:
        from king5 import prepare_plan

        prepare_plan(o)


def finish_king(o):
    from king5 import merge

    kin = o.kinship or merge(o)
    demo = {}
    with (o.w / "meta.tsv").open() as src:
        require(next(src).split()[:4] == ["eid", "ancestry", "age", "sex"], "Invalid meta.tsv header")
        for row in src:
            x, _, age, sex, _ = row.split("\t", 4)
            require(x not in demo, "Duplicate metadata ID")
            demo[x] = float(age), int(sex)
    check_bed(o.dir_king / "chip", demo)
    summary = families(o, demo, kin)
    summary.update(json.loads((o.w / "cohort.qc.json").read_text()))
    dump(o.w / "families.json", summary)
    print(summary)
