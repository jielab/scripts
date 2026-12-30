"""Use the SHAPEIT5 phase from gen/phase.sh. Resolve only Mendelian-informative transmissions."""

import gzip
import hashlib
import json
import os
from collections import Counter

import numpy as np
import pgenlib
from poe import dump, require, write


def samples(o, c):
    # Keep original PGEN row numbers. Do not use the row order of X to read XY.
    sexes = {}
    with (o.dir_king / "chip.fam").open() as f:
        for line in f:
            _, iid, _, _, sex, _ = line.split()
            require(sex in ("1", "2") and iid not in sexes, "Invalid KING FAM")
            sexes[iid] = int(sex)
    pos = {}
    with (o.dir_in / f"chr{c}.psam").open() as f:
        h = next(row for row in f if row.strip() and not row.startswith("##")).lstrip("#").split()
        col = h.index("IID")
        sx = h.index("SEX") if "SEX" in h else None
        n = 0
        for row in f:
            fields = row.split()
            if not fields:
                continue
            iid = fields[col]
            if iid in sexes:
                require(iid not in pos, f"chr{c}: duplicate KING IID")
                val = fields[sx].upper() if sx is not None else "0"
                sex = {"1": 1, "M": 1, "MALE": 1, "2": 2, "F": 2, "FEMALE": 2}.get(val, 0)
                require(
                    sex == sexes[iid] or (not sex and val in ("0", ".", "NA", "-9")),
                    f"chr{c}: sex disagrees with KING",
                )
                pos[iid] = n
            n += 1
    require(n > 0 and pos, f"chr{c}: no KING matches")
    return n, pos, sexes


def variants(o, c):
    """GRCh38 primary X coordinates. Keep the two PARs separate even in one chrXY file."""
    path = o.dir_in / f"chr{c}.pvar"
    rows = []
    prev = 0
    seen = set()
    with path.open() as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            label, bp, vid, ref, alt = line.split()[:5]
            label = label.removeprefix("chr")
            bp = int(bp)
            seg = "PAR1" if 10001 <= bp <= 2781479 else "PAR2" if 155701383 <= bp <= 156030895 else "X"
            expected = ("X", "23") if c == "X" else ("XY", "25", seg)
            require(
                label in expected
                and ((c == "X" and 2781479 < bp < 155701383) or (c == "XY" and seg in ("PAR1", "PAR2"))),
                f"Unexpected chr{c} locus {label}:{bp}",
            )
            require(
                bp >= prev
                and (bp, ref, alt) not in seen
                and ref != alt
                and "," not in alt
                and ref not in ("", ".")
                and alt not in ("", "."),
                f"chr{c}: invalid variant {bp}",
            )
            seen.add((bp, ref, alt))
            rows.append((seg, bp, vid, ref, alt))
            prev = bp
    for seg in ["X"] if c == "X" else ["PAR1", "PAR2"]:
        require(sum(v[0] == seg for v in rows) >= 2, f"chr{c}: fewer than two {seg} markers")
    return rows


def transmissions(child, father, mother, hemi):
    """1 if H0 is maternal, 0 if H1 is maternal, -1 unresolved and -2 Mendelian error.
    Parents are 0/1/2 ALT counts (-1 unknown). A hemizygous father is encoded 0 or 2.
    """
    a, b = child.T
    mat0 = (mother < 0) | (mother == 1) | (mother == 2 * a)
    mat1 = (mother < 0) | (mother == 1) | (mother == 2 * b)
    pat0 = (father < 0) | (father == 1) | (father == 2 * a)
    pat1 = (father < 0) | (father == 1) | (father == 2 * b)
    forward, reverse = mat0 & pat1, mat1 & pat0
    votes = np.full(len(a), -1, np.int8)
    known = ~hemi & (a != b) & (forward != reverse)
    votes[known] = forward[known]
    votes[np.where(hemi, ~mat0, ~(forward | reverse))] = -2
    return votes


def calls(o, c, n, rows, ix, male):
    # pgenlib requires strictly ascending subset indices. Reorder explicitly after reading.
    order = np.argsort(ix)
    inverse = np.argsort(order)
    subset = np.asarray(ix, np.uint32)[order]
    values = np.empty(2 * len(ix), np.int32)
    flags = np.empty(len(ix), np.uint8)
    with pgenlib.PgenReader(
        os.fsencode(o.dir_in / f"chr{c}.pgen"), raw_sample_ct=n, variant_ct=len(rows), sample_subset=subset
    ) as reader:
        for j, (_, bp, *_) in enumerate(rows):
            reader.read_alleles_and_phasepresent(j, values, flags)
            gt = values.reshape(-1, 2)[inverse]
            het = gt[:, 0] != gt[:, 1]
            require(
                not np.any((gt < 0) | (gt > 1)) and not np.any(het & (flags[inverse] == 0)),
                f"chr{c}:{bp}: missing or unphased genotype",
            )
            if c == "X":
                require(not np.any(het & male), f"chrX:{bp}: male non-PAR heterozygote")
            yield gt


def phase_sex(o, c):
    """Work only on families here. Export the cohort once autosomal eligibility is fixed."""
    from handoff import digest, file_set

    d = o.w / "phase" / c
    d.mkdir(parents=True, exist_ok=True)
    source = file_set(o.dir_in, c)
    n, pos, sex = samples(o, c)
    rows = variants(o, c)
    pedigree = {}
    with (o.dir_king / "ped").open() as ped:
        for line in ped:
            iid, father, mother = line.split()
            require(iid not in pedigree and iid in pos, f"chr{c}: repeated or absent pedigree child")
            for parent, code in ((father, 1), (mother, 2)):
                require(
                    parent == "NA" or (parent in pos and sex[parent] == code),
                    f"chr{c}: invalid pedigree parent",
                )
            pedigree[iid] = (father, mother)
    require(pedigree, "No KING pedigree")
    children = sorted(pedigree)
    ids = sorted(set(children) | {p for parents in pedigree.values() for p in parents if p != "NA"})
    idx = {x: i for i, x in enumerate(ids)}
    ch = np.array([idx[x] for x in children])
    fa, mo = np.array([[idx.get(p, -1) for p in pedigree[x]] for x in children]).T
    male = np.array([sex[x] == 1 for x in ids])
    hemi = male[ch] & (c == "X")
    # One signed byte per site and child. No orientation is propagated between markers.
    with (d / "transmission.bin").open("wb") as dst:
        for gt in calls(o, c, n, rows, [pos[x] for x in ids], male):
            alt = gt.sum(1)
            votes = transmissions(
                gt[ch], np.where(fa < 0, -1, alt[fa]), np.where(mo < 0, -1, alt[mo]), hemi
            )
            dst.write(votes.tobytes())
    require(source == file_set(o.dir_in, c), f"chr{c}: input changed during processing")
    dump(
        d / "sex.json",
        {
            "children": children,
            "source": source,
            "markers": len(rows),
            "digest": digest(d / "transmission.bin"),
        },
    )


def export_sex(o, c, prefix, ids):
    """Preserve the original phased allele order. Write site-specific calls and sex-aware QC."""
    from handoff import digest, file_set

    d = o.w / "phase" / c
    spec = json.loads((d / "sex.json").read_text())
    children = spec["children"]
    evidence = d / "transmission.bin"
    require(
        spec["source"] == file_set(o.dir_in, c) and spec["digest"] == digest(evidence),
        f"chr{c}: family phase inputs changed",
    )
    n, pos, sex = samples(o, c)
    require(
        ids and len(set(ids)) == len(ids) and all(x in pos for x in ids),
        f"chr{c}: missing or duplicate eligible IID",
    )
    rows = variants(o, c)
    require(
        len(rows) == spec["markers"] and evidence.stat().st_size == len(children) * len(rows),
        f"chr{c}: truncated transmission matrix",
    )
    male = np.array([sex[x] == 1 for x in ids])
    ix = {x: i for i, x in enumerate(ids)}
    members = [(i, ix[x]) for i, x in enumerate(children) if x in ix]
    cols = np.array([i for i, _ in members], dtype=int)
    target = np.array([i for _, i in members], dtype=int)
    write(prefix.with_suffix(".psam"), ["#IID\tSEX"] + [f"{x}\t{sex[x]}" for x in ids])
    stats = {}
    typed = np.zeros(len(ids), bool)
    expected = hashlib.sha256()
    with (
        prefix.with_suffix(".pvar").open("w") as pv,
        evidence.open("rb") as mat,
        gzip.open(prefix.with_suffix(".transmissions.tsv.gz"), "wt", compresslevel=3) as out,
        pgenlib.PgenWriter(
            os.fsencode(prefix.with_suffix(".pgen")),
            len(ids),
            variant_ct=len(rows),
            nonref_flags=False,
            hardcall_phase_present=True,
        ) as writer,
    ):
        print("##assembly=GRCh38\n#CHROM\tPOS\tID\tREF\tALT", file=pv)
        print("segment\tpos38\tREF\tALT\teid\tp_h0_mat", file=out)
        stream = calls(o, c, n, rows, [pos[x] for x in ids], male)
        for (seg, bp, vid, ref, alt), gt in zip(rows, stream, strict=True):
            print(c, bp, vid, ref, alt, sep="\t", file=pv)
            pairs = np.ascontiguousarray(gt.ravel(), dtype=np.int32)
            expected.update(pairs)
            writer.append_alleles(pairs, all_phased=True)
            vote = np.frombuffer(mat.read(len(children)), np.int8)[cols]
            known = np.flatnonzero(vote >= 0)
            typed[target[known]] = True
            counts = stats.setdefault(seg, Counter())
            counts.update(
                markers=1,
                informative=len(known),
                mendel_errors=int((vote == -2).sum()),
                hets=int((gt[:, 0] != gt[:, 1]).sum()),
            )
            for j in known:
                print(seg, bp, ref, alt, ids[target[j]], int(vote[j]), sep="\t", file=out)
    # A homozygous diploid PGEN pair represents the single male X copy, exactly as in gen/phase.sh.
    observed = hashlib.sha256()
    pairs = np.empty(2 * len(ids), np.int32)
    flags = np.empty(len(ids), np.uint8)
    with pgenlib.PgenReader(os.fsencode(prefix.with_suffix(".pgen"))) as reader:
        require(
            reader.get_raw_sample_ct() == len(ids) and reader.get_variant_ct() == len(rows),
            "PGEN count mismatch",
        )
        for j in range(len(rows)):
            reader.read_alleles_and_phasepresent(j, pairs, flags)
            require(not np.any((pairs[::2] != pairs[1::2]) & (flags == 0)), "PGEN phase lost")
            observed.update(pairs)
    require(
        observed.digest() == expected.digest() and spec["source"] == file_set(o.dir_in, c),
        f"chr{c}: phased allele readback mismatch or changed source",
    )
    with prefix.with_suffix(".call.tsv").open("w") as f:
        print("eid\tp_h0_mat\tmethod\tploidy", file=f)
        for i, x in enumerate(ids):
            if c == "X" and male[i]:
                print(x, 1, "maternal_X", 1, sep="\t", file=f)
            else:
                print(x, "NA", "site_only" if typed[i] else "unresolved", 2, sep="\t", file=f)
    return {
        "source": spec["source"],
        "segments": stats,
        "male": int(male.sum()),
        "female": int((~male).sum()),
        "pedigree_children": len(members),
        "site_resolved_people": int(typed.sum()),
        "scope": "typed_sites_only",
        "phase_readback": True,
    }
