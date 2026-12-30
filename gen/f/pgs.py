"""Resolve GWAS weights and align a single GRCh38 score to YGB before PLINK."""
import argparse
import gzip
import math
import re
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))
from pgs_match_ids import open_pvar

NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
BASES = re.compile(r"[ACGT]+")
PANEL = ("EUR", "AFR", "EAS", "SAS", "AMR", "AFA", "HIS")


def nonempty(path):
    return path.is_file() and path.stat().st_size > 0


def resolve(a, trait):
    common = Path(a.gwas_root) / a.gwas_set / "common"
    directory = Path(a.directory.replace("{Y}", trait)) if a.directory else common
    # Both the common/ root and a specific trait directory are valid overrides.
    root = directory if not a.directory or directory.name == "common" else None
    folder = root / trait if root else directory
    tag = folder.name if folder.name.startswith(trait + ".") else trait
    if a.file:
        path = Path(a.file.replace("{Y}", trait))
        src = path if path.is_absolute() else folder / path
    elif a.format == "cojo":
        src = folder / "gwas" / (tag + ".jma.cojo")
    elif a.format == "top":
        src = folder / (tag + ".top")
        if not src.exists():
            candidates = [x for x in (folder/(tag+".top.gz"), folder/"gwas"/(tag+".top"),
                                        folder/"gwas"/(tag+".top.gz")) if x.exists()]
            if len(candidates) > 1:
                raise ValueError(f"{trait}: multiple top files, specify --weight-file")
            if candidates:
                src = candidates[0]
    else:
        src = folder / "gwas" / (tag + ".csx.gz")
        if not root and folder.name == trait and not src.exists() and not (src.parent/".brics-publish").exists():
            root = folder.parent
        if root and not trait.endswith((".ALL", *("."+x for x in PANEL))):
            pooled = root / (trait+".ALL") / "gwas" / (trait+".ALL.csx.gz")
            if pooled.exists() or (pooled.parent / ".brics-publish").exists():
                src = pooled
            elif not src.exists():
                # A sole ancestry-labelled PRS-CS-auto export is also valid.
                choices = [root / (trait+"."+p) / "gwas" / (trait+"."+p+".csx.gz") for p in PANEL]
                found = [x for x in choices if x.exists()]
                if len(found) > 1:
                    raise ValueError(f"{trait}: multiple panels without .ALL, select --weight-file explicitly")
                if found:
                    src = found[0]
                else:
                    raise ValueError(f"{trait}: missing CSx weights. Checked {pooled} and {src}")
    if re.search(r"[.]ref([.]gz|[.]bgz)?$", src.name, re.I):
        raise ValueError(f"{trait}: retired .ref weights. Use a .top file with CHR SNP EA BETA.")
    if not nonempty(src) or any(ch in str(src.absolute()) for ch in "\t\n\r"):
        raise ValueError(f"{trait}: missing, empty or invalid weight file: {src}")
    if a.format == "csx" and (src.parent / ".brics-publish").exists():
        raise ValueError(f"{trait}: unfinished BRiCS publication in {src.parent}")
    return src.absolute()


def reader(path):
    return (gzip.open if path.suffix.lower() in (".gz", ".bgz", ".bgzf") else open)(
        path, "rt", encoding="utf-8-sig")


def columns(header, fmt):
    names = [s.upper().lstrip("#") for s in header.split()]

    def get(*aliases, required=True):
        for name in aliases:
            if names.count(name) > 1:
                raise ValueError(f"duplicate weight column {name}")
            if name in names:
                return names.index(name)
        if required:
            raise ValueError(f"{fmt} requires {'/'.join(aliases)}")
    result = dict(chrom=get("CHR", "CHROM", "CHROMOSOME", "CHR_NAME"),
                  snp=get("SNP", "RSID", "ID", "VARIANT_ID", "VARIANT_IDS", required=fmt!="csx"),
                  build=get("BUILD", "GRCH", required=False))
    if fmt == "csx":
        result.update(target=get("TARGET_ID", required=False), ea=get("A1"), other=get("A2"),
                      beta=get("BETA"), offset=get("OFFSET", required=False),
                      pos=get("BP38", required=False), ref=get("REF38", required=False),
                      alt=get("ALT38", required=False))
        if result["target"] is None and result["snp"] is None:
            raise ValueError("csx requires TARGET_ID or SNP")
    elif fmt == "cojo":
        result.update(ea=get("REFA"), beta=get("BJ"), pos=get("BP", "POS", required=False))
    else:
        result.update(ea=get("EA", "A1", "EFFECT_ALLELE", "REFA"),
                      beta=get("BETA", "EFFECT_WEIGHT", "BJ"),
                      other=get("NEA", "A2", "OTHER_ALLELE", required=False),
                      pos=get("BP38", "BP", "POS", required=False))
    return {key: index for key, index in result.items() if index is not None}


def chromosome(s):
    c = s.upper().removeprefix("CHR")
    c = {"23":"X", "24":"Y", "25":"XY", "PAR1":"XY", "PAR2":"XY"}.get(c,c)
    if c not in ("X", "XY", "Y") and not (c.isdigit() and 1 <= int(c) <= 22):
        raise ValueError("invalid chromosome")
    return str(int(c)) if c.isdigit() else c


def parse_row(fields, idx, fmt):
    row = {key:fields[i] for key,i in idx.items()}
    c = chromosome(row["chrom"])
    snp = row.get("target", row.get("snp"))
    ea, other = row["ea"].upper(), row.get("other", "").upper()
    beta, offset = float(row["beta"]), float(row.get("offset", 0))
    pos = int(row["pos"]) if "pos" in row else 0
    if row.get("build","38").upper() not in {"38","GRCH38","HG38"}:
        raise ValueError("expected GRCh38 weights")
    if (not snp or any(ch.isspace() for ch in snp) or snp.upper() in {".", "NA", "NAN"}
            or not BASES.fullmatch(ea) or not all(map(math.isfinite, (beta, offset)))):
        raise ValueError("invalid ID, effect allele, coefficient or offset")
    if "pos" in row and pos <= 0:
        raise ValueError("invalid GRCh38 position")
    if fmt=="csx" and (not other or c in ("X","XY","Y") or row.get("alt",ea).upper()!=ea
                       or row.get("ref",other).upper()!=other):
        raise ValueError("expected autosomal BRiCS weights with A1=ALT38 and A2=REF38")
    # BRiCS can retain a source-build ID in the lifted panel. Its BP38 and
    # explicit target alleles are authoritative. Never parse that ID as BP38.
    coord = [] if fmt == "csx" and pos else snp.split(":")
    if len(coord)==4 and coord[1].isdigit() and all(BASES.fullmatch(a.upper()) for a in coord[2:]):
        ref,alt = (a.upper() for a in coord[2:])
        physical = lambda x: "X" if x=="XY" else x
        if (physical(chromosome(coord[0]))!=physical(c) or (pos and int(coord[1])!=pos)
                or ea not in (ref,alt) or (other and {ea,other}!={ref,alt})):
            raise ValueError("coordinate ID conflicts with weight metadata")
        pos = int(coord[1])
        other = alt if ref==ea else ref
    if other and (not BASES.fullmatch(other) or ea==other):
        raise ValueError("invalid second allele")
    return c,snp,pos,ea,other or ".",beta,offset


def split_weights(path, fmt, tmp):
    handles = {}
    try:
        with reader(path) as fh:
            header = next(fh, "")
            idx = columns(header,fmt)
            ncol = len(header.split())
            tabular = header.count("\t") == ncol - 1
            for line, text in enumerate(fh,2):
                if not text.strip():
                    continue
                try:
                    fields = text.rstrip("\n\r").split("\t") if tabular else text.split()
                    if len(fields)!=ncol:
                        raise ValueError(f"expected {ncol} columns, found {len(fields)}")
                    c,*values = parse_row(fields,idx,fmt)
                except (ValueError, IndexError) as e:
                    raise ValueError(f"{path}:{line}: {e}") from e
                if c not in handles:
                    handles[c] = (tmp/c).open("w")
                print(*values, sep="\t", file=handles[c])
    finally:
        for h in handles.values():
            h.close()
    if not handles:
        raise ValueError(f"{path}: no weight records")
    return sorted(handles, key=lambda c:int(c) if c.isdigit() else 99)


def align_chrom(chrom, folder, source, fmt, out, audit, rejected):
    """Require matching alleles. Never substitute a nearby variant or infer strand."""
    prefix = folder/("chr"+chrom)
    pvar = Path(str(prefix)+".pvar")
    if not nonempty(pvar):
        pvar = Path(str(pvar)+".zst")
    for p in (pvar,Path(str(prefix)+".pgen"),Path(str(prefix)+".psam")):
        if not nonempty(p):
            raise ValueError(f"missing YGB input: {p}")
    records, by_id, by_pos = [], defaultdict(list), defaultdict(list)
    with source.open() as fh:
        for text in fh:
            snp,pos,ea,other,beta,off = text.split()
            n = len(records)
            by_id[snp].append(n)
            if pos!="0" and other!=".":
                by_pos[pos].append(n)
            records.append((snp,pos,ea,other,beta,off))
    # Only index requested variants. PVAR can be tens of millions of rows.
    hits = defaultdict(set)
    with open_pvar(pvar) as fh:
        for text in fh:
            if text.startswith("#"):
                continue
            ch,pos,ident,ref,alt = text.split(None,5)[:5]
            if ident=="." or (pos not in by_pos and ident not in by_id) or "," in alt:
                continue
            if chromosome(ch)!=chrom and not (chrom=="XY" and chromosome(ch)=="X"):
                continue
            ref,alt=ref.upper(),alt.upper()
            for i in (*by_id.get(ident,()),*by_pos.get(pos,())):
                sid,bp,ea,other,_,_ = records[i]
                if bp!="0" and bp!=pos:
                    continue
                if ea not in (ref,alt) or (other!="." and {ea,other}!={ref,alt}):
                    continue
                if fmt=="csx" and (ea!=alt or other!=ref):
                    continue
                hits[i].add(ident)
    selected = defaultdict(list)
    misses = 0
    for i,row in enumerate(records):
        ids = hits.get(i,())
        if len(ids)!=1:
            print(chrom,row[0],"ambiguous" if ids else "not_matched",sep="\t",file=rejected)
            misses+=1
        else:
            selected[next(iter(ids))].append(row)
    offsets, identical, conflicts = [], 0, 0
    for ident, rows in selected.items():
        effects = {(r[2],float(r[4]),float(r[5])) for r in rows}
        if len(effects)>1:
            conflicts+=len(rows)
            for r in rows:
                print(chrom,r[0],"conflicting_weight",sep="\t",file=rejected)
            continue
        for r in rows[1:]:
            print(chrom,r[0],"identical_scoring_row",sep="\t",file=rejected)
            identical+=1
        ea,beta,off = next(iter(effects))
        print(chrom,ident,ea,beta,sep="\t",file=out)
        offsets.append(off)
    shift=math.fsum(offsets)
    print(chrom,len(records),len(offsets),misses,identical,conflicts,shift,sep="\t",file=audit)
    print(f"[PGS] chr{chrom} matched {len(offsets)}/{len(records)} offset={shift}",file=sys.stderr)
    return len(offsets),shift


def prepare(a):
    source = Path(a.file)
    sig = lambda p: (p.stat().st_ino,p.stat().st_size,p.stat().st_mtime_ns)
    start=sig(source)
    if a.format=="csx" and (source.parent/".brics-publish").exists():
        raise ValueError("BRiCS publication in progress")
    with tempfile.TemporaryDirectory(dir=a.work) as td:
        tmp=Path(td)
        chroms=split_weights(source,a.format,tmp)
        if start!=sig(source):
            raise ValueError("weight file changed while reading")
        with (a.work/"aligned.tsv").open("w") as out, (a.work/"match.tsv").open("w") as audit, \
                (a.work/"excluded.tsv").open("w") as rejected:
            print("CHR","SNP","EA","BETA",sep="\t",file=out)
            print("CHR","INPUT","MATCHED","UNMATCHED","IDENTICAL","CONFLICT","OFFSET",sep="\t",file=audit)
            print("CHR","SNP","REASON",sep="\t",file=rejected)
            amounts=[align_chrom(c,a.panel,tmp/c,a.format,out,audit,rejected) for c in chroms]
    if start != sig(source) or (a.format == "csx" and (source.parent / ".brics-publish").exists()):
        raise ValueError("weight file changed during alignment")
    if not sum(n for n,_ in amounts):
        raise ValueError("no unambiguous variants match the GRCh38 panel")
    print(math.fsum(s for _,s in amounts))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("resolve","prepare"))
    parser.add_argument("--format",choices=("top","cojo","csx"),required=True)
    parser.add_argument("--file",default="")
    parser.add_argument("--directory",default="")
    parser.add_argument("--gwas-root")
    parser.add_argument("--gwas-set",default="main")
    parser.add_argument("--traits")
    parser.add_argument("--panel",type=Path)
    parser.add_argument("--work",type=Path)
    a=parser.parse_args()
    if a.action=="prepare":
        return prepare(a)
    traits=a.traits.split(",")
    if not NAME.fullmatch(a.gwas_set) or not all(NAME.fullmatch(x) for x in traits) or len(set(traits))!=len(traits):
        raise ValueError("invalid GWAS set or empty, repeated or invalid trait name")
    if len(traits)>1:
        if a.file and "{Y}" not in a.file:
            raise ValueError("--weight-file for multiple traits must contain {Y}")
        if a.directory and "{Y}" not in a.directory and Path(a.directory).name!="common":
            raise ValueError("for multiple traits, specify common/ or a --dir-weight-file containing {Y}")
    errors=[]
    for t in traits:
        try:
            path=resolve(a,t)
            with reader(path) as fh:
                columns(next(fh,""),a.format)
            print(t,path,sep="\t")
        except (ValueError,OSError,EOFError) as e:
            errors.append(str(e) if str(e).startswith(t + ":") else f"{t}: {e}")
    if errors:
        raise ValueError("\n".join(errors))


if __name__=="__main__":
    try:
        main()
    except (ValueError,OSError,OverflowError,EOFError,RuntimeError) as err:
        sys.exit(f"PGS error: {err}")
