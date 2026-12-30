"""Materialize independent, sorted GRCh38 YGB PFILEs from REF-aligned GRCh37."""
import argparse
import fcntl
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path

from lift_layout import EXTS, archive_previous_view, publish_pfile, recover
from project import Reference, batches, chromosome, part
from ref_allele import check_build, plink_code, sample_ids, matches_alignment_fasta
from workflow_lock import flock

PRIMARY = {"chr"+c for c in [*map(str, range(1, 23)), "X", "Y", "MT"]}
DNA = re.compile(r"[ACGT]+")
RC = str.maketrans("ACGT", "TGCA")
METHOD = "ygb-independent-grch38-v1"
REPORTS = ("qc.tsv", "rejected.tsv.gz", "mapping.tsv.gz", "plink.log")


def companion(prefix, ext):
    return prefix.parent / (prefix.name + "." + ext)


def signatures(files):
    return [[str(p.resolve(strict=True)), p.stat().st_size, p.stat().st_mtime_ns, p.stat().st_ino] for p in files]


def read_header(reader, out):
    for line in reader:
        if not line.startswith(("##contig=", "##reference=", "##assembly=")):
            out.write(line)
        if not line.startswith("##"):
            cols = line.split()
            if cols[:5] != ["#CHROM", "POS", "ID", "REF", "ALT"]:
                raise ValueError("Expected a PLINK PVAR header")
            return cols
    raise ValueError("Empty PVAR")


def chrom_order(label):
    code = plink_code(label)
    if code.isdecimal():
        return int(code) * 10
    return {"PAR1":225, "X":230, "PAR2":235, "Y":240, "XY":250, "MT":260}[code]


def source_interval(row, source, group, stem, info):
    label, bp, _, ref, alt = row[:5]
    chrom, code = chromosome(label), plink_code(label)
    if stem in ("chrX", "chrXY"):
        if code not in ({"X"} if stem == "chrX" else {"XY","PAR1","PAR2"}):
            raise ValueError(f"{stem}: unexpected chromosome {label}")
    start = int(bp)-1
    alleles = [ref, *alt.split(",")]
    if chrom not in PRIMARY or start < 0:
        return "invalid_source_position"
    if not all(DNA.fullmatch(a) for a in alleles) or len(alleles) != len(set(alleles)):
        return "invalid_alleles"
    end = start + len(ref)
    seq = source.sequence(chrom)
    if seq[start:end] != ref.encode():
        return "source_ref_mismatch"
    if info is not None:
        for tag in row[info].split(";"):
            if tag.startswith("END=") and tag != f"END={end}":
                return "unresolved_end"
    region = None
    if chrom == "chrX":
        region = part("37", start+1)
        if (region != part("37", end) or (code=="XY" and region=="X")
                or (code in ("PAR1","PAR2") and region!=code)
                or (code=="X" and region!="X")):
            return "invalid_source_par"
    indel = any(len(a) != len(ref) for a in alleles)
    if indel and chrom != "chrMT" and (not start or end >= len(seq)):
        return "missing_indel_flank"
    return chrom, start, end, alleles, region, indel


def lift_intervals(items, tmp, chain):
    """Use unique BED6 mappings. For indels, lift both outside flanks separately."""
    bed, mapped, failed = (tmp/name for name in ("input.bed","mapped.bed","reject.bed"))
    with bed.open("w") as out:
        for i,item in enumerate(items):
            if isinstance(item,str) or item[0] == "chrMT":
                continue
            chrom, start, end, _, _, indel = item
            intervals = ((start-1,start),(end,end+1)) if indel else ((start,end),)
            for j,(a,b) in enumerate(intervals):
                print(chrom,a,b,2*i+j,0,"+",sep="\t",file=out)
    hits = {}
    if bed.stat().st_size:
        subprocess.run([os.environ.get("LIFTOVER_BIN","liftOver"), "-multiple", "-noSerial",
                        "-minMatch=1", bed, chain, mapped, failed], check=True, stdout=subprocess.DEVNULL)
        with mapped.open() as f:
            for line in f:
                ch, start, end, idx, _, strand = line.split()[:6]
                idx = int(idx)
                hits[idx] = None if idx in hits else (ch,int(start),int(end),strand)
    return hits


def orient(item, hits, i, target):
    chrom, start, end, alleles, region, indel = item
    seq = target.sequence(chrom)
    if chrom == "chrMT":
        strand = "+"
    else:
        which = (2*i,2*i+1) if indel else (2*i,)
        if any(idx not in hits for idx in which):
            return "unmapped"
        if any(hits[idx] is None for idx in which):
            return "multiple_mappings"
        mapped = [hits[idx] for idx in which]
        strand = mapped[0][3]
        if strand not in ("+","-") or any(x[0]!=chrom or x[3]!=strand for x in mapped):
            return "inconsistent_mapping"
        if indel:
            if any(b-a != 1 for _,a,b,_ in mapped):
                return "invalid_flanks"
            left,right = mapped if strand=="+" else mapped[::-1]
            start,end = left[2],right[1]
        else:
            _, start,end,_ = mapped[0]
            if end-start != len(alleles[0]):
                return "span_changed"
        if strand == "-":
            alleles = [a.translate(RC)[::-1] for a in alleles]
    if start < 0 or end <= start or end > len(seq) or end-start > max(map(len,alleles)):
        return "invalid_target_span"
    ref = seq[start:end].decode()
    if ref not in alleles:
        return "target_ref_mismatch"
    idx = alleles.index(ref)
    # Reverse-complementing a padded indel puts its anchor on the right.
    # Restore a left anchor while preserving allele indices, including all ALTs.
    if strand=="-" and indel:
        while len({a[-1] for a in alleles})==1:
            if min(map(len,alleles))==1:
                if not start:
                    return "missing_target_anchor"
                start -= 1
                pad = seq[start:start+1].decode()
                if pad not in "ACGT":
                    return "missing_target_anchor"
                alleles = [pad+a for a in alleles]
            alleles = [a[:-1] for a in alleles]
        while min(map(len,alleles))>1 and len({a[0] for a in alleles})==1:
            start += 1
            alleles = [a[1:] for a in alleles]
    if not seq.startswith(alleles[idx].encode(),start):
        return "target_ref_mismatch"
    if region and (part("38", start+1)!=region or part("38", start+len(alleles[idx]))!=region):
        return "target_par_changed"
    return start+1, alleles, idx, strand


def project_rows(args, src, work, sources, stats):
    source,target = sources
    same_mt = None
    with (companion(src,"pvar").open() as inp, (work/"projected.pvar").open("w") as out,
          (work/"refs").open("w") as refs, (work/"labels").open("w") as labels,
          gzip.open(work/"rejected.tsv.gz","wt",compresslevel=1) as rejected):
        header = read_header(inp,out)
        info = header.index("INFO") if "INFO" in header else None
        print("ROW37","CHROM","POS37","ID","REF37","ALT37","REASON",sep="\t",file=rejected)
        for block in batches(inp):
            rows = [line.split() for line in block]
            if any(len(row)!=len(header) for row in rows):
                raise ValueError(f"{src}: PVAR row disagrees with header")
            items = [source_interval(row,source,args.group,src.name,info) for row in rows]
            hits = lift_intervals(items,work,args.chain)
            for i,(row,item) in enumerate(zip(rows,items)):
                stats["rows"] += 1
                num = stats["rows"]
                tmp_id = f"v{num:012d}"
                label,bp,name,ref,alt = row[:5]
                row[2] = tmp_id
                if not isinstance(item,str):
                    stats["verified37"] += 1
                    if item[0]=="chrMT":
                        if same_mt is None:
                            mt = source.sequence("chrMT")
                            same_mt = (hashlib.md5(mt).hexdigest()=="c68f52674c9fb33aef52dcf399755519"
                                       and mt==target.sequence("chrMT"))
                        if not same_mt:
                            item = "nonidentical_mt"
                result = item if isinstance(item,str) else orient(item,hits,i,target)
                if isinstance(result,str):
                    # Negative positions are temporary PLINK exclusions only. The
                    # input PVAR still has exactly one row per original PGEN row.
                    row[1] = "-1"
                    stats[result] += 1
                    print(num,label,bp,name,ref,alt,result,sep="\t",file=rejected)
                else:
                    pos,alleles,idx,strand = result
                    want = alleles[idx]
                    row[1],row[3],row[4] = str(pos),alleles[0],",".join(alleles[1:])
                    if info is not None and "END=" in row[info]:
                        row[info] = ";".join(f"END={pos+len(want)-1}" if x.startswith("END=") else x
                                             for x in row[info].split(";"))
                    print(tmp_id,want,sep="\t",file=refs)
                    print(chrom_order(label),pos,tmp_id,name,bp,strand,idx,",".join(alleles),sep="\t",file=labels)
                    stats["verified38"] += 1
                    stats["swapped"] += idx != 0
                    stats["reverse_complement"] += strand=="-"
                    stats["indel"] += item[5]
                    stats["multiallelic"] += len(alleles)>2
                    if item[4]:
                        stats["verified38_"+item[4]] += 1
                print(*row,sep="\t",file=out)
    stats["rejected38"] = stats["rows"]-stats["verified38"]
    if not stats["verified38"]:
        raise ValueError(f"No verified GRCh38 records for {src}: {dict(stats)}. Previous data unchanged.")


def restore_ids(work, dest, target, stats):
    # Sort the compact metadata on disk in exactly PLINK --sort-vars ascii order.
    with (work/"sorted").open("w") as out:
        subprocess.run(["sort","--parallel=1","-S","256M","-T",work,"-k1,1n","-k2,2n","-k3,3",work/"labels"],
                       env={**os.environ,"LC_ALL":"C"},stdout=out,check=True)
    count=0
    with ((dest/"data.pvar").open() as inp, (dest/"38.pvar").open("w") as out,
          (work/"sorted").open() as labels, gzip.open(work/"mapping.tsv.gz","wt",compresslevel=1) as audit):
        read_header(inp,out)
        print("ROW38","ROW37","CHROM","POS37","POS38","ID","STRAND","REF38_INDEX_IN_37","INDEX38_TO_37",
              sep="\t",file=audit)
        for count, (line,meta) in enumerate(zip_longest(inp,labels),1):
            if not line or not meta:
                raise ValueError("PLINK changed the retained variant count")
            rank,pos,tmp_id,name,bp,strand,idx,allele_csv = meta.rstrip("\n").split("\t")
            row=line.split()
            alleles=allele_csv.split(",")
            new=[row[3],*row[4].split(",")]
            if (row[2]!=tmp_id or row[1]!=pos or chrom_order(row[0])!=int(rank)
                    or new[0]!=alleles[int(idx)] or sorted(new)!=sorted(alleles)
                    or int(pos)<1 or not target.sequence(chromosome(row[0])).startswith(new[0].encode(),int(pos)-1)):
                raise ValueError(f"PLINK output or GRCh38 REF check failed at row {count}, {tmp_id}")
            row[2]=name
            print(*row,sep="\t",file=out)
            print(count,int(tmp_id[1:]),row[0],bp,pos,name,strand,idx,",".join(str(alleles.index(a)) for a in new),
                  sep="\t",file=audit)
    if count != stats["verified38"]:
        raise ValueError("Incomplete GRCh38 PVAR")
    (dest/"data.pvar").unlink()


def make_generation(args, src, work, dest):
    stats = Counter(require_ref=1,independent=1)
    refs = [Reference(path) for path in (args.source_fasta,args.target_fasta)]
    for fa,build in zip(refs,("37","38")):
        check_build(fa,build)
    project_rows(args,src,work,refs,stats)
    refs[0]._sequence = None
    command = [args.plink2,"--pgen",companion(src,"pgen"),"--psam",companion(src,"psam"),
               "--pvar",work/"projected.pvar","--ref-allele","force",work/"refs","2","1",
               "--sort-vars","ascii","--indiv-sort","none","--make-pgen","pvar-cols=xheader,maybequal,maybefilter,maybeinfo",
               "--threads",str(args.threads),"--memory",str(args.memory),"--out",dest/"data"]
    subprocess.run(command, check=True)
    shutil.copyfile(dest/"data.log",work/"plink.log")
    n=0
    for n,(a,b) in enumerate(zip_longest(sample_ids(companion(src,"psam")), sample_ids(dest/"data.psam")),1):
        if a!=b:
            raise ValueError(f"Sample order changed at row {n}")
    if not n:
        raise ValueError("Empty PSAM")
    stats["samples"]=n
    # Retain every original phenotype and sample field in a new physical file.
    shutil.copyfile(companion(src,"psam"),dest/"data.psam")
    restore_ids(work,dest,refs[1],stats)
    keys = ("rows","samples","verified37","verified38","rejected38","swapped","reverse_complement",
            "indel","multiallelic","verified38_X","verified38_PAR1","verified38_PAR2",
            "independent","require_ref","source_ref_mismatch","target_ref_mismatch")
    (work/"qc.tsv").write_text("metric\tcount\n"+"".join(
        f"{k}\t{stats[k]}\n" for k in [*keys,*sorted(set(stats)-set(keys))]))


def output_stamps(src, prefix):
    files=[]
    for ext in EXTS:
        p=companion(prefix,ext)
        if ext=="pgen.pgi" and not os.path.lexists(p):
            continue
        if (p.is_symlink() or not p.is_file() or not p.stat().st_size
                or (companion(src,ext).exists() and p.samefile(companion(src,ext)))):
            return None
        files.append(p)
    return signatures(files)


def publish(args):
    data, group, stem, runtime = args.data, args.group, args.stem, args.runtime
    src = data/"37"/group/stem
    expected = group if group == "typ" else group + ".LIFT"
    target = args.output_group or expected
    if target != expected:
        raise ValueError(f"Invalid lift destination: {group} -> {target}")
    output = data/"38"/target/stem
    if output.parent.is_symlink():
        raise ValueError(f"Refusing linked output directory: {output.parent}")
    if (output.parent/".ygb_phase.json").exists() or (output.parent/(stem+".phase.json")).exists():
        raise ValueError(f"Protected phased hap directory at {output.parent}. Use the archived YGB release for comparison.")
    if (output.parent/".chm-imputation.json").exists():
        raise ValueError(f"Refusing to replace phased imputation at {output.parent}")
    for folder in (output.parent.resolve(),runtime.resolve()):
        if folder.is_relative_to((data/"37").resolve()):
            raise ValueError(f"Output and runtime must be outside build 37: {folder}")
    state = runtime/target/"state"/stem
    state.mkdir(parents=True,exist_ok=True)
    output.parent.mkdir(parents=True,exist_ok=True)
    raw = [companion(src,ext) for ext in ("pvar","pgen","psam")]
    if companion(src,"pgen.pgi").is_file():
        raw.append(companion(src,"pgen.pgi"))
    aligned = src.parent/"ref_qc"/stem/"complete.json"
    if not aligned.is_file():
        raise ValueError(f"Run gen.sh ref-allele for GRCh37 first and retain {aligned}")
    metadata=json.loads(aligned.read_text())
    if (metadata["request"]["build"]!="37" or sorted(item[:3] for item in metadata["outputs"])!=
            sorted([p.name,p.stat().st_size,p.stat().st_mtime_ns] for p in raw)):
        raise ValueError(f"Stale GRCh37 alignment at {src}. Check ref_qc before lift-gen.")
    request = metadata["request"]
    if not matches_alignment_fasta(args.source_fasta, request):
        raise ValueError(f"GRCh37 FASTA or index differs from the ref-allele input for {src}")
    args.plink2 = shutil.which(os.environ.get("PLINK2_BIN") or "plink2")
    if not args.plink2:
        raise FileNotFoundError("plink2")
    refs = [args.source_fasta,args.target_fasta]
    deps = [*raw,aligned,*refs,*(Path(str(r)+".fai") for r in refs),args.chain,
            Path(__file__), Path(__file__).with_name("project.py"),Path(__file__).with_name("ref_allele.py"),
            Path(__file__).with_name("lift_layout.py"),Path(__file__).resolve().parents[2]/"0f/ref_alleles.py"]
    deps.extend(Path(str(r)+".gzi") for r in refs if str(r).endswith((".gz",".bgz",".bgzf")))
    tools = [args.plink2,os.environ.get("LIFTOVER_BIN","liftOver"),"sort"]
    if any(str(r).endswith((".gz",".bgz",".bgzf")) for r in refs):
        tools.append("samtools")
    for name in tools:
        binary=shutil.which(name)
        if not binary:
            raise FileNotFoundError(name)
        deps.append(Path(binary))
    with ExitStack() as stack:
        lock=stack.enter_context((state/"lock").open("a"))
        flock(lock,fcntl.LOCK_EX)
        recover(output.parent,stem)
        stamps=signatures(deps)
        key=hashlib.sha256(METHOD.encode()+json.dumps(stamps).encode()).hexdigest()
        receipt=state/"complete.json"
        last=json.loads(receipt.read_text()) if receipt.is_file() else {}
        before=output_stamps(src,output)
        if (before and last.get("inputs")==key and last.get("outputs")==before
                and all((state/name).is_file() for name in REPORTS)
                and last.get("reports")==signatures([state/name for name in REPORTS])):
            print(f"Already complete: {output}.pvar; QC {state}/qc.tsv",flush=True)
            return
        sidecars=[companion(output,x) for x in ("acount","account","extract","afreq")]
        if any(os.path.lexists(p) for p in sidecars) or (group=="typ" and (output.parent/"typ.prune.bed").exists()):
            raise ValueError(f"Old derived files in {output.parent}. Back up the old dataset directory before rebuilding.")
        work=Path(stack.enter_context(tempfile.TemporaryDirectory(dir=state)))
        # Stage the large PGEN on the output mount. No cross-volume copy on publication.
        dest=Path(stack.enter_context(tempfile.TemporaryDirectory(dir=output.parent,prefix=f".{stem}.build-")))
        make_generation(args,src,work,dest)
        if signatures(deps)!=stamps:
            raise ValueError(f"Input changed during lift-gen: {src}")
        if not receipt.exists():
            archive_previous_view(output.parent,stem,state,data,runtime/"legacy")
        publish_pfile(src,dest,output.parent)
        result=output_stamps(src,output)
        if not result:
            raise ValueError(f"Incomplete or linked GRCh38 output {output}")
        for name in REPORTS:
            os.replace(work/name,state/name)
        record=dict(method=METHOD,inputs=key,aligned=signatures([aligned]),outputs=result,reports=signatures([state/x for x in REPORTS]))
        (work/"done").write_text(json.dumps(record,indent=2)+"\n")
        os.replace(work/"done",receipt)
    print(f"Materialized: {output}.pgen; QC {state}/qc.tsv", flush=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("data", "source-fasta", "target-fasta", "chain", "runtime"):
        parser.add_argument("--"+option, type=Path, required=True)
    for option in ("threads", "memory"):
        parser.add_argument("--"+option, type=int, required=True)
    parser.add_argument("--group", choices=["hap", "typ", "imp"], required=True)
    parser.add_argument("--output-group", choices=["hap.LIFT", "typ", "imp.LIFT"])
    parser.add_argument("--stem", required=True)
    args = parser.parse_args()
    args.data = args.data.resolve(strict=True)
    args.runtime = args.runtime.resolve()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.stem):
        raise ValueError(f"Invalid PFILE basename: {args.stem}")
    publish(args)


if __name__ == "__main__":
    main()
