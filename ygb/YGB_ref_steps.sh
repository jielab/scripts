#!/usr/bin/env bash
# YGB · scripts_full_20261219.tar.gz
# One stage at a time. Run with bash. Do not source. No arguments prints usage.
if [[ ${BASH_SOURCE[0]} != "$0" ]]; then
    echo "Use bash YGB_ref_steps.sh <stage>" >&2
    return 2
fi
set -euo pipefail
W=/work/sph-huangj
S=$W/scripts
G=$W/data/gen/ygb
A=$W/analysis/ygb/gen
B=$G/before_ref
R=$W/data/annot/raf
C=${YGB_COUNT_CHR:-1-22,X}
IC=${YGB_IMPUTE_CHR:-$C}
[[ "$C" == 1-22,X || "$C" == 1-22 ]] || { echo "YGB_COUNT_CHR 只支持 1-22,X 或 1-22"; exit 1; }

if [[ $# -eq 0 || $1 == "-h" || $1 == "--help" ]]; then
    cat <<'HELP'
YGB GRCh37/38 | bash YGB_ref_steps.sh STAGE
  check       登录节点环境、空间、FASTA、输入列表
  ref         依次生成 37/{typ,hap,imp}.NEW，打印 REF 校正汇总
  switch      仅在 QC 已通过且相关作业均已停止后运行。备份旧 38 和 37 并启用新 37
  lift        生成独立的 38 文件，核对文件、样本和投影统计
  qc38        复查当前 38，仅读取文件
  acount      重建 37 和 38 的 .acount 和 .extract
  xy          可选，为独立 chrXY 保存计数及列表
  raf         生成 YGB 37、38 和 gnomAD 38 的 RAF 表
  prune       供 REGENIE Step 1 使用，生成两个版本的 typ.prune.*
  markers     固定 SNP 计数等位基因，重建 37 的 APOE、SNP 表并比较旧结果
  impute      提交插补到 38/imp1_ref，使用独立的 impute_ref 工作目录
  status      查看上述插补状态
默认使用 1-22,X。仅常染色体时可设 YGB_COUNT_CHR=1-22。
插补另可设 YGB_IMPUTE_CHR=2 或 YGB_IMPUTE_CHR=1-22,X,XY。
没有 all 模式。请逐步运行，遇到失败先查日志。
HELP
    exit 0
fi
[[ $# == 1 ]] || { echo "一次只能运行一个步骤" >&2; exit 2; }

ygb_ref_check() {
cd "$S/ygb"
grep -q 'ygb-independent-grch38-v1' f/hap_lift.py || { echo "请先安装独立 GRCh38 版本"; exit 1; }
command -v bsub
command -v python3
./install.sh env
df -h "$G" "$W/analysis"
du -sh "$G"/37/{typ,hap,imp}
for b in 37 38; do
    f="$W/data/gen/1hgp/$b/GRCH$b.fasta.gz"
    for p in "$f" "$f.fai" "$f.gzi"; do
        [[ -s "$p" ]] || { echo "缺文件 $p" >&2; exit 1; }
    done
    awk '$1=="chr20" || $1=="20" {print FILENAME, $1, $2}' "$f.fai"
done
test -s "$W/files/liftOver/hg19ToHg38.over.chain.gz"
f="$W/data/gen/1hgp/38/GRCH38.fasta.gz"
seq=$("$W/.conda/envs/ygb-impute/bin/samtools" faidx "$f" chr20:60001-60012 | tail -n +2 | tr -d '\r\n' | tr '[:lower:]' '[:upper:]')
echo "GRCh38 chr20:60001-60012 $seq"
[[ "$seq" == TGTTCAGTCGGG ]] || { echo "请检查 GRCh38 FASTA 和索引" >&2; exit 1; }
for d in typ hap imp; do
    ls -1 "$G/37/$d"/chr*.pgen | sed 's|.*/||' | sort -V | paste -sd ' ' -
done
bjobs || true
}

ygb_ref_align() {
cd "$S/ygb"
[[ ! -e "$B" && ! -L "$B" ]] || { echo "已存在 $B，先核对切换状态"; exit 1; }
for d in typ hap imp; do
    ./gen.sh ref-allele --gen-format pgen --grch 37 --chr all \
        --dir-in "$G/37/$d" --dir-out "$G/37/$d.NEW" \
        --submit hpc --cores 20 --wait TRUE
    echo "$d"
    cat "$G/37/$d.NEW/ref_qc/summary.tsv"
done
}

ygb_ref_switch() {
grep -q 'ygb-independent-grch38-v1' "$S/ygb/f/hap_lift.py" || { echo "请先安装独立 GRCh38 版本"; exit 1; }
python3 - "$G" "$B" "$C" <<'PY'
import json, os, sys
from pathlib import Path
g, back = map(Path, sys.argv[1:3])
groups = ("typ", "hap", "imp")
def require(ok, msg):
    if not ok:
        raise SystemExit(str(msg))
def stamp(p):
    st = p.stat()
    return [p.name, st.st_size, st.st_mtime_ns, st.st_ino]
require(back == g/"before_ref" and g.is_dir() and not os.path.lexists(back),
        f"请先核对路径及备份是否已存在 {back}")
for build in ("37","38"):
    require(not (g/build).is_symlink(), g/build)
for name in groups:
    src, new, old38 = g/"37"/name, g/"37"/(name+".NEW"), g/"38"/name
    for folder in (src, new, old38):
        if folder == old38 and not os.path.lexists(folder):
            continue
        require(folder.is_dir() and not folder.is_symlink()
                and folder.stat().st_dev == g.stat().st_dev
                and not (folder/".chm-imputation.json").exists(), folder)
    stems = {p.stem for p in src.glob("chr*.pgen")}
    expected = {"chr"+str(i) for i in range(1,23)}
    if name in ("hap","imp") and "X" in sys.argv[3].split(","):
        expected.add("chrX")
    require(expected <= stems, f"{src} 缺少 {sorted(expected - stems)}")
    for ext in ("pgen","pvar","psam"):
        require(stems == {p.stem for p in new.glob("chr*."+ext)}, f"{new} 文件集合异常 {ext}")
    require(stems == {p.stem for p in src.glob("chr*.psam")}
            and stems == {p.name.split(".pvar")[0] for p in src.glob("chr*.pvar*")
                          if p.name.endswith((".pvar",".pvar.zst"))}, f"原目录有不成套的 PFILE {src}")
    for pattern in ("*.acount","*.account","*.extract","typ.prune.*",".regenie-filter",".prep"):
        require(not any(new.glob(pattern)), f"{new} 有旧产物 {pattern}")
    require((new/"ref_qc/summary.tsv").is_file(), new)
    for stem in sorted(stems):
        qc = new/"ref_qc"/stem
        rec = json.loads((qc/"complete.json").read_text())
        q = rec["request"]
        require(q["build"] == "37" and q["mode"] == "pgen"
                and Path(q["source"]) == src.resolve()/stem, qc)
        for ext in ("pgen", "psam", "pvar", "pvar.zst", "pgen.pgi"):
            p = src/(stem+"."+ext)
            if p.exists():
                require(stamp(p) in q["inputs"], f"校正后输入已变 {p}")
        files = [new/(stem+"."+ext) for ext in ("pgen","psam","pvar","pgen.pgi")]
        require(all(p.is_file() and not p.is_symlink() and p.stat().st_size
                    for p in files[:3]), qc)
        require(sorted(rec["outputs"]) == sorted(stamp(p) for p in files if p.is_file()), qc)
    print("OK", src, len(stems))
back.mkdir()
(back/"37").mkdir()
(back/"38").mkdir()
moves = [(g/"38"/n,back/"38"/n) for n in groups if (g/"38"/n).exists()]
moves += [(g/"37"/n,back/"37"/n) for n in groups]
moves += [(g/"37"/(n+".NEW"),g/"37"/n) for n in groups]
done = []
try:
    for src, dst in moves:
        if os.path.lexists(dst):
            raise FileExistsError(dst)
        src.rename(dst)
        done.append((src,dst))
        print(src, "->", dst, flush=True)
except BaseException:
    for src, dst in reversed(done):
        if os.path.lexists(src):
            raise RuntimeError(f"回退时原路径已占用，停止并人工核对 {src} {dst}")
        dst.rename(src)
    raise
PY
}

ygb_ref_lift() {
cd "$S/ygb"
grep -q 'ygb-independent-grch38-v1' f/hap_lift.py || { echo "请先安装独立 GRCh38 版本"; exit 1; }
for d in typ hap imp; do
    test -s "$G/37/$d/ref_qc/summary.tsv"
    for p in "$G/37/$d"/chr*.pgen; do
        n=${p##*/}
        test -s "$G/37/$d/ref_qc/${n%.pgen}/complete.json"
    done
done
for d in typ hap imp; do
    ./gen.sh lift-gen --dir-in "$G/37/$d" --dir-out "$G/38/$d" \
        --chr all --cores 20 --memory-gb 80 --submit hpc --wait TRUE
done
}

ygb_ref_qc38() {
python3 - "$G" "$A" <<'PY'
import sys, json, os
from pathlib import Path
g, a = map(Path, sys.argv[1:])
keys = "rows verified38 rejected38 swapped reverse_complement target_ref_mismatch independent".split()
print("group", "chr", *keys, sep="\t")
for d in ("typ","hap","imp"):
    s, t = g/"37"/d, g/"38"/d
    stems = {p.stem for p in s.glob("chr*.pgen")}
    if not stems or any(stems != {p.stem for p in t.glob("chr*."+e)}
                        for e in ("pgen","psam","pvar")):
        sys.exit(f"37 与 38 文件集合不一致 {d}")
    for n in sorted(stems):
        files=[]
        for e in (".pgen",".psam",".pgen.pgi",".pvar"):
            p, q = s/(n+e), t/(n+e)
            if e == ".pgen.pgi" and not os.path.lexists(q):
                continue
            if q.is_symlink() or not q.is_file() or (p.exists() and q.samefile(p)):
                sys.exit(f"38 文件不独立或缺失 {q}")
            st=q.stat()
            files.append([str(q.resolve()),st.st_size,st.st_mtime_ns,st.st_ino])
        r = json.loads((s/"ref_qc"/n/"complete.json").read_text())
        for file,size,mtime,*_ in r["outputs"]:
            st=(s/file).stat()
            if (size,mtime) != (st.st_size,st.st_mtime_ns):
                sys.exit(f"37 文件已改变 {s/file}")
        f = a/"liftOver"/d/"state"/n/"qc.tsv"
        receipt = json.loads((f.parent/"complete.json").read_text())
        if receipt.get("method")!="ygb-independent-grch38-v1" or files!=receipt.get("outputs"):
            sys.exit(f"当前 38 文件与完成记录不一致 {t/n}")
        for item,size,mtime,ino in receipt["reports"]:
            st=Path(item).stat()
            if (size,mtime,ino)!=(st.st_size,st.st_mtime_ns,st.st_ino):
                sys.exit(f"QC 文件已改变 {item}")
        m = {k:int(v) for k,v in (line.split() for line in f.read_text().splitlines()[1:])}
        print(d,n,*(m[k] for k in keys),sep="\t")
        if (m["require_ref"] != 1 or m["independent"] != 1 or
            m["rows"] != r["counts"]["variants"] or
            m["samples"] != r["counts"]["samples"] or
            m["rows"] != m["verified38"] + m["rejected38"] or not m["verified38"]):
            sys.exit(f"请核查 {f}")
PY
}

ygb_ref_acount() {
cd "$S/gwas"
for b in 37 38; do
    ./gwas.sh acount --grch "$b" --chr "$C" --global-maf 0.0005 \
        --cores 20 --threads 4 --jobs 3 --memory-gb 80 \
        --submit hpc --replace TRUE --wait TRUE
    for c in {1..22} X; do
        if [[ "$c" == X && "$C" == 1-22 ]]; then continue; fi
        p="$G/$b/imp/chr$c"
        [[ -s "$p.acount" && -s "$p.extract" && ! -e "$p.account" ]] ||
            { echo "核对 $p 的计数文件或变异列表" >&2; exit 1; }
    done
    echo "GRCh$b"
    head -n 2 "$G/$b/imp/chr20.acount"
    head -n 3 "$G/$b/imp/chr20.extract"
done
}

ygb_ref_xy() {
if [[ -s "$G/37/imp/chrXY.pgen" && -s "$G/38/imp/chrXY.pgen" ]]; then
    mkdir -p "$A/xy"
    bsub -K -q 33 -n 10 -J ygb.xy -W 120:00 \
        -R 'span[hosts=1] rusage[mem=24GB/host]' \
        -o "$A/xy/%J.out" -e "$A/xy/%J.err" <<'LSF'
#!/bin/bash -l
set -euo pipefail
W=/work/sph-huangj
for b in 37 38; do
    p="$W/data/gen/ygb/$b/imp/chrXY"
    "$W/.conda/envs/ygb-impute/bin/plink2" --pfile "$p" \
        --nonfounders --freq counts --threads 10 --memory 16000 --out "$p"
    bash "$W/scripts/gwas/f/gwas.f.sh" extract "$p.acount" "$p.extract" 0.0005
done
LSF
    for b in 37 38; do
        test -s "$G/$b/imp/chrXY.acount"
        test -s "$G/$b/imp/chrXY.extract"
    done
elif [[ -e "$G/37/imp/chrXY.pgen" || -e "$G/38/imp/chrXY.pgen" ]]; then
    echo "只有一个版本找到 chrXY，请先核对 lift-gen" >&2
    exit 1
else
    echo "无独立 chrXY，跳过"
fi
}

ygb_ref_raf() {
cd "$S/gwas"
./format.sh make-raf --grch 37 --eaf-source ygb \
    --cores 20 --jobs 8 --memory-gb 80 --submit hpc --wait TRUE
./format.sh make-raf --grch 38 --eaf-source gnomad,ygb --gnomad-af AF \
    --cores 20 --jobs 6 --memory-gb 80 --submit hpc --wait TRUE
python3 - "$R" "$C" <<'PY'
import json, sys
from pathlib import Path
root = Path(sys.argv[1])
required = [str(i) for i in range(1,23)] + (["X"] if "X" in sys.argv[2] else [])
for sub in ("37/ygb","38/ygb","38/gnomad/AF"):
    missing, total = [], 0
    for ch in required:
        p = root/sub/("chr"+ch+".raf")
        if not all(f.is_file() and f.stat().st_size for f in
                   [p, Path(str(p)+".idx"), Path(str(p)+".json")]):
            missing.append(ch)
            continue
        q = json.loads(Path(str(p)+".json").read_text())["qc"]
        if q.get("EXPORTED",0) <= 0:
            missing.append(ch)
        total += q.get("EXPORTED",0)
        if ch == "20":
            print(sub,"chr20",q)
    print(sub, "EXPORTED",total,"missing/empty",missing)
    if missing:
        sys.exit("检查面板的输入染色体覆盖、AF/AN 字段和筛选统计")
PY
}

ygb_ref_prune() {
cd "$S/ygb"
for b in 37 38; do
    ./gen.sh prune --grch "$b" --chr 1-22 --cores 20 --threads 4 --jobs 3 \
        --memory-gb 80 --submit hpc --replace TRUE --wait TRUE
    for e in bed bim fam; do test -s "$G/$b/typ/typ.prune.$e"; done
done
}

ygb_ref_markers() {
cd "$S/ygb"
test -s "$W/phe/ygb/common/snp.lst"
mkdir -p "$A/snp"
python3 - "$B/37/imp/snp.raw.gz" "$W/phe/ygb/common/snp.lst" "$A/snp/counted_alleles.tsv" <<'PY'
import gzip, sys
from pathlib import Path
old, lst, dst = map(Path,sys.argv[1:])
names={}
for line in lst.read_text().splitlines():
    r=line.split()
    if not r or r[0].startswith("#") or r[0].upper() in {"SNP","RSID","ID","VARIANT"}:
        continue
    for name in r[:2]:
        if name in names and names[name]!=r[0]:
            sys.exit(f"歧义别名 {name}")
        names[name]=r[0]
counts={}
if old.is_file():
    with gzip.open(old,"rt") as stream:
        for col in stream.readline().split():
            name,_,a=col.rpartition("_")
            if name in names and a:
                counts[names[name]]=a
for rs,a in (("rs601338","G"),("rs17580","T"),("rs28929474","C")):
    if rs not in names:
        sys.exit(f"snp.lst 缺少 phe.R 需要的 {rs}")
    if counts.get(rs,a)!=a:
        print("注意，原表和 phe.R 的计数等位基因不同",rs,counts[rs],a)
    counts[rs]=a
dst.write_text("".join(f"{k}\t{v}\n" for k,v in counts.items()))
print("固定计数等位基因",len(counts),dst)
PY
./gen.sh apoe --dir-gen "$G/37" --cores 20 --submit hpc --wait TRUE
./gen.sh snp --dir-gen "$G/37" --data imp --export-allele "$A/snp/counted_alleles.tsv" \
    --cores 20 --submit hpc --wait TRUE
test -s "$G/37/hap/apoe.hap"
test -s "$G/37/imp/snp.raw.gz"
if [[ -s "$B/37/hap/apoe.hap" ]]; then
    if cmp -s "$B/37/hap/apoe.hap" "$G/37/hap/apoe.hap"; then
        echo "APOE 完全相同"
    else
        echo "APOE 有差异或读取失败，请按 IID 核查"
    fi
else
    echo "无旧 APOE 表可比较"
fi
python3 - "$B/37/imp/snp.raw.gz" "$G/37/imp/snp.raw.gz" <<'PY'
import gzip, sys
from pathlib import Path
old, new = map(Path,sys.argv[1:])
with gzip.open(new,"rt") as f:
    header = f.readline().strip().split()
    print("新表头", *header)
    for rs in ("rs601338_G","rs17580_T","rs28929474_C"):
        if not any(x == rs or x.endswith("."+rs) for x in header):
            print("注意，需核对计数等位基因",rs)
if not old.is_file():
    print("无旧 SNP 表可比较，请核对新表头和原始参数")
    sys.exit(0)
with gzip.open(old,"rb") as a, gzip.open(new,"rb") as b:
    while True:
        x,y = a.read(1048576),b.read(1048576)
        if x != y:
            print("SNP 解压内容有差异，请按 IID 和计数等位基因核对")
            break
        if not x:
            print("SNP 解压内容完全相同")
            break
PY
}

ygb_ref_impute() {
cd "$S/ygb"
./install.sh run
export IMP_WORK="$A/impute_ref"
export IMP_OUT_DIR="$G/38/imp1_ref"
./impute.sh run --chr "$IC" --submit hpc --threads 20 \
    --dir-in "$G/38/hap" --dir-conc "$G/38/imp/chr" --format-conc pgen \
    --dir-out "$IMP_OUT_DIR"
}

ygb_ref_status() {
cd "$S/ygb"
export IMP_WORK="$A/impute_ref"
export IMP_OUT_DIR="$G/38/imp1_ref"
./impute.sh status --chr "$IC" --dir-out "$IMP_OUT_DIR"
}

case "$1" in
    check)   ygb_ref_check ;;
    ref)     ygb_ref_align ;;
    switch)  ygb_ref_switch ;;
    lift)    ygb_ref_lift; ygb_ref_qc38 ;;
    qc38)    ygb_ref_qc38 ;;
    acount)  ygb_ref_qc38; ygb_ref_acount ;;
    xy)      ygb_ref_qc38; ygb_ref_xy ;;
    raf)     ygb_ref_qc38; ygb_ref_raf ;;
    prune)   ygb_ref_qc38; ygb_ref_prune ;;
    markers) ygb_ref_markers ;;
    impute)  ygb_ref_qc38; ygb_ref_impute ;;
    status)  ygb_ref_status ;;
    *) echo "未知步骤 $1，请用 bash YGB_ref_steps.sh --help" >&2; exit 2 ;;
esac
