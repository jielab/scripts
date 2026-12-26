"""Reproduce the YGB directory layout with four artificial samples. No external data."""
import gzip
import hashlib
import os
from pathlib import Path
import struct
import json
import subprocess
import sys
from tempfile import TemporaryDirectory
import zlib

ROOT = Path(__file__).resolve().parents[2]
GEN = ROOT/"ygb/gen.sh"
CRYPT = ROOT/"0crypt/crypt.sh"
FULL = "autosome,X,XY,Y,MT"
AUTO = list(map(str,range(1,23)))
PEOPLE = ["1000001","1000002","1000003","-1"]
DIR = {"typ":"typ.bed🈲","hap":"hap.bgen🈲","imp":"imp.bgen🈲"}


def bgen(ch, sites, phased):
    def small(s):
        return struct.pack("<H",len(s)) + s.encode()
    # BGEN layout 2, eight-bit probabilities and embedded IDs.
    ids = b"".join(map(small,PEOPLE))
    header = struct.pack("<4I4sI", 28+len(ids), 20, len(sites), 4, b"bgen", 0x80000009)
    data = bytearray(header+struct.pack("<II",8+len(ids),4)+ids)
    for pos,vid,ref,alt in sites:
        data += small(vid)+small(vid)+small(ch)+struct.pack("<IH",pos,2)
        for x in (ref,alt):
            data += struct.pack("<I",len(x))+x.encode()
        prob = [255,0,0,0,255,255,0,0] if phased else [127,128,0,0,255,0,0,0]
        gt = struct.pack("<IH",4,2) + bytes([2,2,2,2,2,130,int(phased),8]+prob)
        block = zlib.compress(gt)
        data += struct.pack("<II",len(block)+4,len(gt))+block
    return data


def fixture(tmp):
    mt = os.environ.get("YGB_TEST_RCRS")
    if mt:
        mt = b"".join(Path(mt).read_bytes().splitlines()[1:]).upper()
        assert hashlib.md5(mt).hexdigest() == "c68f52674c9fb33aef52dcf399755519"
    root = tmp/"data"
    for name in DIR.values():
        (root/"37"/name).mkdir(parents=True)
    raw = root/"37"
    (raw/DIR["imp"]/"all.sample").write_bytes(b"intentionally ignored\n")
    for ch in AUTO+["X","XY","Y","MT"]:
        pos = {"X":200,"XY":61000,"Y":1000}.get(ch,1)
        label = {"X":"23","XY":"25","Y":"24","MT":"26"}.get(ch,ch)
        sites = [(pos,"rs1","A","G"), (pos+1,"rs1","A","G"),
                 (pos+2,".","A","G"), (pos+3,"rs2","A","AT")]
        stem = "chr"+ch
        d = raw/DIR["typ"]
        (d/(stem+".bed")).write_bytes(b"\x6c\x1b\x01"+b"\x4e"*4)
        (d/(stem+".bim")).write_text("".join(f"{label}\t{i}\t0\t{p}\t{r}\t{a}\n" for p,i,r,a in sites))
        (d/(stem+".fam")).write_bytes("".join(f"{x}  {x}\t0 0 {s} -9\r\n"
                                          for x,s in zip(PEOPLE,[2,1,2,0])).encode())
        for g in ("hap","imp"):
            if ch not in AUTO and (g=="hap" or ch not in ("X","XY")):
                continue
            d = raw/DIR[g]
            (d/(stem+".bgen")).write_bytes(bgen(ch,sites,g=="hap"))
            (d/(stem+".sample")).write_text("ID_1 ID_2 missing sex\n0 0 0 D\n"+
                "".join(f"{x} {x} 0  {s}\n" for x,s in zip(PEOPLE,[2,1,2,"NA"])))
    with gzip.open(tmp/"hg19ToHg38.over.chain.gz","wt") as chain:
        for i,ch in enumerate(AUTO+["X","Y"],1):
            n = 62000 if ch=="X" else 2000
            chain.write(f"chain 100 chr{ch} {n} + 0 {n} chr{ch} {n} + 0 {n} {i}\n{n}\n\n")
    for b,dna in ((37,"GACAT"),(38,"AGCAT")):
        with (tmp/f"{b}.fa").open("wb") as out, (tmp/f"{b}.fa.fai").open("w") as index:
            for ch in AUTO+["X","Y","MT"]:
                n = 62000 if ch=="X" else 2000
                seq = bytearray(b"A"*n)
                for bp in (1,200,1000,61000) if ch=="X" else (1,1000):
                    seq[bp-1:bp+4] = dna.encode()
                if ch == "MT" and mt:
                    seq, n = mt, len(mt)
                out.write(f">chr{ch}\n".encode())
                index.write(f"chr{ch}\t{n}\t{out.tell()}\t{n}\t{n+1}\n")
                out.write(seq+b"\n")
    (tmp/"key").write_bytes(b"synthetic key only")
    return root


def main():
    with TemporaryDirectory(prefix="ygb-test-") as name:
        base = Path(name)
        root = fixture(base)
        env = dict(os.environ,IMP_DATA=str(root),CRYPT_PYTHON=os.environ.get("CRYPT_PYTHON",sys.executable),
                   IMP_FASTA37=str(base/"37.fa"),IMP_FASTA38=str(base/"38.fa"),IMP_CHAIN_DIR=str(base),
                   ANALYSIS_ROOT=str(base/"analysis"), YGB_KEY=str(base/"key"))
        def run(*cmd, fail=False):
            r = subprocess.run(cmd,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            if bool(r.returncode) != fail:
                raise AssertionError(r.stdout[-2500:])
            return r.stdout

        raw = {g: root/"37"/d for g,d in DIR.items()}
        expected = {"typ":26, "hap":22, "imp":24}
        jobs = ("--submit","local","--cores","2","--memory-gb","2","--jobs-N","3")
        def crypt(g, chrom=FULL, dest=None, key=None, check=False, fail=False):
            return run("bash",CRYPT,"--dir-in",raw[g],"--gen-format","bed" if g=="typ" else "bgen",
                       "--dir-out",dest or raw[g],"--chr",chrom,"--key-file",key or base/"key",
                       *(["--check"] if check else []),fail=fail)

        def align(g, chrom=FULL, dest=None, samples=None, fail=False):
            return run(GEN,"ref-allele","--dir-in",raw[g],"--dir-out",dest or root/"37"/g,
                       "--gen-format","bed" if g=="typ" else "bgen",
                       *(["--ref-first"] if g=="typ" else []),
                       *(["--dir-samples",samples] if samples else []),
                       "--grch","37","--ref-fasta",base/"37.fa","--chr",chrom,*jobs,fail=fail)

        def target(g):
            return g if g == "typ" else g+".LIFT"

        def lift(g, chrom):
            return run(GEN,"lift-gen","--dir-in",root/"37"/g,"--dir-out",root/"38"/target(g),
                       "--chr",chrom,"--dir-runtime",base/"work","--source-fasta",base/"37.fa",
                       "--ref-fasta",base/"38.fa","--chain-file",base/"hg19ToHg38.over.chain.gz",*jobs)

        special = raw["imp"]/"all.sample"
        mark = special.stat()
        assert "Examples:" in run("bash",CRYPT,"-h")
        assert "Examples:" in run(GEN,"-h")
        assert "0crypt" in align("typ","1",fail=True)
        assert ".fam.raw" in crypt("typ","1",fail=True)
        assert not list(root.rglob("*.raw"))
        for g,d in raw.items():
            ext = "fam" if g=="typ" else "sample"
            for file in d.glob("chr*."+ext):
                file.rename(Path(str(file)+".raw"))
            count = expected[g]
            assert f"PASS {count} files" in crypt(g)
            assert f"PASS {count} files" in crypt(g,check=True)
            assert f"PASS {count} files" in crypt(g)
        assert special.read_bytes()==b"intentionally ignored\n" and special.stat().st_mtime_ns==mark.st_mtime_ns
        assert not list(special.parent.glob("*all.sample.*")) and not list(root.rglob("*.link"))
        assert len(list(root.rglob("*.raw")))==72
        fam = raw["typ"]/"chr1.fam"
        coded = fam.read_bytes().splitlines(keepends=True)
        assert b"1000001" not in fam.read_bytes() and coded[0].endswith(b"\t0 0 2 -9\r\n")
        assert coded[-1]==b"-1  -1\t0 0 0 -9\r\n"
        sample = raw["hap"]/"chr1.sample"
        assert sample.read_bytes().splitlines()[2].split()[1]==coded[0].split()[1]
        (base/"wrong").write_bytes(b"another test key")
        crypt("typ","1",key=base/"wrong",fail=True)
        assert "SKIP" in crypt("hap","X,XY,Y,MT")
        assert "SKIP" in align("hap","X,XY,Y,MT")
        bad = sample.read_bytes()
        sample.write_bytes(bad.replace(coded[0].split()[0],b"ZZZZZ"))
        assert "changed" in align("hap","1",fail=True)
        sample.write_bytes(bad)
        for g in ("typ","hap"):
            dest=base/"samples"/g
            original=raw[g]/("chr20.fam" if g=="typ" else "chr20.sample")
            original.unlink()
            crypt(g,"20",dest)
            assert not original.exists() and (dest/original.name).is_file()
            align(g,"20",base/"external"/g,dest)
            crypt(g,"20")
            assert original.read_bytes()==(dest/original.name).read_bytes()
        print("PASS: 26 + 22 + 24 coded files, separate sample directories, no .link or all.sample changes")
        for g in DIR:
            align(g)
            assert len(list((root/"37"/g/"ref_qc").glob("chr*/complete.json")))==expected[g]
        assert "Already verified" in align("typ","20")
        print("PASS: 72 FASTA-aligned chromosome sets including X, XY, Y and MT",flush=True)
        n = 72 if os.environ.get("YGB_TEST_RCRS") else 71
        selected = FULL if n == 72 else "autosome,X,XY,Y"
        for g in DIR:
            lift(g,selected)
            receipts = list((base/"work"/target(g)/"state").glob("chr*/complete.json"))
            assert len(receipts) == expected[g] - int(g=="typ" and n==71)
            selected_parts = ",".join(sorted(r.parent.name[3:] for r in receipts))
            check = run(GEN,"lift-gen","--check","--dir-in",root/"37"/g,"--dir-out",root/"38"/target(g),
                        "--dir-runtime",base/"work","--chr",selected_parts,"--deep","--final")
            assert f"verified={len(receipts)}/{len(receipts)}" in check,check
            for path in receipts:
                stem = path.parent.name
                assert (root/"37"/g/(stem+".psam")).read_bytes()==(root/"38"/target(g)/(stem+".psam")).read_bytes()
                info = json.loads(path.read_text())
                assert info["aligned"] and info["outputs"]
                qc = dict(x.split() for x in (path.parent/"qc.tsv").read_text().splitlines()[1:])
                assert int(qc["verified38"]) + int(qc["rejected38"]) == int(qc["rows"]) == 4
        assert "SKIP" in lift("hap","X,XY,Y,MT")
        check_file=root/"38/typ/chr20.pgen"
        before = check_file.stat()
        lift("typ","20")
        assert check_file.stat().st_ino == before.st_ino and check_file.stat().st_mtime_ns == before.st_mtime_ns
        for b in ("37","38"):
            for g in DIR:
                pre = root/b/(target(g) if b == "38" else g)/"chr20"
                assert not pre.with_suffix(".pgen").is_symlink()
                assert pre.with_suffix(".psam").read_text().splitlines()[1].split()[1] == coded[0].split()[1].decode()
                run("plink2","--pfile",pre,"--validate","--out",base/"check")
                run("plink2","--pfile",pre,"--export","vcf","id-paste=iid",
                    *(["vcf-dosage=DS-force"] if g=="imp" else []),"--out",base/"out")
                v = [x.split() for x in (base/"out.vcf").read_text().splitlines() if not x.startswith("#")]
                assert len(v)==(4 if b=="37" else 3)
                assert [x[2] for x in v[:2]]==["rs1","rs1"]
                assert v[0][3]==("G" if b=="37" else "A")
                if g=="hap":
                    assert v[0][9]==("1|0" if b=="37" else "0|1"),v[0]
                if g=="imp":
                    assert abs(float(v[0][9].split(":")[-1])-(1.498 if b=="37" else 0.502))<0.01,v[0]
        print(f"PASS: {n} simulated lift results, both REF swaps, phased GT, fractional DS, coded PSAM, restart")


if __name__ == "__main__":
    main()
