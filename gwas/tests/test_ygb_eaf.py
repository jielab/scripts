"""Small offline regression test. Run on a compute node with Python, g++, bgzip, tabix."""
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import tempfile

ENTRY=Path(__file__).resolve().parents[1]/"format.sh"


def lines(path):
    with gzip.open(path,"rt") as f:
        return list(csv.reader(f,delimiter="\t"))


def run(root):
    data=root/"data"
    common=data/"gwas/main/common"
    source=data/"gen/ygb/38/imp"
    source.mkdir(parents=True)
    analysis=root/"analysis"
    sentinels=root/"markers"
    sentinels.write_text("ID\tNAME\tCHR\t37\t38\nrs1\ta\t1\t90\t100\nrs2\tb\t1\t91\t101\n")
    env=dict(os.environ,GWAS_WORKER="1",SCRIPT_CONSOLE_PASSTHROUGH="1",submit="local",SUBMIT="local",
             GWAS_ANALYSIS_ROOT=str(analysis),GWAS_DATA_ROOT=str(data),
             CHECK_GRCH_SNP_LIST=str(sentinels),GWAS_YGB_PVAR=str(source),
             GWAS_YGB_CACHE=str(root/"vcf"),GWAS_CLEAN_COMP_THREADS="1",
             GWAS_PLAN_PYTHON=os.sys.executable,GWAS_RUNTIME_ENV="")
    for k in ("LSB_JOBID","LSB_DJOB_NUMPROC","GWAS_TRAIT_SCOPE"):
        env.pop(k,None)

    def call(*args,fail=False):
        cmd=["bash",str(ENTRY),"add-eaf","--submit","local","--label","main",
             "--grch","38","--jobs","2","--run-cmd","TRUE",*args]
        status=subprocess.run(cmd,env=env,cwd=root,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        assert (status.returncode!=0)==fail,status.stdout
        tsv="main.common.eaf"+("-audit" if "--audit-only" in args else "")+".tsv"
        with (analysis/"format"/tsv).open() as f:
            return {row["GWAS"]:row for row in csv.DictReader(f,delimiter="\t")}

    def pvar(c,rows):
        with (source/f"chr{c}.pvar").open("w") as f:
            print('##INFO=<ID=AF,Number=A,Type=Float,Description="Mean nonmissing imputed haplotype ALT probability">',file=f)
            print("#CHROM","POS","ID","REF","ALT","INFO",sep="\t",file=f)
            for pos,r,a,z in rows:
                print(c,pos,f"chr{c}:{pos}:{r}:{a}",r,a,
                      f"INFO=0.15;OTHER_AF=0.90;AF={z};NHAP=10000",sep="\t",file=f)

    def make(tag,rows):
        path=common/tag/"gwas"/(tag+".gz")
        path.parent.mkdir(parents=True,exist_ok=True)
        with gzip.open(path,"wt") as f:
            print("SNP CHR POS EA NEA EAF N BETA SE P Log10P NEFF".replace(" ","\t"),file=f)
            for line in rows:print(line.replace(" ","\t"),file=f)
        Path(str(path)+".grch").write_text("38\n")
        return path

    pvar("1",[(100,"A","G","0.1234567"),(101,"A","G","0.1234567"),(102,"A","T","0.6"),
              (103,"A","C","."),(104,"G","A","0.4"),(104,"G","T","0.4"),(105,"AC","A","0.812345"),
              (106,"A","G","0.09"),(107,"A","G,C","0.11,0.22")])
    pvar("20",[(60181,"A","G","3.61686434e-05")])
    pvar("XY",[(20000,"G","T","0.30"),(155900000,"T","C","0.90")])
    pvar("X",[(3000000,"T","C","0.67")])
    tail=" 1330249 0.002796087302001188 0.0047 0.5535 0.234565 927713.52"
    rows=[v+tail for v in ("rs1 1 100 G A NA","rs2 1 101 A G NA","rs3 1 102 A T .",
          "rs4 1 103 C A NA","rs5 1 104 A G NA","rs6 1 105 A AC NA","rs7 1 106 A C NA",
          "rs8 1 106 A G 0.88888888","rs9 1 200 C T NA","rs10 20 60181 G A NA",
          "rs11 23 20000 T G NA","rs12 23 3000000 T C NA","rs13 23 155900000 C T NA",
          "rs14 24 1993 T C NA")]
    rows.append("rs15 24 2000 T C 0.34567891 100 -0.000000012345678 0.00000047 1.234567e-401 400.111116 50")
    rows.append("rs16 24 2001 T C 0.2 100 -0.005555 0.123456 0.0001 4.0 51")
    src=make("mdd",rows)
    clean=make("outside.config.AFR",[rows[7]])
    before=src.read_bytes()
    old=lines(src)
    clean_before=clean.stat().st_mtime_ns
    # No missing cells: no directory scan or AF library, even without PVARs.
    call("--gwas","outside.config.AFR","--dir-ygb",str(root/"empty"))
    assert not (root/"vcf").exists()
    out=call("--audit-only","TRUE")
    assert out["mdd"]["missing_before"]=="13" and out["mdd"]["filled"]=="7"
    assert src.read_bytes()==before and "outside.config.AFR" in out
    cache=root/"vcf/chr1.af.vcf.gz"
    cache_stamp=cache.stat().st_mtime_ns
    assert Path(str(cache)+".tbi").exists()
    out=call()
    assert cache.stat().st_mtime_ns==cache_stamp
    assert out["mdd"]["remaining"]=="6" and out["outside.config.AFR"]["Status"]=="UNCHANGED"
    assert clean.stat().st_mtime_ns==clean_before
    assert (Path(out["mdd"]["Backup"])/"mdd.gz.bak").read_bytes()==before
    assert subprocess.check_output(["tabix","-l",str(src)],text=True).splitlines()==["1","20","23","24"]
    new=lines(src)
    assert len(new)==len(old) and new[0]==old[0]
    for x,y in zip(old,new):
        assert x[:5]+x[6:]==y[:5]+y[6:]
    assert [x[5] for x in new[1:15]]==["0.12346","0.87654",".","NA","NA","0.81235","NA",
                                        "0.88888888","NA","0.00004","0.3","0.33","0.9","NA"]
    t=src.stat().st_mtime_ns
    assert call()["mdd"]["Status"]=="UNCHANGED" and src.stat().st_mtime_ns==t
    call("--gwas","mdd","--round-existing","TRUE")
    rounded=lines(src)
    assert rounded[1][7:]==["0.0028","0.0047","0.5535","0.23457","927713.52"]
    assert rounded[15][7:]==["-1.23457e-08","4.7e-07","1.2346e-401","400.11112","50"]
    assert rounded[16][7:10]==["-0.00556","0.12346","0.0001"]
    call("--gwas","mdd","--palindromic","forward")
    assert lines(src)[3][5]=="0.4"
    meta=json.loads((src.parent.parent/"qc/mdd.ygb.json").read_text())
    assert meta["proxy_total"]==8
    for tag,bad in (("unsorted",rows[1::-1]),("build37",["rs1 1 90 G A NA"+tail,"rs2 1 91 G A NA"+tail]),
                    ("badwidth",[rows[0],rows[1]+" extra"])):
        broken=make(tag,bad)
        orig=broken.read_bytes()
        assert call("--gwas",tag,fail=True)[tag]["Status"]=="FAILED"
        assert broken.read_bytes()==orig
    no_col=make("without_col",[rows[0],"rs45 1 107 G A NA"+tail])
    cells=lines(no_col)
    with gzip.open(no_col,"wt") as f:
        for row in cells:
            print(*row[:5],*row[6:],sep="\t",file=f)
    out=call("--gwas","without_col")
    assert out["without_col"]["multiallelic"]=="1"
    assert [r[-1] for r in lines(no_col)]==["EAF","0.12346","NA"]
    assert lines(no_col)[1][:-1]==cells[1][:5]+cells[1][6:]
    pvar("1",[(100,"A","G","0.5")])
    call("--gwas","outside.config.AFR")
    assert cache.stat().st_mtime_ns==cache_stamp  # complete trait never loads the changed panel
    call("--gwas","mdd","--audit-only","TRUE")
    assert cache.stat().st_mtime_ns!=cache_stamp
    print("PASS: YGB cache, orientation, rounding, unchanged files, backups, audit and rejection cases")


if __name__=="__main__":
    with tempfile.TemporaryDirectory(prefix="gwas-eaf-test-") as tmp:
        run(Path(tmp))
