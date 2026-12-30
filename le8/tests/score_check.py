"""Exercise the score-file contract with a tiny PLINK stand-in. No YGB data, R or PLINK needed."""
from types import SimpleNamespace
from pathlib import Path
import sys,tempfile,pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"f"))
from pqtl_score import make_scores

def test(w):
    (w/'chr1.pvar').write_text('#CHROM POS ID REF ALT\n1 4 rs1 G A\n1 7 rs2 T C\n')
    (w/'rsid38.tsv').write_text('rsID CHR BP38 REF ALT\nrs1 1 4 G A\nrs2 1 7 T C\n')
    (w/'fg').write_text('rs1 G .5\nrs2 C 1.5\n')
    (w/'op').write_text('CHR BP38 EA NEA BETA rsID\n1 4 A G .2 rs1\n1 7 C T .3 rs2\n')
    (w/'ad').write_text('SNP P\nrs1 9e-6\nrs2 1e-3\n')
    (w/'weights.tsv').write_text('source\tprotein\tplatform\tbuild\tfile\tformat\nOmicsPred\tMAN2B2\tOlink\t38\top\tstandard\nFinnGen\tFG1\tLDpred\t38\tfg\trsid3\n')
    tool=w/'testplink'
    tool.write_text("""#!/usr/bin/env python3
import sys
args=sys.argv
def opt(k):return args[args.index(k)+1]
path=opt('--out')
h=open(opt('--score'))
keys=h.readline().split()[2:]
rows=[s.split() for s in h]
assert opt('--score-col-nums')==('3' if len(keys)==1 else '3-'+str(len(keys)+2))
with open(path+'.sscore.vars','w') as f:
    for vid,ea,*row in rows:
        assert {'rs1':'A','rs2':'C'}[vid]==ea
        print(vid,file=f)
with open(path+'.sscore','w') as f:
    print('#IID',*[k+'_SUM' for k in keys],sep=chr(9),file=f)
    for iid,v in [('002',{'rs1':0,'rs2':1}),('001',{'rs1':2,'rs2':0})]:
        print(iid,*[sum(float(r[i+2])*v[r[0]] for r in rows) for i in range(len(keys))],sep=chr(9),file=f)
""")
    tool.chmod(0o700)
    o=SimpleNamespace(pfile=w,plink=str(tool),cores=1,min_match=.8,batch=2,ad_gwas=w/'ad')
    d=pd.DataFrame(index=['001','002','003'])
    z,a=make_scores(o,d,w,w/'weights.tsv')
    assert z['FinnGen'].iloc[:,0].tolist()[:2]==[-1,1.5]
    assert z['OmicsPred'].iloc[:,0].tolist()[:2]==[.4,.3]
    assert z['ADfiltered'].iloc[:,0].tolist()[:2]==[0,.3]
    assert all(x.iloc[2].isna().all() for x in z.values())
    assert a.matched.tolist()==[2,1,2]
    print("PASS allele direction, reordered IDs, missing genotype, AD exclusion, FinnGen rsID map and batch columns")
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as w:test(Path(w))
