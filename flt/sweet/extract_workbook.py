import zipfile,re,csv,sys
from lxml import etree as E
from pathlib import Path
z=zipfile.ZipFile(sys.argv[1]); out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def rows(f):
 tail=b''
 while True:
  chunk=f.read(1024*1024)
  if not chunk:break
  chunks=(tail+chunk).split(b'</row>');tail=chunks.pop()
  for item in chunks:yield item[item.index(b'<row '):]+b'</row>'
def cells(s):
 node=E.fromstring(s); return {re.match('[A-Z]+',c.get('r')).group(): ''.join(c.itertext()) for c in node}
for i in [1,3,4,5,7,9,10,11,12,13,15]:
 w=None
 with z.open(f'xl/worksheets/sheet{i}.xml') as f,(out/f'S{i:02}.csv').open('w') as fo:
  for n,s in enumerate(rows(f)):
   if n==0:
    h=cells(s);w=csv.DictWriter(fo,fieldnames=list(h.values()));w.writeheader();continue
   if b'>edu<' not in s:continue
   if i!=1 and not re.search(rb'>G(?:738|855)<',s):continue
   d={h[k]:v for k,v in cells(s).items() if k in h};w.writerow(d)
 print(i,flush=True)
