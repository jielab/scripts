"""Verify and publish numeric results in the analysis tree."""
import os, json, hashlib
from pathlib import Path

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<20), b''):h.update(chunk)
    return h.hexdigest()

def receipt(root,tag):
    return root/(tag+'Run.json')

def seal(path,tag,**fields):
    outputs={p.name:sha(p) for p in sorted(path.iterdir()) if p.is_file() and p!=receipt(path,tag)}
    if not outputs:raise ValueError('No files in '+str(path))
    if tag=='Source' and 'source_sha256' not in fields:
        fields['source_sha256']=hashlib.sha256(json.dumps(outputs,sort_keys=True).encode()).hexdigest()
    receipt(path,tag).write_text(json.dumps(dict(**fields,outputs=outputs),indent=2)+'\n')

class Folder:
    """Only members of a checked receipt can be used, even if old files remain."""
    def __init__(self,path,tag):
        self.path=path
        f=receipt(path,tag)
        self.meta=json.loads(f.read_text())
        self.names=set(self.meta['outputs'])|{f.name}
        for n,h in self.meta['outputs'].items():
            if Path(n).name!=n or sha(path/n)!=h:raise ValueError('Manifest mismatch '+str(path/n))
    def namelist(self):return sorted(self.names)
    def read(self,n):
        if n not in self.names:raise KeyError(n)
        return (self.path/n).read_bytes()
    def open(self,n):
        import io
        return io.BytesIO(self.read(n))
    def close(self):pass

def publish(staged,dest,tag):
    # Preserve unrelated files. Publish receipt last. Readers hold the same lock.
    dest.mkdir(parents=True,exist_ok=True)
    files=sorted(staged.iterdir(),key=lambda p:p==receipt(staged,tag))
    for item in files:
        if not item.is_file():raise ValueError(str(item))
        os.replace(item,dest/item.name)
