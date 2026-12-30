"""Publish one flat, locked paper directory. Do not absorb unrelated files."""
from contextlib import contextmanager
from pathlib import Path
import datetime,fcntl,json,os,shutil,tempfile
from trait_runner import receipt

@contextmanager
def release(o):
    root=o.analysis_root
    root.mkdir(exist_ok=True,parents=True)
    dst=root/'paper'
    with (root/'.paper.lock').open('a') as lock,tempfile.TemporaryDirectory(dir=root,prefix='.paper-') as stage:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        new=Path(stage)/'new';new.mkdir()
        yield new
        record=receipt(o,'le8','paper')
        record['managed']=sorted(x.name for x in new.iterdir())+['run.json']
        (new/'run.json').write_text(json.dumps(record,default=str,indent=2))
        prev=None
        if dst.exists():
            if dst.is_symlink():raise ValueError('Refusing to replace symlinked paper root')
            current=dst/'run.json'
            owned=set()
            if current.is_file():
                r=json.loads(current.read_text())
                if r.get('project')=='le8' and r.get('unit')=='paper':owned=set(r.get('managed',[]))
            for f in dst.iterdir():
                if f.name=='distal' and (f/'run.json').is_file():
                    r=json.loads((f/'run.json').read_text())
                    if r.get('project')=='le8' and r.get('unit')=='paper':continue
                if f.name in owned:continue
                to=new/f.name
                if to.exists():raise FileExistsError('Unmanaged output collision '+str(f))
                if f.is_symlink():to.symlink_to(os.readlink(f))
                elif f.is_dir():shutil.copytree(f,to,symlinks=True)
                else:shutil.copy2(f,to)
            prev=root/'previous'/('paper_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
            prev.parent.mkdir(exist_ok=True);dst.rename(prev)
        try:new.rename(dst)
        except BaseException:
            if prev is not None:prev.rename(dst)
            raise
        print('Saved',dst,flush=True)
