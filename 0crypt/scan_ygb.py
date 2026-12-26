#!/usr/bin/env python3
"""Read-only YGB audit of uncompressed text files only. Run again with the same --out to resume."""
import argparse, collections, contextlib, csv, hashlib
import json, os, re, sqlite3, time
from pathlib import Path

WIN = os.name == 'nt'
D = Path('D:/' if WIN else '/mnt/d')
F = Path('F:/' if WIN else '/mnt/f')
RAW = D / 'phe/ygb/rap' / ('raw' + chr(0x1f232))
MARK = re.compile(rb'YGB|ygb')
PAIR = re.compile(rb'([0-9]{7})\t([A-Za-z]{5})(?:\r?\n|$)')
CHUNK = 4 << 20

def reference(folder):
    pairs, reverse = {}, {}
    digest = hashlib.sha256()
    for name in ('pheno.tsv.link','withdrawal.csv.link'):
        data = (folder/name).read_bytes()
        digest.update(data)
        rows = iter(data.splitlines())
        if next(rows) != b'original_id\tencrypted_id':
            raise ValueError('Bad reference header')
        for row in rows:
            if not PAIR.fullmatch(row):
                raise ValueError('Invalid reference row')
            x,y = row.split()
            if not y.isupper() or pairs.setdefault(x,y)!=y or reverse.setdefault(y,x)!=x:
                raise ValueError('Conflicting reference IDs')
    suspect = {y.replace(b'UKB', b'YGB') for y in reverse if b'UKB' in y}
    return pairs, reverse, suspect, digest.hexdigest()

def classify(buf, i, ref):
    pairs, valid, suspect, _ = ref
    a,b = i,i+3
    while a and i-a<3 and buf[a-1:a].isalpha(): a-=1
    while b<len(buf) and b-i<6 and buf[b:b+1].isalpha(): b+=1
    token=buf[a:b]
    if len(token)==5 and (token.isupper() or token.islower()):
        code=token.upper()
        if a>=8 and (a==8 or buf[a-9:a-8]==b'\n') and buf[a-1:a]==b'\t' and buf[b:b+1] in (b'',b'\r',b'\n'):
            expected=pairs.get(buf[a-8:a-1])
            if expected:
                if expected==token: return 'known_pair'
                if expected.replace(b'UKB',b'YGB')==code: return 'pair_replaced'
                return 'pair_mismatch'
        if code in suspect:
            return 'ambiguous_id' if code in valid else 'suspect_id'
        if code in valid and token.isupper(): return 'valid_code'
        return 'other_five_letters'
    if a<i or b>i+3 or buf[i-1:i].isdigit() or buf[i+3:i+4].isdigit():
        return 'embedded'
    return 'standalone'

def scan_stream(f, ref, hits, member):
    # Probe contents, including files with no extension. Decode UTF-16/32 BOMs.
    first=f.read(32768)
    enc=None
    if first.startswith((b'\xff\xfe\0\0',b'\0\0\xfe\xff')): enc='utf-32'
    elif first.startswith((b'\xff\xfe',b'\xfe\xff')): enc='utf-16'
    elif first.startswith((b'\x1f\x8b',b'BZh',b'PK\x03\x04',b'%PDF-',b'\x89PNG',b'\xff\xd8\xff')):
        return False
    if enc:
        import codecs
        decode=codecs.getincrementaldecoder(enc)().decode
    controls = re.compile(rb'[\x00-\x08\x0b\x0e-\x1f\x7f]')
    pending=b''
    line=1
    offset=0
    part=first
    while True:
        end=not part
        if enc: part=decode(part,final=end).encode('utf8')
        if controls.search(part): return False
        buf=pending+part
        stop=len(buf) if end else max(offset,len(buf)-20)
        if b'YGB' in buf or b'ygb' in buf:
            last=offset
            for match in MARK.finditer(buf,offset):
                i=match.start()
                if i>=stop: break
                line+=buf.count(b'\n',last,i)
                last=i
                kind=classify(buf,i,ref)
                case=match.group().decode()
                item=hits.setdefault((member,kind,case),[0,[]])
                item[0]+=1
                if len(item[1])<5 and line not in item[1]: item[1].append(line)
            line+=buf.count(b'\n',last,stop)
        else:
            line+=buf.count(b'\n',offset,stop)
        if end: break
        start=max(0,stop-20)
        pending=buf[start:]
        offset=stop-start
        part=f.read(CHUNK)
    return True

COMPRESSED = ('.gz', '.bgz', '.bgzf', '.gzip', '.tgz', '.zip', '.bz2',
              '.xz', '.zst', '.zstd', '.7z', '.rar', '.tar', '.lz4', '.whl')

def inspect(path,ref):
    hits={}
    with path.open('rb') as stream:
        status='text' if scan_stream(stream,ref,hits,'') else 'binary'
    if status == "binary": return status, []
    return status,[[m,k,c,n,lines] for (m,k,c),(n,lines) in hits.items()]

def walk(path,out,errors):
    try:
        if any(part.casefold() == '$recycle.bin' for part in path.parts):
            return
        if path==out: return
        if path.is_symlink() or (hasattr(path,'is_junction') and path.is_junction()):
            errors.writerow([path,'skipped_link']); return
        if path.is_file():
            if not path.name.lower().endswith(COMPRESSED):
                yield path
        elif path.is_dir():
            with os.scandir(path) as entries:
                for entry in entries: yield from walk(Path(entry.path),out,errors)
        else: errors.writerow([path,'missing_or_special'])
    except OSError as exc: errors.writerow([path,type(exc).__name__])

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('roots',nargs='*',type=Path,default=[D,F])
    p.add_argument('--reference',type=Path,default=RAW)
    p.add_argument('--out',type=Path,default=D/'analysis/0crypt/scan_ygb')
    p.add_argument('--rescan',action='store_true')
    args=p.parse_args()
    os.umask(0o077)
    ref=reference(args.reference)
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    version=ref[3]+hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    db=sqlite3.connect(out/'cache.sqlite')
    db.execute('CREATE TABLE IF NOT EXISTS files(path TEXT PRIMARY KEY,stamp TEXT,status TEXT,hits TEXT)')
    counts=collections.Counter()
    start=time.monotonic()
    with contextlib.ExitStack() as stack:
        def report(name,header):
            f=stack.enter_context((out/name).open('w',encoding='utf-8-sig',newline=''))
            writer=csv.writer(f)
            writer.writerow(header)
            return writer
        errors=report('skipped.csv',['path','reason'])
        header=['path','zip_member','category','case','count','first_lines']
        review=report('review.csv',header)
        other=report('other.csv',header)
        try:
            for root in args.roots:
                for path in walk(root.absolute(),out,errors):
                    try:
                        s=path.stat()
                        stamp=f'{s.st_size}/{s.st_mtime_ns}/{version}'
                        old=None if args.rescan else db.execute('SELECT status,hits FROM files WHERE path=? AND stamp=?',(str(path),stamp)).fetchone()
                        if old:
                            status,hits=old[0],json.loads(old[1])
                        else:
                            status,hits=inspect(path,ref)
                            after=path.stat()
                            if (s.st_size,s.st_mtime_ns)!=(after.st_size,after.st_mtime_ns):
                                raise OSError('file changed')
                            db.execute('INSERT OR REPLACE INTO files VALUES(?,?,?,?)',(str(path),stamp,status,json.dumps(hits)))
                        counts[status]+=1
                        for member,kind,case,n,lines in hits:
                            dest=review if kind in ('pair_replaced','pair_mismatch','suspect_id','ambiguous_id','embedded','other_five_letters') else other
                            dest.writerow([path,member,kind,case,n,' '.join(map(str,lines))])
                            counts[kind]+=n
                    except (OSError,EOFError,ValueError,RuntimeError) as exc:
                        errors.writerow([path,type(exc).__name__])
                        counts['errors']+=1
                    if time.monotonic()-start>15:
                        db.commit()
                        print(dict(counts),flush=True)
                        start=time.monotonic()
        finally:
            db.commit()
            db.close()
            print(out,dict(counts),flush=True)

if __name__=='__main__': main()
