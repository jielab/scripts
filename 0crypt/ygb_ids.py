"""Protect YGB FAM and Oxford sample columns with the existing phenotype cipher."""
import argparse
import hashlib
from io import BytesIO
import json
import os
from pathlib import Path
import re
import struct
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "0f"))
from chromosome_selection import select
from submission_io import atomic_json
from workflow_lock import file_lock

FORMATS = {"typ.bed🈲": "bed", "hap.bgen🈲": "bgen", "imp.bgen🈲": "bgen"}
MARKER = re.compile(rb"-[1-9][0-9]*|redacted[0-9]*", re.I)
DIGITS = re.compile(rb"[0-9]{7}")
CODE = re.compile(rb"[A-Z]{5}")
FIELD = re.compile(rb"\S+")


def stamp(p):
    s = p.stat()
    return [s.st_size, s.st_mtime_ns, s.st_ino]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def receipt(p):
    return p.with_name("." + p.name + ".crypt.json")


def verified(p, companions):
    """No key, raw identifiers or mapping are required by the PLINK worker."""
    note = receipt(p)
    if p.is_symlink() or note.is_symlink() or not note.is_file():
        raise ValueError(f"Run 0crypt/crypt.sh first for {p}")
    rec = json.loads(note.read_text())
    if (rec.get("format") != "ygb-ids-v1" or rec["output"] != digest(p.read_bytes())
            or rec["genotypes"] != {f.name: stamp(f) for f in companions}):
        raise ValueError(f"Coded sample file or genotype inputs changed: {p}. Repeat 0crypt/crypt.sh.")
    return rec


def sample_layout(stream):
    header, types = stream.readline(), stream.readline()
    h = [x.lower() for x in header.split()]
    t = types.split()
    if len(h) != len(t) or len(set(h)) != len(h):
        raise ValueError("Invalid Oxford .sample column/type headers")
    if h[:2] == [b"id_1", b"id_2"]:
        if t[:2] != [b"0", b"0"]:
            raise ValueError("Expected ID_1 ID_2 types 0 0")
        iid, fid = 1, 0
    elif h[:1] in ([b"id"], [b"id_1"], [b"iid"]) and b"id_2" not in h and t[:1] == [b"0"]:
        iid, fid = 0, None
    else:
        raise ValueError("Expected Oxford ID_1 ID_2 or ID and a type row")
    parents = [i for i, name in enumerate(h) if name in (b"father", b"mother", b"pat", b"mat")]
    return header + types, len(h), iid, fid, parents


def oxford_ids(path):
    with path.open("rb") as f:
        _, n, iid, fid, _ = sample_layout(f)
        for i, line in enumerate(f, 3):
            row = line.split()
            if len(row) != n:
                raise ValueError(f"{path.name} row {i}: wrong number of sample columns")
            yield row[fid].decode() if fid is not None else "0", row[iid].decode(), "0"


def bgen_info(p):
    with p.open("rb") as f:
        hdr = f.read(20)
        if len(hdr) != 20:
            raise ValueError(f"{p}: truncated BGEN")
        off, h, m, n, magic = struct.unpack("<4I4s", hdr)
        if magic not in (b"bgen", bytes(4)) or not n or not m or not 20 <= h <= off < p.stat().st_size - 4:
            raise ValueError(f"{p}: invalid BGEN header")
        f.seek(h)
        flags = int.from_bytes(f.read(4), "little")
        if ((flags >> 2) & 15) not in (1, 2):
            raise ValueError(f"{p}: expected BGEN layout 1 or 2")
        return n, m, bool(flags >> 31)


def dimensions(files, n):
    if len(files) == 1:
        samples, variants, embedded = bgen_info(files[0])
        if samples != n:
            raise ValueError(f"{files[0]}: sample counts differ ({n} versus {samples})")
        return dict(variants=variants, embedded_ids=embedded)
    bed, bim = files
    with bim.open("rb") as f:
        m = sum(1 for line in f if line.strip())
    with bed.open("rb") as f:
        if not m or f.read(3) != b"\x6c\x1b\x01" or bed.stat().st_size != 3 + m * ((n + 3)//4):
            raise ValueError(f"{bed}: incorrect BED header or BED/BIM/FAM dimensions")
    return dict(variants=m)


def transform(data, fam, encode):
    f = BytesIO(data)
    header, n, iid, fid, parents = (b"", 6, 1, 0, [2, 3]) if fam else sample_layout(f)
    ids = {iid, *parents}
    if fid is not None:
        ids.add(fid)
    out = BytesIO()
    out.write(header)
    seen = set()
    order = hashlib.sha256()
    placeholders = 0
    for line_no, line in enumerate(f, 1 if fam else 3):
        fields = line.split()
        if len(fields) != n:
            raise ValueError(f"row {line_no}: expected {n} columns")
        changes = {}
        for k in ids:
            val = fields[k]
            if k != iid and (val == b"0" or (k in parents and val in (b"NA", b"."))):
                continue
            if MARKER.fullmatch(val):
                if k == iid:
                    placeholders += 1
                continue
            if not DIGITS.fullmatch(val):
                raise ValueError(f"row {line_no}, column {k+1}: expected an original 7-digit ID or placeholder")
            changes[k] = encode(val)
        code = changes.get(iid, fields[iid])
        if code in seen:
            raise ValueError(f"row {line_no}: duplicate IID, check source sample order")
        seen.add(code)
        order.update(code + b"\n")
        # Preserve the original type lines, whitespace, sex, missingness and phenotypes.
        i = iter(range(n))
        out.write(FIELD.sub(lambda match: changes.get(next(i), match[0]), line))
    if not seen or len(seen) == placeholders:
        raise ValueError("No eligible samples")
    return out.getvalue(), dict(samples=len(seen), placeholders=placeholders, iid_order=order.hexdigest())


def discover(src, dst, fmt, labels):
    ext, geno = (".fam", (".bed", ".bim")) if fmt == "bed" else (".sample", (".bgen",))
    for label in labels:
        stem = src / ("chr" + label)
        files = [stem.with_suffix(x) for x in geno]
        raw = stem.with_suffix(ext + ".raw")
        coded = dst / (stem.name + ext)
        members = [*files, raw, stem.with_suffix(ext), coded, receipt(coded)]
        if fmt == "bgen":
            members.append(stem.with_suffix(".bgen.bgi"))
        if not any(os.path.lexists(x) for x in members):
            print(f"SKIP {stem} (absent)")
            continue
        for item in [*files, raw]:
            if not item.is_file() or not item.stat().st_size:
                hint = " Manually rename the original sample file first." if item == raw else ""
                raise ValueError(f"Missing or empty {item}.{hint}")
        if any(x.is_symlink() for x in (raw, coded, receipt(coded))):
            raise ValueError(f"Use independent regular ID and validation files for {stem}")
        yield raw, coded, files


def write_one(dest, data):
    # Publish without replacing an existing file, even if a concurrent writer creates it.
    with tempfile.NamedTemporaryFile(dir=dest.parent, prefix=".coded-") as tmp:
        tmp.write(data)
        tmp.flush()
        os.fsync(tmp.fileno())
        os.link(tmp.name, dest)


def process(a, jobs):
    sys.path.insert(0, str(HERE))
    from crypt_ID import LetterCipher
    cipher = LetterCipher(a.key_file.read_bytes())
    cache = {}

    def encode(x):
        if x not in cache:
            y = cipher.encrypt(x)
            if not CODE.fullmatch(y) or cipher.decrypt(y) != x:
                raise ValueError("Cipher validation failed")
            cache[x] = y
        return cache[x]

    outputs, pending = {}, []
    order = None
    # Preflight every selected chromosome before publishing any sample file.
    for raw, coded, files in jobs:
        snapshot = stamp(raw)
        genotypes = {x.name: stamp(x) for x in files}
        data = raw.read_bytes()
        key = digest(data)
        if key not in outputs:
            try:
                outputs[key] = transform(data, a.gen_format == "bed", encode)
            except ValueError as exc:
                raise ValueError(f"{raw}: {exc}") from None
        out, details = outputs[key]
        if a.gen_format == "bed":
            if order is not None and order != details["iid_order"]:
                raise ValueError(f"{raw}: IID order differs between typed chromosomes")
            order = details["iid_order"]
        meta = dict(format="ygb-ids-v1", genotypes=genotypes, output=digest(out), **details,
                    **dimensions(files, details["samples"]))
        if coded.exists() and coded.read_bytes() != out:
            raise ValueError(f"{coded}: output differs, check key and .raw. Existing files left in place.")
        if receipt(coded).exists() and json.loads(receipt(coded).read_text()) != meta:
            raise ValueError(f"Validation record differs from current inputs: {receipt(coded)}")
        if a.check and (not coded.is_file() or verified(coded, files) != meta):
            raise ValueError(f"{coded}: missing output or incorrect validation record")
        if stamp(raw) != snapshot or genotypes != {x.name: stamp(x) for x in files}:
            raise ValueError(f"{raw}: input changed during validation")
        pending.append((raw, coded, files, snapshot, key, meta))

    if not a.check:
        for raw, coded, files, snapshot, key, meta in pending:
            if stamp(raw) != snapshot or meta["genotypes"] != {x.name: stamp(x) for x in files}:
                raise ValueError(f"Input changed before publication: {raw}")
            if not coded.exists():
                write_one(coded, outputs[key][0])
            if digest(coded.read_bytes()) != meta["output"]:
                raise ValueError(f"Verification failed: {coded}")
            if not receipt(coded).exists():
                atomic_json(receipt(coded), meta)
    print(f"PASS {len(jobs)} files ({a.gen_format}), {len(cache)} distinct IDs, no mapping output")


def main():
    ap = argparse.ArgumentParser(prog="./crypt.sh", description=__doc__, allow_abbrev=False)
    ap.add_argument("--dir-in", type=Path, required=True)
    ap.add_argument("--gen-format", choices=("bed", "bgen"), required=True)
    ap.add_argument("--dir-out", type=Path, required=True)
    ap.add_argument("--chr", required=True)
    ap.add_argument("--key-file", "--key", type=Path, required=True)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    os.umask(0o077)
    src, dst = a.dir_in.resolve(strict=True), a.dir_out.resolve()
    if not src.is_dir() or (dst.exists() and not dst.is_dir()):
        ap.error("Use a genotype directory for --dir-in and a sample directory for --dir-out")
    if FORMATS.get(src.name, a.gen_format) != a.gen_format:
        ap.error(f"Expected --gen-format {FORMATS[src.name]} for {src}")
    if dst != src and dst.name in FORMATS:
        ap.error("Do not write samples into another original genotype directory")
    labels = select(a.chr, ("X", "XY", "Y", "MT"))
    print(f"{a.gen_format}  input {src}  output {dst}  chr {a.chr}", flush=True)
    jobs = list(discover(src, dst, a.gen_format, labels))
    if not jobs:
        print("SKIP no selected sample files")
        return
    if a.check:
        process(a, jobs)
    else:
        dst.mkdir(parents=True, exist_ok=True)
        with file_lock(dst / ".ygb-id.lock"):
            process(a, jobs)


if __name__ == "__main__":
    try:
        main()
    except (ImportError, OSError, ValueError, RuntimeError) as exc:
        sys.exit(f"[crypt] {exc}")
