"""Flat IBDmix outputs; only auxiliary metadata retains native read links."""

# Ibdmix layout
import os
import re
from pathlib import Path


def chrx_output_name(value):
    """Use one chrX prefix for current caller partitions."""
    tokens = [token for token in value.split('.')
              if token != 'chrX' and not re.fullmatch(r'(?:L[0-9]+_)?X_MALE', token)]
    value = '.'.join(tokens).lstrip('.')
    return 'chrX.' + value


def destination_for(name, unit):
    """One physical file per artifact; category directories have flat names."""
    p = Path(name)
    parts = p.parts

    def prefixed(items):
        value = '.'.join(items).lstrip('.')
        if unit == 'chrX':
            return chrx_output_name(value)
        return value if value.startswith(unit + '.') else unit + '.' + value

    if name == 'samples/ALL.txt':
        return Path('samples') / (unit + '.txt')
    if parts[0] == 'raw':
        rest = parts[1:]
        match = re.fullmatch(r'chr([0-9]+)', unit)
        if match and len(rest) > 1 and rest[0] == 'C' + match[1]:
            rest = rest[1:]
        value = prefixed(rest).replace('.YGB.raw.txt.gz', '.txt.gz').replace('.raw.txt.gz', '.txt.gz')
        return Path('raw') / value
    if parts[0] == 'qc' or '.qc.' in p.name:
        return Path('qc') / prefixed(parts[1:] if parts[0] == 'qc' else parts)
    if p.suffix in ('.log', '.err') or parts[0] in ('log', 'logs'):
        return Path('logs') / prefixed(parts[1:] if parts[0] in ('log', 'logs') else parts)
    if p.suffix == '.cmd' or p.name in ('run.meta.tsv', 'cache.meta.tsv', 'GU-MANIFEST.json', '.complete'):
        return Path('jobs') / prefixed(parts)
    # Keep only the native read-link hierarchy under tmp/ibdmix. Physical
    # intermediate files live directly in tmp, with their origin in the name.
    return Path('tmp') / prefixed([part for i, part in enumerate(parts) if i == len(parts)-1 or part != unit])


def unit_metadata_name(native_unit, run_unit):
    raw_name = destination_for(f"raw/{native_unit}/__metadata__.raw.txt.gz", run_unit).name
    return raw_name.removesuffix(".__metadata__.txt.gz") + ".json"


def publish_run_layout(run, cohort, replace=False):
    run, cohort = Path(run), Path(cohort)
    if not (run / '.complete').is_file() or not (run / 'run.meta.tsv').is_file():
        return False
    files = [p for p in run.rglob('*') if p.is_file() and not p.is_symlink()]
    destinations = {}
    for source in files:
        if source.name.endswith('.raw.tar.gz'):
            raise ValueError(f'Unexpected legacy archive: {source}')
        target = cohort / destination_for(source.relative_to(run).as_posix(), run.name)
        if target in destinations:
            raise ValueError(f'Output collision: {target}')
        if target.exists() and not replace:
            raise FileExistsError(target)
        destinations[target] = source
    for target, source in destinations.items():
        target.parent.mkdir(parents=True, exist_ok=True)
        os.replace(source, target)
        if source.relative_to(run).parts[0] not in ('raw',):
            source.symlink_to(os.path.relpath(target, source.parent))
    for category in ('raw',):
        directory = run / category
        if directory.is_dir():
            for parent, _, _ in os.walk(directory, topdown=False):
                if not any(Path(parent).iterdir()):
                    Path(parent).rmdir()
    return True


def cohort_for(run):
    run = Path(run)
    return run.parent.parent.parent if run.parent.name == 'ibdmix' and run.parent.parent.name == 'tmp' else None


def run_file(run, relative):
    """Raw calls have one physical published location, no read links."""
    run = Path(run)
    cohort = cohort_for(run)
    return cohort / destination_for(relative, run.name) if cohort else run / relative


def native_file(path):
    path = Path(path)
    for run in path.parents:
        if cohort_for(run):
            return run_file(run, path.relative_to(run).as_posix())
    return path


def raw_files(run):
    run = Path(run)
    cohort = cohort_for(run)
    return sorted((cohort / 'raw').glob(run.name + '.*.txt.gz')) if cohort else sorted((run / 'raw').glob('*/*.raw.txt.gz'))


def clear_calls(run):
    run = Path(run)
    cohort = cohort_for(run)
    if cohort:
        for category in ('raw',):
            for path in (cohort / category).glob(run.name + '.*'):
                if path.is_file() or path.is_symlink():
                    path.unlink()


def write_manifest(argv):
    """Record existing raw-call interpretation settings without transforming calls."""
    import argparse
    import json
    p=argparse.ArgumentParser()
    p.add_argument("--run",type=Path,required=True)
    for name in ("unit","chrom","build","locus"):p.add_argument("--"+name,required=True)
    for name in ("core-start","core-end"):p.add_argument("--"+name,type=int,default=0)
    a=p.parse_args(argv)
    cohort=cohort_for(a.run)
    name=unit_metadata_name(a.unit,a.run.name)
    target=(cohort/"metadata"/name) if cohort else a.run/"metadata"/(a.unit+".json")
    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text(json.dumps(dict(schema="ibdmix-raw-v1",genome_build=a.build,locus_id=a.locus,chromosome=a.chrom,
        native_coordinate_system="1-based-exclusive-end",analysis_coordinate_system="0-based-half-open",
        raw_interpretation=dict(core_start=a.core_start,core_end=a.core_end)),indent=2)+"\n")


# Paper-time interpretation of native IBDmix calls; no segment exports.
from dataclasses import dataclass
import bisect
import json

REFS = ("Altai.2013", "Denisova.2013", "Denisova25", "Denisova3", "Chagyr", "Vindija", "Altai")
NEA = {"Altai.2013", "Altai", "Chagyr", "Vindija"}
AFR = {"ESN", "GWD", "LWK", "MSL", "YRI"}
COLUMNS = ["ID", "chrom", "start", "end", "length", "slod", "sites", "positive_lods", "negative_lods", "anc"]

@dataclass(frozen=True)
class RawUnit:
    root: Path
    name: str
    files: tuple
    config: dict

    @property
    def label(self):
        return ", ".join(p.name for p in self.files)


def input_units(folder):
    folder = Path(folder)
    root = folder.parent if folder.name == "raw" else folder
    if not (root / "raw").is_dir():
        raise ValueError(f"Missing native raw directory: {root / 'raw'}")
    found = {}
    for p in sorted((root / "raw").glob("*.txt.gz")):
        m = re.match(r"^(chr(?:[1-9]|1[0-9]|2[0-2]|X))\.", p.name)
        if m: found.setdefault(m[1], []).append(p)
    result = {}
    for unit, files in found.items():
        meta = root / "jobs" / (unit + ".run.meta.tsv")
        if not meta.is_file(): raise ValueError(f"Missing raw calling provenance: {meta}")
        cfg = dict(line.split("\t", 1) for line in meta.read_text().splitlines() if "\t" in line)
        required = {"background_filter", "export_denisovan", "lod_cut", "len_cut", "refs", "genome_build"}
        if not required <= cfg.keys(): raise ValueError(f"Incomplete raw provenance: {meta}")
        spec = root / "metadata" / (unit + ".json")
        if spec.is_file(): cfg.update(json.loads(spec.read_text()).get("raw_interpretation", {}))
        observed = {reference(p,unit)[0] for p in files}
        if observed != set(cfg["refs"].split()): raise ValueError(f"Missing/unexpected references for {unit}: {observed}")
        result[unit[3:]] = RawUnit(root,unit,tuple(files),cfg)
    if not result: raise ValueError(f"No native chr*.txt.gz calls in {root / 'raw'}")
    return result


def reference(path, unit):
    value = path.name[len(unit)+1:].removesuffix(".txt.gz")
    for ref in REFS:
        if value == ref or value.startswith(ref + "."):
            return ref, value[len(ref):].lstrip(".") or "YGB"
    raise ValueError(f"Unknown reference in raw filename: {path}")


def subtract(lo,hi,mask):
    i=max(0,bisect.bisect_right(mask,(lo,float("inf")))-1)
    for left,right in mask[i:]:
        if left>=hi: break
        if right<=lo: continue
        if left>lo: yield lo,left
        lo=max(lo,right)
        if lo>=hi:return
    if lo<hi:yield lo,hi


def native_chunks(path, unit):
    import numpy as np
    import pandas as pd
    for d in pd.read_csv(path,sep="\t",dtype={"ID":str,"chrom":str},keep_default_na=False,chunksize=200000):
        required={"ID","chrom","start","end","slod"}
        if not required<=set(d):raise ValueError(f"Invalid native header: {path}")
        d["chrom"]=d.chrom.str.removeprefix("chr").replace("23","X")
        d["start"]=pd.to_numeric(d.start,errors="raise")-1
        d["end"]=pd.to_numeric(d.end,errors="raise")-1
        d["slod"]=pd.to_numeric(d.slod,errors="raise")
        if (not d.chrom.eq(unit.name[3:]).all() or d.ID.eq("").any() or not d.start.ge(0).all()
                or not d.end.ge(d.start).all() or not np.isfinite(d.slod).all()):
            raise ValueError(f"Invalid native chromosome, coordinate or score: {path}")
        d=d[d.slod.ge(float(unit.config["lod_cut"])) & (d.end-d.start).ge(int(unit.config["len_cut"])) & d.end.gt(d.start)].copy()
        yield d


def frames(unit):
    cfg=unit.config
    for p in unit.files:
        ref,pop=unit.config.get("file_references",{}).get(str(p), (None,None))
        if ref is None: ref,pop=reference(p,unit.name)
        for d in native_chunks(p,unit):
            d["anc"]=ref
            core_end=int(cfg.get("core_end",0))
            if core_end and len(d):
                d["start"]=d.start.clip(lower=int(cfg.get("core_start",0)));d["end"]=d.end.clip(upper=core_end)
                d=d[d.end.gt(d.start)].copy()
            d["length"]=d.end-d.start
            for col in COLUMNS:
                if col not in d:d[col]=""
            yield d[COLUMNS]


def records(unit):
    for d in frames(unit):yield from d.to_dict("records")


def frame(unit):
    import pandas as pd
    parts=list(frames(unit))
    return pd.concat(parts,ignore_index=True) if parts else pd.DataFrame(columns=COLUMNS)


def units_for_run(run):
    """Support both published flat cohorts and native locus calling runs."""
    import csv, gzip
    run=Path(run);cohort=cohort_for(run)
    if cohort is not None and re.fullmatch(r"chr(?:[0-9]+|X)",run.name):
        return [input_units(cohort)[run.name[3:]]]
    meta=run/"run.meta.tsv"
    cfg=dict(line.split("\t",1) for line in meta.read_text().splitlines() if "\t" in line)
    units=[]
    for population in sorted((run/"samples").glob("*/populations.tsv")):
        native_unit=population.parent.name
        with population.open() as f:groups=list(csv.DictReader(f,delimiter="\t"))
        files=[];references={};chrom=None
        for ref in cfg["refs"].split():
            for group in groups:
                path=run_file(run,f"raw/{native_unit}/{ref}.{group['population']}.raw.txt.gz")
                if not path.is_file():raise ValueError(f"Missing native calls: {path}")
                files.append(path);references[str(path)]=(ref,group['population'])
                if chrom is None:
                    with gzip.open(path,"rt") as f:
                        row=next(csv.DictReader(f,delimiter="\t"),None)
                        if row:chrom=row["chrom"].removeprefix("chr").replace("23","X")
        descriptor=run/"metadata"/(native_unit+".json")
        if cohort is not None:
            descriptor=cohort/"metadata"/unit_metadata_name(native_unit,run.name)
        info=json.loads(descriptor.read_text()) if descriptor.is_file() else {}
        chrom=info.get("chromosome",chrom)
        if chrom is None:raise ValueError(f"Empty raw unit needs chromosome metadata: {run}/{native_unit}")
        options={**cfg,**info.get("raw_interpretation",{}),"file_references":references}
        units.append(RawUnit(cohort or run,"chr"+chrom,tuple(files),options))
    if not units:raise ValueError(f"No native sample units: {run}")
    return units


if __name__ == '__main__':
    import sys
    if sys.argv[1] == 'manifest':
        write_manifest(sys.argv[2:])
    elif sys.argv[1] == 'path':
        print(run_file(sys.argv[2], sys.argv[3]))
    elif sys.argv[1] == 'existing-calls':
        print('yes' if raw_files(sys.argv[2]) else '')
    elif sys.argv[1] == 'clear-calls':
        clear_calls(sys.argv[2])
    else:
        raise SystemExit('Expected path RUN RELATIVE or clear-calls RUN')
