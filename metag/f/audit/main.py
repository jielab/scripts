"""Submit a read-only audit of published METAG splits. Workers keep independent receipts."""
import argparse
import json
import os
from pathlib import Path
import sys
import traceback

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / 'paper'))


def options():
    p = argparse.ArgumentParser(prog='./audit.sh run', description=__doc__,
                                epilog='Output: analysis/metag/audit/run*/report.html, checks.tsv, data tables and job logs.')
    p.add_argument('--dat-list', help='Comma-separated datasets (default: all published ranked samples)')
    p.add_argument('--sample', action='append', help='DATASET/SAMPLE, repeatable')
    p.add_argument(
        '--pairs',
        type=int,
        default=100000,
        help='Uniform diagnostic read pairs per sample [100000]')
    p.add_argument('--seed', type=int, default=66137, help='Reproducible sampling seed [66137]')
    p.add_argument(
        '--confidence',
        type=float,
        default=.05,
        help='Paired sensitivity comparison [0.05]; baseline comes from each split')
    p.add_argument(
        '--truth',
        help='Independent TSV[.gz]: sample, ordinal, true_taxid; sorted ordinals within each sample')
    p.add_argument(
        '--mag-manifest',
        help='Bacterial MAG TSV: mag_id, fasta; otherwise METAG_AUDIT_MAG_MANIFEST or reference_raw/river_mags/manifest.tsv')
    p.add_argument(
        '--alternate-library',
        help='Optional compatible full Kraken library, first-pass comparison at original confidence')
    verification = p.add_mutually_exclusive_group()
    verification.add_argument('--full-index-check', action='store_true', dest='full_index_check',
                              help='Verify all index payload SHA256 checksums (default, can exceed 1 TB)')
    verification.add_argument('--quick-index-check', action='store_false', dest='full_index_check',
                              help='Verify catalog, file sizes and index structure; skip full SHA256 scan')
    p.set_defaults(full_index_check=True)
    p.add_argument('--config', help='METAG config override')
    p.add_argument('--root', help='Root for relative METAG paths')
    p.add_argument('--submit', choices=['local', 'hpc', 'auto'], default='auto', help='Execution mode [auto]')
    p.add_argument('--cores', type=int, default=8, help='Cores for batched replay [8]')
    p.add_argument('--mem-gib', type=int, help='RAM for the replay job [rank_classify_memory_gib]')
    p.add_argument('--queue', help='Queue for replay [rank_classify_queue]')
    p.add_argument('--plan-only', action='store_true', help='Write job scripts and dependency plan only')
    return p


def schedule(a):
    from common import load_config, resolve_mode, atomic_json
    from rank_paper import discover
    from scheduler import write_cmd, submit_cmd
    from storage_layout import new_run
    mode = resolve_mode(a.submit)
    os.environ['submit'] = os.environ['SUBMIT'] = mode
    cfg = load_config(a.config, a.root)
    folders = discover(cfg, vars(a))
    if not 0 <= a.confidence <= 1 or min(a.pairs, a.cores, a.mem_gib or 1) < 1 or a.mem_gib == 0:
        raise ValueError('Use positive resources and pairs, and a confidence between 0 and 1.')
    out = new_run(Path(cfg['work_dir']) / 'audit')
    default_mag = Path(cfg['reference_raw']) / 'river_mags/manifest.tsv'
    mag = a.mag_manifest or os.environ.get('METAG_AUDIT_MAG_MANIFEST') or (
        default_mag if default_mag.is_file() else None)
    spec = dict(cfg=cfg, folders=list(map(str, folders)), options=vars(a), out=str(out), mode=mode)
    for k, v in [('truth', a.truth), ('mag_manifest', mag), ('alternate_library', a.alternate_library)]:
        spec['options'][k] = str(Path(v).expanduser().resolve()) if v else None
    specfile = out / 'request.json'
    atomic_json(specfile, spec)
    small = dict(
        cfg,
        work_dir=str(out),
        classify_cores=2,
        classify_memory_gib=min(16, a.mem_gib or cfg['rank_classify_memory_gib']),
        classify_queue=cfg['convert_queue'])
    big = dict(small, classify_cores=a.cores, classify_memory_gib=a.mem_gib or cfg['rank_classify_memory_gib'],
               classify_queue=a.queue or cfg['rank_classify_queue'])
    graph = []
    for i in range(len(folders)):
        graph.append((f'check{i + 1}', small, 'check', [str(i)], []))
    checks = [row[0] for row in graph]
    graph.append(('compare', big, 'compare', [], checks))
    graph.append(('report', small, 'report', [], ['compare']))
    ids = {}
    print('Audit output:', out, flush=True)
    from audit_io import write_rows

    def record_jobs():
        write_rows(out / 'jobs.tsv', ['job', 'after_jobs', 'scheduler_id'],
                   [(name, ','.join(parents), ids.get(name, 'planned')) for name, _, _, _, parents in graph])
    record_jobs()
    for name, resources, phase, extra, parents in graph:
        cmd = write_cmd(resources, out / 'jobs' / (name + '.cmd'), 'classify',
                        [sys.executable, '-B', str(Path(__file__).resolve()),
                         '--worker', phase, str(specfile), *extra],
                        'metag.audit.' + name)
        if not a.plan_only:
            dep = ' && '.join(f'ended({ids[k]})' for k in parents) if mode == 'hpc' else None
            try:
                if mode == 'local':
                    ids[name] = 'local'
                    record_jobs()
                ids[name] = submit_cmd(resources, cmd, dependency=dep or None)['job_id']
            except Exception:
                if mode != 'local' or phase == 'report':
                    raise
                # Like LSF ended(), local execution still runs the final failure report.
                traceback.print_exc()
                ids[name] = 'failed'
            record_jobs()
    print('Report:', out / 'report.html', flush=True)


def main():
    if sys.argv[1:2] != ['--worker']:
        schedule(options().parse_args())
        return
    from common import atomic_json
    from checks import check_sample
    from replay import compare
    from report import report
    phase, path, *extra = sys.argv[2:]
    spec = json.loads(Path(path).read_text())
    out = Path(spec['out'])
    if phase == 'report':
        if not report(spec):
            raise SystemExit(1)
        return
    dest = out / ('samples/' + str(int(extra[0]) + 1) if phase == 'check' else 'comparison')
    dest.mkdir(parents=True, exist_ok=True)
    stages = []

    def step(name, task, *args):
        try:
            result = task(*args)
        except Exception as exc:
            stages.append([name, 'failed', str(exc)])
            traceback.print_exc()
            return None
        stages.append([name, 'pass', ''])
        return result
    try:
        if phase == 'check':
            check_sample(spec, int(extra[0]), dest, step, stages)
        elif phase == 'compare':
            compare(spec, dest, step, stages)
        else:
            raise ValueError('Unknown audit phase: ' + phase)
    except Exception as exc:
        stages.append([phase, 'failed', str(exc)])
        traceback.print_exc()
    atomic_json(dest / 'status.json', stages)
    if any(s[1] == 'failed' for s in stages):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
