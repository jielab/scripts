"""Common explicit LSF submission for downstream modules; no shell interpolation."""
from __future__ import annotations

# Metadata-only admission checks for independent submissions (no scheduler waits).
import argparse
import json
from pathlib import Path


def require_files(paths):
    missing = [str(p) for p in map(Path, paths) if not p.is_file() or p.stat().st_size == 0]
    if missing:
        raise RuntimeError('Missing or empty required input(s): ' + ', '.join(missing))


def check_human_index(cfg, reference=None):
    default = reference is None
    fasta = Path(reference).expanduser() if reference else Path(cfg['human_reference_dir']) / 'GCA_000001405.15_GRCh38_no_alt_analysis_set.fa'
    files = [fasta, *[Path(str(fasta) + suffix) for suffix in ('.0123', '.amb', '.ann', '.bwt.2bit.64', '.pac')]]
    if default:
        files.append(fasta.parent / 'BUILD.COMPLETE')
    require_files(files)


def check_stage(root, stage):
    from hierarchical_split import qc_folder
    path = qc_folder(root, stage) / 'summary.json'
    require_files([path])
    record = json.loads(path.read_text())
    if record.get('status') != 'complete':
        raise RuntimeError('Required stage is not complete: ' + str(path))
    for name, size in record.get('artifacts', {}).items():
        relative = Path(name)
        if relative.is_absolute() or '..' in relative.parts:
            raise RuntimeError('Invalid artifact path in ' + str(path))
        artifact = root / relative
        if not artifact.is_file() or artifact.stat().st_size != size:
            raise RuntimeError('Missing or changed required input: ' + str(artifact))


def check_hierarchy_stages(cfg, actions, samples, stage='both'):
    """Require earlier outputs only when this invocation will not produce them."""
    from hierarchical_split import qc_folder
    for sample in samples:
        root = Path(cfg['output_dir']) / sample['sample_id']
        if 'species' in actions and 'group' not in actions:
            check_stage(root, 'group')
        if 'evaluate' in actions:
            requested = [s for s in ('group', 'species') if stage in ('both', s)]
            available = [s for s in requested if s in actions or (qc_folder(root, s) / 'summary.json').is_file()]
            if not available:
                raise RuntimeError('No completed requested hierarchy stage for ' + str(root) + '; run split first')
            for existing in available:
                if existing not in actions:
                    check_stage(root, existing)


def check_submission_inputs(module, cfg, argv):
    if module == 'hierarchical_split':
        from hierarchical_split import parser
        from query import discover_samples
        from partitioned_build import database_snapshot
        from group_library import compact_snapshot
        args, _ = parser().parse_known_args(argv)
        if args.action == ['report']:
            return
        database_snapshot(cfg)
        if 'group' in args.action and (args.routing or cfg.get('group_routing', 'compact')) == 'compact':
            from ordinal_query import group_query_config
            group_query_config(cfg, compact_snapshot(cfg))
        samples = discover_samples(cfg, datasets=args.dat_list, only=args.sample, probe=False)
        if not samples:
            raise RuntimeError('No complete selected input sample pairs')
        require_files([s[k] for s in samples for k in ('r1', 'r2')])
        check_hierarchy_stages(cfg, args.action, samples, args.stage)
    elif module == 'group_library':
        from partitioned_build import database_snapshot
        from group_library import source_catalog
        database_snapshot(cfg)
        source_catalog(cfg)
    elif module in ('human_validate', 'validation_suite'):
        parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
        parser.add_argument('--reference')
        parser.add_argument('--sample')
        parser.add_argument('--output-dir')
        parser.add_argument('--target-fastq', nargs='+')
        parser.add_argument('--summary')
        parser.add_argument('--assignments')
        args, _ = parser.parse_known_args(argv)
        check_human_index(cfg, args.reference)
        require_files([p for p in [args.summary, args.assignments, *(args.target_fastq or [])] if p])
        if module == 'validation_suite':
            from storage_layout import configured_split_root
            from storage_layout import metadata_dir
            from validation_suite import sample_parts
            if not args.sample:
                raise ValueError('--sample is required')
            meta = metadata_dir(configured_split_root(cfg).joinpath(*sample_parts(args.sample)))
            require_files([meta / 'complete.json', meta / 'summary.json'])
        elif args.sample or args.output_dir:
            from storage_layout import configured_split_root
            from storage_layout import metadata_dir
            from human_validate import _safe_sample_id
            root = Path(args.output_dir) if args.output_dir else configured_split_root(cfg) / _safe_sample_id(args.sample)
            if not root.is_dir():
                raise RuntimeError('Missing required split directory: ' + str(root))
            if not args.target_fastq:
                require_files([metadata_dir(root) / 'summary.json'])


# Qc workflow
import os
import re
import shlex
import shutil
import subprocess
from workflow_entry import ScriptWorkflow
import sys

from common import CODE_ROOT, atomic_json, load_config, resolve_mode, sha256, default_cores

MODULES = {
    "library_check": (2, 16, 120),
    "hierarchical_split": (24, 192, 120),
    "group_library": (32, 192, 120),
    "validation_suite": (32, 256, 120),
    "threshold_diagnose": (24, 128, 48),
    "plant_validate": (32, 256, 48),
    "group_summary": (2, 16, 4),
    "human_validate": (32, 128, 24),
    "sample_diagnose": (2, 16, 24),
    "species_refine": (32, 256, 48),
    "sylph_profile": (32, 128, 24),
    "split_summary": (2, 16, 24),
}


def active_job(job):
    if not re.fullmatch(r'[1-9][0-9]*',str(job)):return False
    run=subprocess.run(['bjobs','-noheader','-o','stat',str(job)],text=True,capture_output=True,timeout=20)
    return run.returncode==0 and bool(set(run.stdout.split()) & {'RUN','PEND','PSUSP','USUSP','SSUSP','WAIT'})


def hierarchy_scope(module,worker_args,cfg,known):
    from group_library import group_directory
    group_dir=str(Path(known.out).expanduser().resolve()) if module=='group_library' and known.out else str(group_directory(cfg))
    return dict(module=module,action=worker_args[0] if module=='hierarchical_split' and worker_args else '',
                samples=known.sample or [],datasets=(known.dat_list or '').split(',') if known.dat_list else [],
                output_dir=cfg['output_dir'],library_dir=cfg['library_dir'],
                group_library_dir=group_dir,index_use=cfg.get('index_use'))


PATH_OPTIONS = {'--out','--output-dir','--representatives','--manifest','--input-root',
                '--compare-root','--truth','--reference','--bwa-mem2','--assignments','--summary',
                '--counts','--r1','--r2','--minimap2','--sylph-candidates','--db','--sylph'}


def frozen_args(argv, snapshot, cwd):
    result=[];i=0
    while i<len(argv):
        arg=argv[i];key,sep,value=arg.partition('=')
        if key in ('--config','--root','--library','--index-use'):
            i+=1 if sep else 2;continue
        if key in PATH_OPTIONS:
            if not sep:i+=1;value=argv[i]
            if key in ('--bwa-mem2','--minimap2','--sylph') and '/' not in value:
                value=shutil.which(value) or value
            result.extend([key,str((cwd/Path(value).expanduser()).resolve())])
        elif key=='--target-fastq':
            result.append(key)
            if sep:result.append(str((cwd/Path(value).expanduser()).resolve()))
            while i+1<len(argv) and not argv[i+1].startswith('--'):
                i+=1;result.append(str((cwd/Path(argv[i]).expanduser()).resolve()))
        else:result.append(arg)
        i+=1
    # Place global options before sylph's subcommand as well.
    return ['--config',str(snapshot),*result]


def build_workflow(argv=None):
    module, *argv = list(sys.argv[1:] if argv is None else argv)
    if module not in MODULES:
        raise ValueError(f"Unknown QC module {module}")
    p = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    p.add_argument("--submit", choices=("hpc", "local", "auto"), default=None)
    p.add_argument("--plan-only", action="store_true")
    if any(x.split("=", 1)[0] in ("--wait-for", "--wait-mode") for x in argv):
        p.error("External job dependencies are not supported; complete the required input files before submitting")
    p.add_argument("--queue", default="38")
    p.add_argument("--cores", type=int, default=None)
    p.add_argument("--mem-gib", type=int, default=None if module == "hierarchical_split" else MODULES[module][1])
    p.add_argument("--job-name", default=None)
    p.add_argument("--hours", type=int, default=MODULES[module][2])
    opts, worker_args = p.parse_known_args(argv)
    if opts.job_name and not re.fullmatch(r'[A-Za-z0-9_.-]+', opts.job_name):
        p.error('Invalid job name')
    script = ("split_summary" if module == "group_summary" else module) + ".py"
    worker = [sys.executable, str(CODE_ROOT / "f" / script), *worker_args]
    mode = resolve_mode(opts.submit)
    if opts.cores is None:
        opts.cores = default_cores(mode) if MODULES[module][0] > 2 else MODULES[module][0]
    os.environ["submit"] = os.environ["SUBMIT"] = mode
    if min(opts.cores, opts.hours) < 1 or (opts.mem_gib is not None and opts.mem_gib < 1):
        p.error("Resource limits must be positive")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", opts.queue):
        p.error("Invalid queue name")
    # Independent submissions require their external inputs to be ready now.
    config_parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    config_parser.add_argument("--config"); config_parser.add_argument("--root")
    config_parser.add_argument('--library')
    config_parser.add_argument('--index-use')
    config_parser.add_argument("--threads", type=int)
    config_parser.add_argument('--sample',action='append')
    config_parser.add_argument('--dat-list')
    config_parser.add_argument('--out')
    known, _ = config_parser.parse_known_args(worker_args)
    if known.threads is not None and not 1 <= known.threads <= opts.cores:
        p.error("--threads must be positive and no larger than the submitted --cores")
    cfg = load_config(known.config, known.root)
    if known.library:
        from library_paths import select_library
        cfg = select_library(cfg, known.library)
    if known.index_use:
        if known.library:p.error('--library and --index-use cannot be combined')
        from library_paths import select_index
        cfg=select_index(cfg,known.index_use)
    if module == 'group_library':
        # The builder's preflight budget must match this job's allocation.
        # Otherwise --mem-gib alone could request a larger job but retain a
        # stale smaller guard (or request less RAM than the guard assumes).
        cfg['group_build_memory_gib'] = opts.mem_gib
    if module == 'hierarchical_split':
        # Admission and frozen worker budgets must match the LSF reservation.
        if opts.mem_gib is None:
            opts.mem_gib = cfg['classify_memory_gib']
        cfg.update(classify_memory_gib=opts.mem_gib, classify_cores=opts.cores,
                   classify_threads=known.threads or max(1, opts.cores - 2), classify_workers=1)
    scope=hierarchy_scope(module,worker_args,cfg,known)
    try:
        check_submission_inputs(module, cfg, worker_args)
    except (OSError, ValueError, RuntimeError) as exc:
        p.error("INPUT NOT READY: " + str(exc) + "; no job submitted")
    if mode == 'hpc' and module == 'group_library':
        # Refuse to replace an index with active readers; never queue behind them.
        for path in (Path(cfg['work_dir'])/'jobs/qc/hierarchical_split').glob('run*/submission.json'):
            rec = json.loads(path.read_text())
            if (rec.get('status') == 'submitted'
                    and rec.get('scope', {}).get('group_library_dir') == scope['group_library_dir']
                    and active_job(rec.get('job_id', ''))):
                p.error('Index is in use by an independent reader; no job submitted: ' + str(path))
    from scheduler import freeze_source
    release = freeze_source(cfg)
    worker[1] = str(release / "f" / script)
    # Streaming classifiers reserve two cores for input/output helpers.
    default_threads = {name: opts.cores for name in (
        'group_library', 'human_validate', 'validation_suite',
        'species_refine', 'plant_validate', 'sylph_profile')}
    default_threads.update(hierarchical_split=max(1, opts.cores - 2),
                           threshold_diagnose=max(1, opts.cores - 2))
    if module in default_threads and known.threads is None:
        worker += ["--threads", str(min(opts.cores, default_threads[module]))]
    local = mode == "local"
    if local and module != "split_summary" and "--allow-local" not in worker:
        worker.append("--allow-local")
    from storage_layout import new_run
    folder = new_run(Path(cfg["work_dir"]) / "jobs" / "qc" / module)
    folder=folder.resolve()
    if module == 'hierarchical_split' and scope['action'] != 'report':
        cfg['hierarchy_report_dir'] = str(folder / 'report')
    snapshot=folder/'effective-config.json' 
    atomic_json(snapshot,cfg)
    config_digest=sha256(snapshot)
    snapshot.chmod(0o444)
    worker=[sys.executable,str(release/'f'/script),
            *(['group-summary'] if module == 'group_summary' else []),
            *frozen_args(worker[2:],snapshot,Path.cwd())]
    logs = Path(cfg["work_dir"]) / "logs" / "qc" / module / folder.name
    logs.mkdir(parents=True, exist_ok=True)
    path = folder / "run.cmd"
    body = ["#!/usr/bin/env bash", "set -euo pipefail",
            "source " + shlex.quote(str(release / "f" / "env.sh")),
            "cd " + shlex.quote(str(Path.cwd())),
            shlex.join([sys.executable, str(release.parent/'0f'/'submit.py'), '--project', 'metag-qc',
                        '--verify-config',str(snapshot),config_digest,str(release)]),
            "exec " + shlex.join(worker)]
    receipt = {"worker": worker,
               "scope": scope,
               "dependency": "", "status": "planned", "source_release": str(release),
               "effective_config": str(snapshot), "config_sha256": config_digest, "submission_cwd": str(Path.cwd())}
    return ScriptWorkflow(path, body,
                          dict(queue=opts.queue, cores=opts.cores, hours=opts.hours, memory_gib=opts.mem_gib),
                          opts.job_name or ('metag.sample' if module == 'hierarchical_split' else 'metag_' + module),
                          logs, mode, receipt, opts.plan_only)


def verify_config(argv):
    snapshot, digest, release = argv
    if sha256(snapshot) != digest: raise RuntimeError('Frozen QC configuration checksum mismatch')
    from scheduler import verify_source
    verify_source(Path(release).parent)
