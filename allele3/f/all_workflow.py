#!/usr/bin/env python3
"""Schedule downstream multi-ALT analyses and inventory the available tests."""
from __future__ import annotations

# Input inventory and prespecified downstream contrasts (metadata-only planning).
import csv
import json
import os
from pathlib import Path
import sys

from product_paths import defaults, configured_path
from product_paths import data_path
from gu_segments import COHORTS, GU_CHROMS, inventory, lift_program

MODULE = {'alphagenome':'avi_window_enrichment','herv':'herv_region_enrichment',
          'archaic':'archaic_tract_enrichment','alleles':'alt_impact_similarity'}
RETAIN = {'1.ancient_pca','2.herv_scan','3.allele3_scan','4.avi_scan'}
AUTOSOMES = tuple('chr'+str(n) for n in range(1,23))

def pathenv(key, default):
    return Path(os.environ.get(key) or default).expanduser().absolute()

def restorable(path, analysis):
    path = Path(path).resolve()
    return not path.is_relative_to(analysis) or (path!=analysis and path.relative_to(analysis).parts[0] in RETAIN)

def shard_path(store, recorded):
    recorded = Path(recorded)
    local = Path(store)/'shards'/recorded.name
    return local if local.is_file() else Path(store)/recorded

def manifest(store):
    return data_path(Path(store),'qc')/'manifest.json'

def inputs(out, chroms=AUTOSOMES):
    out=Path(out).resolve()
    d=defaults()
    gen=Path(configured_path('DIR_GEN'))
    summary=Path(d['summary'])
    stores={target:summary/target for target in ('gnomad','allofus')}
    pca=pathenv('PCA3D_OUT',gen/'ancient/38/pca3d')
    detail=Path(d['detailed'])
    avi=Path(d['avi'])
    atlas=pathenv('ALLELE_ATLAS_DIR',configured_path('DIR_ANNOT','alphagenome/38'))
    pca_files=[pca/name for name in ('tables/sample_metadata.tsv','coordinates/all.sscore','basis/ref.acount',
                                      'basis/ref.eigenvec.allele','basis/ld.prune.in')]
    records={}
    def add(name,path,files,required=True,detail=''):
        files=list(files)
        missing=[str(p) for p in files if not p.is_file()]
        unsafe=[str(p) for p in files if p.is_file() and not restorable(p,out)]
        reason=detail or ('missing '+', '.join(missing[:3]) if missing else '')
        if unsafe:reason='depends on a directory marked for deletion: '+', '.join(unsafe[:3])
        records[name]=dict(path=str(path),status='unavailable' if reason else 'ready',reason=reason,required=required)
    add('pca',pca,pca_files)
    run=detail/'run.json'
    files=[run];problem=''
    if run.is_file():
        from scan_store import load_run_metadata
        try:
            for shard in load_run_metadata(detail)['shards']:
                files.extend(Path(shard)/name for name in ('COMPLETE.json','scan.json','multiallelic_sites.tsv.gz','multiallelic_alleles.tsv.gz','strata.tsv.gz'))
        except (ValueError,KeyError) as exc:problem=str(exc)
    add('detailed',detail,files,detail=problem)
    for target,store in stores.items():
        receipt=manifest(store);files=[receipt];populations=[];reason=''
        if receipt.is_file():
            meta=json.loads(receipt.read_text())
            if meta.get('status')!='complete' or meta.get('build')!='GRCh38' or meta.get('target')!=target:
                reason='expected a complete GRCh38 '+target+' summary'
            shards={r['chrom']:r for r in meta.get('shards',[])}
            for c in chroms:
                files.append(shard_path(store,shards[c]['file']) if c in shards else store/'shards'/(c+'.sites.tsv.gz'))
                if c not in shards:reason='missing '+c+' in the scan manifest'
            populations=meta.get('populations',[])
            if 'ALL' not in populations:reason='pooled ALL population is absent from the scan manifest'
        add(target,store,files,target=='gnomad',reason)
        records[target]['populations']=populations
    afile=manifest(avi)
    add('avi',avi,[afile,avi/'cutoffs.tsv',avi/'hotspots.bed',
                   *(avi/'shards'/(c+'.windows.tsv.gz') for c in chroms)],
        detail='incomplete AVI manifest' if afile.is_file() and json.loads(afile.read_text()).get('status')!='complete' else '')
    def vcf(c):
        return next((atlas/(s+ext) for s in (c,c[3:]) for ext in ('.vcf.bgz','.vcf.gz','.vcf') if (atlas/(s+ext)).is_file()),atlas/(c+'.vcf.bgz'))
    add('atlas',atlas,[vcf(c) for c in chroms])
    fasta=pathenv('ALLELE_FASTA',gen/'1hgp/38/fasta/GRCH38.fasta.gz')
    indexes=[fasta,Path(str(fasta)+'.fai')]
    if fasta.name.endswith(('.gz','.bgz')):indexes.append(Path(str(fasta)+'.gzi'))
    add('fasta',fasta,indexes)
    ancient=gen/'ancient/38/ancient'
    variants=next((Path(str(ancient)+ext) for ext in ('.pvar','.pvar.zst') if Path(str(ancient)+ext).is_file()),Path(str(ancient)+'.pvar'))
    add('ancient_genotypes',ancient,[Path(str(ancient)+'.pgen'),variants,Path(str(ancient)+'.psam'),gen/'ancient/files/HighQualityVariants.tsv'])
    aux=[Path(configured_path('DIR_FILES','liftOver',f)) for f in ('hg19ToHg38.over.chain.gz','hg38ToHg19.over.chain.gz')]
    fasta37=gen/'1hgp/37/fasta/GRCH37.fasta.gz'
    add('ancient_liftover',fasta37,[*aux,fasta37,Path(str(fasta37)+'.fai'),Path(str(fasta37)+'.gzi')])
    reference=pathenv('ALLELE_HERV_REFERENCE_BED',pathenv('ALLELE_HERV_SCAN_STORE',out/'2.herv_scan')/'reference_herv.bed')
    joined=pathenv('ALLELE_ERV_JOINED',configured_path('DIR_ANNOT','repeats/hg38/rmskJoinedCurrent.txt.gz'))
    herv=reference if reference.is_file() or not joined.is_file() else joined
    add('herv',herv,[herv]);records['herv']['option']='--herv-bed' if herv==reference else '--erv-joined'
    for k,env,fallback in [('low_mappability','ALLELE_LOW_MAPPABILITY_BED',configured_path('DIR_FILES','allele3/umap/hg38.k100.lt1.bed.gz')),
                           ('repeat_mask','ALLELE_REPEAT_MASK_BED',configured_path('DIR_GEN','1hgp/38/genomicSuperDups.bed'))]:
        file=pathenv(env,fallback);add(k,file,[file],False)
    records['repeat_mask']['required']=True
    gu_root=pathenv('ALLELE_IBDMIX_ROOT',configured_path('ANALYSIS_ROOT','gu/ibdmix/38'))
    cache=pathenv('ALLELE_ARCHAIC_CACHE',out/'main'/'archaic_overlap')
    chain=pathenv('ALLELE_CHAIN37TO38',configured_path('DIR_FILES','liftOver/hg19ToHg38.over.chain.gz'))
    lift=lift_program()
    for cohort in COHORTS:
        raw=gu_root/cohort/'raw'
        units,skipped=inventory(raw,GU_CHROMS,chain,lift) if raw.is_dir() else ({},{})
        reason='' if units else ('Missing '+str(raw) if not raw.is_dir() else next(iter(skipped.values()),'No GU inputs'))
        records['archaic/'+cohort]=dict(path=str(raw),status='ready' if units else 'skipped',required=False,
            reason=reason,chain=str(chain),lift=lift,track=str(cache/cohort/'track.json'),
            skipped_chromosomes=skipped,chromosomes=list(units))
    return records

def designs(rec, results):
    rows=[]
    masks=[rec[k]['path'] for k in ('low_mappability','repeat_mask') if rec[k]['status']=='ready']
    def add(reference,target,population='ALL',design='primary',cohort=''):
        mod=MODULE[reference]; suffix={'primary':'','shared_af':'_shared_af_'+population,'mean_adjusted':'_mean_adjusted'}[design]
        dest=Path(results)/mod/cohort/(target+suffix)
        keys=[target]+({'alphagenome':['avi','fasta'],'alleles':['atlas'],'herv':['herv','fasta'],'archaic':['archaic/'+cohort,'fasta']}[reference])
        peer='allofus' if target=='gnomad' else 'gnomad'
        if design=='shared_af':keys.append(peer)
        issues=[k+': '+rec[k]['reason'] for k in keys if rec[k]['status']!='ready']
        for k in keys:
            if k in ('gnomad','allofus') and rec[k]['status']=='ready' and population not in rec[k]['populations']:
                issues.append(k+' has no '+population+' stratum')
        args=[mod,'--target',target,'--scan-dir',rec[target]['path'],'--population',population,'--out',str(dest)]
        if design=='shared_af':
            args+=['--threshold-kind','AF','--min-af','0.0001','--peer-scan-dir',rec[peer]['path']]
        if design=='mean_adjusted':args+=['--match-window-mean']
        if reference=='alphagenome':args+=['--avi-dir',rec['avi']['path']]
        if reference=='alleles':args+=['--atlas-dir',rec['atlas']['path']]
        else:args+=['--fasta',rec['fasta']['path']]
        if reference=='herv':args += [rec['herv']['option'],rec['herv']['path']]
        if reference=='archaic':
            a=rec['archaic/'+cohort];args+=['--archaic-dir',a['path'],'--archaic-track',a['track']]
        for mask in masks:args+=['--exclude-bed',mask]
        rows.append(dict(module=mod,reference=reference,target=target,gu_cohort=cohort,population=population,design=design,
                         out=str(dest),argv=args,status=('skipped' if reference=='archaic' and rec['archaic/'+cohort]['status']=='skipped' else
                                 'unavailable' if issues else 'ready'),reason=' | '.join(issues),
                         masks=' | '.join(masks) or 'none supplied'))
    for target in ('gnomad','allofus'):
        for ref in MODULE:
            if ref=='archaic':
                for cohort in COHORTS:add(ref,target,cohort=cohort)
            else:add(ref,target)
    add('alphagenome','gnomad',design='mean_adjusted')
    pops=list(dict.fromkeys(s.strip().upper() for s in os.environ.get('ALLELE_REPLICATION_POPULATIONS','ALL,AFR').split(',') if s.strip()))
    for pop in pops:
        if not pop.isalnum():raise ValueError('Invalid population label '+pop)
        for ref in ('alphagenome','alleles','herv'):
            for target in ('gnomad','allofus'):add(ref,target,pop,'shared_af')
    return rows

def show(rec):
    for key,r in rec.items():
        info=r['reason']
        if key.startswith('archaic/') and r.get('skipped_chromosomes'):
            info+=' skipped chromosomes='+','.join(r['skipped_chromosomes'])
        if key in ('gnomad','allofus') and r.get('populations'):
            info=(info+'  ' if info else '')+'populations='+','.join(r['populations'])
        print(f"{key:18} {r['status']:11} {r['path']}  {info}")
    fixes={'repeat_mask':'./allele3.sh run (prepares genomicSuperDups.bed from gen/1hgp/38/genomicSuperDups.txt.gz)',
           'pca':'./1.ancient_pca.sh run --wait TRUE',
           'detailed':'./3.allele3_scan.sh scan --target gnomad --mode detailed --wait TRUE',
           'gnomad':'./3.allele3_scan.sh scan --target gnomad --mode summary --populations all --wait TRUE',
           'allofus':'./3.allele3_scan.sh scan --target allofus --mode summary --populations all --wait TRUE',
           'avi':'./4.avi_scan.sh run --wait TRUE',
           'herv':'./2.herv_scan.sh summarize --wait TRUE (when per-sample products exist)'}
    for key,command in fixes.items():
        if rec[key]['status']!='ready':
            print('If the original product cannot be located: '+command)
        elif key in ('gnomad','allofus'):
            pops=set(os.environ.get('ALLELE_REPLICATION_POPULATIONS','ALL,AFR').upper().replace(' ','').split(','))
            if pops-set(rec[key]['populations']):
                print('For ancestry replication only, if the source supplies these strata: '+command)
    if rec['detailed']['status']!='ready':
        print('Detailed native store: set ALLELE_SCAN_STORE to its existing directory with run.json and shards; if absent, run ./3.allele3_scan.sh scan --target gnomad --mode detailed.')
    return any(r['required'] and r['status']!='ready' for r in rec.values())

def publish(out, rows, sources):
    from research_common import write_tsv
    import tempfile
    root=Path(out); dest=root;dest.mkdir(parents=True,exist_ok=True)
    for row in rows:
        if row['design']=='core' and row['status']=='ready':
            if json.loads(Path(row['out']).read_text()).get('status')!='complete':raise ValueError('Missing core completion: '+row['module'])
            row['status']='complete'
        elif row['status']=='ready':
            receipt=manifest(row['out'])
            info=json.loads(receipt.read_text())
            if row['reference']=='archaic' and info.get('status')=='skipped':
                row.update(status='skipped',reason=info.get('reason','No usable GU intervals'))
            elif info.get('status')=='complete':
                row['status']='complete'
                if row['reference']=='archaic':
                    skipped=info.get('reference',{}).get('skipped_chromosomes',{})
                    row['reason']='; '.join(c+' '+r for c,r in skipped.items())
            else:
                raise ValueError('Incomplete '+str(receipt))
    for name in ('cross_cohort','population'):
        path=root/name/'workflow.json'
        if path.is_file():
            result=json.loads(path.read_text())
            rows.append(dict(module=name,design='cohort',out=str(path.parent),status=result['status'],
                             reason=result['action'],population='ALL,AFR' if name=='cross_cohort' else 'gnomAD groups'))
    status=root/'hypotheses/status.tsv'
    if status.is_file():
        with status.open() as handle:
            for part in csv.DictReader(handle,delimiter='\t'):
                rows.append(dict(module='hypotheses',design=part['module'],out=str(status.parent),
                                 status=part['status'],reason=part['reason']))
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        for name,fields,data in [('study_status',['module','reference','target','population','gu_cohort','design','status','reason','masks','out'],rows),
                                  ('study_inputs',['source','path','status','reason','required'],[dict(v,source=k) for k,v in sources.items()])]:
            path=Path(tmp)/(name+'.tsv')
            write_tsv(path,fields,[{k:r.get(k,'') for k in fields} for r in data]);os.replace(path,dest/path.name)
    reports=root;reports.mkdir(exist_ok=True)
    from research_common import html_report,html_table
    html_report(reports/'study_index.html','Multi-ALT study',[('Planned analyses', html_table(rows,['module','target','gu_cohort','population','design','status','reason'],limit=len(rows)))])


# All workflow
import argparse
import hashlib
import re
import shlex
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / "config/workflow.json"


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--modules", help="Comma-separated modules in execution order")
    p.add_argument("--config", type=Path, default=DEFAULT_CONFIG,
                   help="Ordered scientific steps; default config/workflow.json")
    p.add_argument("--out", type=Path,
                   help="Analysis root containing all module outputs")
    p.add_argument("--python", default=os.environ.get("ALLELE_PYTHON", sys.executable))
    p.add_argument("--plan-only", action="store_true")
    return p


def load_steps(config, out, python, cores, memory_gib, *, pca=None, scan=None):
    """Expand named paths without a shell, imports, or genomic input reads."""
    from workflow_paths import configured_path
    variables = dict(os.environ)
    variables.update(
        ALLELE_RESULT_ROOT=str(__import__('product_paths').defaults()['results']),
        ALLELE_ROOT=str(ROOT), ALLELE_ANALYSIS_ROOT=str(Path(out).absolute()),
        DIR_DATA=os.environ.get("DIR_DATA", configured_path("DIR_BIG")),
        DIR_GEN=str(Path(configured_path("DIR_GEN")).expanduser().absolute()),
        DIR_FILES=os.environ.get("DIR_FILES", configured_path("DIR_FILES")),
        PCA3D_OUT=str(pca if pca is not None else pca_root()),
        ALLELE_SCAN_STORE=str(scan if scan is not None else scan_root(out)),
        ALLELE_PYTHON=str(python), CORES=str(cores),
        SCAN_JOBS=str(min(4, cores)), PCA_THREADS=str(min(4, cores)),
        PCA_MEMORY_MB=str(max(512, min(65536, int(memory_gib * 768)))),
        CENSUS_JOBS=str(min(8, cores)), CENSUS_CORES=str(cores))
    raw = json.loads(Path(config).read_text())
    if set(raw) != {"steps"} or not isinstance(raw["steps"], list) or not raw["steps"]:
        raise ValueError("Workflow config must contain a nonempty steps array")
    token = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)\}")
    def expand(value):
        if not isinstance(value, str) or any(c in value for c in ("\n", "\r", "\0")):
            raise ValueError("Every workflow argument must be a single text value")
        def replace(match):
            key = match.group(1)
            if key not in variables:
                raise ValueError("Undefined workflow variable: " + key)
            return variables[key]
        return token.sub(replace, value)
    result = []
    for item in raw["steps"]:
        if set(item) != {"name", "argv"} or not re.fullmatch(r"[a-z][a-z0-9_]*", item["name"]):
            raise ValueError("Each step needs a unique lower-case name and argv")
        if not isinstance(item["argv"], list) or not item["argv"]:
            raise ValueError("Empty step argv: " + item["name"])
        args = [expand(value) for value in item["argv"]]
        if any(a in {"--submit", "--write-cmd", "--wait", "--job-dir", "--replace"} for a in args):
            raise ValueError("Set execution and replacement options on allele3.sh run, not individual config steps")
        result.append(dict(name=item["name"], argv=args))
    if len({s["name"] for s in result}) != len(result):
        raise ValueError("Duplicate workflow step name")
    return result


def pca_root():
    from workflow_paths import configured_path
    return Path(os.environ.get('PCA3D_OUT', configured_path('DIR_GEN','ancient/38/pca3d'))).expanduser().absolute()


def scan_root(out):
    from workflow_paths import configured_path
    return Path(os.environ.get('ALLELE_SCAN_STORE', str(__import__('product_paths').defaults()['detailed']))).expanduser().absolute()


def check_prerequisites(out, *, pca=None, scan=None):
    """Check only required input paths, without size/hash or receipt audits."""
    from analysis_integrity import resolve_result_input
    out = Path(out).expanduser().absolute()
    pca = Path(pca) if pca is not None else pca_root()
    inputs = {
        "1.ancient_pca.sh": [pca / name for name in (
            "tables/sample_metadata.tsv", "coordinates/all.sscore",
            "basis/ref.acount", "basis/ref.eigenvec.allele", "basis/ld.prune.in")],
        "3.allele3_scan.sh": [Path(resolve_result_input(scan if scan is not None else scan_root(out))) / "run.json"],
    }
    scan_store = Path(scan if scan is not None else scan_root(out))
    if not (scan_store / 'run.json').is_file() and (scan_store / 'metadata/run.json').is_file():
        print('[allele3 input incomplete] Detailed scan contains published reports and metadata only; native runtime inputs must be regenerated with 3.allele3_scan.sh scan --target gnomad --mode detailed.', file=sys.stderr)
    # Census is independent: downstream analyses do not consume its reports.
    failures = []
    for script, paths in inputs.items():
        missing = [str(path) for path in paths if not path.is_file()]
        if missing:
            failures.append(script)
            print(f"[allele3 input missing] {script}: " + "; ".join(missing),
                  file=sys.stderr, flush=True)
            command = (script + " scan --target gnomad --mode detailed"
                       if script == "3.allele3_scan.sh" else script)
            print("Run the independent " + command + " first, then rerun allele3.sh run.",
                  file=sys.stderr, flush=True)
    if failures:
        raise ValueError("Required inputs missing; no downstream analysis started.")
    print("[allele3 inputs OK] Required PCA files and scan manifest exist.",
          file=sys.stderr, flush=True)


EXTRA = ('cross_cohort', 'population', 'hypotheses', 'spectrum')


def finish_plan(plan, requested, python, products, resource, *, inventory=True):
    from batch_workflows import add_job
    jobs = list(plan['jobs'])
    plan['jobs'] = []
    previous = []
    for module in requested:
        if module in EXTRA:
            add_job(plan, module, [python, ROOT/'f/integrated_modules.py', module,
                    '--result-root', products, '--workers', min(20 if module=='spectrum' else 4, resource['cores'])],
                    python, deps=previous, resource=resource,
                    outputs=[products/module/('status.tsv' if module=='hypotheses' else 'workflow.json')]+
                            ([products/module/k for k in ('rank_effects.tsv','rank_yield.tsv','same_site.tsv','balance_effects.tsv','choice_transfer.tsv')] if module=='spectrum' else []))
            if module=='spectrum' and os.getenv('ALLELE_ALLOW_MISSING_AGE','FALSE')!='TRUE':
                plan['jobs'][-1]['outputs'].extend(str((products/module/k).resolve()) for k in
                    ('turnover_summary.tsv','turnover_modern.tsv','turnover_loci.tsv','turnover_flow.tsv'))
            previous = [module]
            continue
        group = [j for j in jobs if j['id'].split('.')[0] == module or
                 (module=='archaic_tract_enrichment' and j['id'].startswith('gu_track.'))]
        group_ids = {j['id'] for j in group}
        for job in group:
            job['deps'] = list(dict.fromkeys(previous + [d for d in job['deps'] if d in group_ids]))
        plan['jobs'].extend(group)
        if group:
            previous = [j['id'] for j in group if not any(j['id'] in k['deps'] for k in group)]
    if inventory:
        job = next(j for j in jobs if j['id']=='study_inventory')
        job['deps'] = previous
        plan['jobs'].append(job)
        from batch_workflows import resources
        root=Path(os.environ.get('ALLELE_ANALYSIS_ROOT') or products.parent)
        dest=root/'main/rank_gradient'
        cores=max(1,min(int(resource['cores']),6))
        # Rank already runs the audit, Reich checks and dated partition once.
        # Modern must read the snapshot published by that same job.
        arch=root/'main/architecture'
        modern=root/'main/modern'
        add_job(plan,'rank',[python,ROOT/'f/rank_gradient.py','run','--from-products',
                  '--analysis-root',root,'--cores',cores,'--ancient','required'],
                python,deps=['study_inventory'],resource=resources(cores,96,120),
                outputs=[dest/n for n in ('source/SourceRun.json','results/RankGradientRun.json',
                         'reich/ReichCheckRun.json','reich/ReichPairAudit.tsv','reich/ReichByRegion.tsv')]
                        +[arch/n for n in ('ArchitectureRun.json','RegionalPartition.tsv')])
        add_job(plan,'modern',[python,ROOT/'f/architecture.py','modern',
                  '--analysis-root',root,'--cores',cores],
                python,deps=['rank'],resource=resources(cores,32,120),
                outputs=[modern/n for n in ('ModernRun.json','Modern.tsv','ModernBlocks.tsv')])
        for job in plan['jobs'][-2:]:
            job['env']['ALLELE_ANALYSIS_ROOT']=str(root)
            job['env']['ALLELE_SUMMARY_STORE']=os.getenv('ALLELE_SUMMARY_STORE') or str(root/'3.allele3_scan')
        plan['provenance']['rank_stages']=['audit','rank','reich','architecture']
    plan['provenance']['module_order'] = list(requested) + (['rank','modern'] if inventory else [])


def build_plan(argv, mode, python):
    from batch_workflows import base_plan, add_job, resources, env_paths
    a = parser().parse_args(argv)
    out = (a.out or Path(env_paths()[2])).expanduser().absolute()
    attachments=[]
    automatic = a.config.resolve() == DEFAULT_CONFIG.resolve()
    products = __import__('product_paths').defaults()['results']
    standard = [s['name'] for s in json.loads(DEFAULT_CONFIG.read_text())['steps']] + list(MODULE.values()) + list(EXTRA)
    ordered = a.modules.split(',') if a.modules is not None else standard
    if len(ordered)!=len(set(ordered)) or set(ordered)-set(standard):
        raise ValueError('Use unique modules from: ' + ','.join(standard))
    if a.modules and not automatic:
        raise ValueError('Use --modules with the default config only')
    if automatic and set(ordered) <= set(EXTRA):
        plan = base_plan('all', mode)
        resource = resources(20, 96, 120) if 'spectrum' in ordered else resources(4, 16, 120)
        finish_plan(plan, ordered, python, products, resource, inventory=False)
        return plan, [], out
    sources = inputs(out) if automatic else {}
    if automatic:
        show(sources)
        if not a.plan_only and sources['repeat_mask']['status']!='ready':
            raise ValueError('Missing genomicSuperDups.bed: use allele3.sh run to prepare it from gen/1hgp/38/genomicSuperDups.txt.gz')
    pca = Path(sources['pca']['path']) if automatic else pca_root()
    scan = Path(sources['detailed']['path']) if automatic else scan_root(out)
    if not automatic:check_prerequisites(out, pca=pca, scan=scan)
    resource = resources(40 if mode == "hpc" else min(16, os.cpu_count() or 1),
                         160 if mode == "hpc" else 32, 120)
    steps = load_steps(a.config, out, python, resource["cores"], resource["memory_gib"], pca=pca, scan=scan)
    plan = base_plan("all", mode)
    plan["max_running"] = 1
    plan["local_memory_gib"] = resource["memory_gib"]
    common_env=dict(ALLELE_ANALYSIS_ROOT=str(out),PCA3D_ANALYSIS_ROOT=str(out),PCA3D_OUT=str(pca),
                    ALLELE_SCAN_STORE=str(scan),ALLELE_METADATA=str(pca/'tables/sample_metadata.tsv'),
                    ALLELE_COORDINATES=str(pca/'coordinates/all.sscore'),PCA3D_REUSE_BASIS=str(pca/'basis'),
                    PCA3D_METADATA=str(pca/'tables/sample_metadata.tsv'),PCA3D_EIGENVEC=str(pca/'coordinates/all.sscore'))
    if not automatic:
        done=out/'qc/all.json'
        add_job(plan,'configured_analyses',[python,__file__,'worker','--out',out,'--steps-json',json.dumps(steps)],
                python,resource=resource,outputs=[done])
        plan['jobs'][-1]['env'].update(common_env)
    else:
        products = __import__('product_paths').defaults()['results']
        studies = designs(sources, products)
        requirements={'environment':(), 'hotspots':('detailed','atlas'), 'density':('detailed',),
                      'herv_enrichment':('detailed','pca','herv','ancient_genotypes','ancient_liftover'),
                      'allele_time':('pca','ancient_genotypes','ancient_liftover'), 'space':('pca','ancient_genotypes'),
                      'base_simulation':()}
        parents={'allele_time':['hotspots'],'space':['allele_time']}
        core=[]
        ready=set()
        plan['max_running'] = int(os.environ.get('ALLELE_MAX_RUNNING', 0))
        for step in steps:
            name=step['name'];deps=parents.get(name,[])
            missing=[k+': '+sources[k]['reason'] for k in requirements[name] if sources[k]['status']!='ready']
            missing += [dep+' unavailable' for dep in deps if dep not in ready]
            receipt=out/'qc'/'steps'/(name+'.json')
            row=dict(module=name,reference='',target='',population='',design='core',out=str(receipt),
                     status='unavailable' if missing else 'ready',reason=' | '.join(missing),masks='')
            core.append(row)
            if missing:continue
            ready.add(name)
            add_job(plan,name,[python,__file__,'core-step',receipt,name,json.dumps(step['argv'])],python,
                    deps=(deps or (['environment'] if name!='environment' else [])),resource=resource,outputs=[receipt])
            plan['jobs'][-1]['env'].update(common_env)
        cohorts=sorted({row['gu_cohort'] for row in studies if row['gu_cohort'] and row['status']=='ready'})
        for cohort in cohorts:
            source=sources['archaic/'+cohort]
            dest=Path(source['track']).parent
            add_job(plan,'gu_track.'+cohort,[python,ROOT/'f/gu_segments.py','--raw',source['path'],
                    '--out',dest,'--chain',source['chain'],'--liftover',source['lift']],python,
                    resource=resources(1,8,24),outputs=[source['track'],dest/'annotations/archaic.bed',
                                                       dest/'annotations/archaic_coverage.tsv'])
        for row in studies:
            if row['status']!='ready':continue
            cohort=row['gu_cohort']
            job_id='.'.join(x for x in (row['module'],cohort,Path(row['out']).name) if x)
            add_job(plan,job_id,['bash',ROOT/'allele3.sh',*row['argv']],python,
                    deps=['gu_track.'+cohort] if cohort else [],resource=resource,outputs=[manifest(row['out'])])
        # Individual haplotype assignments require evidence beyond native unphased raw calls.
        studies.append(dict(module='archaic_carrier_genotypes',reference='archaic',target='1kg',population='ALL',
                       design='individual_followup',out=str(products/'archaic_carrier_genotypes'/'1kg'),status='skipped',
                       reason='GU native unphased tract overlap only',masks=''))
        parents_used={d for job in plan['jobs'] for d in job['deps']}
        dependencies=[job['id'] for job in plan['jobs'] if job['id'] not in parents_used]
        inventory = [{k:v for k,v in row.items() if k!='argv'} for row in [*core,*studies]]
        inventory_data=dict(rows=inventory,sources=sources)
        digest=hashlib.sha256(json.dumps(inventory_data,sort_keys=True).encode()).hexdigest()[:24]
        inventory_file=out/'jobs'/('study_inputs_'+digest+'.json')
        attachments.append((inventory_file,inventory_data))
        add_job(plan,'study_inventory',[python,ROOT/'f/all_workflow.py','study-workflow','publish',products,
                    inventory_file],python,deps=dependencies,
                resource=resources(1,2,1),outputs=[products/'study_status.tsv',products/'study_index.html'])
        plan['provenance'].update(studies=inventory,scheduling='explicit dependencies and independent cohorts; inventory after successful scheduled jobs')
    if automatic:
        inactive=[s['module']+'/'+(s['target'] or 'core')+' ('+s['design']+')' for s in inventory if s['status']=='unavailable']
        if inactive:print('[allele3] Unavailable studies: '+', '.join(inactive),file=sys.stderr,flush=True)
    if automatic:
        finish_plan(plan, ordered, python, products, resource, inventory=ordered==standard)
        if ordered != standard:
            active={j['id'].split('.')[0] for j in plan['jobs']}
            missing=set(ordered)-active
            if missing and not a.plan_only:
                raise ValueError('Selected modules have no ready jobs: '+', '.join(sorted(missing)))
            attachments=[]
    return plan, attachments, out


def run_steps(steps, out, *, runner=None):
    """Stop immediately on failure and record unstarted steps as blocked."""
    from analysis_integrity import atomic_json
    from batch_workflows import pipeline_file_lock, pipeline_worker_guard
    pipeline_worker_guard()
    out = Path(out).absolute()
    check_prerequisites(out)
    # Check coordinate provenance before hours of downstream computation.
    # Full receipt/hash checks belong to the allocated worker, not the planner.
    if runner is None:
        from pca import frame_read_scores
        frame_read_scores(pca_root() / 'coordinates/all.sscore', 2,
                          basis_dir=pca_root() / 'basis')
    runner = runner or subprocess.run
    record = dict(status="running", steps=[], started=time.time())
    path = out / "qc/all.json"
    environment = dict(os.environ, WORKFLOW_WORKER="1", ALLELE_BATCH_WORKER="1",
                       ALLELE_IN_COMPUTE="1", ALLELE_ANALYSIS_ROOT=str(out),
                       CUDA_VISIBLE_DEVICES="", WORKFLOW_DEVICE="cpu")
    with pipeline_file_lock(out / "qc/all.lock", nonblocking=True):
        atomic_json(path, record)
        for index, step in enumerate(steps):
            print(f"[allele3 {index + 1}/{len(steps)}] {step['name']}: {shlex.join(step['argv'])}", flush=True)
            row = dict(name=step["name"], status="running", started=time.time())
            record["steps"].append(row)
            atomic_json(path, record)
            try:
                code = runner(step["argv"], cwd=ROOT, env=environment).returncode
            except OSError as exc:
                code = 1
                row["error"] = str(exc)
            row.update(status="complete" if code == 0 else "failed", returncode=code, finished=time.time())
            if code:
                record["steps"].extend(dict(name=s["name"], status="blocked", blocked_by=step["name"])
                                       for s in steps[index + 1:])
                record.update(status="failed", finished=time.time())
                atomic_json(path, record)
                return code
            atomic_json(path, record)
        record.update(status="complete", finished=time.time())
        atomic_json(path, record)
        return 0


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1]==['core-step']:
        from analysis_integrity import atomic_json
        from batch_workflows import pipeline_worker_guard
        pipeline_worker_guard()
        dest,name,args=Path(argv[1]),argv[2],json.loads(argv[3])
        atomic_json(dest,dict(module=name,status='running'))
        try:
            if name in ('herv_enrichment','allele_time','space'):
                from pca import frame_read_scores
                frame_read_scores(pca_root()/'coordinates/all.sscore',2,basis_dir=pca_root()/'basis')
            code=subprocess.run(args,cwd=ROOT).returncode
        except Exception as exc:
            atomic_json(dest,dict(module=name,status='failed',returncode=1,error=str(exc)))
            raise
        atomic_json(dest,dict(module=name,status='complete' if code==0 else 'failed',returncode=code))
        return code
    if argv[:1] == ["worker"]:
        p = argparse.ArgumentParser(description=__doc__)
        p.add_argument("--out", required=True)
        p.add_argument("--steps-json", required=True)
        a = p.parse_args(argv[1:])
        return run_steps(json.loads(a.steps_json), a.out)
    parser().parse_args(argv)
    raise ValueError("Use bash allele3.sh run to create or submit the workflow")


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["study-workflow"]:
        del sys.argv[1]
        if sys.argv[1]=='check':
            sys.exit(int(show(inputs(defaults()['analysis']))))
        if sys.argv[1]=='publish':
            plan=json.loads(Path(sys.argv[3]).read_text())
            publish(sys.argv[2],plan['rows'],plan['sources'])
    else:
        try:
            raise SystemExit(main())
        except (OSError, ValueError, RuntimeError) as exc:
            raise SystemExit("allele3-all: " + str(exc))
