"""Score four bases on one fixed GRCh38 background with AlphaGenome 1 DNase tracks."""
import argparse
import csv
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import sqlite3

import numpy as np
import pandas as pd
from shared import POPS, reference, stage, targets, write

LENGTH = 16384
MODEL = 'AlphaGenome1:ALL_FOLDS:client0.10.0'
RADIUS = 64


def profile(track):
    matrix = np.asarray(track.values)
    meta = track.metadata
    if matrix.shape != (LENGTH,len(meta)) or not len(meta) or 'name' not in meta:
        raise ValueError('Expected named, 1-bp DNase tracks for the complete model window')
    cols = [c for c in ('name','strand','ontology_curie') if c in meta]
    if meta[cols].isna().any().any():
        raise ValueError('Missing track identifier')
    keys = ['DNASE/'+json.dumps(list(r),separators=(',',':')) for r in meta[cols].astype(str).itertuples(index=False,name=None)]
    center = matrix[LENGTH//2-RADIUS:LENGTH//2+RADIUS+1,:].astype(float)
    if len(set(keys))!=len(keys) or not np.isfinite(center).all() or (center<0).any():
        raise ValueError('Ambiguous track identity or invalid DNase prediction')
    return dict(zip(keys,np.log2(1+center.mean(axis=0))))


def export(panel, fasta, term, predictor, cache, out):
    cache.execute('CREATE TABLE IF NOT EXISTS scores (key TEXT PRIMARY KEY, payload TEXT NOT NULL)')
    schema = None
    audit = []
    with (out/'profiles.tsv').open('w') as handle:
        handle.write(f'##build=GRCh38\n##ontology={term}\n##scorer=log2p1_mean_DNase_129bp\n')
        writer = csv.writer(handle,delimiter='\t',lineterminator='\n')
        writer.writerow('chrom pos ref allele feature_id value semantics background_id model_version'.split())
        for r in panel.itertuples():
            contig = r.chrom.removeprefix('chr')
            left = int(r.pos)-1-LENGTH//2
            if fasta.context(r.chrom,int(r.pos))[1]!=r.ref:
                raise ValueError(f'GRCh38 reference mismatch at {r.chrom}:{r.pos}')
            if left<0 or left+LENGTH>fasta.lengths[contig]:
                audit.append([r.chrom,r.pos,'window_outside_contig']); continue
            seq = fasta._read(contig,left,left+LENGTH)
            if set(seq)-set('ACGT'):
                audit.append([r.chrom,r.pos,'ambiguous_window']); continue
            background = hashlib.sha256(seq.encode()).hexdigest()
            key = f'{MODEL}|{term}|{r.chrom}|{r.pos}|{background}|mean129-log2p1-v1'
            for base in 'ACGT':
                ck = key+'|'+base
                entry = cache.execute('SELECT payload FROM scores WHERE key=?',(ck,)).fetchone()
                if entry:
                    vector = json.loads(entry[0])
                else:
                    variant = seq[:LENGTH//2]+base+seq[LENGTH//2+1:]
                    vector = profile(predictor(variant))
                    with cache:
                        cache.execute('INSERT OR IGNORE INTO scores VALUES (?,?)',(ck,json.dumps(vector,allow_nan=False)))
                if schema is None:
                    schema = sorted(vector)
                if set(schema)!=set(vector):
                    raise ValueError(f'Track panel changed at {r.chrom}:{r.pos}')
                for fid in schema:
                    writer.writerow([r.chrom,r.pos,r.ref,base,fid,vector[fid],'allele_activity',background,MODEL])
            audit.append([r.chrom,r.pos,'complete'])
    if not schema:
        raise ValueError('No complete prediction windows')
    write(pd.DataFrame(dict(feature_id=schema,modality='DNASE',scale=1.,active_threshold=1.,
                            provenance='log2(1+mean_DNase_signal_in_fixed_129bp_window)')),out/'features.tsv')
    write(pd.DataFrame(audit,columns=['chrom','pos','status']),out/'profile_coverage.tsv')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    inputs=p.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--cross-root',type=Path)
    inputs.add_argument('--panel',action='append',type=Path,help='Matched-panel TSV. Repeat for a second population.')
    p.add_argument('--fasta',type=Path,required=True)
    p.add_argument('--ontology',required=True,help='One tissue ontology term, fixed before scoring')
    p.add_argument('--cache',required=True,type=Path,help='Persistent SQLite cache for resume')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if importlib.metadata.version('alphagenome')!='0.10.0':
        p.error('This adapter uses alphagenome==0.10.0')
    from alphagenome.models.v1 import dna_client
    model=dna_client.create(os.environ['ALPHA_GENOME_API_KEY'],model_version=dna_client.ModelVersion.ALL_FOLDS,timeout=60)
    def predict(seq):
        return model.predict_sequence(seq,requested_outputs=[dna_client.OutputType.DNASE],ontology_terms=[a.ontology]).dnase
    frames=([pd.read_table(path) for path in a.panel] if a.panel else [targets(a.cross_root,pop) for pop in POPS])
    panel=pd.concat([frame[['chrom','pos','ref']] for frame in frames]).drop_duplicates()
    if panel.duplicated(['chrom','pos']).any():
        raise ValueError('REF differs between populations')
    a.cache.parent.mkdir(parents=True,exist_ok=True)
    with stage(a.out) as out, reference(a.fasta) as fasta, sqlite3.connect(a.cache,timeout=90) as cache:
        export(panel.sort_values(['chrom','pos']),fasta,a.ontology,predict,cache,out)
        (out/'settings.json').write_text(json.dumps(dict(model=MODEL,ontology=a.ontology,window=LENGTH,
                    center_width=2*RADIUS+1,unique_sites=len(panel)),indent=2)+'\n')


if __name__=='__main__':
    main()
