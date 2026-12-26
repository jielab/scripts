"""Regression tests for parallel common-support inference and code identities."""

# Test jobfix primary
# Regression: source-sharded reduction must equal the merged input estimator.
import csv,gzip,tempfile,unittest,os
from pathlib import Path
from unittest.mock import patch
from primary_counts import summarize,workers_for
class PrimaryTests(unittest.TestCase):
 def test_shards_equal_merged(self):
  with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ,{'ALLELE_ALLOCATED_CORES':'2'}):
   root=Path(tmp);gp=[];ep=[];allg=[];alle=[]
   def write(name,rows):
    p=root/name
    with gzip.open(p,'wt') as f:
     w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    return p
   for i in range(1,4):
    r=dict(chrom=str(i),context='AAA',af_bin='a',an_bin='n',sensitivity='strict',population_mode='all',threshold='5',n_sites=str(100+i),n_multi=str(i))
    g=[r];e=[dict(r,label='family:ERV1',block_id='b'+str(i))]
    gp.append(write('g'+str(i)+'.gz',g));ep.append(write('e'+str(i)+'.gz',e));allg+=g;alle+=e
   summarize(gp,ep,root/'shards');summarize([write('g.gz',allg)],[write('e.gz',alle)],root/'merged')
   self.assertEqual((root/'shards/enrichment_summary.tsv').read_text(),(root/'merged/enrichment_summary.tsv').read_text())
   self.assertEqual(workers_for(24),2)


# Test summary parallel
import herv
import batch_runner

class SummaryTests(unittest.TestCase):
    def test_retry_omits_only_verified_completed_scheduler_parent(self):
        parent = dict(id='parent', deps=[], throttle_after=None)
        child = dict(id='child', deps=['parent'], throttle_after=None)
        plan = dict(identity='test', jobs=[parent, child])
        state = dict(jobs={'parent': dict(status='submitted', job_id=1),
                           'child': dict(status='submit_failed', job_id=None)},
                     retry=dict(status='resubmitting', roots={'child': {'old_id': 2}},
                                affected=[], held={}, released={}, actions=[]))
        submitted = []
        def submit(subset, out, commands, current, *args):
            submitted.extend(subset['jobs'])
            current['jobs']['child'] = dict(status='submitted', job_id=3)
        with patch.object(batch_runner.shutil, 'which', return_value='/bin/bmod'), \
             patch.object(batch_runner, 'scheduler_states', return_value={1: 'DONE', 2: 'EXIT'}), \
             patch.object(batch_runner, 'run_receipt', return_value=dict(status='succeeded', lsf_job_id='1')), \
             patch.object(batch_runner, 'save_state'), patch.object(batch_runner, 'submit_hpc', side_effect=submit):
            batch_runner.retry_failed_hpc(plan, Path('/tmp/test'), {}, state, 'bsub', 'bjobs', 'bmod', 30)
        self.assertEqual(submitted[0]['deps'], [])
        self.assertEqual(child['deps'], ['parent'])
        self.assertEqual(state['retry']['roots']['child']['verified_completed_parents'], {'parent': 1})

    def test_archived_scheduler_completion_requires_terminal_history(self):
        history = ('Job <123>, Job Name <example>\n'
                   'Fri Dec 11 15:09:13: Done successfully.\n'
                   'Fri Dec 11 15:09:14: Post job process done successfully;\n')
        self.assertEqual(batch_runner.history_terminal_states(history), {123: 'DONE'})
        self.assertEqual(batch_runner.history_terminal_states(history +
                         'Fri Dec 11 16:09:14: Requeued by user;\n'), {})

    def test_code_identity_ignores_touch_but_detects_same_size_edit(self):
        with tempfile.TemporaryDirectory() as directory:
            p = Path(directory) / 'source.py'
            p.write_text('a = 1\n')
            before = herv.source_state(p)
            stamp = p.stat().st_mtime_ns
            os.utime(p, ns=(stamp + 1000000000, stamp + 1000000000))
            self.assertEqual(before, herv.source_state(p))
            with patch.object(batch_runner, '__file__', str(p.parent / 'batch_runner.py')):
                batch_runner.verify_stat_identity(before)
            p.write_text('a = 2\n')
            os.utime(p, ns=(stamp, stamp))
            self.assertNotEqual(before, herv.source_state(p))
            with patch.object(batch_runner, '__file__', str(p.parent / 'batch_runner.py')):
                with self.assertRaises(ValueError):
                    batch_runner.verify_stat_identity(before)

    @unittest.skipUnless(os.environ.get('ALLELE_SUMMARY_BASELINE'), 'requires archived pre-fix source')
    def test_parallel_equals_original_merged_estimator(self):
        # The archived pre-fix function is a separate scientific oracle, not a
        # second invocation of the new implementation with fewer workers.
        source = Path(os.environ['ALLELE_SUMMARY_BASELINE']).read_text()
        begin = source.index('def modern_summarize_common_support(')
        end = source.index('\ndef modern_plot_families(', begin)
        namespace = dict(vars(herv))
        exec(compile(source[begin:end], '<original-summary>', 'exec'), namespace)
        original = namespace['modern_summarize_common_support']
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            gp, ep, allg, alle = [], [], [], []
            def write(name, rows):
                path = root / name
                with gzip.open(path, 'wt') as handle:
                    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
                    writer.writeheader(); writer.writerows(rows)
                return path
            for chrom in ['1', '2', '3', 'X']:
                g, e = [], []
                for threshold in ['5', '10']:
                    r = dict(chrom=chrom, context='AAA', af_bin='a', an_bin='n',
                             sensitivity='exclude_combined', population_mode='all', threshold=threshold,
                             n_sites='200', n_multi='7')
                    g.append(r)
                    for label in ['family:ERV1', 'cohort::archaic:Altai:carrier', 'cohort::archaic:Vindija:carrier']:
                        for block in range(24):
                            e.append(dict(r, label=label, block_id='b'+str(block), n_sites='10', n_multi=str(block % 3)))
                        e.append(dict(r, label=label, block_id='outside_partition'))
                        e.append(dict(r, label=label, block_id='unsupported', context='CCC'))
                gp.append(write('global'+chrom+'.gz', g)); ep.append(write('exposure'+chrom+'.gz', e))
                allg.extend(g); alle.extend(e)
            merged = {'global': [write('global.gz', allg)], 'exposure': [write('exposure.gz', alle)]}
            shards = {'global': gp, 'exposure': ep}
            def paths(modern, kind, *, prefer_shards=False):
                return shards[kind] if prefer_shards else merged[kind]
            namespace['modern_architecture_paths'] = paths
            namespace['modern_plot_families'] = lambda *args: None
            with patch.object(herv, 'modern_architecture_paths', paths), patch.object(herv, 'modern_plot_families'), patch.dict(os.environ, {'ALLELE_ALLOCATED_CORES': '3'}):
                for enabled in (False, True):
                    opts = dict(include_ibdmix=enabled, archaic_references='Altai', bootstrap=2000)
                    old, new = root / ('old'+str(enabled)), root / ('new'+str(enabled))
                    original(root, old, **opts)
                    herv.modern_summarize_common_support.__wrapped__(root, new, **opts)
                    for name in ['common_support_enrichment.tsv', 'archaic_reference_selection.tsv', 'summary_manifest.json']:
                        self.assertEqual((old/name).read_text(), (new/name).read_text(), name)


if __name__ == "__main__":
    unittest.main()
