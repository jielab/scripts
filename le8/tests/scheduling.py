"""Offline LSF dependency and path tests. No scheduler, GPU, R or YGB needed."""
import os,json,shlex,subprocess,sys,tempfile
from pathlib import Path

root=Path(__file__).resolve().parents[1]


def run():
    with tempfile.TemporaryDirectory(prefix='le8-plan-') as tmp:
        out=Path(tmp)
        env=dict(os.environ,LE8_PYTHON=sys.executable,PYTHON_BIN=sys.executable,WORKFLOW_NEEDS_R='0',
                 PATH=tmp+os.pathsep+os.environ['PATH'],FAKE_BSUB_LOG=str(out/'log'))
        script=out/'bsub'
        script.write_text("""#!/usr/bin/env python3
import os,sys,json
with open(os.environ['FAKE_BSUB_LOG'],'a+') as f:
    f.seek(0)
    n=len(f.readlines())
    print(json.dumps(sys.argv[1:]),file=f)
print('Job <%d> is submitted'%(9001+n))
""")
        script.chmod(0o700)

        def call(stage,*args,ok=True):
            r=subprocess.run(['bash',str(root/'le8.sh'),stage,*args],env=env,capture_output=True,text=True)
            if (r.returncode==0)!=ok:raise AssertionError(r.stdout+'\n'+r.stderr)
            return r.stdout

        plan=json.loads(call('run','--plan-only'))
        assert plan['backend']=='LSF' and len(plan['traits'])==18 and len(plan['jobs'])==23
        assert json.loads(call('fit_risk_models,prepare_cv_folds,train_transformer,evaluate_predictions','--plan-only'))==plan
        assert len(json.loads(call('fit_risk_models,prepare_cv_folds','--plan-only'))['jobs'])==21
        assert len(json.loads(call('run','--former','off','--plan-only'))['jobs'])==19
        assert not (out/'log').exists()
        assert plan['jobs']['fit_risk_models.cvd_cad']['name']=='le8.fit_risk_models.cvd_cad'
        assert plan['jobs']['prepare_cv_folds.cvd_cad']['depends']==['fit_risk_models.cvd_cad']
        assert set(plan['jobs']['train_transformer']['depends'])=={'prepare_cv_folds.cvd_cad','prepare_cv_folds.stroke_i','prepare_cv_folds.cvd_afib'}
        assert plan['jobs']['train_transformer']['name']=='le8.train_transformer' and plan['jobs']['evaluate_predictions']['name']=='le8.evaluate_predictions'
        assert plan['jobs']['train_transformer']['output']==plan['runtime']
        assert plan['jobs']['fit_risk_models.cvd_cad']['output'].endswith('/fit_risk_models/cvd_cad')
        assert plan['jobs']['prepare_cv_folds.cvd_cad']['output'].endswith('/prepare_cv_folds/cvd_cad')
        assert plan['jobs']['evaluate_predictions']['output'].endswith('/evaluate_predictions')
        assert json.loads(call('train_transformer,evaluate_predictions','--plan-only'))['jobs']['evaluate_predictions']['depends']==['train_transformer']
        assert list(json.loads(call('evaluate_predictions','--plan-only'))['jobs'])==['evaluate_predictions']
        call('prepare_cv_folds,fit_risk_models','--plan-only',ok=False)
        call('train_transformer','--device','cpu','--plan-only',ok=False)
        call('train_transformer','--traits','height','--plan-only',ok=False)
        data=out/'data'
        data.mkdir()
        (data/'all.tsv').write_text('eid\nunused\n')
        for y in plan['traits']:
            scores=out/'pgs'/y/'pgs/csx'
            scores.mkdir(parents=True)
            (scores/(y+'.csx.pgs')).write_text('dummy')
        call('run','--analysis-root',str(out/'a path'),'--dir-pgs',str(out/'pgs'),'--data',str(data),
             '--gpu-queue','2v100-32-sc','--tables-only')
        rows=[json.loads(r) for r in (out/'log').read_text().splitlines()]
        assert len(rows)==len(plan['jobs'])
        ids={}
        for j,(cmd,(task,job)) in enumerate(zip(rows,plan['jobs'].items())):
            def val(key):return cmd[cmd.index(key)+1]
            assert val('-J')==job['name']
            assert val('-q')==('2v100-32-sc' if task=='train_transformer' else '38')
            assert int(val('-n'))==(8 if task=='train_transformer' else 24)
            if task=='train_transformer':
                assert val('-gpu')=='num=1' and '/train_transformer.GPU/' in val('-o')
                assert len(job['depends'])==3
            else:assert '-gpu' not in cmd
            if job['depends']:
                assert val('-w')==' && '.join('done(%d)'%ids[t] for t in job['depends'])
            else:assert '-w' not in cmd
            ids[task]=9001+j
            worker=shlex.split(cmd[-1])
            assert worker[2]==task.split('.')[0] and worker[-2:]==['--_worker',task]
            assert ('--tables-only' in worker)==(task=='evaluate_predictions')
        assert len(plan['jobs']['evaluate_predictions']['depends'])==22
        print('PASS 18 fit_risk_models, 3 prepare_cv_folds, one V100 train_transformer, CPU evaluate_predictions, dependency IDs and resource flags')

if __name__=='__main__':run()
