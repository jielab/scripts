"""Split-host integration. Without CUDA, verify the hard failure instead of training."""
from pathlib import Path
import os,tempfile,subprocess,shutil,sys
import numpy as np
import pandas as pd
from former_check import make,root


def run():
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        make(folder)
        base=folder/'analysis'
        remote=folder/'smi'
        env=dict(os.environ,LE8_PYTHON=sys.executable,WORKFLOW_NEEDS_R='0',PYTHONDONTWRITEBYTECODE='1')
        args=['--traits','cvd_cad','--submit','local','--cores','2']
        def call(task,site,*options,fail=False,overrides=None):
            cmd=['bash',str(root/'le8.sh'),task,*args,'--analysis-root',str(site),
                 '--model-root',str(folder/(site.name+'-models')),*options]
            r=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                             env=dict(env,**(overrides or {})))
            if (r.returncode!=0)!=fail:raise AssertionError(r.stdout)
            return r.stdout
        no_torch={'LE8_TORCH_PYTHON':'/absent/torch'}
        cpu=['--data',str(folder/'data'),'--dir-pgs',str(folder/'gwas/main/common'),
             '--epochs','1','--fold-jobs','2','--former-batch','2048','--imaging','required',
             '--seek','off','--bootstrap','22','--explain','off','--cv-folds','0','--depth','standard']
        call('fit_risk_models,prepare_cv_folds',base,*cpu,overrides=no_torch)
        assert '[reuse] prepare_cv_folds.cvd_cad' in call('fit_risk_models,prepare_cv_folds',base,*cpu,overrides=no_torch)
        path=Path('prepare_cv_folds/cvd_cad/input')
        shutil.copytree(base/path,remote/path)
        bundles=list((remote/path).glob('*/common.npz'))
        assert len(bundles)==30
        for path in bundles:
            with np.load(path,allow_pickle=False) as a:
                assert set(a.files)==set('fit tune calibrate test y w c g dt'.split())
                hidden=np.r_[a['calibrate'],a['test']]
                assert np.isnan(a['y'][hidden]).all() and (a['w'][hidden]==0).all()
        assert 'missing/damaged' in call('evaluate_predictions',base,fail=True)
        assert 'CPU training disabled' in call('train_transformer',remote,fail=True,overrides={'CUDA_VISIBLE_DEVICES':''})
        assert list((remote/'train_transformer.GPU').glob('*.log')) and not (folder/'smi-models').exists()
        if os.getenv('LE8_TEST_CUDA')!='1':
            print('PASS 30 folds, label masks, fold reuse, missing parameters, CUDA enforcement. Set LE8_TEST_CUDA=1 on GPU to test fitting.')
            return
        call('train_transformer',remote)
        shutil.copytree(folder/'smi-models',folder/'analysis-models')
        assert not (base/'train_transformer.GPU').exists()
        assert '[reuse] train_transformer' in call('train_transformer',base,overrides=no_torch)
        call('evaluate_predictions',base,'--tables-only')
        coverage=pd.read_csv(base/'paper/former_coverage.csv')
        assert len(coverage)==3 and (coverage.once==coverage.n).all() and not coverage.repeated.any()
        paths=list((folder/'analysis-models').rglob('weights.pt'))
        assert len(paths)==30
        paths[0].write_bytes(b'corrupt')
        assert 'missing/damaged' in call('evaluate_predictions',base,fail=True)
        assert '1 folds pending' in call('train_transformer',base,fail=True,overrides={'CUDA_VISIBLE_DEVICES':''})
        print('PASS CUDA training, checkpoint-only transfer, inference, cache and corruption checks')

if __name__=='__main__':run()
