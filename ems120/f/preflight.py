"""Exercise the actual model worker with synthetic inputs before a production run."""
import numpy as np
import pandas as pd
from sklearn.model_selection import cross_val_score


def run(ems, phase, training):
    training = ems._validate_training_df(training, require_cv=True)
    print(f"PASS: validated {len(training)} expert rows and 5-fold labels", flush=True)
    if phase == 'phone':
        # Check all configured comparators without changing production candidates.
        candidates = ems._candidate_models()
        if ems.PHONE_RUN == 'gpu':
            assert ems.check_phone_gpu() and 'xgboost' in candidates
        x = pd.DataFrame(np.arange(60, dtype=np.float64).reshape(30, 2), columns=["a", "b"])
        y = np.linspace(0, 10, 30, dtype=np.float32)
        for name, candidate in candidates.items():
            params = candidate.get_params()
            if 'n_estimators' in params:
                candidate.set_params(n_estimators=2)
            scores = cross_val_score(candidate, x, y, cv=3, scoring='neg_mean_squared_error', error_score='raise')
            assert np.isfinite(scores).all(), name
            if ems.DEVICE == "cuda":
                candidate.fit(x, y)
                fitted = ems._bound_phone_model(candidate)
                scores = ems.PhonePredictor(fitted, "cuda").predict(x)
                np.testing.assert_allclose(scores, fitted.predict(x), rtol=1e-6, atol=1e-6)
        print(f"PASS: phone comparator/scikit-learn synthetic CV; XGBoost processor={ems.PHONE_RUN}", flush=True)
    else:
        assert phase in {'geo', 'dx'}
        from bert_worker import probe
        probe(ems, phase)
    return True
