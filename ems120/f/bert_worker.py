"""Standalone ML process. Only this process opens the phase's CUDA context."""
import os
import pickle
import sys
import tempfile
import traceback


def probe(ems, phase):
    """Exercise a real optimization step without writing production models or using patient data."""
    import math

    ems.set_seed(ems.DX_CV_SEED)
    tokenizer = ems.AutoTokenizer.from_pretrained(ems.BASE_MODEL_DIR, local_files_only=True)
    model = ems.AutoModelForSequenceClassification.from_pretrained(
        ems.BASE_MODEL_DIR, num_labels=2, local_files_only=True).to(ems.DEVICE)
    length = 96 if phase == "geo" else 128
    enc = tokenizer(["测试文本：用于环境验证。" * 16] * 16, truncation=True, padding="max_length", max_length=length)
    dataset = ems.DxDataset(enc, [i % 2 for i in range(16)])
    with tempfile.TemporaryDirectory(prefix=f"ems120-{phase}-probe-") as output:
        args = ems.TrainingArguments(output_dir=output, per_device_train_batch_size=16, max_steps=1,
                                     save_strategy="no", logging_strategy="no", use_cpu=(ems.DEVICE == "cpu"),
                                     fp16=(ems.DEVICE == "cuda"), report_to=[], disable_tqdm=True,
                                     seed=ems.DX_CV_SEED, data_seed=ems.DX_CV_SEED)
        result = ems.Trainer(model=model, args=args, train_dataset=dataset).train()
        if result.global_step != 1 or not math.isfinite(result.training_loss):
            raise RuntimeError(f"{phase} one-step BERT check failed")
    predictions, confidence = ems._predict_texts(
        model, tokenizer, ["测试", "环境验证", "测试文本"], batch_size=2, kind=phase)
    if len(predictions) != 3 or not all(math.isfinite(v) for v in confidence):
        raise RuntimeError(f"{phase} batched inference check failed")
    print(f"PASS: standalone BERT {phase} optimizer step, device={ems.DEVICE}", flush=True)


def preflight(ems, phase, training):
    import numpy as np
    import pandas as pd
    from sklearn.model_selection import cross_val_score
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
        probe(ems, phase)
    return True


def main():
    # Only the matching parent owns the other end of these anonymous pipes.
    if len(sys.argv) == 2:
        reply_fd = int(sys.argv[1])
        os.set_inheritable(reply_fd, False)
    else:
        reply_fd = os.dup(1)
        os.dup2(2, 1)
    with os.fdopen(reply_fd, "wb") as replies:
        import ems120 as ems
        phase = os.environ["EMS120_PHASE"]
        methods = {
            "phone": ("ensure_phone_sco3_model", "ml_phone"),
            "geo": ("load_geo_model_once", "ml_geo", "release_geo_model"),
            "dx": ("dx_cv_core_current", "dx_cv_outputs_current", "refresh_dx_cv_derived_outputs",
                   "run_dx_stratified_cv", "load_model_once", "ml_dx"),
        }[phase]
        ems.torch.set_float32_matmul_precision("high")
        if ems.DEVICE == "cuda":
            gpu = ems.torch.cuda.get_device_name(0)
            x = ems.torch.ones((16, 16), device="cuda")
            if not bool(((x @ x) == 16).all().item()):
                raise RuntimeError("CUDA matrix multiplication check failed")
            del x
            if phase == "phone":
                ems.check_phone_gpu()
        else:
            gpu = "none"
        ems.ems_log(f"ml_{phase} pid={os.getpid()} device={ems.DEVICE} GPU={gpu} "
                    f"torch={ems.torch.__version__} runtime={ems.torch.version.cuda} "
                    f"torch_threads={ems.torch.get_num_threads()} "
                    f"tokenizer_threads={os.getenv('RAYON_NUM_THREADS', 'default')}")
        while True:
            try:
                method, args, kwargs = pickle.load(sys.stdin.buffer)
            except EOFError:
                return
            try:
                if method == "preflight":
                    result = preflight(ems, phase, *args)
                elif method in methods:
                    result = getattr(ems, method)(*args, **kwargs)
                else:
                    raise ValueError(f"Unknown {phase} operation {method}")
                pickle.dump((True, result), replies, protocol=4)
                del result
            except Exception as exc:
                traceback.print_exc()
                pickle.dump((False, f"{type(exc).__name__}: {exc}"), replies, protocol=4)
                replies.flush()
                return
            finally:
                del args, kwargs
            replies.flush()


if __name__ == "__main__":
    main()
