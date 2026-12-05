"""Launch BERT training with the activated Python interpreter and its native libraries."""
import argparse
import os
from pathlib import Path
import platform
import signal
import subprocess
import sys
import tempfile


def run_worker(action):
    env = os.environ.copy()
    # Rscript and reticulate may have added incompatible shared libraries after
    # Conda activation. Restore the worker's Python paths, keeping its GPU mask.
    for name in ("PATH", "LD_LIBRARY_PATH", "LD_PRELOAD", "PYTHONPATH"):
        key = "EMS120_BERT_" + name
        if key in env:
            if env[key]:
                env[name] = env[key]
            else:
                env.pop(name, None)
    python = env.get("RETICULATE_PYTHON") or sys.executable
    worker = Path(__file__).resolve()
    print(f"[EMS120] Launching standalone BERT {action} with {python}", flush=True)
    status = subprocess.run([python, "-u", "-X", "faulthandler", str(worker), action], env=env).returncode
    if status < 0:
        sig = signal.Signals(-status)
        raise RuntimeError(f"Standalone BERT {action} terminated by {sig.name} (exit {128 - status}); see its stderr above.")
    if status:
        raise RuntimeError(f"Standalone BERT {action} exited with status {status}; see its stderr above.")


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
    print(f"PASS: standalone BERT {phase} optimizer step, device={ems.DEVICE}", flush=True)


def main():
    from importlib.metadata import version
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("geo", "dx", "cv", "probe-geo", "probe-dx"))
    action = parser.parse_args().action
    print(f"[EMS120] standalone BERT {action}: pid={os.getpid()} host={platform.node()} "
          f"python={platform.python_version()} torch={version('torch')} "
          f"transformers={version('transformers')} accelerate={version('accelerate')}", flush=True)
    import ems120 as ems

    ems._require_transformers()
    # Match the training precision set by ems120_configure_python() in R.
    ems.torch.set_float32_matmul_precision("high")
    print(f"[EMS120] device={ems.DEVICE} threads={ems.torch.get_num_threads()} "
          f"cuda_runtime={ems.torch.version.cuda}", flush=True)
    if action.startswith("probe-"):
        probe(ems, action.split("-", 1)[1])
    elif action == "geo":
        ems.train_geo_model()
    elif action == "dx":
        ems.train_dx_model()
    else:
        ems._fit_dx_stratified_cv()


if __name__ == "__main__":
    main()
