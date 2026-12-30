# 🚩 Imports, paths, and shared inputs

# Shared root defaults come from 0f/0os.sh.
import sys as _paths_sys
from pathlib import Path as _PathsPath
_paths_root = next(p for p in _PathsPath(__file__).resolve().parents if (p / "0f" / "workflow_paths.py").is_file())
_paths_sys.path.insert(0, str(_paths_root / "0f"))
from workflow_paths import configured_path
import faulthandler
import os, json, time, re, math, gc, shutil, tempfile, uuid
from pathlib import Path
from contextlib import ExitStack, nullcontext
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import numpy as np
import joblib
import torch

try:
	from transformers import (
		AutoTokenizer,
		AutoModelForSequenceClassification,
		Trainer,
		TrainingArguments,
		set_seed,
	)
except ImportError:  # lets keyword/phone utilities be inspected without the AI environment
	AutoTokenizer = AutoModelForSequenceClassification = Trainer = TrainingArguments = set_seed = None
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import ElasticNetCV
from sklearn.metrics import (
	mean_squared_error,
	accuracy_score,
	f1_score,
	precision_recall_fscore_support,
	confusion_matrix,
)
from sklearn.model_selection import KFold, StratifiedKFold, cross_val_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

def _positive_int(value, name):
	try:
		result = int(value)
	except (TypeError, ValueError):
		raise ValueError(f"{name} must be a positive integer") from None
	if result < 1 or str(value).strip() != str(result):
		raise ValueError(f"{name} must be a positive integer")
	return result


CPU_CORES = _positive_int(os.environ.get("EMS120_CORES", os.environ.get("WORKFLOW_CORES", "1")), "EMS120_CORES")
RUN_DEVICE = os.environ.get("EMS120_DEVICE", "gpu").lower()
PHONE_RUN = os.environ.get("EMS120_PHONE_RUN", RUN_DEVICE).lower()
if RUN_DEVICE not in {"cpu", "gpu"} or PHONE_RUN not in {"cpu", "gpu"}:
    raise ValueError("EMS120 processor settings must be resolved to cpu or gpu by the planner")
if RUN_DEVICE == "gpu" and not torch.cuda.is_available():
    raise RuntimeError("This EMS120 stage requested GPU, but CUDA is unavailable")
if RUN_DEVICE == "gpu" and torch.cuda.device_count() != 1:
    raise RuntimeError("EMS120 requires exactly one visible allocated GPU")
DEVICE = "cuda" if RUN_DEVICE == "gpu" else "cpu"
REPLACE = os.environ.get("EMS120_REPLACE", "FALSE").upper() == "TRUE"
_READY_MODELS = set()
torch.set_num_threads(CPU_CORES)


# 🚩 Paths and shared inputs
_LOCAL = os.environ.get("submit", os.environ.get("SUBMIT", "hpc")).lower() == "local" or os.name == "nt"
_LOCAL_BIG = configured_path('DIR_BIG') if os.name == "nt" else configured_path('DIR_BIG')
_WORK_ROOT = Path(os.environ.get("DIR_WORK", configured_path('DIR_DAT') if _LOCAL else configured_path('DIR_WORK')))
_BIG_ROOT = Path(os.environ.get("DIR_BIG", _LOCAL_BIG if _LOCAL else str(_WORK_ROOT / "data")))
ANALYSIS_DIR = Path(
	os.environ.get(
		"EMS120_ANALYSIS_DIR",
		str(Path(os.environ.get("ANALYSIS_ROOT", str(_BIG_ROOT / "analysis"))) / "ems120")
		if _LOCAL else str(Path(os.environ.get("PERSISTENT_ANALYSIS_ROOT", str(_WORK_ROOT / "analysis"))) / "ems120"),
	)
).expanduser()
MODEL_DIR = Path(os.environ.get("EMS120_MODEL_DIR", str(ANALYSIS_DIR / "ml"))).expanduser()


def display_path(path):
	text = os.fspath(path).replace("\\", "/")
	if os.name != "nt":
		return text
	m = re.match(r"^/mnt/([A-Za-z])(?:/(.*))?$", text)
	if not m:
		m = re.match(r"^/([A-Za-z])(?:/(.*))?$", text)
	if m:
		drive = m.group(1).upper()
		rest = (m.group(2) or "").replace("/", "\\")
		return f"{drive}:\\{rest}" if rest else f"{drive}:\\"

	if re.match(r"^[A-Za-z]:(?:/|$)", text):
		text = text.replace("/", "\\")
		return text if text.endswith("\\") or len(text) > 2 else text + "\\"
	return text


BASE_MODEL_DIR = Path(os.environ.get("EMS120_BASE_MODEL_DIR", str(_BIG_ROOT / "AI_model" / "hfl"))).expanduser().as_posix()
OUTPUT_MODEL_DIR = MODEL_DIR.joinpath("hfl").as_posix()
TRAIN_FILE = ANALYSIS_DIR.joinpath("dat", "2019.train_dx.xlsx").as_posix()

TRAINED_MODEL_FILE = Path(OUTPUT_MODEL_DIR, "model.safetensors").as_posix()
KEYWORD_MODEL_FILE = Path(OUTPUT_MODEL_DIR, "keyword_model.json").as_posix()
LABELS_FILE = Path(OUTPUT_MODEL_DIR, "labels.json").as_posix()
MODEL_META_FILE = Path(OUTPUT_MODEL_DIR, "model_meta.json").as_posix()
DX_MODEL_VERSION = "macbert_dx_v2_fieldtag_cv5_kw4_20260809"
DX_CV_DIR = ANALYSIS_DIR.joinpath("raw", "hfl_cv5").as_posix()
DX_CV_MANIFEST = Path(DX_CV_DIR, "cv_manifest.json").as_posix()
DX_CV_SUMMARY = Path(DX_CV_DIR, "cv_summary.csv").as_posix()
DX_CV_SEED = 12010
DX_CV_FOLDS = 5
DX_CV_BOOTSTRAP_N = 1000

GEO_TEXT_COL = "地址"
GEO_LABEL_COL = "地址类型"
GEO_OUTPUT_MODEL_DIR = MODEL_DIR.joinpath("hfl_geo").as_posix()
GEO_TRAINED_MODEL_FILE = Path(GEO_OUTPUT_MODEL_DIR, "model.safetensors").as_posix()
GEO_LABELS_FILE = Path(GEO_OUTPUT_MODEL_DIR, "labels.json").as_posix()
PHONE_OUTPUT_MODEL_DIR = MODEL_DIR.joinpath("phone_sco3").as_posix()
PHONE_SCO3_MODEL_FILE = Path(PHONE_OUTPUT_MODEL_DIR, "phone_sco3_best_model.pkl").as_posix()
PHONE_SCO3_FEATURE_FILE = Path(PHONE_OUTPUT_MODEL_DIR, "phone_sco3_feature_names.pkl").as_posix()
PHONE_SCO3_REPORT_FILE = Path(PHONE_OUTPUT_MODEL_DIR, "phone_sco3_model_report.csv").as_posix()
SCRIPT_DIR = Path(__file__).resolve().parent
import sys
if str(SCRIPT_DIR) not in sys.path: sys.path.insert(0, str(SCRIPT_DIR))
# Score the fitted phone CV winner on the assigned device, including sklearn winners.
def _lightgbm_tree(root):
    nodes = []

    def visit(node, depth):
        index = len(nodes)
        nodes.append(None)
        if "split_index" not in node:
            nodes[index] = (index, index, 0, 0., node["leaf_value"])
            return index, depth
        if node["decision_type"] != "<=" or node.get("missing_type") == "Zero":
            raise ValueError("Unsupported split in fitted phone LightGBM model")
        left, left_depth = visit(node["left_child"], depth + 1)
        right, right_depth = visit(node["right_child"], depth + 1)
        nodes[index] = (left, right, node["split_feature"], node["threshold"], 0.)
        return index, max(left_depth, right_depth)

    _, depth = visit(root, 0)
    return (np.asarray(values) for values in zip(*nodes)), depth


class PhonePredictor:
    """GPU evaluation of the original finite numeric features and saved coefficients/trees."""

    def __init__(self, model, device):
        self.model = model
        self.device = device
        self.checked = False
        self.kind = type(model).__module__.split(".")[0]
        if self.kind == "xgboost":
            return
        if isinstance(model, Pipeline):
            scaler, fit = model.named_steps["scale"], model.named_steps["model"]
            self.kind = "elastic_net"
            self.linear = [torch.as_tensor(x, dtype=torch.float64, device=device)
                           for x in (scaler.mean_, scaler.scale_, fit.coef_, fit.intercept_)]
            return

        self.is_forest = isinstance(model, RandomForestRegressor)
        if self.is_forest:
            trees = []
            for fitted in model.estimators_:
                tree = fitted.tree_
                indices = np.arange(tree.node_count)
                leaf = tree.children_left == -1
                trees.append(((np.where(leaf, indices, tree.children_left),
                               np.where(leaf, indices, tree.children_right),
                               np.where(leaf, 0, tree.feature), tree.threshold, tree.value[:, 0, 0]),
                              tree.max_depth))
        elif self.kind == "lightgbm":
            dump = model.booster_.dump_model()
            if dump.get("average_output") or dump.get("num_tree_per_iteration", 1) != 1:
                raise ValueError("Expected the fitted LightGBM phone regression objective")
            trees = [_lightgbm_tree(t["tree_structure"]) for t in dump["tree_info"]]
        else:
            raise ValueError(f"Unsupported fitted phone estimator: {type(model).__name__}")

        roots, lefts, rights, features, thresholds, values = [], [], [], [], [], []
        offset = self.depth = 0
        for arrays, depth in trees:
            left, right, feature, threshold, value = arrays
            roots.append(offset)
            lefts.append(left + offset)
            rights.append(right + offset)
            features.append(feature)
            thresholds.append(threshold)
            values.append(value)
            offset += len(left)
            self.depth = max(self.depth, depth)
        self.roots, self.left, self.right, self.feature = [
            torch.as_tensor(x, dtype=torch.long, device=device)
            for x in (roots, np.concatenate(lefts), np.concatenate(rights), np.concatenate(features))]
        self.threshold, self.value = [
            torch.as_tensor(np.concatenate(x), dtype=torch.float64, device=device)
            for x in (thresholds, values)]

    @torch.inference_mode()
    def predict(self, frame):
        if self.kind == "xgboost":
            import xgboost as xgb
            # Explicit booster prediction handles host input and targets its bound CUDA device.
            return self.model.get_booster().predict(xgb.DMatrix(frame, nthread=self.model.n_jobs))
        data = frame.to_numpy(dtype=np.float64)
        if not np.isfinite(data).all():
            raise ValueError("Nonfinite numeric phone features")
        x = torch.as_tensor(data, device=self.device)
        if self.kind == "elastic_net":
            mean, scale, coef, intercept = self.linear
            prediction = ((x - mean) / scale) @ coef + intercept
        else:
            # sklearn trees cast inputs to float32 and store thresholds as double.
            if self.is_forest:
                x = x.float().double()
            rows = torch.arange(len(x), device=self.device)[:, None]
            node = self.roots.expand(len(x), -1)
            for _ in range(self.depth):
                left = x[rows, self.feature[node]] <= self.threshold[node]
                node = torch.where(left, self.left[node], self.right[node])
            leaves = self.value[node]
            prediction = leaves.mean(dim=1) if self.is_forest else leaves.sum(dim=1)
        result = prediction.cpu().numpy()
        if not self.checked and len(result):
            n = min(32, len(frame))
            np.testing.assert_allclose(result[:n], self.model.predict(frame.iloc[:n]),
                                       rtol=1e-8, atol=1e-8,
                                       err_msg="Device scoring disagrees with the saved phone model")
            self.checked = True
        return result


def _metrics(true, predicted, indices, classes):
    true, predicted = true[indices], predicted[indices]
    support = np.bincount(true, minlength=classes)
    denominator = support + np.bincount(predicted, minlength=classes)
    correct = true == predicted
    hits = np.bincount(true[correct], minlength=classes)
    f1 = np.divide(2 * hits, denominator,
                   out=np.zeros(classes, dtype=float), where=denominator > 0)
    return (float(correct.mean()), float(f1[denominator > 0].mean()),
            float(np.dot(f1, support) / len(indices)))


def bootstrap_metrics(y_true, y_pred, n_boot, seed, cores):
    from joblib import Parallel, delayed, parallel_config
    labels, encoded = np.unique(np.concatenate([y_true, y_pred]), return_inverse=True)
    n = len(y_true)
    if not n or n_boot < 1: raise ValueError('Bootstrap requires observations and positive replicates')
    rng = np.random.default_rng(int(seed))
    workers = max(1, min(int(cores), int(n_boot)))
    # Threads share label arrays; each replicate only allocates one index vector.
    with parallel_config(backend='threading'):
        rows = Parallel(n_jobs=workers, pre_dispatch=workers)(
            delayed(_metrics)(encoded[:n], encoded[n:], rng.integers(0, n, size=n), len(labels))
            for _ in range(int(n_boot)))
    return dict(zip(('accuracy', 'macro_f1', 'weighted_f1'), np.asarray(rows).T))

from dispatch_text import (DX_TEXT_COLS, LABEL_COL, KEYWORD_MODEL_VERSION, build_texts_from_df,
                           keyword_predict_df, learn_keyword_model, prepare_dx_rows)



TOKENIZER = None
MODEL = None
LABEL2ID = None
ID2LABEL = None
KEYWORD_MODEL = None  # transparent field-aware weighted keyword comparator

GEO_TOKENIZER = None
GEO_MODEL = None
GEO_LABEL2ID = None
GEO_ID2LABEL = None
_PHONE_CACHE = None
_PHONE_CACHE_KEY = None
_XGBOOST_GPU_CHECKED = False


# 🚩 Logging
def ems_log(msg):
	print(f"[EMS120 {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def gpu_mem():
	if torch is not None and torch.cuda.is_available():
		ems_log(f"GPU memory allocated: {torch.cuda.memory_allocated() / 1024**3:.2f} GB")


def _atomic_write(path, writer):
	"""Publish a complete cache file after its writer has closed it."""
	path = Path(path)
	path.parent.mkdir(parents=True, exist_ok=True)
	fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
	os.close(fd)
	try:
		writer(temporary)
		with open(temporary, "rb") as handle:
			os.fsync(handle.fileno())
		os.replace(temporary, path)
	finally:
		if os.path.exists(temporary):
			os.unlink(temporary)


def _atomic_json(path, value):
	_atomic_write(path, lambda temporary: Path(temporary).write_text(
		json.dumps(value, ensure_ascii=False, indent=2), encoding="utf-8"))


def _publish_transformer(model, tokenizer, directory, metadata):
	"""Stage the complete model bundle before replacing its public directory.

	The EMS120 worker holds the model-directory lock for this whole operation.
	If publication fails, an existing valid bundle is restored.
	"""
	target = Path(directory)
	target.parent.mkdir(parents=True, exist_ok=True)
	stage = Path(tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent))
	backup = target.with_name(f".{target.name}.previous-{uuid.uuid4().hex}")
	try:
		model.save_pretrained(stage.as_posix())
		tokenizer.save_pretrained(stage.as_posix())
		for name, value in metadata.items():
			_atomic_json(stage / name, value)
		if target.exists():
			os.replace(target, backup)
		try:
			os.replace(stage, target)
		except BaseException:
			if backup.exists() and not target.exists():
				os.replace(backup, target)
			raise
		if backup.exists():
			shutil.rmtree(backup)
	finally:
		if stage.exists():
			shutil.rmtree(stage)


def _transformer_files_ready(directory):
	return all((Path(directory) / name).is_file() and (Path(directory) / name).stat().st_size > 0
		for name in ("model.safetensors", "config.json", "tokenizer_config.json"))


def _batch_size(kind, default):
	name = f"EMS120_{kind}_BATCH_SIZE"
	return _positive_int(os.environ.get(name, str(int(default))), name)


# 🚩 Text preparation and transparent keyword comparator
RAW_TO_GROUP = {
	"创伤-暴力事件": "Violence",
	"创伤-跌倒": "Fall",
	"创伤-交通事故": "Traffic",
	"创伤-其他原因": "Trauma",
	"创伤-高处坠落": "Trauma",
	"呼吸系统疾病": "Respiratory",
	"精神病": "Psychiatric",
	"理化中毒": "Intoxication",
	"泌尿系统疾病": "Urinary",
	"内分泌系统疾病": "Endocrine",
	"其他-死亡": "Death",
	"神经系统疾病-脑卒中": "Neurological",
	"神经系统疾病-其他疾病": "Neurological",
	"消化系统疾病": "Digestive",
	"心血管系统疾病-其他疾病": "CVD",
	"心血管系统疾病-胸痛": "CVD",
	"其他-胸闷": "CVD",
	"妇产科": "Ob/Gyn",
	"儿科": "Pediatric",
	"其他-其他症状": "Other",
	"其他-昏迷": "Other",
}
ANALYTIC_GROUP_ORDER = [
	"Violence",
	"Fall",
	"Traffic",
	"Trauma",
	"Respiratory",
	"Psychiatric",
	"Intoxication",
	"Urinary",
	"Endocrine",
	"Death",
	"Neurological",
	"Digestive",
	"CVD",
	"Ob/Gyn",
	"Pediatric",
	"Other",
]


def _load_inference_model(directory):
    # Transformers 4.56 introduced dtype as the replacement for torch_dtype.
    # The model's configuration carries the training dtype; explicitly request
    # half precision only on CUDA.
    dtype = torch.float16 if DEVICE == "cuda" else torch.float32
    from transformers import __version__
    major, minor = (int(v) for v in __version__.split(".")[:2])
    key = "dtype" if (major, minor) >= (4, 56) else "torch_dtype"
    return AutoModelForSequenceClassification.from_pretrained(directory, **{key: dtype}).to(DEVICE)


def _require_transformers():
	if AutoTokenizer is None or AutoModelForSequenceClassification is None or Trainer is None:
		raise ImportError(
			"transformers is required for MacBERT training/inference. Activate the configured AI conda environment first."
		)


# 🚩 Dataset helpers
class DxDataset(torch.utils.data.Dataset):
	def __init__(self, enc, lab):
		self.enc = enc
		self.lab = lab

	def __getitem__(self, i):
		item = {k: torch.tensor(v[i]) for k, v in self.enc.items()}
		item["labels"] = torch.tensor(self.lab[i])
		return item

	def __len__(self):
		return len(self.enc["input_ids"])


def _build_label_maps_from_trainfile():
	df = pd.read_excel(TRAIN_FILE)
	if LABEL_COL not in df.columns:
		raise ValueError(f"training data missing label column: {LABEL_COL}")
	uniq = sorted(df[LABEL_COL].astype(str).unique())
	l2i = {l: i for i, l in enumerate(uniq)}
	i2l = {i: l for l, i in l2i.items()}
	return l2i, i2l


# 🚩 MacBERT 5-fold validation, final training, and model loading
def _validate_training_df(df: pd.DataFrame, require_cv=False):
	missing = [c for c in [LABEL_COL] + DX_TEXT_COLS if c not in df.columns]
	if missing:
		raise ValueError(f"training data missing required columns: {missing}")
	if df[LABEL_COL].isna().any():
		raise ValueError("training data contain missing disease labels")
	labels = df[LABEL_COL].astype(str).str.strip()
	if (labels == "").any():
		raise ValueError("training data contain blank disease labels")
	if require_cv:
		counts = labels.value_counts()
		if counts.min() < DX_CV_FOLDS:
			raise ValueError(
				f"stratified {DX_CV_FOLDS}-fold CV requires at least {DX_CV_FOLDS} records per class; "
				f"minimum class count is {counts.min()}"
			)
	return df


def _group_labels(labels):
	return [RAW_TO_GROUP.get(str(x), "Other") for x in labels]


def _metric_row(y_true, y_pred, system, level, fold=None):
	return {
		"system": system,
		"level": level,
		"fold": fold,
		"n": len(y_true),
		"accuracy": accuracy_score(y_true, y_pred),
		"macro_f1": f1_score(y_true, y_pred, average="macro", zero_division=0),
		"weighted_f1": f1_score(y_true, y_pred, average="weighted", zero_division=0),
	}


def _per_class_table(y_true, y_pred, label_order, system, level):
	pr, rc, f1, sup = precision_recall_fscore_support(y_true, y_pred, labels=label_order, zero_division=0)
	return pd.DataFrame(
		{
			"system": system,
			"level": level,
			"class": label_order,
			"precision": pr,
			"recall": rc,
			"f1": f1,
			"support": sup.astype(int),
		}
	)


def _bootstrap_metric_table(y_true, y_pred, system, level, n_boot=DX_CV_BOOTSTRAP_N, seed=DX_CV_SEED):
	"""Bootstrap 95% CIs from the complete out-of-fold prediction set."""
	y_true = np.asarray(y_true, dtype=object)
	y_pred = np.asarray(y_pred, dtype=object)
	n = len(y_true)
	vals = bootstrap_metrics(y_true, y_pred, int(n_boot), seed, CPU_CORES)
	point = _metric_row(y_true, y_pred, system, level)
	rows = []
	for metric in ("accuracy", "macro_f1", "weighted_f1"):
		a = np.asarray(vals[metric], dtype=float)
		rows.append(
			{
				"system": system,
				"level": level,
				"metric": metric,
				"estimate": float(point[metric]),
				"lo": float(np.quantile(a, 0.025)),
				"hi": float(np.quantile(a, 0.975)),
				"n_boot": int(n_boot),
				"n": int(n),
			}
		)
	return pd.DataFrame(rows)


def _confidence_calibration_table(y_true, y_pred, confidence, level="grouped", n_bins=10):
	"""Summarize OOF max-softmax confidence against observed correctness."""
	y_true = np.asarray(y_true, dtype=object)
	y_pred = np.asarray(y_pred, dtype=object)
	confidence = np.asarray(confidence, dtype=float)
	ok = np.isfinite(confidence)
	if not np.any(ok):
		return pd.DataFrame()
	d = pd.DataFrame({"true": y_true[ok], "pred": y_pred[ok], "confidence": confidence[ok]})
	d["correct"] = (d["true"] == d["pred"]).astype(int)
	d["confidence_bin"] = pd.qcut(d["confidence"].rank(method="first"), q=int(n_bins), labels=False) + 1
	out = d.groupby("confidence_bin", as_index=False).agg(
		n=("correct", "size"),
		mean_confidence=("confidence", "mean"),
		observed_accuracy=("correct", "mean"),
		confidence_min=("confidence", "min"),
		confidence_max=("confidence", "max"),
	)
	out["level"] = level
	return out


def _predict_texts(model, tokenizer, texts, batch_size=256, kind="dx"):
	"""Pipeline one tokenized CPU batch ahead of the GPU; commit predictions in input order."""
	total = len(texts)
	if not total:
		return [], []
	limit = _positive_int(int(batch_size), "batch_size")
	length = 96 if kind == "geo" else 128
	use_cuda = DEVICE == "cuda"
	model.eval()
	parameter = next(model.parameters())
	if parameter.device.type != DEVICE:
		raise RuntimeError(f"{kind} model is on {parameter.device}, requested {DEVICE}")
	started = last_log = time.monotonic()
	ems_log(f"{kind} inference: rows={total} device={parameter.device} dtype={parameter.dtype} "
	        f"batch={limit} fast_tokenizer={tokenizer.is_fast}")
	preds, confidence = [], []

	def encode(start, size):
		return tokenizer(texts[start:start + size], truncation=True, padding=True,
		                 max_length=length, return_tensors="pt")

	def forward(encoded):
		inputs = {k: v.to(DEVICE) for k, v in encoded.items()}
		amp = torch.amp.autocast("cuda", dtype=torch.float16) if use_cuda else nullcontext()
		with torch.inference_mode(), amp:
			probs = torch.softmax(model(**inputs).logits, dim=1)
			scores, labels = probs.max(dim=1)
		return labels.tolist(), scores.tolist()

	# A single fast tokenizer call parallelizes internally through Rayon.
	# With one assigned CPU thread, leave tokenization and inference sequential.
	prefetch = use_cuda and CPU_CORES > 1
	with ExitStack() as stack:
		pool = stack.enter_context(ThreadPoolExecutor(max_workers=1)) if prefetch else None
		# Re-arm only when there is progress. A stalled tokenizer or forward pass
		# then leaves a Python stack in stderr, even before batch one completes.
		faulthandler.dump_traceback_later(300, repeat=True)
		stack.callback(faulthandler.cancel_dump_traceback_later)
		pending = None
		start = 0
		while start < total:
			encoded = pending.result() if pending is not None else encode(start, limit)
			end = min(start + limit, total)
			if start == 0:
				ems_log(f"{kind} first batch tokenized: shape={tuple(encoded['input_ids'].shape)}, "
				        f"starting forward on {parameter.device}")
			pending = pool.submit(encode, end, limit) if prefetch and end < total else None
			try:
				labels, scores = forward(encoded)
			except torch.cuda.OutOfMemoryError:
				if not use_cuda or end - start < 2:
					raise
				limit = max(1, (end - start) // 2)
				ems_log(f"{kind} CUDA OOM at row {start}; retrying the same rows with batch={limit}")
				if pending is not None:
					pending.result()
					pending = None
				del encoded
			else:
				preds.extend(labels)
				confidence.extend(scores)
				now = time.monotonic()
				if start == 0 or end == total or now - last_log >= 30:
					rate = end / max(now - started, 1e-6)
					ems_log(f"{kind} progress {end}/{total} | {rate:.1f} rows/s | "
					        f"ETA {(total-end)/rate/60:.1f} min")
					last_log = now
					faulthandler.dump_traceback_later(300, repeat=True)
				start = end
				continue
			# The exception's traceback and its activation tensors have been released.
			torch.cuda.empty_cache()
	return preds, confidence


def _model_spec(kind):
    import hashlib
    frame = pd.read_excel(TRAIN_FILE)
    columns = {"phone": ["phone" if "phone" in frame else "电话", "phone.sco"],
               "geo": [GEO_TEXT_COL, GEO_LABEL_COL], "dx": DX_TEXT_COLS + [LABEL_COL],
               "cv": DX_TEXT_COLS + [LABEL_COL]}[kind]
    content = frame.reindex(columns=columns).fillna("").astype(str).to_json(orient="split",force_ascii=False)
    return dict(stage=kind, inputs=[dict(path=TRAIN_FILE, columns=columns)] + ([] if kind=="phone" else [BASE_MODEL_DIR]),
        parameters=dict(training_path=str(Path(TRAIN_FILE).resolve()),
                        training_sha256=hashlib.sha256(content.encode()).hexdigest(),
                        columns=columns, seed=DX_CV_SEED, folds=DX_CV_FOLDS,
                        recipe=DX_MODEL_VERSION if kind in {"dx", "cv"} else "geo_seeded_12010" if kind == "geo" else "phone_cv5"))



def _receipt(kind):
    directory = {"phone":PHONE_OUTPUT_MODEL_DIR,"geo":GEO_OUTPUT_MODEL_DIR,"dx":OUTPUT_MODEL_DIR,"cv":DX_CV_DIR}[kind]
    return Path(directory)/"dependencies.json"


def _cache_current(kind):
    from cache_manifest import check
    spec = _model_spec(kind)
    return check(_receipt(kind), spec)


def _seal_model(kind, initial):
    from cache_manifest import seal, identity
    spec = _model_spec(kind)
    if identity(spec) != initial:
        raise RuntimeError("Training dependencies changed while fitting; refusing cache publication")
    root = _receipt(kind).parent
    outputs = [str(p) for p in sorted(root.iterdir()) if p.is_file() and p.name != "dependencies.json" and not p.name.endswith(".incomplete")]
    if kind == "cv":
        seal(_receipt(kind), spec, _cv_core_outputs())
        _seal_cv_derived()
    else:
        seal(_receipt(kind),spec,outputs)
    _READY_MODELS.add(kind)


def _cv_core_outputs():
    return [str(Path(DX_CV_DIR, name)) for name in (
        "cv_manifest.json", "cv_summary.csv", "cv_fold_metrics.csv",
        "cv_per_class_raw.csv", "cv_per_class_grouped.csv", "cv_confusion_raw.csv",
        "cv_confusion_grouped.csv", "cv_oof_predictions.csv")]


def dx_cv_core_current():
    from cache_manifest import check
    try:
        meta = json.loads(Path(DX_CV_MANIFEST).read_text(encoding="utf-8"))
        if meta.get("dx_model_version") != DX_MODEL_VERSION or int(meta.get("folds", 0)) != DX_CV_FOLDS:
            return False
        spec = _model_spec("cv")
        core = _cv_core_outputs()
        return check(_receipt("cv"), spec, required_outputs=core)
    except (OSError, ValueError, KeyError, TypeError):
        return False


def _cv_derived_spec():
    return dict(stage="cv-derived", inputs=_cv_core_outputs(),
                parameters=dict(bootstrap_replicates=DX_CV_BOOTSTRAP_N, seed=DX_CV_SEED))


def _seal_cv_derived():
    from cache_manifest import seal
    seal(Path(DX_CV_DIR, "derived.dependencies.json"), _cv_derived_spec(),
         [str(Path(DX_CV_DIR, name)) for name in ("cv_bootstrap_metrics.csv", "cv_confidence_calibration.csv")])


def dx_cv_outputs_current():
    from cache_manifest import check
    return dx_cv_core_current() and check(Path(DX_CV_DIR, "derived.dependencies.json"), _cv_derived_spec())


def refresh_dx_cv_derived_outputs():
	"""Create bootstrap CIs and confidence-calibration tables from existing OOF predictions.

	This is intentionally a post-processing step: it does not retrain MacBERT.  It is
	useful when an earlier valid 5-fold OOF run already exists and only reviewer-ready
	uncertainty/calibration summaries are missing.
	"""
	from cache_manifest import identity
	initial_identity = identity(_model_spec("cv"))
	if not dx_cv_core_current():
		raise ValueError("OOF cache is stale/unverified; rerun CV before refreshing derived tables")
	oof_file = Path(DX_CV_DIR, "cv_oof_predictions.csv")
	if not oof_file.exists():
		return {"status": "missing_oof", "dir": DX_CV_DIR}
	oof = pd.read_csv(oof_file)
	required = [LABEL_COL, "macbert_pred_raw", "macbert_confidence", "keyword_pred_raw"]
	missing = [c for c in required if c not in oof.columns]
	if missing:
		raise ValueError(f"Existing OOF predictions are missing columns: {missing}")

	y_true = oof[LABEL_COL].astype(str).to_numpy(dtype=object)
	y_pred = oof["macbert_pred_raw"].astype(str).to_numpy(dtype=object)
	y_kw = oof["keyword_pred_raw"].astype(str).to_numpy(dtype=object)
	confidence = pd.to_numeric(oof["macbert_confidence"], errors="coerce").to_numpy(dtype=float)
	y_true_g = np.asarray(_group_labels(y_true), dtype=object)
	y_pred_g = np.asarray(_group_labels(y_pred), dtype=object)
	y_kw_g = np.asarray(_group_labels(y_kw), dtype=object)

	bootstrap = pd.concat(
		[
			_bootstrap_metric_table(y_true, y_pred, "MacBERT", "raw", seed=DX_CV_SEED + 11),
			_bootstrap_metric_table(y_true_g, y_pred_g, "MacBERT", "grouped", seed=DX_CV_SEED + 12),
			_bootstrap_metric_table(y_true, y_kw, "Keyword", "raw", seed=DX_CV_SEED + 13),
			_bootstrap_metric_table(y_true_g, y_kw_g, "Keyword", "grouped", seed=DX_CV_SEED + 14),
		],
		ignore_index=True,
	)
	bootstrap.to_csv(Path(DX_CV_DIR, "cv_bootstrap_metrics.csv"), index=False, encoding="utf-8-sig")

	calibration = _confidence_calibration_table(y_true_g, y_pred_g, confidence, level="grouped", n_bins=10)
	calibration.to_csv(Path(DX_CV_DIR, "cv_confidence_calibration.csv"), index=False, encoding="utf-8-sig")

	# Recheck provenance after computation; never modify or re-sign the OOF core.
	if identity(_model_spec("cv")) != initial_identity or not dx_cv_core_current():
		raise ValueError("OOF dependencies changed during derived refresh")
	_seal_cv_derived()
	ems_log("Refreshed CV bootstrap CIs and confidence calibration from existing OOF predictions")
	return {
		"status": "refreshed",
		"dir": DX_CV_DIR,
		"bootstrap": Path(DX_CV_DIR, "cv_bootstrap_metrics.csv").as_posix(),
		"calibration": Path(DX_CV_DIR, "cv_confidence_calibration.csv").as_posix(),
	}


def run_dx_stratified_cv(force=False):
	"""Stratified 5-fold OOF validation on the manually annotated 2019 workbook.

	Outputs both the original fine-grained labels and the broader analytic groups used
	in the epidemiologic analyses. A transparent keyword comparator is trained within
	each fold, so its OOF performance is not calculated on records used to estimate
	its field-value weights.
	"""
	force = bool(force) or REPLACE
	if not force and dx_cv_core_current():
		if not dx_cv_outputs_current():
			refresh_dx_cv_derived_outputs()
		return {"status": "cached", "summary": DX_CV_SUMMARY, "dir": DX_CV_DIR}
	_fit_dx_stratified_cv()
	return {"status": "completed", "summary": DX_CV_SUMMARY, "dir": DX_CV_DIR}


def _fit_dx_stratified_cv():
	from cache_manifest import identity
	initial_identity = identity(_model_spec("cv"))
	_require_transformers()
	torch.set_grad_enabled(True)

	Path(DX_CV_DIR).mkdir(parents=True, exist_ok=True)
	# A manifest is the completion marker, never leave an old one over a partial rerun.
	Path(DX_CV_MANIFEST).unlink(missing_ok=True)
	df = _validate_training_df(pd.read_excel(TRAIN_FILE), require_cv=True).reset_index(drop=True)
	labels = df[LABEL_COL].astype(str).tolist()
	label_order = sorted(pd.Series(labels, dtype="string").unique().tolist())
	label2id = {lab: i for i, lab in enumerate(label_order)}
	id2label = {i: lab for lab, i in label2id.items()}
	y_id = np.array([label2id[x] for x in labels], dtype=int)
	texts = build_texts_from_df(df)

	tokenizer = AutoTokenizer.from_pretrained(BASE_MODEL_DIR)
	skf = StratifiedKFold(n_splits=DX_CV_FOLDS, shuffle=True, random_state=DX_CV_SEED)
	oof_pred = np.empty(len(df), dtype=object)
	oof_conf = np.full(len(df), np.nan, dtype=float)
	oof_kw = np.empty(len(df), dtype=object)
	oof_kw_reason = np.empty(len(df), dtype=object)
	fold_id = np.zeros(len(df), dtype=int)
	fold_metrics = []

	for fold, (tr_idx, va_idx) in enumerate(skf.split(np.zeros(len(df)), labels), start=1):
		ems_log(f"MacBERT CV fold {fold}/{DX_CV_FOLDS}: train={len(tr_idx)}, validation={len(va_idx)}")
		if set_seed is not None:
			set_seed(DX_CV_SEED + fold)
		fold_dir = Path(DX_CV_DIR, f"fold_{fold}_tmp")
		if fold_dir.exists():
			shutil.rmtree(fold_dir, ignore_errors=True)
		model = AutoModelForSequenceClassification.from_pretrained(BASE_MODEL_DIR, num_labels=len(label_order)).to(
			DEVICE
		)
		model.train()
		model.requires_grad_(True)
		train_enc = tokenizer([texts[i] for i in tr_idx], truncation=True, padding=True, max_length=128)
		train_y = [int(y_id[i]) for i in tr_idx]
		args = TrainingArguments(
			output_dir=fold_dir.as_posix(),
			per_device_train_batch_size=16,
			per_device_eval_batch_size=64,
			num_train_epochs=2,
			learning_rate=5e-5,
			weight_decay=0.01,
			logging_steps=100,
			logging_strategy="steps",
			disable_tqdm=False,
			save_strategy="no",
			use_cpu=(DEVICE == "cpu"),
			fp16=(DEVICE == "cuda"),
			seed=DX_CV_SEED + fold,
			data_seed=DX_CV_SEED + fold,
			report_to=[],
		)
		Trainer(model=model, args=args, train_dataset=DxDataset(train_enc, train_y)).train()
		pred_id, pred_conf = _predict_texts(model, tokenizer, [texts[i] for i in va_idx], batch_size=256)
		pred_lab = [id2label[int(i)] for i in pred_id]
		oof_pred[va_idx] = pred_lab
		oof_conf[va_idx] = pred_conf
		fold_id[va_idx] = fold

		kw_model = learn_keyword_model(df.iloc[tr_idx].reset_index(drop=True))
		kw_lab, kw_reason = keyword_predict_df(df.iloc[va_idx].reset_index(drop=True), model=kw_model)
		oof_kw[va_idx] = kw_lab
		oof_kw_reason[va_idx] = kw_reason

		y_val = [labels[i] for i in va_idx]
		fold_metrics.append(_metric_row(y_val, pred_lab, "MacBERT", "raw", fold))
		fold_metrics.append(_metric_row(_group_labels(y_val), _group_labels(pred_lab), "MacBERT", "grouped", fold))
		fold_metrics.append(_metric_row(y_val, kw_lab, "Keyword", "raw", fold))
		fold_metrics.append(_metric_row(_group_labels(y_val), _group_labels(kw_lab), "Keyword", "grouped", fold))

		del model, train_enc
		gc.collect()
		if torch.cuda.is_available():
			torch.cuda.empty_cache()
		shutil.rmtree(fold_dir, ignore_errors=True)

	y_true = np.array(labels, dtype=object)
	y_pred = np.array(oof_pred, dtype=object)
	y_kw = np.array(oof_kw, dtype=object)
	y_true_g = np.array(_group_labels(y_true), dtype=object)
	y_pred_g = np.array(_group_labels(y_pred), dtype=object)
	y_kw_g = np.array(_group_labels(y_kw), dtype=object)

	summary_rows = [
		_metric_row(y_true, y_pred, "MacBERT", "raw"),
		_metric_row(y_true_g, y_pred_g, "MacBERT", "grouped"),
		_metric_row(y_true, y_kw, "Keyword", "raw"),
		_metric_row(y_true_g, y_kw_g, "Keyword", "grouped"),
	]
	summary = pd.DataFrame(summary_rows)
	summary["macbert_keyword_agreement"] = np.nan
	summary.loc[(summary.system == "MacBERT") & (summary.level == "raw"), "macbert_keyword_agreement"] = np.mean(
		y_pred == y_kw
	)
	summary.loc[(summary.system == "MacBERT") & (summary.level == "grouped"), "macbert_keyword_agreement"] = np.mean(
		y_pred_g == y_kw_g
	)
	summary.to_csv(DX_CV_SUMMARY, index=False, encoding="utf-8-sig")
	pd.DataFrame(fold_metrics).to_csv(Path(DX_CV_DIR, "cv_fold_metrics.csv"), index=False, encoding="utf-8-sig")

	bootstrap_metrics = pd.concat(
		[
			_bootstrap_metric_table(y_true, y_pred, "MacBERT", "raw", seed=DX_CV_SEED + 11),
			_bootstrap_metric_table(y_true_g, y_pred_g, "MacBERT", "grouped", seed=DX_CV_SEED + 12),
			_bootstrap_metric_table(y_true, y_kw, "Keyword", "raw", seed=DX_CV_SEED + 13),
			_bootstrap_metric_table(y_true_g, y_kw_g, "Keyword", "grouped", seed=DX_CV_SEED + 14),
		],
		ignore_index=True,
	)
	bootstrap_metrics.to_csv(Path(DX_CV_DIR, "cv_bootstrap_metrics.csv"), index=False, encoding="utf-8-sig")

	confidence_calibration = _confidence_calibration_table(y_true_g, y_pred_g, oof_conf, level="grouped", n_bins=10)
	confidence_calibration.to_csv(Path(DX_CV_DIR, "cv_confidence_calibration.csv"), index=False, encoding="utf-8-sig")

	per_raw = pd.concat(
		[
			_per_class_table(y_true, y_pred, label_order, "MacBERT", "raw"),
			_per_class_table(y_true, y_kw, label_order, "Keyword", "raw"),
		],
		ignore_index=True,
	)
	per_group = pd.concat(
		[
			_per_class_table(y_true_g, y_pred_g, ANALYTIC_GROUP_ORDER, "MacBERT", "grouped"),
			_per_class_table(y_true_g, y_kw_g, ANALYTIC_GROUP_ORDER, "Keyword", "grouped"),
		],
		ignore_index=True,
	)
	per_raw.to_csv(Path(DX_CV_DIR, "cv_per_class_raw.csv"), index=False, encoding="utf-8-sig")
	per_group.to_csv(Path(DX_CV_DIR, "cv_per_class_grouped.csv"), index=False, encoding="utf-8-sig")

	cm_raw = pd.DataFrame(confusion_matrix(y_true, y_pred, labels=label_order), index=label_order, columns=label_order)
	cm_raw.index.name = "true_label"
	cm_raw.to_csv(Path(DX_CV_DIR, "cv_confusion_raw.csv"), encoding="utf-8-sig")
	cm_group = pd.DataFrame(
		confusion_matrix(y_true_g, y_pred_g, labels=ANALYTIC_GROUP_ORDER),
		index=ANALYTIC_GROUP_ORDER,
		columns=ANALYTIC_GROUP_ORDER,
	)
	cm_group.index.name = "true_group"
	cm_group.to_csv(Path(DX_CV_DIR, "cv_confusion_grouped.csv"), encoding="utf-8-sig")

	oof = df[[c for c in ["ID", LABEL_COL] if c in df.columns]].copy()
	oof["fold"] = fold_id
	oof["macbert_pred_raw"] = y_pred
	oof["macbert_confidence"] = oof_conf
	oof["keyword_pred_raw"] = y_kw
	oof["keyword_reason"] = oof_kw_reason
	oof["true_group"] = y_true_g
	oof["macbert_pred_group"] = y_pred_g
	oof["keyword_pred_group"] = y_kw_g
	oof.to_csv(Path(DX_CV_DIR, "cv_oof_predictions.csv"), index=False, encoding="utf-8-sig")

	manifest = {
		"dx_model_version": DX_MODEL_VERSION,
		"training_device": DEVICE,
		"keyword_model_version": KEYWORD_MODEL_VERSION,
		"folds": DX_CV_FOLDS,
		"seed": DX_CV_SEED,
		"bootstrap_replicates": DX_CV_BOOTSTRAP_N,
		"n": int(len(df)),
		"raw_classes": label_order,
		"raw_class_counts": {k: int(v) for k, v in pd.Series(labels).value_counts().to_dict().items()},
		"analytic_groups": ANALYTIC_GROUP_ORDER,
		"base_model_dir": display_path(BASE_MODEL_DIR),
		"training_file": display_path(TRAIN_FILE),
		"generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
	}
	_atomic_json(DX_CV_MANIFEST, manifest)
	_seal_model("cv", initial_identity)
	ems_log(f"MacBERT CV finished; summary written to {display_path(DX_CV_SUMMARY)}")
	return {"status": "completed", "summary": DX_CV_SUMMARY, "dir": DX_CV_DIR}


def _dx_model_is_current():
	if not _transformer_files_ready(OUTPUT_MODEL_DIR) or not os.path.exists(MODEL_META_FILE):
		return False
	try:
		meta = json.loads(Path(MODEL_META_FILE).read_text(encoding="utf-8"))
		return meta.get("dx_model_version") == DX_MODEL_VERSION and os.path.isfile(LABELS_FILE) and _cache_current("dx")
	except Exception:
		return False


def train_dx_model():
	from cache_manifest import identity
	initial_identity = identity(_model_spec("dx"))
	global TOKENIZER, MODEL, LABEL2ID, ID2LABEL, KEYWORD_MODEL
	_require_transformers()
	torch.set_grad_enabled(True)
	Path(OUTPUT_MODEL_DIR).mkdir(parents=True, exist_ok=True)
	ems_log(f"training final MacBERT disease model from {display_path(TRAIN_FILE)}")
	df = _validate_training_df(pd.read_excel(TRAIN_FILE), require_cv=False).reset_index(drop=True)
	texts = build_texts_from_df(df)
	labels = df[LABEL_COL].astype(str)
	uniq = sorted(labels.unique())
	LABEL2ID = {l: i for i, l in enumerate(uniq)}
	ID2LABEL = {i: l for l, i in LABEL2ID.items()}
	KEYWORD_MODEL = learn_keyword_model(df)
	y = labels.map(LABEL2ID).tolist()

	if set_seed is not None:
		set_seed(DX_CV_SEED)
	TOKENIZER = AutoTokenizer.from_pretrained(BASE_MODEL_DIR)
	enc = TOKENIZER(texts, truncation=True, padding=True, max_length=128)
	MODEL = AutoModelForSequenceClassification.from_pretrained(BASE_MODEL_DIR, num_labels=len(uniq)).to(DEVICE)
	MODEL.train()
	MODEL.requires_grad_(True)
	gpu_mem()
	args = TrainingArguments(
		output_dir=OUTPUT_MODEL_DIR,
		per_device_train_batch_size=16,
		num_train_epochs=2,
		learning_rate=5e-5,
		weight_decay=0.01,
		logging_steps=50,
		logging_strategy="steps",
		disable_tqdm=False,
		save_strategy="no",
		use_cpu=(DEVICE == "cpu"),
		fp16=(DEVICE == "cuda"),
		seed=DX_CV_SEED,
		data_seed=DX_CV_SEED,
		report_to=[],
	)
	Trainer(model=MODEL, args=args, train_dataset=DxDataset(enc, y)).train()
	_publish_transformer(MODEL, TOKENIZER, OUTPUT_MODEL_DIR, {
		"keyword_model.json": KEYWORD_MODEL,
		"labels.json": {"label2id": LABEL2ID, "id2label": {str(k): v for k, v in ID2LABEL.items()}},
		"model_meta.json": {
				"dx_model_version": DX_MODEL_VERSION,
				"training_device": DEVICE,
				"keyword_model_version": KEYWORD_MODEL_VERSION,
				"training_n": int(len(df)),
				"raw_classes": uniq,
				"base_model_dir": display_path(BASE_MODEL_DIR),
				"training_file": display_path(TRAIN_FILE),
				"trained_at": time.strftime("%Y-%m-%d %H:%M:%S"),
		},
	})
	_seal_model("dx", initial_identity)
	ems_log(f"final MacBERT disease model saved: {display_path(OUTPUT_MODEL_DIR)}")


def load_model_once():
	global TOKENIZER, MODEL, KEYWORD_MODEL, LABEL2ID, ID2LABEL
	_require_transformers()
	if MODEL is not None:
		return
	if (REPLACE and "dx" not in _READY_MODELS) or not _dx_model_is_current():
		ems_log("disease model is absent or incompatible; retraining")
		train_dx_model()
		MODEL = TOKENIZER = None
		_READY_MODELS.add("dx")
	else:
		ems_log(f"current disease model found: {display_path(TRAINED_MODEL_FILE)}")

	TOKENIZER = AutoTokenizer.from_pretrained(OUTPUT_MODEL_DIR)
	MODEL = _load_inference_model(OUTPUT_MODEL_DIR)
	MODEL.eval()
	MODEL.requires_grad_(False)

	try:
		KEYWORD_MODEL = json.loads(Path(KEYWORD_MODEL_FILE).read_text(encoding="utf-8"))
		if KEYWORD_MODEL.get("version") != KEYWORD_MODEL_VERSION:
			raise ValueError("old keyword model version")
	except Exception:
		ems_log("keyword model absent/outdated; rebuilding from expert-reviewed workbook")
		df = _validate_training_df(pd.read_excel(TRAIN_FILE), require_cv=False)
		KEYWORD_MODEL = learn_keyword_model(df)
		_atomic_json(KEYWORD_MODEL_FILE, KEYWORD_MODEL)

	if os.path.exists(LABELS_FILE):
		obj = json.loads(Path(LABELS_FILE).read_text(encoding="utf-8"))
		LABEL2ID = obj["label2id"]
		ID2LABEL = {int(k): v for k, v in obj["id2label"].items()}
	else:
		raise RuntimeError("Missing model label mapping; retrain model")


# 🚩 Phone SCO3 feature model
# Phone model files are controlled below in ems120.py
def normalize_phone_tail_ml(x):
	if pd.isna(x) or x is None:
		return ""
	s = str(x).strip()
	if s.endswith(".0"):
		s = s[:-2]
	s = "".join(ch for ch in s if ch.isdigit())
	if len(s) == 11:
		s = s[3:]
	return s


def longest_run(s, mode="same"):
	if not s:
		return 0
	best = cur = 1
	for i in range(1, len(s)):
		if mode == "same":
			ok = s[i] == s[i - 1]
		elif mode == "asc":
			ok = int(s[i]) - int(s[i - 1]) == 1
		else:
			ok = int(s[i]) - int(s[i - 1]) == -1
		cur = cur + 1 if ok else 1
		best = max(best, cur)
	return best


def digit_entropy(s):
	if not s:
		return 0.0
	counts = np.array([s.count(str(d)) for d in range(10)], dtype=float)
	p = counts[counts > 0] / len(s)
	return float(-(p * np.log(p)).sum() / math.log(10))


def make_phone_features(phone_numbers):
	tails = [normalize_phone_tail_ml(x) for x in phone_numbers]
	rows = []
	for s in tails:
		valid = len(s) == 8 and s.isdigit()
		z = s if valid else ""
		row = {"phone_tail": z, "valid_phone": int(valid)}
		for d in range(10):
			row[f"n{d}"] = z.count(str(d))
		row.update(
			has_4=int("4" in z),
			n8=z.count("8"),
			n6=z.count("6"),
			n9=z.count("9"),
			n1=z.count("1"),
			tail1=int(z[-1:]) if valid else -1,
			tail2=int(z[-2:]) if valid else -1,
			tail3=int(z[-3:]) if valid else -1,
			tail4=int(z[-4:]) if valid else -1,
			has_88=int("88" in z),
			has_888=int("888" in z),
			has_8888=int("8888" in z),
			has_66=int("66" in z),
			has_666=int("666" in z),
			has_99=int("99" in z),
			has_999=int("999" in z),
			has_168=int("168" in z),
			has_518=int("518" in z),
			has_618=int("618" in z),
			has_123=int("123" in z),
			has_1234=int("1234" in z),
			has_6789=int("6789" in z),
			has_1314=int("1314" in z),
			has_520=int("520" in z),
			has_14=int("14" in z),
			has_74=int("74" in z),
			has_44=int("44" in z),
			has_444=int("444" in z),
			ends_8=int(z.endswith("8")) if valid else 0,
			ends_88=int(z.endswith("88")) if valid else 0,
			ends_888=int(z.endswith("888")) if valid else 0,
			ends_8888=int(z.endswith("8888")) if valid else 0,
			ends_168=int(z.endswith("168")) if valid else 0,
			ends_518=int(z.endswith("518")) if valid else 0,
			ends_668=int(z.endswith("668")) if valid else 0,
			ends_688=int(z.endswith("688")) if valid else 0,
			ends_999=int(z.endswith("999")) if valid else 0,
			longest_same_run=longest_run(z, "same") if valid else 0,
			longest_ascending_run=longest_run(z, "asc") if valid else 0,
			longest_descending_run=longest_run(z, "desc") if valid else 0,
			palindrome_tail4=int(valid and z[-4:] == z[-4:][::-1] and len(set(z[-4:])) > 1),
			unique_digit_count=len(set(z)) if valid else 0,
			entropy=digit_entropy(z) if valid else 0.0,
		)
		rows.append(row)
	return pd.DataFrame(rows)


def make_reason(s):
	s = normalize_phone_tail_ml(s)
	reasons = []
	if not (len(s) == 8 and s.isdigit()):
		return ""
	if "4" in s:
		reasons.append("contains digit 4, which strongly lowers the score")
	if s.count("8") >= 3:
		reasons.append("contains multiple 8s")
	if s.endswith("8888"):
		reasons.append("ends with 8888")
	elif s.endswith("888"):
		reasons.append("ends with 888")
	elif s.endswith("88"):
		reasons.append("ends with 88")
	if "168" in s:
		reasons.append("contains 168")
	if "518" in s:
		reasons.append("contains 518")
	if "618" in s:
		reasons.append("contains 618")
	if "666" in s:
		reasons.append("contains 666")
	if "999" in s:
		reasons.append("contains 999")
	if "1234" in s:
		reasons.append("contains ascending pattern 1234")
	if len(reasons) == 0:
		reasons.append("no strong lucky or unlucky pattern detected")
	return "; ".join(reasons)


def _xgboost_is_cuda(model):
	config = json.loads(model.get_booster().save_config())
	return str(config.get("learner", {}).get("generic_param", {}).get("device", "")).startswith("cuda")


def check_phone_gpu():
	"""Verify the XGBoost runtime on the worker using synthetic, nonpatient data.

	Torch seeing CUDA does not establish that XGBoost has CUDA support. Some
	XGBoost builds silently fall back to CPU; inspect the trained booster too.
	The returned device is local to CUDA_VISIBLE_DEVICES, never a physical ID.
	"""
	global _XGBOOST_GPU_CHECKED
	if PHONE_RUN == "cpu":
		return False
	if _XGBOOST_GPU_CHECKED:
		return True
	try:
		import xgboost
		version = re.match(r"(\d+)\.(\d+)", xgboost.__version__)
		if version is None or int(version.group(1)) < 2:
			raise RuntimeError("XGBoost >= 2.0 is required for device=cuda")
		if not torch.cuda.is_available():
			raise RuntimeError("CUDA is unavailable in the selected Python runtime")
		build = xgboost.build_info()
		if not build.get("USE_CUDA"):
			raise RuntimeError("This XGBoost build has no CUDA support")
		probe = xgboost.XGBRegressor(
			n_estimators=1, max_depth=1, n_jobs=CPU_CORES,
			tree_method="hist", device="cuda", verbosity=0,
		)
		probe.fit(np.asarray([[0.0], [1.0], [2.0], [3.0]], dtype=np.float32),
			np.asarray([0.0, 1.0, 2.0, 3.0], dtype=np.float32))
		if not _xgboost_is_cuda(probe):
			raise RuntimeError("XGBoost fell back to CPU despite device=cuda")
		_XGBOOST_GPU_CHECKED = True
		ems_log("Phone XGBoost CUDA smoke test passed on the allocated visible GPU")
		return True
	except Exception as exc:
		if PHONE_RUN == "gpu":
			raise RuntimeError(f"Phone requested GPU, but the XGBoost CUDA check failed: {exc}") from exc
		raise RuntimeError(f"Phone GPU check failed: {exc}") from exc


def _bound_phone_model(model):
	"""Honor allocated CPUs and retarget a cached XGBoost without retraining it."""
	params = model.get_params(deep=True)
	updates = {name: CPU_CORES for name in params if name == "n_jobs" or name.endswith("__n_jobs")}
	if type(model).__module__.split(".")[0] == "xgboost":
		if check_phone_gpu():
			updates.update(device="cuda")
		else:
			# XGBoost CPU execution supports the installed estimator API.
			import xgboost
			if int(xgboost.__version__.split(".")[0]) >= 2:
				updates.update(device="cpu")
			else:
				updates.update(predictor="cpu_predictor")
	if updates:
		model.set_params(**updates)
	return model


def _candidate_models(random_state=12010):
	use_xgboost_gpu = check_phone_gpu()
	models = {
		"elastic_net": Pipeline(
			[
				("scale", StandardScaler()),
				("model", ElasticNetCV(l1_ratio=[0.1, 0.5, 0.9], cv=5, random_state=random_state, max_iter=20000, n_jobs=CPU_CORES)),
			]
		),
		"random_forest": RandomForestRegressor(
			n_estimators=500,
			min_samples_leaf=5,
			random_state=random_state,
			n_jobs=CPU_CORES,
		),
	}
	try:
		from lightgbm import LGBMRegressor

		models["lightgbm"] = LGBMRegressor(
			n_estimators=600,
			learning_rate=0.03,
			num_leaves=31,
			random_state=random_state,
			n_jobs=CPU_CORES,
			verbose=-1,
		)
	except Exception as exc:
		ems_log(f"Optional LightGBM CPU comparator unavailable: {exc}")
	try:
		from xgboost import XGBRegressor

		models["xgboost"] = XGBRegressor(
			n_estimators=600,
			learning_rate=0.03,
			max_depth=4,
			subsample=0.9,
			colsample_bytree=0.9,
			objective="reg:squarederror",
			random_state=random_state,
			n_jobs=CPU_CORES,
			**({"tree_method": "hist", "device": "cuda"} if use_xgboost_gpu else {}),
		)
	except Exception as exc:
		if PHONE_RUN == "gpu":
			raise RuntimeError("Required XGBoost GPU candidate could not be created") from exc
		ems_log(f"Optional XGBoost comparator unavailable: {exc}")
	ems_log(f"Phone candidate selection: processor={PHONE_RUN}; CPU comparisons use at most {CPU_CORES} cores")
	return models


def train_phone_sco3_ml(train_file, model_file, feature_file, report_file=None, min_rows=100):
	df = pd.read_excel(train_file)
	phone_col = "phone" if "phone" in df.columns else "电话" if "电话" in df.columns else None
	if phone_col is None or "phone.sco" not in df.columns:
		raise ValueError("training file must contain phone/电话 and phone.sco")

	y = pd.to_numeric(df["phone.sco"], errors="coerce")
	feat = make_phone_features(df[phone_col])
	ok = (feat["valid_phone"] == 1) & y.between(0, 10)
	feat = feat.loc[ok].reset_index(drop=True)
	y = y.loc[ok].astype(float).reset_index(drop=True)
	if len(feat) < min_rows:
		raise ValueError(f"not enough usable expert-reviewed phone rows: {len(feat)}")

	X = feat.drop(columns=["phone_tail"])
	feature_names = X.columns.tolist()
	cv = KFold(n_splits=5, shuffle=True, random_state=12010)
	rows = []
	best_name, best_model, best_rmse = None, None, float("inf")
	for name, model in _candidate_models().items():
		try:
			fold_jobs = 1 if name == "xgboost" and PHONE_RUN == "gpu" else min(5, CPU_CORES)
			inner_threads = max(1, CPU_CORES // fold_jobs)
			params = model.get_params(deep=True)
			model.set_params(**{key: inner_threads for key in params if key == "n_jobs" or key.endswith("__n_jobs")})
			native_threads = 1 if any(key == "n_jobs" or key.endswith("__n_jobs") for key in params) else inner_threads
			with joblib.parallel_config(backend="loky", inner_max_num_threads=native_threads):
				scores = cross_val_score(model, X, y, cv=cv, scoring="neg_mean_squared_error", n_jobs=fold_jobs, error_score="raise")
			model.set_params(**{key: CPU_CORES for key in params if key == "n_jobs" or key.endswith("__n_jobs")})
			rmse_scores = np.sqrt(-scores)
			if not np.all(np.isfinite(rmse_scores)):
				raise ValueError("nonfinite cross-validation scores")
			rmse = float(rmse_scores.mean())
			rows.append({"model": name, "cv_rmse": rmse, "cv_rmse_sd": float(rmse_scores.std()), "error": ""})
		except Exception as e:
			if name == "xgboost" and PHONE_RUN == "gpu":
				raise RuntimeError("Required phone XGBoost CUDA candidate failed during cross-validation") from e
			rows.append({"model": name, "cv_rmse": np.inf, "cv_rmse_sd": np.nan, "error": str(e)})
			ems_log(f"phone sco3 candidate skipped ({name}): {e}")
			continue
		if rmse < best_rmse:
			best_name, best_model, best_rmse = name, model, rmse

	if best_model is None:
		raise ValueError("no phone sco3 candidate model could be trained")

	best_model.fit(X, y)
	if best_name == "xgboost" and PHONE_RUN == "gpu" and not _xgboost_is_cuda(best_model):
		raise RuntimeError("Selected phone XGBoost model unexpectedly trained on CPU")
	pred = np.clip(best_model.predict(X), 0, 10)
	train_rmse = float(np.sqrt(mean_squared_error(y, pred)))

	model_path = Path(model_file)
	model_path.parent.mkdir(parents=True, exist_ok=True)
	# Leave this marker after interruption so a half-published pair is never reused.
	incomplete = Path(str(model_file) + ".incomplete")
	_atomic_json(incomplete, {"started": time.strftime("%Y-%m-%d %H:%M:%S")})
	_atomic_write(model_file, lambda path: joblib.dump(best_model, path))
	_atomic_write(feature_file, lambda path: joblib.dump(feature_names, path))
	report = pd.DataFrame(rows).sort_values("cv_rmse")
	report["selected"] = report["model"] == best_name
	report["train_rmse_selected"] = train_rmse
	if report_file:
		_atomic_write(report_file, lambda path: report.to_csv(path, index=False, encoding="utf-8-sig"))
	incomplete.unlink()
	ems_log(f"Selected phone model: {best_name}; selection remains based on 5-fold CV RMSE")
	return {"best_model": best_name, "cv_rmse": best_rmse, "train_rmse": train_rmse, "n": len(X)}


def _load_phone_model(model_file, feature_file):
	global _PHONE_CACHE, _PHONE_CACHE_KEY
	if Path(str(model_file) + ".incomplete").exists():
		raise RuntimeError("Phone model publication was interrupted; rerun ml_phone to rebuild the model pair")
	key = tuple((str(Path(path).resolve()), Path(path).stat().st_mtime_ns, Path(path).stat().st_size)
		for path in (model_file, feature_file))
	if _PHONE_CACHE_KEY != key:
		model = _bound_phone_model(joblib.load(model_file))
		feature_names = joblib.load(feature_file)
		predictor = PhonePredictor(model, DEVICE) if PHONE_RUN == "gpu" else model
		_PHONE_CACHE = (model, feature_names, predictor)
		_PHONE_CACHE_KEY = key
		ems_log(f"Fitted phone CV winner={type(model).__name__}; scoring device={DEVICE}")
	return _PHONE_CACHE


def predict_phone_sco3_ml(phone_numbers, model_file, feature_file):
	model, feature_names, predictor = _load_phone_model(model_file, feature_file)
	feat = make_phone_features(phone_numbers)
	X = feat[feature_names]
	pred = np.clip(predictor.predict(X), 0, 10)
	if type(model).__module__.split(".")[0] == "xgboost" and PHONE_RUN == "gpu" and not _xgboost_is_cuda(model):
		raise RuntimeError("Cached phone XGBoost model unexpectedly fell back to CPU")
	reasons = [make_reason(s) for s in phone_numbers]
	return pred.astype(float).tolist(), reasons


# 🚩 Phone model helpers
# phone.sco is the clamped sum of base, digit, and pattern scores.
RULE_SIMPLE = {
	"base": 4.0,
	"min": 0.0,
	"max": 10.0,
	# per-digit weights: contribution = count(digit) * weight
	"w": {"8": 1.0, "9": 1.0, "1": 0.5, "6": 0.5, "4": -4.0},
}

# Pattern-based luck (structured aesthetics) with a hard cap to avoid score saturation at 10
RULE_PATTERN = {
	"run_min": 3,  # 777 / 8888 ... (same digit run length threshold)
	"seq_min": 3,  # 123 / 987 ... (monotonic +/-1 length threshold)
	# weights for pattern contributions
	"w_run": 0.8,  # run contribution: len * w_run
	"w_seq": 0.6,  # sequence contribution: len * w_seq
	"w_repeat4": 3.5,  # 56785678 (repeat 4-digit block): fixed add
	"w_repeat2": 2.0,  # 23232323 (repeat 2-digit block): fixed add
	"w_mirror": 2.5,  # 23455432 (mirror): fixed add
	# cap the total pattern contribution
	"cap_pat": 6.0,
}


def _is_digit8(p: str) -> bool:
	return len(p) == 8 and p.isdigit()


def _repeat_block_score(p: str, block_len: int):
	"""Detect repeated blocks: e.g., 56785678 (block_len=4) or 23232323 (block_len=2)."""
	if 8 % block_len != 0:
		return False, ""
	k = 8 // block_len
	blk = p[:block_len]
	if blk * k == p and len(set(blk)) > 1:
		return True, f"{blk}x{k}"
	return False, ""


def _mirror_score(p: str):
	"""Detect mirror: 23455432 (a|a[::-1])."""
	a, b = p[:4], p[4:]
	if b == a[::-1] and len(set(a)) > 1:
		return True, f"{a}|{b}"
	return False, ""


def _seq_matches(p: str, seq_min: int):
	"""Return monotonic +/-1 sequences as (substring, length, step)."""
	out = []
	start = 0
	cur_step = None
	cur_len = 1

	def flush(s, l, st):
		if l >= seq_min and st in (1, -1):
			out.append((p[s : s + l], l, st))

	for i in range(1, 8):
		diff = int(p[i]) - int(p[i - 1])
		if abs(diff) == 1:
			if cur_step is None:
				cur_step = diff
				cur_len = 2
				start = i - 1
			elif diff == cur_step:
				cur_len += 1
			else:
				flush(start, cur_len, cur_step)
				cur_step = diff
				cur_len = 2
				start = i - 1
		else:
			flush(start, cur_len, cur_step)
			cur_step = None
			cur_len = 1

	flush(start, cur_len, cur_step)
	return out


def _fmt_term(name: str, count: int, w: float):
	# e.g., "8(2*1.0)" or "4(1*-4.0)"
	return f"{name}({count}*{w:g})"


def _normalize_phone_tail(p):
	if pd.isna(p) or p is None:
		return ""
	p = str(p).strip()
	if p.endswith(".0"):
		p = p[:-2]
	p = re.sub(r"\D", "", p)
	if len(p) == 11:
		p = p[3:]
	return p


def score_phone_sco1(p: str):
	if not _is_digit8(p):
		return float("nan"), ""
	if "4" in p:
		return 0.0, "contains digit 4 => 0"
	n8, n9, n6, n1 = p.count("8"), p.count("9"), p.count("6"), p.count("1")
	raw = n8 * 1.0 + (n9 + n6 + n1) * 0.5
	score = min(10.0, raw / 8.0 * 10.0)
	return round(score, 1), f"raw=8({n8}*1)+9({n9}*0.5)+6({n6}*0.5)+1({n1}*0.5)={raw:.1f}; rescaled to {score:.1f}/10"


def _has_any(p, patterns):
	return [z for z in patterns if z in p]


def score_phone_sco2(p: str):
	"""Rule score with a rescue mechanism.

	Unlike sco1, digit 4 is a penalty rather than an automatic zero. Strong lucky
	structure, such as 12345678, 888, 168, repeated blocks, or mirror patterns,
	can rescue the score into a reasonable range.
	"""
	if not _is_digit8(p):
		return float("nan"), ""

	base = 3.0
	raw = base
	terms = ["base=3"]
	reasons = []

	n8, n9, n6, n1, n4 = p.count("8"), p.count("9"), p.count("6"), p.count("1"), p.count("4")
	digit_score = n8 * 1.0 + n9 * 0.7 + n6 * 0.6 + n1 * 0.4 - n4 * 1.5
	raw += digit_score
	terms.append(f"digit={digit_score:.1f}")

	if n4:
		raw -= 1.0
		terms.append("any4=-1")
		reasons.append("contains digit 4, but not forced to zero")
	for bad, penalty in {"44": 1.5, "444": 3.0, "14": 0.8, "74": 0.8}.items():
		if bad in p:
			raw -= penalty
			terms.append(f"{bad}=-{penalty:g}")

	rescue = 0.0
	tail_bonus = [
		("8888", 4.5),
		("888", 3.3),
		("168", 2.1),
		("518", 1.8),
		("668", 1.8),
		("688", 2.0),
		("999", 2.1),
		("88", 1.6),
		("8", 0.6),
	]
	for pat, bonus in tail_bonus:
		if p.endswith(pat):
			rescue += bonus
			terms.append(f"tail{pat}=+{bonus:g}")
			reasons.append(f"ends with {pat}")
			break

	for pat, bonus in {
		"12345678": 3.0,
		"23456789": 2.6,
		"1234": 1.2,
		"6789": 1.2,
		"168": 1.5,
		"198": 1.1,
		"518": 1.4,
		"618": 1.4,
		"668": 1.2,
		"688": 1.4,
		"520": 0.8,
		"1314": 0.6,
	}.items():
		if pat in p:
			rescue += bonus
			terms.append(f"{pat}=+{bonus:g}")
			reasons.append(f"contains {pat}")

	for pat, bonus in {"88": 0.7, "99": 0.5, "66": 0.5, "888": 1.4, "999": 1.1, "666": 1.1}.items():
		if pat in p:
			rescue += bonus
			terms.append(f"{pat}=+{bonus:g}")
			if len(pat) >= 3:
				reasons.append(f"contains repeated {pat}")

	for sub, l, st in _seq_matches(p, 3):
		bonus = min(4.5, 0.70 * l)
		rescue += bonus
		terms.append(f"seq{sub}=+{bonus:g}")
		reasons.append(f"contains ascending sequence {sub}" if st == 1 else f"contains descending sequence {sub}")

	ok_rep4, rep4 = _repeat_block_score(p, 4)
	ok_rep2, rep2 = _repeat_block_score(p, 2)
	ok_mirror, mirror = _mirror_score(p)
	if ok_rep4:
		rescue += 2.5
		terms.append(f"rep4 {rep4}=+2.5")
		reasons.append(f"has repeated block {rep4}")
	if ok_rep2:
		rescue += 1.8
		terms.append(f"rep2 {rep2}=+1.8")
		reasons.append(f"has repeated block {rep2}")
	if ok_mirror:
		rescue += 1.8
		terms.append(f"mirror {mirror}=+1.8")
		reasons.append(f"has mirror pattern {mirror}")
	if p[-4:] == p[-4:][::-1] and len(set(p[-4:])) > 1:
		rescue += 1.2
		terms.append("pal_tail4=+1.2")
		reasons.append(f"has palindrome tail {p[-4:]}")

	rescue_capped = min(rescue, 6.5)
	raw += rescue_capped
	terms.append(f"rescue_cap={rescue_capped:.1f}")
	if n4 and rescue_capped >= 3.0:
		reasons.append("lucky structure rescues a number containing 4")
	if "4" not in p:
		raw += 0.8
		terms.append("no4=+0.8")
		reasons.append("contains no digit 4")

	final = max(0.0, min(10.0, round(raw, 1)))
	if not reasons:
		reasons.append("no strong lucky or unlucky pattern detected")
	reason = "; ".join(dict.fromkeys(reasons[:6]))
	return final, f"{reason}. ({' + '.join(terms)} = {final:g})"


def ensure_phone_sco3_model():
	if "phone" in _READY_MODELS:
		return True
	from cache_manifest import identity
	initial_identity = identity(_model_spec("phone"))
	if (not REPLACE
		and os.path.exists(PHONE_SCO3_MODEL_FILE) and os.path.exists(PHONE_SCO3_FEATURE_FILE)
		and not Path(PHONE_SCO3_MODEL_FILE + ".incomplete").exists() and _cache_current("phone")):
		try:
			_load_phone_model(PHONE_SCO3_MODEL_FILE, PHONE_SCO3_FEATURE_FILE)
			_READY_MODELS.add("phone")
			return True
		except ModuleNotFoundError as e:
			raise RuntimeError(f"Cached phone model requires missing module {e.name}; install its compatible version in the selected environment") from e
		except RuntimeError:
			raise
		except Exception as e:
			ems_log(f"existing phone sco3 model cannot be loaded; retraining: {e}")
	info = train_phone_sco3_ml(
		TRAIN_FILE,
		PHONE_SCO3_MODEL_FILE,
		PHONE_SCO3_FEATURE_FILE,
		PHONE_SCO3_REPORT_FILE,
	)
	_seal_model("phone", initial_identity)
	ems_log(f"phone sco3 model trained: {info}")
	return True


def predict_phone_sco3(phone_tails, batch_size=2048):
	batch_size = _batch_size("PHONE", batch_size)
	scores = [float("nan")] * len(phone_tails)
	reasons = [""] * len(phone_tails)
	idx = [i for i, p in enumerate(phone_tails) if _is_digit8(p)]
	if not idx:
		return scores, reasons
	# Training/runtime failures must reach R; do not publish an all-NaN cache.
	ensure_phone_sco3_model()
	for s in range(0, len(idx), batch_size):
		batch_idx = idx[s : s + batch_size]
		batch_phones = [phone_tails[i] for i in batch_idx]
		pred, rsn = predict_phone_sco3_ml(batch_phones, PHONE_SCO3_MODEL_FILE, PHONE_SCO3_FEATURE_FILE)
		for j, val, rr in zip(batch_idx, pred, rsn):
			scores[j] = round(float(val), 1)
			reasons[j] = rr
	return scores, reasons


def ml_phone(phone_list):
	"""Batch scoring for 8-digit phone tail. Returns sco1/sco2/sco3 and matching reasons."""
	out = {"sco1": [], "sco2": [], "sco3": [], "reason1": [], "reason2": [], "reason3": []}
	if phone_list is None:
		out["sco"] = out["sco1"]
		out["reason"] = out["reason1"]
		return out

	tails = [_normalize_phone_tail(p) for p in ([phone_list] if isinstance(phone_list, str) else phone_list)]
	for p in tails:
		s1, r1 = score_phone_sco1(p)
		s2, r2 = score_phone_sco2(p)
		out["sco1"].append(s1)
		out["reason1"].append(r1)
		out["sco2"].append(s2)
		out["reason2"].append(r2)

	s3, r3 = predict_phone_sco3(tails)
	out["sco3"] = s3
	out["reason3"] = r3
	out["sco"] = out["sco1"]
	out["reason"] = out["reason1"]
	return out


# 🚩 GEO model helpers
def _build_geo_train_df():
	df = pd.read_excel(TRAIN_FILE)
	missing = [c for c in [GEO_TEXT_COL, GEO_LABEL_COL] if c not in df.columns]
	if missing:
		raise ValueError(f"geo training data missing columns: {missing}")

	df = df[[GEO_TEXT_COL, GEO_LABEL_COL]].copy()
	df[GEO_TEXT_COL] = df[GEO_TEXT_COL].fillna("").astype(str).str.strip()
	df[GEO_LABEL_COL] = df[GEO_LABEL_COL].fillna("").astype(str).str.strip()
	df = df[(df[GEO_TEXT_COL] != "") & (df[GEO_LABEL_COL] != "")]
	if df.empty:
		raise ValueError("geo training data has no usable rows")
	return df


def _build_geo_label_maps_from_trainfile():
	df = _build_geo_train_df()
	uniq = sorted(df[GEO_LABEL_COL].unique())
	l2i = {l: i for i, l in enumerate(uniq)}
	i2l = {i: l for l, i in l2i.items()}
	return l2i, i2l


def train_geo_model():
	from cache_manifest import identity
	initial_identity = identity(_model_spec("geo"))
	global GEO_TOKENIZER, GEO_MODEL, GEO_LABEL2ID, GEO_ID2LABEL
	_require_transformers()
	torch.set_grad_enabled(True)

	ems_log(f"geo trained model file {display_path(GEO_TRAINED_MODEL_FILE)} not found")
	ems_log(
		f"train geo model using model files {display_path(BASE_MODEL_DIR)} and data file {display_path(TRAIN_FILE)}"
	)

	df = _build_geo_train_df()
	texts = df[GEO_TEXT_COL].tolist()
	labels = df[GEO_LABEL_COL].astype(str)

	uniq = sorted(labels.unique())
	GEO_LABEL2ID = {l: i for i, l in enumerate(uniq)}
	GEO_ID2LABEL = {i: l for l, i in GEO_LABEL2ID.items()}
	y = labels.map(GEO_LABEL2ID).tolist()

	ems_log("Loading geo tokenizer...")
	GEO_TOKENIZER = AutoTokenizer.from_pretrained(BASE_MODEL_DIR)

	ems_log("Tokenizing geo training texts...")
	enc = GEO_TOKENIZER(texts, truncation=True, padding=True, max_length=96)

	ems_log("Loading geo base model...")
	set_seed(DX_CV_SEED)
	GEO_MODEL = AutoModelForSequenceClassification.from_pretrained(BASE_MODEL_DIR, num_labels=len(uniq)).to(DEVICE)

	GEO_MODEL.train()
	GEO_MODEL.requires_grad_(True)
	gpu_mem()

	args = TrainingArguments(
		output_dir=GEO_OUTPUT_MODEL_DIR,
		per_device_train_batch_size=16,
		num_train_epochs=2,
		logging_steps=50,
		logging_strategy="steps",
		disable_tqdm=False,
		save_strategy="no",
		use_cpu=(DEVICE == "cpu"),
		fp16=(DEVICE == "cuda"),
		seed=DX_CV_SEED,
		data_seed=DX_CV_SEED,
		report_to=[],
	)

	ems_log("Geo training started...")
	Trainer(model=GEO_MODEL, args=args, train_dataset=DxDataset(enc, y)).train()

	ems_log("Saving geo trained model...")
	_publish_transformer(GEO_MODEL, GEO_TOKENIZER, GEO_OUTPUT_MODEL_DIR, {
		"labels.json": {"label2id": GEO_LABEL2ID, "id2label": {str(k): v for k, v in GEO_ID2LABEL.items()}},
		"model_meta.json": {"seed": DX_CV_SEED, "training_device": DEVICE, "training_n": len(df)},
	})

	_seal_model("geo", initial_identity)
	ems_log(f"geo trained model saved: {display_path(GEO_TRAINED_MODEL_FILE)}")
	ems_log("geo training finished")


def load_geo_model_once():
	global GEO_TOKENIZER, GEO_MODEL, GEO_LABEL2ID, GEO_ID2LABEL
	_require_transformers()
	if GEO_MODEL is not None:
		return

	if (REPLACE and "geo" not in _READY_MODELS) or not _transformer_files_ready(GEO_OUTPUT_MODEL_DIR) or not Path(GEO_LABELS_FILE).is_file() or not _cache_current("geo"):
		train_geo_model()
		GEO_MODEL = GEO_TOKENIZER = None
		_READY_MODELS.add("geo")
	else:
		ems_log(f"geo trained model file {display_path(GEO_TRAINED_MODEL_FILE)} found")

	ems_log("Loading geo tokenizer/model into memory...")
	GEO_TOKENIZER = AutoTokenizer.from_pretrained(GEO_OUTPUT_MODEL_DIR)
	GEO_MODEL = _load_inference_model(GEO_OUTPUT_MODEL_DIR)
	GEO_MODEL.eval()
	GEO_MODEL.requires_grad_(False)

	if os.path.exists(GEO_LABELS_FILE):
		ems_log(f"geo label file {display_path(GEO_LABELS_FILE)} found; loading")
		with open(GEO_LABELS_FILE, "r", encoding="utf-8") as f:
			obj = json.load(f)
		GEO_LABEL2ID = obj["label2id"]
		GEO_ID2LABEL = {int(k): v for k, v in obj["id2label"].items()}
	else:
		raise RuntimeError("Geo labels missing from trained model; retrain with matching labels")

	gpu_mem()


def ml_geo(df, batch_size=None):
	batch_size = _batch_size("GEO", batch_size or (256 if DEVICE == "cuda" else 64))
	load_geo_model_once()
	if GEO_TEXT_COL not in df.columns:
		raise ValueError(f"geo input data missing column: {GEO_TEXT_COL}")
	texts = df[GEO_TEXT_COL].fillna("").astype(str).str.strip()
	valid = texts.ne("")
	out = np.full(len(df), "", dtype=object)
	# Identical stripped addresses get the same prediction from the frozen model.
	# Factorization preserves order and only sends nonempty distinct texts to BERT.
	codes, distinct = pd.factorize(texts[valid], sort=False)
	ems_log(f"geo: total rows={len(df)}, nonempty={len(codes)}, distinct addresses={len(distinct)}")
	if len(distinct):
		pred, _ = _predict_texts(GEO_MODEL, GEO_TOKENIZER, distinct.tolist(), batch_size, kind="geo")
		labels = np.asarray([GEO_ID2LABEL[i] for i in pred], dtype=object)
		out[valid.to_numpy()] = labels[codes]
	return out.tolist()


def release_geo_model():
	"""Release the geo transformer before disease CV/training."""
	global GEO_TOKENIZER, GEO_MODEL
	GEO_MODEL = None
	GEO_TOKENIZER = None
	gc.collect()
	if torch.cuda.is_available():
		torch.cuda.empty_cache()
	ems_log("Released geo model memory")


# 🚩 DX model helpers
def ml_dx(df, data_name=None, batch_size=None):
	batch_size = _batch_size("DX", batch_size or (256 if DEVICE == "cuda" else 64))
	load_model_once()
	if data_name is None:
		data_name = f"rows={len(df)}"
	ems_log(f"now process disease classification: {data_name}")

	ems_log(f"Preparing {len(df)} dx rows (CPU budget={CPU_CORES})")
	texts, kw, kw_reason = prepare_dx_rows(df, KEYWORD_MODEL, CPU_CORES)

	preds_all, conf_all = _predict_texts(MODEL, TOKENIZER, texts, batch_size=batch_size)
	ml = [ID2LABEL[int(i)] for i in preds_all]
	ml_reason = [f"{ID2LABEL[int(i)]} (p={c:.3f})" for i, c in zip(preds_all, conf_all)]
	ems_log("Disease inference finished")
	return {
		"kw": kw,
		"kw_reason": kw_reason,
		"ml": ml,
		"ml_reason": ml_reason,
		"ml_confidence": [float(x) for x in conf_all],
	}
