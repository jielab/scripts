"""CPU-only dispatch text formatting and keyword comparison."""
from collections import Counter, defaultdict
import math
import re

import joblib
import numpy as np
import pandas as pd

DX_TEXT_COLS = ["性别", "年龄", "呼救原因", "病因", "伤病程度", "症状", "主诉", "病史", "初步诊断", "补充诊断"]
KEYWORD_FIELDS = ["呼救原因", "症状", "初步诊断", "补充诊断"]
KEYWORD_MODEL_VERSION = "field_kw_v4_logodds"

LABEL_COL = "疾病类型"

def _clean_fragment(x):
	if x is None or pd.isna(x):
		return ""
	s = str(x).strip()
	if s.lower() in {"", "nan", "none", "null"}:
		return ""
	return re.sub(r"\s+", " ", s)


def build_texts_from_df(df: pd.DataFrame):
	"""Create field-tagged Chinese dispatch text.

	Field tags preserve the meaning of short fragments such as “中毒”, “胸痛、胸闷”
	and “损伤” without changing the underlying information available to the model.
	"""
	cols = [c for c in DX_TEXT_COLS if c in df.columns]
	if not cols:
		return [""] * len(df)
	out = []
	values = df[cols].itertuples(index=False, name=None)
	for row in values:
		parts = []
		for c, v in zip(cols, row):
			z = _clean_fragment(v)
			if z:
				parts.append(f"{c} {z}")
		out.append("；".join(parts))
	return out


def _normalize_keyword_value(x):
	s = _clean_fragment(x)
	if not s:
		return ""
	s = re.sub(r"[\t\r\n]+", " ", s)
	s = re.sub(r"\s+", "", s)
	return s[:80]


def keyword_features_from_values(values: dict):
	"""Small, auditable feature set for the transparent keyword comparator.

	We intentionally avoid a second black-box classifier. Features are exact values or
	short diagnosis fragments from four structured/free-text dispatch fields.
	"""
	feats = set()
	for field in KEYWORD_FIELDS:
		s = _normalize_keyword_value(values.get(field, ""))
		if not s:
			continue
		feats.add(f"{field}={s}")
		# Diagnosis fields often contain several semicolon/comma separated statements.
		if field in {"初步诊断", "补充诊断"}:
			for part in re.split(r"[，,；;、。/|]+", s):
				part = part.strip("-:：?？()（）[]【】 ")
				if 2 <= len(part) <= 30:
					feats.add(f"{field}~{part}")
	return feats


def _record_text(values: dict):
	return " ".join(_normalize_keyword_value(values.get(c, "")) for c in DX_TEXT_COLS if c in values)


# High-specificity, clinically transparent rules. Generic words (e.g. “呼吸”, “精神”,
# “外伤”) are deliberately excluded because they caused over-classification in the
# previous keyword implementation. The learned field-aware layer handles ambiguous cases.
DETERMINISTIC_DX_RULES = [
	{
		"label": "其他-死亡",
		"priority": 5.0,
		"threshold": 8.0,
		"patterns": {
			"无生命体征": 12,
			"心跳呼吸停止": 12,
			"呼吸心跳停止": 12,
			"心跳停止": 10,
			"呼吸停止": 10,
			"无脉搏": 10,
			"尸体": 10,
			"死亡": 9,
			"猝死": 9,
			"瞳孔散大": 6,
			"心肺复苏": 6,
		},
	},
	{
		"label": "创伤-交通事故",
		"priority": 4.0,
		"threshold": 8.0,
		"patterns": {
			"交通事故": 11,
			"车祸": 11,
			"被车撞": 11,
			"撞车": 10,
			"车撞": 10,
			"追尾": 9,
			"翻车": 9,
			"交通伤": 11,
		},
	},
	{
		"label": "创伤-高处坠落",
		"priority": 4.0,
		"threshold": 8.0,
		"patterns": {
			"高处坠落": 12,
			"高空坠落": 12,
			"坠楼": 12,
			"高坠伤": 12,
		},
	},
	{
		"label": "创伤-暴力事件",
		"priority": 3.5,
		"threshold": 8.0,
		"patterns": {
			"斗殴": 11,
			"打架": 11,
			"被人打": 10,
			"殴打": 10,
			"刀伤": 10,
			"砍伤": 10,
			"枪伤": 12,
		},
	},
	{
		"label": "理化中毒",
		"priority": 3.5,
		"threshold": 8.0,
		"patterns": {
			"一氧化碳": 12,
			"煤气中毒": 12,
			"有机磷": 12,
			"农药中毒": 11,
			"药物中毒": 11,
			"药物过量": 11,
			"过量服药": 11,
			"安眠药": 9,
			"吸毒": 10,
			"毒品": 10,
			"食物中毒": 10,
			"酒精中毒": 11,
			"急性酒精中毒": 12,
			"醉酒": 9,
		},
	},
	{
		"label": "精神病",
		"priority": 3.0,
		"threshold": 8.0,
		"patterns": {
			"精神异常": 11,
			"精神分裂": 12,
			"精神病": 10,
			"躁狂": 9,
			"幻觉": 9,
			"妄想": 9,
			"情绪失控": 8,
			"自杀": 9,
			"自伤": 9,
			"割腕": 10,
		},
	},
	{
		"label": "神经系统疾病-脑卒中",
		"priority": 3.0,
		"threshold": 8.0,
		"patterns": {
			"脑卒中": 12,
			"中风": 12,
			"偏瘫": 10,
			"失语": 10,
			"口角歪": 10,
			"嘴歪": 10,
			"脑血管意外": 11,
		},
	},
	{
		"label": "心血管系统疾病-胸痛",
		"priority": 2.5,
		"threshold": 8.0,
		"patterns": {
			"心肌梗死": 12,
			"心梗": 12,
			"心绞痛": 10,
			"急性冠脉": 10,
			"胸痛查因": 9,
			"胸痛待查": 9,
		},
	},
	{
		"label": "呼吸系统疾病",
		"priority": 2.0,
		"threshold": 8.0,
		"patterns": {
			"哮喘": 10,
			"肺炎": 9,
			"窒息": 10,
			"气喘": 8,
			"喘息": 8,
		},
	},
	{
		"label": "泌尿系统疾病",
		"priority": 2.0,
		"threshold": 8.0,
		"patterns": {
			"尿潴留": 10,
			"肾绞痛": 10,
			"血尿": 8,
			"尿痛": 8,
		},
	},
	{
		"label": "内分泌系统疾病",
		"priority": 2.0,
		"threshold": 8.0,
		"patterns": {
			"低血糖": 12,
			"高血糖": 10,
			"糖尿病酮症": 12,
		},
	},
	{
		"label": "妇产科",
		"priority": 2.0,
		"threshold": 8.0,
		"patterns": {
			"临产": 12,
			"分娩": 10,
			"宫缩": 9,
		},
	},
	{
		"label": "儿科",
		"priority": 1.5,
		"threshold": 8.0,
		"patterns": {
			"高热惊厥": 12,
			"小儿惊厥": 11,
		},
	},
]


def deterministic_keyword_predict(text: str, max_reason: int = 6):
	if text is None or not str(text).strip():
		return None, None
	s = str(text)
	scored = []
	for rule in DETERMINISTIC_DX_RULES:
		hits = [(pat, float(w)) for pat, w in rule["patterns"].items() if pat in s]
		if not hits:
			continue
		score = sum(w for _, w in hits) + float(rule.get("priority", 0.0))
		score += max(len(pat) for pat, _ in hits) / 10.0
		scored.append((score, float(rule.get("priority", 0.0)), rule, hits))
	if not scored:
		return None, None
	scored.sort(key=lambda z: (z[0], z[1]), reverse=True)
	best_score, _, best_rule, best_hits = scored[0]
	second_score = scored[1][0] if len(scored) > 1 else -np.inf
	threshold = float(best_rule.get("threshold", 8.0))
	# Ambiguous near-ties fall through to the learned field-aware layer.
	if best_score < threshold or (np.isfinite(second_score) and best_score - second_score < 1.0):
		return None, None
	best_hits = sorted(best_hits, key=lambda x: x[1], reverse=True)
	reason = ",".join(p for p, _ in best_hits[:max_reason])
	return best_rule["label"], f"RuleV4:{reason};score={best_score:.1f}"


def learn_keyword_model(df: pd.DataFrame, topk: int = 140, min_support: int = 2, alpha: float = 0.5):
	"""Learn transparent field-value weights using smoothed class-vs-rest log odds."""
	if LABEL_COL not in df.columns:
		raise ValueError(f"training data missing label column: {LABEL_COL}")
	labels = df[LABEL_COL].astype(str)
	label_counts = labels.value_counts().to_dict()
	N = len(df)
	feat_global = Counter()
	feat_by_label = defaultdict(Counter)
	cols = [c for c in KEYWORD_FIELDS if c in df.columns]
	for row, lab in zip(df[cols].itertuples(index=False, name=None), labels):
		values = dict(zip(cols, row))
		feats = keyword_features_from_values(values)
		feat_global.update(feats)
		feat_by_label[str(lab)].update(feats)

	weights = {}
	for lab, n_lab in label_counts.items():
		candidates = {}
		for feat, n11 in feat_by_label[lab].items():
			fg = feat_global[feat]
			if fg < min_support:
				continue
			n10 = n_lab - n11
			n01 = fg - n11
			n00 = (N - n_lab) - n01
			# Smoothed log odds of feature presence in class vs all other classes.
			log_odds = math.log((n11 + alpha) / (n10 + alpha)) - math.log((n01 + alpha) / (n00 + alpha))
			if log_odds <= 0.15:
				continue
			support_boost = min(2.0, 0.75 + math.log1p(n11) / 3.0)
			candidates[feat] = float(log_odds * support_boost)
		top = sorted(candidates.items(), key=lambda x: x[1], reverse=True)[:topk]
		weights[lab] = {k: round(v, 6) for k, v in top}
	return {
		"version": KEYWORD_MODEL_VERSION,
		"fields": cols,
		"label_counts": {k: int(v) for k, v in label_counts.items()},
		"weights": weights,
	}


def keyword_predict_values(values: dict, model=None, max_reason: int = 6):
	text = _record_text(values)
	lab_rule, reason_rule = deterministic_keyword_predict(text, max_reason=max_reason)
	if lab_rule is not None:
		return lab_rule, reason_rule
	if not model or "weights" not in model:
		return "其他-其他症状", "NoKeywordModel"
	feats = keyword_features_from_values(values)
	if not feats:
		return "其他-其他症状", "EmptyKeywordFields"
	best_lab, best_score, best_hits = "其他-其他症状", 0.0, []
	for lab, tok_w in model["weights"].items():
		hits = [(feat, float(tok_w[feat])) for feat in feats if feat in tok_w]
		if not hits:
			continue
		hits = sorted(hits, key=lambda x: (-x[1], x[0]))
		score = sum(w for _, w in hits[:4])
		if score > best_score:
			best_lab, best_score, best_hits = lab, score, hits
	if best_score <= 0:
		return "其他-其他症状", "NoMatch"
	reason = ",".join(feat for feat, _ in best_hits[:max_reason])
	return best_lab, f"FieldKW:{reason};score={best_score:.2f}"


def keyword_predict_df(df: pd.DataFrame, model=None):
	cols = [c for c in set(DX_TEXT_COLS + KEYWORD_FIELDS) if c in df.columns]
	out_lab, out_reason = [], []
	for row in df[cols].itertuples(index=False, name=None):
		values = dict(zip(cols, row))
		lab, reason = keyword_predict_values(values, model=model)
		out_lab.append(lab)
		out_reason.append(reason)
	return out_lab, out_reason


def _prepare_chunk(frame, keyword_model):
    kw, reasons = keyword_predict_df(frame, keyword_model)
    return build_texts_from_df(frame), kw, reasons


def prepare_dx_rows(frame, keyword_model, cores):
    # loky starts clean CPU processes, without inheriting the model's CUDA context.
    workers = min(cores, max(1, math.ceil(len(frame) / 8192)))
    if workers == 1:
        return _prepare_chunk(frame, keyword_model)
    with joblib.parallel_config(backend="loky", inner_max_num_threads=1):
        chunks = joblib.Parallel(n_jobs=workers, pre_dispatch=workers)(
            joblib.delayed(_prepare_chunk)(frame.iloc[i:i + 8192], keyword_model)
            for i in range(0, len(frame), 8192))
    return tuple([item for chunk in chunks for item in chunk[col]] for col in range(3))
