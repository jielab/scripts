"""Censoring weights and family-weighted concordance for YY."""
import numpy as np

class CensoringKM:
	"""Training-only reverse KM; fail explicitly when censoring positivity fails."""

	def fit(self, time, event, horizon: float, minimum: float):
		t, e = np.asarray(time, float), np.asarray(event, int)
		self.horizon, self.minimum = horizon, minimum
		self.times, inverse, totals = np.unique(t, return_inverse=True, return_counts=True)
		censored = np.bincount(inverse, weights=(e == 0), minlength=len(totals))
		risk = np.cumsum(totals[::-1])[::-1]
		# Reverse KM: disease events leave the risk set before tied censoring.
		events = np.bincount(inverse, weights=(e == 1), minlength=len(totals))
		reverse_risk = risk - events
		hazard = np.divide(censored, reverse_risk, out=np.zeros_like(censored), where=reverse_risk > 0)
		self.survival = np.cumprod(1 - hazard)
		return self

	def at(self, time, left=False):
		pos = np.searchsorted(self.times, time, side="left" if left else "right") - 1
		return np.where(pos < 0, 1.0, self.survival[np.maximum(pos, 0)])

	def labels_weights(self, time, event):
		t, e = np.asarray(time, float), np.asarray(event, int)
		case = (e == 1) & (t <= self.horizon)
		control = t > self.horizon
		# A censoring exactly at horizon is conservatively not treated as a control.
		y = case.astype(int)
		w = np.zeros(len(t))
		gc = self.at(t[case], left=True)
		gh = float(self.at(np.array([self.horizon]))[0])
		if (len(gc) and np.min(gc) < self.minimum) or (control.any() and gh < self.minimum):
			raise ValueError("Insufficient training censoring support at the chosen horizon")
		w[case] = 1 / gc
		w[control] = 1 / gh
		return y, w

def _harrell_bootstrap_plan(time, event, score):
	"""Cache rank-tree sweeps for repeated family-weighted Harrell evaluation.

	Each distinct-score pair belongs to exactly one binary rank split. Within
	each split, cumulative lower-score weights count strictly later subjects.
	Risk ties are counted separately at half credit. No N-by-N pair matrix is
	built; storage is O(N log N), evaluation O(N log N), with NumPy sweeps.
	"""
	time, event, score = map(np.asarray, (time, event, score))
	order = np.argsort(-time, kind="stable")
	t, e = time[order], event[order]
	n = len(t)
	if not n:
		return lambda weight: (np.nan, 0.)
	rank = np.unique(score[order], return_inverse=True)[1]
	idx = np.arange(n)
	plans = []
	# Denominator, score ties, then each distinct-score binary split.
	groups = [(np.zeros(n, int), np.ones(n, bool), e == 1),
	          (rank, np.ones(n, bool), e == 1)]
	for bit in range(int(rank.max()).bit_length()):
		high = (rank & (1 << bit)) != 0
		groups.append((rank >> (bit + 1), ~high, (e == 1) & high))
	for group, supply, query in groups:
		ix = np.argsort(group, kind="stable")
		g, tt = group[ix], t[ix]
		new_group = np.r_[True, g[1:] != g[:-1]]
		new_time = new_group | np.r_[True, tt[1:] != tt[:-1]]
		group_start = np.maximum.accumulate(np.where(new_group, idx, 0))
		time_start = np.maximum.accumulate(np.where(new_time, idx, 0))
		plans.append((order[ix], supply[ix], query[ix], time_start, group_start))

	def evaluate(sample_weight):
		weight = np.asarray(sample_weight, float)
		if weight.shape != (n,) or not np.isfinite(weight).all() or np.any(weight < 0):
			raise ValueError("Invalid family multiplicities")
		counts = []
		for ix, supply, query, ts, gs in plans:
			w = weight[ix]
			prefix = np.r_[0., np.cumsum(w * supply)]
			counts.append(float(np.sum(w * query * (prefix[ts] - prefix[gs]))))
		den = counts[0]
		num = .5 * counts[1] + sum(counts[2:])
		return (num / den if den else np.nan), den
	return evaluate
