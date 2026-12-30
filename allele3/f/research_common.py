#!/usr/bin/env python3
"""Small shared utilities for the GRCh38 scan and enrichment workflows."""
from __future__ import annotations

# Research common
import bisect, csv, gzip, hashlib, html, json, math, os, tempfile
from collections import defaultdict
from pathlib import Path


def open_text(path, mode='rt'):
    return gzip.open(path, mode, encoding='utf-8', newline='') if str(path).endswith(('.gz','.bgz')) else open(path, mode.replace('t',''), encoding='utf-8', newline='')


def chrom_name(value):
    value=str(value).removeprefix('chr')
    return 'chr'+('M' if value in ('M','MT') else value)


def chrom_key(value):
    c=chrom_name(value)[3:]
    return (int(c), '') if c.isdigit() else ({'X':23,'Y':24,'M':25}.get(c,99),c)


def chromosomes(value):
    from product_paths import labels
    return sorted([chrom_name(x) for x in labels(value)], key=chrom_key)


def number(value):
    if value in (None,'','.','NA','nan','None'): return None
    try: n=float(value)
    except (TypeError,ValueError): return None
    return n if math.isfinite(n) else None


def fmt(value):
    if value is None: return 'NA'
    if isinstance(value,float): return format(value,'.9g') if math.isfinite(value) else 'NA'
    return str(value)


def atomic_json(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    fd,temp=tempfile.mkstemp(prefix=path.name+'.',suffix='.partial',dir=path.parent)
    try:
        with os.fdopen(fd,'w') as f: json.dump(value,f,indent=2,allow_nan=False);f.write('\n')
        os.replace(temp,path)
    finally:
        if os.path.exists(temp):os.unlink(temp)


def identity(path):
    p=Path(path).resolve();s=p.stat()
    return dict(path=str(p),size=s.st_size,mtime_ns=s.st_mtime_ns)


def write_tsv(path,fields,rows):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with open_text(path,'wt') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(fields)
        for row in rows:
            w.writerow([fmt(row.get(k)) for k in fields] if isinstance(row,dict) else [fmt(x) for x in row])


def bh(values):
    finite=sorted((p,i) for i,p in enumerate(values) if p is not None and math.isfinite(p))
    result=[None]*len(values);m=len(finite);best=1.
    for rank in range(m,0,-1):
        p,i=finite[rank-1];best=min(best,p*m/rank);result[i]=best
    return result


def stable_hash(*parts):
    return int.from_bytes(hashlib.blake2b('|'.join(map(str,parts)).encode(),digest_size=8).digest(),'big')


class Intervals:
    """Merged BED0 intervals indexed independently by chromosome and label."""
    def __init__(self,rows=()):
        raw=defaultdict(list)
        for chrom,start,end,label in rows:
            start,end=int(start),int(end)
            if start<0 or end<=start:raise ValueError('Invalid BED0 interval')
            raw[(chrom_name(chrom),str(label))].append((start,end))
        self.data={};self.by_chrom=defaultdict(list)
        for (c,label),items in raw.items():
            merged=[]
            for a,b in sorted(items):
                if merged and a<=merged[-1][1]:merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
                else:merged.append((a,b))
            self.data[(c,label)]=([a for a,b in merged],[b for a,b in merged])
            self.by_chrom[c].append(label)
    def labels(self,chrom,pos0):
        c=chrom_name(chrom);answer=[]
        for label in self.by_chrom.get(c,[]):
            starts,ends=self.data[(c,label)];i=bisect.bisect_right(starts,pos0)-1
            if i>=0 and pos0<ends[i]:answer.append(label)
        return answer
    def rows(self):
        for (c,label),(starts,ends) in sorted(self.data.items(),key=lambda x:(chrom_key(x[0][0]),x[0][1])):
            for a,b in zip(starts,ends):yield c,a,b,label


def bed_rows(path,label=None,family=False):
    header=None
    with open_text(path) as f:
        for line in f:
            if not line.strip() or line.startswith(('track','browser')):continue
            if line.startswith('#'):
                parts=line.lstrip('#').rstrip('\n').split('\t')
                if parts[0].lower() in ('chrom','chromosome'):header=parts
                continue
            a=line.rstrip('\n').split('\t')
            if a[0].lower() in ('chrom','chromosome'):header=a;continue
            if len(a)<3:raise ValueError('BED needs chrom,start0,end0: '+str(path))
            name=label or (a[3] if len(a)>3 else Path(path).stem)
            if family:
                if header and 'family' in header:name=a[header.index('family')]
                elif len(a)>=10 and a[3] in ('erv_core','erv_related','ltr_other','non_ltr'):name=a[4]
                else:name=name.split('|')[0]
            yield a[0],int(a[1]),int(a[2]),name


def html_report(path,title,sections):
    content=['<!doctype html><meta charset="utf-8"><title>'+html.escape(title)+'</title>',
      '<style>body{font:16px system-ui;max-width:1200px;margin:40px auto;padding:0 24px;color:#173244}h1,h2{color:#123f53}table{border-collapse:collapse;width:100%;font-size:14px}th,td{padding:8px;border-bottom:1px solid #ddd;text-align:left}th{background:#edf5f5}img{max-width:100%}.note{background:#eef5f6;padding:16px}code{background:#eee;padding:2px}</style>', '<h1>'+html.escape(title)+'</h1>']
    for heading,body in sections:content+=['<h2>'+html.escape(heading)+'</h2>',body]
    Path(path).parent.mkdir(parents=True,exist_ok=True);Path(path).write_text('\n'.join(content))


def html_table(rows,fields,limit=100):
    return '<table><tr>'+''.join('<th>'+html.escape(k)+'</th>' for k in fields)+'</tr>'+''.join('<tr>'+''.join('<td>'+html.escape(fmt(r.get(k)))+'</td>' for k in fields)+'</tr>' for r in rows[:limit])+'</table>'


# Within-site geometry of three reference-relative scalar AVI predictions.
import itertools

BASES = frozenset("ACGT")
SCALES = ("RAW", "PHRED", "SPLICE")
PERMUTATION_INTERPRETATION = "descriptive_rank_exchangeability_not_site_discovery"
GEOMETRY_FIELDS = [
    "chrom", "pos", "ref", "population", "scale", "geometry_status",
    "count_mode", "n_observed_alt", "n_qualified_alt", "n_ranked_alt",
    "ranked_alts", "ranked_afs", "ranked_scores", "prediction_alts",
    "prediction_scores", "score_range", "distance_top_middle",
    "distance_top_least", "distance_middle_least", "weak_pair_distance_rank",
    "normalized_weak_pair_contrast", "normalized_least_alt_contrast",
    "weak_pair_permutation_p", "least_alt_permutation_p", "permutation_assignments",
    "permutation_interpretation", "unreported_alt", "unreported_evidence",
    "normalized_observed_unreported_contrast",
]


def finite(value):
    if value is None:
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def packed(values):
    return ",".join("NA" if value is None else format(value, ".12g") if isinstance(value, (float, int)) else str(value) for value in values)


def le(left, right):
    return left <= right or math.isclose(left, right, rel_tol=1e-12, abs_tol=1e-14)


def three_scores(values):
    """Return distances and two contrasts; caller requires a positive range."""
    top, middle, least = values
    span = max(values) - min(values)
    d12, d13, d23 = abs(top-middle), abs(top-least), abs(middle-least)
    weak = (d23-(d12+d13)/2) / span
    least_contrast = (d23-d13) / span
    distances = (d12/span, d13/span, d23/span)
    selected = d23/span
    lower = sum(d < selected and not math.isclose(d, selected, rel_tol=1e-12, abs_tol=1e-14) for d in distances)
    equal = sum(math.isclose(d, selected, rel_tol=1e-12, abs_tol=1e-14) for d in distances)
    return d12, d13, d23, weak, least_contrast, lower+(equal+1)/2


def analyze_site(row, predicted, qualified_indices):
    """Return ``(geometry_rows, contrasts)`` for one exact matched SNV site.

    ``predicted`` maps ALT base -> {"RAW": score, "PHRED": score}; REF has no
    scalar score. ``qualified_indices`` is the main analysis's threshold-qualified
    ALT index list. Each contrast has the existing site's numerator/denominator
    shape, so callers can reuse their genomic-block bootstrap and FDR family.

    Six score-to-rank permutations are descriptive exchangeability diagnostics.
    Mutation classes and ascertainment can break that exchangeability; these
    values are not per-site discoveries or a mutation/selection null model.
    """
    ref = row["ref"]
    alts = row["alts"]
    if ref not in BASES or len(alts) != len(set(alts)) or any(b not in BASES-{ref} for b in alts):
        raise ValueError("Allele geometry requires distinct non-REF A/C/G/T bases")
    if any(b not in BASES-{ref} for b in predicted):
        raise ValueError("AVI geometry cannot assign a prediction to REF or a non-SNV ALT")
    indices = list(qualified_indices)
    if len(indices) != len(set(indices)) or any(i < 0 or i >= len(alts) for i in indices):
        raise ValueError("Invalid qualified ALT indices")
    afs = [finite(x) for x in row["alt_afs"]]
    source = row["alt_afs"] if row["count_mode"] == "AF_only" else row["alt_acs"]
    evidence = [finite(x) for x in source]
    observed = {i for i, value in enumerate(evidence) if value is not None and value > 0}
    qualified = [i for i in indices if i in observed]
    ranked = sorted((i for i in qualified if afs[i] is not None and afs[i] > 0), key=lambda i: (-afs[i], alts[i]))
    ties = len({afs[i] for i in ranked}) != len(ranked)
    possible = sorted(BASES-{ref})
    unreported = [b for b in possible if b not in {alts[i] for i in observed}]
    third_base = unreported[0] if len(observed) == 2 and len(unreported) == 1 else None
    third_evidence = None
    if third_base is not None:
        if third_base not in alts:
            third_evidence = "not_reported"
        else:
            value = evidence[alts.index(third_base)]
            third_evidence = "reported_missing" if value is None else "reported_zero" if value == 0 else "invalid_evidence"
    output, contrasts = [], []
    for scale in SCALES:
        scores = {b: finite(predicted.get(b, {}).get(scale)) for b in possible}
        complete = all(scores[b] is not None for b in possible)
        span = max(scores.values())-min(scores.values()) if complete else None
        result = dict.fromkeys(GEOMETRY_FIELDS)
        result.update(chrom=row["chrom"], pos=row["pos"], ref=ref, population=row.get("population", "ALL"),
            scale=scale, count_mode=row["count_mode"], n_observed_alt=len(observed), n_qualified_alt=len(qualified),
            n_ranked_alt=len(ranked), ranked_alts=packed([alts[i] for i in ranked]), ranked_afs=packed([afs[i] for i in ranked]),
            ranked_scores=packed([scores[alts[i]] for i in ranked]), prediction_alts=packed(possible),
            prediction_scores=packed([scores[b] for b in possible]), score_range=span,
            unreported_alt=third_base, unreported_evidence=third_evidence,
            permutation_assignments=0, permutation_interpretation=PERMUTATION_INTERPRETATION)
        if not complete:
            result["geometry_status"] = "incomplete_three_ALT_predictions"
        elif span == 0:
            result["geometry_status"] = "equal_three_ALT_predictions"
        elif len(ranked) < 2:
            result["geometry_status"] = "insufficient_qualified_positive_AF"
        elif ties:
            result["geometry_status"] = "AF_rank_tie"
        elif len(observed) == len(qualified) == len(ranked) == 3:
            result["geometry_status"] = "three_observed_ranked_ALTs"
            values = [scores[alts[i]] for i in ranked]
            d12,d13,d23,weak,least,pair_rank = three_scores(values)
            permutations = [three_scores(permutation) for permutation in itertools.permutations(values)]
            # Keep all six assignments even when score values tie. Every mapping
            # of the three nucleotide identities is a separate rank assignment.
            result.update(distance_top_middle=d12, distance_top_least=d13, distance_middle_least=d23,
                weak_pair_distance_rank=pair_rank, normalized_weak_pair_contrast=weak,
                normalized_least_alt_contrast=least,
                weak_pair_permutation_p=sum(le(item[3],weak) for item in permutations)/6,
                least_alt_permutation_p=sum(le(item[4],least) for item in permutations)/6,
                permutation_assignments=6)
            for metric,value in [("normalized_weak_pair_distance_minus_other_pairs",weak),
                                 ("normalized_least_ALT_distance_to_middle_minus_top",least)]:
                contrasts.append(dict(scale=scale, metric=metric, numerator=value, denominator=1.))
        elif len(observed) == len(qualified) == len(ranked) == 2 and third_base is not None:
            result["geometry_status"] = "two_observed_ranked_ALTs"
            top, extra = [scores[alts[i]] for i in ranked]
            contrast = (abs(extra-top)-abs(scores[third_base]-top))/span
            result["normalized_observed_unreported_contrast"] = contrast
            contrasts.append(dict(scale=scale, metric="normalized_extra_ALT_distance_to_top_minus_unreported",
                numerator=contrast, denominator=1.))
        else:
            result["geometry_status"] = "observed_ALT_below_threshold_or_missing_AF"
        output.append(result)
    return output, contrasts
