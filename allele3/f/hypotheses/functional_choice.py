"""Test AF-ranked alternative identities against context-matched nucleotide opportunities.

Read one cohort/population's streamed allele_geometry.tsv.gz from alt_impact_similarity.
Use --gtf for an orthogonal exact amino-acid endpoint in MANE Select coding codons.
"""
import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
import gzip
from itertools import groupby
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

from coding_concordance import BASES, COMP, CodingIndex
from shared import CHRS, jackknife, reference, stage, write

SCALES = ("RAW", "PHRED", "SPLICE")
AF_EDGES = (1e-4, .001, .01, .05, .20, .50, .80, .95)
METRICS = ("mean_selected_score", "selected_minus_alternative",
           "excess_selected_score_over_context_null")
RESULT_COLUMNS = ("design", "readout", "metric", "estimate", "ci_low", "ci_high",
                  "sites", "chromosomes", "deletions_with_estimates")
DESIGNS = {
    "two_observed_ALT": "Second positive ALT versus the remaining unreported/zero candidate, holding the highest-AF ALT fixed.",
    "three_observed_ALT": "Lowest-AF ALT versus middle-AF ALT, holding the highest-AF ALT fixed. This is an AF ordering comparison among occupied alternatives."
}


def rank_candidates(row):
    """Return the anchor, primary candidate and rival, independently of score coverage."""
    n = int(row["n_observed_alt"])
    if n not in (2,3) or int(row["n_ranked_alt"])!=n or int(row["n_qualified_alt"])!=n:
        return "incomplete_AF_or_count_eligibility", None
    alts = row["ranked_alts"].split(",")
    freqs = [float(v) for v in row["ranked_afs"].split(",")]
    if (len(alts)!=n or len(freqs)!=n or len(set(alts+[row["ref"]]))!=n+1
            or set(alts+[row["ref"]])-set(BASES) or not all(0<v<=1 for v in freqs)
            or freqs!=sorted(freqs,reverse=True)):
        raise ValueError("Invalid ranked positive ALT identities/frequencies")
    if len(set(freqs))<n:
        return "AF_tie", None
    if n==2:
        rival = (set(BASES)-set(alts+[row["ref"]])).pop()
        if row["unreported_alt"]!=rival:
            raise ValueError("Invalid unreported nucleotide")
        if row["unreported_evidence"] not in ("not_reported","reported_zero"):
            return "uncertain_rival", None
        return "eligible", ("two_observed_ALT",alts[0],alts[1],rival,freqs[0])
    return "eligible", ("three_observed_ALT",alts[0],alts[2],alts[1],freqs[0])


def canonical(context, ref, anchor, selected, rival, af):
    """Orient candidates by the canonicalized nucleotide alphabet before fitting."""
    if ref in "AG":
        context = context.translate(COMP)[::-1]
        anchor, selected, rival = (b.translate(COMP) for b in (anchor,selected,rival))
    return (context,anchor,bisect_right(AF_EDGES,af)), selected<rival


def add(cells, readout, design, cell, chrom, first, observed, other):
    # Per-chromosome sufficient statistics for both score assignments and the
    # selected orientation. No site-level array or genome-sized table is kept.
    by_chrom = cells[(readout,design)].setdefault(cell,{})
    sums = by_chrom.setdefault(chrom,[0,0,0.,0.,0.])
    sums[0] += 1
    sums[1] += int(first)
    sums[2] += observed if first else other
    sums[3] += other if first else observed
    sums[4] += observed


def scalar_scores(row, ref, anchor, selected, rival):
    alts = row["prediction_alts"].split(",")
    vals = row["prediction_scores"].split(",")
    if set(alts)!=set(BASES)-{ref} or len(alts)!=3 or len(vals)!=3:
        raise ValueError("Expected all three correctly identified candidate scores")
    if any(v in {"NA",".","nan",""} for v in vals):
        return None
    scores = dict(zip(alts,map(float,vals),strict=True))
    if not all(math.isfinite(v) for v in scores.values()):
        raise ValueError("Non-finite score")
    span = max(scores.values())-min(scores.values())
    if span==0:
        return (0.,0.)
    return tuple(-abs(scores[b]-scores[anchor])/span for b in (selected,rival))


def summarize(array):
    """Estimate nucleotide-choice probability outside the focal chromosome, by stratum."""
    n, chosen_first, first_score, second_score, observed = np.moveaxis(array,2,0)
    total = n.sum()
    estimates = np.full(3,np.nan); counts = [int(total),int(total),0]
    chroms = int(np.any(n>0,axis=0).sum())
    blocks = [chroms,chroms,0]
    if not total:
        return estimates,counts,blocks
    estimates[0] = observed.sum()/total
    estimates[1] = (2*observed-first_score-second_score).sum()/total
    other_n = n.sum(axis=1,keepdims=True)-n
    other_first = chosen_first.sum(axis=1,keepdims=True)-chosen_first
    overlap = (n>0)&(other_first>0)&(other_first<other_n)
    counts[2] = int(n[overlap].sum())
    blocks[2] = int(np.any(overlap,axis=0).sum())
    if counts[2]:
        prob = other_first[overlap]/other_n[overlap]
        residual = observed[overlap]-prob*first_score[overlap]-(1-prob)*second_score[overlap]
        estimates[2] = residual.sum()/counts[2]
    return estimates, counts, blocks


def estimates(cells):
    rows = []
    for (readout,design),entries in sorted(cells.items()):
        chroms = sorted({c for e in entries.values() for c in e},key=CHRS.index)
        ids = {c:i for i,c in enumerate(chroms)}
        array = np.zeros((len(entries),len(chroms),5))
        for i,entry in enumerate(entries.values()):
            for chrom,sums in entry.items():
                array[i,ids[chrom]] = sums
        points,counts,blocks = summarize(array)
        left = [summarize(np.delete(array,k,axis=1))[0] for k in range(len(chroms))]
        for j,metric in enumerate(METRICS):
            deletions = [r[j] for r in left]
            # Every chromosome contributing any records participates in the
            # nuisance refit, including chromosomes that only establish support.
            lo,hi = jackknife(points[j],deletions) if blocks[j]>=3 else (np.nan,np.nan)
            rows.append([design,readout,metric,points[j],lo,hi,counts[j],blocks[j],
                         sum(np.isfinite(deletions))])
    return pd.DataFrame(rows,columns=RESULT_COLUMNS)


def analyze(path, fasta, coding=None):
    cells = defaultdict(dict)
    coverage = Counter()
    population = None
    previous = (-1,0)
    opener = gzip.open if str(path).endswith((".gz",".bgz")) else open
    with opener(path,"rt") as handle:
        reader = csv.DictReader(handle,delimiter="\t")
        for (chrom,pos),group in groupby(reader,key=lambda r:(r["chrom"],int(r["pos"]))):
            if chrom not in CHRS:
                continue
            key = (CHRS.index(chrom),pos)
            if key<=previous:
                raise ValueError("Input must be a sorted, unique-position geometry stream")
            previous=key
            rows = list(group)
            if len(rows)!=3 or {r["scale"] for r in rows}!=set(SCALES):
                raise ValueError(f"Expected one row per geometry scale at {chrom}:{pos}")
            row = rows[0]
            ref = row["ref"]
            for r in rows[1:]:
                if any(r[f]!=row[f] for f in ("population","ref","ranked_alts","ranked_afs",
                        "n_observed_alt","n_qualified_alt","n_ranked_alt","unreported_alt","unreported_evidence")):
                    raise ValueError(f"Inconsistent geometry across scales at {chrom}:{pos}")
            if population is None:
                population=row["population"]
            if row["population"]!=population:
                raise ValueError("Supply a single cohort/population per run")
            reason, candidate = rank_candidates(row)
            coverage["all","site",reason] += 1
            if candidate is None:
                continue
            design,anchor,selected,rival,af = candidate
            context = fasta.context(chrom,pos)
            if context[1]!=ref:
                raise ValueError(f"FASTA REF mismatch at {chrom}:{pos}")
            if set(context)-set(BASES):
                coverage[design,"site","ambiguous_context"] += 1
                continue
            cell, first = canonical(context,ref,anchor,selected,rival,af)
            for r in rows:
                scale = r["scale"]
                values = scalar_scores(r,ref,anchor,selected,rival)
                if values is None:
                    coverage[design,scale,"missing_score"] += 1
                    continue
                coverage[design,scale,"included"] += 1
                add(cells,scale,design,cell,chrom,first,*values)
            if coding is not None:
                reason, aa = coding.consequences(chrom,pos,ref)
                if aa is not None and aa[ref]==aa[anchor]:
                    reason = "same_reference_and_anchor_amino_acid"
                if reason=="complete":
                    def preference(base):
                        return int(aa[base]==aa[anchor])-int(aa[base]==aa[ref])
                    observed, other = preference(selected), preference(rival)
                    label = {1:"anchor_aa", -1:"reference_aa", 0:"neither_aa"}
                    for role,value in (("selected",observed),("alternative",other)):
                        coverage[design,"MANE_amino_acid",role+"_matches_"+label[value]] += 1
                    add(cells,"MANE_amino_acid",design,cell,chrom,first,observed,other)
                coverage[design,"MANE_amino_acid",reason] += 1
    return estimates(cells),coverage,population


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("geometry","fasta","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--gtf",type=Path,help="Optional GRCh38 GENCODE GTF with MANE_Select tags")
    a = p.parse_args()
    with reference(a.fasta) as fa:
        results,counts,pop = analyze(a.geometry,fa,CodingIndex(a.gtf,fa) if a.gtf else None)
    if not counts:
        raise ValueError("No input autosomal geometry sites")
    meta = dict(genome_build="GRCh38", population=pop, geometry=str(a.geometry.resolve()),
        fasta=str(a.fasta.resolve()), MANE_GTF=str(a.gtf.resolve()) if a.gtf else None,
        designs=DESIGNS, levels="Non-reference alternatives ranked by AF, with complete positive ranks and no ties; reference occupancy may be unknown.",
        ascertainment="Restricted to sites represented in the matched Atlas geometry store, including for the coding endpoint. This input does not establish observed reference occupancy or identify mutational chronology.",
        scalar_score="Negative absolute difference from the leading ALT divided by the range of all three scores. A higher score denotes closer scalar magnitudes. Equal-score triads contribute zeros.",
        amino_acid="One for the anchor amino acid, minus one for the reference amino acid, zero for neither. Only a uniquely mapped complete-phase MANE Select CDS with different anchor and reference amino acids and four sense codons is eligible.",
        opportunity="Predict choice of alphabetically first canonical candidate using other chromosomes within the same reverse-complement-collapsed trinucleotide, anchor identity and leading ALT AF band. Require both choices outside the focal chromosome. This empirical comparison retains ascertainment and addresses only measured variation.",
        readouts="RAW and PHRED describe the same AVI model. SPLICE describes one predicted effect magnitude. MANE exact amino-acid identity is a separate coding endpoint. The confidence intervals are pointwise.",
        anchor_af_cutpoints=AF_EDGES,uncertainty="Two-sided t-based delete-one-autosome jackknife with complete probability and support refit at each deletion; no interval below three contributing chromosomes.",
        means="Mean selected score and selected-minus-alternative include all score-complete sites. Context-null excess uses only supported sites. Positive differences favor the selected candidate. Stop-gain and splice effects are outside the coding endpoint.")
    with stage(a.out) as out:
        write(results,out/"estimates.tsv")
        write(pd.DataFrame([(*k,v) for k,v in sorted(counts.items())],
                columns=["design","readout","status","sites"]),out/"coverage.tsv")
        (out/"settings.json").write_text(json.dumps(meta,indent=2)+"\n")


if __name__=="__main__":
    main()
