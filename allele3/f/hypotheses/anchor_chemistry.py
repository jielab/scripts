"""Classify detected extra nucleotides at frozen cross-catalog transversion anchors."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from shared import CHRS, POPS, jackknife, stage, targets, write


PURINES = frozenset("AG")
COMP = str.maketrans("ACGT","TGCA")


def summarize(panel, pop):
    panel = panel.copy()
    # Probability sampling was within chromosome in the full clean-positive
    # frame, before selecting the transversion subset for this diagnostic.
    panel["weight"] = panel.eligible_on_chrom / panel.sampled_on_chrom
    panel["transversion"] = panel.ref.isin(PURINES) != panel.anchor.isin(PURINES)
    panel["anchor_class"] = panel.extra.isin(PURINES) == panel.anchor.isin(PURINES)
    panel["ref_class"] = panel.extra.isin(PURINES) == panel.ref.isin(PURINES)
    versus = panel[panel.transversion].copy()
    if not (versus.anchor_class ^ versus.ref_class).all():
        raise ValueError("Detected extra nucleotide must match exactly one chemical class")
    # Pyrimidine-orient the reference for four complementary transversion pairs.
    def orient(row):
        pair = row.ref + row.anchor
        return pair.translate(COMP) if row.ref in PURINES else pair
    versus["change"] = [orient(r) for r in versus.itertuples()]
    total_eligible = int(panel.groupby("chrom").eligible_on_chrom.first().sum())
    coverage = dict(population=pop,eligible_clean_targets=total_eligible, sampled_clean_targets=len(panel),
                    sampled_transition_anchors=int((~panel.transversion).sum()),
                    sampled_transversion_anchors=len(versus),
                    weighted_transversion_anchors=versus.weight.sum())
    results = []
    present_chroms = [c for c in CHRS if c in set(panel.chrom)]
    for label in ("all_transversions","CA","CG","TA","TG"):
        subset = versus if label=="all_transversions" else versus[versus.change==label]
        counts = pd.DataFrame(dict(n=subset.weight,yes=subset.weight*subset.anchor_class,
                                   chrom=subset.chrom)).groupby("chrom")[["n","yes"]].sum()
        by_chrom = counts.reindex(present_chroms,fill_value=0)
        denom, num = by_chrom.sum()
        point = num/denom if denom else np.nan
        remove = np.divide(num-by_chrom.yes,denom-by_chrom.n,
                           out=np.full(len(by_chrom), np.nan),
                           where=(denom-by_chrom.n).to_numpy()>0)
        lo,hi = jackknife(point,remove) if len(counts)>=3 else (np.nan,np.nan)
        results.append(dict(population=pop,anchor_change=label,sites=len(subset),
                            share_anchor_class_sites=int(subset.anchor_class.sum()),
                            share_ref_class_sites=int(subset.ref_class.sum()),
                            weighted_sites=denom,share_anchor_class=point,ci_low=lo,ci_high=hi,
                            share_ref_class=1-point,ref_ci_low=1-hi,ref_ci_high=1-lo,
                            chromosomes_with_sites=len(counts)))
    return results,coverage


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cross-root",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    results,coverage=[],[]
    for pop in POPS:
        rs,counts=summarize(targets(args.cross_root,pop),pop)
        results.extend(rs)
        coverage.append(counts)
    with stage(args.out) as out:
        write(pd.DataFrame(results),out/"class_affinity.tsv")
        write(pd.DataFrame(coverage),out/"coverage.tsv")
        meta=dict(
            input={p:str((args.cross_root/p/"profile_targets.tsv").resolve()) for p in POPS},
            eligibility="Step-5 masked GRCh38 clean positives: a gnomAD-discovered REF/anchor pair confirmed in All of Us, one additional ALT above the peer threshold and no other reported positive ALT. Among sampled clean positives, retain transversion REF/anchor pairs.",
            class_definition="A and G are purines; C and T are pyrimidines. At a transversion anchor, the detected extra and its unreported rival necessarily split between the two classes. At a transition anchor neither can distinguish the reference class from the anchor class.",
            weight="Eligible clean targets divided by sampled targets within each chromosome, before the transversion restriction.",
            effect="Estimated fraction of the detected extras in the same class as the anchor (and its complement for REF); a descriptive chemical identity contrast. No equal-probability mutation null is assumed and no test versus one-half is performed.",
            uncertainty="Pointwise two-sided t-based delete-one-autosome jackknife of the weighted ratio. The two populations are overlapping analyses.",
            ordering="The frozen anchor is the only qualifying discovery ALT. All bases are reported in GRCh38 orientation and no ancestral state or mutation direction is inferred.",
        )
        (out/"settings.json").write_text(json.dumps(meta,indent=2)+"\n")


if __name__=="__main__":
    main()
