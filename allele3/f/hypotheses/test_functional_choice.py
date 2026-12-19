"""Targeted regression checks for the paired H2 analyses."""
from collections import defaultdict
import csv
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd

from anchor_chemistry import summarize as summarize_chemistry

from coding_concordance import CodingIndex, CODE, COMP
from functional_choice import add, analyze, canonical, estimates, rank_candidates, scalar_scores


class Fasta:
    def __init__(self, seq):
        self.seq=seq

    def _read(self, chrom, start, end):
        return self.seq[start:end]

    def context(self, chrom, pos):
        return self.seq[pos-2:pos+1]


class FunctionalChoice(unittest.TestCase):
    def test_context_canonicalization_and_ranked_assignments(self):
        self.assertEqual(canonical("ACG","C","T","G","A",.5),canonical("CGT","G","A","C","T",.5))
        base=dict(ref="A", ranked_alts="C,G", ranked_afs=".5,.1", n_observed_alt=2,
                  n_ranked_alt=2,n_qualified_alt=2,unreported_alt="T",unreported_evidence="not_reported")
        self.assertEqual(rank_candidates(base)[1][1:4],("C","G","T"))
        self.assertEqual(rank_candidates(dict(base,ranked_afs=".1,.1"))[0],"AF_tie")
        self.assertEqual(rank_candidates(dict(base,unreported_evidence="reported_missing"))[0],"uncertain_rival")
        three=dict(base,ranked_alts="C,G,T",ranked_afs=".5,.1,.01",n_observed_alt=3,n_ranked_alt=3,n_qualified_alt=3)
        self.assertEqual(rank_candidates(three)[1][1:4],("C","T","G"))
        self.assertEqual(scalar_scores(dict(prediction_alts="T,G,C",prediction_scores="2,10,0"),"A","C","T","G"),(-.2,-1.))
        self.assertEqual(scalar_scores(dict(prediction_alts="C,T,G",prediction_scores="2,2,2"),"A","C","T","G"),(0.,0.))

    def test_chemical_class_affinity(self):
        # Complementary C>A / G>T changes are pooled. A transition anchor
        # provides no information on which of the pair the extra resembles.
        frame=pd.DataFrame([
            ["chr1","C","A","G",1,1], ["chr2","G","T","C",1,1],
            ["chr3","C","A","T",2,1], ["chr4","A","G","C",1,1]],
            columns=["chrom","ref","anchor","extra","eligible_on_chrom","sampled_on_chrom"])
        rows,audit=summarize_chemistry(frame,"ALL")
        for row in rows[:2]:
            self.assertEqual(row["sites"],3)
            self.assertEqual(row["share_anchor_class_sites"],2)
            self.assertAlmostEqual(row["share_anchor_class"],.5)
        self.assertEqual(audit["sampled_transition_anchors"],1)

    def test_unadjusted_bias_removed_by_context_null(self):
        cells=defaultdict(dict)
        for c in ("chr1","chr2","chr3","chr4"):
            for selected in (True,True,True,False):
                add(cells,"RAW","two_observed_ALT",("ACT","G",1),c,selected,
                    0. if selected else -1.,-1. if selected else 0.)
        frame=estimates(cells).set_index("metric")
        self.assertEqual(frame.loc["selected_minus_alternative","estimate"],.5)
        value=frame.loc["excess_selected_score_over_context_null"]
        self.assertEqual((value.estimate,value.sites,value.ci_low,value.ci_high),(0.,16,0.,0.))
        cells=defaultdict(dict)
        for c in ("chr1","chr2","chr3"):
            add(cells,"RAW","two_observed_ALT",("ACT","G",1),c,True,0.,-1.)
        value=estimates(cells).set_index("metric").loc["excess_selected_score_over_context_null"]
        self.assertTrue(np.isnan(value.estimate))
        self.assertEqual(value.sites,0)

    def test_spliced_and_negative_strand_codons(self):
        self.assertEqual((CODE["ATG"], CODE["GGA"], CODE["TGA"]),("M","G","*"))
        seq="AGCAAGTAAAACGCCT"
        with TemporaryDirectory() as d:
            p=Path(d)/"mane.gtf"
            with p.open("w") as f:
                for tx,st,pieces in [("tx1","+",[(2,3,0),(6,6,1)]),("tx2","-",[(12,14,0)])]:
                    for l,r,phase in pieces:
                        f.write(f'chr1\tt\tCDS\t{l}\t{r}\t.\t{st}\t{phase}\tgene_id "g"; transcript_id "{tx}"; tag "MANE_Select";\n')
            index=CodingIndex(p,Fasta(seq))
            status,aa=index.consequences("chr1",3,"C")
            self.assertEqual(status,"complete")
            self.assertEqual((aa["C"],aa["G"]),("A","G"))
            status,aa=index.consequences("chr1",13,"G")
            self.assertEqual(status,"complete")
            minus=seq[11:14].translate(COMP)[::-1]
            self.assertEqual(aa["G"],CODE[minus])
            self.assertEqual(aa["A"],CODE[minus[0]+"T"+minus[2]])
            self.assertEqual(index.consequences("chr1",8,"A")[0],"no_unique_MANE_CDS")

    def test_stream_rejects_duplicate_rows(self):
        row=dict(chrom="chr1",pos=3,ref="C",population="ALL",ranked_alts="A,T",ranked_afs=".4,.01",
                 n_observed_alt=2,n_ranked_alt=2,n_qualified_alt=2,unreported_alt="G",unreported_evidence="not_reported",
                 prediction_alts="A,G,T",prediction_scores="0,5,1",scale="RAW")
        with TemporaryDirectory() as d:
            p=Path(d)/"geometry.tsv.gz"
            def table(scales):
                with gzip.open(p,"wt") as f:
                    w=csv.DictWriter(f,fieldnames=row,delimiter="\t")
                    w.writeheader()
                    for s in scales:
                        w.writerow(dict(row,scale=s))
            table(["RAW","PHRED","SPLICE"])
            results,coverage,pop=analyze(p,Fasta("ACCAT"))
            self.assertEqual((len(results),coverage["all","site","eligible"],pop),(9,1,"ALL"))
            table(["RAW","RAW","PHRED","SPLICE"])
            with self.assertRaisesRegex(ValueError,"one row per geometry scale"):
                analyze(p,Fasta("ACCAT"))


if __name__=="__main__":
    unittest.main()
