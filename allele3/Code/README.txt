Archived figures only. This folder reads the original December Source_Data.
For the three hypothesis analysis, use ../allele3.paper.sh run and ../USAGE.md.

Multiallelic spectra and predicted effects across 10,000 years of human evolution
Analysis and figure reproduction   |   29 December 2026

Run from the extracted directory that contains Code and Source_Data.

    python Code/reproduce.py

The program needs no network or cluster. It overwrites Derived/*.csv and the
twelve article PNGs, a separate Sankey.png and a standalone Sankey.html in Figures. The files in Source_Data remain unchanged.
A normal Python interpreter is required because the checks use assertions.
The tested environment used Python 3.12, numpy 2.3.5, pandas 2.2.3,
scipy 1.17.0 and matplotlib 3.10.8. The figures use Liberation Sans, with DejaVu Sans as a fallback.
To match the archived text layout, use Liberation Sans.
In an existing environment with these libraries, no installation is needed.

Scope

The 89 original CSVs are the paper/Source_Data export from
https://github.com/jielab/analysis/tree/6ef73aa2d271f72476c6944251dc7f4b33140282/allele3/paper
The upstream workflow and sampling definitions are available at
https://github.com/jielab/scripts/tree/12c19704636bb61331c68f0cedbc0c1bc51c3884/allele3

This script starts at summary tables. It does not refit a selection model,
read individual genotypes, run AlphaGenome or reconstruct modern site-level
frequencies from the source catalogues. The checksums in Inputs.csv refer to
upstream run receipts. Their JSON files are not required for the calculations
here. For reproducibility use the supplied tables as a unit.
The plot of genetic coordinates uses two principal components and sample
age as a third dimension. Its coordinates do not include individual IDs.

Modern comparison

The original Modern.csv reports nested thresholds. ModernBlocks.csv has
396 rows over 22 chromosomes, two contrasts, three thresholds and three
statistics. The code checks the 18 counts, total products, shares and
intervals before using non-overlapping bands. For each partner group, the
paired frequencies p and q are unweighted means over both groups and both
catalogues with nucleotide identities held fixed. The minimum frequency is
min(p,q,1-p-q). In modern data this is not a threshold on each group's ALT2.
The common group is NFE in gnomAD and EUR in All of Us. Group labels describe
the resource definitions. Participant overlap is possible.

The added analyses are exploratory. They include differences between
mutually exclusive bands, paired chromosome deletions, uncentred cosines,
the decomposition of the comparison difference, and temporal sensitivities.
In Derived tables, cut is the strict lower limit as a fraction. The exclusive
bands have upper limits 0.02, 0.05 and no further restriction. The value
5minus1 denotes >5% minus (1%,2%] in band rows. In cumulative rows it
denotes >5% minus >1%. group refers to a contrast, threshold or requested
comparison. Shares are percentages and their differences are percentage
points. lo and hi denote pointwise 95% intervals. omit6, min_del and max_del
refer to estimates after deleting chromosome 6 or one chromosome at a time.
Negative contributions are retained. Cross-product shares are ratios of
sums and can be outside 0–100% in principle.

Files generated in Derived

ModernFrequency         Counts, shares and products per site
PairedContrasts         Paired differences and sensitivity estimates
Chromosomes             Individual chromosome and deletion estimates
ChromosomeDifferences   High minus low within each autosome
CatalogueCosines        Uncentred vector cosines with paired intervals
BandDecomposition       Cross-catalogue weights and standardized results
CatalogueDecompositions Symmetric decomposition in all three analyses
AncientFrequency        Temporal composition at thresholds and by band
AncientSubsets          Constant order, clear lead and no-screen analyses
AncientMetrics          Alternative temporal statistics on the same sites
ScreenedSites           All 19 examples with paired frequencies and intervals
FrequencyMoves          Changes of band in paired periods, including 1% crossings
FrequencyLinks          Transition matrices within each of the four site panels

For ScreenedSites the observed_order column is blank for positions excluded
from the 2,793-site analysis. An absent test cannot establish a null effect.
The supplementary counts of 375 and 157 refer to five unweighted observations
in 3,772 sites and three standardized observations in 2,793 sites, respectively.
The nine ALT3 observations in FigS4 are analysed separately.

Figure inputs

The figure files in this version replace all previous layouts. The original
CSV names retain their historical figure numbers. All figures use the tables
below. The script draws 450 dpi PNGs directly from the data.

Graphical_Abstract    PCA, TimePairCounts, Reich_PairAudit,
                      ModernFrequency, AncientFrequency
Fig1    PCA, TimeOrder, TimePairCounts, TimeFrequencies,
        Fig4_CarrierBasis, Fig4_Rarefaction
Fig2    S1_Census, Strata, Fig1_Transfer
Fig3    Chromosomes, ModernFrequency, AncientFrequency, RankSites,
        ChromosomeDifferences
Fig4    ModernFrequency, BandDecomposition, CatalogueCosines
Fig5    RankSites, FigS3_All, ScreenedSites, RankContribution
Fig6    Fig2_Gradient, Fig2_Residual, Fig3_Context
FigS1   Reich_Windows, S3_Controls, FigS1_Comparison
FigS2   Reich_PairAudit, Reich_JointTests, Selection, Architecture, Fig4_AncientMatched
FigS3   ScreenedSites, FigS3_All, Geometry
FigS4   FrequencyLinks, FrequencyMoves, TimeOrderSites, TimeFrequencies, Fig4_ALT3
FigS5   RegionPairs, RegionalPartition

Matched-site Sankey

To regenerate only the rank explorer, print plate and four audit tables run

    python Code/sankey.py

The default destination is Sankey/. To use an existing HPC export instead run

    python Code/sankey.py /work/sph-huangj/analysis/allele3/paper/Source_Data --out /work/sph-huangj/analysis/allele3/paper/Sankey

The main reproduction script puts the same CSVs under Derived and the
same two displays under Figures. The HTML file opens offline. The source
template in Code/viewer.html is filled with the audited rows by sankey.py.
Both scripts implement the 29 December snapshot. Figure annotations have
release checks. Do not transfer them to another dataset without validation.

Upstream code audit
https://github.com/jielab/scripts/blob/b64226fbdd7a3f188ba6130ee48ce50913b9577b/allele3/f/article_plots.py#L509-L541
The original TimeFrequencies REF rows (counted_idx 0 at 94 measured leads)
were controls. Do not pool them with the time series at paired positions.
TimePairCounts uses k=2 in the pooled catalogue and a matched ALT2 record.
The raw gap is ALT2 minus ALT1. We reconstruct counts from this file and
check the two reported frequencies, the gap, the rank definition, the
publishable position key, the Reich pair audit, and AN at each date.
The measured ALT3 sites have zero overlap by chromosome and position.
Retain the original Time* files as historical source tables. The charts
named Sankey, Fig1b and Graphical_Abstract use the new rank calculations.

SankeySites       One row per site with integer counts and ranks. REFstar
                  is AN minus the two ALT counts. It includes any additional
                  base absent from the split counts. No ALT3 zero was imputed.
SankeySummary     Per-panel site means in percent. Every site has equal weight.
SankeyFlows       Connections by panel, paired dates, base and frequency rank.
SankeyReversals   Position counts per pair and for the union of pairs. The
                  any-adjacent row counts each site once. Both orders across
                  any two periods is distinct from adjacent strict reversals.

Full view includes 3,456 sites. Rank equals one plus the number of higher
counts. Equal counts share rank. A change involving equality may move a
ribbon but never qualifies as a strict sign reversal for that pair.
Strict view requires distinct counts at all five dates (3,381 sites).
Switch view restricts to 659 strict sites changing order at least once.
Margin2 view shows all flows at the 301 strict sites with any adjacent
reversal for which both absolute gaps exceed 2 percentage points.
Node totals are conserved within identity across each adjacent pair. Each
site contributes three paths. Each path links the same nucleotide at the
same position. No tracking of people or molecular conversion is implied.
The two-ALT analysis needs no assumption about the remainder. Across 3,456
sites, both alternatives led at some time at 344 sites, 340 reversed in
adjacent samples and 86 reversed with both gaps greater than 2 pp.
Frequency-band and analytical-threshold comparisons remain separate.

Reich_Windows includes all 479 published records, including 29 without a
complete match. The numerical check recomputes frequency discrepancies
at 450 measured leads in nine windows using local allele counts. The original
published approximate values were read from Akbari et al., Nature 654,
419–428 (2026), doi 10.1038/s41586-026-10358-1. FigS1 uses interpolations
of their smoothed Fig. 3 traces for six examples and their supplementary
trajectories for the 4,050 window checks. These are shared-data checks.

The EndNote XML is a separate import library in manuscript order. The Word
file uses static superscript citations. The bibliography contains 27 items.
