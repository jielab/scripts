## EUR-only Alzheimer’s disease example

Use the unsuffixed clinical AD summary file at `main/common/ad/gwas/ad.gz` and the EUR LD reference. This configuration writes `ad/gwas/ad.csx.gz` in the same common root. Set a separate `--dir-weights` for both commands to maintain a second independent release. The target analysis still uses the separate brics_ad_eur root.

Check that N in the formatted GWAS carries the intended sample-size definition. If needed, specify the verified effective N under `inference.n_gwas.ad.SINGLE`. Point `cohort.phenotype_columns.ad` at a verified binary outcome. A time-to-event duration cannot serve as a binary outcome.

The target is restricted through the existing frozen-split interface. Prepare its EUR roster from the original BRICS cohort, with its existing family identifiers, seed and relationships. This retains the same outer TEST members within EUR wherever genotypes and metadata remain available. Do this on the analysis machine using Python with pandas:

```bash
python controls/eur_roster.py /work/sph-huangj/analysis/brics/main/height/cohort/participants.tsv.gz /work/sph-huangj/analysis/brics_ad_eur/config/eur_roster.tsv.gz
./2.csx.sh run --traits ad --method cs --config config/ad_eur.yml --wait TRUE
./brics.sh run --traits ad --method single.stack,abm --config config/ad_eur.yml --wait TRUE
./brics.paper.sh run --traits ad --config config/ad_eur.yml
./f/locus_ablation.sh run --traits ad --config config/ad_eur.yml --interval chr19:44000000-46000000 --cores 20
```

The example interval is zero-based, half-open, GRCh38. The ablation removes or retains all blocks intersecting the interval, and refits both global and regional arms. This tests an extended APOE region. Modeling APOE ε2/ε4 diplotypes directly requires validated genotype/haplotype coding and is a distinct comparison. The discovery file and diagnosed AD target endpoint are not distributed. Before interpreting a result, document YGB overlap, including parental proxy cohorts, age and ascertainment, development/test cases, and calibration at the intended time horizon. EUR discovery and EUR target membership are separate choices here. This single-source run produces single.regional/single.stack and ABM, not the four-channel block.stack.

