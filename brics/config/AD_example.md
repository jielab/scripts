## EUR-only Alzheimer’s disease example

The existing weight stage accepts `--method cs` for single-discovery PRS-CS-auto. config/ad_eur.yml sets the intended binary endpoint, a separate analysis output root and a separately stored set of posterior weights. Supply one genuine European-discovery AD summary file (e.g. ad.EUR.gz, without an alternative unsuffixed ad file in the same discovery directory), its effective sample size and a clearly defined observed 0/1 AD column. Edit the phenotype file and `cohort.phenotype_columns.ad` to name the real verified column if it is not called ad. A time-to-event duration or a status column with unidentified follow-up is not an appropriate substitute for this binary example. For incident AD, choose a horizon and handle censoring and death in a suitable time-to-event design before interpretation.

The target is restricted through the existing frozen-split interface. Prepare its EUR roster from the original BRICS cohort, with its existing family identifiers, seed and relationships. This retains the same outer TEST members within EUR wherever genotypes and metadata remain available. Do this on the analysis machine using Python with pandas:

```bash
python controls/eur_roster.py /work/sph-huangj/analysis/brics/main/height/cohort/participants.tsv.gz /work/sph-huangj/analysis/brics_ad_eur/config/eur_roster.tsv.gz
./2.csx.sh run --traits ad --method cs --config config/ad_eur.yml --wait TRUE
./brics.sh run --traits ad --method single.stack,abm --config config/ad_eur.yml --wait TRUE
./brics.paper.sh run --traits ad --config config/ad_eur.yml
./f/locus_ablation.sh run --traits ad --config config/ad_eur.yml --interval chr19:44000000-46000000 --cores 20
```

The example interval is zero-based, half-open, GRCh38. The ablation removes or retains all blocks intersecting the interval, and refits both global and regional arms. This tests an extended APOE region. Modeling APOE ε2/ε4 diplotypes directly requires validated genotype/haplotype coding and is a distinct comparison. The discovery file and diagnosed AD target endpoint are not distributed. Before interpreting a result, document UKB overlap, including parental proxy cohorts, age and ascertainment, development/test cases, and calibration at the intended time horizon. EUR discovery and EUR target membership are separate choices here. This single-source run produces single.regional/single.stack and ABM, not the four-channel block.stack.

