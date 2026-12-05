# FLT analysis

This directory replaces `scripts/flt/` in the jielab/scripts checkout at
`5438cce812d9b184bb6371bd5195035464811d60`. It uses the sibling `0f/`,
`diet/f/runtime_env.sh` and `gwas/f/format.py` from that checkout. The three
public entry points are executable.

## Run on HPC

From `scripts/flt/`, check the installed environment. Run the installer only
if software or packages are missing. After an install job finishes, check
again before starting the analysis.

```bash
./install.sh check
./install.sh run
./install.sh check
./flt.sh run --panel available --check-inputs
./flt.sh run --panel available
./flt.paper.sh run --panel available
```

For summary statistics only, use `--design gwas` with the installer and
`flt.sh`. The paper job reads the saved study design. The default integrated
design adds the cohort, protein and MRI analyses. Its adjustment registry
contains educational attainment, income and physical activity. Supply
`--adjustments FILE` for another model, or `--adjustments none` if those
covariate GWAS are unavailable. By default the GWAS-only design omits
covariate-adjusted MR. A GWAS-only check and analysis use these commands.

```bash
./install.sh check --design gwas
./flt.sh run --panel available --design gwas --check-inputs
./flt.sh run --panel available --design gwas
./flt.paper.sh run --panel available
```

The OS configuration selects HPC automatically. `flt.sh run` submits the
analysis graph by LSF job ID, and `flt.paper.sh run` can be submitted when
the analysis completion job has a confirmed ID. Use the same `--panel` and
`--dir-output` for both. `--dry-run` prints jobs and dependencies.
`flt.sh resume` continues a partially submitted scheduler graph. For a
fresh analysis, use `flt.sh run`. New runs are numbered `run-001`,
`run-002`, and so on. Older result directories are preserved.

## GWAS and reference inputs

- Outcomes use `data/gwas/main/common/<id>/gwas/<id>.gz`. Food liking uses
  `data/gwas/flt/common/<id>/gwas/<id>.gz`. Set `FLT_OUTCOME_COMMON` to
  override the outcome input directory. Registry `release_id` preserves
  the original release name and metadata key, such as `brain/mdd_2025`
  for `mdd/gwas/mdd.gz`. Registry `study_n` supplies study metadata.
  GWAS methods use per-variant N where present. The input check reads the
  first data row and checks the `.gz.grch` sidecar when present. When the
  sidecar is absent, the report labels the build as declared GRCh38.
  Verify the source build before running coordinate-based analyses.
  Regional colocalization uses tabix when its executable and index are available.
- `--panel available` is the default and selects deployed outcomes with
  metadata in `config/panels.tsv`. It prints the selected IDs before
  submission and records the selection in `design/outcomes.tsv`.
  The registry covers the current 12 studies. Only `<id>.gz` is selected.
  Supply `--outcomes FILE` for a custom set or a new GWAS. The required
  columns are `id`, `label`, `family` and `type`.
  `primary` selects the core endpoints. `extended` requests the complete
  registry. Start a new run after renaming inputs.
- `format.sh lead` joint `.jma.cojo` rows are matched by same-build position,
  ID and alleles. Eligible instruments pass joint and marginal P thresholds.
  MR uses the original marginal beta, SE, EAF and N. Selected variants are
  checked against allele-compatible EUR LD and re-clumped for MR independence.
  Any existing compressed-data sidecars or COJO files follow the same stem,
  for example `mdd.gz.tbi` and `mdd.jma.cojo`. A joint table is optional for each
  exposure and outcome GWAS. With no
  joint table, MR selects marginal instruments using the local EUR reference
  and records that source. A completed `format.sh lead` run can legitimately
  select no variants, in which case there may be no joint table. `.ldr.cojo` and `.clumps` availability
  appears in GWAS QC. These files do not supply MR effects.
- The GRCh37 EUR BED/BIM/FAM supports rsID-based LD work. Positional mapping
  and MAGMA use GRCh37 reference positions and the GENCODE lift37 GTF.
  PLACO and GWAS colocalization use GRCh38 GWAS positions. Set
  `FLT_MR_LD_PREFIX` to the GRCh37 EUR prefix if it is stored elsewhere.
  `FLT_LDSC_REF` points to the HM3 SNP list, LD scores and M files.
  HDL adds a sensitivity result when its configured reference is complete.
- The default cis-eQTL BESD prefixes match the supplied listing under
  `files/flt/eqtl/`. Set `FLT_EQTLGEN` or `FLT_GTEX` to override a prefix.
  Each prefix needs uncompressed `.besd`, `.esi` and `.epi`. The GTEx
  significant pair archive, variant lookup and TPM inputs are read from
  `files/flt/gtex/`. The raw files stay in place. Derived reference tables
  are built offline under `analysis/flt/cache/references/`.
- eQTLGen contributes to SMR/HEIDI and expression colocalization through its
  local BESD. For candidate SNP-to-gene annotation, the official significant
  table can be placed at `files/flt/eqtl/eqtlgen-significant.tsv.gz` or set via
  `FLT_EQTLGEN_SIGNIFICANT`. If absent, the pipeline queries the existing BESD
  at nominal cis-eQTL P ≤ 5 × 10⁻⁸ for candidate rsIDs. The two annotation
  definitions are recorded as `eQTLGen_FDR05` and `eQTLGen_BESD_P`.
  `eqtlgen-mapping.tsv` records source, threshold, availability and link
  count. Positional, GTEx and MAGMA analyses can run if eQTLGen is unavailable.
  The installer never downloads the eQTLGen significant association table.
- `install.sh` reuses PATH software and local archives, including
  `files/flt/magma.zip`. On HPC it prepares missing software artifacts and
  R sources on the login host, then compiles R packages in an offline LSF job.
  The installed runtime check uses the same environment as analysis.
  `--design gwas` skips optional MRI-rendering dependencies.

## Additional outputs

- `main/results/<panel>/<run>/screen/pairs.tsv` retains every planned pair.
  It reports direction-specific MR, genetic correlation, the two LDSC
  heritability Z scores and the MVMR conditional F summary when available.
  Conditional F < 10 flags a weak adjusted fit. Existing follow-up rules
  and the new diagnostics can be inspected separately in the same file.
- For outcomes configured with the `EA4` overlap protocol, the EA2 discovery
  instruments are tested against the complete food-liking manifest. This
  sensitivity uses the published discovery weights from Okbay et al.
  (2016), with the UK Biobank replication stage separate from discovery.
  BH adjustment covers the full FLT manifest. The pair-level MRlap analysis
  continues for selected pairs. The paper workbook includes an
  `Education discovery` sheet with both education-to-liking estimates and
  their directional agreement.
- PLACO+ summaries retain the candidate count at P < 10⁻⁵ and report
  genome-wide P < 5 × 10⁻⁸ and pair-wise SNP Bonferroni thresholds separately.
  Colocalization reports H4 and H4 conditional on H3 or H4 across three
  priors. Interpret conditional H4 together with absolute H4 and coverage.
- `main/reports/<panel>/<run>/gwas-inputs.tsv` records GWAS paths, build
  information and available format.sh sidecars. Job receipts and logs go
  under `jobs/` and `logs/`. `paper/main/` holds Fig1–Fig5, FigS1–FigS9
  and the two workbooks.

## Verification

The release was checked with Python, Bash and R parsing and local smoke tests
for the supplied 12-outcome directory layout, optional GRCh38 sidecars,
paper-job dependencies, the eQTLGen annotation alternatives, COJO matching,
and synthetic screen-to-workbook output. These tests used fixtures and a simulated scheduler. Full analyses
and reference compatibility still require the HPC data and installed tools.

## Bundled follow-up jobs

With the default `--followup-shards 1`, each outcome has three follow-up
jobs: `pair-cohort`, `pair-overlap`, and `pair-genetics`. The genetics job
runs PLACO, loci, SMR, annotation, colocalization and PheWAS sequentially
in dependency order. GWAS-only runs omit the cohort job. Increasing
`--followup-shards` creates these jobs for each shard. The default integrated
12-outcome graph has 90 scheduler jobs instead of 150, with all 150 logical
tasks retained. Named module runs retain their original prerequisite selection.

Each genetics task retains its own status/QC record; stdout and stderr are
in `jobs/<submission>/task-logs/`. A failed task stops the genetics job.
Re-executing that same job command reuses successful tasks in that plan.
`resume` only continues submission; it does not retry failed or killed jobs.
After cancelling a graph, use `./flt.sh run --panel available` for a fresh run.
