# Education components

The full FLT run reads both standardized GRCh38 inputs from the selected outcome directory. It defaults to `DIR_GWAS/main/common`.

| Model label | Release | Relative path |
|---|---|---|
| Cog | eduYcog | `eduYcog/gwas/eduYcog.gz` |
| NonCog | eduNcog | `eduNcog/gwas/eduNcog.gz` |

The standard fields are SNP, CHR, POS, EA, NEA, EAF, N, BETA, SE and P. The component fits use each release's own N. Check that EA is the BETA allele. An existing .gz.grch file must specify build 38.

A full analysis including edu expects both releases. Missing files stop submission. Do not pass the components to --gwas-Y. They are collected within the edu job. The joint analysis uses new LD score files and compares NonCog minus Cog for the unsweetened contrasts. The reports retain Cog and NonCog as model labels.
