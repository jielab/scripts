# Shared genetic influences on educational attainment and preference for unsweetened coffee and tea

## Analysis scope

All reported genetic correlations are marginal. No external GWAS enters as a covariate. The multivariable MR and partial genetic correlation estimates from earlier work are excluded from these outputs. Keep the earlier sensitivity analyses in the study record. Summary-level contrasts cannot change how a source GWAS was fitted.

Coffee items are G741 without sugar and G740 with sugar. Tea items are G858 without sugar and G857 with sugar. G739 and G856 indicate maximum liking. The released G738 and G855 scores run from unsweetened towards sweetened liking. We reverse them in these tables, so a positive value denotes higher relative liking for the unsweetened preparation. The source matrices and the separate transfer archive retain their original coding.

## Results

| Table | Interpretation |
| --- | --- |
| D01 | Full screen with selected columns for genetic correlations, univariable MR and EA2 sensitivity. The workbook includes eight beverage traits with educational attainment (EA). |
| D10 | Difference between two item correlations with EA on common SNPs. |
| D12 | GWAS sample size ranges. |
| D14 | Correlation of EA with a directly studied within-person rating difference. D10 and D14 are different estimands. |
| D15 | Conservative simultaneous bounds across the original screen of food pairs and outcomes, from the marginal item estimates using the sum of standard errors. |
| D16 and D17 | LDSC and high-definition likelihood analyses of the same GWAS, including conservative bounds on the component contrasts. HDL is a sensitivity analysis on the same data. |
| D13 | Genetic correlations with Cog, NonCog and their difference. NonCog is a residual genetic component, not a direct measure of motivation. |
| D19 and D20 | MR heterogeneity diagnostics and standardised MRlap estimates. MRlap addresses overlap under model assumptions. Pleiotropy and family processes remain possible. |
| D34 | Equal-weight means and differences using sampling covariance recovered from paired differences. A mean of correlations differs from the correlation with a composite phenotype. |
| D33 | When available, exploratory marginal contrasts from saved LDSC fits. See status.json. |
| D02 | Observed liking by education, adjusted for age, sex and centre on the upstream common complete-case sample. |
| D03, D04 and D30 | Observed preference groups, agreement between drinks and unadjusted percentage-point differences. |
| D05 and D06 | Descriptive dietary recall coverage and sugar use. An unrecorded quantity cannot establish zero intake. |
| D09 | Secondary educational reform estimates. |
| D29, D31 and D32 | Optional exact rating analyses within sweetened preference, joint tests and reporting checks. These are separate observational regressions with age, sex and centre as base covariates. |

## D33 exploratory tests

The education model uses G738, G855 and EA. Its focus test estimates the direct genetic correlation between the two preference scores. The component model uses G738, G855, Cog and NonCog. Its focus test compares the correlations of a common preference score with NonCog and Cog. The items model uses both original preparations for both drinks and EA. Its focus test compares EA correlations with common relative liking and common overall liking. This compares two correlations without conditioning on either score.

Use equal weights for genetically standardised drink scores. For the items model, standardise each genetic rating before adding or subtracting, then standardise the resulting contrast for each beverage before combining. The item-based construction differs from the original GWAS of individual difference scores. The three focus tests were chosen after inspecting earlier data. Holm adjustment uses three tests, counting an unavailable test as one for multiplicity adjustment only. Ordinary confidence intervals are unadjusted.

S is the genetic covariance matrix. V is the sampling covariance for the lower triangle of S taken column by column. Standard errors use the full delta method. Models with low heritability precision or a nearly singular genetic correlation matrix are flagged. A missing fit cannot establish a null effect. Population-level genetic correlations alone cannot establish causal direction.

## Additional post hoc comparisons and descriptive checks

With all three D33 models available, the workflow estimates two paired differences in the items model. D35 compares the coffee–tea genetic correlation for the difference of the two standardised ratings with that for their sum. It then compares the cross-drink correlation for the sweetened items with that for the unsweetened items. Standard errors use the full sampling covariance V, including covariance between the two estimates. Intervals use 1.96 standard errors without multiplicity adjustment. P values refer to the paired differences only. Holm families comprise the two additions alone and the original 24 D33 tests plus both new differences. D33 retains its original adjustments. These analyses were selected after exploring the data. They do not constitute independent replication or adjust for every possible analysis.

The preference GWAS in panel B analyse each person's rating difference. Panel C uses genetic contrasts of individually standardised questionnaire items. The two calculations use overlapping data. The sum is a proxy for overall liking across preparations. Neither model directly measures motivation or deliberate restraint.

D36 aggregates counts from D06 over education strata within each beverage and reported preference, excluding ties. The percentage uses confirmed drinkers as the denominator and those ever reporting added sugar as the numerator. Unreported amounts cannot establish zero intake. The percentages are lower bounds without adjustment for individual recall frequency.

The verification report records an independent numerical check of D33 using five-point finite differences. A workbook check is available with the separate highlights command. The ordinary run checks the matrices before creating the workbook. If the stored D33 matrices are missing, D35 and the joint figure cannot be generated. The original compact workbook keeps D33 and the main sensitivity analyses. The two new tables remain separate in Source_Data.zip.
