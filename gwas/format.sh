#!/usr/bin/env bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../0f" && pwd)/output_dirs.sh"
script_output_directory_args "${BASH_SOURCE[0]}" "$@" || { return 2 2>/dev/null || exit 2; }
set -- "${SCRIPT_OUTPUT_DIRECTORY_ARGS[@]}"

# Public help returns before runtime setup, input access or job submission.
if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
    if [[ ${1:-} == make-raf && ( $# == 1 || ${2:-} == -h || ${2:-} == --help ) ]]; then
        exec python3 "$(dirname -- "${BASH_SOURCE[0]}")/f/frequency.py" build --help
    fi
    case "${1:-}" in
        ""|-h|--help|help)
            cat <<'PUBLIC_ENTRY_HELP'
GWAS: format and annotate summary statistics.

Usage:
  ./format.sh run|MODULE [options]

Modules:
  make-raf                         Build indexed chromosome RAF tables once. Use make-raf --help.
  run                              Standard pipeline including cis (requires --cis-bed), lead, h2 and PGS.
                                  Select magma explicitly to include gene analysis.
  MODULE[,MODULE...]               Select format, thin, magma, liftover, cis, lead, mplot, h2 or pgs.
                                  Formatting/liftover precede thinning and downstream analysis.

Permanent output directories (legacy options remain accepted):
  --dir-out-raf DIR                RAF root [${GWAS_DATA_ROOT}/annot/raf]. Also use this root with format.
  --dir-out-gwas_format DIR
                                  Formatted GWAS [${GWAS_DATA_ROOT}/gwas/LABEL].

Options:
  --submit auto|local|hpc          Execution mode [auto]
  --dir-raw DIR --raw-file FILE    Raw input
  --dir-out DIR --label NAME       Project output/name
  --gwas CSV --category NAME       Traits and category [common]
  --grch auto|37|38                Genome build
  --liftover TRUE|FALSE            Convert GRCh37 to GRCh38 [FALSE]; only liftover or format,liftover.
                                  Run downstream modules separately with --grch auto (or 38).
  --chain FILE                    Chain file [${GWAS_FILES_ROOT}/liftOver/hg19ToHg38.over.chain.gz]
  --chr-prefix TEXT                Strip this literal CHR prefix [empty]
  --col-map SOURCE:TARGET,...      Override column aliases; repeatable
  --fill-n NUMBER                 Save this N in missing/invalid N cells of the formatted GWAS.
                                  If raw input lacks N, execution prompts before dispatch.
                                  EAF, BETA and SE round to 4 decimals. Rounded zeros and P use %.4e.
                                  Keep LOG10P only when supplied. Derive missing P as 10^(-LOG10P).
                                  Output is coordinate-sorted: 1-22, X, Y, then MT/other contigs; POS ascending.
  --jobs N --foreground TRUE|FALSE Parallel workers, capped by CPU/RAM budget / foreground [auto / TRUE]
  --local-io AUTO|TRUE|FALSE --local-cache DIR Local reference caches
  --run-cmd TRUE|FALSE             Execute generated commands [TRUE]; FALSE previews only
  --replace TRUE|FALSE             Recompute selected results [TRUE]
  --prot-names FILE                GRCh38 prot/CHR/POS table for cis coloring
  --hm3 TRUE|FALSE --thin TRUE|FALSE SNP selection
                                  HM3 subset of main GWAS [FALSE]; separate thin plot data [TRUE].
  --thin-chr-max N                 Thinned SNP cap [10000]
  -h, --help                       Show this help.

Lead outputs (both methods run automatically):
  <trait>.clumps / <trait>.jma.cojo: P=5e-8; clump r2=0.1, kb=1000; COJO wind=10000.
  <trait>.clumps2 / <trait>.jma.cojo2: P=1e-10; clump r2=0.01, kb=50000; COJO wind=50000.
  --p-lead / --lead-window customize method 1; method 2 uses fixed conservative settings.

Additional options:
  --data-root DIR                  Data root.
  --n-total N                      Total GWAS sample size.
  --add-ref-allele TRUE|FALSE      Append REF, ALT and REF_STATUS from final-build FASTA [FALSE].
  --ref-fasta FILE                 Override indexed final FASTA (default data/gen/1hgp/BUILD/GRCHBUILD.fasta.gz).
  --rsid TRUE|FALSE                Enable rsID mapping.
  --rsid-unmatched MODE            Action for unmatched variants.
  --dbsnp FILE                     dbSNP reference for rsID mapping.
  --rsid-cache PATH                Local rsID mapping cache.
  --sample-info FILE               Trait-specific sample sizes.
  --h2-sex VALUE                   Sex specification for heritability estimation.
  --h2-ref-ld-chr PREFIX           Per-chromosome reference LD scores.
  --h2-w-ld-chr PREFIX             Per-chromosome regression weights.
  --h2-merge-alleles FILE          Allele reference for LDSC munging.
  --h2-python FILE                 LDSC Python executable.
  --h2-conda-env NAME              LDSC Conda environment.
  --dir-clean DIR                  Cleaned summary-statistics directory.
  --dir-magma DIR                  MAGMA output directory.
  --fill-eaf TRUE|FALSE            Check reported EAF, infer missing EAF from study MAF [FALSE].
  --eaf-source CSV                 ygb [default], gnomad (38 only), 1kg. One EAF column per source.
  --gnomad-af FIELD                Matched INFO field [AF], e.g. AF_nfe for non-Finnish Europeans.
  --eaf-max-diff FLOAT             Max absolute frequency difference and panel spread [0.10].
  --eaf-min-margin FLOAT           Min separation between candidate distances [0.10].
                                  Use --col-map freq:MAF,minor:MINOR_ALLELE if necessary.
                                  Valid reported EAF retains input precision with --fill-eaf TRUE.
  --phef FILE                      Phenotype helper.
  --hm3-file FILE                  HapMap3 variant list.
  --hm3-pos FILE                   HapMap3 positions.
  --p-hm3 P                        P-value threshold for the HapMap3 subset.
  --add-panel MODE                 Additional Manhattan plot panel.
  --plot-width VALUE               Plot width.
  --plot-height VALUE              Plot height or auto.
  --plot-res DPI                   Raster resolution.
  --write-sig TRUE|FALSE           Write significant signals.
  --plot-f FILE                    Plotting helper.
  --mh-plot-bed FILE               Regions for the Manhattan plot.
  --add-signal FILE                Locus annotations to overlay.
  --match-col NAME                 Column used to match signal annotations.
  --match-value VALUE              Value used for matching signal annotations.
  --locus-pos CSV                  Columns defining locus coordinates.
  --display-col CSV                Locus fields displayed on plots.
  --delete-raw TRUE|FALSE          Remove raw inputs when the selected stage permits cleanup.
  --liftover-bin FILE              Path to the liftover bin executable.
  --cis-flank N                    Cis interval flank in base pairs [100000].
  --chr LIST                       Chromosome selection [all = 1-22,X].
  --refgen-pop NAME                Population for the LD reference.
  --refgen-id-dir DIR              Population-specific reference sample lists.
  --refgen-clump PREFIX            PLINK reference for clumping.
  --refgen-cojo PREFIX             GCTA reference for conditional analysis.
  --pgs-pfile-dir DIR              Target pfiles for polygenic scoring.
  --pgs-threads N                  Threads for polygenic scoring.
  --magma-ref PREFIX               MAGMA reference genotype prefix.
  --gene-loc FILE                  Gene coordinate file.
  --synonyms FILE                  Gene synonym file.
  --window VALUE                   MAGMA annotation window.
  --magma-annot-cache PATH         Cache of MAGMA gene annotations.
  --sample-size N                  GWAS sample size for MAGMA.

Examples:
  ./format.sh make-raf --grch 37 --eaf-source ygb --cores 20 --jobs 8 --wait TRUE
  ./format.sh make-raf --grch 38 --eaf-source gnomad,ygb --gnomad-af AF_nfe --cores 20 --jobs 6 --wait TRUE
  ./format.sh format --label main --gwas edu --grch 38 --fill-eaf TRUE --eaf-source gnomad,ygb --gnomad-af AF_nfe --rsid FALSE --hm3 FALSE --thin FALSE
  ./format.sh format --label main --gwas edu --grch 38 --add-ref-allele TRUE --rsid FALSE --hm3 FALSE --thin FALSE --run-cmd TRUE
  ./format.sh run --label main --plan-only
  ./format.sh format --dir-raw INPUT_DIR --dir-out OUTPUT_DIR --grch auto --run-cmd TRUE
  ./format.sh thin,mplot --label main --jobs 2 --run-cmd TRUE
  ./format.sh format,liftover --dir-raw /mnt/f/gwas/brain --raw-file /mnt/f/gwas/brain/edu.gz --col-map XXX --dir-out /mnt/f/gwas/brain --label brain --gwas edu --category common --grch 37 --liftover TRUE --hm3 FALSE --thin FALSE --replace TRUE --jobs 4 --foreground TRUE --run-cmd TRUE
  ./format.sh magma,lead,mplot,h2,pgs --dir-out /work/sph-huangj/data/gwas/brain --label brain --gwas ad,anxiety,bald0,ces,dementia,edu,mdd,sleep,stroke,svs --category common --grch 38 --liftover FALSE --hm3 FALSE --thin FALSE

PUBLIC_ENTRY_HELP
            exit 0 ;;
        all) [[ ${GWAS_WORKER:-0} == 1 ]] || { printf 'Use run for the complete workflow; see -h.\n' >&2; exit 2; } ;;
    esac
fi
if [[ ${1:-} == run ]]; then shift; set -- all "$@"; fi
# Resolve shared roots from this checkout, independent of the current directory.
_paths_directory=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
while [[ ! -f "$_paths_directory/0f/0os.sh" ]]; do
    [[ $_paths_directory != / ]] || { echo "Cannot locate 0f/0os.sh" >&2; return 2 2>/dev/null || exit 2; }
    _paths_directory=$(dirname -- "$_paths_directory")
done
source "$_paths_directory/0f/0os.sh"
unset _paths_directory


# Resolve paths and dispatch before any scientific work or input discovery.
GWAS_ENTRY_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
source "$GWAS_ENTRY_ROOT/f/runtime.sh"
gwas_runtime_init "format.sh" "$@" || exit $?
set -- "${GWAS_ARGS[@]}"
source "$GWAS_ENTRY_ROOT/../0f/console.sh"
set -euo pipefail
export LC_ALL=C

SCRIPT_PATH="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" >/dev/null 2>&1 && pwd)/$(basename -- "${BASH_SOURCE[0]}")"
ORIGINAL_ARGS=("$@")
if [[ ${1:-} == make-raf ]]; then
	shift
	exec python3 "$GWAS_ENTRY_ROOT/f/frequency.py" build "$@"
fi


# Command-line help
usage() {
	bash "${BASH_SOURCE[0]}" --help
	gwas_runtime_usage
}


# Defaults: inputs, execution, plots, reference panels and sample sizes
dir0=$DIR_WORK
dir_raw_arg=""
raw_file_arg=""
n_total=""
h2_sex=unknown
h2_ref_ld="$GWAS_DATA_ROOT/LD/ldsc/1000G/1000G_Phase3_ldscores/LDscore."
h2_w_ld="$GWAS_DATA_ROOT/LD/ldsc/1000G/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."
h2_merge_alleles="$GWAS_DATA_ROOT/LD/ldsc/hm3/w_hm3.snplist"
h2_python=""
h2_conda_env=ldsc
dir_out_arg=""
dir_clean_arg=""
dir_magma_arg=""
gwas_arg=""
label=""
category=common
step=all
step_set=0
jobs=4
replace=TRUE
fill_eaf=FALSE
eaf_source=ygb
raf_root="$GWAS_DATA_ROOT/annot/raf"
gnomad_af=AF
eaf_max_diff=0.10
eaf_min_margin=0.10
fill_n=""
sample_info=""
rsid_mode=TRUE
add_ref_allele=FALSE
ref_fasta_arg=''
rsid_unmatched=drop
dbsnp=""
rsid_cache=""
rsid_cache_explicit=FALSE
chr_prefix=""
col_map=""
local_io=AUTO
local_cache_arg=""
run_cmd=TRUE
run_cmd_set=0
foreground=TRUE

phef=""
hm3_file=""
hm3_pos=""
p_hm3=1e-3
hm3_mode=FALSE
thin=TRUE
thin_chr_max=10000
thin_r="${SCRIPT_PATH%/*}/f/format.R"
plot_f=""
mplot_r=""
mh_plot_bed=""
prot_names="${GWAS_PROT_NAMES:-}"
prot_names_sha256=""
add_panel=none
plot_width=13.333333
plot_height=auto
plot_res=180
write_sig=FALSE
add_signal=""
signal_match_col=Protein
signal_match_value='[trait]'
signal_locus_pos=Gene_chr,Gene_Start,Gene_end
signal_display_col=Gene,beta,p-value
delete_raw=FALSE

liftOver=FALSE
chain=""
liftover_bin=liftOver

cis_bed=""
cis_flank=100000

p_lead=5e-8
lead_window=1000000
chrs=all
refGen_pop=EUR
refGen_id_dir=""
refGen_clump=""
refGen_cojo=""
pgs_pfile_dir=
pgs_threads=1

grch=auto
magma_ref=""
gene_loc=""
synonyms=""
magma_window="0,0"
magma_annot_cache_arg=""
magma_N=""
gwas_N=100000

# Helpers define functions only; keep user-facing configuration above.
# shellcheck source=f/format.f.sh
source "${SCRIPT_PATH%/*}/f/format.f.sh"
# Keep resume-only changes separate from the formatter fingerprint in rsid.done.
# shellcheck source=f/format.resume.sh
source "${SCRIPT_PATH%/*}/f/format.resume.sh"
# shellcheck source=f/format.storage.sh
source "${SCRIPT_PATH%/*}/f/format.storage.sh"


# Command-line arguments
while [[ $# -gt 0 ]]; do
	case "$1" in
		format | thin | magma | liftover | cis | lead | mplot | h2 | pgs | all | *,*)
			((step_set == 0)) || {
				echo "ERROR: multiple step modules supplied: $step and $1" >&2
				exit 2
			}
			step="$1"
			step_set=1
			shift
			;;
		--data-root)
			need_arg_value "$1" "${2-}"
			dir0="$2"
			shift 2
			;;
		--dir-raw)
			need_arg_value "$1" "${2-}"
			dir_raw_arg="$2"
			shift 2
			;;
		--raw-file)
			need_arg_value "$1" "${2-}"
			raw_file_arg="$2"
			shift 2
			;;
		--n-total)
			need_arg_value "$1" "${2-}"
			n_total="$2"
			shift 2
			;;
		--add-ref-allele)
			need_arg_value "$1" "${2-}"; add_ref_allele="$2"; shift 2 ;;
		--ref-fasta)
			need_arg_value "$1" "${2-}"; ref_fasta_arg="$2"; shift 2 ;;
		--rsid)
			need_arg_value "$1" "${2-}"; rsid_mode="$2"; shift 2 ;;
		--chr-prefix)
			[[ $# -ge 2 && "$2" != --* ]] || { echo 'ERROR: --chr-prefix requires a value (empty string allowed)' >&2; exit 2; }
			chr_prefix="$2"; shift 2 ;;
		--col-map)
			need_arg_value "$1" "${2-}"
			col_map="${col_map:+$col_map,}$2"; shift 2 ;;
		--rsid-unmatched)
			need_arg_value "$1" "${2-}"; rsid_unmatched="$2"; shift 2 ;;
		--dbsnp)
			need_arg_value "$1" "${2-}"; dbsnp="$2"; shift 2 ;;
		--rsid-cache)
			need_arg_value "$1" "${2-}"; rsid_cache="$2"; rsid_cache_explicit=TRUE; shift 2 ;;
		--local-io)
			need_arg_value "$1" "${2-}"; local_io="$2"; shift 2 ;;
		--local-cache)
			need_arg_value "$1" "${2-}"; local_cache_arg="$2"; shift 2 ;;
		--sample-info)
			need_arg_value "$1" "${2-}"; sample_info="$2"; shift 2 ;;
		--h2-sex)
			need_arg_value "$1" "${2-}"
			h2_sex="$2"
			shift 2
			;;
		--h2-ref-ld-chr)
			need_arg_value "$1" "${2-}"
			h2_ref_ld="$2"
			shift 2
			;;
		--h2-w-ld-chr)
			need_arg_value "$1" "${2-}"
			h2_w_ld="$2"
			shift 2
			;;
		--h2-merge-alleles)
			need_arg_value "$1" "${2-}"
			h2_merge_alleles="$2"
			shift 2
			;;
		--h2-python)
			need_arg_value "$1" "${2-}"
			h2_python="$2"
			shift 2
			;;
		--h2-conda-env)
			need_arg_value "$1" "${2-}"
			h2_conda_env="$2"
			shift 2
			;;
		--dir-out)
			need_arg_value "$1" "${2-}"
			dir_out_arg="$2"
			shift 2
			;;
		--category)
			need_arg_value "$1" "${2-}"
			category="$2"
			shift 2
			;;
		--dir-clean)
			need_arg_value "$1" "${2-}"
			dir_clean_arg="$2"
			shift 2
			;;
		--dir-magma)
			need_arg_value "$1" "${2-}"
			dir_magma_arg="$2"
			shift 2
			;;
		--gwas)
			need_arg_value "$1" "${2-}"
			gwas_arg="$2"
			shift 2
			;;
		--label)
			need_arg_value "$1" "${2-}"
			label="$2"
			shift 2
			;;
		--jobs)
			need_arg_value "$1" "${2-}"
			jobs="$2"
			shift 2
			;;
		--replace)
			need_arg_value "$1" "${2-}"
			replace="$2"
			shift 2
			;;
		--eaf-source)
			need_arg_value "$1" "${2-}"; eaf_source="$2"; shift 2 ;;
		--gnomad-af)
			need_arg_value "$1" "${2-}"; gnomad_af="$2"; shift 2 ;;
		--eaf-max-diff)
			need_arg_value "$1" "${2-}"; eaf_max_diff="$2"; shift 2 ;;
		--eaf-min-margin)
			need_arg_value "$1" "${2-}"; eaf_min_margin="$2"; shift 2 ;;
		--dir-raf)
			need_arg_value "$1" "${2-}"; raf_root="$2"; shift 2 ;;
		--fill-eaf)
			need_arg_value "$1" "${2-}"
			fill_eaf="$2"
			shift 2
			;;
		--fill-n)
			if [[ -n "${2-}" && "${2-}" != --* ]]; then
				fill_n="$2"
				shift 2
			else
				fill_n=100000
				shift
			fi
			;;
		--run-cmd)
			need_arg_value "$1" "${2-}"
			run_cmd="$2"
			run_cmd_set=1
			shift 2
			;;
		--foreground)
			need_arg_value "$1" "${2-}"
			foreground="$2"
			shift 2
			;;

		--phef)
			need_arg_value "$1" "${2-}"
			phef="$2"
			shift 2
			;;
		--hm3-file)
			need_arg_value "$1" "${2-}"
			hm3_file="$2"
			shift 2
			;;
		--hm3-pos)
			need_arg_value "$1" "${2-}"
			hm3_pos="$2"
			shift 2
			;;
		--p-hm3)
			need_arg_value "$1" "${2-}"
			p_hm3="$2"
			shift 2
			;;
		--hm3)
			need_arg_value "$1" "${2-}"
			hm3_mode="$2"
			shift 2
			;;
		--small)
			echo 'ERROR: --small has been renamed to --hm3 TRUE/FALSE.' >&2
			exit 2
			;;
		--p-small)
			echo 'ERROR: --p-small has been renamed to --p-hm3 (default: 1e-3).' >&2
			exit 2
			;;
		--thin)
			need_arg_value "$1" "${2-}"
			thin="$2"
			shift 2
			;;
		--thin-chr-max)
			need_arg_value "$1" "${2-}"
			thin_chr_max="$2"
			shift 2
			;;
		--add-panel)
			need_arg_value "$1" "${2-}"
			add_panel="$2"
			shift 2
			;;
		--plot-width)
			need_arg_value "$1" "${2-}"
			plot_width="$2"
			shift 2
			;;
		--plot-height)
			need_arg_value "$1" "${2-}"
			plot_height="$2"
			shift 2
			;;
		--plot-res)
			need_arg_value "$1" "${2-}"
			plot_res="$2"
			shift 2
			;;
		--write-sig)
			need_arg_value "$1" "${2-}"
			write_sig="$2"
			shift 2
			;;
		--plot-f)
			need_arg_value "$1" "${2-}"
			plot_f="$2"
			shift 2
			;;
		--mh-plot-bed)
			need_arg_value "$1" "${2-}"
			mh_plot_bed="$2"
			shift 2
			;;
		--add-signal)
			need_arg_value "$1" "${2-}"
			add_signal="$2"
			shift 2
			;;
		--match-col)
			need_arg_value "$1" "${2-}"
			signal_match_col="$2"
			shift 2
			;;
		--match-value)
			need_arg_value "$1" "${2-}"
			signal_match_value="$2"
			shift 2
			;;
		--locus-pos)
			need_arg_value "$1" "${2-}"
			signal_locus_pos="$2"
			shift 2
			;;
		--display-col)
			need_arg_value "$1" "${2-}"
			signal_display_col="$2"
			shift 2
			;;
		--delete-raw)
			need_arg_value "$1" "${2-}"
			delete_raw="$2"
			shift 2
			;;

		--liftover)
			need_arg_value "$1" "${2-}"
			liftOver="$2"
			shift 2
			;;
		--chain)
			need_arg_value "$1" "${2-}"
			chain="$2"
			shift 2
			;;
		--liftover-bin)
			need_arg_value "$1" "${2-}"
			liftover_bin="$2"
			shift 2
			;;

		--cis-bed)
			need_arg_value "$1" "${2-}"
			cis_bed="$2"
			shift 2
			;;
		--prot-names)
			need_arg_value "$1" "${2-}"
			prot_names="$2"
			shift 2
			;;
		--cis-flank)
			need_arg_value "$1" "${2-}"
			cis_flank="$2"
			shift 2
			;;

		--p-lead)
			need_arg_value "$1" "${2-}"
			p_lead="$2"
			shift 2
			;;
		--lead-window)
			need_arg_value "$1" "${2-}"
			lead_window="$2"
			shift 2
			;;
		--chr)
			need_arg_value "$1" "${2-}"
			chrs="$2"
			shift 2
			;;
		--refgen-pop)
			need_arg_value "$1" "${2-}"
			refGen_pop="$2"
			shift 2
			;;
		--refgen-id-dir)
			need_arg_value "$1" "${2-}"
			refGen_id_dir="$2"
			shift 2
			;;
		--refgen-clump)
			need_arg_value "$1" "${2-}"
			refGen_clump="$2"
			shift 2
			;;
		--refgen-cojo)
			need_arg_value "$1" "${2-}"
			refGen_cojo="$2"
			shift 2
			;;
		--pgs-pfile-dir)
			need_arg_value "$1" "${2-}"
			pgs_pfile_dir="$2"
			shift 2
			;;
		--pgs-threads)
			need_arg_value "$1" "${2-}"
			pgs_threads="$2"
			shift 2
			;;

		--grch)
			need_arg_value "$1" "${2-}"
			grch="$2"
			shift 2
			;;
		--magma-ref)
			need_arg_value "$1" "${2-}"
			magma_ref="$2"
			shift 2
			;;
		--gene-loc)
			need_arg_value "$1" "${2-}"
			gene_loc="$2"
			shift 2
			;;
		--synonyms)
			need_arg_value "$1" "${2-}"
			synonyms="$2"
			shift 2
			;;
		--window)
			need_arg_value "$1" "${2-}"
			magma_window="$2"
			shift 2
			;;
		--magma-annot-cache)
			need_arg_value "$1" "${2-}"
			magma_annot_cache_arg="$2"
			shift 2
			;;
		--sample-size)
			need_arg_value "$1" "${2-}"
			magma_N="$2"
			shift 2
			;;

		-h | --help)
			usage
			exit 0
			;;
		*)
			echo "ERROR: unknown step/module or option: $1" >&2
			usage
			exit 2
			;;
	esac
done

gwas_format_validate_options

# A standalone MAGMA request is an execution command, not just a command-file generator.
if wants_magma && ((run_cmd_set == 0)); then run_cmd=TRUE; fi


# Resolve shared resources and project paths
[[ -z "$phef" ]] && phef="$SCRIPTS_ROOT/0f/pheno.sh"
phe_r="${phef%.sh}.R"
perf_f="${SCRIPT_PATH%/*}/f/format.f.sh"
[[ -z "$plot_f" ]] && plot_f="$SCRIPTS_ROOT/0f/manhattan_plot.R"
[[ -z "$mplot_r" ]] && mplot_r="${SCRIPT_PATH%/*}/f/format.R"
# Gene annotations and MAGMA panels may live in the shared large-data tree.
# Retain the older files/ and LD/magma/ layouts for existing HPC installations.
gene_files_root="$GWAS_FILES_ROOT"
[[ ! -s "$GWAS_DATA_ROOT/annot/genes/glist.38.bed" ]] || gene_files_root="$GWAS_DATA_ROOT/annot/genes"
if [[ -z "$mh_plot_bed" && "$grch" != auto ]]; then mh_plot_bed="$gene_files_root/glist.${grch}.bed"; fi
[[ -z "$hm3_file" ]] && hm3_file="$GWAS_DATA_ROOT/gen/hm3/hapmap3_r3.snp"
[[ -z "$hm3_pos" ]] && hm3_pos="$GWAS_DATA_ROOT/gen/hm3/hapmap3_r3_grch{grch}.snplist"
[[ -z "$chain" ]] && chain="$GWAS_FILES_ROOT/liftOver/hg19ToHg38.over.chain.gz"
if [[ "$grch" != auto ]]; then
	[[ -z "$refGen_clump" ]] && refGen_clump="$GWAS_DATA_ROOT/gen/1kg/${grch}/pfile/"
	[[ -z "$refGen_cojo" ]] && refGen_cojo="$GWAS_DATA_ROOT/gen/1kg/${grch}/pfile/${refGen_pop}/"
fi
if [[ -z "$magma_ref" ]]; then
	magma_ref="$GWAS_DATA_ROOT/LD/magma/g1000_eur"
	[[ ! -s "$GWAS_DATA_ROOT/gen/1kg/37/magma/g1000_eur.bed" ]] || magma_ref="$GWAS_DATA_ROOT/gen/1kg/37/magma/g1000_eur"
fi
[[ -z "$synonyms" ]] && synonyms="$GWAS_DATA_ROOT/annot/dbsnp/dbsnp151.synonyms"
if [[ -z "$gene_loc" && "$grch" != auto ]]; then
	[[ "$grch" == 37 ]] && gene_loc="$gene_files_root/NCBI.37.gene.loc" || gene_loc="$gene_files_root/NCBI.38.gene.loc"
fi
[[ "$grch" == 37 || "$grch" == 38 || "$grch" == auto ]] || {
	echo "ERROR: --grch must be 37, 38, or auto" >&2
	exit 2
}
# Keep non-interactive/background runs consistent with the normal workstation setup.
[[ -d "$GWAS_SOFTWARE_ROOT/bin" ]] && export PATH="$GWAS_SOFTWARE_ROOT/bin:$PATH"

if [[ -z "$label" ]]; then
	if [[ -n "$dir_raw_arg" ]]; then
		label=$(label_from_dir_raw "$dir_raw_arg")
	elif [[ -n "$dir_clean_arg" ]]; then
		label=$(label_from_dir_clean "$dir_clean_arg")
	else
		label=met
	fi
fi
# BED input is retained only for the separate cis-extraction module.
if has_step cis && [[ -z "$cis_bed" && "$label" == prot ]]; then
	cis_bed="$GWAS_DATA_ROOT/gwas/prot/pheno.bed"
fi
case "$label" in
	prot | ygb | ckb | decode | scot)
		[[ -n "$prot_names" ]] || prot_names="$GWAS_DATA_ROOT/gwas/prot.names.tsv"
		;;
esac
prot_cohort="$label"
[[ "$prot_cohort" != prot ]] || prot_cohort=ygb

if [[ -n "$dir_out_arg" ]]; then
	dir_out="$dir_out_arg"
else
	dir_out="$GWAS_DATA_ROOT/gwas/$label"
fi
# Durable harmonized GWAS may remain in ${DIR_GWAS}; coordinator/cache/log files do not.
if [[ -n ${GWAS_WORK_ROOT:-} ]]; then
	project_work=$GWAS_WORK_ROOT
elif [[ $dir_out == "$GWAS_DATA_ROOT/gwas/"* ]]; then
	project_work="$GWAS_ANALYSIS_ROOT/format/${dir_out#"$GWAS_DATA_ROOT/gwas/"}"
elif [[ $dir_out == "$GWAS_ANALYSIS_ROOT/"* ]]; then
	project_work=$dir_out/work
else
	project_work="$GWAS_ANALYSIS_ROOT/format/external$(realpath -m -- "$dir_out")"
fi
[[ -n "$rsid_cache" ]] || rsid_cache="$project_work/rsid"

if [[ -n "$dir_raw_arg" ]]; then
	if [[ -d "$dir_raw_arg/raw" ]]; then
		dir_raw="$dir_raw_arg/raw"
	else
		dir_raw="$dir_raw_arg"
	fi
else
	dir_raw="$dir_out"
fi

if [[ -n "$dir_clean_arg" ]]; then
	dir_clean="${dir_clean_arg%/}"
	[[ "$(basename "$dir_clean")" == "gwas" ]] || {
		echo "ERROR: --dir-clean must point to one trait's gwas folder in the new layout: $dir_clean" >&2
		exit 2
	}
else
	dir_clean="$dir_out/$category"
fi
dir_magma="${dir_magma_arg%/}"
# Keep coordinator state isolated by requested module set.  This prevents a
# magma run from overwriting a concurrent pgs run's name list or command files.
step_key=${step//,/_}
dir_cmd="$project_work/$category/cmd/$step_key"
[[ -z ${GWAS_TRAIT_SCOPE:-} ]] || dir_cmd="$dir_cmd/$GWAS_TRAIT_SCOPE"
dir_log="$project_work/logs"
if [[ -n "$magma_annot_cache_arg" ]]; then
	magma_annot_cache="${magma_annot_cache_arg%/}"
else
	magma_annot_cache="$project_work/magma/annotation"
fi
mkdir -p "$dir_cmd"

if wants_magma; then
	if [[ "$grch" == auto ]]; then
		echo "GRCh build auto (per GWAS, 39 rsID sentinels)" >&2
	elif [[ "$grch" == "38" ]]; then
		echo " GRCh build 38" >&2
	else
		echo "GRCh build 37" >&2
	fi
	echo "   gene location : ${gene_loc:-<auto:NCBI37.3/NCBI38>}" >&2
	echo "   LD reference  : $magma_ref" >&2
	echo "   annot cache   : $magma_annot_cache" >&2
	echo "   MAGMA output  : $dir_magma" >&2
fi

gwas_format_maybe_background

# Acquire before writing shared command lists. The lock must be visible to
# other HPC nodes that might run the same project/module.
command -v flock >/dev/null 2>&1 || {
	echo "ERROR: flock is required (util-linux)" >&2
	exit 1
}
exec {run_lock_fd}>"$dir_cmd/.coordinator.lock"
flock -n "$run_lock_fd" || {
	echo "ERROR: another $step run is active for $dir_out/$category; wait for it to finish or stop it before retrying." >&2
	exit 1
}


# Check resources, discover GWAS, generate commands and dispatch
need_file "$phef"
# shellcheck source=${SCRIPTS_ROOT}/0f/pheno.sh
source "$phef"
gwas_format_check_resources
if has_step mplot && [[ -n "$prot_names" ]]; then
	prot_names_sha256=$(sha256sum -- "$prot_names" | cut -d ' ' -f 1)
fi
gwas_storage_configure

log "label=$label step=$step hm3=$hm3_mode thin=$thin thin-chr-max=$thin_chr_max liftOver=$liftOver fill-eaf=$fill_eaf eaf-source=$eaf_source add-ref-allele=$add_ref_allele add-panel=$add_panel plot=${plot_width}x${plot_height}in@${plot_res}dpi write-sig=$write_sig add-signal=${add_signal:-none} match=$signal_match_col:$signal_match_value locus-pos=$signal_locus_pos display-col=$signal_display_col prot-names=${prot_names:-none} prot-cohort=$prot_cohort cis-bed=$cis_bed mh-plot-bed=${mh_plot_bed:-<auto:glist.37/glist.38>} cis-flank=$cis_flank chrs=$chrs jobs=$jobs run-cmd=$run_cmd submit=$submit"
log "raw=$dir_raw project=$dir_out category=$category layout=<project>/<category>/<trait>/{gwas,magma,pgs,qc} mplot=<project>/mplot coordinator-cmd=$dir_cmd refGen_clump=$refGen_clump refGen_cojo=$refGen_cojo pgs_pfile_dir=${pgs_pfile_dir:-<auto:$GWAS_DATA_ROOT/gen/ygb/GRCh/imp>}"
if wants_magma; then
	if [[ "$grch" == auto ]]; then
		log "GRCh build auto (per GWAS, 39 rsID sentinels) | magma=$dir_magma ref=$magma_ref gene-loc=<auto:NCBI37.3/NCBI38> annot-cache=$magma_annot_cache synonyms=$synonyms"
	elif [[ "$grch" == "38" ]]; then
		log " GRCh build 38 | magma=$dir_magma ref=$magma_ref gene-loc=$gene_loc annot-cache=$magma_annot_cache synonyms=$synonyms"
	else
		log "GRCh build 37 | magma=$dir_magma ref=$magma_ref gene-loc=$gene_loc annot-cache=$magma_annot_cache synonyms=$synonyms"
	fi
fi

cmd_list="$dir_cmd/gwas_post.cmd.list"
: >"$cmd_list"

names_tmp="$dir_cmd/gwas_post.names.tmp"
collect_gwas_names >"$names_tmp"

if [[ ! -s "$names_tmp" ]]; then
	echo "ERROR: no GWAS files found for step=$step" >&2
	echo "  raw:   $dir_raw/*.gz" >&2
	echo "  output: $dir_out/$category/<GWAS>/gwas/<GWAS>.gz" >&2
	echo "  pgs input: $dir_out/$category/<GWAS>/gwas/<GWAS>.jma.cojo" >&2
	exit 1
fi

n_discovered=$(wc -l <"$names_tmp" | tr -d ' ')
name_preview=$(head -n 20 "$names_tmp" | paste -sd, -)
((n_discovered <= 20)) || name_preview="$name_preview,..."
log "Discovered $n_discovered GWAS: $name_preview"
if has_step pgs; then
	write_pgs_step2_cmd "$names_tmp"
fi

# Validate every selected trait before dispatch, not halfway through a batch.
declare -A sample_sizes=()
declare -A sample_builds=()
if [[ -n "$sample_info" ]]; then
	need_file "$sample_info"
	python3 "${SCRIPT_PATH%/*}/f/format.py" sample-info --input "$sample_info" \
		--names "$names_tmp" --output "$dir_cmd/sample_sizes.tsv" --grch "$grch"
	while IFS=$'\t' read -r trait sample_n sample_grch; do
		sample_sizes["$trait"]="$sample_n"
		sample_builds["$trait"]="$sample_grch"
	done < "$dir_cmd/sample_sizes.tsv"
fi

gwas_format_resume_prepare "$names_tmp"
n_checked=0
n_skipped=0
while read -r gwas; do
	[[ -n "$gwas" ]] || continue
	((++n_checked))
	if gwas_format_resume_complete "$gwas"; then
		((++n_skipped))
		log "SKIP existing done [$step_key]: $gwas (output names present)"
	else
		gwas_storage_prepare
		write_gwas_cmd "$gwas" >>"$cmd_list"
	fi
	if ((n_checked % 50 == 0 || n_checked == n_discovered)); then
		log "DONE [resume-check] checked=$n_checked/$n_discovered skipped=$n_skipped"
	fi
done <"$names_tmp"
rm -f "$names_tmp"

# Parse dispatch and exit together before waiting for long-running workers.
# In-place edits while workers run must not make Bash resume at a stale offset.
{
	log "Created $(wc -l <"$cmd_list") per-GWAS command files."
	if [[ "$run_cmd" == "TRUE" ]]; then
		run_cmds "$cmd_list"
		if has_step pgs; then
			log "Merge native PGS scores at full precision"
			bash "$dir_out/pgs/pgs.step2.cmd" "$dir_out" "$category" "$label"
		fi
	else
		log "run-cmd=FALSE; generated command files only: $cmd_list"
	fi
	log "DONE [$step_key]"
	exit 0
}
