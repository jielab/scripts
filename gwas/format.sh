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
  --col-map main                  Built-in, release-specific field mappings. See examples below.
                                  One ID or a CSV of IDs from the same input build.
                                  Uses full precision, --fill-n auto and --rsid-unmatched keep.
                                  A positive --fill-n can override a missing per-variant N.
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
  --ref-fasta FILE                 Override indexed final FASTA (default data/gen/1hgp/BUILD/fasta/GRCHBUILD.fasta.gz).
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
  --chr LIST                       autosome [1-22], X (non-PAR), XY (PAR1 + PAR2).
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
  ./format.sh format,liftover --dir-raw "$DIR_GWAS/main/raw" --dir-out "$DIR_GWAS/main" --label main --gwas cad.AFR --col-map main --grch 37 --liftover TRUE --hm3 FALSE --thin FALSE
  ./format.sh magma,lead,mplot,h2,pgs --dir-out "$DIR_GWAS/brain" --label brain --gwas ad,cad.EUR,ldl.EUR --category common --grch 38 --liftover FALSE --hm3 FALSE --thin FALSE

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
# The main release supplies the N policy before dispatch.py checks headers.
# Only that map may use auto (N, cases+controls, documented total, or NA).
if [[ ${GWAS_WORKER:-0} != 1 ]]; then
    _map_main=0 _prior='' _n_set=0 _rs_set=0 _replace_set=0
    for _arg in "$@"; do
        if [[ "$_arg" == --col-map=main || ( "$_prior" == --col-map && "$_arg" == main ) ]]; then _map_main=1; fi
        case "$_arg" in
            --fill-n|--fill-n=*) _n_set=1 ;;
            --rsid-unmatched|--rsid-unmatched=*) _rs_set=1 ;;
            --replace|--replace=*) _replace_set=1 ;;
        esac
        _prior=$_arg
    done
    if (( _map_main )); then
        (( _n_set )) || set -- "$@" --fill-n auto
        (( _rs_set )) || set -- "$@" --rsid-unmatched keep
        (( _replace_set )) || set -- "$@" --replace FALSE
    fi
fi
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
chrs=autosome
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

if [[ $col_map == main && $fill_n == auto ]]; then fill_n=""; fi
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

# Use the same job planner, reference paths, liftOver and dbSNP helpers as
# other modules. The main release has one in-script map per distinct header.
if [[ "$col_map" == main ]]; then
    if [[ ! ( "$grch:$step:$liftOver" == 37:format,liftover:TRUE || "$grch:$step:$liftOver" == 38:format:FALSE ) ]]; then
        echo 'Use format,liftover --grch 37 --liftover TRUE or format --grch 38 --liftover FALSE.' >&2
        exit 2
    fi
    if [[ -z "$gwas_arg" || "$category" != common || "$hm3_mode" != FALSE || "$thin" != FALSE ||
          "$rsid_mode" != TRUE || "$fill_eaf" != FALSE || "$add_ref_allele" != FALSE ||
          "$delete_raw" != FALSE || -n "$dir_clean_arg$sample_info$n_total$chr_prefix" ]]; then
        echo 'Use --gwas NAME --category common --hm3 FALSE --thin FALSE. The main map validates rsIDs, preserves observed EAF, and retains raw input.' >&2
        exit 2
    fi
    [[ "$run_cmd" == TRUE ]] || exit 0
    export PYTHONDONTWRITEBYTECODE=1
    exec "${GWAS_PLAN_PYTHON:-python3}" - "$SCRIPT_PATH" "$dir_raw" "$dir_out" "$gwas_arg" "$grch" "$chain" "$liftover_bin" \
        "$rsid_cache" "$dbsnp" "$raw_file_arg" "$fill_n" "$replace" "$jobs" "$rsid_unmatched" <<'PY_GWAS'
import os,sys,gzip,re,math,shutil,subprocess as sp,json,tempfile,fcntl,random
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor,as_completed
from contextlib import ExitStack,closing
from itertools import islice
from pathlib import Path
from types import SimpleNamespace

if sys.version_info < (3,10): sys.exit("Requires Python >=3.10")
(script, raw_dir, project, select, grch, chain, lift_bin, cache, database, explicit,
 n_override, replace, jobs, unmatched) = sys.argv[1:]
script=Path(script).resolve()
HERE=script.parent/'f'
sys.path.insert(0,str(HERE))
import format as shared
from runtime_paths import DATA
H = "SNP CHR POS EA NEA EAF N BETA SE P".split()
RS = re.compile(r"rs[1-9]\d*$", re.I)
LOC = re.compile(r"^(?:chr)?(\d{1,2}|XY?|Y|MT?)[:_](\d+)(?:[:_/-]|$)", re.I)
DNA = re.compile(r"[ACGT]+$")
FIELDS = "SNP CHR POS LOC EA NEA EAF BETA OR SE P Z N CA CO NEFF MAF CASE_AF CTRL_AF CHECK38".split()

# EA always refers to the reported statistic. POAG MTAG uses A2. LDL and
# GBMI use ALT. For pooled LDL keep METAL P with METAL effect/SE. METAL
# MarkerName encodes a coordinate, not the order of the reported alleles.
rules={}
def define(build,names,header,mapping):
    cols=dict(pair.split("=",1) for pair in mapping.split())
    for name in names.split():
        if name in rules: raise ValueError("Duplicate rule: "+name)
        rules[name]=dict(source_build=str(build),header=header,**cols)

define(38, "ad",
       "chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value variant_id rs_id N_cases N_controls Neff_cases Neff_controls Neff_total HetISq HetPVal",
       "SNP=rs_id CHR=chromosome POS=base_pair_location LOC=variant_id EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta SE=standard_error P=p_value CA=N_cases CO=N_controls")
define(38, "asthma.AFR asthma.AMR asthma.EAS asthma.EUR asthma.SAS",
       "#CHR POS REF ALT rsid all_meta_AF inv_var_meta_beta inv_var_meta_sebeta inv_var_meta_p inv_var_het_p direction N_case N_ctrl n_dataset n_bbk is_strand_flip is_diff_AF_gnomAD",
       "SNP=rsid CHR=#CHR POS=POS EA=ALT NEA=REF EAF=all_meta_AF BETA=inv_var_meta_beta SE=inv_var_meta_sebeta P=inv_var_meta_p CA=N_case CO=N_ctrl")
define(37, "bip.AFR bip.EAS bip.EUR",
       "SNP CHR BP A1 A2 INFO OR SE P ngt Direction HetISqt HetDf HetPVa Nca Nco Neff_half HRC_FRQ_A1",
       "SNP=SNP CHR=CHR POS=BP EA=A1 NEA=A2 OR=OR SE=SE P=P CA=Nca CO=Nco")
define(38, "brac.AFR brac.EAS",
       "chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value variant_id ref_allele n HetPVal",
       "SNP=variant_id CHR=chromosome POS=base_pair_location LOC=variant_id EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta SE=standard_error P=p_value N=n")
define(37, "brac.EUR",
       "chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value variant_id SNP_Onco info r2_iCOGS",
       "SNP=variant_id CHR=chromosome POS=base_pair_location LOC=variant_id EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta SE=standard_error P=p_value")
define(37, "cad.AFR cad.ALL cad.EUR cad.HIS",
       "SNP CHR POS EA NEA EAF N BETA SE P",
       "SNP=SNP CHR=CHR POS=POS EA=EA NEA=NEA EAF=EAF BETA=BETA SE=SE P=P N=N")
define(37, "cad.XXX",
       "p_value chromosome base_pair_location effect_allele other_allele effect_allele_frequency odds_ratio beta standard_error markername freqse minfreq maxfreq direction hetisq hetchisq hetdf hetpval cases effective_cases n",
       "CHR=chromosome POS=base_pair_location LOC=markername EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta OR=odds_ratio SE=standard_error P=p_value N=n")
define(37, "cad.XXX.EUR",
       "p_value chromosome base_pair_location effect_allele other_allele effect_allele_frequency odds_ratio beta standard_error markername freqse minfreq maxfreq direction hetisq hetchisq hetdf hetpval cases effective_cases n meta_analysis",
       "CHR=chromosome POS=base_pair_location LOC=markername EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta OR=odds_ratio SE=standard_error P=p_value N=n")
define(38, "cd.EAS uc.EAS",
       "chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value variant_id FreqSE MinFreq MaxFreq Direction HetISq HetChiSq HetDf HetPVal",
       "SNP=variant_id CHR=chromosome POS=base_pair_location LOC=variant_id EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta SE=standard_error P=p_value")
define(37, "cd.EUR uc.EUR",
       "MarkerName Allele1 Allele2 Effect StdErr P.value Direction HetISq HetChiSq HetDf HetPVal Pval_IBDseq Pval_IIBDGC Pval_GWAS3 Min_single_cohort_pval",
       "LOC=MarkerName EA=Allele1 NEA=Allele2 BETA=Effect SE=StdErr P=P.value")
define(37, "cvd_afib.EAS",
       "SNP CHR POS A1 A2 FREQ1 CASE_FREQ1 CTRL_FREQ1 RSQR EFFECT1 OR STDERR WALDCHISQ PVALUE",
       "SNP=SNP CHR=CHR POS=POS EA=A1 NEA=A2 EAF=FREQ1 BETA=EFFECT1 OR=OR SE=STDERR P=PVALUE CASE_AF=CASE_FREQ1 CTRL_AF=CTRL_FREQ1")
define(38, "cvd_afib.EUR",
       "chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value rs_id n",
       "SNP=rs_id CHR=chromosome POS=base_pair_location EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta SE=standard_error P=p_value N=n")
define(37, "edu.ALL",
       "chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value variant_id",
       "SNP=variant_id CHR=chromosome POS=base_pair_location LOC=variant_id EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta SE=standard_error P=p_value")
define(37, "edu.EAS",
       "chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value variant_id rsid",
       "SNP=rsid CHR=chromosome POS=base_pair_location LOC=variant_id EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta SE=standard_error P=p_value")
define(37, "eduNcog eduYcog",
       "variant_id chromosome base_pair_location effect_allele other_allele MAF est standard_error Z p_value CP_UKB_only",
       "SNP=variant_id CHR=chromosome POS=base_pair_location LOC=variant_id EA=effect_allele NEA=other_allele BETA=est SE=standard_error P=p_value Z=Z MAF=MAF")
define(37, "gout.EAS gout.EUR",
       "chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value rs_id n",
       "SNP=rs_id CHR=chromosome POS=base_pair_location EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta SE=standard_error P=p_value N=n")
define(37, "height.AFR height.ALL height.EAS height.EUR height.HIS height.SAS",
       "SNPID RSID CHR POS EFFECT_ALLELE OTHER_ALLELE EFFECT_ALLELE_FREQ BETA SE P N",
       "SNP=RSID CHR=CHR POS=POS LOC=SNPID EA=EFFECT_ALLELE NEA=OTHER_ALLELE EAF=EFFECT_ALLELE_FREQ BETA=BETA SE=SE P=P N=N")
define(37, "ldl.AFR ldl.EAS ldl.EUR ldl.HIS ldl.SAS",
       "rsID CHROM POS_b37 REF ALT N N_studies POOLED_ALT_AF EFFECT_SIZE SE pvalue_neg_log10 pvalue pvalue_neg_log10_GC pvalue_GC",
       "SNP=rsID CHR=CHROM POS=POS_b37 EA=ALT NEA=REF EAF=POOLED_ALT_AF BETA=EFFECT_SIZE SE=SE P=pvalue N=N")
define(37, "ldl.ALL",
       "rsID CHROM POS_b37 REF ALT N N_studies POOLED_ALT_AF pvalue_neg_log10 pvalue lnBF pvalue_neg_log10_GC pvalue_GC METAL_Effect METAL_StdErr METAL_Pvalue",
       "SNP=rsID CHR=CHROM POS=POS_b37 EA=ALT NEA=REF EAF=POOLED_ALT_AF BETA=METAL_Effect SE=METAL_StdErr P=METAL_Pvalue N=N")
define(37, "mdd.ALL mdd.EUR",
       "#CHROM POS ID EA NEA BETA SE PVAL FCAS FCON IMPINFO NEFF NCAS NCON HETI HETDF HETPVAL",
       "SNP=ID CHR=#CHROM POS=POS EA=EA NEA=NEA BETA=BETA SE=SE P=PVAL CA=NCAS CO=NCON NEFF=NEFF")
define(38, "poag.AFR",
       "chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value",
       "CHR=chromosome POS=base_pair_location EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta SE=standard_error P=p_value")
define(38, "poag.ALL",
       "SNP CHR BP A1 A2 FRQ BETA SE P",
       "SNP=SNP CHR=CHR POS=BP EA=A2 NEA=A1 EAF=FRQ BETA=BETA SE=SE P=P")
define(37, "poag.EAS poag.EUR",
       "chromosome base_pair_location variant_id effect_allele other_allele beta standard_error p_value",
       "SNP=variant_id CHR=chromosome POS=base_pair_location LOC=variant_id EA=effect_allele NEA=other_allele BETA=beta SE=standard_error P=p_value")
define(37, "prosc.AFR prosc.AMR prosc.EAS prosc.EUR",
       "chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value reference_allele",
       "CHR=chromosome POS=base_pair_location EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta SE=standard_error P=p_value")
define(37, "ra.EAS ra.EUR",
       "variant_id chromosome base_pair_location effect_allele other_allele beta standard_error p_value variant_id_hg19 base_pair_location_grch38",
       "SNP=variant_id CHR=chromosome POS=base_pair_location LOC=variant_id_hg19 EA=effect_allele NEA=other_allele BETA=beta SE=standard_error P=p_value CHECK38=base_pair_location_grch38")
define(37, "scz.EAS",
       "CHR SNP BP A1 A2 FRQ_A_22778 FRQ_U_35362 INFO OR SE P ngt HetISqt HetDf HetPVa Nca Nco Neff",
       "SNP=SNP CHR=CHR POS=BP EA=A1 NEA=A2 OR=OR SE=SE P=P CA=Nca CO=Nco")
define(37, "scz.EUR",
       "CHR SNP BP A1 A2 FRQ_A_33640 FRQ_U_43456 INFO OR SE P ngt HetISqt HetDf HetPVa Nca Nco Neff",
       "SNP=SNP CHR=CHR POS=BP EA=A1 NEA=A2 OR=OR SE=SE P=P CA=Nca CO=Nco")
define(37, "sle.EAS",
       "variant_id chromosome base_pair_location effect_allele other_allele beta standard_error p_value",
       "SNP=variant_id CHR=chromosome POS=base_pair_location LOC=variant_id EA=effect_allele NEA=other_allele BETA=beta SE=standard_error P=p_value")
define(37, "sle.EUR",
       "chrom pos rsid other_allele effect_allele p beta se OR OR_lower OR_upper",
       "SNP=rsid CHR=chrom POS=pos EA=effect_allele NEA=other_allele BETA=beta OR=OR SE=se P=p")
define(37, "stroke_i.AFR stroke_i.ALL stroke_i.EAS stroke_i.EUR stroke_i.HIS stroke_i.SAS",
       "chromosome base_pair_location effect_allele_frequency beta standard_error p_value odds_ratio ci_lower ci_upper effect_allele other_allele",
       "CHR=chromosome POS=base_pair_location EA=effect_allele NEA=other_allele EAF=effect_allele_frequency BETA=beta OR=odds_ratio SE=standard_error P=p_value")

# Published totals for missing N only. These are not per-variant effective N.
TOTAL = {
    "bip.AFR": "11023",
    "bip.EAS": "80204",
    "bip.EUR": "780742",
    "brac.AFR": "40138",
    "brac.EAS": "127435",
    "brac.EUR": "247173",
    "cd.EAS": "22828",
    "cd.EUR": "40266",
    "cvd_afib.EAS": "36792",
    "cvd_afib.EUR": "1432392",
    "edu.ALL": "931577",
    "edu.EAS": "165232",
    "gout.EAS": "32843",
    "gout.EUR": "642075",
    "poag.AFR": "11275",
    "poag.EAS": "46523",
    "poag.EUR": "192702",
    "prosc.AFR": "80999",
    "prosc.AMR": "30336",
    "prosc.EAS": "106599",
    "prosc.EUR": "726828",
    "ra.EAS": "173633",
    "ra.EUR": "97173",
    "scz.EAS": "58140",
    "scz.EUR": "77096",
    "sle.EAS": "12653",
    "sle.EUR": "14267",
    "stroke_i.AFR": "20924",
    "stroke_i.ALL": "1590566",
    "stroke_i.EAS": "256274",
    "stroke_i.EUR": "1296908",
    "stroke_i.HIS": "5326",
    "stroke_i.SAS": "11134",
    "uc.EAS": "22318",
    "uc.EUR": "45975",
}

def key(s):
    return s.strip().lstrip("#").casefold()

def schema(header, tag, rule):
    names = [key(x) for x in header]
    if not names or not all(names) or len(names) != len(set(names)):
        raise ValueError(f"{tag}: empty or duplicated column names")
    if not rule: raise ValueError(f"No release map for {tag}")
    if rule:
        expected = {key(x) for x in rule["header"].split()}
        if set(names) != expected:
            raise ValueError(f"{tag}: different release/header, missing={sorted(expected-set(names))}, "
                             f"extra={sorted(set(names)-expected)}. Review the field definitions in format.sh")
        chosen = {k:rule[k] for k in FIELDS if rule.get(k)}
    if not {"EA","NEA"} <= chosen.keys() or not ({"CHR","POS"} <= chosen.keys()
            or "LOC" in chosen or "SNP" in chosen) or not ("Z" in chosen or
            ({"BETA","OR"} & chosen.keys() and {"P","SE"} & chosen.keys())):
        raise ValueError(f"{tag}: incomplete mapping")
    if key(chosen["EA"]) == key(chosen["NEA"]):
        raise ValueError(f"{tag}: EA and NEA cannot use the same column")
    missing = set(map(key,chosen.values()))-set(names)
    if missing:
        raise ValueError(f"{tag}: required source columns not found: {sorted(missing)}")
    return {k:names.index(key(source)) for k,source in chosen.items()}


def num(s):
    if s in ("NA", ".", "", "NaN", "nan", "N/A", "-"):
        return None
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except ValueError:
        return None

def positive(s):
    v = num(s)
    return v is not None and v > 0

def chrom(s):
    s = shared.chrom(s)
    return str(int(s)) if s.isdigit() and 1 <= int(s) <= 25 else None

def group(c):
    return "autosomes" if int(c) <= 22 else ("X" if c=="23" else "Y_MT")

def normalize(src, tag, work, a, report):
    counts = report["counts"]
    samples, seen, rng = defaultdict(list), Counter(), random.Random(38)
    rule = rules[tag]
    with ExitStack() as stack:
        with src.open("rb") as probe:
            magic = probe.read(4)
        if magic.startswith(b"PK") or (src.name.endswith(".gz") and not magic.startswith(b"\x1f\x8b")):
            raise ValueError("Expected gzip, found ZIP/plain text/HTML. Extract or compress correctly.")
        opener = gzip.open if magic.startswith(b"\x1f\x8b") else open
        stream = stack.enter_context(opener(src, "rt", encoding="utf-8-sig"))
        first = next((s.strip() for s in stream if s.strip() and not s.startswith("##")), "")
        sep = "\t" if "\t" in first else None
        header = [c.strip() for c in first.split(sep)]
        idx = schema(header, tag, rule)
        report["columns"] = {k:header[i] for k,i in idx.items()}
        report["raw_header"] = header
        columns = H + [k for k in ("Z","NEFF") if k in idx]
        report["output_columns"] = columns
        report["has_beta_source"] = bool({"BETA","OR"} & idx.keys())
        out = {}
        fallback = n_override or TOTAL.get(tag,"-")
        report["fallback_N"] = fallback
        report["examples"] = []
        log = stack.enter_context(gzip.open(work/"input.review.tsv.gz","wt",compresslevel=1))
        log.write("REASON\tDATA_ROW\t"+"\t".join(header)+"\n")

        def reject(reason):
            counts[reason] += 1
            counts["input_rejected"] += 1
            if log:
                log.write(reason+"\t"+str(counts["input"])+"\t"+"\t".join(row[:-1])+"\n")
            if counts["input"] <= 2:
                report["examples"].append({"rejected":reason,"SNP":get("SNP") if "SNP" in idx else get("LOC"),
                    "CHR":get("CHR"),"POS":get("POS"),"EA":get("EA"),"NEA":get("NEA")})

        lines = (raw for raw in stream if raw.strip() and not raw.startswith("##"))
        for raw in lines:
            counts["input"] += 1
            row = raw.rstrip("\r\n").split(sep)
            # Preserve empty interior and final fields (e.g. cvd_afib.EUR and prosc).
            if len(row) < len(header) and sep and all(i<len(row) for i in idx.values()):
                row.extend([""]*(len(header)-len(row)))
                counts["padded_unused_trailing"] += 1
            if len(row) != len(header):
                raise ValueError(f"Data row {counts['input']}: {len(row)} fields vs {len(header)} columns")
            row.append("NA")
            def get(k):
                return row[idx.get(k,-1)].strip()
            ea, nea = get("EA").upper(), get("NEA").upper()
            if not DNA.fullmatch(ea) or not DNA.fullmatch(nea):
                reject("invalid_or_symbolic_pair")
                continue
            if ea==nea:
                reject("identical_alleles")
                continue
            sid, loc = get("SNP"), get("LOC")
            if not RS.fullmatch(sid) and RS.fullmatch(loc):
                sid = loc
            if RS.fullmatch(sid):
                sid = sid.lower()
            else:
                counts["without_rsid"] += 1
                if sid in ("","#NA",".","NA") and loc not in ("","#NA",".","NA"):
                    sid = loc
            c, p = chrom(get("CHR")), get("POS")
            if not c or not p.isdigit() or int(p) < 1:
                match = LOC.match(loc) or LOC.match(sid)
                if match:
                    c, p = chrom(match[1]), match[2]
                elif c and p.endswith(".0") and p[:-2].isdigit():
                    p = p[:-2]
            if not c or not p.isdigit() or not 1 <= int(p) < 2**29:
                reject("no_coordinate")
                continue
            p, part = str(int(p)), group(c)
            b, se, pv, z = get("BETA"), get("SE"), get("P"), get("Z")
            if not positive(se): se = "NA"
            if num(z) is None: z = "NA"
            if num(b) is None: b = "NA"
            odds = num(get("OR")) if "OR" in idx else None
            if odds is not None and odds > 0:
                if b=="NA":
                    b = "%.17g" % math.log(odds)
                    counts["log_OR"] += 1
                else:
                    counts["beta_OR_pairs"] += 1
                    # A rounded OR of 1 cannot test the sign. The native beta has priority.
                    if (odds-1)*float(b) < 0:
                        reject("sign_conflict_OR")
                        continue
                    if abs(math.log(odds)-float(b)) > max(0.005,0.02*abs(float(b))):
                        counts["beta_OR_distance"] += 1
            if z!="NA" and b!="NA":
                counts["beta_Z_pairs"] += 1
                if float(b)*float(z) < 0:
                    reject("sign_conflict_Z")
                    continue
                if se!="NA" and abs(float(b)/float(se)-float(z))>max(0.01,0.02*abs(float(z))):
                    counts["beta_Z_distance"] += 1
            if num(pv) is None or not 0 <= float(pv) <= 1:
                if z != "NA" or (b != "NA" and se != "NA"):
                    zval = float(z) if z != "NA" else float(b)/float(se)
                    pv = "%.16g" % math.erfc(abs(zval)/math.sqrt(2))
                    counts["P_derived"] += 1
                else:
                    pv = "NA"
            if b=="NA" or (se=="NA" and pv=="NA"):
                reject("no_association_stat")
                continue
            if "CASE_AF" in idx and "CTRL_AF" in idx and pv!="NA" and float(pv)<0.01 and b!="NA":
                ca,co = num(get("CASE_AF")),num(get("CTRL_AF"))
                if ca is not None and co is not None and ca!=co and float(b)!=0:
                    # Frequency differences need not match adjusted estimates at every variant.
                    counts["AF_agree" if (ca-co)*float(b)>0 else "AF_disagree"] += 1
            n = get("N")
            if not positive(n):
                if positive(get("CA")) and positive(get("CO")):
                    n = "%.15g" % (float(get("CA"))+float(get("CO")))
                    counts["N_case_control"] += 1
                elif positive(fallback):
                    n = fallback
                    counts["N_release_or_override"] += 1
                else:
                    n = "NA"
                    counts["N_missing"] += 1
            eaf = get("EAF")
            if num(eaf) is None or not 0 <= float(eaf) <= 1:
                eaf = "NA"
                counts["EAF_missing"] += 1
            if part not in out:
                out[part] = stack.enter_context((work/part).open("w"))
            fields = [sid or "NA",c,p,ea,nea,eaf,n,b,se,pv]
            if "Z" in idx:
                fields.append(z)
            if "NEFF" in idx:
                fields.append(get("NEFF") if positive(get("NEFF")) else "NA")
            if counts["input"]<=2:
                report["examples"].append(dict(zip(columns,fields,strict=True)))
            if "CHECK38" in idx:
                fields.append(get("CHECK38") or "NA")
            out[part].write("\t".join(fields)+"\n")
            counts["normalized"] += 1
            if part != "rs_only" and len(ea)==len(nea)==1:
                seen[part] += 1
                reservoir = samples[part]
                k = len(reservoir) if len(reservoir)<2048 else rng.randrange(seen[part])
                if k<2048:
                    v = (sid,c,p,ea,nea)
                    if k==len(reservoir): reservoir.append(v)
                    else: reservoir[k] = v
    if counts["input"] != counts["input_rejected"]+counts["normalized"]:
        raise RuntimeError("Input count mismatch")
    if not out or counts["normalized"] < 0.5 * counts["input"]:
        raise ValueError("Less than half the rows were usable. Verify input schema: "+str(counts))
    if counts["AF_disagree"]>=50 and counts["AF_disagree"]>counts["AF_agree"]*2:
        raise ValueError("Systematic disagreement between case-control A1 frequency and effect direction")
    return {part:samples[part] for part in out}

def matcher(a, build):
    return shared.RsidBlockMapper(str(a.refs[build]), str(a.cache), str(build))

def lifted_sample(query,a,work):
    # A workstation may already have retired its hg19 dbSNP table.
    # Compare direct hg38 hits with hg19->38 projections on the exact same sampled SNVs.
    with (work/"test.bed").open("w") as f:
        for i,(_,c,p,ea,nea) in enumerate(query):
            print(shared.ucsc(c),int(p)-1,p,i,0,"+",file=f,sep="\t")
    sp.run([a.lift,str(work/"test.bed"),str(a.chain),str(work/"test.out"),str(work/"test.fail")],
           check=True,stdout=sp.DEVNULL,stderr=sp.DEVNULL)
    transformed, keys = [], []
    with (work/"test.out").open() as f:
        for line in f:
            name,start,end,idx,_,strand = line.split()[:6]
            i = int(idx)
            c = chrom(name)
            if not c or int(end)-int(start)!=1: continue
            ea,nea = query[i][3:]
            if strand=="-":
                ea,nea = shared.reverse_complement(ea),shared.reverse_complement(nea)
            transformed.append((".",c,end,ea,nea))
            keys.append(i)
    hits = [("","unmapped")]*len(query)
    with closing(matcher(a,38)) as m:
        for i,val in zip(keys,m.resolve(transformed) if transformed else [],strict=True):
            hits[i] = val
    return hits

def build_check(sample, a, tag, part, report, work):
    sample = list({v[1:3]:v for v in sample}.values())
    query = [(".",*v[1:]) for v in sample]
    evidence = Counter(sample=len(sample))
    hits = {}
    for build in (37,38):
        if build==37 and not a.refs[37].is_file():
            hits[37] = lifted_sample(query,a,work) if query else []
            report["test37"] = "chain_to_dbsnp38"
            continue
        with closing(matcher(a,build)) as m:
            hits[build] = m.resolve(query) if query else []
    per_chr = defaultdict(Counter)
    for (sid,sc,*_), (r37,_), (r38,_) in zip(sample,hits[37],hits[38]):
        exact = sid.lower() if RS.fullmatch(sid) else None
        # An exact rsID resolves an otherwise uninformative match on both assemblies.
        if r37 and (not r38 or (r37 != r38 and r37 == exact)):
            evidence["only37"] += 1
            per_chr[sc][37] += 1
        elif r38 and (not r37 or (r37 != r38 and r38 == exact)):
            evidence["only38"] += 1
            per_chr[sc][38] += 1
        if r37 and r37 == exact: evidence["rs37"] += 1
        if r38 and r38 == exact: evidence["rs38"] += 1
    report["build"][part] = dict(evidence)
    x,y = evidence["only37"],evidence["only38"]
    winner = 37 if x>y else 38
    label = f"{tag}.{part}"
    if x+y >= 10 and min(x,y) > .1*(x+y):
        raise ValueError(f"{label}: mixed or contradictory GRCh evidence {dict(evidence)}")
    if max(x,y) < max(20, len(sample)*.2):
        raise ValueError(f"{label}: insufficient GRCh evidence {dict(evidence)}. Check dbSNP and source build.")
    if str(winner)!=grch and not (tag in ("cad.ALL","cad.AFR","cad.HIS","cad.EUR") and part=="X" and winner==38):
        raise ValueError(f"{label}: observed GRCh{winner} conflicts with --grch {grch}. Check the release.")
    for sc,votes in per_chr.items():
        other = 38 if winner==37 else 37
        if votes[other]>=10 and votes[other]>votes[winner]*2:
            raise ValueError(f"{label}: contradictory evidence on chromosome {sc}: {votes}")
    report["build"][part].update(source=winner)
    return winner

def sort_cmd(work,*keys):
    return ["sort","--parallel=1","-T",str(work),"-S","384M","-t","\t",*keys]

def lift(work,a,report,parts,qc,review):
    if not a.chain.is_file() or not shutil.which(a.lift):
        raise FileNotFoundError(f"GRCh37 requires UCSC liftOver and chain: {a.lift} {a.chain}")
    raw, out = work/"source.tsv", work/"lifted.gz"
    with raw.open("w") as dst:
        lift_cols = report["output_columns"] + (["EXPECTED_BP38"] if "CHECK38" in report["columns"] else [])
        dst.write("\t".join(lift_cols)+"\n")
        for part in parts:
            with (work/part).open() as src:
                shutil.copyfileobj(src,dst)
            (work/part).unlink()
    command = [sys.executable,str(HERE/"format.py"),"liftover","--input",str(raw),
               "--output",str(out),"--chain",str(a.chain),"--qc-prefix",str(qc),
               "--source-build","37","--target-build","38","--replace","TRUE","--liftOver",a.lift]
    if a.fa37 and a.fa38:
        command += ["--source-fasta",str(a.fa37),"--target-fasta",str(a.fa38),"--add-ref-allele"]
    sp.run(command,check=True,env=dict(os.environ,FILL_EAF="FALSE",TMPDIR=str(work)))
    state = Path(str(qc)+".liftover.state.json")
    report["lift"] = json.loads(state.read_text())["counts"]
    state.unlink()  # Never let a transient state file masquerade as a published result.
    raw.unlink()
    mapped = work/"mapped.38"
    cols = report["output_columns"]
    with gzip.open(out,"rt") as gz, mapped.open("w") as dst:
        header = next(gz).rstrip("\n").split("\t")
        use = [header.index(x) for x in cols]
        chk = header.index("EXPECTED_BP38") if "EXPECTED_BP38" in header else None
        for line in gz:
            row = line.rstrip("\n").split("\t")
            if "NA" in (row[use[3]],row[use[4]]):
                report["counts"]["unresolved_lift_alleles"] += 1
                review.write("unresolved_lift_alleles\t"+"\t".join(row[i] for i in use[:5])+"\tNA\n")
                continue
            if chk is not None and row[chk].isdigit() and int(row[chk])>0 and len(row[use[3]])==len(row[use[4]])==1:
                if int(row[chk])!=int(row[use[2]]):
                    report["counts"]["BP38_conflict"] += 1
                    review.write("BP38_conflict_expected_"+row[chk]+"\t"+"\t".join(row[i] for i in use[:5])+"\tNA\n")
                    continue
                report["counts"]["BP38_verified"] += 1
            dst.write("\t".join(row[i] for i in use)+"\n")
    out.unlink()
    return mapped

def write_target(paths,work,a,report,target,review):
    counts = report["counts"]
    cmd = sort_cmd(work,"-k2,2n","-k3,3n","-k1,1")+list(map(str,paths))
    with closing(matcher(a,38)) as ids, target.open("wb") as fo, sp.Popen(
            cmd,stdout=sp.PIPE,text=True) as ordered, sp.Popen(
            ["bgzip","-@","2","-c"],stdin=sp.PIPE,text=True,stdout=fo) as bg:
        bg.stdin.write("\t".join(report["output_columns"])+"\n")
        while True:
            rows = [s.rstrip("\n").split("\t") for s in islice(ordered.stdout,100000)]
            if not rows: break
            # Force revalidation even when the incoming ID looks like a perfectly good rsID.
            result = ids.resolve([(".",*r[1:5]) for r in rows])
            for r,(snp,reason) in zip(rows,result,strict=True):
                if len(r)>len(report["output_columns"]) and "CHECK38" in report["columns"]:
                    r.pop()  # optional source-only check for non-lifted RA rows
                if len(r)!=len(report["output_columns"]):
                    raise RuntimeError("Unexpected target row width")
                old = r[0]
                if reason == "mapped":
                    if old == snp:
                        status = "verified"
                    else:
                        status = "corrected" if RS.fullmatch(old) else "filled"
                else:
                    status = reason
                    snp = ":".join(r[1:5])
                if status in ("unmatched","ambiguous","corrected"):
                    review.write(status+"\t"+"\t".join(r[:5])+"\t"+snp+"\n")
                counts[status] += 1
                if unmatched=="drop" and status in ("unmatched","ambiguous"):
                    counts["dropped_unmatched"] += 1
                    continue
                r[0] = snp
                bg.stdin.write("\t".join(r)+"\n")
                counts["output"] += 1
                if r[6] != "NA": counts["with_N"] += 1
        bg.stdin.close()
        if bg.wait() or ordered.wait():
            raise RuntimeError("sort/bgzip failed")
    if sum(counts[k] for k in ("verified","filled","corrected","unmatched","ambiguous")) != counts["output"]+counts["dropped_unmatched"]:
        raise RuntimeError("rsID tally mismatch")
    if not counts["output"] or not sum(counts[k] for k in ("verified","filled","corrected")):
        raise ValueError("No verified GRCh38 variants. Check dbSNP, genome build and allele coding.")
    if counts["output"] + counts["dropped_unmatched"] < counts["normalized"]*0.5:
        raise ValueError("Loss of more than half of the normalized rows. Inspect the build, chain and allele audit.")
    sp.run(["bgzip","-t",str(target)],check=True)
    sp.run(["tabix","-S","1","-s","2","-b","3","-e","3",str(target)],check=True)
    if not sp.check_output(["tabix","-l",str(target)]).strip():
        raise ValueError("Empty GWAS index")
    Path(str(target)+".grch").write_text("38\n")

def stamp(p):
    if not p or not Path(p).is_file():
        return None
    p = Path(p)
    st = p.stat()
    return [str(p.resolve()),st.st_size,st.st_mtime_ns]


def signature(src,a):
    deps=[src,script,shared.__file__,shared.ref_alleles.__file__,a.chain,
          shutil.which(a.lift),a.refs[37],a.refs[38]]
    for fa in (a.fa37,a.fa38):
        if fa: deps.extend((fa,str(fa)+".fai",str(fa)+".gzi"))
    return [grch,unmatched,n_override,[stamp(x) for x in deps]]

def run_one(tag,src,a):
    folder=root/tag
    qc=folder/'qc'
    target=folder/'gwas'/(tag+'.gz')
    receipt=qc/(tag+'.format.json')
    if any(p.is_symlink() for p in (folder,folder/'gwas',qc,target,receipt)):
        raise ValueError(f"Use physical output paths: {folder}")
    if any(src==p or src.is_relative_to(p) for p in (root,a.cache)):
        raise ValueError(f"Refusing to read raw data from the output tree: {src}")
    if Path(str(src)+'.aria2').exists(): raise ValueError("Incomplete download: "+str(src))
    sig=signature(src,a)
    qc.mkdir(parents=True,exist_ok=True)
    target.parent.mkdir(exist_ok=True)
    # Lock the per-trait QC directory. Different LSF jobs never share outputs.
    lock=os.open(qc,os.O_RDONLY)
    try:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        def outputs():
            return [stamp(str(target)+ext) for ext in ('','.tbi','.grch')]
        if target.exists() and replace!="TRUE":
            old=json.loads(receipt.read_text()) if receipt.exists() else {}
            if (old.get("signature")==sig and old.get("outputs")==outputs()
                and all(outputs()) and old.get("status")=="OK"):
                print(f"REUSED {tag} {target}",flush=True)
                return
            raise FileExistsError(f"Existing output differs: {target}. Inspect before --replace TRUE.")
        if target.exists() and (folder/'pgs').exists():
            raise ValueError(f"Back up existing PGS before replacing {target}")
        print(f"GRCh{grch} {src} -> GRCh38 {target}",flush=True)
        report=dict(id=tag,raw=str(src),source_build=int(grch),target=38,
                    role="reference" if tag.startswith("cad.XXX") else
                         "pooled" if tag.endswith(".ALL") else "input",
                    counts=Counter(),build={},hm3=False,thin=False)
        with tempfile.TemporaryDirectory(prefix=".format-",dir=folder) as d:
            work=Path(d)
            artifacts=work/'qc'
            artifacts.mkdir()
            prefix=artifacts/tag
            groups=normalize(src,tag,work,a,report)
            builds={k:build_check(v,a,tag,k,report,work) for k,v in groups.items()}
            (work/'input.review.tsv.gz').rename(str(prefix)+'.input.review.tsv.gz')
            files=[work/k for k,b in builds.items() if b==38]
            old=[k for k,b in builds.items() if b==37]
            result=work/target.name
            with gzip.open(str(prefix)+'.rsid.review.tsv.gz','wt',compresslevel=1) as review:
                review.write("REASON\tSOURCE_ID\tCHR\tPOS\tEA\tNEA\tOUTPUT_ID\n")
                if old: files.append(lift(work,a,report,old,prefix,review))
                write_target(files,work,a,report,result,review)
            if signature(src,a)!=sig: raise RuntimeError("Source or reference changed during processing")
            (artifacts/(tag+'.grch')).write_text('38\n')
            (artifacts/(tag+'.format.nrow.tsv')).write_text(f"{tag}\t{report['counts']['output']}\n")
            # All computation finished before replacing any final file.
            installation=[(Path(str(result)+x),Path(str(target)+x)) for x in ('','.tbi','.grch')]
            installation += [(p,qc/p.name) for p in artifacts.iterdir()]
            displaced=[]
            installed=[]
            try:
                for _,p in installation+[(None,receipt),(None,Path(str(target)+'.csi'))]:
                    if p.exists():
                        backup=work/("prev-"+str(len(displaced)))
                        p.rename(backup)
                        displaced.append((backup,p))
                for tmp,p in installation:
                    tmp.rename(p)
                    installed.append(p)
                report.update(status="OK",signature=sig,outputs=outputs())
                tmp=work/"complete.json"
                tmp.write_text(json.dumps(report,indent=2)+"\n")
                tmp.rename(receipt)
            except BaseException:
                for p in installed: p.unlink(missing_ok=True)
                for backup,p in displaced: backup.rename(p)
                raise
        print(f"OK {tag} {dict(report['counts'])}",flush=True)
    finally:
        os.close(lock)

raw=Path(raw_dir).resolve()
root=Path(project).resolve()/'common'
if root.is_symlink() or raw.is_relative_to(root) or root.is_relative_to(raw):
    sys.exit("Use separate raw/ and common/ directories")
tags=select.split(',')
if len(set(tags))!=len(tags): sys.exit("Duplicate --gwas IDs")
sources={}
for tag in tags:
    if tag not in rules: sys.exit(f"{tag}: not in the audited main release")
    b=rules[tag]['source_build']
    if b!=grch: sys.exit(f"{tag}: expected GRCh{b}, received --grch {grch}")
    paths=[Path(explicit)] if explicit else [raw/(tag+s) for s in ('.gz','.tsv.gz','.txt.gz')]
    matches=[p for p in paths if p.is_file()]
    if len(matches)!=1: sys.exit(f"{tag}: expected one file in {raw}, found {matches}")
    sources[tag]=matches[0].resolve()
annot=Path(os.getenv("DIR_ANNOT",DATA/"annot"))/"dbsnp"
a=SimpleNamespace(cache=Path(cache).resolve(),chain=Path(chain).resolve(),lift=lift_bin,
                  refs={37:Path(os.getenv('GWAS_DBSNP37',annot/'rsids-v154-hg19.tsv.gz')).resolve(),
                        38:Path(database or os.getenv('GWAS_DBSNP38',annot/'rsids-v154-hg38.tsv.gz')).resolve()},
                  fa37=None,fa38=None)
if a.refs[37]==a.refs[38]: sys.exit("dbSNP37 and dbSNP38 must be distinct")
if not a.refs[38].is_file(): sys.exit("Missing dbSNP38: "+str(a.refs[38]))
for exe in ('bgzip','tabix','sort'):
    if not shutil.which(exe): sys.exit("Missing executable: "+exe)
if grch=='37' or not a.refs[37].is_file():
    if not a.chain.is_file() or not shutil.which(a.lift):
        sys.exit(f"Need liftOver and chain: {lift_bin} {chain}")
if grch=='37':
    pair=[Path(os.getenv(f"IMP_FASTA{b}",DATA/f"gen/1hgp/{b}/fasta/GRCH{b}.fasta.gz")).resolve() for b in (37,38)]
    if all(Path(str(f)+x).is_file() for f in pair for x in
           (("",".fai",".gzi") if f.suffix in (".gz",".bgz",".bgzf") else ("",".fai"))):
        a.fa37,a.fa38=pair
    elif os.getenv("IMP_FASTA37") or os.getenv("IMP_FASTA38"):
        sys.exit("Check both IMP_FASTA37 and IMP_FASTA38 and their indexes")
    else:
        print("No paired FASTA. Unresolved GRCh37 indels will be excluded and counted.",flush=True)
a.cache.mkdir(parents=True,exist_ok=True)
# On LSF the original dispatcher splits the CSV before entering this worker.
if len(tags)==1:
    run_one(tags[0],sources[tags[0]],a)
else:
    failed=[]
    with ThreadPoolExecutor(max_workers=int(jobs)) as pool:
        futures={pool.submit(run_one,name,src,a):name for name,src in sources.items()}
        for fut in as_completed(futures):
            try: fut.result()
            except Exception as exc:
                failed.append(futures[fut])
                print("FAILED",futures[fut],exc,file=sys.stderr)
    if failed: sys.exit("Failed GWAS: "+",".join(failed))
PY_GWAS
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
