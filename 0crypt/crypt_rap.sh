#!/usr/bin/env bash
set -euo pipefail
umask 077
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
# Deterministic seven-digit IDs -> five letters; each file is independent.
# Original inputs only; outputs go to raw/.
# Sensitive plaintext .link files stay beside the original inputs.
test -r /mnt/d/files/ygb.key || { echo "Missing key: /mnt/d/files/ygb.key" >&2; exit 1; }

python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/death.tsv.gz --column 1,2 --file-out /mnt/d/phe/ygb/rap/raw/death.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/death_cause.tsv.gz --column 1,2,3 --file-out /mnt/d/phe/ygb/rap/raw/death_cause.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/gp_clinical.tsv.gz --column 1 --file-out /mnt/d/phe/ygb/rap/raw/gp_clinical.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/gp_registrations.tsv.gz --column 1 --file-out /mnt/d/phe/ygb/rap/raw/gp_registrations.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/gp_scripts.tsv.gz --column 1 --file-out /mnt/d/phe/ygb/rap/raw/gp_scripts.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/hesin.tsv.gz --column 1,2 --file-out /mnt/d/phe/ygb/rap/raw/hesin.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/hesin_critical.tsv.gz --column 1,2,3 --file-out /mnt/d/phe/ygb/rap/raw/hesin_critical.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/hesin_delivery.tsv.gz --column 1,2,3 --file-out /mnt/d/phe/ygb/rap/raw/hesin_delivery.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/hesin_diag.tsv.gz --column 1,2,3 --file-out /mnt/d/phe/ygb/rap/raw/hesin_diag.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/hesin_maternity.tsv.gz --column 1,2 --file-out /mnt/d/phe/ygb/rap/raw/hesin_maternity.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/hesin_oper.tsv.gz --column 1,2,3 --file-out /mnt/d/phe/ygb/rap/raw/hesin_oper.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/hesin_psych.tsv.gz --column 1,2 --file-out /mnt/d/phe/ygb/rap/raw/hesin_psych.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/pheno.tsv.gz --column 1 --file-out /mnt/d/phe/ygb/rap/raw/pheno.tsv.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/prot.tab.gz --column 1 --file-out /mnt/d/phe/ygb/rap/raw/prot.tab.gz
python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/withdrawal.csv --column 1 --file-out /mnt/d/phe/ygb/rap/raw/withdrawal.csv --skip-lines 0

python3 "$here/crypt_ID.py" encrypt --key /mnt/d/files/ygb.key --file-in /mnt/d/phe/ygb/rap/raw🈲/ygb_rel.dat --file-out /mnt/d/phe/ygb/rap/raw/ygb_rel.dat --column 1,2 --delimiter ' ' --skip-lines 1 --first-part FALSE
python3 "$here/check_links.py" --dir-in /mnt/d/phe/ygb/rap/raw🈲 --key-file /mnt/d/files/ygb.key

# Rebuild derived files after all encryption commands succeed; replace existing outputs.
bash "$here/../ygb/phe.sh" phe \
  --submit local \
  --phenotype-dir /mnt/d/phe/ygb \
  --phenotype-input /mnt/d/phe/ygb/rap/raw/pheno.tsv.gz \
  --step prep_raw,extract_fod,extract_pheno,extract_multi,process_linked \
  --datasets vip,bbc,img,met,death,diet \
  --overwrite-multi \
  --run-r FALSE
python3 "$here/extract_cols.py" --file-in /mnt/d/phe/ygb/rap/raw/pheno.tab.gz --output-dir /mnt/d/phe/ygb/rap --columns "$here/crypt.columns.json" --overwrite
# Rebuild birth-year dependencies with the NEW IDs before deriving SRD dates.
mkdir -p /mnt/d/phe/ygb/Rdata
bash "$here/../ygb/phe.sh" phe \
  --submit local \
  --phenotype-dir /mnt/d/phe/ygb \
  --step data_qc,vip_phe,srd
