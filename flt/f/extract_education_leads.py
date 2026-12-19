"""Reconstruct the independent education instruments from Okbay 2016 supplementary data.

Usage: python f/extract_education_leads.py publisher.xlsx education-discovery-leads.tsv
"""
import argparse
import csv
import math
from statistics import NormalDist

from openpyxl import load_workbook


def extract(source, destination):
    wb = load_workbook(source, read_only=True, data_only=True)
    def variants(sheet):
        return {r[0]: r for r in wb[sheet].values if str(r[0]).startswith("rs")}
    pooled = variants("1.11 EduYears SNPs")
    replication_table = variants("1.15 Out-of-Sample Repl.")
    if not pooled:
        raise ValueError("No pooled-sex discovery variants in the specified study table")
    with open(destination, "w", newline="") as dest:
        w = csv.writer(dest, delimiter="\t", lineterminator="\n")
        w.writerow(["SNP","CHR","POS_b37","EA","EAF","BETA","SE","P","SE_source"])
        for snp, row in pooled.items():
            beta, p = row[5:7]
            if snp in replication_table:
                disc = replication_table[snp]
                # Alleles can differ between tables. SE is sign-invariant.
                if not math.isclose(abs(beta), abs(disc[5]), abs_tol=1e-7):
                    raise ValueError(f"Inconsistent discovery effect: {snp}")
                se, how = disc[6], "Table 1.15 discovery column"
            else:
                se, how = abs(beta) / -NormalDist().inv_cdf(p/2), "Table 1.11 absolute beta / two-sided normal Z"
            w.writerow([snp,*row[1:6],se,p,how])
    wb.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source")
    parser.add_argument("destination")
    args = parser.parse_args()
    extract(args.source, args.destination)
