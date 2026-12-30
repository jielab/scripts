"""Prepare Enrichr results on the login node and read this run's response offline."""
import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import tempfile
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from uuid import uuid4

SERVER = "https://maayanlab.cloud/Enrichr/"
DATABASES = {"GO_Biological_Process_2023": "GO_Biological_Process", "Reactome_2022": "Reactome",
             "KEGG_2021_Human": "KEGG_Human"}


def query(genes):
    boundary = str(uuid4())
    body = (f'--{boundary}\r\nContent-Disposition: form-data; name="list"\r\n\r\n'
            + "\n".join(genes) + f'\r\n--{boundary}--\r\n').encode()
    request = Request(SERVER+"addList", data=body, headers={"Content-Type":"multipart/form-data; boundary="+boundary})
    with urlopen(request, timeout=60) as response:
        list_id = json.load(response)["userListId"]
    records = {}
    for database in DATABASES:
        url = SERVER+"enrich?"+urlencode({"userListId":list_id,"backgroundType":database})
        with urlopen(url, timeout=90) as response:
            records[database] = json.load(response)[database]
    return {"genes":genes,"server":SERVER,"userListId":list_id,"results":records}


def flatten(bundle, genes):
    if bundle["genes"] != genes or set(bundle["results"]) != set(DATABASES):
        raise ValueError("Enrichr response does not match the current protein list and libraries. Check the query gene list and database names.")
    for database, group in DATABASES.items():
        for row in bundle["results"][database]:
            _, term, p, _, _, hits, q = row[:7]
            if not isinstance(hits,list) or not all(0 <= float(v) <= 1 for v in (p,q)):
                raise ValueError(f"Invalid Enrichr result for {database}/{term}")
            yield dict(Term=term,P_value=p,Adjusted_P_value=q,Genes=";".join(hits),Overlap_n=len(hits),
                       Database=database,Database_group=group,Background="Enrichr default",Gene_set="Overlap_candidates")


PATHWAY = Path("ygb/05mechanism/protein/M2/PPI_pathway")
GENE_LIST = "Protein_overlap_gene_list.txt"
RESPONSE = "Enrichr_response.json"


def gene_list(folder):
    path = folder / GENE_LIST
    if not path.is_file():
        raise ValueError(f"Run diet.sh run first. Current protein gene list is missing: {path}")
    genes = sorted({s.strip().upper() for s in path.read_text().splitlines() if s.strip()})
    if not genes:
        raise ValueError(f"Current overlap gene list is empty: {path}")
    return genes


def prepare(folder):
    if os.environ.get("LSB_JOBID"):
        raise ValueError("Run ./diet.paper.sh prepare-enrichr directly on the login node.")
    genes = gene_list(folder)
    bundle = query(genes)
    if not list(flatten(bundle, genes)):
        raise ValueError("Enrichr returned no terms")
    bundle["queried_utc"] = datetime.now(timezone.utc).isoformat()
    with tempfile.NamedTemporaryFile("w", dir=folder, delete=False) as stream:
        json.dump(bundle,stream)
    dest = folder / RESPONSE
    os.replace(stream.name,dest)
    print(f"Saved Enrichr response for {len(genes)} genes in {dest}")


def current_rows(folder):
    genes = gene_list(folder)
    response = folder / RESPONSE
    if not response.is_file():
        raise ValueError(f"Missing current-run response: {response}. Run ./diet.paper.sh prepare-enrichr on the login node.")
    try:
        rows = list(flatten(json.loads(response.read_text()), genes))
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Invalid Enrichr response in {response} ({exc}). Run ./diet.paper.sh prepare-enrichr on the login node.") from exc
    if not rows: raise ValueError(f"No Enrichr terms in {response}. Run ./diet.paper.sh prepare-enrichr on the login node.")
    return rows


def export(folder, output):
    rows = current_rows(folder)
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile("w",dir=output.parent,newline="",delete=False) as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    os.replace(stream.name,output)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="action")
    sub.required=True  # Python 3.6 does not accept the required keyword here.
    online = sub.add_parser("prepare", help="Fetch the current-run gene-set results on the login node")
    online.add_argument("--dir-output", type=Path, help="The same analysis root used by diet.sh")
    online.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1]/"config/diet.json")
    offline=sub.add_parser("export")
    offline.add_argument("--folder",type=Path,required=True)
    offline.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if a.action=="prepare":
        paths = json.loads(a.config.read_text()).get("paths", {})
        # Keep the pipeline path precedence without importing its Python 3.7+ code.
        value = a.dir_output or os.getenv("DIET_OUTDIR") or paths.get("output") or Path(os.environ["ANALYSIS_ROOT"])/"diet"
        root = Path(os.path.expandvars(str(value))).expanduser().resolve()
        prepare(Path(root)/"main/dose"/PATHWAY)
    else:
        export(a.folder,a.output)


if __name__ == "__main__":
    try:
        main()
    except (KeyError, OSError, ValueError) as error:
        raise SystemExit(f"Enrichr: {error}")
