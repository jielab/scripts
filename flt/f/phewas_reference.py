"""Fetch original database association records on the login host for this run's lead rsIDs."""
import argparse
import csv
import hashlib
import json
import os
import re
import time
from datetime import datetime, timezone
from http.cookiejar import CookieJar
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, build_opener, HTTPCookieProcessor


def request(opener,url,data=None,headers=None):
    for attempt in range(4):
        try:
            with opener.open(Request(url,data=data,headers=headers or {}),timeout=90) as response:
                return response.read()
        except HTTPError as exc:
            if attempt==3 or (exc.code not in {429,500,502,503,504}):
                raise
            delay = exc.headers.get("Retry-After","")
            time.sleep(int(delay) if delay.isdigit() else 4*(attempt+1))
        except (URLError,TimeoutError):
            if attempt==3:
                raise
            time.sleep(4*(attempt+1))


def jwt():
    token=os.getenv("OPENGWAS_JWT")
    if token:
        return token
    for folder in [Path.home(),Path(os.getenv("USERPROFILE",str(Path.home())))]:
        file=folder/".config/opengwas/.Renviron"
        if file.exists():
            for line in file.read_text().splitlines():
                key,_,value=line.partition("=")
                if key.strip()=="OPENGWAS_JWT":
                    return value.strip().strip("'\042")
    raise ValueError("OpenGWAS needs OPENGWAS_JWT or ~/.config/opengwas/.Renviron on the login host")


def records(source,payload,rsid):
    if source=="OpenGWAS":
        if not isinstance(payload,list) or len(payload)>=100000:
            raise ValueError(f"Invalid or truncated OpenGWAS response for {rsid}")
        if any(not {"rsid","p","trait","id"} <= r.keys() for r in payload):
            raise ValueError(f"Incomplete OpenGWAS record for {rsid}")
        return [{"query_snp":rsid,"study_id":r["id"],"trait":r["trait"],"p":r["p"],
                 "n":r.get("n",r.get("sample_size")),"ea":r.get("ea"),"nea":r.get("nea"),
                 "beta":r.get("beta"),"se":r.get("se"),"record_id":r["id"]} for r in payload if r["rsid"]==rsid]
    if not isinstance(payload,dict) or payload.get("type")!="SNP" or payload.get("error") not in ("","SNP_not_found"):
        raise ValueError(f"Invalid GWAS Atlas response for {rsid}")
    rows=payload["data"]
    if not isinstance(rows,list) or any(len(r)!=9 for r in rows):
        raise ValueError(f"Incomplete GWAS Atlas variant records for {rsid}")
    return [dict(query_snp=rsid,study_id=f"atlas:{r[0]}",p=r[1],pmid=r[2],year=r[3],atlas_domain=r[4],
                 trait=r[5],n=r[6],ea=r[7],nea=r[8],record_id=f"atlas:{r[0]}") for r in rows]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline",action="store_true")
    args=parser.parse_args()
    folder=Path(os.environ["FLT_PHEWAS_CACHE"])/"reference-variants"
    native=Path(os.environ["FLT_NATIVE"])
    with (native/"leadSNPs.txt").open() as f:
        ids=sorted({r["rsID"] for r in csv.DictReader(f,delimiter="\t")})
    if not ids or not all(re.fullmatch(r"rs\d+",r) for r in ids):
        raise ValueError("Invalid native lead variants")
    opener=build_opener(HTTPCookieProcessor(CookieJar()))
    csrf=None
    rows=[]; coverage=[]
    for source in ("OpenGWAS","GWASAtlas"):
        for rsid in ids:
            path=folder/source/(rsid+".json")
            if path.is_file():
                snapshot=json.loads(path.read_text())
            else:
                if args.offline:
                    coverage.append(dict(query_snp=rsid,source=source,status="not_cached"))
                    continue
                if source=="OpenGWAS":
                    url="https://api.opengwas.io/api/phewas"
                    body=json.dumps(dict(variant=[rsid],pval=1e-5,index_list=[])).encode()
                    headers={"Content-Type":"application/json","Authorization":"Bearer "+jwt()}
                else:
                    base="https://atlas.ctglab.nl/PheWAS"
                    if not csrf:
                        html=request(opener,base).decode()
                        match=re.search(r'<meta\s+name=["\']csrf-token["\']\s+content=["\']([^"\']+)',html,re.I)
                        if not match:
                            raise ValueError("GWAS Atlas did not return its public form")
                        csrf=match.group(1)
                    url=base+"/getData";body=urlencode(dict(text=rsid,ids="",maxP="1")).encode()
                    headers={"X-CSRF-TOKEN":csrf,"Referer":base,"X-Requested-With":"XMLHttpRequest"}
                payload=json.loads(request(opener,url,body,headers))
                records(source,payload,rsid)
                snapshot=dict(rsid=rsid,source=source,url=url,utc=datetime.now(timezone.utc).isoformat(),payload=payload)
                path.parent.mkdir(parents=True,exist_ok=True)
                with NamedTemporaryFile("w",dir=path.parent,delete=False) as tmp:
                    json.dump(snapshot,tmp,allow_nan=False)
                os.replace(tmp.name,path)
                time.sleep(.25)
            if snapshot["rsid"]!=rsid or snapshot["source"]!=source:
                raise ValueError(f"Snapshot identity mismatch: {path}")
            matches=records(source,snapshot["payload"],rsid)
            if args.offline:
                rows.extend(dict(r,source=source) for r in matches if float(r["p"])<1e-5)
                coverage.append(dict(query_snp=rsid,source=source,status="complete",records_returned=len(matches),
                    database_status=(snapshot["payload"].get("error") or "queried") if source=="GWASAtlas" else "queried",
                    utc=snapshot["utc"],sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    if args.offline:
        dest=Path(os.environ["FLT_TMP"])/"phewas-records";dest.mkdir(parents=True,exist_ok=True)
        for name,cols,data in (("records","query_snp source study_id trait p beta se n ea nea record_id pmid year atlas_domain",rows),
                               ("coverage","query_snp source status records_returned database_status utc sha256",coverage)):
            with (dest/(name+".tsv")).open("w",newline="") as f:
                writer=csv.DictWriter(f,cols.split(),delimiter="\t",lineterminator="\n")
                writer.writeheader();writer.writerows(data)


if __name__=="__main__":
    main()
