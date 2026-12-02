#!/usr/bin/env python3
"""Public seed-predation source audit (no authentication).
Published data availability statement DOI 10.1002/ajb2.70207: https://osf.io/ep2nt/.
No raw records or location names saved.
"""
from pathlib import Path
import io, json, hashlib, urllib.request, urllib.parse, re
import pandas as pd
OUT=Path("analysis_results_predation_v82");OUT.mkdir(exist_ok=True)
def get(url,cap=8_000_000):
    p=urllib.parse.urlsplit(url)
    if p.scheme!="https" or p.hostname not in {"api.osf.io","osf.io","files.osf.io"}:raise ValueError("unexpected source host")
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Scientific-reproducibility-audit/0.1"}),timeout=30) as r:
        b=r.read(cap+1)
        if len(b)>cap:raise ValueError("download limit")
        return b
def main():
    report={"source":"https://doi.org/10.1002/ajb2.70207","node":"ep2nt","files":[],"errors":[]}
    pending=["https://api.osf.io/v2/nodes/ep2nt/files/"];seen=set()
    while pending and len(seen)<20:
        url=pending.pop(0)
        if url in seen:continue
        seen.add(url)
        try:j=json.loads(get(url,2_000_000))
        except Exception as e:report["errors"].append(type(e).__name__);continue
        for row in j.get("data",[]):
            a=row.get("attributes",{});rel=row.get("relationships",{}).get("files",{}).get("links",{}).get("related",{})
            href=rel.get("href") if isinstance(rel,dict) else rel
            if href and (a.get("kind")=="folder" or row.get("type")=="files"):pending.append(href)
            if a.get("kind")!="file":continue
            name=a.get("name","");r={"name":name,"bytes":a.get("size"),"source_id":row.get("id")};report["files"].append(r)
            if (a.get("size") or 0)>8_000_000 or not name.lower().endswith((".xlsx",".xls",".csv",".tsv",".r",".rmd",".md",".txt")):continue
            download=row.get("links",{}).get("download")
            if not download:continue
            try:
                b=get(download);r["sha256"]=hashlib.sha256(b).hexdigest()
                if name.lower().endswith((".xlsx",".xls")):
                    book=pd.read_excel(io.BytesIO(b),sheet_name=None)
                elif name.lower().endswith((".csv",".tsv")):
                    book={"text":pd.read_csv(io.BytesIO(b),sep="\t" if name.lower().endswith(".tsv") else ",")}
                else:
                    lines=b.decode("utf-8-sig",errors="replace").splitlines()
                    r["lines"]=len(lines)
                    # Inspect author model formulas for endpoint definitions. No raw values or location IDs.
                    r["model_expressions"]=[x.strip()[:200] for x in lines if re.search(r"cbind\(|glmer\(|glmmTMB\(",x)][:20]
                    continue
                r["tables"]=[{"sheet":s,"rows":len(d),"columns":[str(c) for c in d.columns]} for s,d in book.items()]
            except Exception as e:r["error"]=type(e).__name__
        nxt=j.get("links",{}).get("next")
        if isinstance(nxt,str) and nxt:pending.append(nxt)
    report["status"]="data_schema_acquired" if any("tables" in x for x in report["files"]) else "not_acquired"
    (OUT/"source_audit.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PREDATION_SOURCE",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
