#!/usr/bin/env python3
"""Official OSF public view-only link from article data availability statement.
Read-only, bounded listing and schema inspection. No raw records persisted.
"""
import urllib.request, urllib.parse, json, io, hashlib, csv
import pandas as pd
from pathlib import Path
TOKEN="4adc8fc704be40b4967bd344841b3496"
OUT=Path("analysis_results_sidalcea_v78");OUT.mkdir(exist_ok=True)
def url_token(url):
    p=urllib.parse.urlsplit(url)
    if p.scheme!="https" or p.hostname not in {"api.osf.io","osf.io","files.osf.io"}:
        raise ValueError("unexpected official OSF host")
    q=urllib.parse.parse_qsl(p.query,keep_blank_values=True)
    q=[(k,v) for k,v in q if k!="view_only"]+[("view_only",TOKEN)]
    return urllib.parse.urlunsplit((p.scheme,p.netloc,p.path,urllib.parse.urlencode(q),p.fragment))
def get(url,cap=8_000_000):
    req=urllib.request.Request(url_token(url),headers={"User-Agent":"Scientific-reproducibility-audit/0.1"})
    with urllib.request.urlopen(req,timeout=25) as r:
        b=r.read(cap+1)
        if len(b)>cap:raise ValueError("bounded file size exceeded")
        return b
def safe_error(e):
    return type(e).__name__+": "+str(e).replace(TOKEN,"[published view-only key]")[:220]
def main():
    report={"source":"https://doi.org/10.1002/ajb2.70154","osf_node":"78fbk","status":"not_acquired","files":[],"errors":[]}
    pending=["https://api.osf.io/v2/nodes/78fbk/files/"];seen=set();file_attempts=0
    try:
        while pending and len(seen)<20:
            u=pending.pop(0)
            if u in seen:continue
            seen.add(u)
            j=json.loads(get(u,2_000_000))
            for row in j.get("data",[]):
                a=row.get("attributes",{});links=row.get("links",{});rels=row.get("relationships",{})
                kind=a.get("kind");name=a.get("name","")
                rel=rels.get("files",{}).get("links",{}).get("related",{})
                href=rel.get("href") if isinstance(rel,dict) else rel
                if href and (kind=="folder" or row.get("type")=="files"):
                    pending.append(href)
                if kind!="file":continue
                rec={"name":name,"size":a.get("size"),"source_id":row.get("id")}
                report["files"].append(rec)
                download=links.get("download")
                if name.lower().endswith((".csv",".tsv",".xlsx",".xls",".rmd",".md")) and download and file_attempts<8 and (a.get("size") or 0)<8_000_000:
                    file_attempts+=1
                    try:
                        b=get(download)
                        rec["sha256"]=hashlib.sha256(b).hexdigest()
                        if name.lower().endswith((".xlsx",".xls")):
                            book=pd.ExcelFile(io.BytesIO(b))
                            rec["sheets"]=[]
                            for s in book.sheet_names:
                                d=book.parse(s)
                                rec["sheets"].append({"sheet":s,"rows":len(d),"columns":[str(c) for c in d.columns]})
                        elif name.lower().endswith((".csv",".tsv")):
                            txt=b.decode("utf-8-sig")
                            reader=csv.reader(io.StringIO(txt),delimiter="\t" if name.lower().endswith(".tsv") else ",")
                            rec["columns"]=next(reader);rec["rows"]=sum(1 for r in reader if any(r))
                        else:
                            rec["lines"]=len(b.decode("utf-8-sig",errors="replace").splitlines())
                    except Exception as e:rec["error"]=safe_error(e)
            nxt=j.get("links",{}).get("next")
            if isinstance(nxt,str) and nxt:pending.append(nxt)
        report["status"]="data_schema_acquired" if any("rows" in f or "sheets" in f for f in report["files"]) else "listing_only"
    except Exception as e:report["errors"].append(safe_error(e))
    report["pages_inspected"]=len(seen)
    (OUT/"source_audit.json").write_text(json.dumps(report,indent=2)+"\n")
    print("SIDALCEA_SOURCE",json.dumps(report),flush=True)
if __name__=="__main__":main()
