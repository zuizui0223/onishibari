#!/usr/bin/env python3
"""v89 public-source acquisition gate for temporal rather than anatomical sexual specialization.
Read official public endpoints only. Export file hashes and schema, no site/individual records.
"""
from pathlib import Path
import io,json,hashlib,zipfile,urllib.parse,re
import pandas as pd
import sex_transition_empirical_v70 as old
OUT=Path("analysis_results_temporal_v89");OUT.mkdir(exist_ok=True)
def inspect(name,b):
    rec={"name":name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
    suffix=Path(name).suffix.lower()
    try:
        if suffix in (".xls",".xlsx"):
            wb=pd.read_excel(io.BytesIO(b),sheet_name=None)
        elif suffix in (".csv",".tsv"):
            wb={"table":pd.read_csv(io.BytesIO(b),sep="\t" if suffix==".tsv" else ",")}
        elif suffix in (".txt",".md",".r",".rmd"):
            rec["lines"]=len(b.decode("utf-8-sig",errors="replace").splitlines())
            return rec
        else:return rec
        rec["tables"]=[{"sheet":k,"rows":len(d),"columns":[str(c) for c in d.columns]} for k,d in wb.items()]
    except Exception as e:rec["parse_error"]=type(e).__name__
    return rec
def dryad(doi):
    base="https://datadryad.org/api/v2";url=base+"/datasets/"+urllib.parse.quote("doi:"+doi,safe="")
    out={"doi":doi,"files":[],"errors":[]}
    try:
        versions=old.jget(url+"/versions").get("_embedded",{}).get("stash:versions",[])
        v=max(versions,key=lambda z:z.get("versionNumber",0))
        href=v.get("_links",{}).get("self",{}).get("href","")
        match=re.search(r"/versions/(\d+)",href)
        vid=match.group(1) if match else v.get("id")
        if not vid:raise ValueError("missing version")
        out["version_id"]=vid
        try:
            b=old.get(base+"/versions/"+str(vid)+"/download")
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                if sum(i.file_size for i in z.infolist())>60_000_000:raise ValueError("archive cap")
                for i in z.infolist():
                    if not i.is_dir():out["files"].append(inspect(i.filename,z.read(i)))
        except Exception as e:out["errors"].append("archive "+type(e).__name__)
        if not any("tables" in r for r in out["files"]):
            fs=old.jget(base+"/versions/"+str(vid)+"/files")
            for f in fs.get("_embedded",{}).get("stash:files",[]):
                name=f.get("path") or f.get("filename") or f.get("name") or ""
                if not name.lower().endswith((".csv",".tsv",".xlsx",".xls",".md",".txt",".r",".rmd")):continue
                m=re.search(r"/files/(\d+)",f.get("_links",{}).get("self",{}).get("href",""))
                fid=f.get("id") or (m.group(1) if m else None)
                if not fid:continue
                try:out["files"].append(inspect(name,old.get(base+"/files/"+str(fid)+"/download")))
                except Exception as e:out["errors"].append(name+" "+type(e).__name__)
    except Exception as e:out["errors"].append(type(e).__name__)
    out["status"]="data_schema_acquired" if any("tables" in x for x in out["files"]) else "not_acquired"
    return out
def zenodo(record):
    out={"record":record,"files":[],"errors":[]}
    try:
        meta=old.jget("https://zenodo.org/api/records/"+str(record))
        out["title"]=meta["metadata"]["title"]
        for f in meta.get("files",[]):
            name=f["key"]
            if f.get("size",0)>old.MAX:continue
            url=f["links"]["self"]
            if urllib.parse.urlsplit(url).hostname!="zenodo.org":continue
            try:
                b=old.get(url)
                if zipfile.is_zipfile(io.BytesIO(b)):
                    with zipfile.ZipFile(io.BytesIO(b)) as z:
                        if sum(i.file_size for i in z.infolist())>60_000_000:raise ValueError("archive cap")
                        for i in z.infolist():
                            if not i.is_dir():out["files"].append(inspect(i.filename,z.read(i)))
                else:out["files"].append(inspect(name,b))
            except Exception as e:out["errors"].append(name+" "+type(e).__name__)
    except Exception as e:out["errors"].append(type(e).__name__)
    out["status"]="data_schema_acquired" if any("tables" in x for x in out["files"]) else "not_acquired"
    return out
def main():
    out={"Cyananthus_2021":dryad("10.5061/dryad.hmgqnk9f7"),
         "Pulsatilla_2023":zenodo(8360483)}
    for k,v in out.items():print("SOURCE",k,json.dumps(v,allow_nan=False),flush=True)
    (OUT/"source_audit.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
