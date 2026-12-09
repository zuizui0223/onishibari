#!/usr/bin/env python3
"""v98 original capitulum datasets, independent source gates.
Public archives only. Preserve source files' exact hashes; do not guess trait definitions."""
from pathlib import Path
import io,json,hashlib,zipfile,re,urllib.request,urllib.parse,concurrent.futures
import numpy as np
import pandas as pd
OUT=Path("analysis_results_capitulum_v98");OUT.mkdir(exist_ok=True)
CAP=32_000_000
def get(url):
    r=urllib.request.Request(url,headers={"User-Agent":"Scientific-reproducibility-audit/0.1"})
    with urllib.request.urlopen(r,timeout=25) as f:
        b=f.read(CAP+1)
    if len(b)>CAP:raise ValueError("download cap")
    return b
def safe(name):
    return not name.startswith("__MACOSX/") and not Path(name).name.startswith("._")
def expand(name,b,depth=0):
    if depth<3 and name.lower().endswith(".zip") and zipfile.is_zipfile(io.BytesIO(b)):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            if sum(i.file_size for i in z.infolist())>CAP*3:raise ValueError("expanded cap")
            for i in z.infolist():
                if not i.is_dir() and safe(i.filename):yield from expand(i.filename,z.read(i),depth+1)
    else:yield name,b
def table(name,b):
    ext=Path(name).suffix.lower()
    if ext in [".xls",".xlsx"]:return pd.read_excel(io.BytesIO(b),sheet_name=None)
    if ext not in [".csv",".tsv",".txt"]:return {}
    for enc in ["utf-8-sig","cp1252"]:
        for sep in [None,r"\s+"]:
            try:
                d=pd.read_csv(io.BytesIO(b),sep=sep,engine="python",encoding=enc)
                if 1<len(d.columns)<150 and len(d)>0:return {"table":d}
            except Exception:pass
    return {}
def audit(name,b):
    r={"file":name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"md5":hashlib.md5(b).hexdigest()}
    if Path(name).suffix.lower() in {".tre",".tree",".nwk",".newick",".nex",".nexus"}:
        r["tree_candidate"]=True
    if name.lower().endswith((".r",".rmd",".md")):
        txt=b.decode("utf-8-sig",errors="replace")
        r["relevant_code"]=[x.strip()[:280] for x in txt.splitlines() if re.search(r"read\.csv|read\.table|read\.tree|read\.nexus|receptacle|bisexual|pistillate|gls\(|sexual.system|density",x,re.I)][:30]
    try:
        book=table(name,b)
        if book:
            r["tables"]=[]
            for sh,d in book.items():
                s={"sheet":sh,"rows":len(d),"columns":[str(c) for c in d.columns]}
                for c in d.columns:
                    if re.search(r"sex|gender|system|tribe|subfamily",str(c),re.I) and d[c].nunique(dropna=True)<40:
                        s.setdefault("codes",{})[str(c)]={str(k):int(v) for k,v in d[c].value_counts(dropna=False).items()}
                    if re.search(r"area|diam|dcap|flw|flower|achene|fruit|density|dens",str(c),re.I):
                        x=pd.to_numeric(d[c],errors="coerce").replace([np.inf,-np.inf],np.nan).dropna()
                        if len(x):s.setdefault("numeric",{})[str(c)]={"n":len(x),"min":float(x.min()),"max":float(x.max())}
                r["tables"].append(s)
    except Exception as e:r["parse_error"]=type(e).__name__
    return r
def zenodo(record,expected=None):
    out={"record":record,"files":[],"errors":[]};files={}
    if expected:
        for name,pin in expected.items():
            for u in [
              "https://zenodo.org/api/records/"+str(record)+"/files/"+urllib.parse.quote(name)+"/content",
              "https://zenodo.org/records/"+str(record)+"/files/"+urllib.parse.quote(name)+"?download=1",
              "https://zenodo.org/record/"+str(record)+"/files/"+urllib.parse.quote(name)+"?download=1"]:
                try:
                    b=get(u)
                    if hashlib.md5(b).hexdigest()!=pin:raise ValueError("checksum mismatch")
                    files[name]=b;break
                except Exception as e:out["errors"].append(type(e).__name__)
    else:
        try:
            j=json.loads(get("https://zenodo.org/api/records/"+str(record)))
            out["title"]=j["metadata"]["title"]
            for f in j.get("files",[]):
                name=f["key"]
                if f.get("size",0)>CAP:continue
                for u in ["https://zenodo.org/api/records/"+str(record)+"/files/"+urllib.parse.quote(name)+"/content",f["links"].get("self","")]:
                    if urllib.parse.urlsplit(u).hostname!="zenodo.org":continue
                    try:
                        b=get(u);pin=f.get("checksum","")
                        if pin.startswith("md5:") and hashlib.md5(b).hexdigest()!=pin[4:]:raise ValueError("checksum mismatch")
                        for n,v in expand(name,b):files[n]=v
                        break
                    except Exception as e:out["errors"].append(name+": "+type(e).__name__)
        except Exception as e:out["errors"].append(type(e).__name__)
    out["files"]=[audit(n,b) for n,b in files.items()]
    out["status"]="acquired" if files else "not_acquired"
    return out,files
def supplement():
    out={"record":"PMC13831581","files":[],"errors":[]};files={}
    target="nph71668-sup-0011-TableS7.csv"
    try:
        b=get("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13831581/supplementaryFiles")
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            if sum(i.file_size for i in z.infolist())>CAP*3:raise ValueError("expanded cap")
            for i in z.infolist():
                n=Path(i.filename).name
                if n.startswith("nph71668-sup-") and n.lower().endswith((".csv",".xlsx")):files[n]=z.read(i)
    except Exception as e:out["errors"].append(type(e).__name__)
    if target not in files:
        for u in ["https://pmc.ncbi.nlm.nih.gov/articles/instance/13831581/bin/"+target,
                  "https://nph.onlinelibrary.wiley.com/doi/suppl/10.1111/nph.71668/supinfo/"+target]:
            try:
                b=get(u)
                if not table(target,b):raise ValueError("not a data table")
                files[target]=b;break
            except Exception as e:out["errors"].append(type(e).__name__)
    out["files"]=[audit(n,b) for n,b in files.items()]
    out["status"]="acquired" if target in files else "not_acquired"
    return out,files
def main():
    tasks={"torices":lambda:zenodo(2565327,{"data_aster.txt":"a343638bd49f6b72c34d62c709a07145"}),
        "helichrysum":lambda:zenodo(19231994),"helichrysum_supplement":supplement}
    out={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        jobs={k:ex.submit(v) for k,v in tasks.items()}
        for k,f in jobs.items():
            r,files=f.result()
            out[k]=r
            print("SOURCE",k,json.dumps(r,allow_nan=False),flush=True)
            (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    if not any(r["status"]=="acquired" for r in out.values()):raise RuntimeError("all archives unavailable")
if __name__=="__main__":main()
