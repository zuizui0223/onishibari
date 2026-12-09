#!/usr/bin/env python3
"""Acquire fine sex-system sources and audit coarse/fine classification agreement.
No automatic inference from morphology or missing labels.
"""
from pathlib import Path
import io,json,hashlib,zipfile,urllib.parse,re,concurrent.futures
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import sex_transition_empirical_v70 as old
OUT=Path("analysis_results_hierarchy_v92");OUT.mkdir(exist_ok=True)
SOURCES={"wang":"10.5061/dryad.s1rn8pk7n","treeofsex":"10.5061/dryad.v1908","fonseca":"10.5061/dryad.73n5tb3c9","torices":"10.5061/dryad.7960"}
PIN_WANG="78614338d279b5d465741e829a0b3fb74f7bd52feb9e84ecdde17a90348eb370"
def acquire(doi):
    base="https://datadryad.org/api/v2"
    j=old.jget(base+"/datasets/"+urllib.parse.quote("doi:"+doi,safe="")+"/versions")
    v=max(j["_embedded"]["stash:versions"],key=lambda x:x.get("versionNumber",0))
    m=re.search(r"/versions/(\d+)",v["_links"]["self"]["href"]);vid=m.group(1) if m else v["id"]
    archive=old.get(base+"/versions/"+str(vid)+"/download")
    files={}
    def walk(name,b,depth=0):
        if depth<3 and name.lower().endswith(".zip") and zipfile.is_zipfile(io.BytesIO(b)):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                if sum(i.file_size for i in z.infolist())>60_000_000:raise ValueError("expanded cap")
                for i in z.infolist():
                    if not i.is_dir():walk(i.filename,z.read(i),depth+1)
        elif not name.startswith("__MACOSX/") and not Path(name).name.startswith("._"):
            files[name]=b
    walk("archive.zip",archive)
    return files
def read(name,b):
    ext=Path(name).suffix.lower()
    if ext in {".xls",".xlsx"}:return pd.read_excel(io.BytesIO(b),sheet_name=None)
    if ext in {".csv",".tsv"}:
        for enc in ["utf-8-sig","latin1"]:
            try:
                d=pd.read_csv(io.BytesIO(b),sep=None,engine="python",encoding=enc)
                if len(d.columns)>1:return {"table":d}
            except Exception:pass
    return {}
def norm(s):return re.sub(r"[^a-z0-9]","",str(s).lower())
def species(s):
    s=re.sub(r"[_\s]+"," ",str(s).strip()).lower()
    return s if re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",s) else None
def unique_states(d):
    d=d.dropna(subset=["sp","state"])
    q=d.groupby("sp").state.agg(lambda x:sorted(set(x)))
    return q[q.map(len)==1].map(lambda x:x[0]),int((q.map(len)>1).sum())
def fine(s):
    z=norm(s)
    return {"hermaphrodite":"H","hermaphroditic":"H","hermaphroditism":"H","bisexual":"H","monoecy":"M","monoecious":"M","dioecy":"D","dioecious":"D","gynodioecy":"GD","gynodioecious":"GD","androdioecy":"AD","androdioecious":"AD","gynomonoecy":"GM","gynomonoecious":"GM","andromonoecy":"AM","andromonoecious":"AM","polygamodioecy":"PD","polygamodioecious":"PD","polygamomonoecy":"PM","polygamomonoecious":"PM","trioecy":"PD","trioecious":"PD"}.get(z)
def coarse(s):
    z=norm(s)
    return {"h":"H","d":"D","m":"M","hermaphrodite":"H","hermaphroditism":"H","hermaphroditic":"H","monoecy":"M","monoecious":"M","dioecy":"D","dioecious":"D"}.get(z)
def audit(files):
    result=[];tables={}
    for name,b in files.items():
        if not name.lower().endswith((".csv",".tsv",".xls",".xlsx",".txt",".md")):continue
        rec={"name":name,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b)}
        book=read(name,b)
        if book:
            rec["tables"]=[]
            for sh,d in book.items():
                x={"sheet":sh,"rows":len(d),"columns":[str(c) for c in d.columns]}
                for c in d.columns:
                    if re.search(r"sexual.?system|sex.?syst|dichogamy|flower.?sex|sexual.?dimorph|woodiness|growth.?form",str(c),re.I):
                        x.setdefault("coding",{})[str(c)]={str(k):int(v) for k,v in d[c].value_counts(dropna=False).head(40).items()}
                rec["tables"].append(x);tables[(name,sh)]=d
        result.append(rec)
    return result,tables
def main():
    acquired={};errors={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        jobs={k:ex.submit(acquire,v) for k,v in SOURCES.items()}
        for k,f in jobs.items():
            try:acquired[k]=f.result()
            except Exception as e:errors[k]=type(e).__name__+": "+str(e)[:120]
    out={"sources":{},"errors":errors,"status":"schema_only"}
    tabs={}
    for k,files in acquired.items():
        a,t=audit(files);out["sources"][k]=a;tabs[k]=t
        print("SOURCE",k,json.dumps(a,allow_nan=False),flush=True)
    if "wang" in acquired:
        match=[(n,b) for n,b in acquired["wang"].items() if Path(n).name=="SplistWithSexSyst.csv"]
        if len(match)==1:
            name,b=match[0]
            if hashlib.sha256(b).hexdigest()!=PIN_WANG:raise ValueError("Wang source hash changed")
            w=pd.read_csv(io.BytesIO(b));w["sp"]=w.Genus_species.map(species);w["state"]=w.SexSyst.map(coarse)
            ww,nconf=unique_states(w)
            out["wang"]={"rows":len(w),"strict_binomial_rows":int(w.sp.notna().sum()),"recognized_rows":int(w.state.notna().sum()),"conflicting_species":nconf,"unique_species":len(ww),"states":ww.value_counts().to_dict(),"raw_codes":w.SexSyst.value_counts(dropna=False).head(40).to_dict()}
            print("WANG",json.dumps(out["wang"],allow_nan=False),flush=True)
            # Tree of Sex source has documented explicit states; proceed only when field names uniquely identify roles.
            matches=[]
            for (name,sh),d in tabs.get("treeofsex",{}).items():
                C={norm(c):c for c in d.columns}
                sx=[c for c in d.columns if norm(c) in {"sexualsystem","sexsystem","sexualsyst","sexsyst"}]
                sp=[c for c in d.columns if norm(c) in {"scientificname","speciesname","genusspecies","binomial"}]
                ge=[c for c in d.columns if norm(c)=="genus"]
                ep=[c for c in d.columns if norm(c)=="species"]
                if len(sx)!=1:continue
                if len(sp)==1:tax=d[sp[0]].map(species)
                elif len(ge)==len(ep)==1:
                    tax=(d[ge[0]].astype(str)+" "+d[ep[0]].astype(str)).map(species)
                    tax=tax.fillna(d[ep[0]].map(species))
                elif len(ep)==1:tax=d[ep[0]].map(species)
                else:continue
                state=d[sx[0]].map(fine)
                matches.append(pd.DataFrame({"sp":tax,"state":state}))
            if len(matches)==1:
                td=matches[0];tt,conf=unique_states(td)
                conv={"H":"H","M":"M","GM":"M","AM":"M","PM":"M","D":"D","GD":"D","AD":"D","PD":"D"}
                j=pd.concat([ww.rename("wang"),tt.rename("fine")],axis=1,join="inner")
                j["expected"]=j.fine.map(conv)
                out["treeofsex"]={"source_rows":len(td),"recognized_rows":int(td.state.notna().sum()),"conflicting_species":conf,"unique_species":len(tt),"fine_states":tt.value_counts().to_dict(),"overlap":len(j),"agree":int((j.wang==j.expected).sum()),"cross_tab":pd.crosstab(j.fine,j.wang).to_dict()}
                out["status"]="crosswalk_complete"
    (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=str)+"\n")
    print("RESULT",json.dumps({k:v for k,v in out.items() if k!="sources"},allow_nan=False,default=str),flush=True)
if __name__=="__main__":main()
