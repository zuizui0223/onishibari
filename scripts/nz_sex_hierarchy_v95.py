#!/usr/bin/env python3
"""v95: independent regional flora source and explicit fine-state audit.
Official public CKAN datastore. Never guess numeric or abbreviated sex-system codes.
"""
from pathlib import Path
import io,json,hashlib,urllib.parse,re
import pandas as pd
import numpy as np
import sexual_hierarchy_sources_v92 as src
import sexual_specialist_direction_v94 as direction
from sex_transition_empirical_v70 import get
OUT=Path("analysis_results_nz_hierarchy_v95");OUT.mkdir(exist_ok=True)
HOST="datastore.landcareresearch.co.nz"
DOI="10.7931/qzf7-9q70"
TITLE="Sexual Systems of NZ Angiosperms"
def api(action,params):
    u="https://"+HOST+"/api/3/action/"+action+"?"+urllib.parse.urlencode(params)
    j=json.loads(get(u))
    if not j.get("success"):raise RuntimeError("CKAN request failed")
    return j["result"]
def acquire():
    q=api("package_search",{"q":'title:"'+TITLE+'"',"rows":30})
    records=[r for r in q["results"] if str(r.get("title","")).strip().casefold()==TITLE.casefold()]
    if len(records)!=1:raise RuntimeError("unique title gate: "+str(len(records)))
    r=api("package_show",{"id":records[0]["id"]})
    if DOI not in json.dumps(r).lower():raise RuntimeError("DOI match gate")
    out=[]
    for res in r.get("resources",[]):
        name=res.get("name") or ""
        if not (str(res.get("format","")).lower()=="csv" or name.lower().endswith(".csv")):continue
        url=res["url"];u=urllib.parse.urlsplit(url)
        if u.scheme!="https" or u.hostname!=HOST:raise RuntimeError("resource host gate")
        b=get(url)
        out.append((name,b))
    if not out:raise RuntimeError("no source CSV")
    return out
def inspect(name,b):
    d=None
    for enc in ["utf-8-sig","cp1252","latin1"]:
        try:d=pd.read_csv(io.BytesIO(b),encoding=enc);break
        except UnicodeDecodeError:continue
    if d is None:raise RuntimeError("decode failure")
    rec={"name":name,"sha256":hashlib.sha256(b).hexdigest(),"rows":len(d),"columns":[str(c) for c in d.columns]}
    for c in d.columns:
        if re.search(r"sex|gender|diclin|life.?form|life.?span|pollinat|habit|dispersal|growth|annual",str(c),re.I):
            rec.setdefault("coding",{})[str(c)]={str(k):int(v) for k,v in d[c].value_counts(dropna=False).head(40).items()}
    # Explicit lexical sex-system categories only; retain ambiguity as missing.
    states=[]
    for c in d.columns:
        if not re.search(r"sex|gender|diclin",str(c),re.I):continue
        x=d[c].map(src.fine)
        if x.notna().sum()>=.8*len(d) and x.isin(["GD","AD","GM","AM"]).sum()>0:
            states.append((c,x))
    if len(states)!=1:
        rec["analysis_status"]="explicit_fine_state_column_not_unique"
        return rec
    sx,state=states[0]
    # Determine exact binomial and taxon fields without inference.
    tax=[c for c in d.columns if re.sub(r"[^a-z]","",str(c).lower()) in {"species","scientificname","taxon","speciesname","taxonname","binomial","genusspecies"}]
    tax=[c for c in tax if d[c].map(src.species).notna().sum()>=.8*len(d)]
    if len(tax)!=1:
        rec["analysis_status"]="strict_species_column_gate";return rec
    family=[c for c in d.columns if str(c).strip().lower()=="family"]
    if len(family)!=1:
        rec["analysis_status"]="family_column_gate";return rec
    q=pd.DataFrame({"sp":d[tax[0]].map(src.species),"state":state,"family":d[family[0]]}).dropna(subset=["sp","state","family"])
    rows=[];conflict=0
    for k,g in q.groupby("sp"):
        if g.state.nunique()!=1 or g.family.nunique()!=1:conflict+=1;continue
        rows.append({"sp":k,"state":g.state.iloc[0],"family":g.family.iloc[0],"genus":k.split()[0]})
    q=pd.DataFrame(rows);z=q[q.state.isin(direction.STATES)]
    rec["analysis_status"]="explicit_fine_state_audit"
    rec["analysis"]={"sex_column":str(sx),"species_column":str(tax[0]),"unique_species":len(q),"conflict":conflict,
      "state_counts":q.state.value_counts().to_dict(),"mixed_system_counts":direction.metric(direction.table(z)),
      "genus_counts_by_state":z.groupby("state").genus.nunique().to_dict(),"family_counts_by_state":z.groupby("state").family.nunique().to_dict(),
      "genus":direction.by_block(z,"genus"),"family":direction.by_block(z,"family")}
    return rec
def main():
    out={"source":DOI,"title":TITLE,"files":[],"errors":[]}
    try:
        for name,b in acquire():
            r=inspect(name,b);out["files"].append(r);print("NZ_FILE",json.dumps(r,allow_nan=False,default=str),flush=True)
    except Exception as e:out["errors"].append(type(e).__name__+": "+str(e)[:200])
    out["status"]="acquired" if out["files"] else "not_acquired"
    (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=str)+"\n")
    print("NZ_RESULT",json.dumps(out,allow_nan=False,default=str),flush=True)
    if not out["files"]:raise RuntimeError("official regional source not acquired")
if __name__=="__main__":main()
