#!/usr/bin/env python3
"""v94. Sex of the specialist vs level of division: explicit mixed systems only.
Source-pinned, descriptive conditional analysis. No inference of transition rates."""
from pathlib import Path
import json,hashlib,io,math
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
import sexual_hierarchy_lifehistory_v93 as last
import sexual_hierarchy_sources_v92 as src
OUT=Path("analysis_results_hierarchy_v94");OUT.mkdir(exist_ok=True)
STATES=["GD","AD","GM","AM"]
def interval(x):
    return np.quantile(x,[.025,.975]).tolist() if len(x) else None
def table(d):
    c=d.state.value_counts()
    return [[int(c.get("GD",0)),int(c.get("AD",0))],[int(c.get("GM",0)),int(c.get("AM",0))]]
def metric(t):
    a,b=t[0];c,d=t[1]
    return {"counts":t,"OR_individual_vs_flower_female_specialist":a*d/(b*c) if b*c else None,
      "female_fraction_individual":a/(a+b) if a+b else None,
      "female_fraction_flower":c/(c+d) if c+d else None}
def by_block(d,col):
    g=d.dropna(subset=[col]).groupby(col)
    cells={str(k):table(x) for k,x in g}
    a=np.array(list(cells.values()),float).reshape(-1,4)
    n=a.sum(1);both=(a[:,:2].sum(1)>0)&(a[:,2:].sum(1)>0)
    informative=both&(a[:,[0,2]].sum(1)>0)&(a[:,[1,3]].sum(1)>0)
    z=a[both];w=a[informative]
    names=np.array(list(cells.keys()),dtype=str)
    out={"blocks":len(a),"both_levels_blocks":int(both.sum()),"both_levels_species":int(z.sum()),
         "informative_blocks":int(informative.sum()),"informative_species":int(w.sum()),
         "both_levels_tables":{k:cells[k] for k in names[both]},
         "top5_by_state":{}}
    for i,state in enumerate(STATES):
        top=np.argsort(-a[:,i])[:5]
        out["top5_by_state"][state]=[{"block":str(names[j]),"n":int(a[j,i])} for j in top if a[j,i]>0]
    if len(z):
        diff=z[:,0]/z[:,:2].sum(1)-z[:,2]/z[:,2:].sum(1)
        out["equal_block_female_fraction_difference"]=float(diff.mean())
        out["blocks_favoring_individual_female"]=int((diff>0).sum())
        out["blocks_favoring_flower_female"]=int((diff<0).sum())
    if len(w)<5:
        out["test_status"]="coverage_gate"
        return out
    n=w.sum(1);x=w[:,0]+w[:,2];y=w[:,0]+w[:,1]
    # Conditional exact margins; one sided hypothesis motivated by existing data, exploratory.
    rng=np.random.default_rng(941)
    nullA=rng.hypergeometric(x.astype(int),(n-x).astype(int),y.astype(int),size=(19999,len(w)))
    expected=x*y/n
    # Equal weight per informative block, contrast proportion difference.
    s=lambda a: ((a/y)-(x-a)/(n-y)).mean(axis=-1)
    obs=s(w[:,0]);null=s(nullA)
    bs=rng.integers(len(w),size=(19999,len(w)))
    dif=w[:,0]/y-w[:,2]/(n-y)
    out.update({"test_status":"exploratory","equal_informative_block_difference":float(obs),
      "block_bootstrap_95":interval(dif[bs].mean(1)),
      "conditional_permutation_p_two_sided":float((1+(np.abs(null)>=abs(obs)-1e-12).sum())/20000),
      "conditional_MH":last.conditional(d.assign(direction=np.where(d.state.isin(["GD","GM"]),"F","M")),"direction","F",["GD","AD"],["GM","AM"],col)})
    return out
def source_map(raw,accepted):
    sexcol=last.column(raw,"Sexual System (");refcol=last.column(raw,"source: Sexual System")
    ap=last.column(raw,"ThePlantListV1.1")
    d=raw.copy();d["sp"]=(d.Genus.astype(str)+" "+d.species.astype(str)).map(src.species)
    d=d[d.sp.notna()&d.infraspecific.fillna("").astype(str).str.strip().isin(["","nan","NA"])]
    if accepted:d=d[pd.to_numeric(d[ap],errors="coerce")==1]
    refs={}
    for sp,g in d.groupby("sp"):
        r=set(v.strip() for x in g[refcol].dropna() for v in str(x).split("|") if v.strip())
        if len(r)==1:refs[sp]=next(iter(r))
    return refs
def panel(raw,accepted):
    d,qc=last.plants(raw,accepted);d=d[d.state.isin(STATES)].copy()
    d["reference"]=d.sp.map(source_map(raw,accepted))
    # Deliberately descriptive taxonomic/source coverage, not independent species p-value.
    summary={"n":len(d),"raw_species":metric(table(d)),"states":d.state.value_counts().to_dict(),
      "genus_counts_by_state":d.groupby("state").genus.nunique().to_dict(),
      "family_counts_by_state":d.groupby("state").family.nunique().to_dict(),
      "one_reference_species":int(d.reference.notna().sum()),
      "genus":by_block(d,"genus"),"family":by_block(d,"family"),
      "single_reference":by_block(d,"reference")}
    # Equal weighting of genera within hierarchy: unrelated genera may differ, descriptive only.
    for col in ["genus","family"]:
        a=d.dropna(subset=[col]).copy();a["level"]=np.where(a.state.isin(["GD","AD"]),"I","F");a["female"]=a.state.isin(["GD","GM"]).astype(float)
        z=a.groupby([col,"level"]).female.mean().unstack()
        summary["equal_"+col+"_marginal"]={k:float(z[k].mean()) for k in z.columns}
    # Remove one family at a time; descriptive unstratified ratio stability.
    leave=[]
    for k in sorted(d.family.dropna().unique()):
        m=metric(table(d[d.family.ne(k)]));leave.append(m["OR_individual_vs_flower_female_specialist"])
    z=[v for v in leave if v is not None]
    summary["leave_family_out_raw_OR_range"]=[min(z),max(z)] if z else None
    return summary
def main():
    f=src.acquire(src.SOURCES["treeofsex"])
    raw=last.get_exact(f,"plant.data-may19.csv",last.PIN)
    out={"source_hash":last.PIN,"panels":{}}
    for label,accepted in [("primary",True),("all_exact_names_sensitivity",False)]:
        out["panels"][label]=panel(raw,accepted)
        print("RESULT",label,json.dumps(out["panels"][label],allow_nan=False,default=str),flush=True)
        (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=str)+"\n")
if __name__=="__main__":main()
