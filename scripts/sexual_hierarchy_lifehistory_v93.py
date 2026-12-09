#!/usr/bin/env python3
"""v93 exact plant table, hierarchy x life history. Conditional descriptive comparisons."""
from pathlib import Path
import io,json,hashlib,re,concurrent.futures
import numpy as np
import pandas as pd
import sexual_hierarchy_sources_v92 as prev
OUT=Path("analysis_results_hierarchy_v93");OUT.mkdir(exist_ok=True)
PIN="e1f2596a83cba6d4f890c9ff292d1e23c044af281eeb6b579374a3fa72874ec0"
def get_exact(files,name,pin):
    a=[(k,b) for k,b in files.items() if Path(k).name==name]
    if len(a)!=1:raise RuntimeError("exact source file not unique: "+name)
    k,b=a[0]
    if hashlib.sha256(b).hexdigest()!=pin:raise RuntimeError("source hash mismatch: "+name)
    return prev.read(k,b)["table"]
def column(d,prefix):
    a=[c for c in d.columns if str(c).startswith(prefix)]
    if len(a)!=1:raise RuntimeError("column ambiguous: "+prefix)
    return a[0]
def tokens(x):
    if pd.isna(x):return []
    return [s.strip().lower() for s in str(x).split("|") if s.strip()]
def growth(x):
    a=tokens(x);mp={"herb":"H","herbaceous vine":"H","shrub":"W","tree":"W","liana/woody vine":"W"}
    s={mp.get(v) for v in a}
    return next(iter(s)) if len(s)==1 and None not in s else None
def single(x,allowed):
    a=set(tokens(x));return next(iter(a)) if len(a)==1 and a<=allowed else None
def values(s):
    return {str(k):int(v) for k,v in s.value_counts(dropna=False).items()}
def plants(d,accepted_only):
    col=column(d,"Sexual System (");gf=column(d,"Growth Form (");wood=column(d,"Woodiness (");lf=column(d,"Life Form (")
    ap=column(d,"ThePlantListV1.1")
    q=d.copy()
    tax=q["Higher taxonomic group"].astype(str).str.lower().str.strip().str.replace(r"[^a-z]","",regex=True)
    # Explicit angiosperm labels only. Fail if source vocabulary differs.
    mask=tax.isin(["angiosperm","angiosperms","magnoliophyta"])
    print("TAXON_QC",json.dumps({"higher_group":values(q["Higher taxonomic group"]),"accepted_flag":values(q[ap]),"angiosperm_rows":int(mask.sum())}),flush=True)
    if mask.sum()<1000:raise RuntimeError("angiosperm label gate")
    q=q[mask].copy()
    q["sp"]=(q.Genus.astype(str)+" "+q.species.astype(str)).map(prev.species)
    q=q[q.sp.notna()&q.infraspecific.fillna("").astype(str).str.strip().isin(["","nan","NA"])]
    if accepted_only:q=q[pd.to_numeric(q[ap],errors="coerce")==1]
    q["state"]=q[col].map(prev.fine)
    q["coded"]=q[col].notna()&q[col].astype(str).str.strip().ne("")
    q["unresolved"]=q.coded&q.state.isna()
    q["growth"]=q[gf].map(growth)
    q["wood_explicit"]=q[wood].map(lambda v:single(v,{"w","h"})).str.upper()
    # Require concordance where both recorded. Keep independent growth-form-only sensitivity.
    q["wood"]=q.growth.combine_first(q.wood_explicit)
    q.loc[q.growth.notna()&q.wood_explicit.notna()&q.growth.ne(q.wood_explicit),"wood"]=None
    q["annual"]=q[lf].map(lambda v:single(v,{"annual","perennial"}))
    def one(s):
        a=set(s.dropna());return next(iter(a)) if len(a)==1 else None
    rows=[];unresolved=0;conflict=0
    for sp,g in q.groupby("sp"):
        if g.unresolved.any():unresolved+=1;continue
        if g.state.dropna().nunique()!=1:
            if g.state.dropna().nunique()>1:conflict+=1
            continue
        row={"sp":sp,"state":one(g.state),"genus":sp.split()[0],"family":one(g.Family),"wood":one(g.wood),"growth":one(g.growth),"wood_explicit":one(g.wood_explicit),"annual":one(g.annual)}
        rows.append(row)
    a=pd.DataFrame(rows)
    if len(a)<1000:raise RuntimeError("resolved plant panel gate")
    return a,{"source_rows":len(d),"eligible_angiosperm_rows":len(q),"accepted_only":accepted_only,"unresolved_or_polymorphic_species":unresolved,"conflicting_species":conflict,"species":len(a),"state_counts":values(a.state),"traits_nonmissing":{c:int(a[c].notna().sum()) for c in ["wood","growth","wood_explicit","annual"]}}
def conditional(d,trait,positive,individual,flower,block):
    q=d[d.state.isin(individual+flower)].dropna(subset=[trait,block]).copy()
    q["y"]=q.state.isin(individual).astype(int);q["x"]=q[trait].eq(positive).astype(int)
    cells=[];block_names=[]
    for k,g in q.groupby(block):
        if g.x.nunique()<2 or g.y.nunique()<2:continue
        t=np.array([int(((g.y==1)&(g.x==1)).sum()),int(((g.y==1)&(g.x==0)).sum()),int(((g.y==0)&(g.x==1)).sum()),int(((g.y==0)&(g.x==0)).sum())])
        cells.append(t);block_names.append(str(k))
    if len(cells)<5:return {"status":"coverage_gate","complete_species":len(q),"informative_blocks":len(cells)}
    a=np.asarray(cells,dtype=float);n=a.sum(1);x=a[:,0]+a[:,2];y=a[:,0]+a[:,1]
    obs=float(np.sum(a[:,0]-x*y/n));rng=np.random.default_rng(932)
    null=(rng.hypergeometric(x.astype(int),(n-x).astype(int),y.astype(int),size=(9999,len(a)))-x*y/n).sum(1)
    p=float((1+(np.abs(null)>=abs(obs)-1e-12).sum())/10000)
    def logor(z):
        nn=z.sum(-1)
        A=np.sum(z[...,0]*z[...,3]/nn,axis=-1)
        B=np.sum(z[...,1]*z[...,2]/nn,axis=-1)
        return np.log(np.divide(A,B,out=np.full_like(A,np.nan),where=(A>0)&(B>0)))
    point=logor(a)
    idx=rng.integers(len(a),size=(9999,len(a)));bb=logor(a[idx]);bb=bb[np.isfinite(bb)]
    return {"status":"exploratory","complete_species":len(q),"informative_species":int(n.sum()),"informative_blocks":len(a),
        "individual_count":int(q.y.sum()),"flower_count":int((1-q.y).sum()),"trait_positive":positive,
        "OR_individual_vs_flower":float(np.exp(point)) if np.isfinite(point) else None,
        "conditional_block_bootstrap_95":np.exp(np.quantile(bb,[.025,.975])).tolist() if len(bb) else None,
        "bootstrap_defined":len(bb),"conditional_permutation_p_two_sided":p,
        "scope":"within block association conditional on trait and hierarchy margins; not phylogenetic regression or causal effect. Informative blocks only; genus/family bootstrap conditional on sampled species."}
def main():
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        a=ex.submit(prev.acquire,prev.SOURCES["treeofsex"]);b=ex.submit(prev.acquire,prev.SOURCES["wang"]);tf=a.result();wf=b.result()
    d=get_exact(tf,"plant.data-may19.csv",PIN)
    w=get_exact(wf,"SplistWithSexSyst.csv",prev.PIN_WANG)
    w["sp"]=w.Genus_species.map(prev.species);w["state"]=w.SexSyst.map(prev.coarse)
    ww,conf=prev.unique_states(w)
    out={"source_pins":{"treeofsex":PIN,"wang":prev.PIN_WANG},"panels":{}}
    conv={"H":"H","M":"M","GM":"M","AM":"M","PM":"M","D":"D","GD":"D","AD":"D","PD":"D"}
    for label,accepted in [("primary_TPL_accepted",True),("all_exact_names_sensitivity",False)]:
        p,qc=plants(d,accepted)
        j=p.join(ww.rename("wang"),on="sp",how="inner")
        j["expected"]=j.state.map(conv)
        res={"qc":qc,"wang_overlap":len(j),"coarse_agreement":int((j.wang==j.expected).sum()),"fine_by_coarse":pd.crosstab(j.state,j.wang).to_dict(),"tests":{}}
        for comp,I,F in [("all_hierarchies",["D","GD","AD","PD"],["M","GM","AM","PM"]),("mixed_sex_only",["GD","AD","PD"],["GM","AM","PM"]),("pure_single_sex_only",["D"],["M"])]:
            res["tests"][comp]={}
            for trait,pos in [("wood","W"),("growth","W"),("wood_explicit","W"),("annual","annual")]:
                res["tests"][comp][trait]={block:conditional(p,trait,pos,I,F,block) for block in ["genus","family"]}
        out["panels"][label]=res
        print("RESULT",label,json.dumps(res,allow_nan=False,default=str),flush=True)
        (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=str)+"\n")
if __name__=="__main__":main()
