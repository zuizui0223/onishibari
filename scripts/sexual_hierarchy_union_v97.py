#!/usr/bin/env python3
"""v97: source-aware union and coverage diagnostic, not taxonomic synonym reconciliation.
Do not infer AD absence from regional codes. No causal or phylogenetic transition claim."""
from pathlib import Path
import json,math
import numpy as np
import pandas as pd
import nz_sex_hierarchy_traits_v96 as nz
import sexual_hierarchy_lifehistory_v93 as life
import sexual_hierarchy_sources_v92 as src
import sexual_specialist_direction_v94 as direction
OUT=Path("analysis_results_hierarchy_v97");OUT.mkdir(exist_ok=True)
def val(s):return {str(k):int(v) for k,v in s.value_counts(dropna=False).items()}
def group_detail(d):
    result={}
    for k,g in d.groupby("genus"):
        t=np.array(direction.table(g))
        if not (t.sum(0)>0).all() or not (t.sum(1)>0).all():continue
        nz_g=g[g.source.isin(["NZ","both"])]
        to_g=g[g.source.isin(["ToS","both"])]
        def informative(x):
            a=np.array(direction.table(x))
            return bool((a.sum(0)>0).all() and (a.sum(1)>0).all())
        result[str(k)]={"counts":t.tolist(),"NZ_counts":direction.table(nz_g),"ToS_counts":direction.table(to_g),
          "informative_NZ_alone":informative(nz_g),"informative_ToS_alone":informative(to_g),
          "requires_combining_sources":not(informative(nz_g) or informative(to_g)),
          "sources":val(g.source)}
    return result
def female_coverage(d):
    d=d[d.state.isin(["GD","GM"])]
    a=d.groupby(["genus","state"]).size().unstack(fill_value=0).reindex(columns=["GD","GM"],fill_value=0)
    a=a[(a>0).all(1)]
    return {"shared_genera":len(a),"species":int(a.sum().sum()),"genera":{str(k):{c:int(v) for c,v in r.items()} for k,r in a.iterrows()}}
def main():
    raw,qc=nz.read_nz()
    # v96 coding omission: correct explicit source text.
    raw["fleshy"]=raw.Fleshy.map({"Fleshy":"fleshy","NotFleshy":"dry"})
    if raw.fleshy.notna().sum()!=len(raw):raise RuntimeError("unrecognized fruit code")
    e,conf=nz.exact_panel(raw)
    local={}
    for comp,I,F in [("female_only_GD_vs_GM",["GD"],["GM"]),("pure_D_vs_M",["D"],["M"]),("flower_specialist_GM_vs_AM",["GM"],["AM"])]:
        d=e[e.state.isin(I+F)]
        local[comp]={"raw_fleshy_fraction":d.groupby("state").fleshy.agg(lambda x:float(x.eq("fleshy").mean())).to_dict(),
           "genus":life.conditional(e,"fleshy","fleshy",I,F,"genus"),
           "family":life.conditional(e,"fleshy","fleshy",I,F,"family")}
    print("NZ_FRUIT",json.dumps(local,allow_nan=False,default=str),flush=True)
    out={"source_hashes":{"NZ":nz.PIN,"ToS":life.PIN},"fruit_correction":local}
    (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=str)+"\n")
    f=src.acquire(src.SOURCES["treeofsex"]);t,_=life.plants(life.get_exact(f,"plant.data-may19.csv",life.PIN),True)
    e=e[["sp","state","genus","family"]].copy();t=t[["sp","state","genus","family"]].copy()
    for d in [e,t]:
        for c in ["genus","family"]:d[c]=d[c].astype("string").str.strip().str.casefold()
    a=e.set_index("sp");b=t.set_index("sp");names=a.index.union(b.index)
    rows=[];conflict=[];familyconf=0
    for sp in names:
        aa=a.loc[sp] if sp in a.index else None;bb=b.loc[sp] if sp in b.index else None
        if aa is not None and bb is not None:
            if aa.state!=bb.state:conflict.append((aa.state,bb.state));continue
            fa=aa.family;fb=bb.family
            if pd.notna(fa) and pd.notna(fb) and fa!=fb:familyconf+=1;fa=None
            elif pd.isna(fa):fa=fb
            rows.append({"sp":sp,"state":aa.state,"genus":aa.genus,"family":fa,"source":"both"})
        else:
            x=aa if aa is not None else bb
            rows.append({"sp":sp,"state":x.state,"genus":x.genus,"family":x.family,"source":"NZ" if aa is not None else "ToS"})
    u=pd.DataFrame(rows)
    z=u[u.state.isin(direction.STATES)].copy()
    if z.sp.duplicated().any():raise RuntimeError("duplicate union names")
    out["union_qc"]={"unique_name_strings":len(u),"sources":val(u.source),"state_counts":val(u.state),"discordant_names_excluded":len(conflict),"discordant_code_pairs":[list(x) for x in conflict],"family_conflicts_set_missing":familyconf,
        "mixed_sources":val(z.source),"mixed_states":val(z.state),"female_hierarchy_coverage":female_coverage(u)}
    for label,q in [("all_mixed",z),("exclude_ficus",z[z.genus.ne("ficus")]),("exclude_asteraceae_poaceae_cyperaceae",z[~z.family.isin(nz.FAMS)]),("exclude_ficus_and_architecture_families",z[z.genus.ne("ficus")&~z.family.isin(nz.FAMS)])]:
        out.setdefault("panels",{})[label]={"counts":direction.metric(direction.table(q)),"genus":direction.by_block(q,"genus"),"family":direction.by_block(q,"family"),
         "informative_genus_source_diagnostic":group_detail(q),"female_hierarchy_coverage":female_coverage(q)}
    out["scope"]="strict name union only, not accepted-name taxonomic reconciliation; regional compilation has no separate AD state; source selection and taxonomic bias remain. Combined-source informative blocks not independent evolutionary transitions. Family labels historical and possibly inconsistent. Conditional tests descriptive only, no mechanism."
    print("RESULT",json.dumps(out,allow_nan=False,default=str),flush=True)
    (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=str)+"\n")
if __name__=="__main__":main()
