#!/usr/bin/env python3
"""v96: regional fine sexual systems and specialist hierarchy, pinned original flora.
NZ Gender codes are verified from McGlone & Richardson 2023 Table 1/2 and the source counts.
D is the source category; no inference of absence of androdioecy from lack of AD code.
"""
from pathlib import Path
import io,json,hashlib,re,concurrent.futures
import pandas as pd
import numpy as np
import nz_sex_hierarchy_v95 as nz
import sexual_hierarchy_sources_v92 as src
import sexual_hierarchy_lifehistory_v93 as life
import sexual_specialist_direction_v94 as direction
OUT=Path("analysis_results_nz_hierarchy_v96");OUT.mkdir(exist_ok=True)
PIN="2a13dd61b5a8aafde4e17a9964676fd5f460231300b37bfbf2132315ad01cb48"
EXPECTED={"H":1379,"D":271,"M":171,"GD":135,"GM":95,"AM":29}
FAMS={"asteraceae","poaceae","cyperaceae"}
def vals(s):return {str(k):int(v) for k,v in s.value_counts(dropna=False).items()}
def read_nz():
    files=nz.acquire()
    b=[b for n,b in files if Path(n).name=="DataStore.csv"]
    if len(b)!=1:raise RuntimeError("source file gate")
    if hashlib.sha256(b[0]).hexdigest()!=PIN:raise RuntimeError("source hash changed")
    for enc in ["utf-8-sig","cp1252","latin1"]:
        try:d=pd.read_csv(io.BytesIO(b[0]),encoding=enc);break
        except UnicodeDecodeError:pass
    if len(d)!=2080 or vals(d.Gender)!=EXPECTED:raise RuntimeError("source gender counts differ")
    d["state"]=d.Gender.astype(str).str.strip()
    broad=d.state.map({"GD":"D","GM":"M","AM":"M","D":"D","M":"M","H":"H"})
    if not broad.eq(d.Sex).all():raise RuntimeError("coarse/fine inconsistency")
    # Explicit flora GrowthForm; woody binary checked separately, not guessed.
    d["wood"]=d.GrowthForm.map({"Tree":"W","Shrub":"W","Liana":"W","Herb":"H","Vine":"H"})
    d["pollination"]=d.BioticPollination.map({"BioticP":"biotic","AbioticP":"abiotic"})
    d["annual"]=pd.to_numeric(d.Annual,errors="coerce").map({1:"annual",0:"perennial"})
    d["family"]=d.Family.astype("string").str.strip().str.casefold()
    d["genus"]=d.Genus.astype("string").str.strip().str.casefold()
    d["height"]=pd.to_numeric(d["Height.m"],errors="coerce")
    d["flower_size"]=pd.to_numeric(d.FlowerSize,errors="coerce")
    d["sp"]=d.SpeciesName.map(src.species)
    # Some published names might be epithet-only; construct only if exactly one token.
    e=d.SpeciesName.astype(str).str.strip().str.lower()
    ok=e.str.fullmatch(r"[a-z][a-z-]+")
    d.loc[d.sp.isna()&ok,"sp"]=(d.genus+" "+e).map(src.species)
    d.loc[d.sp.notna()&d.sp.str.split().str[0].ne(d.genus),"sp"]=None
    d["fleshy"]=pd.to_numeric(d.Fleshy,errors="coerce").map({1:"fleshy",0:"dry"})
    # Audit original flags, including broad vs narrow definitions (not used for inferred state).
    flags={}
    for c in ["Dimorphic","Dioecious","Hermap","GynoD","Mono","GynoM","AndroM","Woody","Fleshy"]:
        flags[c]={"values":vals(d[c]),"by_gender":pd.crosstab(d.state,d[c].astype(str)).to_dict()}
    qc={"rows":len(d),"gender_counts":vals(d.state),"coarse_consistency":int(broad.eq(d.Sex).sum()),
        "exact_name_rows":int(d.sp.notna().sum()),"duplicate_exact_name_rows":int(d.loc[d.sp.notna()].duplicated("sp",keep=False).sum()),
        "n_genus":int(d.genus.nunique()),"n_family":int(d.family.nunique()),"flags":flags,
        "trait_coverage":{k:int(d[k].notna().sum()) for k in ["wood","pollination","annual","height","flower_size","fleshy"]}}
    return d,qc
def exact_panel(d):
    rows=[];conf=0
    for sp,g in d.dropna(subset=["sp"]).groupby("sp"):
        if g.state.nunique()!=1 or g.family.nunique()!=1:conf+=1;continue
        a=g.iloc[0].copy()
        for c in ["wood","pollination","annual","height","flower_size","fleshy"]:
            v=g[c].dropna().unique()
            a[c]=v[0] if len(v)==1 else None
        rows.append(a)
    return pd.DataFrame(rows),conf
def composition(d):
    mixed=d[d.state.isin(["GD","GM","AM"])]
    counts={k:int((mixed.state==k).sum()) for k in ["GD","GM","AM"]}
    z=mixed[mixed.state.isin(["GM","AM"])]
    result={"rows":len(d),"counts":counts,
      "female_fraction_within_flower_division":counts["GM"]/(counts["GM"]+counts["AM"]) if counts["GM"]+counts["AM"] else None,
      "female_specialists_individual_fraction":counts["GD"]/(counts["GD"]+counts["GM"]) if counts["GD"]+counts["GM"] else None,
      "genus_counts_by_state":mixed.groupby("state").genus.nunique().to_dict(),
      "family_counts_by_state":mixed.groupby("state").family.nunique().to_dict(),
      "top_families_by_state":{}}
    for s,g in mixed.groupby("state"):
        result["top_families_by_state"][s]={str(k):int(v) for k,v in g.family.value_counts().head(6).items()}
    for col in ["genus","family"]:
        if len(z):
            a=z.assign(female=z.state.eq("GM")).groupby(col).female.mean()
            result["female_fraction_flower_equal_"+col]=float(a.mean())
        a=mixed[mixed.state.isin(["GD","GM"])].groupby([col,"state"]).size().unstack(fill_value=0).reindex(columns=["GD","GM"],fill_value=0)
        b=a[(a>0).all(1)]
        result["female_hierarchy_both_"+col]={"n":len(b),"rows":int(b.sum().sum()),"counts":{str(k):{c:int(v) for c,v in r.items()} for k,r in b.iterrows()}}
    return result
def tests(d):
    # Explicit contrast of two hierarchies with the specialist sex fixed to female.
    out={}
    for comp,I,F in [("female_only_GD_vs_GM",["GD"],["GM"]),
       ("pure_D_vs_M",["D"],["M"]),("flower_specialist_GM_vs_AM",["GM"],["AM"])]:
        out[comp]={}
        for trait,pos in [("wood","W"),("pollination","biotic"),("annual","annual"),("fleshy","fleshy")]:
            q=d[d.state.isin(I+F)].dropna(subset=[trait])
            g=q.groupby("state")[trait].agg(lambda x:float(x.eq(pos).mean())).to_dict()
            out[comp][trait]={"complete_rows":len(q),"raw_trait_fractions":g,
                "genus":life.conditional(d,trait,pos,I,F,"genus"),"family":life.conditional(d,trait,pos,I,F,"family")}
        # Direction of specialist hierarchy when comparing quantitative traits within shared genera/families.
        for trait in ["height","flower_size"]:
            q=d[d.state.isin(I+F)].copy()
            q[trait]=pd.to_numeric(q[trait],errors="coerce")
            q=q[q[trait]>0]
            if trait=="flower_size":q=q[q.pollination.eq("biotic")&q.family.ne("asteraceae")]
            q["z"]=np.log(q[trait]);q["i"]=q.state.isin(I)
            res={}
            for block in ["genus","family"]:
                a=[]
                for k,g in q.groupby(block):
                    if g.i.nunique()==2:a.append(float(g.loc[g.i,"z"].mean()-g.loc[~g.i,"z"].mean()))
                x=np.array(a)
                r={"informative_blocks":len(x),"complete_rows":len(q),"mean_log_ratio":float(x.mean()) if len(x) else None}
                if len(x)>=5:
                    rng=np.random.default_rng(961);bs=x[rng.integers(len(x),size=(9999,len(x)))].mean(1)
                    null=(x[None,:]*rng.choice([-1,1],size=(9999,len(x)))).mean(1)
                    r.update({"ratio_equal_blocks":float(np.exp(x.mean())),"conditional_block_bootstrap_95":np.exp(np.quantile(bs,[.025,.975])).tolist(),"sign_flip_p_two_sided":float((1+(np.abs(null)>=abs(x.mean())-1e-12).sum())/10000)})
                else:r["status"]="coverage_gate"
                res[block]=r
            out[comp][trait]=res
    return out
def crosswalk(d,tf):
    t,_=life.plants(tf,True)
    t["genus"]=t.genus.astype(str).str.lower()
    a=d.merge(t[["sp","state","genus"]],on="sp",how="inner",suffixes=("_nz","_tos"))
    a["same"]=a.state_nz.eq(a.state_tos)
    # Same accepted name may still have polymorphism, synonyms or time/region variation.
    new=d[~d.sp.isin(t.sp)]
    mnew=new[new.state.isin(["GD","GM","AM"])]
    return {"ToS_species":len(t),"exact_overlap":len(a),"same_fine_state":int(a.same.sum()),
        "cross_tab":pd.crosstab(a.state_nz,a.state_tos).to_dict(),
        "NZ_nonoverlap_names":len(new),"NZ_nonoverlap_mixed_counts":vals(mnew.state),
        "new_name_composition":composition(new),
        "scope":"exact names only, not proof of taxonomic or source independence. No merge of conflicted states; NZ has no independent AD category."}
def main():
    d,qc=read_nz();e,conf=exact_panel(d)
    out={"source":nz.DOI,"source_hash":PIN,"qc":qc,"strict_species_conflicts":conf,
         "panels":{}}
    for label,q in [("primary_all_flora_taxa",d),("strict_exact_species",e)]:
        r={"composition":composition(q),"tests":tests(q),
           "architecture_family_sensitivity":{f:composition(q[q.family.ne(f)]) for f in sorted(FAMS)},
           "exclude_asteraceae_poaceae_cyperaceae":composition(q[~q.family.isin(FAMS)])}
        out["panels"][label]=r
        print("RESULT",label,json.dumps(r,allow_nan=False,default=str),flush=True)
    print("QC",json.dumps(qc,allow_nan=False,default=str),flush=True)
    (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=str)+"\n")
    try:
        files=src.acquire(src.SOURCES["treeofsex"]);tf=life.get_exact(files,"plant.data-may19.csv",life.PIN)
        out["crosswalk"]=crosswalk(e,tf)
        print("CROSSWALK",json.dumps(out["crosswalk"],allow_nan=False,default=str),flush=True)
    except Exception as exc:out["crosswalk_error"]=type(exc).__name__+": "+str(exc)[:180]
    (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=str)+"\n")
if __name__=="__main__":main()
