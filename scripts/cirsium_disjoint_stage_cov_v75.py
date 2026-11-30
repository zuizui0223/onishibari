#!/usr/bin/env python3
"""v75: distinguish stage compensation and morph-specific variation from ratio artifacts.
Independent disjoint samples within each site and sex, repeated partitions are NOT independent replicates.
Only site-level aggregate output; no locations or plant identifiers.
"""
from pathlib import Path
import json, math
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import sex_transition_matched_v71 as prev
OUT=Path("analysis_results_cirsium_v75")
OUT.mkdir(exist_ok=True)
R=256; B=4999; P=4999
COLS=["log_F_flowers","log_H_flowers","log_F_viable","log_H_viable","log_display_ratio","log_conversion_ratio","log_total_ratio","log_formation_ratio","log_quality_ratio"]

def vec(f,h):
    F=f.sum(0);H=h.sum(0)
    if min(F.min(),H.min())<=0:return None
    Fm=F/len(f);Hm=H/len(h)
    d=np.log(Fm[0]/Hm[0]);c=np.log((F[2]/F[0])/(H[2]/H[0]))
    t=np.log(Fm[2]/Hm[2]);e=np.log((F[1]/F[0])/(H[1]/H[0]));q=np.log((F[2]/F[1])/(H[2]/H[1]))
    if abs(d+c-t)>1e-10 or abs(e+q-c)>1e-10:raise ValueError("stage identity")
    return np.array([np.log(Fm[0]),np.log(Hm[0]),np.log(Fm[2]),np.log(Hm[2]),d,c,t,e,q])

def covxy(a,b):
    # split x site matrices; average across splits, not treating splits as new observations.
    return float(np.mean(np.sum((a-a.mean(1,keepdims=True))*(b-b.mean(1,keepdims=True)),axis=1)/(a.shape[1]-1)))

def cross(a,b,i,j):
    return (covxy(a[:,:,i],b[:,:,j])+covxy(a[:,:,j],b[:,:,i]))/2

def stats(a,b):
    cv=lambda i,j:cross(a,b,i,j)
    out={"cov_display_conversion":cv(4,5),"var_display":cv(4,4),"var_conversion":cv(5,5),
         "var_total_ratio":cv(6,6),"var_F_log_viable":cv(2,2),"var_H_log_viable":cv(3,3),
         "cov_F_H_log_viable":cv(2,3),"cov_formation_quality":cv(7,8)}
    out["var_H_minus_F"]=out["var_H_log_viable"]-out["var_F_log_viable"]
    out["stage_covariance_term"]=2*out["cov_display_conversion"]
    out["sex_covariance_term"]=-2*out["cov_F_H_log_viable"]
    assert abs(out["var_total_ratio"]-(out["var_display"]+out["var_conversion"]+out["stage_covariance_term"]))<1e-9
    assert abs(out["var_total_ratio"]-(out["var_F_log_viable"]+out["var_H_log_viable"]+out["sex_covariance_term"]))<1e-9
    return out

def site_pairs(census,raw,localities):
    lookup={}
    for _,r in raw.iterrows():
        k=prev.old.key(r.Locality);p=prev.dms(r.Sex)
        if k in localities and p is not None:
            if k in lookup and lookup[k]!=p:raise ValueError("conflicting coordinate key")
            lookup[k]=p
    a=census.copy()
    a["_F"]=pd.to_numeric(a["Number of females"],errors="coerce")
    a["_H"]=pd.to_numeric(a["Number of cosexuals"],errors="coerce")
    a["_N"]=pd.to_numeric(a["population_sample_size"],errors="coerce")
    a["_coord"]=a.apply(prev.census_coord,axis=1)
    a=a[a[["_F","_H","_N"]].notna().all(1)&(a._F>=0)&(a._H>=0)&(a._N>0)&(a._F+a._H==a._N)&a._coord.notna()]
    matches={}
    for k,p in lookup.items():
        ids=[i for i,r in a.iterrows() if prev.dist(p,r._coord)<=25]
        if len(ids)==1:matches[k]=ids[0]
    duplicate=set(pd.Series(list(matches.values()),dtype=object).value_counts().loc[lambda x:x>1].index)
    return {k:float(a.loc[i,"_F"]/a.loc[i,"_N"]) for k,i in matches.items() if i not in duplicate}

def frequency_analysis(full,match):
    keys=[k for k in full if k in match]
    if len(keys)<8:return {"n":len(keys),"status":"insufficient"}
    x=np.stack([full[k] for k in keys]);q=np.array([match[k] for k in keys]);rng=np.random.default_rng(753)
    # Same-site absolute and relative outcomes, no inference about direction or temporal causation.
    cols={"F_log_viable":2,"H_log_viable":3,"total_log_ratio":6,"display_log_ratio":4,"conversion_log_ratio":5}
    out={}
    for k,j in cols.items():
        z=x[:,j]
        rho=float(spearmanr(q,z).statistic)
        bs=[]
        for _ in range(B):
            ids=rng.integers(len(q),size=len(q))
            if len(set(q[ids]))>1 and len(set(z[ids]))>1:bs.append(float(spearmanr(q[ids],z[ids]).statistic))
        out[k]={"rho":rho,"site_bootstrap_95":np.quantile(bs,[.025,.975]).tolist()}
    return {"n":len(keys),"results":out,"note":"25m unique coordinate join, survey years may differ; no direct measurement of pollen limitation or causal effects"}

def analyze(census,raw,monotonic):
    b,cols,good,mono=prev.locality_stage(raw)
    selected=b.loc[good&(mono if monotonic else True)].copy()
    by={};full={};bad=0;too_small=0
    for k,g in selected.groupby("_local"):
        f=g.loc[g._sex=="F",cols].to_numpy(float)
        h=g.loc[g._sex=="H",cols].to_numpy(float)
        if min(len(f),len(h))<6:too_small+=1;continue
        v=vec(f,h)
        if v is None:bad+=1;continue
        by[k]=(f,h);full[k]=v
    n=len(by)
    if n<8:raise ValueError("insufficient locality panel")
    result={"localities":n,"rows":sum(len(f)+len(h) for f,h in by.values()),"zero_component_sites":bad,"small_sites":too_small,
            "full_sample_covariance":stats(np.stack(list(full.values()))[None,:,:],np.stack(list(full.values()))[None,:,:]),
            "sex_ratio_associations":frequency_analysis(full,site_pairs(census,raw,set(by)))}
    rng=np.random.default_rng(752)
    aa=[];bb=[];attempts=0
    # Exclude an entire partition if any site/sex half has an undefined log. Report rejection.
    while len(aa)<R and attempts<4*R:
        attempts+=1;av=[];bv=[]
        for f,h in by.values():
            fi=rng.permutation(len(f));hi=rng.permutation(len(h));nf=len(f)//2;nh=len(h)//2
            a=vec(f[fi[:nf]],h[hi[:nh]]);b=vec(f[fi[nf:]],h[hi[nh:]])
            if a is None or b is None:break
            av.append(a);bv.append(b)
        if len(av)==n:aa.append(av);bb.append(bv)
    result["partitions"]={"accepted":len(aa),"attempted":attempts,"target":R,"conditioning":"whole partition requires positive counts in both disjoint halves of every locality"}
    if len(aa)<64:
        result["split_status"]="too_many_zero_halves"
        return result
    a=np.asarray(aa);b=np.asarray(bb)
    point=stats(a,b);bs={k:[] for k in point}
    for _ in range(B):
        idx=rng.integers(n,size=n)
        z=stats(a[:,idx,:],b[:,idx,:])
        for k,v in z.items():bs[k].append(v)
    result["split_cross_covariance"]=point
    result["site_bootstrap_95"]={k:np.quantile(v,[.025,.975]).tolist() for k,v in bs.items()}
    # Permute all conversion estimates for a site together, identically for every split.
    # Tests spatial alignment under exchangeable site labels, not causal compensation.
    null=np.empty(P)
    for i in range(P):
        idx=rng.permutation(n)
        null[i]=(covxy(a[:,:,4],b[:,idx,5])+covxy(b[:,:,4],a[:,idx,5]))/2
    obs=point["cov_display_conversion"]
    result["compensation_permutation"]={"observed":obs,"null_95":np.quantile(null,[.025,.975]).tolist(),
        "p_negative":float((1+np.sum(null<=obs))/(P+1)),"p_positive":float((1+np.sum(null>=obs))/(P+1)),
        "p_two_sided":float(min(1,2*min((1+np.sum(null<=obs))/(P+1),(1+np.sum(null>=obs))/(P+1))))}
    result["warning"]="Split cross-variance estimates may be negative because finite samples; bootstrap is site conditional on sampled plants/partitions, not causal tradeoff or independent population replication. Shared-site environmental effects can induce covariance. Clonal genets unverified."
    return result

def main():
    # Synthetic exact identities and no shared denominator across halves.
    a=np.array([[10.,5.,2.],[8.,4.,1.],[7.,4.,2.]])
    b=np.array([[11.,7.,4.],[9.,6.,3.],[6.,5.,2.]])
    assert vec(a,b) is not None
    _,src=prev.fetch_retry("cirsium",prev.cirsium_sources)
    name="ECE3-16-e74093-s001.xlsx"
    if name not in prev.BOOKS:raise RuntimeError("missing source-pinned workbook")
    t=prev.BOOKS[name]
    result={}
    for species,cs,ts in [("C. heterophyllum","Set 1","Set 3"),("C. palustre","Set 2","Set 4")]:
        result[species]={}
        for label,mono in [("all_complete",False),("monotonic",True)]:
            result[species][label]=analyze(t[cs],t[ts],mono)
            print("RESULT",species,label,json.dumps(result[species][label],allow_nan=False),flush=True)
        (OUT/"summary.json").write_text(json.dumps({"source":prev.EXPECTED[name],"results":result},indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
