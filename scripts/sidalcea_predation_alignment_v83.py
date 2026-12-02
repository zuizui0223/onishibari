#!/usr/bin/env python3
"""v83: paired-site predation/seed-stage alignment, original pinned public data.
No raw records, site names, coordinates, or individual identifiers in outputs.
Two studies are not a longitudinal cohort. No multiplication across cohorts.
"""
from pathlib import Path
import io,json,hashlib,re,concurrent.futures
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import sidalcea_predation_source_v82 as predsrc
import sidalcea_stage_v79 as pollsrc
OUT=Path("analysis_results_sidalcea_v83");OUT.mkdir(exist_ok=True)
PFILES={
"weevil_predation_SIDCAM_final.xlsx":"5b67e5c6b04810b17d09357025acf0cf38c4360795c4d5131bf4b114bea078a9",
"Seed_predation_SIDCAM.Rmd":"c8aeffebf6e897c354a72f005dba7066bc15399f4e352a9bce3793593ac186a8",
"README_seed_predation.Rmd":"fe852f9a780c648066b96d65c3f373e6d2ed7f5e3b8e7ba5f5aee4fd4e4f68c5"}
def acquire_pred():
    pending=["https://api.osf.io/v2/nodes/ep2nt/files/"];seen=set();files={}
    while pending and len(seen)<20 and len(files)<len(PFILES):
        u=pending.pop(0)
        if u in seen:continue
        seen.add(u);j=json.loads(predsrc.get(u,2_000_000))
        for row in j.get("data",[]):
            a=row.get("attributes",{});rel=row.get("relationships",{}).get("files",{}).get("links",{}).get("related",{})
            href=rel.get("href") if isinstance(rel,dict) else rel
            if href and (a.get("kind")=="folder" or row.get("type")=="files"):pending.append(href)
            name=a.get("name");url=row.get("links",{}).get("download")
            if name not in PFILES or name in files or not url:continue
            b=predsrc.get(url)
            if hashlib.sha256(b).hexdigest()!=PFILES[name]:raise RuntimeError("source hash changed: "+name)
            files[name]=b
        nxt=j.get("links",{}).get("next")
        if isinstance(nxt,str) and nxt:pending.append(nxt)
    if set(files)!=set(PFILES):raise RuntimeError("incomplete pinned predation source")
    return files
def retry(fn):
    try:return fn()
    except Exception:return fn()
def key(s):
    return s.astype("string").str.strip().str.casefold().str.replace(r"\s+"," ",regex=True)
def name_map(d):
    m=d[["_site","_name"]].dropna().drop_duplicates()
    a=m.groupby("_site")._name.nunique()
    return m[m._site.isin(a[a==1].index)].drop_duplicates("_site").set_index("_site")["_name"].to_dict()
def years(d,col):
    x=pd.to_datetime(d[col],errors="coerce",format="mixed").dt.year
    return {str(int(k)):int(v) for k,v in x.value_counts().items()}
def by_year(d,col):
    x=d[["_site",col]].copy()
    x["year"]=pd.to_datetime(x[col],errors="coerce",format="mixed").dt.year
    return x.dropna(subset=["year"]).groupby("_site").year.agg(lambda x:set(int(v) for v in x)).to_dict()
def rr(a,b):return float(a/b) if b>0 else None
def ci(a):return [float(x) for x in np.quantile(a,[.025,.975])] if len(a) else None
def mean_ci(x,seed=830):
    x=np.asarray(x,float);rng=np.random.default_rng(seed)
    bs=x[rng.integers(len(x),size=(9999,len(x)))].mean(1)
    return {"mean":float(x.mean()),"site_bootstrap_95":ci(bs),"positive":int((x>0).sum()),"negative":int((x<0).sum()),"zero":int((x==0).sum())}
def prepare_pred(raw):
    d=raw.copy()
    d["_site"]=key(d.site_code);d["_name"]=key(d.site_name);d["_sex"]=d.plant_sex.map(pollsrc.sex)
    cols=["ovule_number","developed_ovule","underdeveloped_seed","unfertilized_ovule","seeds_predated"]
    for c in cols:d[c]=pd.to_numeric(d[c],errors="coerce")
    o,a,u,n,p=cols
    good=d._site.notna()&d._sex.notna()&d[cols].notna().all(1)&(d[o]>0)&(d[cols[1:]]>=0).all(1)&(d[cols[1:]].le(d[o],axis=0)).all(1)
    q=d.loc[good].copy()
    pos=q[p]>0
    q["_exclusive"]=(q[a]+q[u]+q[n]+q[p]==q[o])
    q["_inclusive"]=(q[a]+q[u]+q[n]==q[o])
    # An observed equality among non-negative counts is evidence for recorded accounting,
    # not proof that a predated ovule would have otherwise developed.
    qc={"rows":len(d),"valid_counts":len(q),"excluded":int((~good).sum()),"sex_labels":pollsrc.vals(d.plant_sex),
        "positive_predation_rows":int(pos.sum()),"exclusive_closure_all_rows":int(q._exclusive.sum()),
        "exclusive_closure_positive_predation_rows":int((pos&q._exclusive).sum()),
        "inclusive_closure_positive_predation_rows":int((pos&q._inclusive).sum()),
        "duplicate_composite_fruit_keys":int(q.duplicated(["_site","_sex","date_harvested","plot_ID","fruit_ID"],keep=False).sum()),
        "harvest_year_records":years(q,"date_harvested")}
    return q,qc
def pred_sites(q,exclusive=False):
    if exclusive:q=q[q._exclusive]
    o,a,u,n,p=["ovule_number","developed_ovule","underdeveloped_seed","unfertilized_ovule","seeds_predated"]
    d=q.groupby(["_site","_sex"])[[o,a,u,n,p]].sum()
    rows=[]
    for site in sorted(set(q._site)):
        if not all((site,s) in d.index for s in ["F","H"]):continue
        f=d.loc[(site,"F")];h=d.loc[(site,"H")]
        if min(f[o],h[o])<=0:continue
        row={"site":site,"F_predated":float(f[p]/f[o]),"H_predated":float(h[p]/h[o]),"F_developed":float(f[a]/f[o]),"H_developed":float(h[a]/h[o])}
        row["predation_gap_HminusF"]=row["H_predated"]-row["F_predated"]
        row["developed_gap_FminusH"]=row["F_developed"]-row["H_developed"]
        # Ratio conditional on disjoint accounting of observed developed + predated + underdeveloped.
        if exclusive:
            for s,g in [("F",f),("H",h)]:
                total=g[a]+g[u]+g[p]
                row[s+"_predated_given_fertilized_proxy"]=rr(g[p],total)
        rows.append(row)
    return pd.DataFrame(rows).set_index("site") if rows else pd.DataFrame()
def summarize_pred(z,scenario):
    if len(z)<8:return {"sites":len(z),"status":"small"}
    ans={"sites":len(z),"mean_rates":{c:float(z[c].mean()) for c in ["F_predated","H_predated","F_developed","H_developed"]},
         "predation_gap_HminusF":mean_ci(z.predation_gap_HminusF),
         "developed_gap_FminusH":mean_ci(z.developed_gap_FminusH,831)}
    if scenario:
        # One-for-one addback is an upper-end counterfactual accounting assumption,
        # not a measured no-predator treatment. Only use exclusive-closure records.
        for k in [0,.25,.5,.75,1.]:
            diff=z.developed_gap_FminusH-k*z.predation_gap_HminusF
            ans.setdefault("hypothetical_addback_equal_fraction",{})[str(k)]=mean_ci(diff,832)
        ans["scenario_interpretation"]="k fraction of recorded predated ovules added to developed count; equal k across sexes; no causal no-predator estimate"
        if "F_predated_given_fertilized_proxy" in z:
            x=z.dropna(subset=["F_predated_given_fertilized_proxy","H_predated_given_fertilized_proxy"])
            if len(x)>=8:ans["fertilized_proxy_denominator_sensitivity"]={"sites":len(x),"HminusF":mean_ci(x.H_predated_given_fertilized_proxy-x.F_predated_given_fertilized_proxy,833)}
    return ans
def poll_sites(raw):
    d=raw.copy();d["_site"]=key(d.site_code);d["_name"]=key(d.site_name);d["_sex"]=d.plant_sex.map(pollsrc.sex);d["_tr"]=d.treatment.map(pollsrc.treatment)
    o="ovule_number";p="successfully_pollinated_ovules";a="developed_ovule"
    for c in [o,p,a]:d[c]=pd.to_numeric(d[c],errors="coerce")
    good=d._site.notna()&d._sex.notna()&(d._tr=="O")&d[[o,p,a]].notna().all(1)&(d[o]>0)&(d[p]>=0)&(d[a]>=0)&(d[p]<=d[o])&(d[a]<=d[p])
    q=d.loc[good].copy()
    agg=q.groupby(["_site","_sex"])[[o,p,a]].sum();out=[]
    for site in sorted(set(q._site)):
        if not all((site,s) in agg.index for s in ["F","H"]):continue
        f=agg.loc[(site,"F")];h=agg.loc[(site,"H")]
        out.append({"site":site,"open_pollinated_gap":float(f[p]/f[o]-h[p]/h[o]),"open_developed_gap":float(f[a]/f[o]-h[a]/h[o])})
    return pd.DataFrame(out).set_index("site"),q
def corr(x,y,seed=835):
    x=np.asarray(x,float);y=np.asarray(y,float);n=len(x)
    if n<8 or len(np.unique(x))<2 or len(np.unique(y))<2:return {"n":n,"rho":None}
    obs=float(spearmanr(x,y).statistic)
    rng=np.random.default_rng(seed)
    # Exact Spearman permutation correlation from average ranks.
    from scipy.stats import rankdata
    rx=rankdata(x);ry=rankdata(y);rx-=rx.mean();ry-=ry.mean()
    den=np.linalg.norm(rx)*np.linalg.norm(ry)
    null=np.array([np.dot(rx,rng.permutation(ry))/den for _ in range(9999)])
    return {"n":n,"rho":obs,"site_label_permutation_p_two_sided":float((1+(np.abs(null)>=abs(obs)-1e-12).sum())/10000),
            "scope":"exploratory exchangeable-site permutation; spatial/temporal dependence not addressed"}
def alignment(z):
    if len(z)<8:return {"sites":len(z),"status":"small"}
    x=z.open_developed_gap.to_numpy();y=z.predation_gap_HminusF.to_numpy();p=z.open_pollinated_gap.to_numpy()
    return {"sites":len(z),"pollination_gap":mean_ci(p,834),"developed_gap":mean_ci(x,835),"predation_gap":mean_ci(y,836),
            "sign_table":{"both_favor_F":int(((x>0)&(y>0)).sum()),"both_favor_H":int(((x<0)&(y<0)).sum()),
                "opposed_directions":int((x*y<0).sum()),"one_or_both_zero":int((x*y==0).sum())},
            "rho_open_developed_vs_predation":corr(x,y),"rho_open_pollinated_vs_predation":corr(p,y),
            "scope":"different samples and possibly collection periods; association of site-level sex differences only. No multiplication or individual stage tracking."}

def author_accounting(q):
    # Original R code explicitly defines total_fertilized=developed_ovule+underdeveloped_seed.
    # Do not assume developed_ovule alone represents surviving seeds.
    d=q.copy()
    d["_T"]=d.developed_ovule+d.underdeveloped_seed
    good=(d._T>=d.seeds_predated)&(d._T<=d.ovule_number)
    nbad=int((~good).sum());d=d[good].copy()
    d["_U"]=d._T-d.seeds_predated
    cols=["ovule_number","_T","_U","seeds_predated"]
    agg=d.groupby(["_site","_sex"])[cols].sum()
    arr=[];keys=[]
    for k in sorted(set(d._site)):
        if not all((k,s) in agg.index for s in ["F","H"]):continue
        a=np.array([agg.loc[(k,s)].to_numpy(float) for s in ["F","H"]])
        if min(a[:,0])<=0:continue
        arr.append(a);keys.append(k)
    if len(arr)<8:return {"sites":len(arr),"invalid_author_counts":nbad},pd.DataFrame()
    a=np.asarray(arr)
    def metric(x):
        T=(x[:,:,1]/x[:,:,0]).mean(0);U=(x[:,:,2]/x[:,:,0]).mean(0)
        P=(x[:,:,3]/x[:,:,0]).mean(0)
        assert np.allclose(T-P,U)
        E=np.divide(U,T,out=np.zeros_like(U),where=T>0)
        out={"fertilized_F":float(T[0]),"fertilized_H":float(T[1]),
             "unpredated_fertilized_F":float(U[0]),"unpredated_fertilized_H":float(U[1]),
             "predated_per_ovule_F":float(P[0]),"predated_per_ovule_H":float(P[1]),
             "FminusH_before_predation":float(T[0]-T[1]),"FminusH_after_predation":float(U[0]-U[1]),
             "amplification_RD":float(P[1]-P[0])}
        if min(T)>0:
            out.update({"escape_F":float(E[0]),"escape_H":float(E[1]),"escape_FminusH":float(E[0]-E[1])})
            if E[1]>0 and U[1]>0:
                out.update({"initial_F_over_H":float(T[0]/T[1]),"escape_F_over_H":float(E[0]/E[1]),"remaining_F_over_H":float(U[0]/U[1])})
                assert abs(out["initial_F_over_H"]*out["escape_F_over_H"]-out["remaining_F_over_H"])<1e-10
        return out
    point=metric(a);bs={k:[] for k in point};rng=np.random.default_rng(839)
    for _ in range(9999):
        r=metric(a[rng.integers(len(a),size=len(a))])
        for k,v in r.items():
            if k in bs:bs[k].append(v)
    P=a[:,:,3]/a[:,:,0];T=a[:,:,1]/a[:,:,0];U=a[:,:,2]/a[:,:,0]
    delta=T[:,0]-T[:,1];rem=U[:,0]-U[:,1]
    # Rate among the author-defined fertilized proxy, site equal-weight, only positive denominators.
    both=(a[:,:,1]>0).all(1)
    predcond=np.divide(a[:,:,3],a[:,:,1],out=np.zeros_like(P),where=a[:,:,1]>0)
    pair=predcond[both]
    result={"sites":len(a),"invalid_author_counts":nbad,"point":point,
            "site_bootstrap":{k:{"n_defined":len(v),"95":ci(v)} for k,v in bs.items()},
            "paired_fertilized_proxy_positive_sites":int(both.sum()),
            "count_Fadvantage_before":int((delta>0).sum()),"count_Fadvantage_after":int((rem>0).sum()),
            "H_to_F_advantage_after_accounting":int(((delta<0)&(rem>0)).sum()),
            "F_to_H_advantage_after_accounting":int(((delta>0)&(rem<0)).sum()),
            "scope":"author-defined fertilized-class count minus recorded predation. Exact descriptive accounting, not viable seeds, observed prior/post individual transitions, or causal no-predator effect. No multiplication with v79."}
    if len(pair)>=8:
        result["site_equal_predation_given_fertilized_proxy"]={"F":float(pair[:,0].mean()),"H":float(pair[:,1].mean()),
           "HminusF":mean_ci(pair[:,1]-pair[:,0],840)}
    zz=pd.DataFrame({"site":keys,"author_initial_gap":delta,"author_remaining_gap":rem,
       "author_predation_gap":P[:,1]-P[:,0]}).set_index("site")
    return result,zz


def main():
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        pa=ex.submit(retry,acquire_pred);pb=ex.submit(retry,pollsrc.acquire)
        f=pa.result();g=pb.result()
    code=f["Seed_predation_SIDCAM.Rmd"].decode("utf-8-sig")
    lines=code.splitlines()
    defs=[(i+1,line.strip()) for i,line in enumerate(lines) if re.search(r"total_fertilized\s*(<-|=)|total_fertilized\s*\+|total_fertilized\s*\)",line)]
    print("AUTHOR_DENOMINATOR_CODE",json.dumps(defs[:12]),flush=True)
    raw=pd.read_excel(io.BytesIO(f["weevil_predation_SIDCAM_final.xlsx"]),sheet_name="Sheet1")
    q,qc=prepare_pred(raw)
    pred=pred_sites(q)
    excl=pred_sites(q,True)
    author,author_sites=author_accounting(q)
    print("PREDATION_QC",json.dumps(qc,allow_nan=False),flush=True)
    print("AUTHOR_ACCOUNTING",json.dumps(author,allow_nan=False),flush=True)
    pbook=pd.read_excel(io.BytesIO(g["SIDCAM_pollinator_publication_data.xlsx"]),sheet_name=None)
    ps,oq=poll_sites(pbook["Seed_set"])
    pn=name_map(q);on=name_map(oq)
    joined=ps.join(pred,how="inner")
    agree=[i for i in joined.index if i in pn and i in on and pn[i]==on[i]]
    py=by_year(q,"date_harvested");oy=by_year(oq,"date_initiated")
    date_match=sum(bool(py.get(i,set())&oy.get(i,set())) for i in agree)
    out={"source_hashes":PFILES,"pollination_hashes":pollsrc.FILES,"qc":qc,"predation_all_complete":summarize_pred(pred,False),
         "predation_exclusive_closure_sensitivity":summarize_pred(excl,True),"author_denominator_accounting":author,
         "joins":{"predation_sites":len(pred),"pollination_open_sites":len(ps),"same_code_sites":len(joined),"same_code_and_name_sites":len(agree),
                  "same_code_name_and_overlapping_year_sites":date_match,"pollination_initiation_years":years(oq,"date_initiated")},
         "alignment_code_only":alignment(joined),"alignment_code_and_name":alignment(joined.loc[agree])}
    if len(author_sites):
        a=ps.join(author_sites,how="inner").loc[lambda d:d.index.isin(agree)]
        out["author_matched_same_code_name"]={"sites":len(a),"pollination_developed_gap_vs_predation_gap":corr(a.open_developed_gap,a.author_predation_gap),"pollination_gap_vs_unpredated_fertilized_gap":corr(a.open_pollinated_gap,a.author_remaining_gap)}
    (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
