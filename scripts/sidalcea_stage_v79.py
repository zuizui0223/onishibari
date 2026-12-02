#!/usr/bin/env python3
"""v79: matched-site pollination/seed stages. Original OSF workbook, hash pinned.
No plant, site names, identifiers or coordinates are exported.
"""
import io,json,hashlib,re,math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr,binomtest
import sidalcea_source_audit_v78 as src
OUT=Path("analysis_results_sidalcea_v79");OUT.mkdir(exist_ok=True)
FILES={
 "SIDCAM_pollinator_publication_data.xlsx":"814563b0f99ee922e53e770b9ca5f147937390b0963cc3d2d82e992cfc11ae23",
 "SIDCAM_pollinator_publication_PDF.Rmd":"20c60d38b5b68bb62868fe051cb75262307ad81fac38b5e8f54fb66537243bf4",
 "README.md":"79844874e7f6f8eae2bde887dd8161565da156a2b723440f7151c6ab37af84f3"}
def acquire():
    pending=["https://api.osf.io/v2/nodes/78fbk/files/"];seen=set();files={}
    while pending and len(seen)<20 and len(files)<len(FILES):
        u=pending.pop(0)
        if u in seen:continue
        seen.add(u)
        j=json.loads(src.get(u,2_000_000))
        for row in j.get("data",[]):
            a=row.get("attributes",{});rel=row.get("relationships",{}).get("files",{}).get("links",{}).get("related",{})
            href=rel.get("href") if isinstance(rel,dict) else rel
            if href and (a.get("kind")=="folder" or row.get("type")=="files"):pending.append(href)
            name=a.get("name");download=row.get("links",{}).get("download")
            if name not in FILES or name in files or not download:continue
            b=src.get(download)
            if hashlib.sha256(b).hexdigest()!=FILES[name]:raise RuntimeError("source changed: "+name)
            files[name]=b
        nxt=j.get("links",{}).get("next")
        if isinstance(nxt,str) and nxt:pending.append(nxt)
    if set(files)!=set(FILES):raise RuntimeError("missing hash-pinned source files")
    return files
def normal(x):
    return re.sub(r"[^a-z0-9]+","",str(x).strip().lower())
def sex(x):
    z=normal(x)
    if z in {"f","female","females","pistillate"}:return "F"
    if z in {"h","hermaphrodite","hermaphrodites","herm","hermaphroditic","cosexual","bisexual","perfect"}:return "H"
    return None
def treatment(x):
    z=normal(x)
    if z in {"open","openpollinated","openpollination","openpoll","control","natural","naturallypollinated","ambient","op"}:return "O"
    if z in {"hand","handpollinated","handpollination","handpoll","supplemented","supplement","supplementation","pollensupplemented","pollensupplementation","pollenaddition","pollenadded","cross","crosspollinated","outcrossed","outcross","hp"}:return "X"
    return None
def vals(s):return {str(k):int(v) for k,v in s.value_counts(dropna=False).items()}
def ratio(a,b):return float(a/b) if b>0 else None
def logratio(a,b):return float(math.log(a/b)) if a>0 and b>0 else None
def summary(values):
    x=np.asarray(values,float);return [float(v) for v in np.quantile(x,[.025,.975])] if len(x) else None
def metrics(a):
    # a = sites x F/H x O/X x (ovules, pollinated proxy, developed proxy)
    # Equal-site weighting of rates, then exact ratio product at pooled standardized rates.
    p=a[:,:,:,1]/a[:,:,:,0];d=a[:,:,:,2]/a[:,:,:,0]
    P=p.mean(0);D=d.mean(0)
    # This conditional stage is weighted by pollination proxy across standardized sites.
    C=np.divide(D,P,out=np.zeros_like(D),where=P>0)
    assert np.allclose(P*C,D)
    out={}
    for i,s in enumerate(["F","H"]):
        for j,t in enumerate(["O","X"]):
            for k,x in [("pollinated",P),("developed",D),("developed_given_pollinated",C)]:
                out[s+"_"+t+"_"+k]=float(x[i,j]) if (k!="developed_given_pollinated" or P[i,j]>0) else None
    for k,x in [("pollinated",P),("developed",D),("developed_given_pollinated",C)]:
        # Ratios are defined only if both underlying stage rates are meaningful.
        if k=="developed_given_pollinated" and np.any(P<=0):continue
        out[k+"_FminusH_open"]=float(x[0,0]-x[1,0])
        out[k+"_FminusH_hand"]=float(x[0,1]-x[1,1])
        out[k+"_sex_by_treatment_RD"]=float((x[0,1]-x[0,0])-(x[1,1]-x[1,0]))
        out[k+"_F_over_H_open"]=ratio(x[0,0],x[1,0])
        out[k+"_F_over_H_hand"]=ratio(x[0,1],x[1,1])
        u=logratio(x[0,0],x[1,0]);v=logratio(x[0,1],x[1,1])
        out[k+"_log_RR_change"]=v-u if u is not None and v is not None else None
    return out
def analyze_seed(s):
    d=s.copy();d["_sex"]=d.plant_sex.map(sex);d["_tr"]=d.treatment.map(treatment)
    print("SCHEMA_SEED",json.dumps({"sex":vals(d.plant_sex),"treatment":vals(d.treatment)},allow_nan=False),flush=True)
    cols=["ovule_number","successfully_pollinated_ovules","developed_ovule","underdeveloped_seed","unfertilized_ovule","initiated_flowers","filled_fruits"]
    for c in cols:d[c]=pd.to_numeric(d[c],errors="coerce")
    a,b,c,u,n,initiated,filled=cols
    eligible=d["_sex"].notna()&d["_tr"].notna()&d.site_code.notna()&d.stem_ID.notna()&d[[a,b,c]].notna().all(1)
    numeric=(d[a]>0)&(d[b]>=0)&(d[c]>=0)&(d[b]<=d[a])&(d[c]<=d[b])
    q=d.loc[eligible&numeric].copy()
    q["_site"]=q.site_code.astype(str).str.strip()
    q["_stem"]=q.stem_ID.astype(str).str.strip()
    fruitkeys=["_site","_sex","_tr","_stem","fruit_ID"]
    dup=int(q.duplicated(fruitkeys,keep=False).sum())
    qc={"rows":len(d),"recognized_complete":int(eligible.sum()),"valid_nested_counts":len(q),"nonmonotonic":int((eligible&~numeric).sum()),"duplicate_fruit_keys":dup,
        "pollinated_equals_developed_plus_underdeveloped_rows":int((q[b]==q[c]+q[u]).sum()),
        "ovules_equals_pollinated_plus_unfertilized_rows":int((q[a]==q[b]+q[n]).sum()),
        "stem_count":int(q.groupby(["_site","_sex","_tr","_stem"]).ngroups),
        "stem_id_shared_between_treatments":int((q.groupby(["_site","_sex","_stem"])["_tr"].nunique()>1).sum()),
        "stems_with_nonconstant_initiated_or_filled":int(((q.groupby(["_site","_sex","_tr","_stem"])[[initiated,filled]].nunique()>1).any(axis=1)).sum())}
    print("SEED_QC",json.dumps(qc),flush=True)
    if dup:raise RuntimeError("duplicate fruit keys: review data")
    if len(q)<.8*len(d):raise RuntimeError("schema/coverage gate")
    gr=q.groupby(["_site","_sex","_tr"])[[a,b,c]].sum()
    sites=[];data=[]
    for site in sorted(set(q._site)):
        keys=[(site,s,t) for s in ["F","H"] for t in ["O","X"]]
        if all(k in gr.index for k in keys):
            z=np.array([gr.loc[k].to_numpy(float) for k in keys]).reshape(2,2,3)
            if np.all(z[:,:,0]>0):sites.append(site);data.append(z)
    if len(data)<8:raise RuntimeError("fewer than eight matched sites")
    a=np.asarray(data);point=metrics(a);rng=np.random.default_rng(791)
    boots={k:[] for k in point}
    for _ in range(9999):
        z=metrics(a[rng.integers(len(a),size=len(a))])
        for k in boots:
            if z.get(k) is not None:boots[k].append(z[k])
    # Joint distribution of site-specific sex differences, not separate independent site samples.
    p=a[:,:,:,1]/a[:,:,:,0];d=a[:,:,:,2]/a[:,:,:,0]
    gap=d[:,0,:]-d[:,1,:];interaction=gap[:,1]-gap[:,0]
    ret={"qc":qc,"matched_sites":len(sites),"point":point,
         "site_bootstrap":{k:{"n_defined":len(v),"95":summary(v)} for k,v in boots.items()},
         "direction_counts":{"F_developed_gt_H_open":int((gap[:,0]>0).sum()),"F_developed_gt_H_hand":int((gap[:,1]>0).sum()),
                              "absolute_gap_increases_hand":int((interaction>0).sum()),"absolute_gap_decreases_hand":int((interaction<0).sum())},
         "scope":"ovule-weighted sampled fruit rates within site-sex-treatment, equal site weighting; conditional on sampled fruits, not per initiated flower, plant, or lifetime success. Site cluster bootstrap, not randomized sex or proof of fertilization stage."}
    # Site-wise open fruit outcome for joining visits after exact name/code crosswalk.
    return ret,{site:float(gap[i,0]) for i,site in enumerate(sites)}
def analyze_visit(v,info,open_gap):
    d=v.copy();d["_sex"]=d.plant_sex.map(sex)
    for c in ["total_insect_visits","open_flowers","visitation_rate"]:d[c]=pd.to_numeric(d[c],errors="coerce")
    q=d.loc[d._sex.notna()&d.site_name.notna()&d.site_visit_code.notna()&d.date.notna()&(d.open_flowers>0)&(d.total_insect_visits>=0)].copy()
    print("VISIT_QC",json.dumps({"rows":len(d),"valid":len(q),"sex":vals(d.plant_sex)},allow_nan=False),flush=True)
    # Exact site name map to census site code. Never export names.
    m=info.dropna(subset=["site_name","site_code"]).copy()
    m["site_name"]=m.site_name.astype(str).str.strip();m["site_code"]=m.site_code.astype(str).str.strip()
    counts=m.groupby("site_name").site_code.nunique()
    mapper=m[m.site_name.isin(counts[counts==1].index)].drop_duplicates("site_name").set_index("site_name").site_code
    q["_site"]=q.site_name.astype(str).str.strip().map(mapper)
    q=q.dropna(subset=["_site"])
    gr=q.groupby(["_site","site_visit_code","date","_sex"])[["total_insect_visits","open_flowers"]].sum()
    rec=[]
    for k in gr.index.droplevel(-1).unique():
        if (*k,"F") in gr.index and (*k,"H") in gr.index:
            F=gr.loc[(*k,"F")];H=gr.loc[(*k,"H")]
            rec.append({"site":k[0],"F":float(F.total_insect_visits/F.open_flowers),"H":float(H.total_insect_visits/H.open_flowers)})
    if not rec:return {"matched_visit_events":0,"reason":"no exact paired event keys"}
    e=pd.DataFrame(rec).groupby("site")[["F","H"]].mean()
    # Per open flower per recorded survey, NOT time-standardized visit rate.
    f=e.F.to_numpy();h=e.H.to_numpy();rng=np.random.default_rng(792)
    bs=[]
    for _ in range(9999):
        i=rng.integers(len(e),size=len(e));bs.append(float((h[i]-f[i]).mean()))
    paired=[k for k in e.index if k in open_gap]
    flips=sum(e.loc[k,"H"]>e.loc[k,"F"] and open_gap[k]>0 for k in paired)
    nonflips=sum(e.loc[k,"H"]<e.loc[k,"F"] and open_gap[k]<0 for k in paired)
    return {"matched_visit_events":len(rec),"sites":len(e),"F_visits_per_open_flower":float(f.mean()),"H_visits_per_open_flower":float(h.mean()),
            "H_minus_F":float((h-f).mean()),"site_bootstrap_95":summary(bs),
            "H_more_visits_sites":int((h>f).sum()),"F_more_visits_sites":int((f>h).sum()),
            "seed_join_sites":len(paired),"H_more_visits_and_F_more_developed_sites":int(flips),
            "opposite_direction_reversal_sites":int(nonflips),
            "scope":"paired observational survey events, per flower per survey, equal event within site and equal site weights; seed sample not same flower or date; no inferred per-visit conversion"}
def main():
    f=acquire()
    # Inspect authors' exact outcome definitions from source code, not guesses.
    r=f["SIDCAM_pollinator_publication_PDF.Rmd"].decode("utf-8-sig")
    lines=[line.strip() for line in r.splitlines() if re.search(r"successfully_pollinated_ovules|developed_ovule|underdeveloped_seed|unfertilized_ovule|initiated_flowers|filled_fruits|treatment\s*==|factor\(treatment",line)]
    # only source code expressions, never dataset rows or personal/location identifiers
    print("AUTHOR_OUTCOME_CODE",json.dumps(lines[:35]),flush=True)
    book=pd.read_excel(io.BytesIO(f["SIDCAM_pollinator_publication_data.xlsx"]),sheet_name=None)
    ret,open_gap=analyze_seed(book["Seed_set"])
    result={"source_sha256":FILES,"seed":ret,"visitation":analyze_visit(book["Visitation"],book["Site_information"],open_gap)}
    (OUT/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("RESULT_SEED",json.dumps(ret,allow_nan=False),flush=True)
    print("RESULT_VISIT",json.dumps(result["visitation"],allow_nan=False),flush=True)
if __name__=="__main__":main()
