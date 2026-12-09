#!/usr/bin/env python3
"""v85: within-study direction disagreement, uncertainty with unknown covariance.
Secondary reanalysis of published standardized seed-quality effects, not a new search-based meta-analysis.
"""
from pathlib import Path
import io,json,hashlib,math
import numpy as np
import pandas as pd
from scipy.stats import norm
import sex_transition_empirical_v70 as source
OUT=Path("analysis_results_quality_v85");OUT.mkdir(exist_ok=True)
PIN="faea1cab456c4165e0ea58ffacd3c81545d1dfcce8272dd98aeb004ad3270458"
BOOK=None
def capture(name,b,src):
    global BOOK
    if Path(name).name!="Dataset_S1.xls":return {"file":name,"ignored":True}
    sha=hashlib.sha256(b).hexdigest()
    if sha!=PIN:raise RuntimeError("published workbook hash changed")
    BOOK=pd.read_excel(io.BytesIO(b),sheet_name=None)
    return {"file":name,"sha256":sha}
source.inspect_file=capture
def get():
    for _ in range(2):
        r=source.job("quality",source.dryad)
        if BOOK is not None:return
    raise RuntimeError("pinned workbook inaccessible")
def holm(p):
    p=np.asarray(p,float);idx=np.argsort(p)
    adj=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[idx]))
    out=np.empty_like(adj);out[idx]=adj
    return out
def stat(d):
    a=d.yi.to_numpy(float);s=np.sqrt(d.vi.to_numpy(float))
    return {"n":len(a),"mean":float(a.mean()),"se_independent":float(np.sqrt((s*s).sum())/len(s)),
            "se_upper_arbitrary_psd":float(s.mean()),"sign_positive":int((a>0).sum()),"sign_negative":int((a<0).sum())}
def contrast(a,b):
    # Variance bound Var(sum c_i Yi) <= (sum |c_i| sqrt(vi))^2 by Cauchy-Schwarz.
    d=b["mean"]-a["mean"]
    se0=math.hypot(a["se_independent"],b["se_independent"])
    semax=a["se_upper_arbitrary_psd"]+b["se_upper_arbitrary_psd"]
    # Conservative directional conjunction with Bonferroni across the two possible orientations.
    z1=a["mean"]/a["se_upper_arbitrary_psd"];z2=b["mean"]/b["se_upper_arbitrary_psd"]
    p_reversal=min(1.,2*min(max(norm.sf(z1),norm.cdf(z2)),max(norm.cdf(z1),norm.sf(z2))))
    return {"difference_post_minus_pre":d,"se_upper":semax,"se_independent":se0,
       "difference_ci_upper_assumed_normal":[d-1.96*semax,d+1.96*semax],
       "difference_p_upper_assumed_normal":float(2*norm.sf(abs(d)/semax)),
       "reversal_conjunction_p_upper":float(p_reversal),
       "opposite_point_estimate_signs":bool(a["mean"]*b["mean"]<0)}
def main():
    get()
    d=BOOK["female advantage"].copy()
    d["yi"]=pd.to_numeric(d.yi,errors="coerce");d["vi"]=pd.to_numeric(d.vi,errors="coerce")
    d["stage"]=d["life stage"].astype(str).str.lower().str.strip().str.replace(r"[\s_-]+","",regex=True)
    d=d.dropna(subset=["reference id","species","yi","vi"])
    d=d[(d.vi>0)&d.stage.isin(["pregermination","postgermination"])]
    assert len(d)==196
    rows=[]
    for (ref,sp),g in d.groupby(["reference id","species"]):
        pre=g[g.stage=="pregermination"];post=g[g.stage=="postgermination"]
        if len(pre) and len(post):
            a=stat(pre);b=stat(post)
            rows.append({"reference_id":str(ref),"species_as_published":str(sp),"pre":a,"post":b,**contrast(a,b)})
    assert len(rows)==11 and len({r["reference_id"] for r in rows})==11
    for i,r in enumerate(rows):
        r["difference_holm_p_upper"]=float(holm([z["difference_p_upper_assumed_normal"] for z in rows])[i])
        r["reversal_holm_p_upper"]=float(holm([z["reversal_conjunction_p_upper"] for z in rows])[i])
    signs={"pre_positive_post_positive":0,"pre_negative_post_negative":0,"pre_positive_post_negative":0,"pre_negative_post_positive":0,"at_least_one_zero":0}
    for r in rows:
        a=r["pre"]["mean"];b=r["post"]["mean"]
        k="at_least_one_zero" if a*b==0 else ("pre_"+("positive" if a>0 else "negative")+"_post_"+("positive" if b>0 else "negative"))
        signs[k]+=1
    # A source-level sensitivity, no quantitative combination with life-stage log RR.
    # For pairs with multiple endpoints in each stage compare cross-stage sign disagreement
    # with within-stage disagreement from the same paper; descriptive, not independent trials.
    agreement=[]
    for (ref,sp),g in d.groupby(["reference id","species"]):
        a=g.loc[g.stage=="pregermination","yi"].to_numpy(float)
        b=g.loc[g.stage=="postgermination","yi"].to_numpy(float)
        if min(len(a),len(b))<2:continue
        def discord(a,b,within=False):
            z=a[:,None]*b[None,:]
            if within:z=z[np.triu_indices(len(a),k=1)]
            return float((z<0).mean()) if z.size else None
        agreement.append({"species":str(sp),"n_pre":len(a),"n_post":len(b),
          "cross_disagreement":discord(a,b),"within_pre":discord(a,a,True),"within_post":discord(b,b,True)})
    out={"source_sha256":PIN,"valid_effects":len(d),"paired_studies":len(rows),
      "paired_species":len({r["species_as_published"] for r in rows}),"point_signs":signs,
      "robust_difference_unadjusted":sum(r["difference_p_upper_assumed_normal"]<.05 for r in rows),
      "robust_difference_holm":sum(r["difference_holm_p_upper"]<.05 for r in rows),
      "robust_reversal_unadjusted":sum(r["reversal_conjunction_p_upper"]<.05 for r in rows),
      "robust_reversal_holm":sum(r["reversal_holm_p_upper"]<.05 for r in rows),
      "pairs":rows,"descriptive_within_cross_sign_disagreement":agreement,
      "scope":"equal outcome-weighted published Hedges-type effects, same reference/species but possibly different samples and traits. Marginal variances treated as known; Gaussian approximation. Worst-case covariance bound is not a test of sequential lifecycle transitions. Pair/study not individual, no phylogenetic or publication bias correction, no new systematic search."}
    (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
