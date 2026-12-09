#!/usr/bin/env python3
"""v100: source-pinned architecture decomposition and held-out taxonomic prediction.
H/GM comparisons only; no direct evolutionary or causal inference."""
from pathlib import Path
import io,json,hashlib,re,csv,urllib.parse,concurrent.futures,math
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from Bio import Phylo
import capitulum_sources_v98 as src
OUT=Path("analysis_results_capitulum_v100");OUT.mkdir(exist_ok=True)
TOR="fe4c06e8175065813eadc2f434c4c012a200b291279a19b5f9b3ee283a9a7ef6"
HEL={"Table S7_Helichrysum species list.csv":"a85e958571b3dcbcdefd4416330a52a24cb71b4f5230c899daf40c1d23f1ce32",
     "Analysis.R":"be8d1570eb65c66ba029b3ac520be18bb05b63be0d35a74f803830f1776d72de",
     "READ-ME.txt":"50e9600d98e5c65062b06e36b813b43cc9ddd6dd1447ba76e077f5217610245d",
     "Helichrysum_ML tree_pruned.tre":"17caf33b812346b8c9b9561c1811f5741b3db8baa793ac30d0e9ebf110bc62b4",
     "Pruned_datedtree_ML_MPE2025.tre":"1d13edc9a8655878481c4f616ed257fbc644cf82ed8bcada05e858e0cc77a704"}
def fetch(record,pins):
    meta=json.loads(src.get("https://zenodo.org/api/records/"+str(record)))
    by={f["key"]:f for f in meta["files"]}
    out={}
    for name,pin in pins.items():
        if name not in by:raise RuntimeError("missing official archive file "+name)
        f=by[name];err=[]
        for url in [f["links"]["self"],"https://zenodo.org/api/records/"+str(record)+"/files/"+urllib.parse.quote(name)+"/content",
                    "https://zenodo.org/records/"+str(record)+"/files/"+urllib.parse.quote(name)+"?download=1"]:
            if urllib.parse.urlsplit(url).hostname!="zenodo.org":continue
            try:
                b=src.get(url)
                if hashlib.sha256(b).hexdigest()!=pin:raise ValueError("source checksum changed")
                out[name]=b;break
            except Exception as e:err.append(type(e).__name__)
        if name not in out:raise RuntimeError("pinned file failed "+name+" "+str(err))
    return out
def norm(s):return re.sub(r"[^a-z0-9]+","",str(s).lower())
def name(s):
    x=re.sub(r"[_\s]+"," ",str(s).strip()).lower()
    return x if re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",x) else None
def summary(x):
    a=np.asarray(x,float)
    return np.quantile(a,[.025,.975]).tolist() if len(a) else None
def fit_predict(train,test,y,cols,alpha):
    if not cols:
        # Jeffreys prior mean for small held-out clade folds.
        return np.full(len(test),(train[y].sum()+.5)/(len(train)+1))
    X=train[cols].to_numpy(float);Xt=test[cols].to_numpy(float)
    m=X.mean(0);s=X.std(0);s[s==0]=1
    X=np.column_stack([np.ones(len(train)),(X-m)/s]);Xt=np.column_stack([np.ones(len(test)),(Xt-m)/s])
    yy=train[y].to_numpy(float)
    def obj(beta):
        z=X@beta
        return np.logaddexp(0,z).sum()-yy@z+alpha/2*(beta[1:]@beta[1:])
    def grad(beta):
        g=X.T@(expit(X@beta)-yy);g[1:]+=alpha*beta[1:];return g
    f=minimize(obj,np.zeros(X.shape[1]),jac=grad,method="BFGS",options={"gtol":1e-7})
    if not f.success and np.linalg.norm(grad(f.x))>1e-5:raise RuntimeError("logistic solver failed")
    return np.clip(expit(Xt@f.x),1e-8,1-1e-8)
def cv(d,block,models,alpha=1,bootstrap=True):
    d=d.reset_index(drop=True)
    sizes=d.groupby(block).size()
    if len(d)<24 or sizes.size<5 or d.y.value_counts().min()<5:return {"status":"coverage_gate","n":len(d),"blocks":len(sizes)}
    preds={m:np.full(len(d),np.nan) for m in models}
    for key,g in d.groupby(block):
        train=d[d[block]!=key]
        if train.y.nunique()!=2:return {"status":"single_class_training_fold","n":len(d),"blocks":len(sizes)}
        for m,cols in models.items():preds[m][g.index]=fit_predict(train,g,"y",cols,alpha)
    y=d.y.to_numpy();blocks=d[block].to_numpy()
    if any(not np.isfinite(v).all() for v in preds.values()):raise RuntimeError("incomplete CV")
    losses={k:(y-v)**2 for k,v in preds.items()};logs={k:-(y*np.log(v)+(1-y)*np.log1p(-v)) for k,v in preds.items()}
    b=[np.flatnonzero(blocks==k) for k in sizes.index]
    out={"status":"exploratory","n":len(d),"n_GM":int(y.sum()),"blocks":len(b),"max_block":int(sizes.max()),
         "models":models,"brier_species":{k:float(v.mean()) for k,v in losses.items()},
         "brier_equal_blocks":{k:float(np.mean([v[i].mean() for i in b])) for k,v in losses.items()},
         "logloss_species":{k:float(v.mean()) for k,v in logs.items()}}
    if bootstrap:
        rng=np.random.default_rng(100);idx=rng.integers(len(b),size=(9999,len(b)))
        for k in models:
            z=np.array([(losses["baseline"][i]-losses[k][i]).mean() for i in b])
            out.setdefault("equal_block_gain_conditional_95",{})[k]=summary(z[idx].mean(1))
    return out
def geom_decomp(d,g1,g0,columns):
    a=d[d.state==g1];b=d[d.state==g0]
    if min(len(a),len(b))<5:return {"status":"coverage_gate"}
    diff={k:float(a[k].mean()-b[k].mean()) for k in columns}
    if abs(diff["log_density"]-(diff["log_total"]-diff["log_area"]))>1e-8:raise RuntimeError("density identity")
    return {"n":{g1:len(a),g0:len(b)},"log_contrast":diff,"geometric_ratio":{k:float(np.exp(v)) for k,v in diff.items()}}
def torices():
    f=fetch(2565327,{"data_aster.txt":TOR})
    d=src.table("data_aster.txt",f["data_aster.txt"])["table"]
    req={"species","sexual.system","head_area","nflow","densflw","mean.size.out","mean.size.inn"}
    if not req<=set(d.columns) or len(d)!=88:raise RuntimeError("Torices schema")
    d["state"]=d["sexual.system"].map({"Hermaphroditism":"H","Gynomonoecy":"GM","Monoecy":"M"})
    d["sp"]=d.species.map(name);d["genus"]=d.sp.str.split().str[0]
    for k in ["head_area","nflow","densflw","mean.size.out","mean.size.inn"]:d[k]=pd.to_numeric(d[k],errors="coerce")
    q=d.dropna(subset=["sp","state","head_area","nflow","densflw"]).copy()
    q=q[(q.head_area>0)&(q.nflow>0)&(q.densflw>0)]
    q["log_area"]=np.log(q.head_area);q["log_total"]=np.log(q.nflow);q["log_density"]=q.log_total-q.log_area
    err=np.abs(np.log(q.densflw)-q.log_density)
    # Author density may use an averaged ratio; report disagreement, use derived density identity.
    if q.sp.duplicated().any():raise RuntimeError("duplicate species")
    res={"rows":len(d),"state_counts":d.state.value_counts().to_dict(),"exact_species_rows":int(d.sp.notna().sum()),
         "complete_geometry":len(q),"density_formula_max_log_error":float(err.max()),"density_formula_within_1pct":int((err<.01).sum()),
         "decomposition":{g+"_vs_H":geom_decomp(q,g,"H",["log_area","log_total","log_density"]) for g in ["GM","M"]}}
    z=q[q.state.isin(["H","GM"])].copy();z["y"]=z.state.eq("GM").astype(int)
    models={"baseline":[],"area":["log_area"],"count":["log_total"],"density":["log_density"],"area_count":["log_area","log_total"]}
    res["H_vs_GM_genus_holdout"]={str(a):cv(z,"genus",models,a) for a in [.1,1,10]}
    # Matched endpoint available for outer/inner fruit, no interpretation of fruit size as viable offspring.
    v=z[(z["mean.size.out"]>0)&(z["mean.size.inn"]>0)].copy()
    v["log_outer"]=np.log(v["mean.size.out"]);v["log_inner"]=np.log(v["mean.size.inn"]);v["log_outer_inner"]=v.log_outer-v.log_inner
    res["fruit_matched_H_GM_genus_holdout"]=cv(v,"genus",{**models,"architecture_fruit_gradient":["log_area","log_total","log_outer_inner"]})
    print("TORICES_RESULT",json.dumps(res,allow_nan=False),flush=True)
    return res
def parse_hel_table(b):
    text=b.decode("utf-8-sig",errors="replace")
    # Official supplement has leading publisher/title lines. Find real header by both count fields.
    for sep in [",",";","\t"]:
        rows=list(csv.reader(io.StringIO(text),delimiter=sep))
        for i,row in enumerate(rows[:40]):
            cols=[norm(x) for x in row]
            if any("pistillate" in x and "min" in x for x in cols) and any("pistillate" in x and "max" in x for x in cols) and len(cols)>5:
                d=pd.read_csv(io.StringIO(text),sep=sep,skiprows=i,engine="python")
                print("HEL_HEADER",json.dumps({"row":i,"columns":[str(c) for c in d.columns],"rows":len(d)}),flush=True)
                return d
    print("HEL_HEADER_CANDIDATES",json.dumps([r for r in list(csv.reader(io.StringIO(text)))[:8] if len(r)>3][:5]),flush=True)
    raise RuntimeError("cannot identify exact published trait header")
def select_col(d,candidates,role):
    a=[c for c in d.columns if norm(c) in candidates]
    if len(a)!=1:raise RuntimeError("column gate "+role+" "+str(a))
    return a[0]
def helichrysum():
    f=fetch(19231994,HEL)
    code=f["Analysis.R"].decode("utf-8-sig",errors="replace")
    # Only author code and published dictionary, no raw plant records.
    print("HEL_CODE",json.dumps([s.strip() for s in code.splitlines() if re.search(r"no_florets_mean|no_hermaphrodite_mean|no_pistillate_mean|diameter|area <-|area =|sex_system|read.tree|rownames",s,re.I)][:65]),flush=True)
    print("HEL_README",json.dumps(f["READ-ME.txt"].decode("utf-8-sig",errors="replace")[:5700]),flush=True)
    d=parse_hel_table(f["Table S7_Helichrysum species list.csv"])
    def pick(c,r):return select_col(d,set(c),r)
    pm=pick(["nopistillatemin","pistillateflowermin","pistillateflowersmin","pistillatefloretsmin","numberpistillateflowersmin"],"pistillate min")
    px=pick(["nopistillatemax","pistillateflowermax","pistillateflowersmax","pistillatefloretsmax","numberpistillateflowersmax"],"pistillate max")
    hm=pick(["nohermaphroditemin","hermaphroditeflowermin","hermaphroditeflowersmin","bisexualflowersmin","numberbisexualflowersmin"],"bisexual min")
    hx=pick(["nohermaphroditemax","hermaphroditeflowermax","hermaphroditeflowersmax","bisexualflowersmax","numberbisexualflowersmax"],"bisexual max")
    tm=pick(["nofloretsmin","noflowersmin","totalflowersmin","numberflowersmin","totalfloretsmin"],"total min")
    tx=pick(["nofloretsmax","noflowersmax","totalflowersmax","numberflowersmax","totalfloretsmax"],"total max")
    sp=pick(["species","speciesname","taxon","taxonname","helichrysum","name"],"species")
    # Receptacle diameter, never involucral bract or overall capitulum diameter.
    possible=[c for c in d.columns if "receptacle" in norm(c) and ("diam" in norm(c) or "area" in norm(c))]
    if len(possible)==1:
        c=possible[0];x=pd.to_numeric(d[c],errors="coerce")
        if "area" in norm(c):area=x
        else:area=np.pi*(x/2)**2
        area_source=[str(c)]
    else:
        pairs=[("receptaclediametermin","receptaclediametermax"),("receptaclediammin","receptaclediammax"),("receptaclemin","receptaclemax")]
        cand=[]
        for a,b in pairs:
            x=[c for c in d.columns if norm(c)==a];y=[c for c in d.columns if norm(c)==b]
            if len(x)==len(y)==1:cand.append([x[0],y[0]])
        if len(cand)!=1:raise RuntimeError("receptacle geometry definition requires author audit "+str(possible))
        area_source=cand[0];area=np.pi*(d[area_source].apply(pd.to_numeric,errors="coerce").mean(1)/2)**2
    q=pd.DataFrame({"sp":d[sp].map(name),"area":area})
    for k,cols in {"pmin":[pm],"pmax":[px],"B":[hm,hx],"N":[tm,tx]}.items():q[k]=d[cols].apply(pd.to_numeric,errors="coerce").mean(1)
    # As author defines sex from min/max pistillate counts with missing as zero.
    p0=q.pmin.fillna(0);p1=q.pmax.fillna(0)
    q["state"]=np.select([(p0==0)&(p1==0),(p0==0)&(p1>0),(p0>0)&(p1>0)],["H","P","GM"],default="unknown")
    q=q[q.sp.notna()].copy()
    if q.sp.duplicated().any():raise RuntimeError("duplicate source species")
    trees=[]
    for fn in HEL:
        if not fn.endswith(".tre"):continue
        for fmt in ["newick","nexus"]:
            try:
                tr=Phylo.read(io.StringIO(f[fn].decode("utf-8-sig")),fmt)
                tips=tr.get_terminals();depth=tr.depths();lengths=np.array([depth[t] for t in tips])
                taxa=[name(t.name) for t in tips]
                trees.append((fn,tr,taxa,lengths));break
            except Exception:pass
    candidates=[t for t in trees if len(t[2])==195 and None not in t[2] and len(set(t[2]))==195 and t[3].min()>0 and (t[3].max()-t[3].min())/t[3].mean()<.005]
    print("HEL_TREE_QC",json.dumps([{"file":fn,"tips":len(n),"exact_names":sum(x is not None for x in n),"height_range":[float(l.min()),float(l.max())]} for fn,tr,n,l in trees]),flush=True)
    if len(candidates)!=1:
        # Both may represent same 195-tip source with same topology; no silent selection.
        raise RuntimeError("unique 195-tip ultrametric tree gate")
    fn,tr,taxa,depths=candidates[0];height=float(depths.mean());depth=tr.depths()
    q=q[q.sp.isin(taxa)].copy()
    if len(q)<170:raise RuntimeError("tree name join coverage")
    res={"matched_species":len(q),"state_counts":q.state.value_counts().to_dict(),"area_columns":area_source,"tree":fn,"tree_height":height,
         "count_partition_diagnostics":{}}
    good=q[(q.area>0)&(q.B>0)&(q.N>0)&(q.N>=q.B)].copy()
    fem=good[["pmin","pmax"]].mean(1).fillna(0)
    res["count_partition_diagnostics"]={"complete_positive":len(good),"N_equals_B_plus_pistillate":int(np.isclose(good.N,good.B+fem,rtol=1e-6).sum())}
    good["log_area"]=np.log(good.area);good["log_total"]=np.log(good.N);good["log_bisexual"]=np.log(good.B)
    good["log_density"]=good.log_total-good.log_area;good["log_B_density"]=good.log_bisexual-good.log_area
    models={"baseline":[],"area":["log_area"],"area_B":["log_area","log_bisexual"],"area_total":["log_area","log_total"],"B_density":["log_B_density"],"total_density":["log_density"]}
    res["panels"]={}
    for label,include_p in [("primary_exclude_polymorphic",False),("polymorphic_as_GM",True)]:
        z=good[good.state.isin(["H","GM","P"] if include_p else ["H","GM"])].copy()
        if include_p:z.loc[z.state=="P","state"]="GM"
        z["y"]=z.state.eq("GM").astype(int)
        r={"n":len(z),"decomposition":geom_decomp(z,"GM","H",["log_area","log_total","log_density","log_bisexual","log_B_density"]),"phylo_holdout":{}}
        for frac in [.5,.65,.8]:
            groups={}
            def visit(cl):
                if depth[cl]>=height*frac or cl.is_terminal():
                    k=len(groups)
                    for tip in cl.get_terminals():groups[name(tip.name)]=k
                else:
                    for ch in cl.clades:visit(ch)
            visit(tr.root)
            # group IDs must be unique across clades. len(groups) counts tips, which is monotonic.
            z["block"]=z.sp.map(groups)
            if z.block.isna().any():raise RuntimeError("tree blocks incomplete")
            r["phylo_holdout"][str(frac)]={str(a):cv(z,"block",models,a) for a in [.1,1,10]}
        # Disjoint minimal mixed clades: descendants contain both states, no child already mixed.
        lookup=z.set_index("sp").state.to_dict();by=[]
        def descend(cl):
            if cl.is_terminal():
                s=name(cl.name);return [s] if s in lookup else []
            parts=[descend(ch) for ch in cl.clades]
            allsp=[s for p in parts for s in p]
            def mixed(p):return len({lookup[s] for s in p})==2
            if mixed(allsp) and not any(mixed(p) for p in parts):by.append(allsp)
            return allsp
        descend(tr.root)
        aa=[]
        for p in by:
            v=z[z.sp.isin(p)]
            aa.append([float(v[v.state=="GM"][c].mean()-v[v.state=="H"][c].mean()) for c in ["log_area","log_total","log_density","log_bisexual","log_B_density"]])
        x=np.asarray(aa);r["minimal_mixed_clades"]={"clades":len(aa),"species":sum(map(len,by))}
        if len(x):
            rng=np.random.default_rng(101);idx=rng.integers(len(x),size=(9999,len(x)))
            r["minimal_mixed_clades"]["equal_clade_log_difference"]={k:{"mean":float(x[:,i].mean()),"positive_clades":int((x[:,i]>0).sum()),"conditional_clade_bootstrap_95":summary(x[idx,i].mean(1))} for i,k in enumerate(["log_area","log_total","log_density","log_bisexual","log_B_density"])}
        res["panels"][label]=r
    print("HEL_RESULT",json.dumps(res,allow_nan=False),flush=True)
    return res
def main():
    out={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        jobs={k:ex.submit(v) for k,v in {"torices":torices,"helichrysum":helichrysum}.items()}
        for k,f in jobs.items():
            try:out[k]=f.result()
            except Exception as e:
                out[k]={"status":"blocked","error":type(e).__name__+": "+str(e)[:400]}
                print("BLOCKED",k,json.dumps(out[k]),flush=True)
            (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    if all(r.get("status")=="blocked" for r in out.values()):raise RuntimeError("both panels blocked")
if __name__=="__main__":main()
