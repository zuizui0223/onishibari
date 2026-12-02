#!/usr/bin/env python3
"""v78: heteroscedastic errors-in-variables covariance; exploratory calibration.
Site-level log means and delta-method sampling covariance from individual plants.
No raw locations, IDs or observations exported.
"""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import minimize
import sex_transition_matched_v71 as prev
OUT=Path("analysis_results_cirsium_v78"); OUT.mkdir(exist_ok=True)
# z=(log F/H flowers, log F/H viable - log F/H flowers).
T_stage=np.array([[1.,-1.,0.,0.],[-1.,1.,1.,-1.]])
# z=(log F viable, log H viable)
T_sex=np.array([[0.,0.,1.,0.],[0.,0.,0.,1.]])

def rows(raw,mono):
    b,cols,good,monotone=prev.locality_stage(raw)
    d=b.loc[good&(monotone if mono else True)]
    z=[];v=[];zero=0;small=0
    for _,g in d.groupby("_local"):
        f=g.loc[g._sex=="F",cols].to_numpy(float)[:,[0,2]]
        h=g.loc[g._sex=="H",cols].to_numpy(float)[:,[0,2]]
        if min(len(f),len(h))<6:small+=1;continue
        mf=f.mean(0);mh=h.mean(0)
        if min(mf.min(),mh.min())<=0:zero+=1;continue
        # Within morph covariance of log sample means via first-order delta method.
        Vf=np.cov(f,rowvar=False,ddof=1)/len(f)/np.outer(mf,mf)
        Vh=np.cov(h,rowvar=False,ddof=1)/len(h)/np.outer(mh,mh)
        # Sexes sampled separately; zero cross-sex measurement covariance assumed,
        # not zero shared environmental covariance between site means.
        mat=np.zeros((4,4));mat[np.ix_([0,2],[0,2])]=Vf;mat[np.ix_([1,3],[1,3])]=Vh
        z.append(np.log([mf[0],mh[0],mf[1],mh[1]]));v.append(mat)
    return np.array(z),np.array(v),{"zero":zero,"small":small,"rows_used":int(len(d))}

def fit(y,V,direction=0,restricted=False):
    # Covariance guaranteed PSD; log SD boundary approaches zero; rho bounded.
    # Profile GLS mean. ML, not REML. Fixed estimated within-site covariance.
    n=len(y)
    S=np.cov(y,rowvar=False,ddof=1)-V.mean(0)
    init=np.sqrt(np.maximum(np.diag(S),.003))
    lo,hi=(-.999,0.) if direction<0 else (0.,.999)
    if not direction:lo,hi=-.999,.999
    bounds=[(-9,3),(-9,3)]+([] if restricted else [(lo,hi)])
    def unpack(p):
        a,b=np.exp(p[:2]);r=0. if restricted else p[2]
        return np.array([[a*a,r*a*b],[r*a*b,b*b]])
    def obj(p,full=False):
        C=unpack(p)
        W=V+C+np.eye(2)*1e-10
        sign,ld=np.linalg.slogdet(W)
        if (sign<=0).any():return 1e100
        inv=np.linalg.inv(W)
        mu=np.linalg.solve(inv.sum(0),np.einsum("nij,nj->i",inv,y))
        d=y-mu
        nll=.5*(ld.sum()+np.einsum("ni,nij,nj->",d,inv,d))
        return (float(nll),mu,C) if full else float(nll)
    starts=[np.log(init),np.log(np.maximum(np.sqrt(np.diag(np.cov(y,rowvar=False))),.02))]
    if not restricted:
        r0=np.clip(S[0,1]/max(init[0]*init[1],1e-10),lo,hi)
        starts=[np.r_[x,r] for x in starts for r in [0.,r0]]
    best=None
    for x in starts:
        f=minimize(obj,x,method="L-BFGS-B",bounds=bounds,options={"maxiter":180,"ftol":1e-10})
        if f.success and np.isfinite(f.fun) and (best is None or f.fun<best.fun):best=f
    if best is None:raise RuntimeError("no converged likelihood fit")
    nll,mu,C=obj(best.x,True)
    return {"nll":nll,"mu":mu,"cov":C,"params":best.x,
            "boundary_sd":bool(np.min(np.diag(C))<1e-6),
            "boundary_rho":bool(not restricted and abs(best.x[2])>.995)}

def summary(y,V,direction,seed,B):
    raw=np.cov(y,rowvar=False,ddof=1);noise=V.mean(0)
    f0=fit(y,V,restricted=True);f1=fit(y,V,direction=direction)
    if f1["nll"]>f0["nll"]+1e-5:raise RuntimeError("alternative failed nested null")
    obs=max(0.,2*(f0["nll"]-f1["nll"]))
    rng=np.random.default_rng(seed)
    chol=np.linalg.cholesky(V+f0["cov"]+np.eye(2)*1e-10)
    null=[];fail=0
    for _ in range(B):
        yy=f0["mu"]+np.einsum("nij,nj->ni",chol,rng.normal(size=y.shape))
        try:
            a=fit(yy,V,restricted=True);b=fit(yy,V,direction=direction)
            if b["nll"]>a["nll"]+1e-5:raise RuntimeError("non-nested")
            null.append(max(0.,2*(a["nll"]-b["nll"])))
        except RuntimeError:fail+=1
    C=f1["cov"]
    p=(1+sum(t>=obs-1e-8 for t in null))/(1+len(null)) if len(null)>=.95*B else None
    # Exact identity is algebraic; not proof that either variance is identifiable.
    return {"n_sites":len(y),"observed_covariance":raw.tolist(),"mean_delta_sampling_covariance":noise.tolist(),
            "unconstrained_moment_covariance":(raw-noise).tolist(),"moment_eigenvalues":np.linalg.eigvalsh(raw-noise).tolist(),
            "latent_psd_covariance":C.tolist(),"latent_correlation":float(C[0,1]/np.sqrt(C[0,0]*C[1,1])),
            "latent_variance_sum_or_difference":float(C[0,0]+C[1,1]+(2 if direction<0 else -2)*C[0,1]),
            "near_boundary_sd":f1["boundary_sd"],"near_boundary_rho":f1["boundary_rho"],
            "null_lr":obs,"parametric_bootstrap_p_one_sided":p,"successful_bootstraps":len(null),"failed_bootstraps":fail,
            "bootstrap_scope":"Gaussian latent site effects and fixed first-order measurement covariances; conditional calibration, not a design-based test"}

def main():
    # Algebraic sanity check for stage transforms and PSD.
    assert np.allclose(T_stage.sum(0),[0,0,1,-1])
    _,src=prev.fetch_retry("cirsium",prev.cirsium_sources)
    name="ECE3-16-e74093-s001.xlsx"
    if name not in prev.BOOKS:raise RuntimeError("missing hash-pinned workbook")
    out={"source_sha256":prev.EXPECTED[name],"results":{}}
    for species,ts in [("C. heterophyllum","Set 3"),("C. palustre","Set 4")]:
        out["results"][species]={}
        for label,mono in [("all_complete",False),("monotonic",True)]:
            z,v,qc=rows(prev.BOOKS[name][ts],mono)
            if len(z)<8:raise RuntimeError("small site panel")
            # Primary stage compensation and common-mode sex output, both pre-specified.
            d={"qc":qc}
            for target,T,sign in [("stage",T_stage,-1),("sex_common_mode",T_sex,1)]:
                y=z@T.T;V=np.einsum("ai,nij,bj->nab",T,v,T)
                assert np.linalg.eigvalsh(V).min()>-1e-9
                d[target]=summary(y,V,sign,20261202+(1 if sign==1 else 0),199)
                print("RESULT",species,label,target,json.dumps(d[target],allow_nan=False),flush=True)
            out["results"][species][label]=d
            (OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("LIMITATION: Delta method approximate; clonal dependence and within-site nonindependence unverified; 13/16 sites; bootstrap conditional on noisy V. Boundary estimates are weak identification, not zero biological variance.",flush=True)
if __name__=="__main__":main()
