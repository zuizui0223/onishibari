// v80 hypothetical seed-bank timing; no inference about natural annual rates.
function run(){
 const rows=[{scarified:false,weeks:0,F:2,H:2},{scarified:false,weeks:6,F:17,H:9},{scarified:false,weeks:12,F:16,H:21},{scarified:true,weeks:0,F:17,H:37},{scarified:true,weeks:6,F:90,H:99},{scarified:true,weeks:12,F:91,H:105}];
 const G=(g,s,k)=>k===Infinity?g/(1-(1-g)*s):g*(1-(s*(1-g))**k)/(1-s*(1-g));
 let checks=0;
 const scenarios=rows.map(r=>{
  const gf=r.F/120,gh=r.H/120;
  for(let s of [0,.25,.5,.75,.9,.95,1])for(let k of [1,2,3,5,10,100]){
   let sum=0,b=1;for(let i=0;i<k;i++){sum+=b*gf;b*=s*(1-gf)}
   if(Math.abs(sum-G(gf,s,k))>1e-12||G(gf,s,k)>1+1e-12||G(gh,s,k)>1+1e-12)throw Error("recurrence");checks++;
  }
  const switchS=A=>{if(A*gf>=gh||A<=1)return null;const d=gh*(1-gf)-A*gf*(1-gh);if(d<=0)return null;const s=(gh-A*gf)/d;return s>=0&&s<=1?s:null};
  return {...r,n_per_sex:120,g_F:gf,g_H:gh,germination_F_H:gf/gh,break_even_initial_seed_ratio:gh/gf,
   switch_survival_A_1_7:switchS(1.7),switch_survival_A_2:switchS(2),
   grid:[0,.25,.5,.75,.9,.95,1].map(s=>({dormant_survival:s,threshold:G(gh,s,Infinity)/G(gf,s,Infinity),F_H_at_A_1_7:1.7*G(gf,s,Infinity)/G(gh,s,Infinity),finite:[1,2,3,5,10].map(k=>({k,F_H:1.7*G(gf,s,k)/G(gh,s,k)}))}))}
 });
 return {source:"Richards et al. 2026, AoB PLANTS, DOI 10.1093/aobpla/plag031, Table 1 (3 populations, 12 boxes x 10 seeds per sex-treatment)",scope:"Counterfactual repeated identical germination opportunities, equal survival while dormant, constant lab fractions used as hypothetical probabilities, not field estimates. A is hypothetical upstream seed ratio; not a synthesis of separate observed cohorts.",checks,scenarios};
}
console.log(JSON.stringify(run(),null,2));
