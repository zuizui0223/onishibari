// Published-summary reanalysis only; not a new primary-data factorial analysis.
function run(){
 // Original Appendix C, Table C1. Each row: sex, treatment, fruit set control/treatment,
 // seeds per fruit control/treatment, proportion destroyed control/treatment, net seeds control/treatment (mean, SE).
 const raw=[
 ["F","C",.85,.88,10.36,10.87,.38,.45,633.50,166.25,627.75,177.78],
 ["H","C",.82,.82,9.88,9.59,.59,.55,380.62,91.59,364.03,76.26],
 ["F","HP",.90,.90,10.79,11.71,.47,.44,699.15,188.83,726.46,203.50],
 ["H","HP",.81,.84,9.90,11.90,.54,.56,479.53,122.01,565.76,147.37],
 ["F","ER",.81,.82,10.21,9.68,.43,.19,490.38,103.66,660.82,94.18],
 ["H","ER",.81,.86,9.54,10.49,.60,.21,365.62,92.99,905.31,152.15],
 ["F","HP_ER",.83,.91,11.08,12.34,.38,.16,526.47,186.66,1401.08,534.88],
 ["H","HP_ER",.81,.85,7.92,10.98,.50,.16,593.58,182.28,1316.69,267.93]];
 const dat=raw.map(([sex,arm,fruit_c,fruit_t,seeds_fruit_c,seeds_fruit_t,destroy_c,destroy_t,net_c,se_c,net_t,se_t])=>({sex,arm,fruit_c,fruit_t,seeds_fruit_c,seeds_fruit_t,destroy_c,destroy_t,net_c,se_c,net_t,se_t}));
 const arms=["C","HP","ER","HP_ER"].map(arm=>{
  let F=dat.find(r=>r.arm===arm&&r.sex==="F"),H=dat.find(r=>r.arm===arm&&r.sex==="H");
  const log=Math.log((F.net_t/F.net_c)/(H.net_t/H.net_c));
  const component=(c,t)=>Math.log((F[t]/F[c])/(H[t]/H[c]));
  const varR=(rho,r)=> (r.se_c/r.net_c)**2+(r.se_t/r.net_t)**2-2*rho*r.se_c*r.se_t/(r.net_c*r.net_t);
  const approx=[-.5,0,.5,.9,1].map(rho=>{let v=varR(rho,F)+varR(rho,H),se=Math.sqrt(Math.max(0,v));return {rho,se,ci:[Math.exp(log-1.96*se),Math.exp(log+1.96*se)]}});
  return {arm,F_H_control:F.net_c/H.net_c,F_H_treatment:F.net_t/H.net_t,F_t_over_c:F.net_t/F.net_c,H_t_over_c:H.net_t/H.net_c,ratio_of_ratios:Math.exp(log),log_ratio_of_ratios:log,
   component_log_contrasts:{fruit_set:component("fruit_c","fruit_t"),seeds_per_fruit:component("seeds_fruit_c","seeds_fruit_t"),escape:Math.log(((1-F.destroy_t)/(1-F.destroy_c))/((1-H.destroy_t)/(1-H.destroy_c)))},
   approximate_delta_sensitivity:approx};
 });
 const contrast=(name,weights)=>{
  let log=arms.reduce((s,a,i)=>s+weights[i]*a.log_ratio_of_ratios,0);
  return {name,weights,ratio:Math.exp(log),log,approximate_delta_sensitivity:[-.5,0,.5,.9,1].map((rho,j)=>{let se=Math.sqrt(arms.reduce((s,a,i)=>s+weights[i]**2*a.approximate_delta_sensitivity[j].se**2,0));return {rho,ci:[Math.exp(log-1.96*se),Math.exp(log+1.96*se)]}})};
 };
 const factorial=[contrast("egg_removal_without_HP",[-1,0,1,0]),contrast("egg_removal_with_HP",[0,-1,0,1]),contrast("hand_pollination_without_ER",[-1,1,0,0]),contrast("hand_pollination_with_ER",[0,0,-1,1]),contrast("egg_removal_average_log_contrast",[-.5,-.5,.5,.5]),contrast("hand_pollination_average_log_contrast",[-.5,.5,-.5,.5]),contrast("three_way_sex_pollen_predator_interaction",[1,-1,-1,1])];
 const check=arms.every(a=>Math.abs(a.F_H_treatment/a.F_H_control-a.ratio_of_ratios)<1e-12);
 if(!check)throw Error("ratio identity");
 return {source:"Clarke & Brody (2015), Ecology 96:1309-1317, DOI 10.1890/14-1513.1, Ecological Archives E096-117 Appendix C Table C1",source_url:"https://esapubs.org/archive/ecol/E096/117/appendix-C.php",scope:"Published arm x sex means and SE, not individual paired data. Ratio of marginal stalk means, not mean of individual ratios. Delta sensitivity assumes independence of sex/arm estimates and specified equal within-arm control/treatment sampling correlation; unknown covariance, clustering, small-sample bias and SE precision. Not a valid re-test of authors' factorial experiment. Component log contrasts are separate summaries, not an exact decomposition of net seed set.",raw:dat,arms,factorial};
}
console.log(JSON.stringify(run(),null,2));
