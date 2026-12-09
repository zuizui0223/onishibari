// v91: additive opportunity value bound for hierarchical sexual specialization; not a population genetic model.
function run(){
 // Opportunity value for a fixed, exogenous gamete market. Sex M/F value 1 +/- b, matched marginal sign probability 1/2.
 // With prob rho a plant has perfectly shared sign, else independent signs per flower.
 // A flower-level strategy has access to flower signals; plant strategy can choose one sex after seeing all signals.
 // Signals flip independently with probability e; explicit cost per flower of modular flexibility c.
 const ns=[1,2,3,4,5,8,10,20,40,80];
 function expectedAbs(n){
  let p=2**(-n),v=0,total=0;
  for(let k=0;k<=n;k++){v+=p*Math.abs(2*k/n-1);total+=p;if(k<n)p*=((n-k)/(k+1))}
  if(Math.abs(total-1)>1e-11)throw Error("binomial mass");return v;
 }
 // Primary perfect-information version. No plant-level plasticity penalty.
 const primary=[];
 for(let n of ns)for(let rho of [0,.25,.5,.75,.9,1])for(let b of [.1,.25,.5,.8]){
  let a=expectedAbs(n),P=1+b*(rho+(1-rho)*a),M=1+b;
  const frontier=b*(1-rho)*(1-a);
  if(Math.abs(M-P-frontier)>1e-12)throw Error("identity");
  primary.push({n,rho,b,W_fixed_sex_ex_ante:1,W_best_single_sex_after_information:P,W_best_flower_specific_no_cost:M,max_modular_cost:frontier});
 }
 // Independently enumerate all 2^n true sign combinations for small n; exact weighted mixture.
 let checks=0;
 for(let n=1;n<=10;n++)for(let rho of [0,.2,.6,1])for(let b of [.2,.5]){
  let val=0,mass=0;
  for(let mask=0;mask<2**n;mask++){let k=0;for(let i=0;i<n;i++)k+=(mask>>i)&1;
   const w=(1-rho)*2**(-n)+(k===0||k===n?rho/2:0);
   val+=w*(1+b*Math.abs(2*k/n-1));mass+=w;
  }
  const theory=1+b*(rho+(1-rho)*expectedAbs(n));
  if(Math.abs(val-theory)>1e-10||Math.abs(mass-1)>1e-10)throw Error("enumeration");
  checks++;
 }
 // Noisy local signal sensitivity uses the perfect-info plant optimum as strong upper bound.
 // At signal error e the module's expected matched advantage is b*(1-2e), regardless of correlation.
 // Difference vs plant ideal = frontier - 2be - c; if positive, module beats even oracle plant.
 let sensitivity=[];
 for(let n of [2,4,10,20])for(let rho of [0,.25,.5,.75,.9])for(let b of [.25,.5])for(let e of [0,.05,.1,.2]){
  let margin=b*(1-rho)*(1-expectedAbs(n))-2*b*e;
  sensitivity.push({n,rho,b,signal_error:e,max_cost_to_beat_oracle_plant:margin,
   interpretation:margin>0?"sufficient_positive_value_margin":"not_established"});
 }
 // Alternative fixed allocation across whole population (sex genotype independent of signs, equal sex contribution weights).
 // A nonresponsive B strategy splits sex effort equally and can have a retention dividend r or interference cost i.
 // Both baseline values are assumptions; no automatic comparison with dioecy.
 const sample=primary.filter(x=>x.b===.5&&[2,10,20].includes(x.n)&&[0,.5,.9,1].includes(x.rho));
 const example=sample.find(x=>x.n===10&&x.rho===0),sync=sample.find(x=>x.n===10&&x.rho===.9);
 const cost=.1,noise=.05;
 return {checks,primary,sensitivity,example:{n10_independent:example,n10_rho_09:sync,
   common_cost:cost,signal_error:noise,independent_margin_vs_oracle:example.max_modular_cost-2*.5*noise-cost,synchronized_margin_vs_oracle:sync.max_modular_cost-2*.5*noise-cost},
  scope:"Fixed exogenous relative reproductive values per equally costly flower; additive independent contribution, no pollen market feedback, gamete inheritance, sex-ratio dynamics, resource pooling or developmental coupling. A plant-level oracle sees all opportunities then chooses one sex for all flowers; it is an upper bound on responsive single-sex expression under this payoff, NOT a genetic dioecious ESS. Flower-specific oracle chooses each flower independently; signal errors modeled only for modular strategy in sensitivity. Costs hypothetical. Equal marginal sex opportunity, variation in within-plant synchronization only. No fitted parameter or empirical estimate."};
}
console.log(JSON.stringify(run(),null,2));
