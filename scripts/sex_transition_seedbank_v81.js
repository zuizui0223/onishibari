// v81: deterministic nuclear two-locus adult + maternal-route seed banks; hypothetical model.
function run(){
 const sum=a=>a.reduce((s,v)=>s+v,0), z=n=>Array(n).fill(0);
 const eventual=([g,s])=>g/(1-s*(1-g));
 const delay=([g,s])=>s*(1-g);
 const qeq=A=>A>2?(A-2)/(2*(A-1)):0;
 function resident(p){
  const G=p.routes.map(eventual),he=(1-p.t)*G[1]+p.t*G[2],A=p.A*G[0]/he,t=p.t*G[2]/he,q=qeq(A),h=1-q,T=q*p.A*G[0]+h*he;
  const O=q*p.A*G[0]+h*(1-p.t)*G[1],gstar=2*h*T/O-1;
  const births=[[q*p.A/2,0,0,q*p.A/2,0,0],[0,0,0,h*(1-p.t),0,0],[0,0,0,h*p.t,0,0]];
  const banks=births.map((b,i)=>b.map(v=>v*delay(p.routes[i])/(1-delay(p.routes[i]))));
  return {G,A_eff:A,t_eff:t,q,h,T,gstar,adults:[q,0,0,h,0,0],banks};
 }
 function full(x,B,p,g){
  const W=x[3]+(1+g)*(x[4]+x[5]); if(!(W>0))throw Error("no pollen");
  const pB=(1+g)*(.5*x[4]+x[5])/W, births=Array.from({length:3},()=>z(6));
  for(let i=0;i<6;i++){
   const female=i<3,m=(i%3)/2,seed=x[i]*(female?p.A:i===3?1:0);
   const prob=[(1-m)*(1-pB),m*(1-pB)+(1-m)*pB,m*pB];
   for(let j=0;j<3;j++){
    if(female){births[0][j]+=seed*.5*prob[j];births[0][j+3]+=seed*.5*prob[j]}
    else births[1][j+3]+=seed*(1-p.t)*prob[j];
   }
   if(i===3)births[2][3]+=seed*p.t;
  }
  let R=z(6),Y=B.map((b,i)=>b.map((v,j)=>{let all=v+births[i][j];R[j]+=p.routes[i][0]*all;return delay(p.routes[i])*all}));
  const total=sum(R);return {x:R.map(v=>v/total),B:Y};
 }
 function rare(v,p,r,g){
  // [adult F,H; bank F-origin F,H; H-outcross F,H; H-self F,H]
  const a=v[0],b=v[1],paternal=(1+g)*b/(2*r.h);
  const births=[[(a*p.A/4)+(r.q*p.A/2)*paternal,(a*p.A/4)+(r.q*p.A/2)*paternal],[0,r.h*(1-p.t)*paternal],[0,0]];
  let y=z(8);
  for(let i=0;i<3;i++)for(let j=0;j<2;j++){
   const k=2+2*i+j,all=v[k]+births[i][j];
   y[j]+=p.routes[i][0]*all/r.T;y[k]=delay(p.routes[i])*all;
  }
  return y;
 }
 function radius(p,r,g){
  // At an all-H resident restrict the modifier to H-descendants; do not inject female genotype.
  let v=r.q>0?[1,1,1,1,1,1,1,1]:[0,1,0,0,0,1,0,1], a=0;
  v=v.map(x=>x/sum(v));
  for(let i=0;i<2500;i++){const y=rare(v,p,r,g);a=sum(y);if(!(a>0))return 0;v=y.map(x=>x/a)}
  const y=rare(v,p,r,g);if(Math.max(...y.map((x,i)=>Math.abs(x-a*v[i])))>1e-8)throw Error("power iteration not converged");
  return a;
 }
 const testcases=[];
 for(const A of [1.3,2.3,3,5])for(const t of [0,.3,.6])for(const routes of [
  [[.6,0],[.6,0],[.6,0]],[[.2,.8],[.6,.8],[.1,.8]],[[17/120,.9],[37/120,.9],[.05,.7]],[[.6,.3],[.2,.85],[.4,.95]]])
   testcases.push({A,t,routes});
 let checks=0,deriv=0,interior=0;
 for(const p of testcases){
  const r=resident(p),a=full(r.adults,r.banks,p,0);
  if(Math.max(...a.x.map((v,i)=>Math.abs(v-r.adults[i])))>1e-11||a.B.some((b,i)=>b.some((v,j)=>Math.abs(v-r.banks[i][j])>1e-10)))throw Error("resident equilibrium");
  if(r.q>0)interior++;
  const g=r.gstar,l=radius(p,r,g);
  if(Math.abs(l-1)>1e-8||!(radius(p,r,.9*(1+g)-1)<1&&radius(p,r,1.1*(1+g)-1)>1))throw Error("invasion threshold");
  checks++;
  // First-order finite-difference check against exact two-locus bank recurrence.
  if(r.q>0){
   const e=1e-8,v=[.4,.6,.2,.3,.05,.12,.04,.2],x=r.adults.slice(),B=r.banks.map(b=>b.slice());
   x[0]-=e*v[0];x[1]+=e*v[0];x[3]-=e*v[1];x[4]+=e*v[1];
   // Add small rare banks (not replacing resident bank where zero).
   for(let i=0;i<3;i++){B[i][1]+=e*v[2+2*i];B[i][4]+=e*v[3+2*i]}
   const y=full(x,B,p,g+.2),u=[y.x[1]/e,y.x[4]/e,...y.B.flatMap(b=>[b[1]/e,b[4]/e])],expect=rare(v,p,r,g+.2);
   if(Math.max(...u.map((x,i)=>Math.abs(x-expect[i])))>1e-6)throw Error("rare derivative");
   deriv++;
  }
 }
 function describe(p,extra=.15){
  const r=resident(p),mult=radius(p,r,r.gstar+extra);
  return {parameters:p,effective_A:r.A_eff,effective_self_fraction:r.t_eff,female_equilibrium:r.q,pistil_loss_paternity_threshold:r.gstar,
    lambda_at_threshold_plus_15pp:mult,log_growth:Math.log(mult),doubling_opportunities:mult>1?Math.log(2)/Math.log(mult):null};
 }
 const gf=17/120,gh=37/120;
 const compare=[0,.25,.5,.75,.9,.95,1].map(s=>describe({A:3,t:.3,routes:[[gf,s],[gh,s],[gh,s]]}));
 const sameG=.75, sFor=g=>(1-g/sameG)/(1-g);
 const noBank=describe({A:3,t:.3,routes:[[sameG,0],[sameG,0],[sameG,0]]});
 const longBank=describe({A:3,t:.3,routes:[[gf,sFor(gf)],[gh,sFor(gh)],[gh,sFor(gh)]]});
 if(Math.abs(noBank.female_equilibrium-longBank.female_equilibrium)>1e-12||Math.abs(noBank.pistil_loss_paternity_threshold-longBank.pistil_loss_paternity_threshold)>1e-12)throw Error("matched ultimate success");
 const sCrit=(2*gh-3*gf)/(2*gh*(1-gf)-3*gf*(1-gh));
 const at=resident({A:3,t:.3,routes:[[gf,sCrit],[gh,sCrit],[gh,sCrit]]});
 if(Math.abs(at.A_eff-2)>1e-12)throw Error("female invasion threshold");
 // Additional sensitivity: selfed seeds have different dormancy survival, not observed Silene offspring genotypes.
 const routeSelf=[.03,.1,.3,.6].map(g=>describe({A:3,t:.5,routes:[[gf,.9],[gh,.9],[g,.9]]}));
 return {checks,interior_cases:interior,finite_difference_checks:deriv,assumptions:"annual reproductive adults with density-regulated recruitment into fixed adult census; maternal dominant nuclear male sterility, independent dominant autosomal pistil-loss modifier, random outcrossing, fixed seed-stage self fraction, three route-specific constant germination and dormant survival; no adult overlap, CMS, seed aging, variable environment or realized natural field fit",table_anchor:"Richards et al. 2026, 10.1093/aobpla/plag031, Table 1; scarified, no chilling: 17/120 F vs 37/120 H. A=3 and t=.3 are hypothetical; species likely cytonuclear, not fitted by nuclear model.",female_invasion_survival_boundary_A3:sCrit,common_survival_scenarios:compare,equal_eventual_recruitment:{noBank,longBank},self_route_sensitivity:routeSelf};
}
console.log(JSON.stringify(run(),null,2));
