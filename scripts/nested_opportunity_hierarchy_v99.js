// v99: nested opportunity payoff bounds, not a genetic model.
function run(){
 const sum=a=>a.reduce((s,v)=>s+v,0),mean=x=>sum(x)/x.length;
 function binomial(n){let p=2**(-n),a=[];for(let k=0;k<=n;k++){a.push(p);if(k<n)p*=(n-k)/(k+1)}return a}
 function mixture(n,r){return binomial(n).map((p,k)=>(1-r)*p+((k===0||k===n)?r/2:0))}
 function convolution(a,b){let y=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)y[i+j]+=a[i]*b[j];return y}
 const absmean=p=>sum(p.map((v,k)=>v*Math.abs(2*k/(p.length-1)-1)));
 function value(nhead,m,rB,rW,b){
  if(!(rB>=0&&rB<=rW&&rW<=1))throw Error("correlation order");
  const h=rB===1?0:(rW-rB)/(1-rB),head=mixture(m,h);
  let k=[1];for(let i=0;i<nhead;i++)k=convolution(k,head);
  let nt=nhead*m,plant=k.map((p,i)=>(1-rB)*p+((i===0||i===nt)?rB/2:0));
  const AP=absmean(plant),AH=absmean(mixture(m,rW)),W=[1+b*AP,1+b*AH,1+b];
  if(Math.abs(sum(plant)-1)>1e-10||W[0]>W[1]+1e-12||W[1]>W[2]+1e-12)throw Error("mass/ordering");
  const moments=sum(plant.map((p,i)=>p*(2*i-nt)**2)),rbar=nt===1?0:(rB*(nt-m)+rW*(m-1))/(nt-1);
  if(Math.abs(moments-nt*(1+(nt-1)*rbar))>1e-8)throw Error("pairwise moment");
  return {nhead,m,rB,rW,rbar,b,W_plant:W[0],W_head:W[1],W_flower:W[2],head_gain:W[1]-W[0],flower_extra_gain:W[2]-W[1],flower_total_gain:W[2]-W[0]};
 }
 function exact(nhead,m,rB,rW,b){
  let n=nhead*m,h=rB===1?0:(rW-rB)/(1-rB),ans=[0,0,0],mass=0;
  for(let mask=0;mask<2**n;mask++){
   let counts=Array(nhead).fill(0);for(let i=0;i<n;i++)counts[Math.floor(i/m)]+=(mask>>i)&1;
   let k=sum(counts),p=(1-rB)*counts.reduce((s,x)=>s*((1-h)*2**(-m)+((x===0||x===m)?h/2:0)),1)+((k===0||k===n)?rB/2:0);
   const v=[1+b*Math.abs(2*k/n-1),1+b*mean(counts.map(x=>Math.abs(2*x/m-1))),1+b];
   mass+=p;for(let j=0;j<3;j++)ans[j]+=p*v[j];
  }
  if(Math.abs(mass-1)>1e-9)throw Error("enumeration mass");return ans;
 }
 let checked=0;
 for(let nh of [1,2,3])for(let m of [1,2,3])for(let rb of [0,.2,.6,1])for(let rw of [rb,(1+rb)/2,1]){
  let t=value(nh,m,rb,rw,.5),v=exact(nh,m,rb,rw,.5);if(v.some((x,i)=>Math.abs(x-[t.W_plant,t.W_head,t.W_flower][i])>1e-9))throw Error("enum");checked++;
 }
 const nhead=4,m=5,b=.5,rbar=.2,nt=nhead*m,cases=[value(nhead,m,.2,.2,b),value(nhead,m,0,.95,b)];
 if(Math.abs(cases[0].rbar-cases[1].rbar)>1e-12)throw Error("matched correlations");
 function net(x,cH,cF){let y=[x.W_plant,x.W_head-cH,x.W_flower-cH-cF],best=Math.max(...y);return {cost_head:cH,extra_cost_flower:cF,net:{plant:y[0],head:y[1],flower:y[2]},maximizers:["plant","head","flower"].filter((_,i)=>Math.abs(y[i]-best)<1e-12)}}
 const sweep=[];for(let i=0;i<=20;i++){let rb=rbar*i/20,rw=(rbar*(nt-1)-rb*(nt-m))/(m-1);if(rw<rb-1e-12||rw>1)continue;let a=value(nhead,m,rb,rw,b);sweep.push({...a,...net(a,.05,.1)})}
 const costgrid=[];for(let cH of [0,.02,.05,.1,.15,.2])for(let cF of [0,.025,.05,.075,.1,.15,.2])costgrid.push({cH,cF,A:net(cases[0],cH,cF).maximizers,B:net(cases[1],cH,cF).maximizers});
 return {checks:checked,example:{A:{...cases[0],...net(cases[0],.05,.1)},B:{...cases[1],...net(cases[1],.05,.1)}},sweep,costgrid,scope:"Nested binary opportunity signs, fixed marginal reproductive values 1±b; perfect-information choice at plant, head, or flower scale; equal floral costs apart from hypothetical flexibility costs cH and cF; all flowers single-sex choices, no bisexual allocation, no frequency dependence or inheritance, no actual sex-system ESS, no empirically estimated correlation."}
}
console.log(JSON.stringify(run(),null,2));
