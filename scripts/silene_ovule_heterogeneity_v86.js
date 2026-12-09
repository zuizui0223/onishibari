// v86: individual vs flower variation of recorded ovules, not genetic sterility inference.
const SOURCE={"repo":"echandle2228/Silene_SexRatio_Mechanisms","ref":"a531a970286a31af254fe9c706d9c964e49af06e","files":[{"path":"Raw_Data/Data/Pollen_Deposition.csv","sha":"481c85b6187096fb988c991abb3f94f0049b9cfa"},{"path":"Raw_Data/Data/Pollen_Deposition_Data_all.csv","sha":"ba1fe45f0a6bfb1159ae364f474f5a332d1750e7"},{"path":"Raw_Data/Data/Ovule_Count_2025.csv","sha":"775dfd26c45ccb4ab9a6923a9ecaa33e414b539f"},{"path":"Raw_Data/Data/Ovule_Count_2025_meta.csv","sha":"010ef5d56c9b9322e4a5d86b27109c85fc428cc1"}]};
function run(raw){
 function csv(s){let a=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){v+='"';i++}else q=false}else v+=c}else if(c==='"')q=true;else if(c===','){r.push(v);v=""}else if(c==='\n'){r.push(v.replace(/\r$/,""));a.push(r);r=[];v=""}else v+=c}if(v||r.length){r.push(v);a.push(r)}if(q)throw Error("CSV quotes");let h=a.shift();return a.filter(x=>x.some(v=>v!=="")).map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]??""])))}
 const [m24,d24,d25,m25]=raw.map(r=>csv(r.content));
 const num=x=>x!==null&&x!==undefined&&String(x).trim()!==""&&Number.isFinite(Number(x))?Number(x):null,key=x=>String(x??"").trim().toUpperCase(),mean=x=>x.reduce((a,b)=>a+b,0)/x.length;
 const group=(xs,f)=>{let m=new Map;for(let x of xs){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 const rng=seed=>()=>{seed|=0;seed=seed+0x6D2B79F5|0;let t=Math.imul(seed^seed>>>15,1|seed);t=t+Math.imul(t^t>>>7,61|t)^t;return ((t^t>>>14)>>>0)/4294967296};
 const qt=(a,q)=>{a=a.slice().sort((a,b)=>a-b);let j=(a.length-1)*q,i=Math.floor(j);return a[i]+(a[Math.min(i+1,a.length-1)]-a[i])*(j-i)};
 const id24=r=>[r.Site,r.Population,r.Plot,r["Plant ID"]].map(key).join("|");
 let tube=new Map;
 for(let r of m24.filter(x=>["F","H"].includes(x.Sex)))for(let w of "ABCD")for(let j=1;j<=3;j++){
  let t=key(r["Stig_"+w+j]);if(!t)continue;if(!tube.has(t))tube.set(t,[]);
  tube.get(t).push({year:2024,site:r.Population,plant:id24(r),sex:r.Sex,week:w,fieldnote:r[w+j+"_Notes"]??""})
 }
 let meta25=group(m25.filter(x=>["F","H"].includes(x.Sex)),r=>key(r["Plant.ID"])+"|"+r.Sex);
 let qc={y24:{source_rows:d24.length,unmatched_or_ambiguous:0,duplicate_count_rows:0,damaged_or_missing:0},y25:{source_rows:d25.length,unmatched_or_ambiguous:0,duplicate_count_rows:0,damaged_or_missing:0}};
 let rows=[];
 for(let [k,a] of group(d24,r=>key(r.Tube_Number))){
  if(a.length!==1){qc.y24.duplicate_count_rows+=a.length;continue}let m=tube.get(k);if(!m||m.length!==1){qc.y24.unmatched_or_ambiguous+=a.length;continue}
  let r=a[0],n=num(r.Ovule_Number_1),l=num(r.Stigma_Length);if(n===null||n<0||!Number.isInteger(n)||num(r.Stigma_Herbivory)!==0||num(r.Ovule_Herbivory)!==0||/missing|degrad/i.test(r.Ovule_issue)||/herb/i.test(m[0].fieldnote)){qc.y24.damaged_or_missing++;continue}
  rows.push({...m[0],n,l,strict:!String(r.Ovule_issue??"").trim()&&!String(r.Ovule_Number_2??"").trim(),flag:String(r.Ovule_issue??"").trim()});
 }
 for(let [k,a] of group(d25,r=>key(r.ID))){
  if(a.length!==1){qc.y25.duplicate_count_rows+=a.length;continue}
  let r=a[0],m=meta25.get(key(r["Plant.ID"])+"|"+r.Sex);if(!m||m.length!==1){qc.y25.unmatched_or_ambiguous++;continue}
  let n=num(r.Ovule_Number_1),l=num(r.Stigma_Length);
  if(n===null||n<0||!Number.isInteger(n)||num(r.Stigma_Herbivory)!==0||num(r.Seeds)!==0||num(r.Duplicates)!==0||/missing|degrad/i.test(r.Notes)){qc.y25.damaged_or_missing++;continue}
  rows.push({year:2025,site:m[0].Population,plant:[m[0].Population,r["Plant.ID"]].map(key).join("|"),sex:r.Sex,week:null,n,l,strict:!String(r.Notes??"").trim(),flag:String(r.Notes??"").trim()});
 }
 function sumPanel(d){
  let plants=[...group(d,r=>r.plant).values()];
  const n=plants.length,stats=plants.map(g=>({n:g.length,k:g.filter(x=>x.n>0).length}));
  return {flowers:d.length,plants:n,ovule_present_flower_weighted:d.filter(r=>r.n>0).length/d.length,
  ovule_present_plant_weighted:mean(stats.map(r=>r.k/r.n)),mean_ovules_per_flower:mean(d.map(r=>r.n)),mean_ovules_given_positive:mean(d.filter(r=>r.n>0).map(r=>r.n)),
  plants_all_zero:stats.filter(r=>r.k===0).length,plants_all_positive:stats.filter(r=>r.k===r.n).length,plants_mixed:stats.filter(r=>r.k>0&&r.k<r.n).length,
  plants_ge3:stats.filter(r=>r.n>=3).length,plants_ge3_all_zero:stats.filter(r=>r.n>=3&&r.k===0).length,plants_ge3_all_positive:stats.filter(r=>r.n>=3&&r.k===r.n).length,plants_ge3_mixed:stats.filter(r=>r.n>=3&&r.k>0&&r.k<r.n).length};
 }
 function permutation(d,seed){
  // Conditional permutation within site and week; preserves sex by panel definition, site/week totals and plant sampling effort.
  const sites=[...group(d,r=>r.site+"|"+(r.week??"")).values()].map(a=>({rows:a,ys:a.map(r=>r.n>0?1:0)}));
  const pp=[...group(d,r=>r.plant).values()],keys=new Map(pp.map((g,i)=>[g[0].plant,i]));
  const n=pp.map(g=>g.length),use=n.map((v,i)=>v>=3?i:-1).filter(i=>i>=0);
  const ks=new Array(n.length).fill(0);for(let r of d)ks[keys.get(r.plant)]+=r.n>0?1:0;
  const stats=k=>[use.filter(i=>k[i]===0).length,use.filter(i=>k[i]===n[i]).length,use.filter(i=>k[i]>0&&k[i]<n[i]).length,use.length?mean(use.map(i=>(k[i]/n[i])**2)):0];
  const obs=stats(ks),nulls=Array.from({length:4},()=>[]),rand=rng(seed);
  for(let b=0;b<9999;b++){
   let k=new Array(n.length).fill(0);
   for(let s of sites){let y=s.ys.slice();for(let i=y.length-1;i>0;i--){let j=Math.floor(rand()*(i+1));[y[i],y[j]]=[y[j],y[i]]}for(let i=0;i<y.length;i++)k[keys.get(s.rows[i].plant)]+=y[i]}
   let v=stats(k);for(let i=0;i<4;i++)nulls[i].push(v[i])
  }
  return {n_plants_ge3:use.length,observed:{all_zero:obs[0],all_positive:obs[1],mixed:obs[2],mean_squared_proportion:obs[3]},
  null:Object.fromEntries(["all_zero","all_positive","mixed","mean_squared_proportion"].map((k,i)=>[k,{mean:mean(nulls[i]),interval:[qt(nulls[i],.025),qt(nulls[i],.975)],p_upper:(1+nulls[i].filter(x=>x>=obs[i]-1e-12).length)/10000,p_lower:(1+nulls[i].filter(x=>x<=obs[i]+1e-12).length)/10000}])),
  scope:"within observed site/week permute ovule presence, conditional on number of sampled flowers per plant; nonindependent flowers and shared developmental conditions may produce clustering, not proof of fixed genetic sterility"};
 }
 function crossweek(d){
  // One observation per H plant with >=2 distinct weeks. First vs last sampled weeks; site-weighted correlations and predictions.
  let a=[];
  for(let g of group(d,r=>r.plant).values()){let weeks=[...group(g,r=>r.week).entries()].sort((a,b)=>a[0].localeCompare(b[0]));if(weeks.length<2)continue;
    let pre=weeks[0][1],post=weeks[weeks.length-1][1];a.push({site:g[0].site,first_k:pre.filter(r=>r.n>0).length,first_n:pre.length,last_k:post.filter(r=>r.n>0).length,last_n:post.length,first_week:weeks[0][0],last_week:weeks[weeks.length-1][0]})}
  let groups=group(a,r=>r.site),records=[];
  for(let r of a){let train=groups.get(r.site).filter(x=>x!==r),x=train.reduce((s,v)=>s+v.last_k,0),n=train.reduce((s,v)=>s+v.last_n,0),base=(x+.5)/(n+1),p=(r.first_k+3*base)/(r.first_n+3),y=r.last_k/r.last_n,loss=t=>-y*Math.log(t)-(1-y)*Math.log1p(-t);
   records.push({site:r.site,base,p,y,gain:loss(base)-loss(p),first:r.first_k/r.first_n})}
  let strata=[...group(records,r=>r.site).values()],rr=rng(861),bs=[];
  for(let b=0;b<9999;b++){let z=[];for(let s of strata)for(let i=0;i<s.length;i++)z.push(s[Math.floor(rr()*s.length)]);bs.push(mean(z.map(r=>r.gain)))}
  return {plants:a.length,first_week_all_zero:a.filter(r=>r.first_k===0).length,first_week_all_zero_last_positive:a.filter(r=>r.first_k===0&&r.last_k>0).length,first_week_all_positive_last_zero:a.filter(r=>r.first_k===r.first_n&&r.last_k===0).length,
  mean_log_loss_gain_from_first_week:mean(records.map(r=>r.gain)),conditional_plant_bootstrap_95:[qt(bs,.025),qt(bs,.975)],
  scope:"first/last sampled weeks in 2024 only; prior from other plants' last observations at same site, fixed shrinkage strength 3; not a prospective or external-year validation; week/phenology and sample size confounding possible"};
 }
 function solve(A,b){let n=b.length,a=A.map((r,i)=>[...r,b[i]]);for(let j=0;j<n;j++){let k=j;for(let i=j+1;i<n;i++)if(Math.abs(a[i][j])>Math.abs(a[k][j]))k=i;[a[j],a[k]]=[a[k],a[j]];let t=a[j][j];if(Math.abs(t)<1e-12)throw Error("singular");for(let l=j;l<=n;l++)a[j][l]/=t;for(let i=0;i<n;i++)if(i!==j){let v=a[i][j];for(let l=j;l<=n;l++)a[i][l]-=v*a[j][l]}}return a.map(r=>r[n])}
 function morphology(d,seed){
  // Separate between-plant and within-plant association. For within: plant FE via demeaning, equal plant weights.
  let gs=[...group(d.filter(r=>r.l!==null&&r.l>=0),r=>r.plant).values()].filter(g=>g.length>=2);
  const info=gs.map(g=>{let l=mean(g.map(r=>r.l)),y=mean(g.map(r=>r.n>0?1:0));return {site:g[0].site,l,y,n:g.length,xx:mean(g.map(r=>(r.l-l)**2)),xy:mean(g.map(r=>(r.l-l)*((r.n>0?1:0)-y)))}});
  function fit(a){let xx=a.reduce((s,r)=>s+r.xx,0),xy=a.reduce((s,r)=>s+r.xy,0);let bt=0,bb=0;
    for(let g of group(a,r=>r.site).values()){let l=mean(g.map(r=>r.l)),y=mean(g.map(r=>r.y));for(let r of g){bt+=(r.l-l)**2;bb+=(r.l-l)*(r.y-y)}}
    return [xx>0?xy/xx:null,bt>0?bb/bt:null]}
  let p=fit(info),strata=[...group(info,r=>r.site).values()],rand=rng(seed),bs=[[],[]];for(let b=0;b<9999;b++){let z=[];for(let s of strata)for(let i=0;i<s.length;i++)z.push(s[Math.floor(rand()*s.length)]);fit(z).forEach((x,i)=>{if(x!==null&&Number.isFinite(x))bs[i].push(x)})}
  return {plants:info.length,flowers:info.reduce((s,r)=>s+r.n,0),plants_with_stigma_variation:info.filter(r=>r.xx>0).length,within_plant_ovule_presence_RD_per_mm:p[0],between_plant_site_adjusted_RD_per_mm:p[1],conditional_plant_bootstrap_95:bs.map(x=>x.length?[qt(x,.025),qt(x,.975)]:null),
  scope:"descriptive linear probability association with measured stigma length, within and between plants; no causal inference or prediction from pollen output, no size measures in this test"};
 }
 let panels={};
 for(let year of [2024,2025])for(let filter of ["intact","strict_unflagged"]){
  let a=rows.filter(r=>r.year===year&&(filter==="intact"||r.strict));let F=a.filter(r=>r.sex==="F"),H=a.filter(r=>r.sex==="H");
  if(!F.length||!H.length)throw Error("empty panel");let x={F:sumPanel(F),H:sumPanel(H),H_presence_permutation:permutation(H,862+year),H_stigma_association:morphology(H,863+year)};
  if(year===2024)x.H_crossweek=crossweek(H);
  panels[year+"_"+filter]=x;
 }
 return {source_rows:[m24.length,d24.length,d25.length,m25.length],qc,panels,scope:"2024 and 2025 independent plant samples, not linked genets. One species and study. Ovule count zero is a measured structural/developmental proxy, not proof of permanent female sterility or pollen fertility. Exclude missing/degraded records, inspect stricter all-unflagged subset; note filters may select against real biological abortion. 2024 site-week and 2025 site conditional permutation."}
}
(async()=>{const crypto=require("node:crypto");let raws=await Promise.all(SOURCE.files.map(async f=>{let r=await fetch("https://raw.githubusercontent.com/"+SOURCE.repo+"/"+SOURCE.ref+"/"+f.path);if(!r.ok)throw Error("HTTP "+r.status);let b=Buffer.from(await r.arrayBuffer());if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==f.sha)throw Error("hash "+f.path);return {...f,content:b.toString("utf8")}}));console.log(JSON.stringify({source:SOURCE,...run(raws)},null,2))})().catch(e=>{console.error(e);process.exitCode=1});
