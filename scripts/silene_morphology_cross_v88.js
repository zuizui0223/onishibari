// v88: other flowers' ovule state versus artificial cross fertility, no raw records saved.
const SOURCE={"repo":"echandle2228/Silene_SexRatio_Mechanisms","ref":"a531a970286a31af254fe9c706d9c964e49af06e","files":[{"path":"Raw_Data/Data/Pollen_Deposition.csv","sha":"481c85b6187096fb988c991abb3f94f0049b9cfa"},{"path":"Raw_Data/Data/Pollen_Deposition_Data_all.csv","sha":"ba1fe45f0a6bfb1159ae364f474f5a332d1750e7"},{"path":"Raw_Data/Data/Pollination_Experiment.csv","sha":"a3548b7c2d57d602fc591a6c7e09e5f4eed51898"},{"path":"Raw_Data/Data/Pollination_Experiment_Seeds.csv","sha":"6d4fb0413743d3fdf08662301ba2a67d958932d0"}]};
function run(raw){
 function csv(s){let a=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){v+='"';i++}else q=false}else v+=c}else if(c==='"')q=true;else if(c===','){r.push(v);v=""}else if(c==='\n'){r.push(v.replace(/\r$/,""));a.push(r);r=[];v=""}else v+=c}if(v||r.length){r.push(v);a.push(r)}if(q)throw Error("CSV quotes");let h=a.shift();return a.filter(x=>x.some(v=>v!=="")).map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]??""])))}
 const [meta,morph,em,seed]=raw.map(r=>csv(r.content));
 const num=x=>x!==undefined&&x!==null&&String(x).trim()!==""&&Number.isFinite(Number(x))?Number(x):null,key=x=>String(x??"").trim().toUpperCase(),mean=a=>a.reduce((s,v)=>s+v,0)/a.length;
 const group=(xs,f)=>{let m=new Map;for(let x of xs){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 const rng=seed=>()=>{seed|=0;seed=seed+0x6D2B79F5|0;let t=Math.imul(seed^seed>>>15,1|seed);t=t+Math.imul(t^t>>>7,61|t)^t;return ((t^t>>>14)>>>0)/4294967296};
 const qt=(a,q)=>{a=a.slice().sort((a,b)=>a-b);let p=(a.length-1)*q,i=Math.floor(p);return a[i]+(a[Math.min(i+1,a.length-1)]-a[i])*(p-i)};
 const valid=x=>["F","H"].includes(x.Sex)&&["East Krummholz","West Knoll"].includes(x.Population);
 const id=x=>[x.Site,x.Population,x.Plot,x["Plant ID"],x.TP,x.Sex].map(key).join("|");
 const date=x=>{let m=String(x??"").trim().match(/^(\d{1,2})\/(\d{1,2})\/(\d{4})$/);if(!m)return null;let z=Date.UTC(+m[3],+m[1]-1,+m[2]);return Number.isFinite(z)?z:null};
 const tube=new Map,metaIndex=group(meta.filter(valid),id);
 for(let m of meta.filter(valid))for(let w of "ABCD")for(let k=1;k<=3;k++){
  let tubeID=key(m["Stig_"+w+k]);if(!tubeID)continue;if(!tube.has(tubeID))tube.set(tubeID,[]);
  tube.get(tubeID).push({plant:id(m),site:m.Population,sex:m.Sex,plot:[m.Site,m.Population,m.Plot].map(key).join("|"),date:date(m["Date_"+w+"_collect"]),note:m[w+k+"_Notes"]??""})
 }
 let flowers=[];
 for(let [k,a] of group(morph,x=>key(x.Tube_Number))){
  const m=tube.get(k);if(a.length!==1||!m||m.length!==1)continue;
  let r=a[0],n=num(r.Ovule_Number_1),l=num(r.Stigma_Length);
  if(n===null||n<0||!Number.isInteger(n)||l===null||l<0||num(r.Stigma_Herbivory)!==0||num(r.Ovule_Herbivory)!==0||/missing|degrad/i.test(r.Ovule_issue)||/herb/i.test(m[0].note))continue;
  flowers.push({...m[0],n,l,strict:!String(r.Ovule_issue??"").trim()&&!String(r.Ovule_Number_2??"").trim()});
 }
 const fg=group(flowers,x=>x.plant);
 const emg=group(em.filter(valid),x=>(x.Population==="East Krummholz"?"EK":"WK")+key(x["Plant ID"]));
 let linked=[],qc={unmatched_experiment:0,ambiguous_hand_cross:0,invalid_outcome:0,missing_morphology:0,date_missing:0};
 for(let [k,a] of group(seed,x=>key(x.ID))){
  let m=emg.get(k);if(!m||m.length!==1){qc.unmatched_experiment++;continue}m=m[0];if((metaIndex.get(id(m))??[]).length!==1){qc.unmatched_experiment++;continue}
  let x=a.filter(r=>key(r.Color)==="G");if(x.length!==1){qc.ambiguous_hand_cross++;continue}x=x[0];
  let f=num(x.Fruit),n=num(x.Seed_number),g=num(x.Germinated),d=num(x.Total_Seeds_end);
  if(![0,1].includes(f)||(f===0&&n!==null&&n!==0)||(f===1&&(n===null||n<0))){qc.invalid_outcome++;continue}
  let vv=f===0||n===0?0:g!==null&&d!==null&&d>0&&g>=0&&g<=d?n*g/d:null;
  let z=fg.get(id(m));if(!z){qc.missing_morphology++;continue}
  let dt=date(m.Date_Applied);if(dt===null)qc.date_missing++;
  linked.push({sex:m.Sex,site:m.Population,plot:z[0].plot,fruit:f,seeds:f===0?0:n,germinable:vv,applied:dt,morph:z});
 }
 function solve(A,b){let n=b.length,a=A.map((r,i)=>[...r,b[i]]);for(let j=0;j<n;j++){let k=j;for(let i=j+1;i<n;i++)if(Math.abs(a[i][j])>Math.abs(a[k][j]))k=i;[a[j],a[k]]=[a[k],a[j]];let t=a[j][j];if(Math.abs(t)<1e-12)throw Error("singular");for(let l=j;l<=n;l++)a[j][l]/=t;for(let i=0;i<n;i++)if(i!==j){let v=a[i][j];for(let l=j;l<=n;l++)a[i][l]-=v*a[j][l]}}return a.map(r=>r[n])}
 function panel(rows,mode,minflowers,sex){
   let d=[];
   for(let r of rows.filter(x=>x.sex===sex)){
    let z=r.morph.filter(x=>(mode!=="strict"||x.strict)&&(mode!=="before"||r.applied!==null&&x.date!==null&&x.date<r.applied));
    if(z.length<minflowers)continue;
    d.push({...r,n:z.length,p:mean(z.map(x=>x.n>0?1:0)),ovules:mean(z.map(x=>x.n)),stigma:mean(z.map(x=>x.l))})
   }
   let result={n:d.length,plots:group(d,r=>r.plot).size,flowers:d.reduce((s,r)=>s+r.n,0),fruit_events:d.reduce((s,r)=>s+r.fruit,0),site_counts:[...group(d,r=>r.site).values()].map(g=>g.length),all_morph_zero:d.filter(r=>r.p===0).length,all_morph_zero_fruited:d.filter(r=>r.p===0&&r.fruit===1).length,mean_cross_fruit:d.length?mean(d.map(r=>r.fruit)):null};
   if(d.length<20||group(d,r=>r.plot).size<10||Math.min(result.fruit_events,d.length-result.fruit_events)<5||result.site_counts.length!==2||Math.min(...result.site_counts)<5)return {...result,status:"coverage_gate"};
   const models={baseline:[],presence:["p"],ovules:["ovules"],stigma:["stigma"],presence_stigma:["p","stigma"]};
   function pred(train,test,features,alpha){
    // Site intercepts (two sites), equal plant weight, training-only standardization.
    let n=train.length,cols=features.map(k=>{let a=train.map(r=>r[k]),m=mean(a),sd=Math.sqrt(mean(a.map(v=>(v-m)**2)))||1;return {k,m,sd}});
    let feat=r=>[1,r.site==="East Krummholz"?1:0,...cols.map(c=>(r[c.k]-c.m)/c.sd)];
    let a=train.map(feat),p=a[0].length,M=Array.from({length:p},()=>Array(p).fill(0)),b=Array(p).fill(0);
    for(let i=0;i<n;i++)for(let j=0;j<p;j++){b[j]+=a[i][j]*train[i].fruit;for(let k=0;k<p;k++)M[j][k]+=a[i][j]*a[i][k]}
    for(let j=2;j<p;j++)M[j][j]+=alpha;
    // A site never held out entirely by plot given coverage gate.
    let beta=solve(M,b);return test.map(r=>Math.max(0,Math.min(1,feat(r).reduce((s,x,i)=>s+x*beta[i],0))))
   }
   const cv=(alpha)=>{let losses=[];for(let g of group(d,r=>r.plot).values()){
    let train=d.filter(r=>r.plot!==g[0].plot),p=Object.fromEntries(Object.entries(models).map(([k,cols])=>[k,pred(train,g,cols,alpha)]));
    for(let i=0;i<g.length;i++){let a=g[i];losses.push({plot:a.plot,site:a.site,loss:Object.fromEntries(Object.keys(models).map(k=>[k,(a.fruit-p[k][i])**2]))})}}
    return losses;
   };
   let a=cv(1),metric=Object.fromEntries(Object.keys(models).map(k=>[k,mean(a.map(r=>r.loss[k]))])),strata=[...group([...group(a,r=>r.plot).values()],g=>g[0].site).values()],r=rng(881);
   let boots=Object.fromEntries(Object.keys(models).slice(1).map(k=>[k,[]]));
   for(let i=0;i<9999;i++){let z=[];for(let g of strata)for(let j=0;j<g.length;j++)z.push(...g[Math.floor(r()*g.length)]);for(let k of Object.keys(boots))boots[k].push(mean(z.map(v=>v.loss.baseline-v.loss[k])))}
   function slope(rows,k,end){let xx=0,xy=0;for(let g of group(rows.filter(r=>r[end]!==null),r=>r.site).values()){let mx=mean(g.map(r=>r[k])),my=mean(g.map(r=>r[end]));for(let r of g){xx+=(r[k]-mx)**2;xy+=(r[k]-mx)*(r[end]-my)}}return xx>0?xy/xx:null}
   let slopes={};
   for(let end of ["fruit","seeds","germinable"]){let point=slope(d,"p",end);let z=[],prng=rng(882),ss=[...group([...group(d,r=>r.plot).values()],g=>g[0].site).values()];
    for(let i=0;i<9999;i++){let x=[];for(let g of ss)for(let j=0;j<g.length;j++)x.push(...g[Math.floor(prng()*g.length)]);let b=slope(x,"p",end);if(Number.isFinite(b))z.push(b)}
    slopes[end]={coefficient_per_unit_presence:point,conditional_plot_bootstrap_95:z.length?[qt(z,.025),qt(z,.975)]:null}
   }
   return {...result,status:"exploratory",Brier:metric,conditional_plot_bootstrap_gain_95:Object.fromEntries(Object.entries(boots).map(([k,v])=>[k,[qt(v,.025),qt(v,.975)]])),alpha_sensitivity:Object.fromEntries([.1,10].map(alpha=>{let a=cv(alpha);return [alpha,Object.fromEntries(Object.keys(models).map(k=>[k,mean(a.map(r=>r.loss[k]))]))]})),site_adjusted_presence_slopes:slopes};
 }
 let panels={};
 for(let sex of ["H","F"])for(let mode of ["all","strict","before"])for(let n of [2,3])panels[`${sex}_${mode}_min${n}`]=panel(linked,mode,n,sex);
 return {source_rows:raw.map((_,i)=>[meta,morph,em,seed][i].length),usable_morphology_rows:flowers.length,linked_plants:linked.length,qc,panels,scope:"2024 same plant, distinct morphometry and cross-treatment flower. All dates descriptive; before subset strictly earlier morphology collection than Date_Applied. Site intercept, fixed ridge penalty, leave entire plot out, Brier loss; conditional bootstrap of OOF losses, not external-site validation. Morphology may not represent the experimental flower; observational predictor, not causal mediation. Germinable seeds projected, not adult recruitment."}
}
(async()=>{const crypto=require("node:crypto");let raws=await Promise.all(SOURCE.files.map(async f=>{let r=await fetch("https://raw.githubusercontent.com/"+SOURCE.repo+"/"+SOURCE.ref+"/"+f.path);if(!r.ok)throw Error("HTTP "+r.status);let b=Buffer.from(await r.arrayBuffer());if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==f.sha)throw Error("hash "+f.path);return {...f,content:b.toString("utf8")}}));console.log(JSON.stringify({source:SOURCE,...run(raws)},null,2))})().catch(e=>{console.error(e);process.exitCode=1});
