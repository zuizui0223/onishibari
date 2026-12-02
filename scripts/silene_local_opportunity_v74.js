// Independent reanalysis of Chandler & DeMarche 2026, DOI 10.1002/ajb2.70282.
// Pinned public source; fetch only four original CSVs; do not save raw data or IDs.
const SOURCE={
  "repo": "echandle2228/Silene_SexRatio_Mechanisms",
  "ref": "a531a970286a31af254fe9c706d9c964e49af06e",
  "files": [
    {
      "path": "Raw_Data/Data/Pollen_Deposition.csv",
      "sha": "481c85b6187096fb988c991abb3f94f0049b9cfa"
    },
    {
      "path": "Raw_Data/Data/Pollen_Deposition_Data_all.csv",
      "sha": "ba1fe45f0a6bfb1159ae364f474f5a332d1750e7"
    },
    {
      "path": "Raw_Data/Data/Pollination_Experiment.csv",
      "sha": "a3548b7c2d57d602fc591a6c7e09e5f4eed51898"
    },
    {
      "path": "Raw_Data/Data/Pollination_Experiment_Seeds.csv",
      "sha": "6d4fb0413743d3fdf08662301ba2a67d958932d0"
    }
  ]
};
function run(raw){
 function csv(s){let rows=[],row=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){v+='"';i++}else q=false}else v+=c}else if(c==='"')q=true;else if(c===','){row.push(v);v=""}else if(c==='\n'){row.push(v.replace(/\r$/,""));rows.push(row);row=[];v=""}else v+=c;}if(v||row.length){row.push(v);rows.push(row)}if(q)throw Error("unclosed CSV quote");let hdr=rows.shift();return rows.filter(r=>r.some(x=>x!=="")).map(r=>Object.fromEntries(hdr.map((k,i)=>[k,r[i]??""])))}
 const [meta,dep,exmeta,ex]=raw.map(r=>csv(r.content));
 const num=x=>x!==undefined&&x!==null&&String(x).trim()!==""&&Number.isFinite(Number(x))?Number(x):null;
 const key=x=>String(x??"").trim().toUpperCase();
 const group=(xs,fn)=>{let m=new Map;for(let x of xs){let k=fn(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 const mean=x=>x.reduce((a,b)=>a+b,0)/x.length;
 const rng=seed=>()=>{seed|=0;seed=seed+0x6D2B79F5|0;let t=Math.imul(seed^seed>>>15,1|seed);t=t+Math.imul(t^t>>>7,61|t)^t;return ((t^t>>>14)>>>0)/4294967296};
 const quant=(a,q)=>{let b=a.slice().sort((a,b)=>a-b),j=(b.length-1)*q,i=Math.floor(j);return b[i]+(b[Math.min(i+1,b.length-1)]-b[i])*(j-i)};
 const pop=x=>x.Population==="East Krummholz"?1:x.Population==="West Knoll"?0:null;
 const sex=x=>x.Sex==="F"?1:x.Sex==="H"?0:null;
 const id=x=>[x.Site,x.Population,x.Plot,x["Plant ID"]].map(key).join("|");
 const neighbors=(x,w)=>{let h=num(x["SR_Herm_"+w]),f=num(x["SR_Fem_"+w]);if(h===null||f===null||sex(x)===null)return null;h-=sex(x)===0?1:0;f-=sex(x)===1?1:0;return h>=0&&f>=0?{h,f}:null};
 let tubes=new Map;
 for(let m of meta){if(pop(m)===null||sex(m)===null)continue;for(let w of "ABCD"){let n=neighbors(m,w);for(let k=1;k<=3;k++){let tube=key(m["Stig_"+w+k]);if(!tube)continue;let v={plant:id(m),plot:[m.Site,m.Population,m.Plot].map(key).join("|"),pop:pop(m),sex:sex(m),week:w,n};if(!tubes.has(tube))tubes.set(tube,[]);tubes.get(tube).push(v)}}}
 let depgroups=group(dep,x=>key(x.Tube_Number)),d=[],drop={nonunique_tube:0,missing_join_or_counts:0,invalid_or_damaged:0};
 for(let [tube,rr] of depgroups){let m=tubes.get(tube);if(rr.length!==1||(m&&m.length!==1)){drop.nonunique_tube+=rr.length;continue}if(!m||!m[0].n){drop.missing_join_or_counts+=rr.length;continue}let x=rr[0],length=num(x.Stigma_Length),pollen=num(x.Pollen_Number_1);
  // Explicit zero stigma herbivory only. No zeroing missing measurements.
  if(num(x.Stigma_Herbivory)!==0||length===null||length<=0||pollen===null||pollen<0){drop.invalid_or_damaged++;continue}
  let r=m[0];d.push({...r,...r.n,length,y:pollen>0?1:0,pollen});}
 const groups=group(d,x=>x.plant);
 const groupPlot=group(d,x=>x.plot);
 // Logistic ridge, Newton step, each plant equally weighted; standardization and all fitting within training.
 function solve(A,b){let n=b.length,a=A.map((r,i)=>[...r,b[i]]);for(let j=0;j<n;j++){let k=j;for(let i=j+1;i<n;i++)if(Math.abs(a[i][j])>Math.abs(a[k][j]))k=i;[a[j],a[k]]=[a[k],a[j]];let t=a[j][j];if(Math.abs(t)<1e-12)throw Error("singular");for(let l=j;l<=n;l++)a[j][l]/=t;for(let i=0;i<n;i++)if(i!==j){let v=a[i][j];for(let l=j;l<=n;l++)a[i][l]-=v*a[j][l]}}return a.map(r=>r[n])}
 const sigmoid=x=>1/(1+Math.exp(-Math.max(-35,Math.min(35,x))));
 function feat(r,mode){let B=[r.sex,r.pop,r.sex*r.pop,r.week==="B"?1:0,r.week==="C"?1:0,r.week==="D"?1:0,r.length,r.length*r.sex];
   let p=r.h+r.f>0?r.h/(r.h+r.f):0,empty=r.h+r.f===0?1:0;
   if(mode==="ratio")B.push(p,p*r.sex,empty);
   if(mode==="ratio_density")B.push(p,p*r.sex,empty,Math.log1p(r.h+r.f),Math.log1p(r.h+r.f)*r.sex);
   if(mode==="counts")B.push(Math.log1p(r.h),Math.log1p(r.f),Math.log1p(r.h)*r.sex,Math.log1p(r.f)*r.sex);
   return B;
 }
 function fit(train,test,mode,alpha){let weights=train.map(r=>1/group(train,x=>x.plant).get(r.plant).length); // small, exact
   let a=train.map(r=>feat(r,mode)),b=test.map(r=>feat(r,mode)),p=a[0].length,W=weights.reduce((x,y)=>x+y,0),mu=Array(p).fill(0),sd=Array(p).fill(0);
   a.forEach((r,i)=>r.forEach((v,j)=>mu[j]+=v*weights[i]/W));
   a.forEach((r,i)=>r.forEach((v,j)=>sd[j]+=(v-mu[j])**2*weights[i]/W));sd=sd.map(x=>Math.sqrt(x)||1);
   const std=r=>[1,...r.map((v,j)=>(v-mu[j])/sd[j])];a=a.map(std);b=b.map(std);p++;
   let beta=Array(p).fill(0);
   function obj(beta){let v=0;for(let i=0;i<a.length;i++){let z=a[i].reduce((s,x,j)=>s+x*beta[j],0);v+=weights[i]*(Math.max(z,0)+Math.log1p(Math.exp(-Math.abs(z)))-train[i].y*z)}return v+alpha/2*beta.slice(1).reduce((s,x)=>s+x*x,0)}
   for(let it=0;it<35;it++){let H=Array.from({length:p},()=>Array(p).fill(0)),g=Array(p).fill(0);
     for(let i=0;i<a.length;i++){let z=a[i].reduce((s,x,j)=>s+x*beta[j],0),pr=sigmoid(z),w=weights[i],u=w*pr*(1-pr);
       for(let j=0;j<p;j++){g[j]+=w*a[i][j]*(train[i].y-pr);for(let k=0;k<p;k++)H[j][k]+=u*a[i][j]*a[i][k]}}
     for(let j=0;j<p;j++){H[j][j]+=j?alpha:1e-8;if(j)g[j]-=alpha*beta[j]}
     let delta=solve(H,g),old=obj(beta),step=1,next;do{next=beta.map((v,j)=>v+step*delta[j]);step/=2}while(obj(next)>old+1e-10&&step>1e-7);
     beta=next;if(Math.max(...delta.map(Math.abs))<1e-7)break;
   }
   return b.map(r=>sigmoid(r.reduce((s,x,j)=>s+x*beta[j],0)));
 }
 let mods=["baseline","ratio","ratio_density","counts"],rand=rng(20261130),loss={};
 for(let k of mods)loss[k]=new Map([...groups.keys()].map(k=>[k,[]]));
 // Repeated 5-fold plot holdout stratified by population. Every plant assigned with whole plot.
 let splits=10,folds=5;
 for(let rep=0;rep<splits;rep++){let assignment=new Map;
   for(let po of [0,1]){let ids=[...groupPlot.entries()].filter(([_,g])=>g[0].pop===po).map(([k])=>k);for(let j=ids.length-1;j>0;j--){let i=Math.floor(rand()*(j+1));[ids[i],ids[j]]=[ids[j],ids[i]]}ids.forEach((k,i)=>assignment.set(k,i%folds))}
   for(let fold=0;fold<folds;fold++){let train=d.filter(x=>assignment.get(x.plot)!==fold),test=d.filter(x=>assignment.get(x.plot)===fold);if(!test.length)continue;
     for(let mode of mods){let pred=fit(train,test,mode,1);let vals=group(test.map((r,i)=>({plant:r.plant,l:-(r.y*Math.log(pred[i])+(1-r.y)*Math.log1p(-pred[i]))})),r=>r.plant);for(let [plant,v] of vals)loss[mode].get(plant).push(mean(v.map(r=>r.l)));}
   }
 }
 const perPlant=Array.from(groups.entries()).map(([plant,g])=>({plant,plot:g[0].plot,pop:g[0].pop,sex:g[0].sex,loss:Object.fromEntries(mods.map(k=>{let a=loss[k].get(plant);if(a.length!==splits)throw Error("missing holdout");return [k,mean(a)]}))}));
 let metrics=Object.fromEntries(mods.map(k=>[k,mean(perPlant.map(x=>x.loss[k]))]));
 let plotrows=Array.from(group(perPlant,x=>x.plot).values());let boot={},random=rng(123456);
 for(let cmp of ["ratio","ratio_density","counts"]){
   let dd=perPlant.map(r=>r.loss.baseline-r.loss[cmp]),bs=[];
   for(let i=0;i<9999;i++){let x=[];for(let j=0;j<plotrows.length;j++)x.push(...plotrows[Math.floor(random()*plotrows.length)]);bs.push(mean(x.map(r=>r.loss.baseline-r.loss[cmp])))}
   boot[cmp]={gain:mean(dd),relative:mean(dd)/metrics.baseline,plot_bootstrap_conditional_95:[quant(bs,.025),quant(bs,.975)],positive_plants:dd.filter(x=>x>0).length};
 }
 const counts={rows:d.length,plants:groups.size,plots:groupPlot.size,rows_by_sex:[0,1].map(s=>d.filter(r=>r.sex===s).length),plants_by_sex:[0,1].map(s=>perPlant.filter(r=>r.sex===s).length),plants_by_site:[0,1].map(p=>perPlant.filter(r=>r.pop===p).length),pollen_present:d.filter(r=>r.y===1).length};
 // Within-plant experimental pairs; flower-level fruits and estimated germinating seeds (not established adults).
 const exm=group(exmeta.filter(m=>pop(m)!==null&&sex(m)!==null),m=>(pop(m)===1?"EK":"WK")+key(m["Plant ID"]));
 const metaids=group(meta.filter(m=>pop(m)!==null&&sex(m)!==null),id);
 const er=group(ex,r=>key(r.ID)),pairs=[],exdrop={unmatched:0,nonunique_treatment:0,incomplete_fruit:0};
 function endpoint(x){let fruit=num(x.Fruit),seed=num(x.Seed_number),germ=num(x.Germinated),n=num(x.Total_Seeds_end);if(fruit===0)return {fruit:0,viable:0};if(fruit!==1)return null;if(seed===null||seed<0)return {fruit:1,viable:null};if(seed===0)return {fruit:1,viable:0};if(germ===null||n===null||n<=0||germ<0||germ>n)return {fruit:1,viable:null};return {fruit:1,viable:seed*germ/n}}
 for(let [k,rows] of er){let m=exm.get(k);if(!m||m.length!==1){exdrop.unmatched++;continue}m=m[0];let m2=metaids.get(id(m));if(!m2||m2.length!==1||m2[0].Sex!==m.Sex){exdrop.unmatched++;continue}let n=neighbors(m2[0],"B");if(!n){exdrop.unmatched++;continue}let o=rows.filter(x=>key(x.Color)==="O"),g=rows.filter(x=>key(x.Color)==="G");if(o.length!==1||g.length!==1){exdrop.nonunique_treatment++;continue}let a=endpoint(o[0]),b=endpoint(g[0]);if(!a||!b){exdrop.incomplete_fruit++;continue}pairs.push({sex:sex(m),pop:pop(m),...n,o:a,g:b})}
 function summarize(p,endpoint){let x=p.filter(r=>r.o[endpoint]!==null&&r.g[endpoint]!==null);if(!x.length)return null;let diff=x.map(r=>r.g[endpoint]-r.o[endpoint]),rs=rng(441),bs=[];for(let i=0;i<9999;i++){let a=0;for(let j=0;j<x.length;j++)a+=diff[Math.floor(rs()*x.length)];bs.push(a/x.length)}return {n:x.length,open:mean(x.map(r=>r.o[endpoint])),cross:mean(x.map(r=>r.g[endpoint])),difference:mean(diff),paired_plant_bootstrap_95:[quant(bs,.025),quant(bs,.975)]}}
 let experimental={};
 for(let s of [0,1]){let p=pairs.filter(r=>r.sex===s);experimental[s===1?"F":"H"]={fruit:summarize(p,"fruit"),germinable_seed:summarize(p,"viable")}}
 // Direct test of plant-matched fruit response gradient with local H, adjusting site and F count.
 // Within each sex regress paired G-O difference on log1p H and log1p F and population.
 function slope(rows){let a=rows.map(r=>[1,r.pop,Math.log1p(r.h),Math.log1p(r.f)]),b=rows.map(r=>r.g.fruit-r.o.fruit),p=4,A=Array.from({length:p},()=>Array(p).fill(0)),B=Array(p).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<p;j++){B[j]+=a[i][j]*b[i];for(let k=0;k<p;k++)A[j][k]+=a[i][j]*a[i][k]}try{return solve(A,B)[2]}catch{return null}}
 for(let s of [0,1]){let p=pairs.filter(r=>r.sex===s),rs=rng(994),bs=[];for(let i=0;i<9999;i++){let x=[];for(let po of [0,1]){let z=p.filter(r=>r.pop===po);for(let j=0;j<z.length;j++)x.push(z[Math.floor(rs()*z.length)])}let v=slope(x);if(v!==null)bs.push(v)}
   experimental[s===1?"F":"H"].local_H_gradient_of_cross_minus_open={coefficient:slope(p),stratified_plant_bootstrap_95:bs.length?[quant(bs,.025),quant(bs,.975)]:null,bootstrap_success:bs.length};
 }
 return {source_rows:{meta:meta.length,dep:dep.length,experiment_meta:exmeta.length,experiment_seeds:ex.length},drop,counts,cv:{splits,folds,metrics,comparisons:boot,scope:"grouped by plot across repeated weeks and flowers; loss plant equal; conditional bootstrap of OOF losses, not full refitting"},experimental:{pairs:pairs.length,drop:exdrop,results:experimental,scope:"plant complete-case, cross vs open, only two sites; no inference about adult recruitment"}};
}
(async()=>{const crypto=require("node:crypto");let raws=await Promise.all(SOURCE.files.map(async f=>{let response=await fetch("https://raw.githubusercontent.com/"+SOURCE.repo+"/"+SOURCE.ref+"/"+f.path);if(!response.ok)throw Error("HTTP "+response.status);let b=Buffer.from(await response.arrayBuffer());let sha=crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");if(sha!==f.sha)throw Error("hash mismatch "+f.path);return {...f,content:b.toString("utf8")}}));console.log(JSON.stringify(run(raws),null,2))})().catch(e=>{console.error(e);process.exitCode=1});
