// v87: standardized two-part ovule count decomposition from four pinned original CSVs.
const SOURCE={"repo":"echandle2228/Silene_SexRatio_Mechanisms","ref":"a531a970286a31af254fe9c706d9c964e49af06e","files":[{"path":"Raw_Data/Data/Pollen_Deposition.csv","sha":"481c85b6187096fb988c991abb3f94f0049b9cfa"},{"path":"Raw_Data/Data/Pollen_Deposition_Data_all.csv","sha":"ba1fe45f0a6bfb1159ae364f474f5a332d1750e7"},{"path":"Raw_Data/Data/Ovule_Count_2025.csv","sha":"775dfd26c45ccb4ab9a6923a9ecaa33e414b539f"},{"path":"Raw_Data/Data/Ovule_Count_2025_meta.csv","sha":"010ef5d56c9b9322e4a5d86b27109c85fc428cc1"}]};
function run(raw){
 function csv(s){let a=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){v+='"';i++}else q=false}else v+=c}else if(c==='"')q=true;else if(c===','){r.push(v);v=""}else if(c==='\n'){r.push(v.replace(/\r$/,""));a.push(r);r=[];v=""}else v+=c}if(v||r.length){r.push(v);a.push(r)}let h=a.shift();return a.filter(x=>x.some(v=>v!=="")).map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]??""])))}
 const [m24,d24,d25,m25]=raw.map(r=>csv(r.content)),num=x=>x!==null&&x!==undefined&&String(x).trim()!==""&&Number.isFinite(Number(x))?Number(x):null,key=x=>String(x??"").trim().toUpperCase(),mean=x=>x.reduce((a,b)=>a+b,0)/x.length;
 const group=(xs,f)=>{let m=new Map;for(let x of xs){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 const rng=seed=>()=>{seed|=0;seed=seed+0x6D2B79F5|0;let t=Math.imul(seed^seed>>>15,1|seed);t=t+Math.imul(t^t>>>7,61|t)^t;return ((t^t>>>14)>>>0)/4294967296};
 const qt=(a,q)=>{a=a.slice().sort((a,b)=>a-b);let p=(a.length-1)*q,i=Math.floor(p);return a[i]+(a[Math.min(i+1,a.length-1)]-a[i])*(p-i)};
 const id24=r=>[r.Site,r.Population,r.Plot,r["Plant ID"]].map(key).join("|");
 let tube=new Map;
 for(let r of m24.filter(x=>["F","H"].includes(x.Sex)))for(let w of "ABCD")for(let j=1;j<=3;j++){
  let t=key(r["Stig_"+w+j]);if(!t)continue;if(!tube.has(t))tube.set(t,[]);
  tube.get(t).push({year:2024,site:r.Population,plant:id24(r),sex:r.Sex,week:w,fieldnote:r[w+j+"_Notes"]??""})
 }
 let meta25=group(m25.filter(x=>["F","H"].includes(x.Sex)),r=>key(r["Plant.ID"])+"|"+r.Sex),rows=[];
 for(let [k,a] of group(d24,r=>key(r.Tube_Number))){
  if(a.length!==1)continue;let m=tube.get(k);if(!m||m.length!==1)continue;
  let r=a[0],n=num(r.Ovule_Number_1);if(n===null||n<0||!Number.isInteger(n)||num(r.Stigma_Herbivory)!==0||num(r.Ovule_Herbivory)!==0||/missing|degrad/i.test(r.Ovule_issue)||/herb/i.test(m[0].fieldnote))continue;
  rows.push({...m[0],n,strict:!String(r.Ovule_issue??"").trim()&&!String(r.Ovule_Number_2??"").trim()});
 }
 for(let [k,a] of group(d25,r=>key(r.ID))){
  if(a.length!==1)continue;let r=a[0],m=meta25.get(key(r["Plant.ID"])+"|"+r.Sex);if(!m||m.length!==1)continue;
  let n=num(r.Ovule_Number_1);
  if(n===null||n<0||!Number.isInteger(n)||num(r.Stigma_Herbivory)!==0||num(r.Seeds)!==0||num(r.Duplicates)!==0||/missing|degrad/i.test(r.Notes))continue;
  rows.push({year:2025,site:m[0].Population,plant:[m[0].Population,r["Plant.ID"]].map(key).join("|"),sex:r.Sex,n,strict:!String(r.Notes??"").trim()});
 }
 function calc(s){
  let site=[...group(s,r=>r.site).values()];
  const std={};
  for(let sex of ["F","H"]){const a=site.map(g=>g.filter(r=>r.sex===sex));if(a.some(x=>!x.length))throw Error("unmatched site");
   const P=mean(a.map(z=>mean(z.map(r=>r.p)))),Y=mean(a.map(z=>mean(z.map(r=>r.y))));
   std[sex]={P,Y,C:P>0?Y/P:null};
  }
  let F=std.F,H=std.H;
  if(F.C===null||H.C===null)return {P_F:F.P,P_H:H.P,Y_F:F.Y,Y_H:H.Y};
  const dP=F.P-H.P,dC=F.C-H.C,dY=F.Y-H.Y;
  const gate=dP*(F.C+H.C)/2,intensity=dC*(F.P+H.P)/2;
  if(Math.abs(gate+intensity-dY)>1e-9)throw Error("additive decomposition");
  const res={P_F:F.P,P_H:H.P,C_F:F.C,C_H:H.C,Y_F:F.Y,Y_H:H.Y,
    P_H_F:H.P/F.P,C_H_F:H.C/F.C,Y_H_F:H.Y/F.Y,
    difference_F_H:dY,occurrence_component:gate,positive_count_component:intensity,occurrence_share:dY!==0?gate/dY:null,
    counterfactual_H_at_F_presence:F.P*H.C,gate_log_ratio:Math.log(F.P/H.P),positive_count_log_ratio:Math.log(F.C/H.C)};
  if(Math.abs(res.P_H_F*res.C_H_F-res.Y_H_F)>1e-10)throw Error("ratio decomposition");return res;
 }
 let panels={};
 for(let year of [2024,2025])for(let filter of ["intact","strict_unflagged"]){
  let a=rows.filter(r=>r.year===year&&(filter==="intact"||r.strict));
  let plants=[...group(a,r=>r.plant+"|"+r.sex).values()].map(g=>({site:g[0].site,sex:g[0].sex,n:g.length,p:mean(g.map(r=>r.n>0?1:0)),y:mean(g.map(r=>r.n))}));
  let strata=[...group(plants,r=>r.site+"|"+r.sex).values()],point=calc(plants),draws=Object.fromEntries(Object.keys(point).map(k=>[k,[]])),r=rng(870+year);
  for(let b=0;b<19999;b++){let p=[];for(let g of strata)for(let i=0;i<g.length;i++)p.push(g[Math.floor(r()*g.length)]);let x=calc(p);for(let k in draws)if(Number.isFinite(x[k]))draws[k].push(x[k])}
  panels[year+"_"+filter]={plants:plants.length,flowers:a.length,site_count:group(plants,r=>r.site).size,sex_counts:Object.fromEntries([...group(plants,r=>r.sex)].map(([k,v])=>[k,v.length])),point,interval:Object.fromEntries(Object.entries(draws).map(([k,v])=>[k,{defined:v.length,ci:v.length?[qt(v,.025),qt(v,.975)]:null}]))};
 }
 return {panels,scope:"Equal site, equal plant within site-sex, equal flower within plant. Conditional mean among flowers with observed positive ovules is computed from standardized totals, not an average of individual conditional means. Stage decomposition is descriptive, not causal mediation or a true developmental event. Within-sex/site plant bootstrap; only two 2024 and four 2025 locations, not spatial generalization. Same species and study, independent sampled plants, not repeated genets."}
}
(async()=>{const crypto=require("node:crypto");let raws=await Promise.all(SOURCE.files.map(async f=>{let r=await fetch("https://raw.githubusercontent.com/"+SOURCE.repo+"/"+SOURCE.ref+"/"+f.path);if(!r.ok)throw Error("HTTP "+r.status);let b=Buffer.from(await r.arrayBuffer());if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==f.sha)throw Error("hash "+f.path);return {...f,content:b.toString("utf8")}}));console.log(JSON.stringify({source:SOURCE,...run(raws)},null,2))})().catch(e=>{console.error(e);process.exitCode=1});
