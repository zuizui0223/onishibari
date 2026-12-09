// v76: paired pollination recovery and residual sex disparity; original data are not redistributed.
const SOURCE={"repo":"echandle2228/Silene_SexRatio_Mechanisms","ref":"a531a970286a31af254fe9c706d9c964e49af06e","files":[{"path":"Raw_Data/Data/Pollination_Experiment.csv","sha":"a3548b7c2d57d602fc591a6c7e09e5f4eed51898"},{"path":"Raw_Data/Data/Pollination_Experiment_Seeds.csv","sha":"6d4fb0413743d3fdf08662301ba2a67d958932d0"},{"path":"Raw_Data/Data/Pollen_Deposition.csv","sha":"481c85b6187096fb988c991abb3f94f0049b9cfa"}]};
function analyze(raw){
 function csv(s){let rows=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){v+='"';i++}else q=false}else v+=c}else if(c==='"')q=true;else if(c===','){r.push(v);v=""}else if(c==='\n'){r.push(v.replace(/\r$/,""));rows.push(r);r=[];v=""}else v+=c}if(v||r.length){r.push(v);rows.push(r)}if(q)throw Error("csv");let h=rows.shift();return rows.filter(x=>x.some(v=>v!=="")).map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]??""])))}
 const [meta,seed,neigh]=raw.map(r=>csv(r.content)),group=(xs,f)=>{let m=new Map;for(let x of xs){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},num=x=>x!==null&&x!==undefined&&String(x).trim()!==""&&Number.isFinite(Number(x))?Number(x):null,key=x=>String(x??"").trim().toUpperCase(),mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
 const rng=seed=>()=>{seed|=0;seed=seed+0x6D2B79F5|0;let t=Math.imul(seed^seed>>>15,1|seed);t=t+Math.imul(t^t>>>7,61|t)^t;return ((t^t>>>14)>>>0)/4294967296};
 const qt=(a,q)=>{a=a.slice().sort((a,b)=>a-b);let p=(a.length-1)*q,i=Math.floor(p);return a[i]+(a[Math.min(i+1,a.length-1)]-a[i])*(p-i)};
 const pop=x=>x.Population==="East Krummholz"?"E":x.Population==="West Knoll"?"W":null,valid=x=>pop(x)&&["F","H"].includes(x.Sex),id=x=>[x.Site,x.Population,x.Plot,x["Plant ID"],x.TP,x.Sex].map(key).join("|");
 const mm=group(meta.filter(valid),m=>(pop(m)==="E"?"EK":"WK")+key(m["Plant ID"])),nn=group(neigh.filter(valid),id),ss=group(seed,s=>key(s.ID));
 function endpoint(s){const fruit=num(s.Fruit),n=num(s.Seed_number),g=num(s.Germinated),d=num(s.Total_Seeds_end);if(fruit===0)return {fruit:0,seeds:0,germinable:0};if(fruit!==1)return null;return {fruit:1,seeds:n!==null&&n>=0?n:null,germinable:n===0?0:n!==null&&n>0&&g!==null&&d!==null&&d>0&&g>=0&&g<=d?n*g/d:null}}
 let plants=[],excluded={metadata:0,ambiguous_treatments:0},treatlabels={};
 for(let [k,rows] of ss){let m=mm.get(k);if(!m||m.length!==1){excluded.metadata++;continue}m=m[0];let h=nn.get(id(m)),withNeighbors=false;if(h&&h.length===1){let x=num(h[0].SR_Herm_B),y=num(h[0].SR_Fem_B);withNeighbors=x!==null&&y!==null&&x-(m.Sex==="H"?1:0)>=0&&y-(m.Sex==="F"?1:0)>=0}let tx={};for(let c of ["O","G","R","B"]){let a=rows.filter(r=>key(r.Color)===c);treatlabels[c]=(treatlabels[c]||0)+a.length;if(a.length>1)excluded.ambiguous_treatments++;if(a.length===1)tx[c]=endpoint(a[0])}plants.push({site:pop(m),sex:m.Sex,withNeighbors,tx})}
 function summaries(p,endpoint,arms){let all=p.filter(x=>arms.every(c=>x.tx[c]&&x.tx[c][endpoint]!==null));return all}
 function means(x,endpoint,arms){return Object.fromEntries(arms.map(c=>[c,mean(x.map(r=>r.tx[c][endpoint]))]))}
 // Equal weighting of the two populations avoids different F and H site composition.
 function st(x,endpoint,arms){let m={};for(let s of ["F","H"]){let a=["E","W"].map(site=>means(x.filter(r=>r.site===site&&r.sex===s),endpoint,arms));m[s]=Object.fromEntries(arms.map(c=>[c,(a[0][c]+a[1][c])/2]))}return m}
 function two(x,endpoint){let m=st(x,endpoint,["O","G"]),F=m.F,H=m.H,fo=F.O,fg=F.G,ho=H.O,hg=H.G;
  let o={F_open:fo,F_cross:fg,H_open:ho,H_cross:hg,F_gain:fg-fo,H_gain:hg-ho,open_gap:fo-ho,cross_gap:fg-hg,difference_in_gains:(fg-fo)-(hg-ho),H_cross_fraction_of_F:hg/fg,open_H_fraction_of_F:ho/fo,open_F_over_H:ho>0?fo/ho:null,cross_F_over_H:hg>0?fg/hg:null,log_relative_advantage_change:fo>0&&ho>0&&fg>0&&hg>0?Math.log(fg/hg)-Math.log(fo/ho):null,open_to_cross_F:fg>0?fo/fg:null,open_to_cross_H:hg>0?ho/hg:null};
  if(Math.abs(o.cross_gap-o.open_gap-o.difference_in_gains)>1e-10)throw Error("additive identity");
  if(o.log_relative_advantage_change!==null&&Math.abs(Math.log(fo/ho)-Math.log(fg/hg)-Math.log(o.open_to_cross_F/o.open_to_cross_H))>1e-10)throw Error("log identity");
  return Object.fromEntries(Object.entries(o).map(([k,v])=>[k,Number.isFinite(v)?v:null]));
 }
 function boot(x,calc,seed){let strata=[...group(x,r=>r.site+"|"+r.sex).values()],point=calc(x),b=Object.fromEntries(Object.keys(point).map(k=>[k,[]])),rand=rng(seed);for(let i=0;i<19999;i++){let a=[];for(let g of strata)for(let j=0;j<g.length;j++)a.push(g[Math.floor(rand()*g.length)]);let v=calc(a);for(let k in b)if(Number.isFinite(v[k]))b[k].push(v[k])}
 return {point,interval:Object.fromEntries(Object.entries(b).map(([k,a])=>[k,{valid:a.length,conditional_95:a.length?[qt(a,.025),qt(a,.975)]:null}])),strata:[...group(x,r=>r.site+"|"+r.sex).entries()].map(([k,v])=>({group:k,n:v.length}))}}
 const result={source_rows:[meta.length,seed.length,neigh.length],mapped_plants:plants.length,excluded,treatlabels,comparisons:{},selfing:{}};
 for(let [label,p] of [["primary_neighbors",plants.filter(r=>r.withNeighbors)],["all_mapped",plants]]){
  result.comparisons[label]={};
  for(let end of ["fruit","seeds","germinable"]){let a=summaries(p,end,["O","G"]);let z=boot(a,x=>two(x,end),1702);
    z.site_results=Object.fromEntries(["E","W"].map(site=>[site,Object.fromEntries(["F","H"].map(sex=>{let g=a.filter(r=>r.site===site&&r.sex===sex);return [sex,{n:g.length,...means(g,end,["O","G"])}]}))]));result.comparisons[label][end]=z}
  let H=p.filter(r=>r.sex==="H"),F=p.filter(r=>r.sex==="F");result.selfing[label]={};
  for(let end of ["fruit","germinable"]){let a=summaries(H,end,["G","R","B"]);function calc(x){let m=["E","W"].map(s=>means(x.filter(r=>r.site===s),end,["G","R","B"]));let g=(m[0].G+m[1].G)/2,r=(m[0].R+m[1].R)/2,b=(m[0].B+m[1].B)/2;return {cross:g,self:r,no_pollen:b,cross_minus_self:g-r,self_minus_no_pollen:r-b,self_over_cross:g>0?r/g:null}}result.selfing[label][end]=boot(a,calc,1731)}
  result.selfing[label].female_no_pollen_control=F.filter(x=>x.tx.B).reduce((a,x)=>({n:a.n+1,fruited:a.fruited+x.tx.B.fruit}),{n:0,fruited:0});
 }
 const d={F_open:.084,H_open:.015,F_cross:.604,H_cross:.211,scope:"published summary means from Shibata & Kudo 2017, different cohorts possible, not individual paired reanalysis"};
 d.open_F_over_H=d.F_open/d.H_open;d.cross_F_over_H=d.F_cross/d.H_cross;d.open_gap=d.F_open-d.H_open;d.cross_gap=d.F_cross-d.H_cross;d.log_relative_advantage_change=Math.log(d.cross_F_over_H/d.open_F_over_H);d.H_cross_fraction_of_F=d.H_cross/d.F_cross;d.open_to_cross_F=d.F_open/d.F_cross;d.open_to_cross_H=d.H_open/d.H_cross;
 result.published_anchors={Daphne_jezoensis:d,Sidalcea_campestris:{open_F_over_H:1.7,cross_F_over_H:2,log_relative_advantage_change:Math.log(2/1.7),scope:"published model-estimated seed set ratios, not direct fruit set or paired reanalysis; Richards et al 2026 DOI 10.1002/ajb2.70154"}};
 return result;
}
(async()=>{const crypto=require("node:crypto");let raws=await Promise.all(SOURCE.files.map(async f=>{let r=await fetch("https://raw.githubusercontent.com/"+SOURCE.repo+"/"+SOURCE.ref+"/"+f.path);if(!r.ok)throw Error("HTTP "+r.status);let b=Buffer.from(await r.arrayBuffer());if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==f.sha)throw Error("hash "+f.path);return {...f,content:b.toString("utf8")}}));console.log(JSON.stringify({source:SOURCE,...analyze(raws)},null,2))})().catch(e=>{console.error(e);process.exitCode=1});
