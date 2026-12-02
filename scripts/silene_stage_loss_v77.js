// v77: independent aggregate stage identity for paired Silene hand-pollination records.
const SOURCE={"repo":"echandle2228/Silene_SexRatio_Mechanisms","ref":"a531a970286a31af254fe9c706d9c964e49af06e","files":[{"path":"Raw_Data/Data/Pollination_Experiment.csv","sha":"a3548b7c2d57d602fc591a6c7e09e5f4eed51898"},{"path":"Raw_Data/Data/Pollination_Experiment_Seeds.csv","sha":"6d4fb0413743d3fdf08662301ba2a67d958932d0"},{"path":"Raw_Data/Data/Pollen_Deposition.csv","sha":"481c85b6187096fb988c991abb3f94f0049b9cfa"}]};
function run(raw){
 function csv(s){let a=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){v+='"';i++}else q=false}else v+=c}else if(c==='"')q=true;else if(c===','){r.push(v);v=""}else if(c==='\n'){r.push(v.replace(/\r$/,""));a.push(r);r=[];v=""}else v+=c}if(v||r.length){r.push(v);a.push(r)}if(q)throw Error("CSV quotes");let h=a.shift();return a.filter(x=>x.some(v=>v!=="")).map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]??""])))}
 const [meta,seed,neigh]=raw.map(r=>csv(r.content)),group=(xs,f)=>{let m=new Map;for(let x of xs){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},num=x=>x!==null&&x!==undefined&&String(x).trim()!==""&&Number.isFinite(Number(x))?Number(x):null,key=x=>String(x??"").trim().toUpperCase();
 const rng=seed=>()=>{seed|=0;seed=seed+0x6D2B79F5|0;let t=Math.imul(seed^seed>>>15,1|seed);t=t+Math.imul(t^t>>>7,61|t)^t;return ((t^t>>>14)>>>0)/4294967296};
 const qt=(a,q)=>{a=a.slice().sort((a,b)=>a-b);let p=(a.length-1)*q,i=Math.floor(p);return a[i]+(a[Math.min(i+1,a.length-1)]-a[i])*(p-i)};
 const pop=x=>x.Population==="East Krummholz"?"E":x.Population==="West Knoll"?"W":null,valid=x=>pop(x)&&["F","H"].includes(x.Sex),id=x=>[x.Site,x.Population,x.Plot,x["Plant ID"],x.TP,x.Sex].map(key).join("|");
 const mm=group(meta.filter(valid),m=>(pop(m)==="E"?"EK":"WK")+key(m["Plant ID"])),nn=group(neigh.filter(valid),id),ss=group(seed,s=>key(s.ID));
 const reject={meta:0,neighbor:0,ambiguous:0,fruit_seed_inconsistent:0,positive_seed_germ_missing:0};
 function endpoint(s){let f=num(s.Fruit),n=num(s.Seed_number),g=num(s.Germinated),d=num(s.Total_Seeds_end);if(f===0){if(n!==null&&n!==0){reject.fruit_seed_inconsistent++;return null}return [0,0,0]}if(f!==1||n===null||n<0)return null;if(n===0)return [1,0,0];if(g===null||d===null||d<=0||g<0||g>d){reject.positive_seed_germ_missing++;return null}return [1,n,n*g/d]}
 let plants=[];
 for(let [k,rows] of ss){let m=mm.get(k);if(!m||m.length!==1){reject.meta++;continue}m=m[0];let h=nn.get(id(m));if(!h||h.length!==1){reject.neighbor++;continue}let x=num(h[0].SR_Herm_B),y=num(h[0].SR_Fem_B);if(x===null||y===null||x-(m.Sex==="H"?1:0)<0||y-(m.Sex==="F"?1:0)<0){reject.neighbor++;continue}
 let tx={};for(let c of ["O","G","R","B"]){let a=rows.filter(r=>key(r.Color)===c);if(a.length>1)reject.ambiguous++;if(a.length===1)tx[c]=endpoint(a[0])}plants.push({site:pop(m),sex:m.Sex,tx});}
 function means(rows,t){let a=[0,0,0];for(let po of ["E","W"]){let x=rows.filter(r=>r.site===po);if(!x.length)throw Error("empty site");for(let r of x)for(let j=0;j<3;j++)a[j]+=r.tx[t][j]/(2*x.length)}return a}
 function stages(v){let [f,n,g]=v;return {fruit:f,seed_per_fruit:f>0?n/f:null,germ_fraction:n>0?g/n:null,seed_per_flower:n,germ_per_flower:g}}
 function ratio(a,b){return a!==null&&b!==null&&b>0?a/b:null}
 function compute(a,b){let A=stages(a),B=stages(b),r=Object.fromEntries(Object.keys(A).map(k=>[k,ratio(A[k],B[k])]));if(r.fruit!==null&&r.seed_per_fruit!==null&&r.germ_fraction!==null&&r.germ_per_flower!==null&&Math.abs(r.fruit*r.seed_per_fruit*r.germ_fraction-r.germ_per_flower)>1e-10)throw Error("stage identity");
 let post=ratio(r.germ_per_flower,r.fruit),z={...r,postfruit_ratio:post,fruit_minus_final:r.fruit!==null&&r.germ_per_flower!==null?r.fruit-r.germ_per_flower:null,postfruit_ratio_minus_one:post!==null?post-1:null};
 // Log attribution only with all stage ratios >0; not used as primary due structural zeros.
 if([r.fruit,r.seed_per_fruit,r.germ_fraction,r.germ_per_flower].every(v=>v!==null&&v>0)&&Math.abs(Math.log(r.germ_per_flower))>1e-12)z.postfruit_share_log_loss=Math.log(post)/Math.log(r.germ_per_flower);else z.postfruit_share_log_loss=null;
 return {a:A,b:B,r:z}}
 function bootstrap(rows,fn,seed){let strata=[...group(rows,r=>r.sex+"|"+r.site).values()],point=fn(rows),b=Object.fromEntries(Object.keys(point.r).map(k=>[k,[]])),rand=rng(seed);for(let i=0;i<19999;i++){let a=[];for(let g of strata)for(let j=0;j<g.length;j++)a.push(g[Math.floor(rand()*g.length)]);let v=fn(a).r;for(let k in b)if(Number.isFinite(v[k]))b[k].push(v[k])}return {point,interval:Object.fromEntries(Object.entries(b).map(([k,a])=>[k,{valid:a.length,conditional_95:a.length?[qt(a,.025),qt(a,.975)]:null}])),strata:[...group(rows,r=>r.site+"|"+r.sex).entries()].map(([k,v])=>({group:k,n:v.length}))}}
 let out={source_rows:[meta.length,seed.length,neigh.length],reject,comparisons:{}};
 const H=plants.filter(r=>r.sex==="H"&&r.tx.R&&r.tx.G);out.comparisons.H_self_vs_cross=bootstrap(H,x=>compute(means(x,"R"),means(x,"G")),771);
 const both=plants.filter(r=>r.tx.O&&r.tx.G);
 out.comparisons.H_vs_F_cross=bootstrap(both,x=>compute(means(x.filter(r=>r.sex==="H"),"G"),means(x.filter(r=>r.sex==="F"),"G")),772);
 out.comparisons.H_vs_F_open=bootstrap(both,x=>compute(means(x.filter(r=>r.sex==="H"),"O"),means(x.filter(r=>r.sex==="F"),"O")),773);
 // Source-specific ratio of relative viability deficits, same H plants, both sites.
 out.self_by_site={};for(let po of ["E","W"]){let z=H.filter(r=>r.site===po),m=t=>{let a=[0,0,0];for(let x of z)for(let j=0;j<3;j++)a[j]+=x.tx[t][j]/z.length;return a};out.self_by_site[po]={n:z.length,...compute(m("R"),m("G"))}}
 return out;
}
(async()=>{const crypto=require("node:crypto");let raws=await Promise.all(SOURCE.files.map(async f=>{let r=await fetch("https://raw.githubusercontent.com/"+SOURCE.repo+"/"+SOURCE.ref+"/"+f.path);if(!r.ok)throw Error("HTTP "+r.status);let b=Buffer.from(await r.arrayBuffer());if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==f.sha)throw Error("hash "+f.path);return {...f,content:b.toString("utf8")}}));console.log(JSON.stringify({source:SOURCE,...run(raws)},null,2))})().catch(e=>{console.error(e);process.exitCode=1});
