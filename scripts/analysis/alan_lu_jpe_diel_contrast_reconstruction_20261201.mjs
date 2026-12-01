// node scripts/analysis/alan_lu_jpe_diel_contrast_reconstruction_20261201.mjs <repo-root>
import fs from 'node:fs';import path from 'node:path';import {createHash} from 'node:crypto';
const sources={"table_S2.csv":"0c142d1c6356b3e6669589488e13efacb8761650","table_S4a.csv":"fc79c2c590e7d8ba923c2aa71ebd99f33bd5b859","table_S4b.csv":"c8dd4ebd618e0fa679a4686acfe4cb6a280c2f47"};
const raw=Object.entries(sources).map(([n,sha])=>{const b=fs.readFileSync(path.join(process.argv[2],'database/alan_experiments/lu_jpe_sources/',n));if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error('input mismatch '+n);return b.toString('utf8')});
function analyze(raw){
 const parse=s=>{let [h,...l]=s.trim().split(/\r?\n/),keys=h.split(","),sp="",resp="";return l.map(x=>{const a=x.split(",");if(a.length!==keys.length)throw Error("CSV");const r=Object.fromEntries(keys.map((k,i)=>[k,a[i]]));if(r.Species)sp=r.Species;if(r.Response)resp=r.Response;r.Species=sp;r.Response=resp;return r})};
 const [s2,s4a,s4b]=raw.map(parse);if(s2.length!==18||s4a.length!==12||s4b.length!==12)throw Error("rows");
 const sum=a=>a.reduce((s,v)=>s+v,0),bounds=(est,lo,hi,t)=>({narrow:[est-t*lo,est+t*lo],wide:[est-t*hi,est+t*hi]});
 const outer=(est,se)=>{let v=sum(se),m=Math.max(...se),lo=Math.max(0,2*m-v);return {estimate:est,se_min:lo,se_max:v,normal95:bounds(est,lo,v,1.96),t4_reference:bounds(est,lo,v,2.7764451051977987)}};
 const dot=(a,b)=>sum(a.map((v,i)=>v*b[i]));
 const output=[];
 for(const species of ["P. kansuensis","E. regelii"])for(const endpoint of ["Pollen number","Seed set"]){
 const d=s2.filter(x=>x.Species===species&&x.Response===endpoint),l=s4b.filter(x=>x.Species===species&&x.Response===endpoint),a=s4a.filter(x=>x.Species===species&&x.Response===endpoint);
 const get=(x,y)=>{if(x===y)return {est:0,se:0};const direct=d.find(r=>r.Contrast===x+" - "+y),rev=d.find(r=>r.Contrast===y+" - "+x),row=direct??rev;if(!row)throw Error("missing "+x+" "+y);return {est:+row.Estimate*(direct?1:-1),se:+row.SE}};
 const b=Object.fromEntries(l.map(r=>[r["Pollination treatment"],{est:+r.Estimate,se:+r.SE,df:+r.df,p:r["p value"]}]));
 const contrasts=[["Open","Diurnal"],["Open","Nocturnal"],["Diurnal","Nocturnal"]].map(([x,y])=>{
 const dr=get(x,y),change=b[y].est-b[x].est;
 return {contrast:x+" minus "+y,dark:dr,change:outer(change,[b[x].se,b[y].se]),light_implied_if_same_estimand:outer(dr.est+change,[dr.se,b[x].se,b[y].se])}});
 const ref=endpoint==="Seed set"?"Bagged":"Nocturnal",arms=endpoint==="Seed set"?["Open","Diurnal","Nocturnal"]:["Open","Diurnal"];
 const V=arms.map(x=>arms.map(y=>(get(x,ref).se**2+get(y,ref).se**2-get(x,y).se**2)/2));
 const det=V.length===2?V[0][0]*V[1][1]-V[0][1]**2:V[0][0]*(V[1][1]*V[2][2]-V[1][2]**2)-V[0][1]*(V[0][1]*V[2][2]-V[1][2]*V[0][2])+V[0][2]*(V[0][1]*V[1][2]-V[1][1]*V[0][2]);
 if(det< -1e-12||V.some((r,i)=>r[i]<0||r.some((v,j)=>v*v>r[i]*V[j][j]+1e-12)))throw Error("non PSD");
 const m=arms.map(x=>get(x,ref).est);let maxClosure=0;
 for(let x of arms)for(let y of arms)maxClosure=Math.max(maxClosure,Math.abs(m[arms.indexOf(x)]-m[arms.indexOf(y)]-get(x,y).est));
 if(maxClosure>1e-8)throw Error("point closure");
 const w=[1,-1,-1];let additivity=null;
 if(endpoint==="Seed set"){const est=dot(m,w),v=dot(w,V.map(row=>dot(row,w)));if(v<0)throw Error("var");const se=Math.sqrt(v);additivity={dark_difference_open_minus_day_minus_night_plus_bagged:est,se,normal95:[est-1.96*se,est+1.96*se],t4_reference:[est-2.7764451051977987*se,est+2.7764451051977987*se],light_additivity_not_identified_without_bagged_light_effect:true}}
 const f=a.find(r=>r.Effect==="Light × Pollination");
 output.push({species,endpoint,reported_light_contrasts_unlit_minus_lit:b,reported_omnibus:{F:+f.F,p:f.P},contrasts,dark_reference:ref,dark_covariance_contrasts_relative_to_reference:V,determinant:det,maxClosure,additivity,scope:"S2 pairwise SE identity assumes the reported contrasts originate from one common marginal mean vector and covariance. Rounded values. Implied light gaps combine separate S2/S4 model estimates conditionally; no verified common fitted model. Seed model scale unknown for S4."});
 }
 return {sourceDOI:"10.1093/jpe/rtag160",results:output,scope:"Exploratory arithmetic of published model-scale contrasts; no original observation-level data, no recovered S4 covariance, no physical replication inferred from df. Worst-case SE across arbitrary valid covariance for each linear contrast; t4 is a sensitivity reference, not verified degrees of freedom. No new independent programme or formal meta effect."};
}
console.log(JSON.stringify({sources,...analyze(raw)},null,2));
