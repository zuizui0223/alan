// Usage: node scripts/analysis/alan_castilleja_guild_context_20261129.mjs <source-directory>
import fs from 'node:fs';
import path from 'node:path';
import {createHash} from 'node:crypto';
const source={"doi":"10.1002/ece3.11443","repo":"KWenzell/Castilleja_sessiliflora_exclusion","blobs":{"Cast_pollExclVisitationDataL_submission20240310.csv":"fe36baeb137a3738b49a8cf3f4793d220e38f016","Cast_pollExclVisitationData_submission20240310.csv":"050f2db829a7ce06c7007d85fbb8c4c1010122d1","Cast_pollExcl_corL_submission20240310.csv":"85b02109bff6517b7b08033b623615e265976e53","Cast_SCC_floralCorL_perFlr.csv":"7400eb58703aee3be44a051b12a76088e7bc6cd8","Cast_pollExclData_submission20240310.csv":"85491786cd9381120bea598b9a9d73ae08acd5ad"}};
const files=Object.entries(source.blobs).map(([p,h])=>{const b=fs.readFileSync(path.join(process.argv[2],p));if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==h)throw Error('source mismatch '+p);return b.toString('utf8')});
function csv(s){const [head,...lines]=s.trim().split(/\r?\n/);const h=head.split(",");return lines.map(l=>{const v=l.split(",");if(v.length!==h.length)throw Error("columns");return Object.fromEntries(h.map((k,i)=>[k,v[i]]))})}
function analyze(texts){
const [long,wide,trait,scc,fruit]=texts.map(csv),group=(a,key)=>{let m=new Map();for(let x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},avg=a=>a.reduce((s,x)=>s+x,0)/a.length;
const unit=x=>x.pop+"_"+x.year, vk=x=>unit(x)+"_"+x.dataset, gs=["otherD","hawkmoth","small_bee","otherN","bumblebee","hummingbird"],night=["hawkmoth","otherN"],vg=group(long,vk);
for(let r of wide){let v=vg.get(vk(r));if(!v)throw Error("long/ wide");for(let k of gs){if(v.filter(x=>x.pollFxGrp2===k).reduce((s,x)=>s+ +x.pgVisit,0)!==+r["ct_"+k])throw Error("count mismatch")}if(gs.reduce((s,k)=>s+ +r["ct_"+k],0)!==+r.visTotal)throw Error("total")}
const lengths=group([...trait,...[...group(scc,x=>x.plant)].map(([_,a])=>({...a[0],corL:avg(a.map(r=>+r.corL))}))],x=>x.pop);
const rows=[...group(fruit,unit)].map(([k,rr])=>{
 const r=rr[0],vis=wide.filter(x=>unit(x)===k);
 const outcome={};for(let t of ["day","night","open"]){const x=rr.filter(r=>r.trt_Open===t);const plant=[...group(x,y=>y.plantID)].map(([id,a])=>a.reduce((s,r)=>s+ +r.nFrts,0)/a.reduce((s,r)=>s+ +r.nFlrs,0));outcome[t]={n:plant.length,mean:avg(plant),pooled:x.reduce((s,r)=>s+ +r.nFrts,0)/x.reduce((s,r)=>s+ +r.nFlrs,0)}}
 const v=Object.fromEntries(vis.map(x=>{const moth=night.reduce((s,k)=>s+ +x["ct_"+k],0);return [x.dataset.endsWith("narrow")?"narrow":"wide",{moth,total:+x.visTotal,share:moth/+x.visTotal}]}));
 const m=Object.values(v);v.pooled={moth:m.reduce((s,x)=>s+x.moth,0),total:m.reduce((s,x)=>s+x.total,0)};v.pooled.share=v.pooled.moth/v.pooled.total;
 const t=lengths.get(r.pop)??lengths.get(r.pop.replace(/^SILB(12|13)$/,"SILB"));if(!t)throw Error("missing trait "+r.pop);
 return {pop:r.pop,site:r.pop.replace(/^SILB(12|13)$/,"SILB"),year:+r.year,sp:r.sp,long:r.corL==="long",corolla_mm:avg(t.map(x=>+x.corL)),trait_n:t.length,vis:v,outcome,contrasts:Object.fromEntries(["mean","pooled"].map(w=>{const D=outcome.day[w],N=outcome.night[w],O=outcome.open[w];return [w,{loss:O-D,nightVsDay:N-D,nightShare:N/(D+N),relativeLoss:(O-D)/Math.max(O,D)}]}))};
});
const rank=x=>x.map(v=>{let lo=x.filter(y=>y<v).length,eq=x.filter(y=>y===v).length;return lo+(eq+1)/2});
function corr(x,y){const a=avg(x),b=avg(y),s=x.reduce((z,v,i)=>z+(v-a)*(y[i]-b),0),u=x.reduce((z,v)=>z+(v-a)**2,0),v=y.reduce((z,w)=>z+(w-b)**2,0);return u>0&&v>0?s/Math.sqrt(u*v):null}
function rho(x,y){return corr(rank(x),rank(y))}
function exact(x,y){const obs=rho(x,y);if(obs===null)return null;const v=[...y];let count=0,extreme=0;function recur(i){if(i===v.length){count++;const r=rho(x,v);if(Math.abs(r)>=Math.abs(obs)-1e-12)extreme++;return}for(let j=i;j<v.length;j++){[v[i],v[j]]=[v[j],v[i]];recur(i+1);[v[i],v[j]]=[v[j],v[i]]}}recur(0);return {rho:obs,assignments:count,nominal_p:extreme/count}}
const scenarios={narrow_2019:rows.filter(x=>x.year===2019),wide_2019:rows.filter(x=>x.year===2019),pooled_2019:rows.filter(x=>x.year===2019),wide_2019_same_species:rows.filter(x=>x.year===2019&&x.sp==="S"),narrow_2019_same_species:rows.filter(x=>x.year===2019&&x.sp==="S"),narrow_all_no2013:rows.filter(x=>x.year!==2013),narrow_all_no2012SILB:rows.filter(x=>x.pop!=="SILB12")};
const tests=[];for(let [scenario,s] of Object.entries(scenarios)){const method=scenario.split("_")[0];for(let w of ["mean","pooled"])for(let response of ["loss","nightVsDay","relativeLoss"]){const x=s.map(r=>r.vis[method].share),y=s.map(r=>r.contrasts[w][response]);const r=rho(x,y);let loo=s.map((_,i)=>rho(x.filter((_,j)=>j!==i),y.filter((_,j)=>j!==i))).filter(x=>x!==null);tests.push({scenario,method,n:s.length,w,response,rho:r,exact:s.length<=7?exact(x,y):null,loo:[Math.min(...loo),Math.max(...loo)]})}}
return {counts:{longRows:long.length,wideRows:wide.length,fruitRows:fruit.length,popYears:rows.length,physicalSites:new Set(rows.map(x=>x.site)).size},rows,tests,scope:"Functional-group share (hawkmoth plus otherN), not timestamped nocturnal visits. Narrow/wide are simultaneous different observation scopes, not independent. Pooled counts reflect different spatial efforts; sensitivity only. 2019 seven sites, five C. sessiliflora; older site-year cases observational and different designs. Spearman nominal permutation under site exchangeability, not causal or multiplicity-adjusted. No water origin, predator or ALAN manipulation."}
}
console.log(JSON.stringify({source,...analyze(files)},null,2));
