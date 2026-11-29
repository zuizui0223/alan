// node scripts/analysis/alan_castilleja_diel_access_20261129.mjs Cast_pollExclData_submission20240310.csv
// Source https://github.com/KWenzell/Castilleja_sessiliflora_exclusion
import fs from 'node:fs';
import {createHash} from 'node:crypto';
const b=fs.readFileSync(process.argv[2]);
if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='85491786cd9381120bea598b9a9d73ae08acd5ad')throw Error('source blob changed');
function analyze(raw){
 const [hdr,...lines]=raw.trim().split(/\r?\n/),h=hdr.split(",");
 const rows=lines.map(l=>{const v=l.split(",");if(v.length!==h.length)throw Error("unexpected CSV");return Object.fromEntries(h.map((k,i)=>[k,v[i]]))});
 const mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
 const med=a=>{let x=[...a].sort((a,b)=>a-b);return(x[(x.length-1)>>1]+x[x.length>>1])/2};
 const p=new Map();
 for(const r of rows){const F=+r.nFlrs,Y=+r.nFrts;if(!Number.isInteger(F)||!Number.isInteger(Y)||F<=0||Y<0||Y>F||Math.abs(Y/F-+r.frtSet)>1e-7)throw Error("bad count");const k=r.pop+"_"+r.year;const g=p.get(k)??{pop:r.pop,year:r.year,site:r.pop.replace(/^SILB(12|13)$/,"SILB"),corL:r.corL,period:r.majorPollPeriod,sp:r.sp,rows:[],plants:new Map()};p.set(k,g);if(g.corL!==r.corL||g.period!==r.majorPollPeriod||g.sp!==r.sp)throw Error("metadata mismatch");g.rows.push(r);const u=g.plants.get(r.plantID)??{};g.plants.set(r.plantID,u);const z=u[r.trt_Open]??{n:0,F:0,Y:0};u[r.trt_Open]=z;z.n++;z.F+=F;z.Y+=Y}
 function metrics(a){const D=a.day,N=a.night,O=a.open,B=a.bagged??null;return {D,N,O,B,day_retention:D/O,night_retention:N/O,night_increment:O-D,night_increment_relative:(O-D)/O,both_minus_best:O-Math.max(D,N),both_minus_best_relative:(O-Math.max(D,N))/O,interaction:B===null?null:O-D-N+B,interaction_relative:B===null?null:(O-D-N+B)/O}}
 const all=[...p.values()].map(g=>{
  const arms=[...new Set(g.rows.map(x=>x.trt_Open))].sort(),vals=[...g.plants.values()];
  const support=Object.fromEntries(arms.map(a=>{const q=vals.filter(x=>x[a]).map(x=>x[a]);return [a,{plants:q.length,records:q.reduce((s,x)=>s+x.n,0),F:q.reduce((s,x)=>s+x.F,0),Y:q.reduce((s,x)=>s+x.Y,0),plant_equal:mean(q.map(x=>x.Y/x.F)),flower_pooled:q.reduce((s,x)=>s+x.Y,0)/q.reduce((s,x)=>s+x.F,0),row_equal:mean(g.rows.filter(x=>x.trt_Open===a).map(x=>+x.nFrts/+x.nFlrs))}]}));
  const complete=vals.filter(x=>arms.every(a=>x[a]));
  const matched=complete.length?metrics(Object.fromEntries(arms.map(a=>[a,mean(complete.map(x=>x[a].Y/x[a].F))]))):null;
  const pair=arms.includes("bagged")?complete.map(x=>["open","day","night","bagged"].map(a=>x[a].Y/x[a].F)).map(([O,D,N,B])=>O-D-N+B):[];
  const pairs=pair.length>1?{n:pair.length,mean:mean(pair),se:Math.sqrt(pair.reduce((s,x)=>s+(x-mean(pair))**2,0)/(pair.length*(pair.length-1))),positive:pair.filter(x=>x>0).length,negative:pair.filter(x=>x<0).length,zero:pair.filter(x=>x===0).length,loo:[Math.min(...pair.map((_,i)=>mean(pair.filter((_,j)=>i!==j)))),Math.max(...pair.map((_,i)=>mean(pair.filter((_,j)=>i!==j))))]}:null;
  if(pairs){const t=pair.length===18?2.109816:pair.length===3?4.302653:null;pairs.nominal_t95=t?[pairs.mean-t*pairs.se,pairs.mean+t*pairs.se]:null}
  return {pop:g.pop,site:g.site,year:g.year,corL:g.corL,period:g.period,sp:g.sp,rows:g.rows.length,unique_plants:vals.length,arms:support,complete_plants:complete.length,matched,paired_additivity:pairs,by_weight:Object.fromEntries(["plant_equal","flower_pooled","row_equal"].map(w=>[w,metrics(Object.fromEntries(arms.map(a=>[a,support[a][w]])))]))};
 });
 const groups=[];
 for(const w of ["plant_equal","flower_pooled","row_equal"]){
  for(const filter of ["all","same_species_S","2019_only"]){
   const s=all.filter(x=>filter==="all"||filter==="same_species_S"&&x.sp==="S"||filter==="2019_only"&&x.year==="2019");
   for(const key of ["long_nocturnal","long_diurnal","short_nocturnal","short_diurnal"]){
    const q=s.filter(x=>x.corL+"_"+x.period===key);if(!q.length)continue;
    groups.push({weight:w,filter,key,n_pop_year:q.length,n_sites:new Set(q.map(x=>x.site)).size,median_D_over_O:med(q.map(x=>x.by_weight[w].day_retention)),median_N_over_O:med(q.map(x=>x.by_weight[w].night_retention)),median_night_increment_relative:med(q.map(x=>x.by_weight[w].night_increment_relative)),both_exceeds_best:q.filter(x=>x.by_weight[w].both_minus_best>0).length});
   }
  }
 }
 return {source:"10.1002/ece3.11443; Cast_pollExclData_submission20240310.csv",source_blob:"85491786cd9381120bea598b9a9d73ae08acd5ad",row_count:rows.length,pop_years:all.length,physical_sites:new Set(all.map(x=>x.site)).size,within_site_grouping:"SILB12 and SILB13 same site; do not count as independent programmes.",rows:all,groups,limitations:"No ALAN manipulation. 2019 random assignment at plant level; 2012/13 paper describes within-plant stem treatment, but SILB13 has no complete four-arm IDs. Aggregate stems by counts within plant/arm; complete-case comparisons condition on measured arms. No imputed bagged control for 2019. Population/year dominance label is observational; no causal effect of visitor composition or corolla length. Nominal paired t intervals are exploratory, not robust multiplicity-adjusted. No new formal ALAN meta-analysis inclusion."}
}
console.log(JSON.stringify(analyze(b.toString('utf8')),null,2));
