// Node >=22; run from repository root. All source blobs verified.
import fs from 'node:fs';import crypto from 'node:crypto';import zlib from 'node:zlib';
const paths={
  "macro": "results/all_species_forest/decline_traits/moisture_evidence.csv.gz",
  "pen": "database/alan_experiments/plant_sources/species_biomass_source_rows.csv",
  "surv": "database/alan_experiments/plant_sources/species_survival_reconciliation.csv",
  "lizard": "database/alan_experiments/grassland_sources/final_plot_materials.csv",
  "cross": "database/alan_experiments/grassland_sources/plant_taxon_crosswalk.csv",
  "moist": "database/alan_experiments/site_context/plant_species_moisture.csv",
  "xiao": "database/alan_experiments/herbivory_validation_20261129/xiao/pots.csv"
};
const hashes={
  "macro": "72ee46c92794d4bb70069b043e0afd3f349c09d4",
  "pen": "dafff18b16c52e4078efd4266793ef25532fbc45",
  "surv": "fb5a61bb22eeca234fddb31899a45b65ad4b1e97",
  "lizard": "c9309dc248febbfa0502561c5038e06d73457f3b",
  "cross": "8f259b86bfc50593b320369017b5b720f585c246",
  "moist": "ecc8d922731b4ae48f2def50a160579bb02ddfe2",
  "xiao": "8a76b03a9645dca940c10642d37ab5b94887b695"
};
const data={};for(const [k,p] of Object.entries(paths)){const b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==hashes[k])throw Error('Source mismatch '+k);data[k]=(k==='macro'?zlib.gunzipSync(b):b).toString('utf8');}
function analyze(data){
const parse=s=>{const rows=s.trim().split(/\r?\n/).map(x=>x.split(",")),h=rows.shift();return rows.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])))};
const mean=a=>a.reduce((s,v)=>s+v,0)/a.length,group=(a,f)=>Object.groupBy(a,f);
const macro=parse(data.macro),moist=parse(data.moist),raw=parse(data.pen),surv=parse(data.surv),cross=parse(data.cross),grass=parse(data.lizard),xiao=parse(data.xiao);if(macro.length!==3901||raw.length!==665||grass.length!==30||xiao.length!==288)throw Error("counts");
function lookup(s){const m=macro.filter(r=>r.species===s),e=moist.filter(r=>r.source_species===s);const vals=[...m.filter(r=>r.indicator!==""&&Number.isFinite(+r.indicator)).map(r=>({v:+r.indicator,source:"frozen_macro"})),...e.filter(r=>r.EIV_MOIST!==""&&Number.isFinite(+r.EIV_MOIST)).map(r=>({v:+r.EIV_MOIST,source:"existing_exact_EIV"}))];const unique=[...new Set(vals.map(r=>r.v))];return {species:s,F:unique.length===1&&m.length<=1&&e.length<=1?unique[0]:null,macro_status:m.length===1?m[0].candidate:null,source:vals.map(r=>r.source).join("+"),macro_matches:m.length,conflict:unique.length>1}}
const ps=[...new Set(raw.map(r=>r.species))].map(lookup);const ls=cross.filter(r=>r.taxon_status==="species_as_reported").map(r=>({...lookup(r.source_species),material:r.material}));const xs=[...new Set(xiao.map(r=>r.species.split(" ").slice(0,2).join(" ")))].map(lookup);
const pk=ps.filter(r=>r.F!==null).map(r=>r.species);const f=Object.fromEntries(ps.map(r=>[r.species,r.F]));
const plot=Object.entries(group(raw,r=>r.mesocosm)).map(([id,v])=>({id,light:v[0].light,trophic:v[0].trophic,...Object.fromEntries(v.map(r=>[r.species,+r.total_g]))}));
const cases=[];const support=[];
for(const t of ["T1","T2","T3"])for(const l of ["L2","L3"]){
 const a=plot.filter(r=>r.trophic===t&&r.light===l),b=plot.filter(r=>r.trophic===t&&r.light==="L1");
 const cells=pk.map(s=>{const av=a.filter(r=>s in r).map(r=>r[s]),bv=b.filter(r=>s in r).map(r=>r[s]);return {s,F:f[s],n_lit:av.length,n_dark:bv.length,rr:av.length&&bv.length&&mean(bv)>0?mean(av)/mean(bv):null,source_conflict:surv.filter(r=>r.species===s&&r.trophic===t&&[l,"L1"].includes(r.light)).some(r=>r.status!=="agrees")}}); 
 const commonA=a.filter(r=>pk.every(s=>s in r)),commonB=b.filter(r=>pk.every(s=>s in r)); const complete=pk.filter(s=>a.every(r=>s in r)&&b.every(r=>s in r)&&!cells.find(r=>r.s===s).source_conflict);
 const fit=(ss,aa,bb)=>{if(ss.length<2||aa.length<3||bb.length<3)return null;const fs=ss.map(s=>f[s]),fm=mean(fs),den=fs.reduce((sum,v)=>sum+(v-fm)**2,0);if(den===0)return null;const w=fs.map(v=>(v-fm)/den),am=ss.map(s=>mean(aa.map(r=>r[s]))),bm=ss.map(s=>mean(bb.map(r=>r[s])));if([...am,...bm].some(v=>!(v>0)))return null;const logs=am.map((v,i)=>Math.log(v/bm[i])),beta=logs.reduce((sum,v,i)=>sum+v*w[i],0);const sc=(p,m)=>p.map(r=>ss.reduce((sum,s,i)=>sum+w[i]*r[s]/m[i],0));const vm=a=>a.reduce((sum,v)=>sum+(v-mean(a))**2,0)/(a.length-1)/a.length;const se=Math.sqrt(vm(sc(aa,am))+vm(sc(bb,bm)));const df=Math.min(aa.length,bb.length)-1,tcrit={2:4.30265273,3:3.18244631,4:2.77644511,5:2.57058184}[df];return {species:ss,n_lit:aa.length,n_dark:bb.length,beta,rr_per_F:Math.exp(beta),reference_interval:[Math.exp(beta-tcrit*se),Math.exp(beta+tcrit*se)],species_rr:ss.map((s,i)=>[s,Math.exp(logs[i])])}};
 const all=pk.every(s=>!cells.find(r=>r.s===s).source_conflict)?fit(pk,commonA,commonB):null;
 const strict=fit(complete,a,b);
 cases.push({t,l,conditional_species:cells,all_scored_common_plot_counts:[commonA.length,commonB.length],all_scored_common:all,complete_arm_species:complete,complete_arm_fit:strict});
}
const g=Object.entries(group(grass,r=>r.Light)).map(([arm,v])=>({arm,n:v.length,scored:ls.filter(r=>r.F!==null).map(r=>({s:r.species,F:r.F,mean:mean(v.map(x=>+x[r.material])),positive:v.filter(x=>+x[r.material]>0).length}))}));
return {penryn_traits:ps,lizard_traits:ls,xiao_traits:xs,penryn:cases,lizard:g};
}
console.log(JSON.stringify({source_blobs:hashes,...analyze(data)},null,2));
