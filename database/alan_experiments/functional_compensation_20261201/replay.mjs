// Recompute the post-hoc diagnostic from committed source-derived tables.
// Run at repository root: node database/alan_experiments/functional_compensation_20261201/replay.mjs
import fs from 'node:fs';
import crypto from 'node:crypto';
const inputs=[
  {
    "path": "database/alan_experiments/giavi_sources/giavi2021_pair_arm_means.csv",
    "git_blob_sha": "920f9e6fd7aaa0178413c7ebdccef1062ac24c7c"
  },
  {
    "path": "database/alan_experiments/lu_sources/visitation_original_rows.csv",
    "git_blob_sha": "e2d28d9ba7e5e374fac98b85b53f9b687cf62813"
  },
  {
    "path": "database/alan_experiments/boom2020_sources/reported_arm_summaries.csv",
    "git_blob_sha": "4db43895d1049674a97884056ffb3ec539dc1f15"
  },
  {
    "path": "database/alan_experiments/lu_jpe_sources/table_S4b.csv",
    "git_blob_sha": "c8dd4ebd618e0fa679a4686acfe4cb6a280c2f47"
  }
];
const base_commit="23f35623462287c686cfb878bffab94318a5696a";
function analyze(contents){
 const parse=s=>{const [head,...rows]=s.trim().split(/\r?\n/).map(l=>l.split(",").map(x=>x.replace(/^"|"$/g,"")));if(rows.some(r=>r.length!==head.length))throw Error("unexpected CSV shape");return rows.map(r=>Object.fromEntries(head.map((k,i)=>[k,r[i]])))};
 const [g,l,b,p]=contents.map(parse);const assert=(c,m)=>{if(!c)throw Error(m)};
 const mean=a=>a.reduce((x,y)=>x+y,0)/a.length;
 const metrics=["D","H","C","DHC"];
 const groups={};for(const r of g){const k=r.site+"_"+r.treatment;groups[k]??={};groups[k][({Diptera:"D",Hymenoptera:"H",Coleoptera:"C",all_three_orders:"DHC"})[r.insect_group]]=+r.dVis}
 assert(g.length===48&&Object.keys(groups).length===12,"Giavi units");
 for(const v of Object.values(groups))assert(Math.abs(v.D+v.H+v.C-v.DHC)<1e-9,"Giavi sums");
 const giavi=Array.from({length:6},(_,i)=>({lit:groups[`${i+1}_T`],dark:groups[`${i+1}_C`]}));
 const pairs={};const day=l.filter(r=>r.sampling_time==="Diurnal");const guilds=["D","H","L","C","O"];const bad=r=>guilds.reduce((s,k)=>s+ +r[k+"_abundance"],0)!==+r.abundance;
 for(const r of day){const k=[r.block,r.time,r.repeat].join("_");pairs[k]??={};assert(!pairs[k][r.treatment],"duplicate daytime key");pairs[k][r.treatment]=r}
 assert(l.length===400&&day.length===200&&Object.keys(pairs).length===100&&Object.values(pairs).every(x=>x.Lit&&x.Unlit),"balanced day pairs");
 function lu(clean){const units=[];const counts=[];for(let block=1;block<=5;block++){let x=Object.values(pairs).filter(z=>+z.Lit.block===block);if(clean)x=x.filter(z=>!bad(z.Lit)&&!bad(z.Unlit));counts.push(x.length);assert(x.length>0,"empty block");const arm=t=>{let v={};for(const k of ["D","H","C"])v[k]=mean(x.map(z=>+z[t][k+"_abundance"]));v.DHC=v.D+v.H+v.C;return v};units.push({lit:arm("Lit"),dark:arm("Unlit")})}return {units,counts}}
 function effects(units){const n=units.length;const ml={},md={},inf={},y={};for(const k of metrics){ml[k]=mean(units.map(u=>u.lit[k]));md[k]=mean(units.map(u=>u.dark[k]));assert(ml[k]>0&&md[k]>0,"zero mean");y[k]=Math.log(ml[k]/md[k]);inf[k]=units.map(u=>u.lit[k]/ml[k]-u.dark[k]/md[k])}
 const stats=(est,z)=>{const v=z.reduce((a,q)=>a+(q-mean(z))**2,0)/(n*(n-1));const t=n===5?2.7764451051977987:2.570581835636314;return {log_ratio:est,variance:v,ratio:Math.exp(est),ci95:[Math.exp(est-t*Math.sqrt(v)),Math.exp(est+t*Math.sqrt(v))]}};const out={n,mean_lit:ml,mean_dark:md};for(const k of metrics)out[k]=stats(y[k],inf[k]);out.D_over_H=stats(y.D-y.H,inf.D.map((v,i)=>v-inf.H[i]));return out}
 const all=lu(false),clean=lu(true);const e={giavi:effects(giavi),lu_all:effects(all.units),lu_clean:effects(clean.units)};
 function meta(a,b){const tau=Math.max(0,((a.log_ratio-b.log_ratio)**2-a.variance-b.variance)/2);const w=[1/(a.variance+tau),1/(b.variance+tau)],m=(w[0]*a.log_ratio+w[1]*b.log_ratio)/(w[0]+w[1]);const q=w[0]*(a.log_ratio-m)**2+w[1]*(b.log_ratio-m)**2;const se=Math.sqrt(Math.max(1,q)/(w[0]+w[1]));const h=12.706204736432095*se;return {ratio:Math.exp(m),ci95:[Math.exp(m-h),Math.exp(m+h)],tau2:tau}}
 const diagnostic={};for(const k of ["DHC","D_over_H"])diagnostic[k]={all:meta(e.giavi[k],e.lu_all[k]),clean:meta(e.giavi[k],e.lu_clean[k])};
 assert(b.length===16&&p.length===12,"published table sizes");
 const arms={};for(const r of b){arms[r.treatment]??={};arms[r.treatment][r.endpoint]=+r.mean}const base=arms.Dark;const seed=[];for(const t of ["Dark","White","Green","Red"]){const a=arms[t],f=a.flower_fruit_set,s=1-a.fruit_infestation,q=a.fertilized_ovules_uninfested_fruit;seed.push({treatment:t,intact_capsules_per_exposed_flower_product:f*s,relative_intact_capsule_product:f*s/(base.flower_fruit_set*(1-base.fruit_infestation)),seed_product_ratio:f*s*q/(base.flower_fruit_set*(1-base.fruit_infestation)*base.fertilized_ovules_uninfested_fruit),log_components:[Math.log(f/base.flower_fruit_set),Math.log(s/(1-base.fruit_infestation)),Math.log(q/base.fertilized_ovules_uninfested_fruit)],reported_estimated_seeds:a.estimated_seeds_per_flower})}
 let species="",response="";const tab={};for(const r of p){species=r.Species||species;response=r.Response||response;tab[species+"|"+response]??={};assert(r.Contrast==="Unlit - Lit","unexpected contrast");tab[species+"|"+response][r["Pollination treatment"]]={beta:-Number(r.Estimate),se:Number(r.SE)}}
 const access=[];for(const [key,a] of Object.entries(tab)){for(const [u,v] of [["Diurnal","Nocturnal"],["Open","Nocturnal"]]){const est=a[u].beta-a[v].beta;const se_max=a[u].se+a[v].se;access.push({species_response:key,contrast:`${u}_minus_${v}`,estimate:est,max_se:se_max,normal_95_worst_covariance:[est-1.95996398454*se_max,est+1.95996398454*se_max]})}}
 assert(clean.counts.reduce((a,b)=>a+b,0)===80,"clean support changed");
 return {daytime_audit:{source_rows:day.length,bad_lit:day.filter(r=>r.treatment==="Lit"&&bad(r)).length,bad_dark:day.filter(r=>r.treatment==="Unlit"&&bad(r)).length,paired_sessions_all:all.counts,paired_sessions_clean:clean.counts},daytime_effects:e,two_programme_diagnostic_not_final_meta:diagnostic,boom_arm_products_descriptive_only:seed,lu_jpe_covariance_bounds_conditional_normal_approximation:access}
}
const contents=inputs.map(({path,git_blob_sha})=>{const bytes=fs.readFileSync(path);const sha=crypto.createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex');if(sha!==git_blob_sha)throw Error('Input changed: '+path);return bytes.toString('utf8')});
const result={base_commit,inputs,...analyze(contents)};
console.log(JSON.stringify(result,null,2));
