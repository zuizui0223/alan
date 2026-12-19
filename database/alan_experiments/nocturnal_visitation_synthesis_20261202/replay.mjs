// Run from repository root. No raw-data download; verify committed input bytes.
import fs from 'node:fs';
import crypto from 'node:crypto';
const inputs=[
  {
    "path": "database/alan_experiments/knop_sources/visitation_summary_primary.csv",
    "git_blob_sha": "23e149f43c09f134b07f5b4d5b69fa225002fd9f"
  },
  {
    "path": "database/alan_experiments/lu_sources/visitation_original_rows.csv",
    "git_blob_sha": "e2d28d9ba7e5e374fac98b85b53f9b687cf62813"
  },
  {
    "path": "database/alan_experiments/functional_compensation_20261201/diel_sensitivity.json",
    "git_blob_sha": "070cfb8fac2eaa5ecd120971316559297990d1da"
  }
];
const base_commit="97881a73b0fdf974516cb37c4ed5cde6e279458f";
function analyze(contents){
 const parse=s=>{const [h,...a]=s.trim().split(/\r?\n/).map(l=>l.split(","));if(a.some(r=>r.length!==h.length))throw Error("unexpected CSV shape");return a.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])))};
 const [k,l]=contents.slice(0,2).map(parse),prior=JSON.parse(contents[2]);const assert=(c,m)=>{if(!c)throw Error(m)};
 const mean=x=>x.reduce((a,b)=>a+b,0)/x.length,variance=z=>z.reduce((s,x)=>s+(x-mean(z))**2,0)/(z.length*(z.length-1));
 const t4=2.7764451051977987,t6=2.4469118487916806,t1=12.706204736432095;
 const K=k.find(r=>r.endpoint==="all_nocturnal_visits");assert(+K.n_lit===7&&+K.n_dark===7,"Knop n");
 const kl=Math.log(+K.mean_lit/+K.mean_dark),a=+K.se_lit/+K.mean_lit,b=+K.se_dark/+K.mean_dark;
 const kv=r=>a*a+b*b-2*r*a*b;
 const ci=(y,v,t)=>[Math.exp(y-t*Math.sqrt(v)),Math.exp(y+t*Math.sqrt(v))];
 const keys=new Map(),gs=["D","H","L","C","O"];assert(l.length===400,"Lu row count");
 for(const x of l){const k=[x.sampling_time,x.block,x.time,x.repeat].join("/");const z=keys.get(k)||{Lit:[],Unlit:[]};z[x.treatment].push(x);keys.set(k,z)}
 const unique=z=>z&&z.Lit.length===1&&z.Unlit.length===1,clean=z=>unique(z)&&[z.Lit[0],z.Unlit[0]].every(x=>gs.reduce((s,g)=>s+ +x[g+"_abundance"],0)===+x.abundance);
 function block(d,b,m){
 const entries=[...keys].filter(([k])=>k.startsWith(d+"/"+b+"/"));
 const filt=entries.filter(([k,z])=>m==="all_rows"||m==="unique_pairs"&&unique(z)||m==="clean_pairs"&&clean(z)||m==="clean_common_diel_keys"&&clean(z)&&clean(keys.get(k.replace(d,d==="Diurnal"?"Nocturnal":"Diurnal"))));
 const arm=t=>{const rows=filt.flatMap(([_,z])=>z[t]);assert(rows.length>0,"empty arm");return {n:rows.length,value:mean(rows.map(x=>+x.abundance))}};
 return {lit:arm("Lit"),dark:arm("Unlit")}
 }
 function estimate(z){const ml=mean(z.map(x=>x.lit.value)),md=mean(z.map(x=>x.dark.value));assert(ml>0&&md>0,"nonpositive arm");const y=Math.log(ml/md),inf=z.map(x=>x.lit.value/ml-x.dark.value/md);return {log_ratio:y,variance:variance(inf),ratio:Math.exp(y),ci95:ci(y,variance(inf),t4),influence:inf,lit:ml,dark:md}}
 function meta(y,v){const tau=Math.max(0,((kl-y)**2-kv(v.rho)-v.lu)/2);const w=[1/(kv(v.rho)+tau),1/(v.lu+tau)],m=(w[0]*kl+w[1]*y)/(w[0]+w[1]),q=w[0]*(kl-m)**2+w[1]*(y-m)**2,vm=Math.max(1,q)/(w[0]+w[1]);return {rho:v.rho,ratio:Math.exp(m),ci95:ci(m,vm,t1),tau2:tau,knop_variance:kv(v.rho),knop_ci95:ci(kl,kv(v.rho),t6)}}
 const modes=["all_rows","unique_pairs","clean_pairs","clean_common_diel_keys"];const out={};
 for(const mode of modes){
 const blocks=Object.fromEntries(["Diurnal","Nocturnal"].map(d=>[d,Array.from({length:5},(_,i)=>block(d,i+1,mode))]));
 const day=estimate(blocks.Diurnal),night=estimate(blocks.Nocturnal);
 for(const [d,e] of [["day",day],["night",night]])assert(Math.abs(e.ratio-prior.analyses[mode][d].effects.reported.ratio)<1e-10,"prior replay mismatch");
 const contrast=night.log_ratio-day.log_ratio,vi=variance(night.influence.map((x,i)=>x-day.influence[i]));
 const grid=Array.from({length:201},(_,i)=>meta(night.log_ratio,{rho:(i-100)/100,lu:night.variance}));
 out[mode]={counts:Object.fromEntries(Object.entries(blocks).map(([d,z])=>[d,z.map(x=>[x.lit.n,x.dark.n])])),day,night,night_over_day:{ratio:Math.exp(contrast),variance:vi,ci95:ci(contrast,vi,t4)},meta_grid:grid,meta_summary:{ratio_range:[Math.min(...grid.map(x=>x.ratio)),Math.max(...grid.map(x=>x.ratio))],ci_envelope:[Math.min(...grid.map(x=>x.ci95[0])),Math.max(...grid.map(x=>x.ci95[1]))],selected_rho:grid.filter(x=>[-1,-.5,0,.5,1].includes(x.rho)),all_upper_below_one:grid.every(x=>x.ci95[1]<1)}};
 }
 return {knop:{ratio:Math.exp(kl),log_ratio:kl,variance_bounds:[kv(1),kv(-1)],ci95_worst_covariance:ci(kl,kv(-1),t6),n_pairs:7},lu_n_pairs:5,analyses:out,scope:"Post-hoc two-programme nocturnal flower-contact sensitivity only; Knop pooled meadow counts with minor effort differences, missing paired covariance; Lu 20-minute source sessions with unresolved night coding. Distinct sites/programmes. No formal eligibility change, moisture moderator, or reproduction effect. Correlation grid is a sensitivity, not estimated covariance. Intervals conditional on delta approximation."}
}
const contents=inputs.map(({path,git_blob_sha})=>{const b=fs.readFileSync(path);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==git_blob_sha)throw Error('Input changed: '+path);return b.toString('utf8')});
console.log(JSON.stringify({base_commit,inputs,...analyze(contents)},null,2));
