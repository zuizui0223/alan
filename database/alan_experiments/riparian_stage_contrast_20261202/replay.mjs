// Same-unit post-hoc response contrasts, not independent meta effects.
import fs from 'node:fs';
import crypto from 'node:crypto';
const inputs=[
  {
    "path": "database/alan_experiments/parkinson_independent/unit_values.csv",
    "git_blob_sha": "bcd72974776d1e3f46056bab525aa98eb3813f85"
  },
  {
    "path": "database/alan_experiments/effects_computed.csv",
    "git_blob_sha": "47b3c6ccc040503070477c60a578918675f4069d"
  },
  {
    "path": "database/alan_experiments/effect_covariance.csv",
    "git_blob_sha": "150ceac449ff4d199c966e8d1fb840a6b4d76765"
  }
];
const base_commit="23f35623462287c686cfb878bffab94318a5696a";
function analyze(contents){
 const parse=s=>{const [h,...r]=s.trim().split(/\r?\n/).map(l=>l.split(","));if(r.some(x=>x.length!==h.length))throw Error("CSV shape");return r.map(x=>Object.fromEntries(h.map((k,i)=>[k,x[i]])))};
 const [raw,ef,cv]=contents.map(parse);
 const ids=["aquatic_pan","terrestrial_pan","spider_final","prey_final","spider_mean_3dates","prey_in_web_mean_3dates"];
 const mean=a=>a.reduce((s,v)=>s+v,0)/a.length;const assert=(a,m)=>{if(!a)throw Error(m)};
 const rows=raw.map(r=>({id:+r.mesocosm_id,lit:r.treatment==="ALAN",...Object.fromEntries(ids.map(k=>[k,+r["P2020_"+k]]))})).map(r=>({...r,total_pan:r.aquatic_pan+r.terrestrial_pan}));
 assert(rows.length===20&&new Set(rows.map(r=>r.id)).size===20&&raw.every(r=>["ALAN","no ALAN"].includes(r.treatment)),"unit support");
 const arms=[rows.filter(r=>r.lit),rows.filter(r=>!r.lit)];assert(arms.every(r=>r.length===10),"arms");
 const keys=[...ids,"total_pan"];
 const point=(a,b,k)=>Math.log(mean(a.map(r=>r[k]))/mean(b.map(r=>r[k])));
 const covariance=(a,b)=>arms.reduce((tot,rs)=>{const ma=mean(rs.map(r=>r[a])),mb=mean(rs.map(r=>r[b]));return tot+rs.reduce((s,r)=>s+(r[a]-ma)*(r[b]-mb),0)/(rs.length*(rs.length-1)*ma*mb)},0);
 for(const k of ids){assert(Math.abs(point(...arms,k)-Number(ef.find(r=>r.effect_id==="P2020_"+k).lnRR))<1e-10,"existing effect "+k);for(const j of ids){const c=cv.find(r=>r.effect_id_1==="P2020_"+k&&r.effect_id_2==="P2020_"+j);assert(Math.abs(covariance(k,j)-Number(c.sampling_covariance))<1e-10,"existing covariance")}}
 const specs=[
 ["same_date_web_vs_total_pan","prey_final","total_pan"],["same_date_spider_vs_total_pan","spider_final","total_pan"],
 ["same_date_web_vs_aquatic_pan","prey_final","aquatic_pan"],["same_date_spider_vs_aquatic_pan","spider_final","aquatic_pan"],
 ["same_date_web_vs_terrestrial_pan","prey_final","terrestrial_pan"],["same_date_web_vs_spider","prey_final","spider_final"],
 ["three_dates_web_vs_total_pan","prey_in_web_mean_3dates","total_pan"],["three_dates_spider_vs_total_pan","spider_mean_3dates","total_pan"],["three_dates_web_vs_spider","prey_in_web_mean_3dates","spider_mean_3dates"],["aquatic_vs_terrestrial_pan","aquatic_pan","terrestrial_pan"]
 ];
 let state=20261202;const rng=()=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return state/4294967296};
 const B=19999,draws=Object.fromEntries(specs.map(([k])=>[k,[]]));
 for(let i=0;i<B;i++){const [a,b]=arms.map(rs=>Array.from({length:10},()=>rs[Math.floor(rng()*10)]));const ps=Object.fromEntries(keys.map(k=>[k,point(a,b,k)]));for(const [k,x,y] of specs){const v=ps[x]-ps[y];if(Number.isFinite(v))draws[k].push(Math.exp(v))}}
 const quant=(a,p)=>{const k=(a.length-1)*p,i=Math.floor(k);return a[i]+(a[Math.min(i+1,a.length-1)]-a[i])*(k-i)};
 const results=specs.map(([label,x,y])=>{const est=point(...arms,x)-point(...arms,y),v=covariance(x,x)+covariance(y,y)-2*covariance(x,y),h=1.95996398454*Math.sqrt(v),t=2.26215716274*Math.sqrt(v);const d=draws[label].sort((a,b)=>a-b);const loo=rows.map(r=>{const a=arms[0].filter(z=>z.id!==r.id),b=arms[1].filter(z=>z.id!==r.id);return Math.exp(point(a,b,x)-point(a,b,y))});return {label,numerator:x,denominator:y,ratio_of_responses:Math.exp(est),log_ratio:est,delta_variance:v,covariance:covariance(x,y),normal95:[Math.exp(est-h),Math.exp(est+h)],t9_sensitivity95:[Math.exp(est-t),Math.exp(est+t)],joint_stratified_bootstrap95:[quant(d,.025),quant(d,.975)],valid_draws:d.length,leave_one_mesocosm_range:[Math.min(...loo),Math.max(...loo)]}});
 return {units:20,lit:10,dark:10,reproduced_existing_effects:6,reproduced_existing_covariances:36,bootstrap_draws:B,endpoint_responses:Object.fromEntries(keys.map(k=>[k,{lit_mean:mean(arms[0].map(r=>r[k])),control_mean:mean(arms[1].map(r=>r[k])),ratio:Math.exp(point(...arms,k))}])),results,scope:"One marginal light contrast in one 20-mesocosm experiment. Fish allocation unresolved; distinct sampling/measurement processes, pan capture vs web standing stock, no inferred capture probability or mediation. Three-date means compared to one overnight pan sample are temporal sensitivity only. All contrasts exploratory and dependent; no multiplicity-adjusted confirmatory claims."}
}
const contents=inputs.map(({path,git_blob_sha})=>{const b=fs.readFileSync(path);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==git_blob_sha)throw Error('Input changed: '+path);return b.toString('utf8')});
console.log(JSON.stringify({base_commit,inputs,...analyze(contents)},null,2));
