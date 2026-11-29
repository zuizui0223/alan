import fs from 'node:fs';import crypto from 'node:crypto';
const sources={
  "boom": {
    "path": "database/alan_experiments/boom2020_sources/reported_arm_summaries.csv",
    "sha": "4db43895d1049674a97884056ffb3ec539dc1f15"
  },
  "giavi": {
    "path": "database/alan_experiments/giavi2020_sources/reported_field_coefficients.csv",
    "sha": "b13dab389266663449afe465531e9491075c428b"
  },
  "community": {
    "path": "database/alan_experiments/plant_sources/anic2022_community_units.csv",
    "sha": "c2a0f0e86045402057c717f78ca0337f07d2aec7"
  },
  "species": {
    "path": "database/alan_experiments/plant_sources/species_biomass_source_rows.csv",
    "sha": "dafff18b16c52e4078efd4266793ef25532fbc45"
  },
  "survival": {
    "path": "database/alan_experiments/plant_sources/species_survival_reconciliation.csv",
    "sha": "fb5a61bb22eeca234fddb31899a45b65ad4b1e97"
  }
};
const data={};for(const [k,{path,sha}] of Object.entries(sources)){const b=fs.readFileSync(path);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error('source mismatch '+k);data[k]=b.toString('utf8')}
function analyze(data){
const parse=s=>{let a=s.trim().split(/\r?\n/).map(l=>l.split(",")),h=a.shift();return a.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])))};
const mean=a=>a.reduce((s,v)=>s+v,0)/a.length;
const variance=a=>{const m=mean(a);return a.reduce((s,v)=>s+(v-m)**2,0)/(a.length-1)};
const boom=parse(data.boom),giavi=parse(data.giavi),community=parse(data.community),species=parse(data.species),survival=parse(data.survival);
if(boom.length!==16||giavi.length!==7||community.length!==54||species.length!==665||survival.length!==162)throw Error("source dimensions");
const arms=Object.fromEntries(Object.entries(Object.groupBy(boom,r=>r.treatment)).map(([k,v])=>[k,Object.fromEntries(v.map(r=>[r.endpoint,+r.mean]))]));
const B={};
const comp=x=>[x.flower_fruit_set,1-x.fruit_infestation,x.fertilized_ovules_uninfested_fruit];
for(const k of ["White","Green","Red"]){
const a=comp(arms[k]),b=comp(arms.Dark),logs=a.map((x,i)=>Math.log(x/b[i])),rr=logs.map(Math.exp);
const product=rr.reduce((s,v)=>s*v,1);
const names=["fruit_set","escape_from_infestation","fertilized_ovules_given_uninfested_fruit"];
const denom=logs.reduce((s,v)=>s+v,0);
const adverse=logs.map(x=>Math.max(0,-x)),sum=adverse.reduce((s,v)=>s+v,0);
// Exact factor reconstruction using printed arm averages; uncertainty only from rounding ±0.005.
const boundLo=a.reduce((s,x,i)=>s*(x-.005)/(b[i]+.005),1),boundHi=a.reduce((s,x,i)=>s*(x+.005)/(b[i]-.005),1);
B[k]={factor_rr:Object.fromEntries(names.map((n,i)=>[n,rr[i]])),factor_log_rr:Object.fromEntries(names.map((n,i)=>[n,logs[i]])),product_rr:product,published_seed_estimate_rr:arms[k].estimated_seeds_per_flower/arms.Dark.estimated_seeds_per_flower,rounding_only_bounds:[boundLo,boundHi],share_of_negative_log_terms:Object.fromEntries(names.map((n,i)=>[n,adverse[i]/sum])),counterfactual_restore_dark_infestation_rr:rr[0]*rr[2],counterfactual_restore_dark_conditional_fertilization_rr:rr[0]*rr[1],product_log_residual:Math.log(product)-Math.log(arms[k].estimated_seeds_per_flower/arms.Dark.estimated_seeds_per_flower)};
}
const gm=Object.fromEntries(giavi.filter(r=>r.species==="Silene latifolia").map(r=>[r.endpoint+"_"+r.contrast,{beta:+r.estimate,se:+r.se,p:r.reported_p}]));
const common=["Agrostis tenuis","Anthoxanthum odoratum","Hypochaeris radicata","Lotus pedunculatus"];
for(const sp of common){let q=species.filter(r=>r.species===sp);if(q.length!==54||q.some(r=>!(+r.total_g>0))||survival.filter(r=>r.species===sp).some(r=>r.status!=="agrees"||+r.surviving_mesocosms_S1!==6))throw Error("common support "+sp)}
const plots=community.map(r=>{const s=Object.fromEntries(species.filter(q=>q.mesocosm===r.mesocosm&&common.includes(q.species)).map(q=>[q.species,+q.total_g]));return {id:r.mesocosm,l:r.light,t:r.trophic,community:+r.total_biomass_g,lotus:s["Lotus pedunculatus"],anthoxanthum:s["Anthoxanthum odoratum"],other3:common.filter(k=>k!=="Lotus pedunculatus").reduce((sum,k)=>sum+s[k],0),sp:s}});
const cells={};for(const l of ["L1","L2","L3"])for(const t of ["T1","T2","T3"]){const z=plots.filter(r=>r.l===l&&r.t===t);if(z.length!==6)throw Error("cell");cells[l+t]=z}
const endpoints={community:["community"],lotus:["lotus"],anthoxanthum:["anthoxanthum"],lotus_relative_other3:["lotus","other3"],lotus_relative_anthoxanthum:["lotus","anthoxanthum"]};
function value(r,k){return r[k]}
function cellStat(arr,ends){const m=ends.map(k=>mean(arr.map(r=>value(r,k))));if(m.some(x=>!(x>0)))throw Error("mean");const w=ends.map((_,i)=>i===0?1:-1);
const est=m.reduce((s,v,i)=>s+w[i]*Math.log(v),0);const score=arr.map(r=>ends.reduce((s,k,i)=>s+w[i]*value(r,k)/m[i],0));return {log:est,var:variance(score)/arr.length,means:m}}
const tc=2.570581835636305;
function calc(l,ends,arrs){let cell={};for(const [k,a] of Object.entries(arrs))cell[k]=cellStat(a,ends);
const terms={direct:{[l+"T1"]:1,L1T1:-1},herbivore_modifier:{[l+"T2"]:1,L1T2:-1,[l+"T1"]:-1,L1T1:1},predator_modifier:{[l+"T3"]:1,L1T3:-1,[l+"T2"]:-1,L1T2:1},total_with_herbivores:{[l+"T2"]:1,L1T2:-1},total_with_herbivores_predators:{[l+"T3"]:1,L1T3:-1}};
const out={};
for(const [k,w] of Object.entries(terms)){const b=Object.entries(w).reduce((s,[j,v])=>s+v*cell[j].log,0),v=Object.entries(w).reduce((s,[j,x])=>s+x*x*cell[j].var,0);const h=tc*Math.sqrt(v);out[k]={lnRR:b,RR:Math.exp(b),reference_ci:[Math.exp(b-h),Math.exp(b+h)],variance:v};}
if(Math.abs(out.direct.lnRR+out.herbivore_modifier.lnRR+out.predator_modifier.lnRR-out.total_with_herbivores_predators.lnRR)>1e-10)throw Error("telescoping");
return {effects:out,cells:Object.fromEntries(Object.entries(cell).map(([k,v])=>[k,v.means]))}
}
const P={};for(const [ep,ends] of Object.entries(endpoints)){P[ep]={};for(const l of ["L2","L3"])P[ep][l]=calc(l,ends,cells)}
// Sensitivity: omit one physical mesocosm at a time from one cell, no pairing by letter.
for(const [ep,ends] of Object.entries(endpoints))for(const l of ["L2","L3"]){const a=[];for(const k of Object.keys(cells).filter(k=>k.startsWith(l)||k.startsWith("L1")))for(const r of cells[k]){const c={...cells,[k]:cells[k].filter(x=>x.id!==r.id)};a.push(calc(l,ends,c).effects)}
P[ep][l].leave_one_range=Object.fromEntries(Object.keys(a[0]).map(k=>[k,[Math.min(...a.map(x=>x[k].RR)),Math.max(...a.map(x=>x[k].RR))]]))}
return {boom:{arms,contrasts:B},giavi:{original_model_coefficients:gm,hold:"relative reproduction denominator and model link unresolved; no decomposition"},penryn:{n:54,cell_n:6,species_common:common,results:P},notes:"Boom factor decomposition is arithmetic of published rounded means, not an estimated causal mediated effect or confidence interval. Penryn log contrast decomposition concerns nested assigned trophic packages, not pure mediation; no pollination manipulation. Shared programme and controls."}
}
console.log(JSON.stringify(analyze(data),null,2));
