import fs from 'node:fs';import crypto from 'node:crypto';
const sources={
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
};const raw={};for(const [k,{path,sha}] of Object.entries(sources)){const b=fs.readFileSync(path);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error('source mismatch');raw[k]=b.toString('utf8')}
function analyze(raw){
const csv=s=>{const a=s.trim().split(/\r?\n/).map(r=>r.split(",")),h=a.shift();return a.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])))};
const c=csv(raw.community),s=csv(raw.species),sv=csv(raw.survival),common=["Agrostis tenuis","Anthoxanthum odoratum","Hypochaeris radicata","Lotus pedunculatus"];
if(c.length!==54||s.length!==665||sv.length!==162||new Set(c.map(r=>r.mesocosm)).size!==54)throw Error("source");
for(const sp of common){const a=s.filter(r=>r.species===sp),b=sv.filter(r=>r.species===sp);if(a.length!==54||new Set(a.map(r=>r.mesocosm)).size!==54||a.some(r=>!(+r.total_g>0))||b.length!==9||b.some(r=>r.status!=="agrees"||+r.surviving_mesocosms_S1!==6))throw Error("coverage "+sp)}
const mean=x=>x.reduce((a,b)=>a+b,0)/x.length,variance=x=>{let m=mean(x);return x.reduce((a,b)=>a+(b-m)**2,0)/(x.length-1)};
const rows=c.map(r=>{let x=s.filter(v=>v.mesocosm===r.mesocosm&&common.includes(v.species));if(x.some(v=>v.light!==r.light||v.trophic!==r.trophic))throw Error("treatment mismatch");let m=Object.fromEntries(x.map(v=>[v.species,+v.total_g]));return{id:r.mesocosm,cell:r.light+r.trophic,community:+r.total_biomass_g,lotus:m[common[3]],other3:common.slice(0,3).reduce((a,k)=>a+m[k],0),anthoxanthum:m[common[1]]}});
const cells=Object.groupBy(rows,r=>r.cell);if(Object.keys(cells).length!==9||Object.values(cells).some(a=>a.length!==6))throw Error("cell");
const keys=["L1T1","L2T1","L3T1","L1T2","L2T2","L3T2","L1T3","L2T3","L3T3"];
const endpoints={community:["community"],lotus:["lotus"],lotus_relative_other3:["lotus","other3"],lotus_relative_anthoxanthum:["lotus","anthoxanthum"]};
const weight=(v,w)=>v.map((x,i)=>x+w[i]),neg=v=>v.map(x=>-x);
function w(t,type){return keys.map(k=>k.endsWith(t)?(type==="average"?(k.startsWith("L1")?-1:.5):type==="amber_minus_white"?(k.startsWith("L2")?1:k.startsWith("L3")?-1:0):0):0)}
function stats(a,ends){let m=ends.map(k=>mean(a.map(x=>x[k]))),sign=ends.map((_,i)=>i===0?1:-1);if(m.some(x=>x<=0))throw Error("nonpositive");return{b:m.reduce((v,x,i)=>v+sign[i]*Math.log(x),0),v:variance(a.map(r=>ends.reduce((v,k,i)=>v+sign[i]*r[k]/m[i],0)))/a.length}}
function evaluate(cells,ends){let q=keys.map(k=>stats(cells[k],ends));let a=w("T1","average"),b=w("T2","average"),c=w("T3","average"),d=w("T1","amber_minus_white"),e=w("T2","amber_minus_white"),f=w("T3","amber_minus_white");
const W={direct:a,herbivore_modifier:weight(b,neg(a)),predator_modifier:weight(c,neg(b)),total_H:b,total_HP:c,amber_minus_white_direct:d,amber_minus_white_H_modifier:weight(e,neg(d)),amber_minus_white_P_modifier:weight(f,neg(e)),amber_minus_white_total_HP:f};
const cov=(x,y)=>x.reduce((v,k,i)=>v+k*y[i]*q[i].v,0);
const out={};for(const [k,v] of Object.entries(W)){let b=v.reduce((s,x,i)=>s+x*q[i].b,0),se=Math.sqrt(cov(v,v)),h=2.570581835636305*se;out[k]={rr:Math.exp(b),log:b,variance:se**2,ci:[Math.exp(b-h),Math.exp(b+h)]}}
if(Math.abs(out.direct.log+out.herbivore_modifier.log+out.predator_modifier.log-out.total_HP.log)>1e-10)throw Error("identity");
return{effects:out,covariance:Object.fromEntries(Object.entries(W).map(([k,v])=>[k,Object.fromEntries(Object.entries(W).map(([j,u])=>[j,cov(v,u)]))]))}
}
const result={};for(const [ep,ends] of Object.entries(endpoints)){let q=evaluate(cells,ends),loo=[];for(const r of rows){let cell={...cells,[r.cell]:cells[r.cell].filter(x=>x.id!==r.id)};loo.push(evaluate(cell,ends).effects)}q.leave_one_range=Object.fromEntries(Object.keys(q.effects).map(k=>[k,[Math.min(...loo.map(x=>x[k].rr)),Math.max(...loo.map(x=>x[k].rr))]]));result[ep]=q}
return{n:rows.length,common_species:common,unit:"independent mesocosm; dark cells shared between colors; equal-weight average of two log effects, not independent treatments or studies",keys,results:result}}
console.log(JSON.stringify(analyze(raw),null,2));
