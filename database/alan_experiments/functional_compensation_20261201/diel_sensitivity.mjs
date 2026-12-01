// Post-hoc sensitivity only; no new programme or approved meta estimate.
// Run at repository root: node database/alan_experiments/functional_compensation_20261201/diel_sensitivity.mjs
import fs from 'node:fs';
import crypto from 'node:crypto';
const inputs=[
  {
    "path": "database/alan_experiments/lu_sources/visitation_original_rows.csv",
    "git_blob_sha": "e2d28d9ba7e5e374fac98b85b53f9b687cf62813"
  },
  {
    "path": "database/alan_experiments/functional_compensation_20261201/results.json",
    "git_blob_sha": "2871d9d2bc5fcf4f49af611dfb3d996c57add08a"
  }
];
const base_commit="d95c27775c579699095efd75444f78ad79f54d6c";
function nightDay(s,prev){
 const [h,...lines]=s.trim().split(/\r?\n/).map(x=>x.split(","));
 const rows=lines.map(a=>Object.fromEntries(h.map((k,i)=>[k,a[i]])));
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const gs=["D","H","L","C","O"],met=[...gs,"sum","reported"],mean=x=>x.reduce((a,b)=>a+b,0)/x.length;
 const keys=new Map();
 assert(rows.length===400&&new Set(rows.map(r=>r.source_excel_row)).size===400,"row count");
 for(const a of rows){assert(["Diurnal","Nocturnal"].includes(a.sampling_time)&&["Lit","Unlit"].includes(a.treatment)&&gs.every(g=>Number.isInteger(+a[g+"_abundance"])&&+a[g+"_abundance"]>=0),"source schema");const k=[a.sampling_time,a.block,a.time,a.repeat].join("/");const z=keys.get(k)||{Lit:[],Unlit:[]};z[a.treatment].push(a);keys.set(k,z)}
 const bad=a=>gs.reduce((s,g)=>s+Number(a[g+"_abundance"]),0)!==+a.abundance;
 const unique=z=>z&&z.Lit.length===1&&z.Unlit.length===1;
 const clean=z=>unique(z)&&!bad(z.Lit[0])&&!bad(z.Unlit[0]);
 const modes=["all_rows","unique_pairs","clean_pairs","clean_common_diel_keys"];
 const base=(d,b,m)=>{const entries=[...keys].filter(([k])=>k.startsWith(d+"/"+b+"/"));const filt=entries.filter(([k,z])=>m==="all_rows"||m==="unique_pairs"&&unique(z)||m==="clean_pairs"&&clean(z)||m==="clean_common_diel_keys"&&clean(z)&&clean(keys.get(k.replace(d,d==="Diurnal"?"Nocturnal":"Diurnal"))));const arm=t=>{const records=filt.flatMap(([_,z])=>z[t]);assert(records.length>0,"no data");const a={};for(const g of gs)a[g]=mean(records.map(r=>+r[g+"_abundance"]));a.sum=gs.reduce((s,g)=>s+a[g],0);a.reported=mean(records.map(r=>+r.abundance));return {n:records.length,values:a}};return {lit:arm("Lit"),dark:arm("Unlit")}};
 const all={};for(const m of modes){
 const blocks={};for(const d of ["Diurnal","Nocturnal"])blocks[d]=Array.from({length:5},(_,i)=>base(d,i+1,m));
 const combined=blocks.Diurnal.map((z,i)=>{const out={};for(const a of ["lit","dark"]){out[a]={values:{}};for(const g of met)out[a].values[g]=(z[a].values[g]+blocks.Nocturnal[i][a].values[g])/2}return out});
 const calculate=units=>{const out={};const lit={},dark={},diff={},inf={};for(const g of met){lit[g]=mean(units.map(u=>u.lit.values[g]));dark[g]=mean(units.map(u=>u.dark.values[g]));diff[g]=units.map(u=>u.lit.values[g]-u.dark.values[g]);assert(lit[g]>0&&dark[g]>0,"nonpositive mean");inf[g]=units.map(u=>u.lit.values[g]/lit[g]-u.dark.values[g]/dark[g]);const v=inf[g].reduce((s,x)=>s+(x-mean(inf[g]))**2,0)/20;const lr=Math.log(lit[g]/dark[g]);const h=2.7764451051977987*Math.sqrt(v);out[g]={lit:lit[g],dark:dark[g],difference:mean(diff[g]),ratio:Math.exp(lr),paired_delta_ci95:[Math.exp(lr-h),Math.exp(lr+h)]}}
 const otherLoss=-gs.filter(g=>g!=="D").reduce((s,g)=>s+mean(diff[g]),0);
 const gain=mean(diff.D);
 const threshold=gain>0?otherLoss/gain:null;
 const gainBlocks=diff.D;const lossBlocks=diff.D.map((_,i)=>-gs.filter(g=>g!=="D").reduce((s,g)=>s+diff[g][i],0));
 const scenario={};for(const q of [0.5,1,1.5,2,3,4]){const v=gainBlocks.map((g,i)=>q*g-lossBlocks[i]);const obs=mean(v),sd=Math.sqrt(v.reduce((s,x)=>s+(x-obs)**2,0)/4);let p=0;for(let mask=0;mask<32;mask++){const perm=mean(v.map((x,i)=>x*(mask&(1<<i)?1:-1)));if(Math.abs(perm)>=Math.abs(obs)-1e-12)p++}scenario[q]={difference:obs,ci95:[obs-2.7764451051977987*sd/Math.sqrt(5),obs+2.7764451051977987*sd/Math.sqrt(5)],sign_flip_p_two_sided:p/32}}
 const loo=gainBlocks.map((_,i)=>{const g=mean(gainBlocks.filter((_,j)=>i!==j)),l=mean(lossBlocks.filter((_,j)=>i!==j));return {omit_block:i+1,threshold:g>0?l/g:null}});
 return {effects:out,fly_gain:gain,net_other_guild_loss:otherLoss,break_even_fly_efficiency_relative_to_equal_other_guilds:threshold,fly_gain_by_block:gainBlocks,net_other_loss_by_block:lossBlocks,leave_one_block_threshold:loo,scenarios:scenario}};
 all[m]={counts:Object.fromEntries(Object.entries(blocks).map(([d,b])=>[d,b.map(z=>[z.lit.n,z.dark.n])])),day:calculate(blocks.Diurnal),night:calculate(blocks.Nocturnal),equal_survey_window:calculate(combined)}
 }
 assert(all.clean_pairs.counts.Nocturnal.reduce((s,x)=>s+x[0],0)===92,"night count");assert(all.clean_pairs.counts.Diurnal.reduce((s,x)=>s+x[0],0)===80,"day count");
 assert(all.clean_common_diel_keys.counts.Nocturnal.reduce((s,x)=>s+x[0],0)===74,"common count");
 for(const [mode,key] of [["all_rows","lu_all"],["clean_pairs","lu_clean"]])for(const g of ["D","H","C"]){assert(Math.abs(all[mode].day.effects[g].ratio-prev.daytime_effects[key][g].ratio)<1e-10,"PR102 daytime reproduction");}
 return {previous_daytime_ratio_checks:6,independent_lighting_blocks:5,analyses:all};
}
const data=inputs.map(({path,git_blob_sha})=>{const bytes=fs.readFileSync(path);const sha=crypto.createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex');if(sha!==git_blob_sha)throw Error('Input changed: '+path);return bytes.toString('utf8')});
console.log(JSON.stringify({base_commit,inputs,...nightDay(data[0],JSON.parse(data[1]))},null,2));
