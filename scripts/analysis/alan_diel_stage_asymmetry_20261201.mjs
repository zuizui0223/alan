// node scripts/analysis/alan_diel_stage_asymmetry_20261201.mjs diel_best_route_stage_20261201.json
import fs from 'node:fs';import {createHash} from 'node:crypto';
const b=fs.readFileSync(process.argv[2]);
if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='342c40de7c3ab9e5ceb52cf5dbedbf56d2ff281c')throw Error('source changed');
function analyze(j){
const mean=x=>x.reduce((s,v)=>s+v,0)/x.length;
const group=(a,k)=>{const m=new Map();for(const x of a){const t=k(x);if(!m.has(t))m.set(t,[]);m.get(t).push(x)}return [...m.values()]};
const quant=(a,p)=>{let x=[...a].sort((a,b)=>a-b),t=(x.length-1)*p,i=Math.floor(t);return x[i]+(x[Math.min(i+1,x.length-1)]-x[i])*(t-i)};
if(j.rows.length!==25||new Set(j.rows.map(x=>x.study)).size!==13)throw Error("source size");
const rows=j.rows.map(x=>({study:x.study,plant:x.plant,source_key:x.source_key,night_extra_loss:x.night_loss_product_minus_fruit,day_extra_loss:x.day_loss_product_minus_fruit,contrast:x.night_loss_product_minus_fruit-x.day_loss_product_minus_fruit,noncrop:x.noncrop,open_fruit:x.fruit.values[0],night_fruit_loss:x.fruit.night_removal_loss,night_yield_loss:x.product.night_removal_loss,day_fruit_loss:x.fruit.day_removal_loss,day_yield_loss:x.product.day_removal_loss}));
let state=20261201;const rnd=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state/4294967296};
function summarize(a){
const metrics=["night_extra_loss","day_extra_loss","contrast","night_fruit_loss","night_yield_loss","day_fruit_loss","day_yield_loss"];
const g=group(a,x=>x.study),s=g.map(x=>{let p=group(x,r=>r.plant);return Object.fromEntries(metrics.map(k=>[k,mean(p.map(z=>mean(z.map(r=>r[k]))))]))});
const boot=Object.fromEntries(metrics.map(k=>[k,[]]));for(let i=0;i<20000;i++){const draw=s.map(()=>s[Math.floor(rnd()*s.length)]);for(const k of metrics)boot[k].push(mean(draw.map(r=>r[k])))}
return {n:a.length,studies:g.length,positive_contrast:a.filter(x=>x.contrast>1e-10).length,negative_contrast:a.filter(x=>x.contrast< -1e-10).length,metrics:Object.fromEntries(metrics.map(k=>[k,{study_equal:mean(s.map(r=>r[k])),bootstrap95:[quant(boot[k],.025),quant(boot[k],.975)],loo:[Math.min(...s.map((_,i)=>mean(s.filter((_,l)=>l!==i).map(x=>x[k])))),Math.max(...s.map((_,i)=>mean(s.filter((_,l)=>l!==i).map(x=>x[k]))))]}]))};
}
return {scope:"Direct paired comparison of extra bounded removal loss in derived per-flower seed yield versus fruit proportion; compare night removal and day removal within the same cell. Not actual seed counts per flower, common scale is a signed normalized diagnostic. Study-label bootstrap conditional on prior selected sample; no primary-arm error or covariance propagated. No ALAN effect or new independent programme.",rows,panels:{all:summarize(rows),omit_Bustamente:summarize(rows.filter(x=>x.study!=="Bustamente_2010")),noncrop:summarize(rows.filter(x=>x.noncrop)),open_fruit_ge_0_2:summarize(rows.filter(x=>x.open_fruit>=.2))}};
}
console.log(JSON.stringify({source_blob:'342c40de7c3ab9e5ceb52cf5dbedbf56d2ff281c',...analyze(JSON.parse(b.toString('utf8')))},null,2));
