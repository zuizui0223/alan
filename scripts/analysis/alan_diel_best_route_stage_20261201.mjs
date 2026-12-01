// node scripts/analysis/alan_diel_best_route_stage_20261201.mjs <repository-root>
import fs from 'node:fs';import path from 'node:path';import {createHash} from 'node:crypto';
const inputs={
  "matched": [
    "database/alan_experiments/stage_discordance_20261125/diel_matched_fruit_seed_stage_20261126.json",
    "94e0feb60ded07ae7b673e790be7de69fbad9028"
  ],
  "four": [
    "database/alan_experiments/stage_discordance_20261125/global_diel_fourarm_20261129.json",
    "cf25f471469e17c2af9ec8ac1216b579af15c0a7"
  ]
};
const raw=Object.fromEntries(Object.entries(inputs).map(([k,[p,sha]])=>{const b=fs.readFileSync(path.join(process.argv[2],p));if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error('source mismatch '+p);return [k,b.toString('utf8')]}));
function analyze(raw){
 const j=JSON.parse(raw.matched),four=JSON.parse(raw.four),E=1e-10;
 const mean=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null;
 const quant=(a,p)=>{const s=[...a].sort((a,b)=>a-b),i=(s.length-1)*p,k=Math.floor(i);return s.length?s[k]+(s[Math.min(k+1,s.length-1)]-s[k])*(i-k):null};
 const group=(a,k)=>{const m=new Map();for(const x of a){const v=k(x);if(!m.has(v))m.set(v,[]);m.get(v).push(x)}return [...m.values()]};
 const sign=x=>Math.abs(x)<E?0:Math.sign(x);
 function stages(F,C){const Y=F.map((v,i)=>v*C[i]);let O=Y[0];if(O<=0)throw Error("invalid yield denominator");
  const types=[F,C,Y].map(x=>{let [o,d,n]=x;let best=Math.max(d,n);return {values:x,day_only_over_open:d/o,night_only_over_open:n/o,dominant_diel:sign(d-n),gap:(o-best)/Math.max(o,best),open_superior:o>best+E,night_removal_loss:(o-d)/Math.max(o,d),day_removal_loss:(o-n)/Math.max(o,n)}});
  return {fruit:types[0],conditional:types[1],product:types[2],gap_product_minus_fruit:types[2].gap-types[0].gap,rank_reversal_fruit_conditional:types[0].dominant_diel*types[1].dominant_diel===-1,rank_reversal_fruit_product:types[0].dominant_diel*types[2].dominant_diel===-1,open_superior_product_only:types[2].open_superior&&!types[0].open_superior,open_superior_fruit_only:types[0].open_superior&&!types[2].open_superior,night_loss_product_minus_fruit:types[2].night_removal_loss-types[0].night_removal_loss,day_loss_product_minus_fruit:types[2].day_removal_loss-types[0].day_removal_loss};
 }
 const by=group(j.cells,x=>x.source_key),rows=[];
 for(const a of by){let d=a.filter(x=>x.comparison==="OD"&&x.compatible_count_label),n=a.filter(x=>x.comparison==="ON"&&x.compatible_count_label);
 if(d.length!==1||n.length!==1)continue;d=d[0];n=n[0];if(d.open_fruit!==n.open_fruit||d.open_conditional_seed!==n.open_conditional_seed||d.fruit_row_ids[0]!==n.fruit_row_ids[0]||d.seed_row_ids[0]!==n.seed_row_ids[0])throw Error("shared O not identical");
 const F=[d.open_fruit,d.treatment_fruit,n.treatment_fruit],C=[d.open_conditional_seed,d.treatment_conditional_seed,n.treatment_conditional_seed];
 if(F.some(x=>x<0||x>1)||C.some(x=>x<0)||F[0]<=0||C[0]<=0)throw Error("range");
 const s=stages(F,C);
 rows.push({study:d.study,plant:d.plant,source_key:d.source_key,source_ids:{fruit:[d.fruit_row_ids[0],d.fruit_row_ids[1],n.fruit_row_ids[1]],seed:[d.seed_row_ids[0],d.seed_row_ids[1],n.seed_row_ids[1]]},source_comments:[...new Set([...d.source_comments,...n.source_comments])],noncrop:d.noncrop&&n.noncrop,...s});
 }
 if(rows.length!==25||new Set(rows.map(x=>x.study)).size!==13||rows.some(x=>!j.diel_matched_cells.some(y=>y.source_key===x.source_key)))throw Error("prior support changed");
 let state=20261201;const rnd=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state/4294967296};
 function summary(a){
 if(!a.length)return null;
 const studies=group(a,x=>x.study),keys=["gap_fruit","gap_conditional","gap_product","gap_product_minus_fruit","rank_reversal_fruit_conditional","rank_reversal_fruit_product","open_superior_fruit","open_superior_conditional","open_superior_product","open_superior_product_only","open_superior_fruit_only","night_loss_product_minus_fruit","day_loss_product_minus_fruit"];
 const metrics=x=>[x.fruit.gap,x.conditional.gap,x.product.gap,x.gap_product_minus_fruit,+x.rank_reversal_fruit_conditional,+x.rank_reversal_fruit_product,+x.fruit.open_superior,+x.conditional.open_superior,+x.product.open_superior,+x.open_superior_product_only,+x.open_superior_fruit_only,x.night_loss_product_minus_fruit,x.day_loss_product_minus_fruit];
 const z=a.map(metrics),st=studies.map(s=>{let plants=group(s,x=>x.plant);return keys.map((_,i)=>mean(plants.map(p=>mean(p.map(x=>metrics(x)[i])))))});
 const b=Array.from({length:keys.length},()=>[]);for(let i=0;i<10000;i++){let draw=st.map(()=>st[Math.floor(rnd()*st.length)]);for(let k=0;k<keys.length;k++)b[k].push(mean(draw.map(x=>x[k])))}
 const arr=Object.fromEntries(keys.map((k,i)=>[k,{cell_mean:mean(z.map(x=>x[i])),study_equal:mean(st.map(x=>x[i])),bootstrap95:[quant(b[i],.025),quant(b[i],.975)],study_LOO:st.length>1?[Math.min(...st.map((_,k)=>mean(st.filter((_,j)=>j!==k).map(x=>x[i])))),Math.max(...st.map((_,k)=>mean(st.filter((_,j)=>j!==k).map(x=>x[i]))))]:null}]));
 return {cells:a.length,studies:studies.length,plants:new Set(a.map(x=>x.plant)).size,counts:{fruit_open_superior:a.filter(x=>x.fruit.open_superior).length,conditional_open_superior:a.filter(x=>x.conditional.open_superior).length,product_open_superior:a.filter(x=>x.product.open_superior).length,product_only:a.filter(x=>x.open_superior_product_only).length,fruit_only:a.filter(x=>x.open_superior_fruit_only).length,fruit_conditional_reversal:a.filter(x=>x.rank_reversal_fruit_conditional).length,fruit_product_reversal:a.filter(x=>x.rank_reversal_fruit_product).length,product_gap_larger:a.filter(x=>x.gap_product_minus_fruit>E).length,product_gap_smaller:a.filter(x=>x.gap_product_minus_fruit< -E).length},metrics:arr};
 }
 const panels={all:summary(rows),omit_Bustamente:summary(rows.filter(x=>x.study!=="Bustamente_2010")),noncrop:summary(rows.filter(x=>x.noncrop)),fruit_open_ge_0_2:summary(rows.filter(x=>x.fruit.values[0]>=.2))};
 // Four-arm cross-check: use exact metadata (including DOI) rather than old grouped key.
 const key=r=>JSON.stringify(four.metadata_keys.slice(0,-2).map(k=>r.meta[k]));
 const idx=group(four.rows,key);const frows=[],stops=[];
 for(let g of idx){let fs=g.filter(x=>x.explicitFruit&&x.bounded&&x.validThree&&x.O>0&&x.hasFour&&x.validFour);if(fs.length!==1)continue;
 let F=fs[0],s=g.filter(x=>x.metric==="seed set"&&["seeds/fruit","mean seeds/fruit"].includes(x.unit));if(!s.length)continue;
 if(s.length!==1){stops.push({study:F.study,plant:F.species,reason:"multiple conditional outcomes"});continue}
 let C=s[0];let vals=[],noFruit=[];
 for(const arm of ["O","D","N","B"]){let p=F[arm],q=C[arm],n=C.sourceRows[arm]?.n;
 if(p===0){if(n===0){vals.push(0);noFruit.push(arm);continue}if(n>0){vals.push(null);continue}}
 if(p>0&&Number.isFinite(q)&&q>=0&&n>0)vals.push(p*q);else vals.push(null);
 }
 if(vals.some(x=>x===null)||vals[0]<=0){stops.push({study:F.study,plant:F.species,reason:"missing or inconsistent positive-fruit conditional seed support",fruit:["O","D","N","B"].map(k=>F[k]),seed:["O","D","N","B"].map(k=>C[k])});continue;}
 const [O,D,N,B]=vals,ff=["O","D","N","B"].map(k=>F[k]);
 const fadd=(ff[0]-ff[1]-ff[2]+ff[3])/ff[0],yadd=(O-D-N+B)/O;
 frows.push({study:F.study,plant:F.species,meta:F.meta,fruit:ff,seed_conditional:["O","D","N","B"].map(k=>C[k]),product:vals,zero_fruit_structural_product_arms:noFruit,source_ids:{fruit:F.sourceRows,seed:C.sourceRows},fruit_relative_additivity:fadd,product_relative_additivity:yadd,additivity_direction_switch:sign(fadd)*sign(yadd)===-1});
 }
 return {source:"Kendall & Nicholson 2025 DOI 10.1111/ele.70036, archived source-derived summaries. Reuses prior matched count-label panel; not primary individual flower data.",definition:"O, D, N ordered open/day-only/night-only. G=(O-max(D,N))/max(O,D,N), bounded signed gap. For matched fruit proportion F and conditional seeds/fruit C, Y=F*C proxy if the two means refer to same target flower population and representative fruit; not direct total yield or independent endpoint. Compare G_Y-G_F and ranking. Equal weight study after plant within study then cell means; publication-label bootstrap descriptive, does not propagate arm uncertainty, clustering, product covariance, primary study overlap. Four-arm additive diagnostic on normalized outputs only, not probability union on seed counts. If F=0 and conditional n=0, Y=0 structural, not imputed conditional seed number; F>0 and missing C stop. No ALAN or actual recruitment effect.",rows,panels,fourarm:{rows:frows,stops,n:frows.length,studies:new Set(frows.map(x=>x.study)).size,direction_switch:frows.filter(x=>x.additivity_direction_switch).length}};
}
console.log(JSON.stringify({inputs,...analyze(raw)},null,2));
