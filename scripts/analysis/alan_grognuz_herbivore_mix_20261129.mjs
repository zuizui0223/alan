// node scripts/analysis/alan_grognuz_herbivore_mix_20261129.mjs grognuz2026_tableS3_transcription_20261126.csv
import fs from 'node:fs';import {createHash} from 'node:crypto';
const b=fs.readFileSync(process.argv[2]);
if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='433e67105583796668005904ba8383923e880218')throw Error('input mismatch');
function analyze(raw){
 const [h,...l]=raw.trim().split(/\r?\n/);if(h!=="block,date,species,slot,arm,visits,seeds")throw Error("header");const rows=l.map(x=>{const [block,date,species,slot,arm,visits,seeds]=x.split(",");return {block,date,species,slot:+slot,arm,visits:+visits,seeds:seeds===""?null:+seeds}});const arms=["D0","D1","L0","L1"];
 const mean=a=>a.length?a.reduce((s,v)=>s+v,0)/a.length:null;
 const group=(a,k)=>{const m=new Map();for(const x of a){const v=k(x);if(!m.has(v))m.set(v,[]);m.get(v).push(x)}return [...m.entries()]};
 if(rows.length!==448||new Set(rows.map(x=>x.block+" "+x.slot)).size!==448||rows.filter(x=>x.seeds===null).length!==23)throw Error("unexpected deployment count");
 for(const [block,a] of group(rows,x=>x.block)){if(a.length!==16||arms.some(k=>a.filter(x=>x.arm===k).length!==4))throw Error("arm block mismatch "+block)}
 function summaries(a,mode,impute,endpoint){const transform=x=>{if(endpoint==="visit")return x.visits;if(endpoint==="visit_matched")return x.seeds===null?null:x.visits;let n=x.seeds;if(n===null)n=impute?.[x.arm]??null;return n===null?null:endpoint==="positive"?+(n>0):n};
   function ar(x){const v=x.map(transform).filter(y=>y!==null);return mean(v)}
   if(mode==="pooled")return Object.fromEntries(arms.map(k=>[k,ar(a.filter(x=>x.arm===k))]));
   let b=group(a,x=>x.block).map(([k,x])=>({date:x[0].date,arms:Object.fromEntries(arms.map(k=>[k,ar(x.filter(y=>y.arm===k))]))})).filter(x=>arms.every(k=>x.arms[k]!==null));
   if(mode==="block")return Object.fromEntries(arms.map(k=>[k,mean(b.map(x=>x.arms[k]))]));
   const ds=group(b,x=>x.date).map(([d,x])=>Object.fromEntries(arms.map(k=>[k,mean(x.map(y=>y.arms[k]))])));
   return Object.fromEntries(arms.map(k=>[k,mean(ds.map(x=>x[k]))]));
 }
 function contrast(a){if(Object.values(a).some(x=>x===null))return null;let d0=a.L0-a.D0,d1=a.L1-a.D1,inter=d1-d0;let threshold=Math.abs(inter)<1e-12?null:-d0/inter;return {arms:a,d0,d1,interaction:inter,crossing:threshold!==null&&threshold>=0&&threshold<=1?threshold:null,equal_mix:(d0+d1)/2,signAt:[d0,d1].map(x=>Math.abs(x)<1e-12?0:Math.sign(x))}}
 const out=[];for(const [species,a] of group(rows,x=>x.species)){let max=Math.max(...a.map(x=>x.seeds??0));let dates=[...new Set(a.map(x=>x.date))];
   const modes=[];for(const mode of ["date","block","pooled"]){const endpoints={};for(const endpoint of ["seed","positive","visit","visit_matched"])endpoints[endpoint]=contrast(summaries(a,mode,null,endpoint));
   const positive=endpoints.positive.arms,seed=endpoints.seed.arms;
   // ratio of weighted means, equivalent to positive-output mean under the same weighting distribution.
   const seedGivenPositive=Object.fromEntries(arms.map(k=>[k,positive[k]>0?seed[k]/positive[k]:null]));
   const corners=[];for(let m=0;m<16;m++){const imp=Object.fromEntries(arms.map((k,i)=>[k,m>>i&1?max:0]));corners.push({impute:imp,...contrast(summaries(a,mode,imp,"seed"))})}
   const bounds=Object.fromEntries(["d0","d1","interaction","equal_mix"].map(k=>[k,[Math.min(...corners.map(x=>x[k])),Math.max(...corners.map(x=>x[k]))]]));
   const commonImpute=[0,max/4,max/2,3*max/4,max].map(v=>({value:v,...contrast(summaries(a,mode,Object.fromEntries(arms.map(k=>[k,v])),"seed"))}));
   const loo=dates.map(d=>({omit:d,seed:contrast(summaries(a.filter(x=>x.date!==d),mode,null,"seed")),visit:contrast(summaries(a.filter(x=>x.date!==d),mode,null,"visit"))}));
   const ambiguous=a.find(x=>x.block==="240627-VG"&&x.slot===13);
   const sensitivity=ambiguous?["read_as_one","drop_block"].map(menu=>{const b=menu==="read_as_one"?a.map(x=>x===ambiguous?{...x,visits:1}:x):a.filter(x=>x.block!==ambiguous.block);return {menu,seed:contrast(summaries(b,mode,null,"seed")),visit:contrast(summaries(b,mode,null,"visit")),visit_matched:contrast(summaries(b,mode,null,"visit_matched"))}}):[];
   modes.push({mode,endpoints,seedGivenPositive,bounds,corners,commonImpute,loo,sensitivity});}
   out.push({species,n:a.length,dates,missing:Object.fromEntries(arms.map(k=>[k,a.filter(x=>x.arm===k&&x.seeds===null).length])),maxObserved:max,modes});
 }
 return {source:{preprint:"10.13140/RG.2.2.36822.10563",original_data:"10.17632/drhzznh4ps.1",table:"Published Table S3 transcription previously archived",blob:"433e67105583796668005904ba8383923e880218"},rows:rows.length,blocks:group(rows,x=>x.block).length,out,scope:"D/L = dark/light pre-exposure, 0/1 = assigned slug absence/presence. A mixture with proportion p in regime 1 is a standardization scenario, not measured herbivore prevalence; same mixture under both light arms. Delta(p)=(1-p)*(L0-D0)+p*(L1-D1); threshold only inside [0,1]. Equal-weight dates/blocks or deployment records. Complete-case estimands condition on recorded seed. Missing seed sensitivity ranges from 0 to observed species maximum (not a biological bound), all 16 arm-level corners exactly span linear contrasts under that scenario. Reused pots/lamps; dates not independent light randomizations. No causal mediation, no common slope across species, no new independent programme. Source data not newly retrieved; printed values not independently checked. No formal ALAN meta effect."};
}
console.log(JSON.stringify(analyze(b.toString('utf8')),null,2));
