// Run: node scripts/analysis/alan_diel_trait_transfer_20261129.mjs DvN_LiteratureDataClean_2024-09-13.csv SppTraitData_clean.csv
import fs from 'node:fs';
import {createHash} from 'node:crypto';
const [b,t]=process.argv.slice(2).map(p=>fs.readFileSync(p));
const blob=b=>createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
if(blob(b)!=='39a82d966afcdde670603add1c881ace8791ffe9'||blob(t)!=='18381e550a7e405fe4f198909f0bb381bbecf1e0')throw Error('source mismatch');
function csv(s){let out=[],row=[],x="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){x+='"';i++}else q=false}else x+=c}else if(c==='"')q=true;else if(c===","){row.push(x);x=""}else if(c==="\n"){row.push(x.replace(/\r$/,""));out.push(row);row=[];x=""}else x+=c}if(row.length||x){row.push(x);out.push(row)}if(q)throw Error("quote");let [h,...r]=out;return r.filter(x=>x.length>1).map(x=>{if(x.length!==h.length)throw Error("columns");return Object.fromEntries(h.map((k,i)=>[k,x[i]]))})}
function analyze(raw,traitRaw){
 const source=csv(raw),traits=csv(traitRaw),keys=["study_ID","DOI","country","locality","Site_period","coordinates_lat","coordinates_lon","year_start","year_end","month_start","month_end","plant_species","plant_cultivar","additional_treatment","treatment_effectiveness_metric","effectiveness_units"],arms=["complete exclusion","day pollination","night pollination","open pollination"],letters=["B","D","N","O"],g=new Map();
 const avg=x=>x.length?x.reduce((s,v)=>s+v,0)/x.length:null;
 const med=x=>{let s=[...x].sort((a,b)=>a-b);return s.length?(s[(s.length-1)>>1]+s[s.length>>1])/2:null};
 const group=(a,key)=>{const m=new Map();for(const r of a){const k=key(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r)}return m};
 const num=s=>s===""||s===undefined||s==="NA"?null:Number.isFinite(+s)?+s:null;
 const byName=new Map();for(const t of traits){for(const n of new Set([t.old_name,t.plant_species])){if(!byName.has(n))byName.set(n,[]);byName.get(n).push(t)}}
 for(const x of source){if(x.exclude!=="n"||!arms.includes(x.treatment_condition))continue;const k=JSON.stringify(keys.map(y=>x[y]));let a=g.get(k)??{};g.set(k,a);(a[x.treatment_condition]??=[]).push(x)}
 const rows=[],unmatched=[];
 for(const [k,a] of g){if(!arms.slice(1).every(t=>a[t]?.length===1)||arms.some(t=>a[t]?.length>1))continue;const m=Object.fromEntries(keys.map((t,i)=>[t,JSON.parse(k)[i]])),v=Object.fromEntries(arms.map((t,i)=>[letters[i],a[t]?num(a[t][0].effectiveness_value):null])),n=Object.fromEntries(arms.map((t,i)=>[letters[i],a[t]?num(a[t][0].sample_size):null]));const {B,D,N,O}=v;if(!letters.slice(1).every(x=>v[x]!==null&&v[x]>=0&&n[x]>0)||O<=0)continue;
 const t=byName.get(m.plant_species);if(t?.length!==1){unmatched.push(m.plant_species);continue}
 const x=t[0],metric=m.treatment_effectiveness_metric,unit=m.effectiveness_units,strict=metric==="fruit set"&&(/proportion/i.test(unit)||unit==="fruit/flower")&&Math.max(D,N,O)<=1, four=!!a[arms[0]]&&B!==null&&B>=0&&n.B>0;
 rows.push({study:m.study_ID,doi:m.DOI,species:x.plant_species,source_species:m.plant_species,family:x.plant_family,metric,unit,bloom:x.bloom_period_simple,odour:x.odour,color:x.color==="white"?"white":"nonwhite",shape:x.flower_shape==="tube"?"tube":"non-tube",symmetry:x.flower_symmetry,breeding:x.breeding_system,strict,four,...v,record:letters.map((l,i)=>a[arms[i]]?.[0][""]??null),loss:(O-D)/Math.max(O,D),bestLoss:(O-Math.max(D,N))/Math.max(O,D,N),absLoss:strict?O-D:null,independence:strict&&four&&B<1&&D>=B&&N>=B?O-(D+N-B-(D-B)*(N-B)/(1-B)):null});
 }
 const panels={strict_fruit:rows.filter(r=>r.strict),fruit:rows.filter(r=>r.metric==="fruit set"),seed:rows.filter(r=>r.metric==="seed set"),strict_four:rows.filter(r=>r.strict&&r.four&&r.B<=1)};
 const definitions=["bloom","odour","color","shape","symmetry","breeding"],out=[];
 for(const [panel,s] of Object.entries(panels)){
 for(const target of ["loss","bestLoss","absLoss","independence"]){
 if((target==="absLoss"||target==="independence")&&!panel.startsWith("strict"))continue;
 const ss=s.filter(r=>r[target]!==null);if(!ss.length)continue;
 const sp=[...group(ss,r=>r.species)].map(([species,x])=>({...Object.fromEntries(["species","family",...definitions].map(k=>[k,x[0][k]])),studies:[...new Set(x.map(r=>r.study))],value:avg([...group(x,r=>r.study)].map(([k,y])=>avg(y.map(v=>v[target])))),open:avg([...group(x,r=>r.study)].map(([k,y])=>avg(y.map(v=>v.O)))),day:avg([...group(x,r=>r.study)].map(([k,y])=>avg(y.map(v=>v.D)))),nRows:x.length}));
 const desc=Object.fromEntries(definitions.map(k=>[k,[...group(sp.filter(x=>x[k]!=="NA"),x=>x[k])].map(([level,x])=>({level,n:x.length,families:new Set(x.map(r=>r.family)).size,mean:avg(x.map(r=>r.value)),median:med(x.map(r=>r.value)),mean_open:panel.startsWith("strict")?avg(x.map(r=>r.open)):null,mean_day:panel.startsWith("strict")?avg(x.map(r=>r.day)):null}))]));
 const contrasts={};
 for(const [trait,a,b] of [["bloom","night","day"],["shape","tube","non-tube"],["color","white","nonwhite"]]){
 const delta=rr=>{let x=rr.filter(r=>r[trait]===a),y=rr.filter(r=>r[trait]===b);return x.length&&y.length?avg(x.map(r=>r.value))-avg(y.map(r=>r.value)):null};
 const within=[...group(sp,x=>x.family)].map(([family,x])=>({family,nA:x.filter(r=>r[trait]===a).length,nB:x.filter(r=>r[trait]===b).length,difference:delta(x)})).filter(x=>x.difference!==null);
 const loo=[...group(sp,x=>x.family)].map(([family])=>delta(sp.filter(x=>x.family!==family))).filter(x=>x!==null);
 contrasts[trait]={a,b,delta:delta(sp),within,withinMean:avg(within.map(x=>x.difference)),loo:[Math.min(...loo),Math.max(...loo)]};
 }
 const cv=[];
 for(const complete of [true,false]){
 const eligible=sp.filter(x=>!complete||definitions.every(k=>x[k]&&x[k]!=="NA"));
 for(const shrink of [0,3,10]){
 const predictions=[];
 for(const [family,te] of group(eligible,x=>x.family)){const blocked=new Set(te.flatMap(x=>x.studies)),tr=eligible.filter(x=>x.family!==family&&!x.studies.some(v=>blocked.has(v)));if(tr.length<5)continue;const m=avg(tr.map(x=>x.value));for(const x of te){const pred={mean:m};for(const k of definitions){const match=x[k]==="NA"?[]:tr.filter(y=>y[k]===x[k]);pred[k]=match.length?(match.reduce((s,y)=>s+y.value,0)+shrink*m)/(match.length+shrink):m}predictions.push({species:x.species,family,actual:x.value,nTrain:tr.length,pred})}}
 const error=(rr,k)=>avg(rr.map(x=>(x.actual-x.pred[k])**2));
 const metrics=Object.fromEntries(["mean",...definitions].map(k=>[k,{RMSE:Math.sqrt(error(predictions,k)),familyEqualRMSE:Math.sqrt(avg([...group(predictions,x=>x.family)].map(([_,x])=>error(x,k)))),MAE:avg(predictions.map(x=>Math.abs(x.actual-x.pred[k])))}]));
 cv.push({complete,shrink,nSpecies:predictions.length,nFamilies:new Set(predictions.map(x=>x.family)).size,metrics,...(complete&&shrink===3?{predictions}:{})});
 }}
 const repeated=sp.filter(x=>x.studies.length>1).map(x=>{let v=[...group(ss.filter(r=>r.species===x.species),r=>r.study)].map(([study,a])=>({study,value:avg(a.map(r=>r[target]))}));return {species:x.species,n:v.length,min:Math.min(...v.map(r=>r.value)),max:Math.max(...v.map(r=>r.value)),studies:v}});
 out.push({panel,target,nRows:ss.length,nStudies:new Set(ss.map(x=>x.study)).size,nSpecies:sp.length,nFamilies:new Set(sp.map(x=>x.family)).size,desc,contrasts,cv,repeated,sp});
 }}
 return {source_blob:"39a82d966afcdde670603add1c881ace8791ffe9",trait_blob:"18381e550a7e405fe4f198909f0bb381bbecf1e0",nSource:source.length,nTrait:traits.length,nJoined:rows.length,unmatched:[...new Set(unmatched)],definition:"Species equally weighted after equal weighting comparisons within study and studies within species. loss=(O-D)/max(O,D); bestLoss=(O-max(D,N))/max(O,D,N); absLoss=O-D only explicit bounded fruit proportion; independence=O-[D+N-B-(D-B)(N-B)/(1-B)] in eligible strict four arms. Family-held-out and study-overlap-purged categorical prediction, fixed shrinkage 0/3/10 species equivalents. Missing traits use training mean in available-case sensitivity. No model selection or causal inference; secondary extracted means, not independent raw experiments. No ALAN manipulation. Primary source already studied day/open and night/open in appendix; novel focus here is cross-family prediction and bounded four-arm residual, not first discovery of trait associations.",out,rows};
}
console.log(JSON.stringify(analyze(b.toString('utf8'),t.toString('utf8')),null,2));
