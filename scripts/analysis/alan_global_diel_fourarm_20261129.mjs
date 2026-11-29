// Usage: node scripts/analysis/alan_global_diel_fourarm_20261129.mjs DvN_LiteratureDataClean_2024-09-13.csv wet_species.csv
import fs from 'node:fs';
import {createHash} from 'node:crypto';
const b=fs.readFileSync(process.argv[2]),w=fs.readFileSync(process.argv[3]);
function blob(x){return createHash('sha1').update('blob '+x.length+'\0').update(x).digest('hex')}
if(blob(b)!=='39a82d966afcdde670603add1c881ace8791ffe9'||blob(w)!=='c603e16c96f5ee90d06df05205836dba9d206198')throw Error('input blob mismatch');
function csv(s){let out=[],row=[],x="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){x+='"';i++}else q=false}else x+=c}else if(c==='"')q=true;else if(c===","){row.push(x);x=""}else if(c==="\n"){row.push(x.replace(/\r$/,""));out.push(row);row=[];x=""}else x+=c}if(row.length||x){row.push(x);out.push(row)}if(q)throw Error("quote");let [h,...r]=out;return r.filter(x=>x.length>1).map(x=>{if(x.length!==h.length)throw Error("columns "+x.length);return Object.fromEntries(h.map((k,i)=>[k,x[i]]))})}
function analyze(raw,wetRaw){
const r=csv(raw),wet=csv(wetRaw);
const keys=["study_ID","DOI","country","locality","Site_period","coordinates_lat","coordinates_lon","year_start","year_end","month_start","month_end","plant_species","plant_cultivar","additional_treatment","treatment_effectiveness_metric","effectiveness_units"];
const arms=["complete exclusion","day pollination","night pollination","open pollination"], letters=["B","D","N","O"];
const g=new Map();
for(const x of r){if(x.exclude!=="n"||!arms.includes(x.treatment_condition))continue;const k=JSON.stringify(keys.map(y=>x[y]));const a=g.get(k)??{};g.set(k,a);(a[x.treatment_condition]??=[]).push(x)}
const number=s=>s===undefined||s===""||s==="NA"?null:Number.isFinite(+s)?+s:null;
const mean=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null;
const quantile=(a,p)=>{if(!a.length)return null;const b=[...a].sort((x,y)=>x-y),i=(b.length-1)*p,j=Math.floor(i);return b[j]+(b[Math.min(j+1,b.length-1)]-b[j])*(i-j)};
const avgByStudy=(s,k)=>{const m=new Map();for(const x of s){if(x[k]===null||!Number.isFinite(x[k]))continue;const v=m.get(x.study)??[];m.set(x.study,v);v.push(x[k])}return [...m.entries()].map(([study,a])=>({study,value:mean(a)}))};
const rows=[];
for(const [k,a] of g){if(!arms.slice(1).every(t=>a[t]?.length===1)||arms.some(t=>a[t]?.length>1))continue;
const meta=Object.fromEntries(keys.map((t,i)=>[t,JSON.parse(k)[i]]));
const vals=Object.fromEntries(arms.map((t,i)=>[letters[i],a[t]?number(a[t][0].effectiveness_value):null]));
const ns=Object.fromEntries(arms.map((t,i)=>[letters[i],a[t]?number(a[t][0].sample_size):null]));
const {B,D,N,O}=vals,hasFour=!!a[arms[0]],validFour=hasFour&&letters.every(x=>vals[x]!==null&&vals[x]>=0&&ns[x]>0);
const validThree=letters.slice(1).every(x=>vals[x]!==null&&vals[x]>=0&&ns[x]>0);
const explicitFruit=meta.treatment_effectiveness_metric==="fruit set"&&(/proportion/i.test(meta.effectiveness_units)||meta.effectiveness_units==="fruit/flower");
const bounded=validFour&&letters.every(x=>vals[x]<=1);
const independentEligible=bounded&&B<1&&D>=B&&N>=B;
const wetMatches=wet.filter(x=>x.species.toLowerCase()===meta.plant_species.toLowerCase()||x.accepted.toLowerCase()===meta.plant_species.toLowerCase()).map(x=>({id:x.sp,species:x.species,candidate:x.candidate==="True",EIV:+x.indicator}));
const sourceRows=Object.fromEntries(arms.map((t,i)=>[letters[i],a[t]?{id:a[t][0][""],n:ns[letters[i]],error:number(a[t][0].effect_error),error_unit:a[t][0].effect_error_units,extraction:a[t][0].extraction_type,comment:a[t][0].treatment_comments}:null]));
rows.push({study:meta.study_ID,species:meta.plant_species,metric:meta.treatment_effectiveness_metric,unit:meta.effectiveness_units,meta,sourceRows,...vals,hasFour,validFour,validThree,explicitFruit,bounded,independentEligible,wetMatches,dayRetention:validThree&&O>0?D/O:null,nightRetention:validThree&&O>0?N/O:null,bestGap:validThree&&O>0?(O-Math.max(D,N))/O:null,nightIncrement:validThree&&O>0?(O-D)/O:null,interaction:validFour&&O>0?(O-D-N+B)/O:null,interactionAbs:validFour?O-D-N+B:null,baselineAdjustedDay:validFour&&O>B?(D-B)/(O-B):null,independenceAbs:independentEligible?O-(D+N-B-(D-B)*(N-B)/(1-B)):null});
}
const summaries=[];
const panels={four_all:rows.filter(x=>x.validFour&&x.O>0),four_fruit_all:rows.filter(x=>x.validFour&&x.O>0&&x.metric==="fruit set"),four_seed:rows.filter(x=>x.validFour&&x.O>0&&x.metric==="seed set"),four_explicit_fruit:rows.filter(x=>x.explicitFruit&&x.bounded&&x.O>0),four_explicit_fruit_indep:rows.filter(x=>x.explicitFruit&&x.independentEligible&&x.O>0),three_fruit:rows.filter(x=>x.validThree&&x.O>0&&x.metric==="fruit set"),three_seed:rows.filter(x=>x.validThree&&x.O>0&&x.metric==="seed set")};
for(const [name,s] of Object.entries(panels)){
let metrics={};
for(const k of ["dayRetention","nightRetention","bestGap","nightIncrement","interaction","interactionAbs","baselineAdjustedDay","independenceAbs"]){
if(["interactionAbs","independenceAbs"].includes(k)&&!name.startsWith("four_explicit"))continue;
const v=s.map(x=>x[k]).filter(x=>x!==null&&Number.isFinite(x)),by=avgByStudy(s,k),sv=by.map(x=>x.value);
if(!v.length)continue;
let state=20261129;const rnd=()=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return state/4294967296};
const boot=[];for(let b=0;b<5000;b++)boot.push(mean(Array.from({length:sv.length},()=>sv[Math.floor(rnd()*sv.length)])));
metrics[k]={rows:v.length,positive:v.filter(x=>x>1e-12).length,negative:v.filter(x=>x< -1e-12).length,median:quantile(v,.5),study_n:sv.length,study_equal_mean:mean(sv),study_equal_median:quantile(sv,.5),study_positive:sv.filter(x=>x>1e-12).length,study_negative:sv.filter(x=>x< -1e-12).length,study_bootstrap95:[quantile(boot,.025),quantile(boot,.975)],study_loo_range:sv.length>1?[Math.min(...sv.map((_,i)=>mean(sv.filter((_,j)=>i!==j)))),Math.max(...sv.map((_,i)=>mean(sv.filter((_,j)=>i!==j))))]:null};
}
summaries.push({name,n:s.length,studies:new Set(s.map(x=>x.study)).size,species:new Set(s.map(x=>x.species)).size,metrics});
}
const wetLinks=rows.filter(x=>x.validThree&&x.O>0&&x.wetMatches.length===1);
return {source:"Kendall & Nicholson 2025 DOI 10.1111/ele.70036; extracted arm means, not raw plant observations",source_blob:"39a82d966afcdde670603add1c881ace8791ffe9",wet_blob:"c603e16c96f5ee90d06df05205836dba9d206198",input_rows:r.length,input_studies:new Set(r.map(x=>x.study_ID)).size,metadata_keys:keys,wet_roster_counts:{total:wet.length,candidate:wet.filter(x=>x.candidate==="True").length},group_count:g.size,unique_three_arm_groups:rows.length,four_record_groups:rows.filter(x=>x.hasFour).length,four_valid_positive_open:rows.filter(x=>x.validFour&&x.O>0).length,excluded_four:rows.filter(x=>x.hasFour&&(!x.validFour||x.O<=0)),summaries,wetLinks,rows,limitations:"Study_ID denotes publication, not audited independent programme. Pairing by extracted metadata exact-match, not original study verification. All 4-arm means may have shared units, unobserved overlap; bootstrap resamples publications, not arm sampling errors; nominal descriptive sensitivity only. B=complete exclusion (may allow wind or other non-insect routes), not genetic autogamy. Independence model is an illustrative bounded binary probability reference conditional on baseline, not proof of biological independence. No effect under ALAN measured. Source includes records excluded from published model by subsequent eligibility filters. Explicit fruit set requires named proportion unit, excludes unit NA. No correction for exposure duration, phenotype, phylogeny or selection."}
}
const z=analyze(b.toString('utf8'),w.toString('utf8'));z.rows=z.rows.filter(x=>x.hasFour||x.wetMatches.length>0);console.log(JSON.stringify(z,null,2));
