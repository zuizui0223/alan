// Node >=22. Save historical results/all_species_forest/wet_water/coordinate_trends.csv.gz at argument path, or git show 6a9a484:results/all_species_forest/wet_water/coordinate_trends.csv.gz > /tmp/alan-coordinate-trends.csv.gz.
import fs from 'node:fs';import crypto from 'node:crypto';import zlib from 'node:zlib';
const b=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='1c025bcf6c28a6a3cd125ad05628169e126aef0d')throw Error('source mismatch');
function analyze(csv){
 const lines=csv.trim().split(/\r?\n/).map(s=>s.split(",")),head=lines.shift();
 const rows=lines.map(z=>Object.fromEntries(head.map((k,i)=>[k,k==="state"?z[i]:z[i]===""?null:+z[i]])));
 const mean=a=>a.reduce((s,v)=>s+v,0)/a.length, sum=a=>a.reduce((s,v)=>s+v,0);
 const group=(a,f)=>Object.groupBy(a,f),eps=1e-8,assert=(v,msg)=>{if(!v)throw Error(msg)};
 assert(rows.length===1707&&new Set(rows.map(r=>r.unit_id)).size===1707,"row coverage");
 assert(rows.every(r=>Number.isFinite(r.candidate_rate)&&Number.isFinite(r.reference_rate)&&Number.isFinite(r.light)&&Math.abs(r.candidate_rate-r.reference_rate-r.rate_difference)<1e-8),"outcomes");
 const outcome={candidate:r=>r.candidate_rate,reference:r=>r.reference_rate,difference:r=>r.candidate_rate-r.reference_rate,common_mean:r=>(r.candidate_rate+r.reference_rate)/2};
 const crit=df=>{const z=1.95996398454;return z+(z**3+z)/(4*df)+(5*z**5+16*z**3+3*z)/(96*df**2)+(3*z**7+19*z**5+17*z**3-15*z)/(384*df**3)};
 function summary(a){const blocks=Object.values(group(a,r=>r.block));const n=a.length,g=blocks.length;const stats={};for(const [k,f] of Object.entries(outcome)){let m=mean(a.map(f));let se=g>1?Math.sqrt(g/(g-1)*sum(blocks.map(b=>sum(b.map(r=>f(r)-m))**2)))/n:null;stats[k]={mean:m,cluster_ci:se===null?null:[m-crit(g-1)*se,m+crit(g-1)*se],block_equal_mean:mean(blocks.map(b=>mean(b.map(f))))}}
 const cat={both_decline_candidate_more:0,candidate_declines_reference_nonnegative:0,both_nonnegative_candidate_lags:0};const counts={relative_decline:0,candidate_decline:0,reference_decline:0,both_decline:0,relative_gain:0,tie:0};
 for(const r of a){const c=r.candidate_rate,d=r.reference_rate;if(c < -eps)counts.candidate_decline++;if(d < -eps)counts.reference_decline++;if(c < -eps&&d < -eps)counts.both_decline++;if(c-d < -eps){counts.relative_decline++;if(c>=-eps)cat.both_nonnegative_candidate_lags++;else if(d>=-eps)cat.candidate_declines_reference_nonnegative++;else cat.both_decline_candidate_more++}else if(c-d>eps)counts.relative_gain++;else counts.tie++}
 assert(sum(Object.values(cat))===counts.relative_decline,"decomposition counts");
 return {n,blocks:g,stats,counts,relative_decline_decomposition:cat,percent_of_relative_decline:Object.fromEntries(Object.entries(cat).map(([k,v])=>[k,100*v/Math.max(1,counts.relative_decline)]))}
 }
 const scopes={all:rows,bright:rows.filter(r=>r.light>eps),darkening:rows.filter(r=>r.light< -eps),bright_ge1:rows.filter(r=>r.light>=1),bright_ge5:rows.filter(r=>r.light>=5),bright_maintained:rows.filter(r=>r.light>eps&&r.state==="maintained"),bright_little_water:rows.filter(r=>r.light>eps&&r.state==="little_initial_open_water")};
 const desc=Object.fromEntries(Object.entries(scopes).map(([k,a])=>[k,summary(a)]));
 // One common linear design; partial out block FE and covariates using modified Gram-Schmidt twice.
 const controls=["temp_trend","rain_trend","built","light0","temp0","rain0","built0","effort","days","spring","summer","autumn","start","span","years","island","nc","nr"];
 const water=["area0","freq0","area_trend","freq_trend"];
 const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
 function model(input,cols){let a=input.filter(r=>["light",...cols].every(k=>Number.isFinite(r[k])));let blocks=Object.values(group(a,r=>r.block)).filter(b=>b.length>=2);a=blocks.flat();let n=a.length,g=blocks.length;if(g<5||n<cols.length+g+5)return null;
 const demean=f=>blocks.flatMap(b=>{let v=b.map(f),m=mean(v);return v.map(x=>x-m)});
 let qs=[],drop=[];function residual(v){let z=v.slice();for(let j=0;j<2;j++)for(let q of qs){let k=dot(z,q);z=z.map((x,i)=>x-k*q[i])}return z}
 for(let k of cols){let v=demean(r=>r[k]),orig=Math.sqrt(dot(v,v));let z=residual(v),norm=Math.sqrt(dot(z,z));if(orig===0||norm/orig<1e-9)drop.push(k);else qs.push(z.map(x=>x/norm))}
 let x=residual(demean(r=>r.light/10)),xx=dot(x,x);if(xx<1e-12)return null;let df=n-g-qs.length-1;if(df<=0)return null;
 const ans={n,blocks:g,covariate_rank:qs.length,dropped:drop,residual_light_ss:xx,df,components:{}};
 for(const [k,f] of Object.entries(outcome)){let y=residual(demean(f)),b=dot(x,y)/xx;let e=y.map((v,i)=>v-b*x[i]);let pos=0,scores=[];for(let block of blocks){let s=0;for(let i=0;i<block.length;i++,pos++)s+=x[pos]*e[pos];scores.push(s)}let se=Math.sqrt(g/(g-1)*(n-1)/df*sum(scores.map(s=>s*s)))/xx;ans.components[k]={beta:b,se,cluster_ci:[b-crit(g-1)*se,b+crit(g-1)*se]};}
 assert(Math.abs(ans.components.candidate.beta-ans.components.reference.beta-ans.components.difference.beta)<1e-9,"coefficient identity");
 return ans;
 }
 const models={};for(const k of ["all","bright","bright_maintained","bright_little_water"]){const a=scopes[k];models[k]={block_only:model(a,[]),covariates:model(a,controls),water_adjusted:model(a,[...controls,...water])}}
 // Compare direction of relative disadvantage with each group's actual decline using common geography.
 const comparableBlocks=new Set(Object.entries(group(rows,r=>r.block)).filter(([k,a])=>a.some(r=>r.light>eps)&&a.some(r=>r.light< -eps)).map(([k])=>+k));
 const common=rows.filter(r=>comparableBlocks.has(r.block));const signGroups={bright:summary(common.filter(r=>r.light>eps)),darkening:summary(common.filter(r=>r.light< -eps))};
 const commonBlockDiff=Object.values(group(common,r=>r.block)).map(b=>{let a=b.filter(r=>r.light>eps),d=b.filter(r=>r.light< -eps);return Object.fromEntries(Object.entries(outcome).map(([k,f])=>[k,mean(a.map(f))-mean(d.map(f))]))});
 const commonBlockContrast=Object.fromEntries(Object.keys(outcome).map(k=>{let a=commonBlockDiff.map(r=>r[k]),m=mean(a),se=Math.sqrt(sum(a.map(x=>(x-m)**2))/(a.length-1)/a.length);return [k,{mean:m,block_t_interval:[m-crit(a.length-1)*se,m+crit(a.length-1)*se]}]}));
 return {n:rows.length,source_state_counts:Object.fromEntries(Object.entries(group(rows,r=>r.state)).map(([k,a])=>[k,a.length])),descriptive:desc,models,common_blocks_direction_comparison:{blocks:commonBlockDiff.length,groups:signGroups,equal_block_bright_minus_dark:commonBlockContrast},caution:"same selected wet candidates and wet references; not wet versus dry; no independent validation; recording rates not population abundance"}
}
console.log(JSON.stringify({source_ref:'6a9a484',source_blob:'1c025bcf6c28a6a3cd125ad05628169e126aef0d',...analyze(zlib.gunzipSync(b).toString('utf8'))},null,2));
