// Usage: node scripts/analysis/alan_resource_function_saturation_envelope_20261129.mjs <repo-root>
import fs from 'node:fs';import path from 'node:path';import {createHash} from 'node:crypto';
const sources={
  "park": {
    "path": "database/alan_experiments/parkinson_independent/unit_values.csv",
    "blob": "bcd72974776d1e3f46056bab525aa98eb3813f85"
  },
  "robert": {
    "path": "database/alan_experiments/stage_discordance_20261125/order_and_consumer_stage_20261126.json",
    "blob": "de98a11fd5ab467456d4593d9c07f9994fee1fa7"
  },
  "sand": {
    "path": "database/alan_experiments/stage_discordance_20261125/aphid_mummy_stage_two_programmes_20261126.json",
    "blob": "1dbb80748821dd86f69159572444d54ed06ab573"
  },
  "core": {
    "path": "database/alan_experiments/stage_discordance_20261125/cross_system_stage_profiles_summary_20261128.json",
    "blob": "69100055209248e153545ef943878d3e2e456a49"
  }
};
const raw=Object.fromEntries(Object.entries(sources).map(([k,v])=>{const b=fs.readFileSync(path.join(process.argv[2],v.path));if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==v.blob)throw Error('source changed '+k);return [k,b.toString('utf8')]}));
function analyze(raw){
 const [h,...l]=raw.park.trim().split(/\r?\n/);const header=h.split(",");const park=l.map(s=>Object.fromEntries(s.split(",").map((x,i)=>[header[i],x])));
 const robert=JSON.parse(raw.robert),sand=JSON.parse(raw.sand),core=JSON.parse(raw.core);
 const mean=a=>a.reduce((s,v)=>s+v,0)/a.length;
 const q=(a,p)=>{const s=[...a].sort((a,b)=>a-b),i=(s.length-1)*p,j=Math.floor(i);return s[j]+(s[Math.min(j+1,s.length-1)]-s[j])*(i-j)};
 function paired(rows,up,down){return {lit:rows.map(x=>[x.lit[up],x.lit[down]]),dark:rows.map(x=>[x.dark[up],x.dark[down]]),paired:true}}
 const cases={
 Parkinson2016:{lit:park.filter(x=>x.treatment==="ALAN").map(x=>[+x.P2020_aquatic_pan+ +x.P2020_terrestrial_pan,+x.P2020_prey_in_web_mean_3dates]),dark:park.filter(x=>x.treatment==="no ALAN").map(x=>[+x.P2020_aquatic_pan+ +x.P2020_terrestrial_pan,+x.P2020_prey_in_web_mean_3dates]),paired:false},
 Robert2025:paired(robert.robert.cases["A+FW+CW"].post.blocks,"all_insects","buzzes"),
 Sanders2016:paired(sand.p16.all.rows,"A","M"),
 Sanders2017:paired(sand.p17.species_only.all_available.rows,"A","M")
 };
 // Any common nonnegative nondecreasing concave response, including a background intercept,
 // is a nonnegative sum of constant, linear and capped-linear functions on observed support.
 // All dark means of each included basis must be positive.
 function envelope(L,D){
 const x=L.map(v=>v[0]),y=D.map(v=>v[0]),u=mean(x)/mean(y),cuts=[...new Set([...x,...y].filter(v=>v>0))].sort((a,b)=>a-b);
 const basis=[{kind:"constant",k:null,rr:1},{kind:"linear",k:null,rr:u},...cuts.map(k=>({kind:"cap",k,rr:mean(x.map(v=>Math.min(v,k)))/mean(y.map(v=>Math.min(v,k)))}))];
 const lo=basis.reduce((a,b)=>a.rr<=b.rr?a:b),hi=basis.reduce((a,b)=>a.rr>=b.rr?a:b);
 const fsd=cuts.every(k=>x.filter(v=>v>=k).length/x.length>=y.filter(v=>v>=k).length/y.length-1e-12);
 return {lo,hi,basis,first_order_dominance:fsd};
 }
 function evaluate(L,D){const ud=mean(D.map(v=>v[0])),fd=mean(D.map(v=>v[1])),ul=mean(L.map(v=>v[0])),fl=mean(L.map(v=>v[1]));if(ud<=0||fd<=0||ul<=0||fl<=0)return null;const U=ul/ud,F=fl/fd,e=envelope(L,D),lo=e.lo.rr,hi=e.hi.rr;
 const gap=F<lo?Math.log(F/lo):F>hi?Math.log(F/hi):0;
 const s=Math.abs(U-1)>1e-12?(U/F-1)/(U-1):null;
 return {U,F,F_over_U:F/U,means:{ud,fd,ul,fl},aggregate_saturation_s:s,aggregate_compatible:s!==null?s>=-1e-12&&s<=1+1e-12:Math.abs(F-1)<1e-12,compatible:Math.abs(gap)<1e-12,required_log_shift:gap,required_ratio_shift:Math.exp(gap),range:[lo,hi],envelope:e};
 }
 let state=20261129;const rand=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state/4294967296};
 const results=[];
 for(const [id,v] of Object.entries(cases)){
 const p=evaluate(v.lit,v.dark);const c=core.core.find(x=>x.id===id);if(Math.abs(p.U-c.upstream_RR)>1e-10||Math.abs(p.F-c.downstream_RR)>1e-10)throw Error("replay mismatch "+id);
 const dmin=Math.min(...v.dark.map(x=>x[0])),dmax=Math.max(...v.dark.map(x=>x[0]));
 const support={dark_min:dmin,dark_max:dmax,light_min:Math.min(...v.lit.map(x=>x[0])),light_max:Math.max(...v.lit.map(x=>x[0])),lit_within_dark_range:v.lit.filter(x=>x[0]>=dmin&&x[0]<=dmax).length,n_lit:v.lit.length};
 const bs=[];let invalid=0;function take(a,b){const k=a.map(()=>Math.floor(rand()*a.length));return [k.map(i=>a[i]),b?k.map(i=>b[i]):null]}
 const B=20000;
 for(let i=0;i<B;i++){const [L,D]=v.paired?take(v.lit,v.dark):[take(v.lit)[0],take(v.dark)[0]];const a=evaluate(L,D);if(!a){invalid++;continue}bs.push({U:a.U,F:a.F,relative:a.F_over_U,low:a.range[0],high:a.range[1],gap:a.required_log_shift,compatible:a.compatible});}
 const quant=k=>[q(bs.map(x=>x[k]),.025),q(bs.map(x=>x[k]),.975)];
 // Paired delta intervals use joint scores, independent arms use arm-level scores.
 const t={3:3.182446,5:2.570582,9:2.262157}[v.lit.length-1];
 const logRatioVariance=k=>{let a=v.lit.map(x=>x[k]),b=v.dark.map(x=>x[k]),A=mean(a),B=mean(b),n=a.length;if(v.paired){let s=a.map((x,i)=>x/A-b[i]/B);return s.reduce((z,x)=>z+x*x,0)/(n*(n-1))}return a.reduce((z,x)=>z+(x/A-1)**2,0)/(a.length*(a.length-1))+b.reduce((z,x)=>z+(x/B-1)**2,0)/(b.length*(b.length-1))};
 const ci=k=>{let R=k===0?p.U:p.F,V=logRatioVariance(k);return [Math.exp(Math.log(R)-t*Math.sqrt(V)),Math.exp(Math.log(R)+t*Math.sqrt(V))]};
 const bsummary={draws:B,valid:bs.length,invalid,compatibility_fraction:bs.filter(x=>x.compatible).length/bs.length,below_envelope_fraction:bs.filter(x=>x.gap< -1e-12).length/bs.length,above_envelope_fraction:bs.filter(x=>x.gap>1e-12).length/bs.length,upstream_ci:quant("U"),downstream_ci:quant("F"),gap_ratio_ci:quant("gap").map(Math.exp),relative_ci:quant("relative")};
 results.push({id,paired:v.paired,units:v,point:p,support,nominal_delta_intervals:{U:ci(0),F:ci(1)},bootstrap:bsummary});
 }
 return {definition:"Diagnostic of common nonnegative nondecreasing concave relation F=f(U), not a causal functional response. Discrete support envelope of ratios from constant, linear and min(U,k) bases; weighted means across observed arm units. For a common f, ratio is a convex combination with dark-basis mean weights, hence bounds are sharp on sampled support. Aggregate saturation fraction s=(U/F-1)/(U-1) assumes arm means alone; s in [0,1] is compatible with a Michaelis-Menten curve or limits. Ratios from measured proxies, not population production or consumption. Block means are aggregates over lights, so nonlinear averaging can alter actual unit-level bounds. Bootstrap is a descriptive joint resampling diagnostic, not a p-value or identified uncertainty for f. Fish assignment lost for Parkinson; independent within-arm resampling approximate; tiny n for all. No new independent experiment, no formal ALAN adoption.",seed:20261129,results};
}
console.log(JSON.stringify({sources,...analyze(raw)},null,2));
