// node scripts/analysis/alan_taxonomic_capture_function_gate_20261130.mjs <2016 CSV> <2022 trap CSV> <2022 taxon CSV>
import fs from 'node:fs';import {createHash} from 'node:crypto';
const inputs=[
  {
    "repo": "LizzParkinson/ALAN_Data",
    "ref": "6985359fd29dfe321c740691bf97ea9d564db769",
    "path": "Aquatic and Terrestrial Invertebrate Inputs.csv",
    "sha": "4e2b7065d67e0604ca121ea26c96b5db6d64de94"
  },
  {
    "repo": "zuizui0223/alan",
    "ref": "c6f1ecb9d5109364156a2b2525ca2df796c2af72",
    "path": "database/alan_experiments/parkinson2023_sources/trap_units.csv",
    "sha": "c544c4af5c39677f8d5d4bacbd40ef2a518868fb"
  },
  {
    "repo": "zuizui0223/alan",
    "ref": "c6f1ecb9d5109364156a2b2525ca2df796c2af72",
    "path": "database/alan_experiments/parkinson2023_sources/taxon_counts.csv",
    "sha": "d99b0e97d6608d8420342394ca5e9c65a89011c5"
  }
];
const raw=process.argv.slice(2).map((p,i)=>{const b=fs.readFileSync(p);if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==inputs[i].sha)throw Error('source mismatch');return b.toString('utf8')});
function analyze(raw){
function csv(s){const [head,...lines]=s.trim().split(/\r?\n/);const h=head.split(",").map(x=>x.trim());return lines.map(l=>{const v=l.split(",");if(v.length!==h.length)throw Error("columns "+v.length+" expected "+h.length);return Object.fromEntries(h.map((k,i)=>[k,v[i].trim()]))})}
const [a,b,c]=raw.map(csv);
const sum=x=>x.reduce((s,v)=>s+v,0),mean=x=>sum(x)/x.length;
const groups={mayfly:["caenidae","baetidae"],midge_mosquito:["chironomidae","culicidae"],other_diptera:["ceratopogonidae","tabanidae","sciomyzidae","ephydridae","empididae","tipulidae","dolichopodidae","muscidae","agromyzidae","simuliidae"],moths:["cosmopterygidae","cosmopterigidae","noctuidae","noctuoidae","arctiinae","erebidae","geometridae"],caddisfly:["hydropsychidae","limnephilidae","hydroptilidae","hydroptillidae","phryganeidae","polycentropodidae","leptoceridae","rhyacophilidae","helicopsyche","psychomiidae"]};
const keys=[...Object.keys(groups),"other"];const mapping=Object.fromEntries(Object.entries(groups).flatMap(([g,fs])=>fs.map(f=>[f,g])));
function alloc(counts){const q=Object.fromEntries(keys.map(k=>[k,0]));for(const [f,n] of Object.entries(counts)){if(!Number.isInteger(n)||n<0)throw Error("bad count");q[mapping[f]??"other"]+=n}q.total=sum(Object.values(q));return q}
const old=a.map(x=>{const fs=Object.entries(x).filter(([k])=>/^# [A-Za-z]+ \([A-Za-z]\)/.test(k));const counts=Object.fromEntries(fs.map(([k,v])=>[k.match(/^# ([A-Za-z]+)/)[1].toLowerCase(),+v]));return {id:x["Mesocosm ID"],arm:x.Treatment,habitat:"littoral",counts,reported:+x["# individual invertebrates"],...alloc(counts)}});
const newer=b.map(x=>{const counts={};for(const t of c.filter(t=>t.unit_id===x.unit_id))counts[t.family_source_spelling]=(counts[t.family_source_spelling]??0)+ +t.count;return {id:x.unit_id,arm:x.colour,habitat:x.habitat,counts,reported:+x.all_invertebrate_capture,...alloc(counts)}});
if(old.length!==20||newer.length!==30||c.length!==193||sum(newer.map(x=>x.total))!==4699||newer.some(x=>x.total!==x.reported))throw Error("source dimensions");
const oldDiff=old.filter(x=>x.total!==x.reported).map(x=>({id:x.id,reported:x.reported,sum:x.total}));
function means(arr){return Object.fromEntries([...keys,"total"].map(k=>[k,mean(arr.map(x=>x[k]))]))}
function combine(arr){return Object.fromEntries([...keys,"total"].map(k=>[k,mean(arr.map(x=>x[k]))]))}
function contrasts(L,D){
let delta=L.total-D.total;const rows=keys.map(k=>({group:k,dark:D[k],lit:L[k],delta:L[k]-D[k],RR:D[k]>0?L[k]/D[k]:null,dark_share:D[k]/D.total,lit_share:L[k]/L.total,share_delta:L[k]/L.total-D[k]/D.total,increment_contribution:delta!==0?(L[k]-D[k])/delta:null,relative_RR:D[k]>0&&D.total>0?(L[k]/D[k])/(L.total/D.total):null}));
if(Math.abs(sum(rows.map(x=>x.delta))-delta)>1e-8)throw Error("delta");
const may=rows.find(x=>x.group==="mayfly"),dip=rows.find(x=>x.group==="midge_mosquito"),moths=rows.find(x=>x.group==="moths");
return {L,D,total_RR:L.total/D.total,total_increment:delta,rows,mayfly_increment_share:may.increment_contribution,midge_share_delta:dip.share_delta,midge_RR:dip.RR,mayfly_RR:may.RR,mayfly_vs_midge_RRR:dip.RR>0&&may.RR!==null?may.RR/dip.RR:null,moth_RR:moths.RR,remaining_RR:(L.total-L.mayfly)/(D.total-D.mayfly)};
}
const lit=old.filter(x=>x.arm==="ALAN"),dark=old.filter(x=>x.arm==="no ALAN");if(lit.length!==10||dark.length!==10)throw Error("old arms");
const hs=["littoral","riparian"],cs=["purple","green","red","white"],cell=Object.fromEntries(hs.flatMap(h=>["dark",...cs].map(k=>[h+"|"+k,newer.filter(x=>x.arm===k&&x.habitat===h)])));if(Object.values(cell).some(x=>x.length!==3))throw Error("new cells");
function newEst(cell,menu,habitats){const L=combine(habitats.flatMap(h=>menu.map(k=>means(cell[h+"|"+k])))),D=combine(habitats.map(h=>means(cell[h+"|dark"])));return contrasts(L,D)}
const oldEst=contrasts(means(lit),means(dark)),newCases=[];
for(const h of [hs,...hs.map(x=>[x])])for(const menu of [cs,...cs.map(x=>[x]),["green","red","white"]])newCases.push({habitats:h,menu,...newEst(cell,menu,h)});
const combined=newCases[0],shore=newCases.find(x=>x.habitats.length===1&&x.habitats[0]==="littoral"&&x.menu.length===4),land=newCases.find(x=>x.habitats.length===1&&x.habitats[0]==="riparian"&&x.menu.length===4);
const spatial=keys.map(k=>{let a=shore.rows.find(x=>x.group===k),b=land.rows.find(x=>x.group===k);let totalL=a.lit+b.lit,totalD=a.dark+b.dark;return {group:k,dark_littoral_share:totalD>0?a.dark/totalD:null,light_littoral_share:totalL>0?a.lit/totalL:null,shore_increment:a.delta,riparian_increment:b.delta,spatial_increment:a.delta-b.delta}});
let state=20261130;const rand=()=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return state/4294967296},resample=x=>x.map(()=>x[Math.floor(rand()*x.length)]);
const stats=["mayfly_increment_share","midge_share_delta","mayfly_vs_midge_RRR","mayfly_RR","midge_RR","moth_RR","remaining_RR","total_RR"];
const qs=(a,p)=>{let s=[...a].sort((a,b)=>a-b);if(!s.length)return null;let i=(s.length-1)*p,j=Math.floor(i);return s[j]+(s[Math.min(j+1,s.length-1)]-s[j])*(i-j)};
const boot={old:[],newer:[],littoral:[],riparian:[]};
for(let i=0;i<15000;i++){let x=contrasts(means(resample(lit)),means(resample(dark)));const cc=Object.fromEntries(Object.entries(cell).map(([k,v])=>[k,resample(v)]));boot.old.push(x);boot.newer.push(newEst(cc,cs,hs));boot.littoral.push(newEst(cc,cs,["littoral"]));boot.riparian.push(newEst(cc,cs,["riparian"]))}
const intervals=Object.fromEntries(Object.entries(boot).map(([k,bb])=>[k,Object.fromEntries(stats.map(s=>{let t=bb.filter(x=>Number.isFinite(x[s])).map(x=>x[s]);return [s,{valid:t.length,interval:[qs(t,.025),qs(t,.975)]}]}))]));
return {dimensions:{old:old.length,newer:newer.length,old_family_columns:Object.keys(old[0].counts).length,new_taxa:new Set(c.map(x=>x.family_source_spelling)).size,old_reported_total:sum(old.map(x=>x.reported)),old_family_total:sum(old.map(x=>x.total)),new_total:sum(newer.map(x=>x.total)),oldDiff},groups,oldEst,newCases,spatial,intervals,scope:"Two distinct Michigan physical programmes in one research lineage. Group definitions are disjoint taxonomic categories, not measured functional guilds. Mayflies have nonfunctional adult mouthparts but incidental pollen transport is possible; midge/mosquito families contain known flower visitors, not all individuals pollinators; other Diptera and moth labels heterogeneous. Caenidae+Baetidae are mayflies; absent labels contribute zero recorded catches only. Caddisflies not classified as nonpollinators. Counts of arthropods not biomass, nectar intake, flower visits, or pollen deposition. 2016 family-column sums (preserve disagreements with source totals); 2022 equal colour and placement means, not raw pooled light vs dark with unequal sample effort. Bootstrap resamples independent arms (fish allocation unavailable) or traps within 10 cells, assumes conditional independence, not independent geographical replication. Nonfinite ratios omitted only in bootstrap summaries and valid n recorded. No meta pooling, no new study programme."}
}
console.log(JSON.stringify({inputs,...analyze(raw)},null,2));
