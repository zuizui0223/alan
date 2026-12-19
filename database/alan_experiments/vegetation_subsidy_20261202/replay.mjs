// Source-locked non-ALAN vegetation/subsidy reanalysis. Fetch from author's public repository.
import fs from 'node:fs';
import crypto from 'node:crypto';
import path from 'node:path';
const source={
  "repository": "mmccar26/KAL_Iceland_2021_Manuscript",
  "ref": "8fd7fb91da66246df06b2f73396bcb47f1219609",
  "inputs": [
    {
      "path": "Data/Midge Deposition Data Experiment 2.csv",
      "git_blob_sha": "e6f433ed09d7a8828ff58877954bc108ca7db940"
    },
    {
      "path": "Data/Canopy Interception Data Experiment 2.csv",
      "git_blob_sha": "9973298cb8f2276dbc2c7e493c8ea0c888cb5c0d"
    },
    {
      "path": "Data/Arthropod Data Main Experiment.csv",
      "git_blob_sha": "9126592765f2233d579e8cdc366bdfcbfebceadf"
    },
    {
      "path": "Data/Infall Trap Abundance Data Main Experiment.csv",
      "git_blob_sha": "3513873bfca46b1f45c8df6f12f07eda485cbfe2"
    }
  ],
  "doi": "10.1002/ecs2.3483"
};
function analyze(contents){
 const parse=s=>{const [h,...r]=s.trim().split(/\r?\n/).map(x=>x.split(","));if(r.some(x=>x.length!==h.length))throw Error("CSV fields");return r.map(x=>Object.fromEntries(h.map((k,i)=>[k,x[i]])))};
 const [dep,can,art,infall]=contents.map(parse);const A=(c,m)=>{if(!c)throw Error(m)};
 const mean=a=>a.reduce((s,v)=>s+v,0)/a.length;
 const group=(a,f)=>{const m=new Map();for(const r of a){const k=f(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r)}return m};
 const quant=(v,p)=>{const a=[...v].sort((x,y)=>x-y);if(!a.length)return null;const j=(a.length-1)*p,k=Math.floor(j);return a[k]+(a[Math.min(k+1,a.length-1)]-a[k])*(j-k)};
 const n=19999;let state=20261202;const rnd=()=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return state/4294967296};
 function estimate(units,calc){
   if(!units.length)return null;const x=calc(units),draw=[];
   for(let i=0;i<n;i++){const v=calc(Array.from({length:units.length},()=>units[Math.floor(rnd()*units.length)]));if(Number.isFinite(v))draw.push(v)}
   const loo=units.length>1?units.map((_,i)=>calc(units.filter((_,j)=>i!==j))).filter(Number.isFinite):[];
   return {estimate:Number.isFinite(x)?x:null,n_units:units.length,bootstrap95:[quant(draw,.025),quant(draw,.975)],valid_draws:draw.length,loo_range:loo.length?[Math.min(...loo),Math.max(...loo)]:null};
 }
 const days=(a,b)=>(Date.parse(b)-Date.parse(a))/86400000;
 A(dep.length===48&&can.length===24&&art.length===48&&infall.length===144,"source sizes");
 const key=r=>`${r.Plot}/${r["Extraction.Date"]}`;
 const rawGroups=group(dep,key),visit=[];
 for(const [k,rs] of rawGroups){
    const a=rs.find(x=>x.Trap==="Infall"),b=rs.find(x=>x.Trap==="Pitfall");
    A(rs.length===2&&a&&b&&a.Treatment===b.Treatment&&+a.Pair+4===+b.Pair&&a["Set.Date"]===b["Set.Date"],"trap identity "+k);
    const d=days(a["Set.Date"],a["Extraction.Date"]);A(d>0,"effort");
    for(const r of rs)A(+r["Total.C"]+ +r["Total.T"]===+r.Total,"total");
    const i=+a.Total,p=+b.Total;A(i>0&&p>=0,"nonnegative");
    const c=can.find(x=>x.Plot===a.Plot&&new Date(x.Date).getTime()===new Date(a["Extraction.Date"]).getTime());
    A(c&&c.Treatment===a.Treatment,"derived link "+k);
    visit.push({plot:+a.Plot,pair:+a.Pair,structure:a.Treatment,date:a["Extraction.Date"],days:d,infall:i,pitfall:p,source_interception:+c["P.intercepted"],recalculated_interception:(i-p)/(i+p),reported_pitfall_proportion:+c["Pitfall.proportion"],recalculated_pitfall_proportion:p/(i+p)});
 }
 const canopyAudit={interception_mismatch:visit.filter(r=>Math.abs(r.source_interception-r.recalculated_interception)>1e-8),pitfall_proportion_mismatch:visit.filter(r=>Math.abs(r.reported_pitfall_proportion-r.recalculated_pitfall_proportion)>1e-8)};
 const plots=[...group(visit,r=>r.plot)].map(([id,rs])=>{A(rs.length===3&&new Set(rs.map(r=>r.structure)).size===1&&new Set(rs.map(r=>r.pair)).size===1,"plot support");const i=rs.reduce((s,r)=>s+r.infall,0),p=rs.reduce((s,r)=>s+r.pitfall,0),d=rs.reduce((s,r)=>s+r.days,0);return {plot:id,pair:rs[0].pair,structure:rs[0].structure,days:d,infall_rate:i/d,pitfall_rate:p/d,mean_interception:mean(rs.map(r=>r.recalculated_interception)),pooled_interception:(i-p)/(i+p),pitfall_to_infall:p/i}});
 const pairs=[...group(plots,r=>r.pair)].map(([pair,rs])=>{A(rs.length===2&&new Set(rs.map(r=>r.structure)).size===2,"pair support");return {pair,tall:rs.find(r=>r.structure==="Tall"),short:rs.find(r=>r.structure==="Short")}});
 const canopy={plot_values:plots,paired_plot_sets:pairs.length,audit:canopyAudit,tall_short_means:Object.fromEntries(["Tall","Short"].map(g=>[g,Object.fromEntries(["infall_rate","pitfall_rate","mean_interception","pooled_interception","pitfall_to_infall"].map(k=>[k,mean(plots.filter(r=>r.structure===g).map(r=>r[k]))]))])),effects:Object.fromEntries(["infall_rate","pitfall_rate","pitfall_to_infall","mean_interception","pooled_interception"].map(k=>[k,estimate(pairs,u=>k.includes("interception")?mean(u.map(r=>r.tall[k]-r.short[k])):mean(u.map(r=>r.tall[k]))/mean(u.map(r=>r.short[k])))]))};
 const arms=["C","IT","MI","I"];const tags={C:["Midges","Tall"],IT:["No midges","Tall"],MI:["Midges","Short"],I:["No midges","Short"]};
 const allPlots=[...group(infall,r=>r.Plot)].map(([id,rs])=>{A(rs.length===6&&new Set(rs.map(r=>r.Treatment)).size===1&&new Set(rs.map(r=>r.Block)).size===1,"main infall structure");const z=rs[0];A(tags[z.Treatment].join("/")===`${z.Midges}/${z.Structure}`,"labels");return {plot:id,block:z.Block,treatment:z.Treatment,...Object.fromEntries(["2017","2018","all"].map(y=>{const a=rs.filter(r=>y==="all"||r["Extraction.Date"].startsWith(y));return ["infall_"+y,a.reduce((s,r)=>s+ +r.Total,0)/a.reduce((s,r)=>s+days(r["Set.Date"],r["Extraction.Date"]),0)]}))}});
 const taxfields={predators:["Mesostigmata","Linyphiidae","Staphylinidae","Opiliones"],herbivores:["Aphididae","Auchenorrhyncha","Coccoidea"],spiders_identified:["Araneae","Linyphiidae","Lycosidae","Gnaphosidae","Thomisidae"],total:["Total"]};
 const complete=art.filter(r=>r.Time==="2"&&Object.values(r).every(v=>v!=="NA"&&v!==""));
 A(complete.length===23,"final complete row count");const artmap=new Map(complete.map(r=>[r.Plot,r]));
 const combined=allPlots.map(r=>{const a=artmap.get(r.plot);if(a)A(a.Block===r.block&&a.Treatment===r.treatment,"same plot");return {...r,...Object.fromEntries(Object.entries(taxfields).map(([k,f])=>[k,a?f.reduce((s,c)=>s+ +a[c],0):null]))}});
 const blocks=[...group(combined,r=>r.block)].map(([block,rs])=>{A(rs.length===4&&new Set(rs.map(r=>r.treatment)).size===4,"four arms");return {block,...Object.fromEntries(rs.map(r=>[r.treatment,r]))}});
 const rr=(b,k,x,y)=>mean(b.map(r=>r[x][k]))/mean(b.map(r=>r[y][k]));
 const main={complete_final_plots:complete.length,missing_final_plots:combined.filter(r=>r.predators===null).map(r=>r.plot),plots:combined,endpoint_results:{}};
 for(const k of ["infall_all","infall_2017","infall_2018","predators","herbivores","spiders_identified","total"]){
   const b=blocks.filter(r=>arms.every(a=>r[a][k]!==null));
   const tall=blocks.filter(r=>["C","IT"].every(a=>r[a][k]!==null)),short=blocks.filter(r=>["MI","I"].every(a=>r[a][k]!==null));
   const commonT=estimate(b,z=>rr(z,k,"C","IT")),commonS=estimate(b,z=>rr(z,k,"MI","I"));
   main.endpoint_results[k]={all_arm_n:Object.fromEntries(arms.map(a=>[a,combined.filter(r=>r.treatment===a&&r[k]!==null).length])),common_block_n:b.length,common_block_arm_means:Object.fromEntries(arms.map(a=>[a,mean(b.map(r=>r[a][k]))])),access_tall:estimate(tall,z=>rr(z,k,"C","IT")),access_short:estimate(short,z=>rr(z,k,"MI","I")),access_tall_common:commonT,access_short_common:commonS,tall_vs_short_access_interaction:estimate(b,z=>rr(z,k,"C","IT")/rr(z,k,"MI","I")),interaction_difference:estimate(b,z=>mean(z.map(r=>(r.C[k]-r.IT[k])-(r.MI[k]-r.I[k]))))};
 }
 return {source_rows:{deposition:dep.length,interception:can.length,arthropods:art.length,main_infall:infall.length},bootstrap_draws:n,canopy,main,scope:"Two experiments within one non-ALAN programme. Pair labels for canopy and randomised main blocks are sampling units; bootstraps descriptive, especially k=4/5. Infall/pitfall ratio measures trap counts not individual interception or actual predation; canopy and arthropod results not a mediation analysis. Midge-access cages also affect other flying insects. No wetness or ALAN manipulation."};
}
const root=process.argv[2];if(!root)throw Error('Provide checkout of source repository at pinned commit');
const inputs=source.inputs.map(({path:p,git_blob_sha})=>{const b=fs.readFileSync(path.join(root,p));if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==git_blob_sha)throw Error('source changed '+p);return b.toString('utf8')});
console.log(JSON.stringify({source,...analyze(inputs)},null,2));
