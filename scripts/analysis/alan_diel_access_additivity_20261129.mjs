// Run: node scripts/analysis/alan_diel_access_additivity_20261129.mjs path/to/dajiuhu_diel_pollen_20261129.json
import fs from 'node:fs';
import {createHash} from 'node:crypto';
const b=fs.readFileSync(process.argv[2]);
const sha=createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
if(sha!=='2147964d4790fa51627d8bdc42a52889e29c207e')throw Error('unexpected source blob');
function analyze(d){
 const median=x=>{const a=[...x].sort((a,b)=>a-b);return a.length?(a[Math.floor((a.length-1)/2)]+a[Math.ceil((a.length-1)/2)])/2:null};
 const modes=["as_recorded","equal_weight_ids_within_arm","exclude_inconsistent_totals"];
 const auto=new Set(["Polygonum nepalense","Sanguisorba officinalis"]);
 const panels=modes.map(mode=>{
  const rows=Object.entries(d.species_results).map(([name,v])=>{
   const a=v[mode].arms;
   const row={name,night_detected:d.access_by_detection_in_night_transport_network.yes.species.includes(name),author_autogamous:auto.has(name)};
   for(const ep of ["deposited","germinated"]){
    const [B,D,N,O]=["autogamy","day","night","control"].map(k=>a[k][ep]);
    if(!(O>0&&O>B))throw Error("undefined baseline contrast");
    row[ep]={B,D,N,O,baseline:B/O,raw_day_retention:D/O,adjusted_day_retention:(D-B)/(O-B),night_only_increment:(N-B)/(O-B),night_increment_with_day:(O-D)/(O-B),additive_predicted_over_open:(D+N-B)/O,interaction_open_scaled:(O-D-N+B)/O,interaction_adjusted:(O-D-N+B)/(O-B)};
   }
   return row;
  });
  const summaries=["deposited","germinated"].map(ep=>({ep,positive_interaction:rows.filter(x=>x[ep].interaction_open_scaled>0).length,all_night_only_positive:rows.every(x=>x[ep].N>x[ep].B),median_interaction:median(rows.map(x=>x[ep].interaction_open_scaled)),groups:[false,true].flatMap(exclude_autogamous=>[true,false].map(night_detected=>{
   const s=rows.filter(x=>x.night_detected===night_detected&&(!exclude_autogamous||!x.author_autogamous));
   return {exclude_autogamous,night_detected,n:s.length,medians:Object.fromEntries(["baseline","raw_day_retention","adjusted_day_retention","night_only_increment","night_increment_with_day","interaction_adjusted"].map(k=>[k,median(s.map(x=>x[ep][k]))]))};
  }))}));
  return {mode,rows,summaries};
 });
 const stability=panels[0].rows.map((x,i)=>({name:x.name,...Object.fromEntries(["deposited","germinated"].map(ep=>[ep,panels.every(p=>Math.sign(p.rows[i][ep].interaction_open_scaled)===Math.sign(x[ep].interaction_open_scaled))]))}));
 return {source:"Teng et al. 2024; 10.1016/j.gecco.2024.e02798; secondary calculation from prior source-audited four-arm means",source_blob:"2147964d4790fa51627d8bdc42a52889e29c207e",scope:"One wetland programme; no ALAN treatment. B is bagged baseline, not proven genetic self-fertilization. Interaction contrasts are descriptive on additive scale, not tests of synergy. Species equally weighted in summaries; no site, round or matched covariance available. Author autogamous grouping is derived from the same experiment; exclusion is a sensitivity, not independent validation. Night pollen non-detection is not absence.",panels,stability};
}
console.log(JSON.stringify(analyze(JSON.parse(b.toString('utf8'))),null,2));
