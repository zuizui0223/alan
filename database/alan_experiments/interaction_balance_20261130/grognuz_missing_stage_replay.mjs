import fs from 'node:fs';import crypto from 'node:crypto';
const b=fs.readFileSync('database/alan_experiments/stage_discordance_20261125/grognuz2026_tableS3_transcription_20261126.csv');if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='433e67105583796668005904ba8383923e880218')throw Error('source mismatch');
function analyze(csv){
 const a=csv.trim().split(/\r?\n/).map(l=>l.split(",")),h=a.shift(),rows=a.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])));
 if(rows.length!==448||rows.filter(x=>x.seeds==="").length!==23)throw Error("source dimensions");
 const group=(a,k)=>Object.groupBy(a,r=>r[k]),mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
 const report={};
 for(const [sp,rs] of Object.entries(group(rows,"species"))){
  const blocks=group(rs,"block"),dates=group(rs,"date"),max=Math.max(...rs.filter(r=>r.seeds!=="").map(r=>+r.seeds));
  for(const z of Object.values(blocks))if(z.length!==16||new Set(z.map(x=>x.slot)).size!==16||z.some(x=>!["D0","D1","L0","L1"].includes(x.arm)||x.visits===""||!Number.isFinite(+x.visits)))throw Error("block support");
  const ndate=Object.keys(dates).length,nblock=Object.keys(blocks).length;
  for(const weighting of ["equal_date","equal_round"]){
   const arms={};
   for(const arm of ["D0","D1","L0","L1"]){
    const z=rs.filter(r=>r.arm===arm),wt=x=>weighting==="equal_round"?1/(nblock*4):1/(ndate*new Set(dates[x.date].map(y=>y.block)).size*4);
    const v=z.reduce((s,x)=>s+wt(x)*(+x.visits),0),s=z.reduce((s,x)=>s+wt(x)*(x.seeds===""?0:+x.seeds),0),m=z.reduce((s,x)=>s+wt(x)*(x.seeds===""?1:0),0);
    arms[arm]={visits:v,seed_lower:s,missing_weight:m,missing_count:z.filter(x=>x.seeds==="").length,n:z.length};
   }
   const aggregate=(ks)=>Object.fromEntries(["visits","seed_lower","missing_weight"].map(k=>[k,mean(ks.map(a=>arms[a][k]))]));
   const compare=(D,L)=>{
    const d=aggregate(D),l=aggregate(L),vrr=l.visits/d.visits;
    const low=l.seed_lower/(d.seed_lower+max*d.missing_weight),high=(l.seed_lower+max*l.missing_weight)/d.seed_lower;
    const tipping=(vrr*d.seed_lower-l.seed_lower)/l.missing_weight;
    const tippingEqualDenom=l.missing_weight-vrr*d.missing_weight;
    const tippingEqual=tippingEqualDenom!==0?(vrr*d.seed_lower-l.seed_lower)/tippingEqualDenom:null;
    return {visits_rr:vrr,seed_rr_bounds:[low,high],seed_per_visit_rr_bounds:[low/vrr,high/vrr],baseline_zero_missing_stage_rr:(l.seed_lower/d.seed_lower)/vrr,lit_missing_mean_to_reach_proportionality_if_dark_missing_zero:Number.isFinite(tipping)?tipping:null,common_missing_mean_for_proportionality:Number.isFinite(tippingEqual)?tippingEqual:null,lit_missing_mean_required_dark_missing_scenario:[0,max].map(v=>l.missing_weight>0?(vrr*(d.seed_lower+d.missing_weight*v)-l.seed_lower)/l.missing_weight:null),shared_missing_scenario_stage_rr:[0,max].map(m=>(l.seed_lower+m*l.missing_weight)/(d.seed_lower+m*d.missing_weight)/vrr),direction_identified_at_scenario_max:high/vrr<1?"attenuation":low/vrr>1?"amplification":"not_identified"};
   }
   const c={no_slug:compare(["D0"],["L0"]),slug:compare(["D1"],["L1"]),both_equal:compare(["D0","D1"],["L0","L1"])};
   // Both visit denominators are fixed over all deployment slots; no missing outcome is recoded.
   report[sp+"_"+weighting]={n:rs.length,blocks:nblock,dates:ndate,max_observed_seeds:max,arms,c};
  }
 }
 return {scope:"Scenario-bound on seed count, conditional on missing seed counts lying in [0,max observed within species]. Visits use all deployed slots, not seed-complete slots. Not a biological bound, no independent lighting inference, not per-visit efficiency.",results:report};
}
console.log(JSON.stringify(analyze(b.toString('utf8')),null,2));
