import fs from 'node:fs';import crypto from 'node:crypto';
const b=fs.readFileSync('database/alan_experiments/lu_sources/visitation_original_rows.csv');if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='e2d28d9ba7e5e374fac98b85b53f9b687cf62813')throw Error('source mismatch');
function analyze(csv){
 const a=csv.trim().split(/\r?\n/).map(l=>l.split(",")),h=a.shift(),rows=a.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])));
 const cols=["abundance","D_abundance","H_abundance","L_abundance","C_abundance","O_abundance"],guilds=cols.slice(1);
 if(rows.length!==400)throw Error("rows");for(const r of rows)for(const k of cols){r[k]=+r[k];if(!Number.isFinite(r[k])||r[k]<0)throw Error("counts")}
 const session=r=>[r.sampling_time,r.treatment,r.block,r.time,r.repeat].join("|"),groups=Object.groupBy(rows,session),dup=Object.values(groups).filter(g=>g.length>1);
 if(Object.keys(groups).length!==397||dup.length!==3||dup.reduce((s,x)=>s+x.length,0)!==6)throw Error("keys");
 const mean=x=>x.reduce((s,v)=>s+v,0)/x.length,variance=x=>{const m=mean(x);return x.reduce((s,v)=>s+(v-m)**2,0)/(x.length-1)},tcrit=2.7764451051977987;
 const modes={all_nominal_totals:rows,all_row_standardized:rows,keep_first_duplicate:Object.values(groups).map(g=>g[0]),keep_last_duplicate:Object.values(groups).map(g=>g.at(-1)),drop_all_duplicate_sessions:Object.values(groups).filter(g=>g.length===1).map(g=>g[0]),average_duplicate_sessions:Object.values(groups).map(g=>({...g[0],...Object.fromEntries(cols.map(k=>[k,mean(g.map(r=>r[k]))]))}))};
 const result={};
 for(const [mode,r] of Object.entries(modes)){
   let phase={};
   for(const diel of ["Diurnal","Nocturnal"]){
    const blocks=[];for(const b of ["1","2","3","4","5"]){
     const arms=["Lit","Unlit"].map(t=>{const q=r.filter(x=>x.sampling_time===diel&&x.block===b&&x.treatment===t);if(!q.length)throw Error("empty arm");const mult=mode==="all_nominal_totals"?1:20/q.length;return {n:q.length,values:Object.fromEntries(cols.map(k=>[k,mult*q.reduce((s,x)=>s+x[k],0)]))}});
     const diff=Object.fromEntries(cols.map(k=>[k,arms[0].values[k]-arms[1].values[k]]));
     const residual=diff.abundance-guilds.reduce((s,k)=>s+diff[k],0);
     const fly=diff.D_abundance,other=guilds.slice(1).reduce((s,k)=>s+diff[k],0),grossLoss=guilds.slice(1).reduce((s,k)=>s+Math.max(0,-diff[k]),0),grossGain=guilds.slice(1).reduce((s,k)=>s+Math.max(0,diff[k]),0);
     blocks.push({block:b,n:arms.map(x=>x.n),diff,residual,fly,other,grossLoss,grossGain,fly_threshold:fly>0?-other/fly:null});
    }
    const m=key=>mean(blocks.map(x=>x[key]));const effect=key=>{const v=blocks.map(x=>x[key]),b=mean(v),se=Math.sqrt(variance(v)/v.length);return {mean:b,ci:[b-tcrit*se,b+tcrit*se],values:v}};
    const F=m("fly"),O=m("other"),G=m("grossLoss"),H=m("grossGain");
    const ratio=-O/F,score=blocks.map(x=>-x.other/F+(O/F**2)*x.fly),se=Math.sqrt(variance(score)/5);
    const aggGuild=Object.fromEntries(cols.map(k=>[k,mean(blocks.map(x=>x.diff[k]))]));
    const res=mean(blocks.map(x=>x.residual));if(Math.abs(F+O+res-aggGuild.abundance)>1e-8)throw Error("decomp");
    const thresholds=blocks.filter(x=>x.fly>0).map(x=>x.fly_threshold);
    // All 5^5 paired-block bootstrap selections, descriptive small-n sensitivity only.
    const boot=[];function visit(ids){if(ids.length===5){const x=ids.map(i=>blocks[i]),f=mean(x.map(r=>r.fly)),o=mean(x.map(r=>r.other));if(f>0)boot.push(-o/f);return}for(let i=0;i<5;i++)visit([...ids,i])}visit([]);boot.sort((x,y)=>x-y);
    phase[diel]={blocks,mean_changes:aggGuild,mean_residual:res,fly_gain:effect("fly"),nonfly_change:effect("other"),gross_nonfly_loss:G,gross_nonfly_gain:H,fly_gain_over_gross_nonfly_loss:F/G,fly_gain_over_net_nonfly_loss:O<0?F/(-O):null,threshold_relative_fly_weight:ratio,threshold_reference_ci:[ratio-tcrit*se,ratio+tcrit*se],threshold_bootstrap_reference:[boot[Math.floor(.025*(boot.length-1))],boot[Math.floor(.975*(boot.length-1))]],threshold_block_range:[Math.min(...thresholds),Math.max(...thresholds)],all_five_fly_increase:thresholds.length===5,negative_nonfly_change_blocks:blocks.filter(x=>x.other<0).length};
   }
   // Pair across day/night within each same physical block, not 10 independent replicates.
   const diffs=phase.Nocturnal.blocks.map((r,i)=>r.fly_threshold-phase.Diurnal.blocks[i].fly_threshold);
   const loo=[];for(let i=0;i<5;i++){const q=Object.fromEntries(Object.entries(phase).map(([k,v])=>{const z=v.blocks.filter((_,j)=>j!==i);return[k,-mean(z.map(x=>x.other))/mean(z.map(x=>x.fly))]}));loo.push(q.Nocturnal-q.Diurnal)}
   result[mode]={phase,night_minus_day_threshold:phase.Nocturnal.threshold_relative_fly_weight-phase.Diurnal.threshold_relative_fly_weight,leave_one_block_night_minus_day_range:[Math.min(...loo),Math.max(...loo)],per_block_threshold_differences:diffs};
 }
 return {source_rows:rows.length,unique_session_keys:Object.keys(groups).length,duplicated_sessions:dup.length,rows_in_duplicate_sessions:dup.reduce((s,x)=>s+x.length,0),guild_inconsistent_rows:rows.filter(x=>x.abundance!==guilds.reduce((s,k)=>s+x[k],0)).length,scope:"Visit counts, not pollination function. Unit: 5 spatial treatment-control pairs. All modes retained. Threshold r = -(sum of other guild count changes)/(fly count change), under hypothetical equal weight 1 for each non-Diptera visit. Not an empirically estimated per-visit functional weight, not causal compensation; residual between total and guild sums reported separately. Row standardization to nominal 20 sessions not proof of equal effort; duplicate rules are alternative data-quality sensitivities.",results:result};
}
console.log(JSON.stringify(analyze(b.toString('utf8')),null,2));
