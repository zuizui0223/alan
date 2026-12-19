import fs from 'node:fs';
const d=JSON.parse(fs.readFileSync(new URL('./published_table.json',import.meta.url),'utf8'));
function calc(d){
 const t=d.table1.map(([season,method,n,count,beta,se])=>({season,method,reported_pair_observations:n,count,beta,se,ratio:Math.exp(beta),wald95:[Math.exp(beta-1.95996398454*se),Math.exp(beta+1.95996398454*se)]}));
 const c=[];
 for(const season of ["all","spring","early_summer","late_summer"]){const a=t.find(r=>r.season===season&&r.method==="overhead"),b=t.find(r=>r.season===season&&r.method==="ground");const est=a.beta-b.beta,upper=a.se+b.se;c.push({season,log_response_difference:est,ratio_of_model_response_ratios:Math.exp(est),possible_se_range:[Math.abs(a.se-b.se),upper],conservative_normal95:[Math.exp(est-1.95996398454*upper),Math.exp(est+1.95996398454*upper)],conservative_t19_sensitivity:[Math.exp(est-2.093024054*upper),Math.exp(est+2.093024054*upper)]})}
 return {model_responses:t,overhead_vs_ground_contrasts:c,scope:"Worst-case covariance bound only, conditional on published SEs, not an exact paired reanalysis. t19 is a sensitivity, not verified residual degrees of freedom. Not movement or pollination."}
}
console.log(JSON.stringify(calc(d),null,2));
