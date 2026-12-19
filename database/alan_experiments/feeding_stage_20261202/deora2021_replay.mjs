// Published arm-count diagnostic; not source individual data.
function analyze(){
 const counts={low:{lux:.1,tested:59,interacted:29,fed:26},high:{lux:50,tested:58,interacted:26,fed:15}};
 function calc(a,n,b,m){
 const ratio=(a/n)/(b/m),se=Math.sqrt(1/a-1/n+1/b-1/m),log=Math.log(ratio);
 return {high_count:a,high_denominator:n,low_count:b,low_denominator:m,high_rate:a/n,low_rate:b/m,ratio,approx_wald95:[Math.exp(log-1.95996398454*se),Math.exp(log+1.95996398454*se)]};
 }
 const scenarios={};
 for(const [label,plusLow,plusHigh] of [["printed_arm_counts",0,0],["one_extra_success_low",1,0],["one_extra_success_high",0,1]]){
 const a={...counts.high,fed:counts.high.fed+plusHigh},b={...counts.low,fed:counts.low.fed+plusLow};
 const arrival=calc(a.interacted,a.tested,b.interacted,b.tested),conditional=calc(a.fed,a.interacted,b.fed,b.interacted),overall=calc(a.fed,a.tested,b.fed,b.tested);
 if(Math.abs(arrival.ratio*conditional.ratio-overall.ratio)>1e-12)throw Error("factorization");
 scenarios[label]={interaction:arrival,feeding_given_interaction:conditional,feeding_per_released_moth:overall};
 }
 return {doi:"10.1098/rsbl.2021.0320",source:"Primary article Results https://pmc.ncbi.nlm.nih.gov/articles/PMC8440038/",counts,reported_total_success:42,arm_sum_success:41,scenarios,design:"Laboratory artificial flower, 0.1 vs 50 lux; trial terminated if no contact within 10 min; one moth released per trial, chamber not independent field installation; random allocation and run blocking not reverified.",scope:"Arithmetic reconstruction from published arm counts; intervals assume independent moth trials, not author per-visit model. One-count discrepancy sensitivity does not repair original source. Feeding conditional on interaction is post-treatment selected; no causal mediation, pollen deposition, wetness or new eligible field meta effect."}
}
console.log(JSON.stringify(analyze(),null,2));
