// Run: node scripts/analysis/alan_dark_calibrated_stage_transfer_20261130.mjs resource_function_saturation_envelope_20261129.json
import fs from 'node:fs';import {createHash} from 'node:crypto';
const b=fs.readFileSync(process.argv[2]);
if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='fda921875f7643f066106a2dd2b8ef83b7f10e54')throw Error('input mismatch');
function analyze(z){
 const avg=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null;
 const median=a=>{const x=[...a].sort((a,b)=>a-b);return x.length?(x[(x.length-1)>>1]+x[x.length>>1])/2:null};
 const rank=a=>a.map(x=>a.filter(y=>y<x).length+(1+a.filter(y=>y===x).length)/2);
 const rho=a=>{const x=rank(a.map(x=>x[0])),y=rank(a.map(x=>x[1])),A=avg(x),B=avg(y);const v=x.reduce((s,z,i)=>s+(z-A)*(y[i]-B),0),vx=x.reduce((s,z)=>s+(z-A)**2,0),vy=y.reduce((s,z)=>s+(z-B)**2,0);return vx>0&&vy>0?v/Math.sqrt(vx*vy):null};
 const models=["constant","linear_nonnegative","cap_median","cap_max","mm_median","mm_max"];
 function fit(a,model){
 const positive=a.map(x=>x[0]).filter(x=>x>0),k=model.endsWith("median")?median(positive):model.endsWith("max")?Math.max(...positive):null;
 const phi=x=>model==="constant"?0:model==="linear_nonnegative"?x:model.startsWith("cap")?Math.min(x,k):k>0?x/(k+x):0;
 const ys=a.map(x=>x[1]),xs=a.map(x=>phi(x[0])),X=avg(xs),Y=avg(ys),xx=xs.reduce((s,x)=>s+(x-X)**2,0),xy=xs.reduce((s,x,i)=>s+(x-X)*(ys[i]-Y),0),ss=xs.reduce((s,x)=>s+x*x,0);
 // Exact nonnegative least squares for intercept and slope with two parameters.
 const cand=[{a:Y,b:0},{a:0,b:ss?Math.max(0,xs.reduce((s,x,i)=>s+x*ys[i],0)/ss):0}];
 if(xx>0){const b=xy/xx,c=Y-b*X;if(b>=0&&c>=0)cand.push({a:c,b})}
 const loss=p=>a.reduce((s,x,i)=>s+(ys[i]-p.a-p.b*xs[i])**2,0);
 const p=cand.reduce((x,y)=>loss(x)<=loss(y)?x:y);
 return {predict:x=>p.a+p.b*phi(x),intercept:p.a,slope:p.b,k:Number.isFinite(k)?k:null};
 }
 const rmse=(a,b)=>a.length?Math.sqrt(avg(a.map((v,i)=>(v-b[i])**2))):null;
 const out=[];
 for(const e of z.results){
  const {dark:D,lit:L,paired}=e.units;
  const Dobs=D.map(x=>x[1]),Lobs=L.map(x=>x[1]),min=Math.min(...D.map(x=>x[0])),max=Math.max(...D.map(x=>x[0]));
  const fits=models.map(model=>{
    const full=fit(D,model),folds=D.map((x,i)=>fit(D.filter((_,j)=>j!==i),model)),darkCV=D.map((x,i)=>folds[i].predict(x[0])),litPred=L.map((x,i)=>(paired?folds[i]:full).predict(x[0]));
    const interpolation=L.map((x,i)=>{const train=paired?D.filter((_,j)=>j!==i):D;return x[0]>=Math.min(...train.map(y=>y[0]))&&x[0]<=Math.max(...train.map(y=>y[0]))});
    const cvRMSE=rmse(Dobs,darkCV),litRMSE=rmse(Lobs,litPred);
    const within=interpolation.map((x,i)=>x?i:-1).filter(x=>x>=0);
    return {model,parameters:{intercept:full.intercept,slope:full.slope,scale:full.k},dark_cv_rmse:cvRMSE,light_rmse:litRMSE,light_pred_mean:avg(litPred),light_obs_mean:avg(Lobs),light_obs_pred_ratio:avg(litPred)>0?avg(Lobs)/avg(litPred):null,light_mean_residual:avg(Lobs.map((x,i)=>x-litPred[i])),light_interpolation_n:within.length,light_interpolation_rmse:rmse(within.map(i=>Lobs[i]),within.map(i=>litPred[i])),darkCV,litPred,interpolation};
  });
  const base=fits[0];for(const f of fits){f.dark_cv_skill=1-(f.dark_cv_rmse/base.dark_cv_rmse)**2;f.light_skill=1-(f.light_rmse/base.light_rmse)**2}
  const pairedSigns=paired?L.map((x,i)=>({block:i+1,up_delta:x[0]-D[i][0],down_delta:x[1]-D[i][1]})):null;
  out.push({id:e.id,paired,n_dark:D.length,n_lit:L.length,dark_spearman:rho(D),light_spearman:rho(L),dark_loo_rho:D.map((_,i)=>rho(D.filter((_,j)=>i!==j))),dark_support:[min,max],light_within_full_dark_support:L.filter(x=>x[0]>=min&&x[0]<=max).length,pairedSigns,positive_dark_cv_skill:fits.filter(x=>x.model!=="constant"&&x.dark_cv_skill>1e-10).length,models:fits});
 }
 return {source_blob:"fda921875f7643f066106a2dd2b8ef83b7f10e54",definition:"Dark-trained descriptive transfer of shared nonnegative nondecreasing response curves with additive nonnegative intercept; ordinary unweighted squared-error loss. Constant benchmark and five fixed candidate shapes; scales calculated from positive dark inputs in each training fold only. For paired data leave a complete matched block out, predict both its dark and lit outcome from remaining dark blocks. Parkinson has no matching; leave each dark out for CV, fit all dark for light predictions. No causal adjustment, no tuning based on light, no pooled model. Nonlinear curves applied to block means, not individual units. No formal tests: tiny sample, poor extrapolation, source proxy/detection confounding, shared exposure, historical study selection. CV performance not new independent evidence or an estimate of intrinsic feeding/interaction efficiency.",results:out}
}
console.log(JSON.stringify(analyze(JSON.parse(b.toString('utf8'))),null,2));
