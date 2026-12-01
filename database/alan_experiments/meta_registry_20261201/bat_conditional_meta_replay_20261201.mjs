import fs from 'node:fs';import crypto from 'node:crypto';
const sources={
  "Rowse": {
    "path": "database/alan_experiments/waterside_validation_20261129/conditional/rowse_site_arms.csv",
    "sha": "f9d969463ec2acf1d6dacb81c7da39f1489756b5"
  },
  "Robert": {
    "path": "database/alan_experiments/waterside_validation_20261129/conditional/robert_site_arms.csv",
    "sha": "79f2fac6c86df13edb58d8bf728d6ae12ecb06cb"
  },
  "Zeale": {
    "path": "database/alan_experiments/zeale_sources/site_feeding_observations.csv",
    "sha": "2d4068eb29f91ad75d25db304a9a5872373eecf8"
  }
};const raw={};for(const [k,{path,sha}] of Object.entries(sources)){const b=fs.readFileSync(path);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error('source mismatch');raw[k]=b.toString('utf8')}
function calc(raw){
const parse=s=>{let a=s.trim().split(/\r?\n/).map(x=>x.split(",")),h=a.shift();return a.map(x=>Object.fromEntries(h.map((k,i)=>[k,x[i]])))};
const mean=a=>a.reduce((s,x)=>s+x,0)/a.length,vr=a=>{let m=mean(a);return a.reduce((s,x)=>s+(x-m)**2,0)/(a.length-1)};
const tc={1:12.706204736432095,2:4.302652729696142,3:3.182446305284263,6:2.4469118511449692,7:2.3646242515927844,20:2.0859634472658364};
const cfg={Rowse:["site","arm","0",["25","50","100"],["25","50","100"],"10.1098/rsos.180205",84],Robert:["site","arm","C",["A","CW","FW"],["CW","FW"],"10.1002/ecs2.70291",16],Zeale:["Site","Light type","Dark",["Orange","White","Green","Red"],["White"],"10.1111/gcb.14462",40]};
function e(id,men="all",camera=false,relative=false,shift=0){let [sk,ak,dk,m,w,doi,n0]=cfg[id];let d=parse(raw[id]);if(d.length!==n0)throw Error("n");const menu=men==="white"?w:m;
let arr=[];for(const [s,g] of Object.entries(Object.groupBy(d,x=>x[sk]))){if(g.length!==m.length+1||new Set(g.map(x=>x[ak])).size!==g.length)throw Error("key");const v=r=>{let p=id==="Zeale"?+r["Number of feeding buzzes"]/+r["Number of bat passes"]:id==="Robert"?+r.buzz_passes/+r.identified_passes:+r.buzz_probability;if(!Number.isFinite(p)||p<0||p>1)throw Error("p");return [p,r.insects!==undefined&&r.insects!==""?+r.insects:null]};let D=v(g.find(x=>x[ak]===dk)),L=menu.map(k=>v(g.find(x=>x[ak]===k)));if(camera&&(D[1]===null||L.some(x=>x[1]===null)))continue;const clamp=x=>Math.max(0,Math.min(1,x));arr.push({site:s,l:mean(L.map(x=>clamp(x[0]+shift))),d:clamp(D[0]-shift),il:L.every(x=>x[1]!==null)?mean(L.map(x=>x[1])):null,id:D[1]})}
let n=arr.length,l=mean(arr.map(x=>x.l)),d0=mean(arr.map(x=>x.d)),y=Math.log(l/d0),score=arr.map(x=>x.l/l-x.d/d0),il=null,idd=null;if(relative){if(arr.some(x=>x.il===null||x.id===null))throw Error("support");il=mean(arr.map(x=>x.il));idd=mean(arr.map(x=>x.id));y-=Math.log(il/idd);score=score.map((x,i)=>x-(arr[i].il/il-arr[i].id/idd))}let v=vr(score)/n,h=tc[n-1]*Math.sqrt(v);if(!Number.isFinite(y+h)||v<=0)throw Error("effect");return {programme:id,doi,n,menu,camera,relative,shift,lit:l,dark:d0,insect_lit:il,insect_dark:idd,y,v,rr:Math.exp(y),ci:[Math.exp(y-h),Math.exp(y+h)],rows:arr,score}
}
function meta(a){let k=a.length,y=a.map(x=>x.y),v=a.map(x=>x.v);if(new Set(a.map(x=>x.programme)).size!==k)throw Error("duplicate programme");const c=t=>{let w=v.map(x=>1/(x+t)),s=w.reduce((a,b)=>a+b,0),b=y.reduce((s,x,i)=>s+x*w[i],0)/s,Q=y.reduce((s,x,i)=>s+w[i]*(x-b)**2,0);return {w,s,b,Q,obj:v.reduce((s,x)=>s+Math.log(x+t),0)+Math.log(s)+Q}};let tau;if(k===2)tau=Math.max(0,((y[0]-y[1])**2-v[0]-v[1])/2);else{let lo=0,hi=Math.max(100,100*vr(y));for(let i=0;i<160;i++){let p=lo+(hi-lo)/3,q=hi-(hi-lo)/3;if(c(p).obj<c(q).obj)hi=q;else lo=p}let x=(lo+hi)/2;tau=c(x).obj<c(0).obj-1e-10?x:0}const z=c(tau),h=tc[k-1]*Math.sqrt(Math.max(1,z.Q/(k-1))/z.s),eq=mean(y),eh=tc[k-1]*Math.sqrt(vr(y)/k);return{k,programmes:a.map(x=>x.programme),rr:Math.exp(z.b),ci:[Math.exp(z.b-h),Math.exp(z.b+h)],tau2:tau,weights:z.w.map(x=>x/z.s),equal_rr:Math.exp(eq),equal_ci:[Math.exp(eq-eh),Math.exp(eq+eh)]}}
const E={Rowse:e("Rowse"),Robert:e("Robert"),Zeale:e("Zeale"),Robert_white:e("Robert","white"),Rowse_camera:e("Rowse","all",true),Rowse_relative:e("Rowse","all",true,true),Robert_relative:e("Robert","all",true,true),Rowse_round_low:e("Rowse","all",false,false,-.005),Rowse_round_high:e("Rowse","all",false,false,.005)};
const M={buzz_containing_pass_probability:meta([E.Rowse,E.Robert]),white_only:meta([E.Rowse,E.Robert_white]),camera_subset:meta([E.Rowse_camera,E.Robert]),round_low:meta([E.Rowse_round_low,E.Robert]),round_high:meta([E.Rowse_round_high,E.Robert]),broadened_buzz_count_per_pass:meta([E.Rowse,E.Robert,E.Zeale]),conditional_buzz_relative_insects:meta([E.Rowse_relative,E.Robert_relative])};if(Math.abs(E.Rowse_relative.rr-.05013190958710104)>1e-12||Math.abs(E.Robert_relative.rr-.06414251406887865)>1e-12)throw Error("replay");
return {effects:E,models:M,scope:"Primary exact outcome: proportion of acoustic passes containing feeding buzz, two independent physical programmes. Zeale buzz count/pass only sensitivity, not known equivalent. Relative insect proxy sensitivity not capture efficiency. Equal site weights, available menu means, paired delta covariance, REML+mKH. Not a preregistered or final systematic analysis."}
}
console.log(JSON.stringify(calc(raw),null,2));
