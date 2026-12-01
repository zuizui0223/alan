// node scripts/analysis/alan_diel_union_compatibility_20261201.mjs global_diel_fourarm_20261129.json
import fs from 'node:fs';import {createHash} from 'node:crypto';
const b=fs.readFileSync(process.argv[2]);
if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='cf25f471469e17c2af9ec8ac1216b579af15c0a7')throw Error('input mismatch');
function analyze(j){
const E=1e-10,K=["B","D","N","O"],sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null;
const a=j.rows.filter(x=>x.validFour&&x.explicitFruit&&x.bounded&&x.O>0);
if(a.length!==58||new Set(a.map(x=>x.study)).size!==31)throw Error("panel mismatch");
function makeBox(p,h){return p.map((v,i)=>[Math.max(0,v-h[i]),Math.min(1,v+h[i])])}
function witness(box){
 const [b,d,n,o]=box;
 const B=b[0],O=Math.max(o[0],d[0],n[0],B),D=Math.min(d[1],O),N=Math.min(n[1],O);
 if(O>o[1]+E||D<Math.max(d[0],B)-E||N<Math.max(n[0],B)-E||O>D+N-B+E)return null;
 return [B,D,N,O];
}
function violation(p){let [B,D,N,O]=p;return {baseline_day:B-D,baseline_night:B-N,open_day:D-O,open_night:N-O,above_union:O-D-N+B}}
function dist(p,h){if(witness(makeBox(p,h.map(()=>0))))return 0;if(!witness(makeBox(p,h.map(x=>1e8*x))))return null;let lo=0,hi=1;while(!witness(makeBox(p,h.map(x=>hi*x))))hi*=2;for(let i=0;i<60;i++){const m=(lo+hi)/2;if(witness(makeBox(p,h.map(x=>m*x))))hi=m;else lo=m}return hi;}
function error(r,mode){const {error:e,error_unit:u,n}=r;if(e===null||!Number.isFinite(e)||e<0)return null;if(u==="SE")return e;if(mode!=="se_only"&&u==="SD"&&n>1)return e/Math.sqrt(n);if(mode==="ci_halfwidth"&&u==="CI95")return e/1.96;return null;}
const out=a.map(x=>{const p=K.map(k=>x[k]),v=violation(p),w=witness(makeBox(p,[0,0,0,0])),tol=dist(p,[1,1,1,1]),first=Object.entries(v).filter(([k,x])=>x>E).map(([k])=>k);
const errors={};
for(const mode of ["se_only","se_sd","ci_halfwidth"]){const se=K.map(k=>error(x.sourceRows[k],mode));if(se.some(s=>s===null)){errors[mode]=null;continue;}const multipliers=[1,1.96,2.498,3].map(z=>({z,compatible:!!witness(makeBox(p,se.map(s=>z*s)))}));const scale=dist(p,se);errors[mode]={se,required_multiplier:scale,multipliers};}
const [B,D,N,O]=p;
const latent=w?{background:B,day_unique:O-N,night_unique:O-D,shared_day_night:D+N-B-O,none:1-O}:null;
if(latent&&Math.abs(sum(Object.values(latent))-1)>1e-8)throw Error("latent closure");
return {study:x.study,species:x.species,meta:x.meta,means:Object.fromEntries(K.map((k,i)=>[k,p[i]])),violation:v,violated:first,compatible:!!w,min_uniform_absolute_adjustment:tol,uniform_compatibility:[0,.01,.025,.05,.10].map(e=>({e,compatible:!!witness(makeBox(p,[e,e,e,e]))})),error_sensitivity:errors,latent,sourceRows:x.sourceRows};});
const group=a=>Object.fromEntries([...new Set(a.map(r=>r.study))].map(s=>[s,a.filter(r=>r.study===s)]));
function panel(a){const g=group(a),ids=Object.keys(g);return {n:a.length,studies:ids.length,compatible:a.filter(r=>r.compatible).length,violations:Object.fromEntries(Object.keys(a[0].violation).map(k=>[k,a.filter(r=>r.violated.includes(k)).length])),tolerance:[0,.01,.025,.05,.10].map(e=>({e,n:a.filter(r=>r.min_uniform_absolute_adjustment<=e+E).length,study_equal_fraction:mean(ids.map(id=>mean(g[id].map(r=>+(r.min_uniform_absolute_adjustment<=e+E)))))})),error_sensitivity:Object.fromEntries(["se_only","se_sd","ci_halfwidth"].map(mode=>{const b=a.filter(r=>r.error_sensitivity[mode]);return [mode,{n:b.length,studies:Object.keys(group(b)).length,compatible_point:b.filter(r=>r.compatible).length,compatibility:[1,1.96,2.498,3].map(z=>({z,n:b.filter(r=>r.error_sensitivity[mode].multipliers.find(v=>v.z===z).compatible).length})),persistent_at_2_498:b.filter(r=>!r.error_sensitivity[mode].multipliers.find(v=>v.z===2.498).compatible).map(r=>({study:r.study,species:r.species,required:r.error_sensitivity[mode].required_multiplier,violated:r.violated}))}]}))};}
const compatible=out.filter(r=>r.compatible),g=group(compatible);const latentMeans=Object.fromEntries(Object.keys(compatible[0].latent).map(k=>[k,mean(Object.values(g).map(a=>mean(a.map(x=>x.latent[k]))))]));
const conditional=compatible.filter(r=>r.means.O-r.means.B>E).map(r=>({study:r.study,species:r.species,night_unique_fraction:r.latent.night_unique/(r.means.O-r.means.B),day_unique_fraction:r.latent.day_unique/(r.means.O-r.means.B),shared_fraction:r.latent.shared_day_night/(r.means.O-r.means.B)}));
const q=group(conditional),condMean=Object.fromEntries(["night_unique_fraction","day_unique_fraction","shared_fraction"].map(k=>[k,mean(Object.values(q).map(a=>mean(a.map(x=>x[k]))))]));
// independently verify uniform minimum distance from linear violations. All five constraints
// have positive and negative coefficients; maximum symmetric adjustment for these constraints
// is checked by witness, including [0,1] clipping. Test against all reported compatible values.
let test=0;for(const r of out){let p=K.map(k=>r.means[k]);if(r.min_uniform_absolute_adjustment===null)throw Error("uniform fail");let h=r.min_uniform_absolute_adjustment;if(!witness(makeBox(p,K.map(()=>h+1e-8))))throw Error("bad witness");if(h>1e-7&&witness(makeBox(p,K.map(()=>h-1e-7))))throw Error("bad min");test++}
return {source:{paper:"10.1111/ele.70036",data:"10.6084/m9.figshare.26004538.v1",source_blob:"cf25f471469e17c2af9ec8ac1216b579af15c0a7"},definition:"Compatibility with monotone common-background union model of four access-treatment probabilities, not proof of causal monotonicity or joint outcomes. O must lie between max(D,N) and min(1,D+N-B), B<=D,N. Latent decomposition conditional on monotone union and common population; no individual flowers matched across arms. Rectangular boxes use absolute probability tolerance or reported SE (SD/sqrt(n) and CI95 half-width/1.96 as separate conditional sensitivities). No assumption that reported n is independent units; no CI95 interpretation verified; no binomial errors imputed. z boxes are sensitivity scenarios not exact joint confidence sets. O>0 retains earlier panel. Noncompatibility may reflect sampling, protocol, site differences, genuine synergy/antagonism, data transcription. Selection post hoc; no ALAN treatment.",panel:panel(out),withoutMacgregor:panel(out.filter(r=>r.study!=="Macgregor_2019")),withoutBustamente:panel(out.filter(r=>r.study!=="Bustamente_2010")),latent:{n:compatible.length,studies:Object.keys(g).length,study_equal_proportions:latentMeans,conditional_n:conditional.length,conditional_studies:Object.keys(q).length,conditional_study_equal:condMean,conditional},checks:test,rows:out};
}
console.log(JSON.stringify(analyze(JSON.parse(b.toString('utf8'))),null,2));
