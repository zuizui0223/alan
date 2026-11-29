// node scripts/analysis/alan_sevenponds_spatial_share_20261130.mjs <repository-root>
import fs from 'node:fs';import path from 'node:path';import {createHash} from 'node:crypto';
const source={"doi":"10.1098/rstb.2022.0361","followup_same_programme":"10.1111/fwb.70236","paths":["database/alan_experiments/parkinson2023_sources/trap_units.csv","database/alan_experiments/parkinson2023_sources/taxon_counts.csv"],"blobs":["c544c4af5c39677f8d5d4bacbd40ef2a518868fb","d99b0e97d6608d8420342394ca5e9c65a89011c5"]};
const inputs=source.paths.map((p,i)=>{const b=fs.readFileSync(path.join(process.argv[2],p));if(createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==source.blobs[i])throw Error('source mismatch '+p);return b.toString('utf8')});
function analyze(raw1,raw2){
const csv=s=>{const [h,...l]=s.trim().split(/\r?\n/);const keys=h.split(",");return l.map(x=>{const a=x.split(",");if(a.length!==keys.length)throw Error("bad CSV");return Object.fromEntries(keys.map((k,i)=>[k,a[i]]))})};
const units=csv(raw1),taxa=csv(raw2),fams=[...new Set(taxa.map(x=>x.family_source_spelling))].sort();
const habitats=["littoral","riparian"],colors=["purple","green","red","white"],origins=["aquatic","terrestrial"];
const mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
const sum=a=>a.reduce((s,x)=>s+x,0);
const group=(a,k)=>{let m=new Map();for(const x of a){let key=k(x);if(!m.has(key))m.set(key,[]);m.get(key).push(x)}return m};
const tBy=group(taxa,x=>x.unit_id);
if(units.length!==30||taxa.length!==193||fams.length!==35)throw Error("unexpected dimensions");
for(const u of units){let t=tBy.get(u.unit_id)??[];if(sum(t.map(x=>+x.count))!==+u.all_invertebrate_capture||origins.some(o=>sum(t.filter(x=>x.origin_as_published_figure3===o).map(x=>+x.count))!==+u[o+"_origin_capture"]))throw Error("mismatch "+u.unit_id)}
function cells(omit=[]){return Object.fromEntries(habitats.flatMap(h=>["dark",...colors].map(c=>{const a=units.filter(u=>u.habitat===h&&u.colour===c);if(a.length!==3)throw Error("bad cell");return [h+"|"+c,a.map(u=>{const t=tBy.get(u.unit_id).filter(x=>!omit.includes(x.family_source_spelling));return origins.map(o=>sum(t.filter(x=>x.origin_as_published_figure3===o).map(x=>+x.count)))})]})))}
function summarize(c,menu){
 const cellMean=(h,k)=>origins.map((_,j)=>mean(c[h+"|"+k].map(x=>x[j])));
 const arr=(h,lit)=>lit?origins.map((_,j)=>mean(menu.map(k=>cellMean(h,k)[j]))):cellMean(h,"dark");
 const D=habitats.map(h=>arr(h,false)),L=habitats.map(h=>arr(h,true));
 const calc=x=>{const T=origins.map((_,i)=>x[0][i]+x[1][i]),N=sum(T);return {T,N,weights:T.map(v=>N>0?v/N:null),shares:T.map((v,i)=>v>0?x[0][i]/v:null),shore:N>0?sum(x[0])/N:null}};
 const d=calc(D),l=calc(L);
 if(d.shares.some(x=>x===null)||l.shares.some(x=>x===null))return {D,L,d,l,undefined:true};
 const comp=origins.map((_,i)=>(l.weights[i]-d.weights[i])*(l.shares[i]+d.shares[i])/2);
 const within=origins.map((_,i)=>(l.shares[i]-d.shares[i])*(l.weights[i]+d.weights[i])/2);
 const change=l.shore-d.shore,composition=sum(comp),redistribution=sum(within);
 if(Math.abs(change-composition-redistribution)>1e-10)throw Error("decomposition");
 const origin_delta=l.shares.map((v,i)=>v-d.shares[i]);
 const ratios=origins.map((_,i)=>({shore:L[0][i]/D[0][i],riparian:L[1][i]/D[1][i],shore_riparian_rrr:(L[0][i]/D[0][i])/(L[1][i]/D[1][i]),absoluteSpatialContrast:(L[0][i]-D[0][i])-(L[1][i]-D[1][i])}));
 return {D,L,d,l,change,composition,redistribution,comp,within,origin_delta,ratios,totalRR:l.N/d.N,undefined:false};
}
const menus=[colors,...colors.map(x=>[x]),["green","red","white"]];const base=menus.map(menu=>({menu,...summarize(cells(),menu)}));
const omitList=[[],["caenidae"],["leptoceridae"],["caenidae","leptoceridae"],["cicadellidae"],["cicadellidae","leptoceridae"]];const sensitivity=omitList.map(omit=>({omit,...summarize(cells(omit),colors)}));
const removals=fams.map(x=>[x]);for(let i=0;i<fams.length;i++)for(let j=i+1;j<fams.length;j++)removals.push([fams[i],fams[j]]);
const allRemoval=removals.map(omit=>{const x=summarize(cells(omit),colors);return {omit,undefined:x.undefined,change:x.change??null,composition:x.composition??null,redistribution:x.redistribution??null,origin_delta:x.origin_delta??null}});
const families=fams.map(f=>{let m=Object.fromEntries(habitats.flatMap(h=>["dark",...colors].map(c=>[h+"|"+c,mean(units.filter(u=>u.habitat===h&&u.colour===c).map(u=>sum(tBy.get(u.unit_id).filter(x=>x.family_source_spelling===f).map(x=>+x.count))))])));const delta=h=>mean(colors.map(c=>m[h+"|"+c]))-m[h+"|dark"];return {family:f,origin:[...new Set(taxa.filter(x=>x.family_source_spelling===f).map(x=>x.origin_as_published_figure3))],shore_increment:delta("littoral"),riparian_increment:delta("riparian"),spatial_increment:delta("littoral")-delta("riparian")}}).sort((a,b)=>Math.abs(b.spatial_increment)-Math.abs(a.spatial_increment));
if(Math.abs(sum(families.map(x=>x.spatial_increment))-sum(base[0].ratios.map(x=>x.absoluteSpatialContrast)))>1e-9)throw Error("family sum mismatch");
let seed=20261130;const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296};const quant=(a,p)=>{const b=[...a].sort((x,y)=>x-y);let i=(b.length-1)*p,j=Math.floor(i);return b[j]+(i-j)*(b[Math.min(j+1,b.length-1)]-b[j])};
const boot=[];let bad=0;const c=cells();for(let i=0;i<20000;i++){const cc=Object.fromEntries(Object.entries(c).map(([k,v])=>[k,v.map(()=>v[Math.floor(rnd()*v.length)])]));const a=summarize(cc,colors);if(a.undefined){bad++;continue}boot.push([a.change,a.composition,a.redistribution,...a.origin_delta,a.totalRR])}
const bsummary=Object.fromEntries(["change","composition","redistribution","aquatic_shore_share_change","terrestrial_shore_share_change","totalRR"].map((k,i)=>[k,[quant(boot.map(x=>x[i]),.025),quant(boot.map(x=>x[i]),.975)]]));
return {scope:"One pond, one night; equal allocation/effort across each placement x four light colours. All-capture share is a distribution of collected individuals among sampling positions, not actual spatial population distribution. Symmetric two-component decomposition is exact arithmetic. Origin classification follows source, includes terrestrial spiders and aquatic-classified families with possible mixed life histories. Colour-specific effects not independent; bootstrap resamples traps within all ten habitat-colour cells, assumes conditional independence; not site replication. No displacement, depletion or pollination causal effect identified.",nUnits:units.length,nFamilies:fams.length,nIndividuals:sum(taxa.map(x=>+x.count)),base,sensitivity,allRemoval,families,bootstrap:{valid:boot.length,undefined:bad,intervals:bsummary}};
}
console.log(JSON.stringify({source,...analyze(...inputs)},null,2));
