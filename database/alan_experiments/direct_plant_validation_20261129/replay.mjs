// Node.js >= 22. Run from repository root: node database/alan_experiments/direct_plant_validation_20261129/replay.mjs
import fs from 'node:fs';
import crypto from 'node:crypto';
const paths={
  "xiao": "herbivory_validation_20261129/xiao/pots.csv",
  "hey": "hey_sources/hey2020_biomass_units.csv",
  "penryn": "plant_sources/species_biomass_source_rows.csv",
  "grass": "grassland_sources/final_plot_materials.csv",
  "survival": "plant_sources/species_survival_reconciliation.csv",
  "moist": "site_context/plant_species_moisture.csv"
};
const hashes={
  "xiao": "8a76b03a9645dca940c10642d37ab5b94887b695",
  "hey": "4f3c82d158fd286d66bd1f4cf19dab4dbf4a6cd1",
  "penryn": "dafff18b16c52e4078efd4266793ef25532fbc45",
  "grass": "c9309dc248febbfa0502561c5038e06d73457f3b",
  "survival": "fb5a61bb22eeca234fddb31899a45b65ad4b1e97",
  "moist": "ecc8d922731b4ae48f2def50a160579bb02ddfe2"
};
const input={};
for(const [k,p] of Object.entries(paths)) {const b=fs.readFileSync('database/alan_experiments/'+p); const sha=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex'); if(sha!==hashes[k])throw Error('Source blob mismatch: '+k); input[k]=b.toString('utf8');}
function compute(inputs){
 const check=(v,m)=>{if(!v)throw Error(m)};
 const csv=s=>{const a=s.trim().split(/\r?\n/).map(x=>x.split(",")),h=a.shift();return a.map(r=>{check(r.length===h.length,"CSV width mismatch");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})};
 const mean=a=>{check(a.length>0,"empty group");return a.reduce((s,v)=>s+v,0)/a.length};
 const group=(a,f)=>Object.groupBy(a,f);
 const varmean=x=>x.reduce((s,y)=>s+(y-mean(x))**2,0)/(x.length-1)/x.length;
 const rrcontrast=(a,b,keys,c,t)=>{
  const am=keys.map(k=>mean(a.map(r=>r[k]))),bm=keys.map(k=>mean(b.map(r=>r[k])));
  check([...am,...bm].every(v=>v>0),"nonpositive arm mean");
  const lr=am.map((v,i)=>Math.log(v/bm[i])),e=c.reduce((s,w,i)=>s+w*lr[i],0);
  const scores=(p,m)=>p.map(r=>c.reduce((s,w,i)=>s+w*r[keys[i]]/m[i],0));
  const va=varmean(scores(a,am)),vb=varmean(scores(b,bm)),se=Math.sqrt(va+vb);
  return {rr:Math.exp(e),log:e,se,reference_interval:[Math.exp(e-t*se),Math.exp(e+t*se)],n:[a.length,b.length],arm_rr:lr.map(Math.exp)};
 };
 // Xiao: common species/nutrient strata; equal weights across nutrients then species.
 const x=csv(inputs.xiao);check(x.length===288&&x.filter(r=>r.Total_biomass!=="").length===283,"Xiao coverage");
 const common=new Set(Object.entries(group(x,r=>r.species+"|"+r.Nutrient)).filter(([k,v])=>v.length===12&&v.every(r=>r.Total_biomass!=="")).map(([k])=>k));
 check(common.size===21,"Xiao strata");
 const xu=x.filter(r=>common.has(r.species+"|"+r.Nutrient));
 const xr=Object.entries(group(xu,r=>r.Compartment)).map(([room,v])=>{let out={room,light:v[0].ALAN};for(const [status,z] of Object.entries(group(v,r=>r.Status)))for(const [herb,w] of Object.entries(group(z,r=>r.Herbivory)))out[status+"|"+herb]=mean(Object.values(group(w,r=>r.species)).map(p=>mean(p.map(r=>+r.Total_biomass))));return out});
 const xl=xr.filter(r=>r.light==="ALAN"),xd=xr.filter(r=>r.light==="No-ALAN");check(xl.length===3&&xd.length===3,"Xiao rooms");
 const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
 const xk=["Native|Herb-","Invasive|Herb-","Native|Herb+","Invasive|Herb+"];
 function xfit(w){const f=r=>w.reduce((s,v,i)=>s+v*Math.log(r[xk[i]]),0);const a=xl.map(f),b=xd.map(f),e=mean(a)-mean(b);const limits=perms.map(p=>{const z=a.map((v,i)=>v-b[p[i]]),se=Math.sqrt(varmean(z));return [Math.exp(e-4.3026527297*se),Math.exp(e+4.3026527297*se)]});return {rr:Math.exp(e),pairing_outer:[Math.min(...limits.map(v=>v[0])),Math.max(...limits.map(v=>v[1]))],arm_geomeans:[Math.exp(mean(a)),Math.exp(mean(b))],all_pairing_intervals:limits};}
 const xfits=Object.fromEntries(Object.entries({native_no:[1,0,0,0],invasive_no:[0,1,0,0],native_yes:[0,0,1,0],invasive_yes:[0,0,0,1],native_over_invasive_no:[1,-1,0,0],native_over_invasive_yes:[0,0,1,-1],native_herb_interaction:[-1,0,1,0],invasive_herb_interaction:[0,-1,0,1],three_way:[-1,1,1,-1]}).map(([k,w])=>[k,xfit(w)]));
 // Hey: preserve covariance across water and density conditions sharing one light plot.
 const h=csv(inputs.hey);check(h.length===40,"Hey rows");const hp=Object.entries(group(h,r=>r.Plot)).map(([plot,v])=>{check(v.length===4,"Hey plot cells");return {plot,arm:v[0].Light,incomplete:v.some(r=>r.incomplete_pot==="True"),...Object.fromEntries(v.map(r=>[r.Water+"_"+r.Density,+r.biomass_g]))}});
 const hk=["Water_Low","NW_Low","Water_High","NW_High"];
 function hfit(p,w){return rrcontrast(p.filter(r=>r.arm==="Lit"),p.filter(r=>r.arm==="Control"),hk,w,2.7764451052);}
 const hfits={};for(const [k,w] of Object.entries({water_low:[1,-1,0,0],water_high:[0,0,1,-1],water_equal_density:[.5,-.5,.5,-.5],water_density_interaction:[1,-1,-1,1]})){const base=hfit(hp,w),one=hp.map(p=>hfit(hp.filter(q=>q.plot!==p.plot),w).rr),both=hp.filter(p=>p.arm==="Lit").flatMap(p=>hp.filter(q=>q.arm==="Control").map(q=>hfit(hp.filter(r=>r.plot!==p.plot&&r.plot!==q.plot),w).rr));hfits[k]={...base,omit_incomplete:hfit(hp.filter(r=>!r.incomplete),w),omit_one_range:[Math.min(...one),Math.max(...one)],omit_one_each_range:[Math.min(...both),Math.max(...both)]};}
 // Penryn: four species with complete biomass and source survival agreement.
 const pk=["Lotus pedunculatus","Agrostis tenuis","Anthoxanthum odoratum","Hypochaeris radicata"];
 const p=csv(inputs.penryn),surv=csv(inputs.survival);
 check(p.length===665,"Penryn rows");for(const s of pk){const q=surv.filter(r=>r.species===s);check(q.length===9&&q.every(r=>r.surviving_mesocosms_S1==="6"&&r.status==="agrees"),"Penryn survival "+s);}
 const pp=Object.entries(group(p.filter(r=>pk.includes(r.species)),r=>r.mesocosm)).map(([id,v])=>{check(v.length===4&&new Set(v.map(r=>r.species)).size===4,"Penryn complete");return {id,light:v[0].light,trophic:v[0].trophic,...Object.fromEntries(v.map(r=>[r.species,+r.total_g]))}});
 check(pp.length===54,"Penryn plot count");
 const pfits=[];for(const t of ["T1","T2","T3"])for(const l of ["L2","L3"]){const a=pp.filter(r=>r.trophic===t&&r.light===l),b=pp.filter(r=>r.trophic===t&&r.light==="L1");check(a.length===6&&b.length===6,"Penryn cell");pfits.push({trophic:t,light:l,lotus:rrcontrast(a,b,pk,[1,0,0,0],2.5705818366),other_three:rrcontrast(a,b,pk,[0,1/3,1/3,1/3],2.5705818366),relative:rrcontrast(a,b,pk,[1,-1/3,-1/3,-1/3],2.5705818366)});}
 // Lizard: numerical moisture crosswalk; avoid zero denominator for only scored drier species.
 const moist=csv(inputs.moist);const getF=s=>+moist.find(r=>r.source_species===s).EIV_MOIST;check(getF("Cirsium palustre")===8.1&&getF("Lotus pedunculatus")===7.9&&getF("Leontodon hispidus")===4.5,"Lizard traits");
 const g=csv(inputs.grass);check(g.length===30,"Lizard plots");
 const gf=Object.entries(group(g,r=>r.Light)).map(([arm,v])=>{check(v.length===6,"Lizard arm");const w=v.map(r=>+r.Cirsium+ +r.Lotus);return {arm,n:v.length,wet_biomass:mean(w),wet_nonzero:w.filter(x=>x>0).length,wet_share:mean(v.map((r,i)=>w[i]/+r.live_total)),dry_leontodon:mean(v.map(r=>+r.Leontodon)),live_total:mean(v.map(r=>+r.live_total))};});
 const gc=gf.find(r=>r.arm==="CON");for(const r of gf){r.wet_rr=r.wet_biomass/gc.wet_biomass;r.wet_share_rr=r.wet_share/gc.wet_share;r.dry_rr=gc.dry_leontodon===0?null:r.dry_leontodon/gc.dry_leontodon;}
 return {xiao:{common_strata:21,room_values:xr,contrasts:xfits},hey:{plots:hp.length,key_order:hk,contrasts:hfits},penryn:{species:pk,contrasts:pfits},lizard:{arms:gf}};
}
console.log(JSON.stringify({source_blobs:hashes,...compute(input)},null,2));
