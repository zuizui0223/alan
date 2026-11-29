// Run from repository root: node scripts/analysis/alan_mechanism_evidence_map_20261129.mjs
// Inputs frozen at e6c567d7496cf05ff6394f596935371a961ce8b3; check out source files at these versions if necessary.
import fs from 'node:fs';import {createHash} from 'node:crypto';
const inputs={
  "catalogue": [
    "database/alan_experiments/catalogue_evidence_view.csv",
    "fc64faf8f986635cc8134320b8b1b578ea64f643"
  ],
  "stage": [
    "database/alan_experiments/stage_discordance_20261125/cross_system_stage_profiles_summary_20261128.json",
    "69100055209248e153545ef943878d3e2e456a49"
  ],
  "night": [
    "database/alan_experiments/stage_discordance_20261125/nocturnal_visitation_diel_stage_20261126.json",
    "3a75ef57157d6f16aa4e6885fa4f2ba21c4aea3d"
  ],
  "flight": [
    "database/alan_experiments/stage_discordance_20261125/flight_interception_two_programmes_20261125.json",
    "214333274b9ac8e1e2619b8d9187c67a598a00eb"
  ],
  "flow": [
    "database/alan_experiments/stage_discordance_20261125/eeres_flow_stage_interaction_20261129.json",
    "61c5ca7c3ce3dc77b0d67efee7fc318ccfe9a33e"
  ],
  "grognuz": [
    "database/alan_experiments/stage_discordance_20261125/grognuz_herbivore_mix_20261129.json",
    "854fbadde73af8b9886199d5e198b69bd3ada628"
  ],
  "predator": [
    "database/alan_experiments/stage_discordance_20261125/aquatic_predator_bridge_20261129.json",
    "95275d3b1f06462d1633f72151521ace57407931"
  ],
  "diel": [
    "database/alan_experiments/stage_discordance_20261125/global_diel_fourarm_20261129.json",
    "cf25f471469e17c2af9ec8ac1216b579af15c0a7"
  ],
  "recruitment": [
    "database/alan_experiments/stage_discordance_20261125/lundgren_visits_to_recruits_20261129.json",
    "254d633a20a738c2c4b8d231c427c24a73049fb9"
  ],
  "koren": [
    "database/alan_experiments/stage_discordance_20261125/koren_diel_seed_20261129.json",
    "612bf51318d705c3467cdee83fad9ad116dfe991"
  ],
  "wet": [
    "database/alan_experiments/stage_discordance_20261125/giavi_wet_common_rounds_20261129.json",
    "539ea85b929bf78e85eeab3130f1937b5f6b29e1"
  ],
  "origin": [
    "database/alan_experiments/capture_origin_synthesis/README.md",
    "e9bf8a0f98fb7f4b73eb728fb21c2eebf0cc33eb"
  ],
  "aphid": [
    "database/alan_experiments/aphid_predator_synthesis/README.md",
    "214b2fad973494e0c47d965062705c6a68e9681c"
  ],
  "leaf": [
    "database/alan_experiments/leaf_damage_synthesis/README.md",
    "7632d1cb2573d93d9432645c0bb78209cc7aa922"
  ],
  "compact": [
    "manuscript/biotic_synthesis/RESULTS_compact_ja.md",
    "9d5a5aaa3ba29b85e7af94b47757d2a9ab8932fb"
  ],
  "physical": [
    "database/alan_experiments/arthropod_expansion_20261122/cross_programme/physical_programme_ledger.csv",
    "7df98593be35242e3bad87ce11cf653c4eb43f22"
  ],
  "wetEvidence": [
    "database/alan_experiments/stage_discordance_20261125/WET_PLANT_POLLINATION_EVIDENCE_20261129_ja.md",
    "2b7d842686fda32e36264171c19c1ae5b5ba0084"
  ]
};
const data=Object.fromEntries(Object.entries(inputs).map(([k,[p,sha]])=>{const b=fs.readFileSync(p);const h=createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(h!==sha)throw Error(p+' source mismatch');return [k,b.toString('utf8')]}));
function analyze(data){
const z=Object.fromEntries(Object.entries(data).map(([k,v])=>[k,v.trimStart().startsWith("{")?JSON.parse(v):v]));
function csv(s){let out=[],row=[],x="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){x+='"';i++}else q=false}else x+=c}else if(c==='"')q=true;else if(c===","){row.push(x);x=""}else if(c==="\n"){row.push(x.replace(/\r$/,""));out.push(row);row=[];x=""}else x+=c}if(row.length||x){row.push(x);out.push(row)}if(q)throw Error("unclosed quote");const [h,...r]=out;return r.filter(x=>x.length>1).map(x=>{if(x.length!==h.length)throw Error("CSV width");return Object.fromEntries(h.map((k,i)=>[k,x[i]]))})}
const group=(a,k)=>{let m=new Map();for(const r of a){let x=k(r);if(!m.has(x))m.set(x,[]);m.get(x).push(r)}return [...m.entries()]};
function classify(r){let e=r.endpoint;if(/capture$/.test(e))return "capture";if(e==="spider_abundance")return "predator_presence";if(e==="web_prey_count")return "web_prey_proxy";if(/^(aphid_count_3min|aphid_abundance)$/.test(e))return "herbivore_abundance";if(e==="parasitoid_mummy_abundance")return "parasitism_proxy";if(/daytime_selected21_visits/.test(e)||r.study_id==="Lu2026")return "day_visitation";if(/herbivory$/.test(e))return "leaf_damage";if(/biomass/.test(e))return "vegetative_biomass";throw Error("unmapped "+e)}
const a=csv(z.catalogue).map(r=>({...r,family:classify(r)}));
if(a.length!==108||new Set(a.map(r=>r.effect_id)).size!==108)throw Error("catalogue count");
const groups=group(a,r=>r.programme_id).map(([programme,v])=>({programme,rows:v.length,studies:[...new Set(v.map(r=>r.study_id))],families:[...new Set(v.map(r=>r.family))].sort(),status:[...new Set(v.map(r=>r.final_eligibility))]}));
const families=group(a,r=>r.family).map(([family,v])=>({family,rows:v.length,programmes:new Set(v.map(r=>r.programme_id)).size}));
const phys=csv(z.physical);const physical=group(phys,r=>r.programme_id).map(([programme,v])=>({programme,n_records:v.length,publications:[...new Set(v.map(r=>r.doi))],measurements:v.map(r=>({measurement:r.measurement,direction:r.original_direction,status:r.meta_status}))}));
const rows=[];
function add(lane,programme,lineage,light,measurement,estimate,ci,scale,source,basis,caveat,reported_direction=null){if(estimate!==null&&!Number.isFinite(estimate))throw Error("invalid estimate");const nullValue=scale==="ratio"?1:scale==="difference"?0:null;let sign=nullValue===null||estimate===null?null:Math.sign(estimate-nullValue);let precision=ci&&nullValue!==null?(ci[0]>nullValue?"positive":ci[1]<nullValue?"negative":"includes_null"):null;rows.push({lane,programme,lineage,light,measurement,estimate,ci,scale,sign,precision,source,basis,caveat,reported_direction})}
function rr(l,p,g,m,v,ci,source,basis,caveat){add(l,p,g,true,m,v,ci,"ratio",source,basis,caveat)}
for(const [k,...vals] of [["origin","5.125","12.176"],["aphid","0.902","0.602"],["leaf","1.908","0.680","0.720"],["wetEvidence","0.379","0.646","約13%"],["compact","0.295","0.937"]])for(const v of vals)if(!z[k].includes(v))throw Error("document source literal missing "+k+":"+v);
const fr=z.flight.robert.cases["A+FW+CW"].post,fs=z.flight.swiss.cases.all_observed_weeks;
rr("flight_capture","Robert2025","Robert","flight interception lit/dark",fr.rr,fr.ci,"flight","original_reanalysis","4 blocks; not production");
rr("flight_capture","SwissForest2021","SwissForest","flight interception lit/dark",fs.rr,fs.ci,"flight","original_reanalysis","3 forests; incomplete common weeks");
rr("aquatic_relative_capture","Parkinson2016","Parkinson","aquatic-origin/terrestrial-origin RR",5.125,null,"origin","prior_synthesis_transcription","Ephydridae excluded; not emergence");
rr("aquatic_relative_capture","SevenPonds2022","Parkinson","aquatic-origin/terrestrial-origin RR",12.176,null,"origin","prior_synthesis_transcription","one pond one night; same research lineage");
for(const p of z.stage.core)rr("resource_function_relative",p.id,p.id.startsWith("Sanders")?"Sanders":p.id.replace(/\d/g,""),"downstream proxy RR / resource or host proxy RR",p.total.rr,p.total.ci,"stage","original_reanalysis",p.scope??"host and mummy abundance; shared research lineage");
const n=z.night.lu.source_block_total.base["Nocturnal|abundance"],day=z.night.lu.source_block_total.base["Diurnal|abundance"];
rr("night_visitation","SwissKnopGiavi","SwissKnopGiavi","total nocturnal visits",z.night.knop.rr,z.night.knop.outer_t6,"night","published_means_covariance_bound","unknown covariance");
rr("night_visitation","LuGannan2024","Lu","total nocturnal visits",n.rr,n.ci,"night","original_reanalysis","5 paired plots; companion JPE overlap unresolved");
rr("day_visitation","LuGannan2024","Lu","total diurnal visits",day.rr,day.ci,"night","original_reanalysis","same plots as night; not pollen");
const flow=z.flow.results.find(x=>x.name==="abundance");
rr("flow_modifier","EERES2021","EERES","flow reduction vs normal flow: drift RR / benthic RR",flow.rr,flow.ci_t5,"flow","original_reanalysis","six header tanks; flow measurement conflict; not emergence");
rr("water_addition_modifier","Hey2017_Blandy","Hey","water addition/ambient: biomass RR at low density",.295,[.068,1.269],"compact","prior_reanalysis_transcription","high density .937 [.425,2.067]; different endpoint from EERES");
rr("aphid_predator_modifier","Penryn2012_2016","Sanders","predator present/absent: aphid RR",.902,[.0564,14.40],"aphid","prior_synthesis_transcription","2013 only; later dark zero");
rr("aphid_predator_modifier","Miller2017","Miller","predator present/absent: aphid RR",.602,[.1207,3.003],"aphid","prior_synthesis_transcription","non-heated subset");
for(const [id,v] of [["local_leaf_programme_1",1.908],["local_leaf_programme_2",.680],["local_leaf_programme_3",.720]])rr("leaf_damage",id,id,"terminal leaf damage lit/dark",v,null,"leaf","prior_synthesis_transcription","local programme labels only; not globally deduplicated");
const j=z.night.jpe_abstract_ratios;
rr("reproduction_context","SwissKnopGiavi","SwissKnopGiavi","C. oleraceum fruit set approximate",.87,null,"wetEvidence","published_rounded","wet candidate; later-year seed effect unresolved");
rr("reproduction_context","LuGannan2024","Lu","P. kansuensis night-access seed set",j.seed_set,null,"night","published_rounded","night-only access; E. regelii contrasting");
rr("reproduction_context","Koren2022","Koren","S. palaestina total seed dry mass",z.koren.reproduction_pp18_22.fig8_approximate_bar_means.total_seed_mass_g.lit_over_control_approx,null,"koren","digitized_published_figure","one rooftop; no time-specific access outcome");
for(const p of z.grognuz.out){const y=p.modes.find(x=>x.mode==="date").endpoints.seed;rr("reproduction_context","Grognuz2023_2024","SwissKnopGiavi","seed count at equal slug-treatment mixture: "+p.species,(y.arms.L0+y.arms.L1)/(y.arms.D0+y.arms.D1),null,"grognuz","printed_table_transcription","reused plants and lamps; missing seed outcomes; species not independent")}
add("reproduction_context","Macgregor2015","Macgregor",true,"S. latifolia seed formation success under full-night light",null,null,"reported_direction","compact","published_direction","no numeric contrast","positive");
add("reproduction_context","Boom2020","LightOnNature",true,"S. latifolia fruit set; estimated seeds per flower",null,null,"reported_direction","compact","published_models","different colour and endpoint definitions","uncertain");
add("reproduction_context","Wilson2019","Wilson",true,"mature fruit count light vs dark",null,null,"reported_direction","compact","published_models","direct illuminance/skyglow gradients are different estimands","uncertain");
const li=z.stage.context.find(x=>x.id==="Li2026"),boom=z.stage.context.find(x=>x.id==="Boom2020");
rr("postfruit_relative","Li2026","Li","seed RR/fruit RR common support",li.rr,null,"stage","original_reanalysis","strict support reverses direction to "+li.strict_rr);
rr("postfruit_relative","Boom2020","LightOnNature","estimated seed per flower RR/fruit set RR",boom.rr,null,"stage","derived_reported_means","unknown covariance; not directly measured seeds per fruit");
const q=z.predator.ratios.find(x=>x.group==="Diptera").endpoints.visits;
add("predator_to_visit","Rieken2025","Rieken",false,"dragonfly model vs blank, Diptera visits",q.dragonfly_over_control,null,"ratio","predator","published_EMM","model vs neutral object "+q.dragonfly_over_object.toFixed(3)+" non-significant; no real predation");
add("predator_to_visit","Knight2005","Knight",false,"live dragonfly vs control, standardized paired difference",z.predator.knight_paired_standardized_total_visits,null,"difference","predator","published_t","10 pairs one pond; consumption and avoidance mixed");
for(const p of z.grognuz.out)add("herbivore_modifier","Grognuz2023_2024","SwissKnopGiavi",true,p.species+" seed interaction",p.modes[0].endpoints.seed.interaction,null,"difference","grognuz","printed_table_transcription","assigned slug presence; missing outcome sensitivity");
const w=z.wet.on_common_rounds_candidate_over_reference;
rr("wet_candidate_vs_reference","SwissKnopGiavi","SwissKnopGiavi","candidate/reference relative total day visits",w.lit_over_dark_ratio_of_mean_visits,null,"wet","original_reanalysis","2 meadow pairs, 3 rounds; flower cover unadjusted");
rr("wet_candidate_vs_reference","SwissKnopGiavi","SwissKnopGiavi","candidate/reference relative visits per floral cover",w.lit_over_dark_ratio_of_mean_visits_per_cover_unit,null,"wet","original_reanalysis","same pairs; denominator changes estimand");
for(const [stage,p] of Object.entries(z.recruitment.results))add("visit_to_recruitment","Lundgren2006_2008","Lundgren",false,stage,p.same_pairs_years_all_three_stages.means.Leucanthemum.reduced_over_control,null,"ratio","recruitment","original_reanalysis","same 5 pairs; no ALAN; seedlings not traced to sampled flowers");
const lanes=group(rows,r=>r.lane).map(([lane,v])=>({lane,n_records:v.length,n_programme_labels:new Set(v.map(x=>x.programme)).size,n_lineage_labels:new Set(v.map(x=>x.lineage)).size,positive_numeric_rows:v.filter(x=>x.sign===1).length,negative_numeric_rows:v.filter(x=>x.sign===-1).length,non_numeric_rows:v.filter(x=>x.sign===null).length,individual_intervals_exclude_null:v.filter(x=>["positive","negative"].includes(x.precision)).length,all_direct_light:v.every(x=>x.light),no_cross_lane_k_sum:true}));
const core=z.stage.core;const directCore={n:core.length,n_lineage:3,upstream_increase:core.filter(x=>x.upstream_RR>1).length,relative_downstream_attenuation:core.filter(x=>x.total.rr<1).length,absolute_downstream_decrease:core.filter(x=>x.downstream_RR<1).length,relative_ci_excludes_one:core.filter(x=>x.total.ci[1]<1).length,geomean_rr:Math.exp(core.reduce((a,x)=>a+Math.log(x.total.rr),0)/core.length),equal_programme_reference:z.stage.coreStats.descriptive.between_programme_reference,programme_values:core.map(x=>({programme:x.id,upstream:x.upstream_RR,downstream:x.downstream_RR,relative:x.total.rr,ci:x.total.ci}))};
const df=z.diel.summaries.find(x=>x.name==="four_explicit_fruit_indep");
return {catalogue:{rows:a.length,programme_labels:groups.length,study_labels:new Set(a.map(x=>x.study_id)).size,groups,families,multifamily_programmes:groups.filter(x=>x.families.length>1).length,co_presence_only:true,registered_finite_reproductive_effect_rows:0,final_eligibility:[...new Set(a.map(x=>x.final_eligibility))]},physical_ledger:{rows:phys.length,programmes:physical.length,publications:new Set(phys.map(x=>x.doi)).size,physical},core:directCore,background_diel:{n_cells:z.diel.four_valid_positive_open,n_labels:86,strict_independence_cells:df.n,strict_independence_study_labels:df.studies,additive_abs:df.metrics.interactionAbs,independent_abs:df.metrics.independenceAbs,wet_matches:z.diel.wetLinks.length},lanes,rows,scope:"Selected source-locked inventory, NOT exhaustive search or final adjudication. Different endpoint definitions, treatments, scales, units and source quality retained. No pooled cross-lane effect, no vote-count inference, no summing programme counts across lanes. Local leaf IDs are local labels. Catalogue co-presence is not co-measurement or mediation. No new primary experiment, no new formal ALAN admission."};
}
console.log(JSON.stringify({base:"e6c567d7496cf05ff6394f596935371a961ce8b3",inputs,...analyze(data)},null,2));
