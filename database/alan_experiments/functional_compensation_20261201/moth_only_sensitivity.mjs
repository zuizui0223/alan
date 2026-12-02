// Saved-source case sensitivity, not an ALAN meta-analysis.
import fs from 'node:fs';
import crypto from 'node:crypto';
const inputs=[
  {
    "path": "database/alan_experiments/functional_compensation_20261201/diel_sensitivity.json",
    "git_blob_sha": "070cfb8fac2eaa5ecd120971316559297990d1da"
  },
  {
    "path": "results/all_species_forest/biotic_interactions/page2021_original_moth_fly_sameplant_function_20261118.json",
    "git_blob_sha": "a5c6259e5f31e5e62bb018ed950254ab22f48549"
  }
];
const base_commit="107475e6ff6b25ffebc06d2114f32e8f9dddbd3c";
function compare(l,p){
 const mean=x=>x.reduce((a,b)=>a+b,0)/x.length;
 const windows=["day","night","equal_survey_window"];
 const thresholds=Object.fromEntries(Object.entries(l.analyses).map(([mode,a])=>[mode,Object.fromEntries(windows.map(k=>{const D=a[k].effects.D.difference,L=-a[k].effects.L.difference;if(!(D>0&&L>0))throw Error("invalid directions");return [k,{fly_gain:D,lepidoptera_loss:L,moth_only_break_even:L/D}]}))]));
 const source=p.original_plant_visits_functional_source.independent_Nymphalidae_taxonomy_revision.corrected_taxon_reference_sensitivity_pollen_rate.source_paired_sameplant_records;
 if(source.length!==5)throw Error("source cells changed");
 const cases=source.map(x=>{const f=x.source_taxon_details.fly,m=x.source_taxon_details.moth;if(f.length!==1||m.length!==1)throw Error("case taxon counts changed");const qf=f[0].source_average_SVE_conspecific_grains_per_visit,qm=m[0].source_average_SVE_conspecific_grains_per_visit;if(![qf,qm].every(v=>Number.isFinite(v)&&v>=0))throw Error("invalid q");const ratio=qm>0?qf/qm:null;const checks=Object.fromEntries(Object.entries(thresholds).map(([mode,a])=>[mode,Object.fromEntries(windows.map(k=>[k,ratio===null?null:ratio>=a[k].moth_only_break_even]))]));return {study:x.source_study,plant:x.source_plant,fly_q:qf,moth_q:qm,ratio,visit_unit:x.source_visitation_unit,passes_scenario:checks}});
 const finite=cases.filter(c=>c.ratio!==null);
 const counts=Object.fromEntries(Object.keys(thresholds).map(mode=>[mode,Object.fromEntries(windows.map(k=>[k,finite.filter(c=>c.passes_scenario[mode][k]).length]))]));
 return {thresholds,cases,finite_case_n:finite.length,zero_zero_case_n:cases.filter(c=>c.fly_q===0&&c.moth_q===0).length,counts_passing_by_spec:counts,scope:"Conditional comparison of Lu Lepidoptera losses to independent Page moth single-visit q; no cross-plant causal effect or meta-analysis."}
}
const data=inputs.map(({path,git_blob_sha})=>{const b=fs.readFileSync(path);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==git_blob_sha)throw Error('Input changed: '+path);return JSON.parse(b.toString('utf8'))});
console.log(JSON.stringify({base_commit,inputs,...compare(...data)},null,2));
