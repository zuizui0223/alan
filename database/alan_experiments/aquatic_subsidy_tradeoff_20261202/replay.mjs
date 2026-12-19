// Conditional material-flux thresholds; not observed prey mortality.
import fs from 'node:fs';
import crypto from 'node:crypto';
const data={
  "source_records": [
    {
      "id": "Ogbeide2026",
      "doi": "10.1111/1365-2435.70335",
      "dataset": "10.5281/zenodo.14516568",
      "primary_url": "https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/1365-2435.70335?campaign=woletoc",
      "scope": "Results 3.1; 16 flumes, 4 per 2x2 cell; Tetragnatha extensa; isotope dietary proportions, not attack or consumption rates",
      "arm_MAP": [
        {
          "treatment": "control",
          "aquatic": 0.56,
          "HDI": [
            0.4,
            0.64
          ]
        },
        {
          "treatment": "ALAN",
          "aquatic": 0.57,
          "HDI": [
            0.49,
            0.73
          ]
        },
        {
          "treatment": "crayfish",
          "aquatic": 0.64,
          "HDI": [
            0.49,
            0.79
          ]
        },
        {
          "treatment": "ALAN+crayfish",
          "aquatic": 0.58,
          "HDI": [
            0.35,
            0.79
          ]
        }
      ],
      "posterior_difference_MAP_vs_control": [
        {
          "treatment": "ALAN",
          "difference": 0.087,
          "HDI": [
            -0.08,
            0.25
          ],
          "BF": 6.7
        },
        {
          "treatment": "crayfish",
          "difference": 0.15,
          "HDI": [
            -0.07,
            0.31
          ],
          "BF": 11.1
        },
        {
          "treatment": "ALAN+crayfish",
          "difference": 0.049,
          "HDI": [
            -0.21,
            0.28
          ],
          "BF": 1.9
        }
      ],
      "warning": "Marginal arm MAP and posterior-difference MAP are not necessarily consistent or joint posterior estimates; never subtract HDI endpoints as a credible interval. Only ALAN vs control isolates ALAN at crayfish absent. Potential terrestrial sources sampled were leafhoppers and weevils, not moths."
    },
    {
      "id": "Manfrin2018",
      "doi": "10.1111/oik.04696",
      "dataset": "10.5061/dryad.3hf58",
      "primary_url": "https://doi.org/10.1111/oik.04696",
      "scope": "Westhavelland one illuminated reach and one control reach; repeated species-season contrasts not independent installations. Published abstract/Dryad/accepted text differ on season of positive aquatic shift. Retain positive-shift season unresolved; no effect variance.",
      "terrestrial_fraction_summaries": [
        {
          "taxon": "Pachygnatha clercki",
          "season": "positive aquatic shift; season held due to abstract conflict",
          "control": 0.79,
          "lit": 0.66
        },
        {
          "taxon": "Pachygnatha clercki",
          "season": "spring",
          "control": 0.7,
          "lit": 0.74
        },
        {
          "taxon": "Pardosa prativaga",
          "season": "spring",
          "control": 0.68,
          "lit": 0.77
        },
        {
          "taxon": "Pardosa prativaga",
          "season": "autumn",
          "control": 0.67,
          "lit": 0.72
        },
        {
          "taxon": "Opiliones",
          "season": "spring",
          "control": 0.68,
          "lit": 0.72
        },
        {
          "taxon": "Opiliones",
          "season": "autumn",
          "control": 0.68,
          "lit": 0.75
        }
      ]
    },
    {
      "id": "Graf2017",
      "doi": "10.1098/rsbl.2017.0129",
      "dataset": "10.5061/dryad.24r3m",
      "primary_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC5454242/",
      "scope": "Non-ALAN six-week mesocosm aquatic subsidy addition; 13+13 food web mesocosms and 6 plant-only; predator recruitment prevented; distinct programme from Ogbeide",
      "reported": {
        "herbivore_response_difference": {
          "t": 2.9,
          "df": 24,
          "p": 0.009
        },
        "leafhopper_survival_p": 0.006,
        "leafhopper_direction": "higher",
        "weevil_survival_p": 0.088,
        "weevil_direction": "lower",
        "herbivory_ratio": 0.45,
        "herbivory_p": 0.064,
        "plant_dry_mass_ratio": 1.19,
        "plant_dry_mass_p": 0.046,
        "spider_survival_p": [
          1,
          0.405
        ]
      },
      "warning": "No raw data recovered or original model replay; p-values as reported, not converted to sampling variance."
    },
    {
      "id": "Dreyer2016",
      "doi": "10.1111/een.12272",
      "primary_url": "https://resjournals.onlinelibrary.wiley.com/doi/10.1111/een.12272",
      "scope": "Non-ALAN lake shore enclosure midge and wolf spider density manipulation plus lab assay; abstract only in current review; no common quantitative effect adopted",
      "reported": {
        "predation_increased_without_midges_high_vs_low_spiders_pct": 30,
        "predation_high_vs_low_spiders_with_midges": "reported equal, not equivalence test",
        "lab_survival_increase_at_least_pct": 50,
        "ambient_arthropod_response": "not detected"
      }
    },
    {
      "id": "Hoekman2019",
      "doi": "10.1002/ecs2.2593",
      "primary_url": "https://esajournals.onlinelibrary.wiley.com/doi/10.1002/ecs2.2593",
      "scope": "Non-ALAN four-year midge-exclusion plot experiment; same Icelandic system as Dreyer; independent programme status not adjudicated.",
      "reported": {
        "midge_exclusion_deposition_ratio": 0.01,
        "predator_density_exclusion_open_ratio": 0.7,
        "predator_density_treatment_p": 0.032,
        "herbivore_density_treatment_p": 0.845,
        "herbivore_density_response": "not detected"
      }
    }
  ],
  "source_notes": "Numerical transcriptions from published results/abstracts, not original data extraction. Use primary model scales and author-reported uncertainty. No study pooling; supplementary mechanism context outside ALAN catalogue."
};
const parkinson_input={
  "path": "database/alan_experiments/riparian_stage_contrast_20261202/results.json",
  "git_blob_sha": "f0edb7e8f7881043be79f294b9e408c7ddb7b735",
  "ref": "0ed736ee8e2daea0464666972b62e151a3a0e6e1"
};
function analyze(data,park){
 const [og,m]=data.source_records;
 const p0=og.arm_MAP[0].aquatic;
 const rr=park.endpoint_responses.spider_final.ratio;
 const rr3=park.endpoint_responses.spider_mean_3dates.ratio;
 const cutoff=(p0,p1)=> (1-p0)/(1-p1);
 const a=[{label:"marginal arm MAP scenario",p0,p1:og.arm_MAP[1].aquatic},{label:"conditional shift at difference MAP",p0,p1:p0+og.posterior_difference_MAP_vs_control[0].difference},...og.posterior_difference_MAP_vs_control[0].HDI.map((x,i)=>({label:"conditional shift at reported HDI endpoint "+i,p0,p1:p0+x}))].map(x=>({...x,terrestrial_share_ratio:(1-x.p1)/(1-x.p0),max_combined_predator_consumption_multiplier_for_terrestrial_flux_not_to_increase:cutoff(x.p0,x.p1)}));
 const manfrin=m.terrestrial_fraction_summaries.map(x=>({...x,terrestrial_diet_fraction_ratio:x.lit/x.control,break_even_total_assimilated_flux_multiplier:x.control/x.lit}));
 const scenarios=[1,1.25,1.5,2,rr,rr3,3].map(G=>({combined_flux_multiplier:G,aquatic_fraction_threshold_at_baseline_56pct:1-(1-p0)/G,required_increase_pp:100*(1-(1-p0)/G-p0)}));
 return {formula:"F_T = G*(1-p_lit)/(1-p_dark), G = ratio of total assimilated dietary material per unit habitat per unit time. If G=D*C, D is predator abundance ratio and C is mean assimilated material per predator per time; assumes representative dietary fractions and consistent scale. Not a mortality or attack-rate model.",ogbeide_scenarios:a,manfrin_scenarios:manfrin,scenario_grid:scenarios,parkinson_context:{spider_final_RR:rr,spider_mean3_RR:rr3,scope:"Separate experiment; use abundance ratio only as hypothetical scenario assuming per-capita intake ratio 1, not a fitted cross-study predation estimate."},nonidentification:"P_terrestrial cannot be inferred from a diet fraction alone, much less moth predation or wet-plant decline. No joint posterior or consumption amount; thresholds at endpoints are scenarios, not a credible interval. No source-group contrast between species or seasons is independent in Manfrin."};
}
const b=fs.readFileSync(parkinson_input.path);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==parkinson_input.git_blob_sha)throw Error('input changed');
console.log(JSON.stringify({source:data,parkinson_input,...analyze(data,JSON.parse(b.toString('utf8')))},null,2));
