// Usage: node scripts/analysis/alan_aquatic_predator_bridge_20261129.mjs species.csv shared_adult_chains.csv
import fs from 'node:fs';
import {createHash} from 'node:crypto';
const source={
  "roster_commit": "db82976f834cc048e76e69e6f621ba11e3ef33e5",
  "blobs": {
    "results/all_species_forest/wet_partner_composition/species.csv": "bdca428269614c51e2c592f8757384d60f78438e",
    "results/all_species_forest/wet_shore/shared_adult_chains.csv": "449a2b9b7af8be7a0d3ba54b2b42758e2212ba6e"
  },
  "review": {
    "doi": "10.1111/jen.13359",
    "data": "10.5281/zenodo.13935097",
    "workbook_md5": "e8442a46391f8e2e80794ce08b15d7ad",
    "named_aquatic_visitor_plants": [
      "Nymphoides peltata",
      "Nuphar lutea",
      "Cirsium palustre"
    ],
    "named_aquatic_hoverflies": [
      "Eristalis tenax",
      "Eristalis nemorum",
      "Eristalis arbustorum"
    ],
    "records": {
      "all": 1478,
      "ETP": 4,
      "Odonata": 5,
      "aquaticDiptera": 36
    },
    "scope": "Named examples in published Results section 3.1, not the entire workbook; neither full workbook nor supplement could be fetched."
  },
  "rieken": {
    "doi": "10.1007/s11829-026-10288-9",
    "data": "10.5061/dryad.1c59zw4bt",
    "year": 2026,
    "source": "Published article Results, Figs 2–3 and text; EMMs, not raw sample means",
    "site": "one Hamburg pond, June–August 2025",
    "blocks": 22,
    "days": 15,
    "flowersPerBlock": 9,
    "flowersPerTreatmentBlock": 3,
    "rateBlocks": {
      "Diptera": 22,
      "Hymenoptera": 16
    },
    "groups": {
      "Diptera": {
        "visits": {
          "control": 4.54,
          "object": 3.06,
          "dragonfly": 2.29
        },
        "duration": {
          "control": 47.86,
          "object": 36.31,
          "dragonfly": 29.51
        }
      },
      "Hymenoptera": {
        "visits": {
          "control": 2.74,
          "object": null,
          "dragonfly": 1.47
        },
        "duration": {
          "control": 39.8,
          "object": null,
          "dragonfly": 23.99
        }
      }
    },
    "author_tests": {
      "dragonfly_vs_control_visitation_both": "p<0.01",
      "dragonfly_vs_control_duration_both": "p<0.01",
      "dragonfly_vs_object_both_outcomes_both_groups": "non-significant",
      "object_vs_control_Diptera_visits": "p=0.01",
      "object_vs_control_Diptera_duration": "p=0.04",
      "taxon_by_treatment_visits": {
        "chisq": 0.87,
        "p": 0.65
      },
      "taxon_by_treatment_duration": {
        "chisq": 1.85,
        "p": 0.4
      }
    },
    "scope": "No ALAN treatment; no pollen deposition or reproductive outcome; visitation EMM per hour, duration EMM from log10 model; different support across taxa; covariance unavailable. Dryad download file 4965081 returned 403 via web; container DNS failure. No original CSV fit."
  },
  "knight": {
    "doi": "10.1038/nature03962",
    "source": "Original paper Figs 2–5 and Methods, pp 880–883",
    "ponds": {
      "fish": 4,
      "no_fish": 4,
      "assignment": "observational"
    },
    "cage_pairs": 10,
    "live_dragonfly_randomized_within_pair": true,
    "one_pond": true,
    "t_total_visits": -3.5,
    "p_total_visits": 0.007,
    "fish_pond_tests": {
      "adult_odonate_F": 10.85,
      "visitor_F": 11.45,
      "pollen_limitation_F": 7.91,
      "df": [
        1,
        6
      ]
    },
    "pollen_limitation": "Reported more than twice as high near fish-free ponds; figure 4 approximate 14.5 vs 6.2 seeds in supplemented-minus-control, not relative reproductive output.",
    "scope": "Live predator can eat visitors; separate pond observational comparison and randomized live-predator cage experiment do not identify the full causal pathway. No ALAN treatment."
  },
  "graf": {
    "doi": "10.1098/rsbl.2017.0129",
    "data": "10.5061/dryad.24r3m",
    "aquatic_subsidy": 13,
    "terrestrial_food_web": 13,
    "plant_only": 6,
    "plant": "Urtica dioica",
    "herbivory_RR": 0.45,
    "biomass_RR": 1.19,
    "author_p": {
      "herbivore_type_interaction": 0.009,
      "leafhopper_survival": 0.006,
      "weevil": 0.088,
      "herbivory": 0.064,
      "biomass": 0.046
    },
    "scope": "Aquatic insect subsidy addition with predator numbers maintained. Herbivory and biomass, not pollination or ALAN. Published statistics only."
  }
};
const b=process.argv.slice(2).map(p=>fs.readFileSync(p));
const blob=b=>createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
if(b.length!==2||b.some((v,i)=>blob(v)!==Object.values(source.blobs)[i]))throw Error('source mismatch');
function calculate(src,texts){
 const parse=s=>{let [h,...lines]=s.trim().split(/\r?\n/);let keys=h.split(",");return lines.map(l=>{let a=l.split(",");if(a.length!==keys.length)throw Error("unexpected CSV columns");return Object.fromEntries(keys.map((k,i)=>[k,a[i]]))})};const [plants,chains]=texts.map(parse);if(plants.length!==363||plants.filter(x=>x.candidate==="True").length!==58||chains.length!==272)throw Error("input changed");
 const named=src.review.named_aquatic_visitor_plants.map(name=>{const a=plants.filter(x=>x.species===name||x.accepted===name);if(a.length!==1)throw Error("ambiguous source name");let x=a[0];return {species:name,sp:x.sp,candidate:x.candidate==="True",moisture:+x.indicator,prior_visitor_species_records:+x.visitors_documented,prior_predator_records:+x.predators_documented}});
 const hoverflies=src.review.named_aquatic_hoverflies.map(visitor=>{const x=chains.filter(r=>r.visitor===visitor);return {visitor,shared_predator_pair_types:x.length,non_inat_pair_types:x.filter(r=>+r.source_pairs_without_inat>0).length,chains:x}});
 const ratios=Object.entries(src.rieken.groups).map(([group,m])=>({group,endpoints:Object.fromEntries(Object.entries(m).map(([k,v])=>[k,{dragonfly_over_control:v.dragonfly/v.control,object_over_control:v.object===null?null:v.object/v.control,dragonfly_over_object:v.object===null?null:v.dragonfly/v.object}]))}));
 const reviewCounts=src.review.records;
 return {source:src,roster:{n:plants.length,candidates:58,references:305,named,hoverflies},review_occurrence_fraction:(reviewCounts.ETP+reviewCounts.Odonata+reviewCounts.aquaticDiptera)/reviewCounts.all,ratios,knight_paired_standardized_total_visits:src.knight.t_total_visits/Math.sqrt(src.knight.cage_pairs),scope:"A new source-level secondary arithmetic analysis and frozen roster crosswalk. No new independent ALAN experiment, no full literature table or individual data acquisition, no synthesized common effect or inference about wet candidate enrichment. Named plants were selected by source authors as high aquatic visitation examples; not a probability sample. Distinguish predator cue vs neutral object, live predator vs cage control, and aquatic subsidy as food. Unrecorded links are not absence."}
}
console.log(JSON.stringify(calculate(source,b.map(v=>v.toString('utf8'))),null,2));
