# 湿潤性植物の相対的な地上部量に対する照明効果
英国の別々の照明実験PenrynとLizardで、最終収穫時に同じ3種を比較した事後的メタ解析。光が相対的な植物量を変えるという、マクロの湿潤性偏りから導いた予測の限定試験である。

各区画で Lotus pedunculatus の地上部量を、同種と Agrostis tenuis、Anthoxanthum odoratum の地上部量の和で割った。英国PLANTATT湿潤性指標は順に8、5、6。Lotusは元の[湿潤種名簿](../../results/all_species_forest/wet_reproduction/species.csv)では比較群（candidate=False、欧州指標7.9）に属する。マクロ減少候補に特異的な応答はこの対比からは識別できない。

Penrynは2016年のshoot、54メソコスムを光×栄養段階の各6区画で集計。Lizardは2015年最終刈取りの地上部量30区画、各光条件6区画。各実験で照明条件を等重みにして暗区との割合差（ポイント）を算出し、Penrynでは3栄養段階を等重みとした。分散は各独立セルの区画間分散／区画数に重みの二乗を乗じ合計した。共有暗区は一度だけ算入。2系列REMLと修正Knapp–Hartung区間（t自由度1）で統合した。種・地点・機器の共通性と収穫資料の利用可能性による事後選択で、系統的な全研究採択ではない。

| 比較 | Penryn | Lizard | 統合差［近似95%区間］ |
|---|---:|---:|---:|
| 実験ごとの全照明条件 | −9.27 | −0.69 | −3.39［−54.02, 47.23］ |
| 両実験の琥珀色照明のみ | −6.26 | −0.80 | −0.91［−10.95, 9.13］ |

Penrynでは全54区画でLotusの地上部量が正。Lizardでは暗区1/6、照明区計1/24のみで正であり、負方向への変化余地が小さい。記載済みのゼロを保持し、未記録量の補完は行わなかった。琥珀色比較の逆分散重みはLizardが98%を占める。2実験の負方向は候補経路と整合するが、区間は正負の両方を含む。3種内の割合には分母となるイネ科の変化も寄与する。種の競争、光への直接応答、植食、繁殖の各経路は分離されず、異なる収穫法と照明条件も残る。

[Penrynの区画原表](../../database/alan_experiments/plant_sources/species_biomass_source_rows.csv)・[Lizardの区画原表](../../database/alan_experiments/grassland_sources/final_plot_materials.csv)・[計算](../../scripts/analysis/alan_lotus_share_meta.py)・[分散と重みを含む数値表](LOTUS_SHARE_META.json)
