# 生活史：最終の一回だけの時間外検定（2026-12-04 固定）

状態：SPECIFICATION_LOCKED / ORIGINAL_DB_NOT_AVAILABLE_IN_CHAT / EMPIRICAL_RUN_PENDING_LOCAL. ユーザーの方針に従い、これ以上の形質・期間・モデル探索はしない。支持・不支持・支持不足を問わず、この一回を補遺に記録して終了。ここには結果をまだ記載しない。

## 一つの仮説

前期の負の光応答を示した湿潤草本のうち、短命草本（FloraVeg Annual または Biennial or short-lived と Pladias の既定 growth form）における後期の先行5年平均夜間光への再記録率応答が、polycarpic perennial herbs より負か。既存の外部形質分類を変更しない。木本、寿命不明、受容名重複、矛盾する形質は除外。元の全期間283候補ラベルは使わない。対象は既存の363湿潤形質照合レコードを出発点とするため全種からの独立再選抜ではない。元の長期調査適格性と座標の選択は既存の凍結パネル由来である。年代分割は事後的な仮説の点検であり、前向き登録済みの未見データではない。

## 一つの設計

- 前期 1999–2013。前期初年に実際に検出された種を site×species 名簿として固定。先行5年の光履歴は初年より後から始まる調査だけを採用。前期の種ごとに再記録率100×hits/visitsを、先行5年平均DN/10、直前1年DN/10、年・地点FE、既定の調査努力・季節・気象・名簿年齢で回帰する。支持：異なる光量を持つ反復年のある地点>=10、空間区画>=5、暦年>=3、残差化した露光が識別可能。前期推定値<0を固定した候補とする。前期のp値による選抜は行わない。元のRF候補の再現ではなく、今回明示した負の符号スクリーン。
- 後期 2019–2023、先行曝露 2014–2022。元DBから後期の種別hitsを読む前に、前期候補のローカルCSVを保存しSHA256で固定する。前期初年の名簿を維持。実際に調査があった年だけ、名簿種に記録がなければ検出数ゼロとする。絶滅・不在に置換しない。後期に同じsite-yearで両生活史群があり、種×地点と種×年の反復支持がある組だけを固定ルールで残す。後期の陽性記録や係数に基づく選択なし。
- 唯一の検証係数：短命群×先行5年平均DN/10。種×地点、地点×暦年、種×暦年のFE、短命群×直前年DN・気象・観察努力/季節・名簿年齢を調整。種ごとの総重みを1にする。地点年FEが共通の時変環境を吸収するが、群別の未測定交絡は残る。二方向クラスタ（100 km区画と種）分散、各クラスタ数有限補正、自由度 min(区画数,種数)−1 のt参照区間。推定の支持が足りない場合の別モデルへの切替なし。
- 後期の支持基準：両群各10種以上、20系列、10区画、実効区画数・実効種数各10以上。分散が非正または識別不能なら結果は推定不可。負方向95%区間全体が0未満なら仮説を支持、正方向なら逆方向、0を含むなら不確実。区間を跨いだ場合に無効果とは断定しない。
- 候補/生活史の交互作用を多数試さず、前期の負の符号で固定された湿潤草本だけの群間差を一回評価する。候補選択と検証時期を分離するが、同じ元資料の既存標本選択や以前の探索と独立ではない。花粉制限・送粉媒介を証明する検定ではない。

## 手元の環境での実行

必要：元の annual.duckdb（year_surveys, year_hits）、過去のPladiasアカウントJSONキャッシュ、監査済み FloraVeg Life_span.xlsx（SHA256 bc915f25e2f10655fe70fe0729635166fe2be2b843fd371041c18fa47da0a899）。既存の年次光・植物調査メタデータは凍結Git blobを検証して読む。DBの年次調査回数と光DNも照合。ライセンス制限のある種別形質原表・候補ledger・DBはリポに公開しない。

```bash
python manuscript/mechanism_comparison/final_life_history_holdout.py \
  --db /path/to/gbif_annual/annual.duckdb \
  --accounts /path/to/gbif_annual/pladias_driver_accounts \
  --floraveg /path/to/Life_span.xlsx \
  --out /path/to/final_life_history_holdout
```

出力先は新規ディレクトリ。既存ディレクトリなら停止する。design.json と early_candidates_local.csv、result.json、supplement_result.md を出力。補遺への反映には集計result.jsonとsupplement_result.mdのみを使う。数学的fixtureの --self-test は実データ検定に数えない。チャット環境に元DB・形質原表がなく、現時点で実データ実行もfixture実行も未実施。main変更なし。結果の数値を仮定しない。実行エラーや支持不足を隠さず、科学的仕様を変えてリトライしない。入力/実装の事務的誤りの修正が必要なら記録する。


## 2026-12-05：実装検証と入力不足の扱い（科学的仕様は変更しない）

- 前期の選抜で短命・多年草の片方が10種未満の場合は、後期の既定最小種数を達成できない。後期の種別記録を取得する前に `insufficient_early_selected_species` を result.json と補遺文へ出力し終了する。空の前期ledgerも保存する。出力される後期0件は未読・未評価を意味し、実際の後期生物記録が0だったという結果ではない。
- 凍結された湿潤363行の原表はverified 272行。既定の受容名一意条件の適用後、必要なverifiedアカウントは270件。この270件すべての既存JSONがあることを入力チェックに追加した。未取得・欠損したファイルを生物学的な支持不足と混同しない。元の寿命表ハッシュ確認も維持。
- 合成データのみの実装試験：[成功run 47531945760](https://github.com/zuizui0223/alan/actions/runs/47531945760)（c41dc29）。6/6合格。独立の明示的ダミー変数WLSと重み付き吸収法の係数・二方向クラスタSE・実効支持数が一致。前期選抜、固定名簿、支持不足、早期停止も確認した。試験の数値は実際の植物の結果ではない。
- 追加の欠損キャッシュguardを含むコード・試験の固定コミットは d1af7d773449520dcd71f949986cf7a929e582d6。[追加実装試験run 47532078621](https://github.com/zuizui0223/alan/actions/runs/47532078621) は **7/7合格**。欠損キャッシュが入力エラーとして扱われることも確認した。これは合成試験であり、元DBを使わない。
- 今回の実行環境には annual.duckdb、Life_span.xlsx、pladias_driver_accounts が存在しないことを再確認した。実データの一回の検定は引き続き未実施。結果が出るまで新しい生活史仕様を追加しない。

手元のリポジトリで上記コミットを取得し、現在作業中のブランチを変更せず別worktreeを使う例：

```bash
git fetch origin analysis/wet-life-history-lag-20261202
git worktree add --detach ../alan-final-holdout d1af7d773449520dcd71f949986cf7a929e582d6
cd ../alan-final-holdout
python -m pip install numpy pandas scipy duckdb openpyxl
python manuscript/mechanism_comparison/final_life_history_holdout.py --db /absolute/path/annual.duckdb --accounts /absolute/path/pladias_driver_accounts --floraveg /absolute/path/Life_span.xlsx --out /absolute/path/final_life_history_holdout
```

成功時または支持停止時に result.json、design.json、supplement_result.md が出力される。補遺更新時に集計3ファイルだけを共有し、元DB、種別形質原表および候補ledgerの共有は不要。欠損入力の例外は検定結果ではなく実行前の障害として区別する。
