# 執筆用メモ

**Does the Best Information-Sharing Topology Change at a Fixed Mean Load?**

Can two systems with the same expected number of requests benefit from different information-sharing topologies? This paper examines how the distribution of demand across dispatchers changes the best attainable balance between two servers. It identifies a range of moderate heterogeneity in which one topology provably dominates and provides examples of the opposite ranking at higher heterogeneity. The comparison allows each topology to use its own optimal local decisions under identical per-dispatcher communication budgets.


## 構成と根拠（全25頁の配分目安）
1. Introduction 2頁。観測件数と配信先数から、同じ通信予算で誰の状態を知るかに問いを移す。平均だけで順位は決まらず、中程度の偏りでは安定という結論を先に書く。
2. Related work 2頁。分散チームの情報構造比較、スケジューリング、通信量制約付き負荷分散。同じ入出次数での順序反転という具体的な性能評価に絞る。一般の情報価値の新定理とは言わない。
3. Model 3頁。予定撮像から二次処理に進む要求を一例とし、担当は事前既知、実際の発生だけ未知。処理先2台、単一ラウンド。図1は通知辺と処理要求の経路を分離。表1はmatched/net.csvからグラフ特性、需要条件・通信単位を併記。
4. General comparison 4頁。有限多項式包絡、対を組む達成法、単独入力への射影、分離集合による逆向きの比較。比較定理はAに連続する長さ5以下のブロックで先行者全員が見える分割、Bに行間交差≤1を仮定。実例の台数や確率値を定理の要件にしない。
5. Fixed-mean ranking 4頁。図2は同じH、低偏りでA上界とB下界、高偏りでA下界とB上界。中間は灰色で未決定。表2はupper.csvのID40021,40028,4391,40014。証人が示すのは順位で、J*の正確な値ではない。
6. Sensitivity 3頁。図3はbands.csvとsample.csv、無作為と意図的な選抜を別表示。表3はrobust.csvで確率推定誤差、単位処理時間での待ち時間差。低倍率では全配置と抽出配置を区別。
7. Engineering implications and limitations 2頁。平均が同じでもΣp_i(1−p_i)は変わる。各rで両網の分布は同一だが、r間では分散は固定されない。相関、担当誤認、異なる処理時間、再設定費用、持ち越し、物理リンク費用を含まない。40/96は構成可能例で標準仕様ではない。
8. Conclusion 1頁。平均と辺数だけでは決められない。2〜3倍でBへ変更する積極的根拠は対象例にない。強い偏りでは特定配置で逆転する。
9. 付録・文献 4頁。丸め、補間、再実行、書誌。235表の一致と今回の新規証明を区別。

## 査読に備えた判定
- 「局所探索の差」には相手の全規則への下界で対応。最適値そのものの推定図は不可。
- 「倍率を狙い撃ちした」には連続区間、強偏りでの固定表、無作為2万抽出で対応。上限付近の小さな差は存在証明だけに使う。
- 「平均を固定しても変動が変わる」には同一確率ベクトルを各グラフに与え、トポロジー間の比較を同じrで行う。均一時の分散からの減少は K(N−K)(a−b)²/N。
- 「配置選抜」にはB勝利例の存在と自然発生率を切り分ける。強偏り側の発生頻度は未推定。ランダム配置も固定後の表を使う。
- 「工学上の効果」にはJと単位時間換算を併記。期限内完了率や実測短縮を主張しない。実トレースで倍率、独立性、事前設定の費用は未検証。
- 本文に含めない主題は通知量の積の下限、有限容量の閾値、動的なトポロジー切替。今回の実験はこれらの優劣を証明しない。
