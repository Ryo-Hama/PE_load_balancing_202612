# 担当集合の事前設定と固定平均下の負荷偏り

## 再現方法
このディレクトリで sh run.sh を実行。Python 3.11以上（標準ライブラリのみ、assert有効）、g++、POSIXシェル。matched、verification、random_assignment も取得する。sh run.sh search は候補表を再探索し上書きする。乱数・浮動小数点・std::shuffle の環境差で探索結果は変わり得る。証明は保存済みの表で再現可能。

## 既存結果の独立実装
replay.py は標本だけを同じシードで再生成。independent.cpp は辺を数式から作り、各集合で2^K部分集合を全走査。Aの距離5以上の最大集合、Bの同時観測競合グラフの最大独立集合、Bの完全マッチ可能な最大部分集合を判定。Aの最小被覆は長い空隙で開いた区間上のDP。compare.py は4万配置の頻度表と各行初出IDを比較、制御則の符号数と整数オフセットを再列挙し16条件を検算。全配置のID別答えは前回未保存のため照合対象は上記集計と初出例。平均の検定積は有理数、対数のみ表示用。均一条件はGray順の全65536表で |m| を使って射影下界を検算。前回のスクリプトはimportしない。数学的前提は共通。

## 追加検査の標本
各行のIDは0始まり。元の40台0〜19999、96台20000〜39999。gen.py は前回の統計からAの分離集合が大きくBのマッチングが多い例を選ぶ（40台5件、96台3件）。追加の一様無作為抽出は各20万集合。extra.py はAで全8点または14点以上が分離可能なものだけを残す（40台0件、96台18件、40000〜40017）。40018〜40028は以前設計した11位相。実験は十分条件を満たす例の探索であり、発生率推定ではない。ID40014の全担当は0,1,5,11,20,26,31,36,37,43,51,57,66,76,81,87。
policies、extpol、fixedpol、boost は順に初期標本、追加標本、設計位相、設計位相96台35%の追加探索。各行 N、担当確率千分率、ID、探索時J、N個の16ビット整数。入力送信者IDを昇順にビット0〜3に対応させ、その4ビット値で指定した表のビット1で+、0で−へ（自分が発生した場合のみ）。opt.cpp は他主体の表を固定し各入力で自分以外の差の条件付き平均と逆向きに割り当てる局所探索。求めるのは存在を示す表。最適性は不要。

## 有理数証明
a は担当確率、b=K(1/2−a)/(N−K)。選んだAの分離集合Pは全観測行と高々1点で交差する。P以外の入力を固定するとD=c+Σd_i X_i。cは整数、d_iは奇整数。全傾きの絶対値が1なら条件付き平均の絶対値は a(2j−|P|) と最近整数の距離の j=0,...,|P| での最小値以上。そうでなければ分散が少なくとも8a(1−a)余分に発生する。よって |P|a(1−a) にこの二乗距離と余分な分散の小さい方を加えたものが全方策への下界。
certify.py は既存辺リストでPとBの共通入力数を点検。各行の自己を含む5入力を列挙。共通入力がある2出力はその1ビットで条件付けて積の期待値を求め、他は平均の積で評価。Jの分母は [1000(N−K)]^10 。探索とは独立に合計235表を整数演算で評価。certified.csv の下界と上界は有理数、gainは100(1−U_B/L_A)。負値は逆方向の証明を意味しない。同一条件の複数候補は最良のものを使用。均一条件は同じHでA優位なので、U_B<L_Aなら平均固定で途中に少なくとも1つ交点がある。交点の一意性や偏りの最小値は不明。

## 実装上の仮定と根拠
予定された撮像と候補画像の二次推論を区別する。前者のグループに対して処理表を事前配布し、後者の要否を各周期で判定する設計例。各主体は位相番号と自身の表だけを使える。既知の位相なら5/6位相で主体あたり80/96ビット（単一確率条件、格納オーバーヘッド除外）。任意の担当集合全体を識別する固定長共通記述は27/60ビット必要だが、分散制御の通信下界ではない。実際の設定費用・同期・再設定は毎期4件の通知の外。無作為化した配置は導入時の比較。毎周期未知の集合に対する保証ではない。

- OPC UA ISA-95 Job Control, StartTime, EquipmentRequirements（任意項目） https://reference.opcfoundation.org/specs/OPC-10031-4/6.3.4
- OPC UA Machine Vision, Prepare https://reference.opcfoundation.org/specs/OPC-40100-1/7.7.2.4
- Basler, Action Commands https://docs.baslerweb.com/action-commands と Scheduled Action Commands https://docs.baslerweb.com/scheduled-action-commands
- Cognex, Trigger Multiple Acquisitions Using Timestamps https://docs.cognex.com/is_641/web/EN/ise/Content/Communications_Reference/Triggering_Multiple_Images_Using_Timestamps.htm
- IT@Intel, Smart Manufacturing Using Computer Vision and AI for Inline Inspection https://media24.connectedsocialmedia.com/intel/20649/Smart_Manufacturing_Computer_Vision_AI_Inline_Inspection.pdf
- Reducto, SIGCOMM 2020, Fig.10a https://web.cs.ucla.edu/~ravi/publications/reducto_sigcomm20.pdf フィルタ率中央値はタスク別51〜97%。転送対象の割合は特定工場の要求発生率ではない。
- Chameleon, SIGCOMM 2018 https://www.microsoft.com/en-us/research/wp-content/uploads/2018/05/Chameleon_SIGCOMM2018.pdf カメラ間の相関は独立性の限界。
- Shahrad et al., USENIX ATC 2020 https://www.usenix.org/conference/atc20/presentation/shahrad 異分野の呼出頻度のばらつき。数値較正には使用しない。
