# HarmonicLab — 研究資料・開発引継ぎ

更新: 2026-12-15

## 目的
中高生の吹奏楽部員が、楽器らしい音を聴きながら倍音・気柱共鳴・音律を学べるWeb教材。32倍音・包絡線編集、既存教材、スマートフォン対応を維持する。

## 参考資料
以下は過去の調査で挙がった資料。今回の記録作成では論文本文の再読や実装との照合はしていない。論文の記述、独自実装、上流コードの移植を区別する。

| 資料 | 開発上の位置付け |
|---|---|
| [MTG/sms-tools](https://github.com/MTG/sms-tools) | 正弦波・時変倍音・残差モデル |
| [Pulsetable Synthesis of Wind Instrument Tones (DAFx 2026)](https://www.audiolabs-erlangen.de/resources/MIR/2026_DittmarSBM_PulsetableSynthesis_DAFx) | 周期波形合成・音声デモ |
| [Differentiable Pulsetable Synthesis (ICASSP 2026)](https://audiolabs-erlangen.de/resources/MIR/2026-ICASSP-DiffPulse) | 学習による周期波形モデルの最適化 |
| [groupmm/libdamp](https://github.com/groupmm/libdamp) | Pulsetable系の参考実装 |
| [AES: Estimation of Transient Characteristics in Nonpercussive Acoustic Instruments](https://aes.org/publications/elibrary/elibrary-page/?id=23443) | 発音過渡特性の分析候補 |
| [Magenta DDSP](https://github.com/magenta/ddsp) | 微分可能な音響信号処理 |
| [Faust physical models](https://faustlibraries.grame.fr/libs/physmodels/) / [source](https://github.com/grame-cncm/faustlibraries) | 物理モデル合成 |
| [STK](https://github.com/thestk/stk) | デジタル導波管・励振モデル |

## 現在の合成エンジン
ユーザー提供の引継ぎ表による。コード照合・再試験は未実施。

| 方式 | 状況 |
|---|---|
| 固定倍音比 | 実装済み |
| 時変倍音・位相保持 | 実装済み |
| STFT＋残差 | 実装済み |
| SMS正弦波モデル | 実装済み |
| SMS正弦波モデル＋残差 | 実装済み |
| 周期波形合成（Pulsetable系） | 追加済み |
| 管楽器の物理モデル | 6.6 DEVで独立実験パネルを追加（試作） |

## 次の作業
1. dev-synthesis の既存エンジンを確認し、既存方式の動作を保持する。
2. Faust/STKの一次資料とライセンスを確認し、唇・シングルリード・ダブルリード・ジェット励振と管共鳴のモデルを検討する。
3. 物理モデルを比較可能な独立エンジンとして追加する。
4. 発音、定常音、減衰、音高、スペクトルの時間変化、残差、クリッピング、CPU負荷を試験する。実演録音との聴覚比較も行う。客観指標だけで音色の自然さを保証しない。
5. PC/iOSの動作を確認し、結果を記録してから安定版統合を判断する。

## 開発ルール
- main は安定版、dev-synthesis は開発版。不要なブランチは増やさない。
- 新しいチャットではまず本ファイルと README を読み、過去チャット全体を読み込む必要を減らす。
- 巨大な index.html や埋め込み音源は必要範囲だけ取得する。
- 音楽・音響の主張は一次資料に基づき、研究結果と設計上の仮説を区別する。
- 上流コードや音源を取り込む際はライセンスと帰属表示を確認する。
- 各変更後にこの記録を更新し、実施した試験と未確認事項を区別する。

## 2026-12-15: 6.6 DEV
- 実装コミット: 3f9747f4c21dea8cd5efe8bfeff9cd2de92d3bbf。
- index.html に録音不要の物理モデル実験パネルを追加。既存6方式を維持。クラリネット型の非線形リード、フルート型のジェット遅延、金管型の唇共鳴・散乱、管内の遅延線反射を独自JavaScriptで実装。Faust/STKそのものの移植ではない。
- 全スクリプト構文検査合格。3モデル×3音高（130.81, 220, 440 Hz）×2サンプルレート（44.1/48 kHz）の18条件で有限値・長さ・ピーク上限を確認。息0で3モデルとも無音。
- 44.1 kHz、息72%、調整50%での目標近傍の自己相関探索: リード型約130.47/219.40/436.63 Hz、フルート型約132.43/222.73/445.45 Hz。金管型は130.81/220 Hzで周期性が弱く、440 Hz目標で約450 Hzの周期候補。真の基音の保証なし。
- 未確認: ブラウザ/iOS実機、聴覚評価、全パラメータ掃引、既存機能回帰試験。main統合・公開なし。
- 次: 金管型の発振安定化と音高補正、管形状・放射・損失の改善、聴覚比較。サックス・ダブルリードは未実装。

## 2026-12-15: 6.7 DEV（独立金管実験）
- `experiments/brass-67.html` を追加。ローカルでも開ける単体HTML。6.6金管型と改良候補を同条件で試聴・波形・推定音高・周期性・RMS・ピーク比較。index.html（423行目の巨大音源を含む）は変更なし。既存6方式・6.6物理モデルを維持。
- STK Brass.cpp 30–145行、include/Brass.h 85–119行、STK LICENSE、Faust physmodels公式資料を参照。STKライセンスを同梱。独立した簡略モデルでありSTK/Faustの完全移植ではない。周波数依存の共鳴利得、開口バイアス、遅延調整、サンプルレート換算減衰・DC除去、経験的−2.4 Hz補正を使用。
- コードモードJavaScript上の実行試験: 44.1/48 kHz、5目標音高（65.4/130.81/220/440/880 Hz）、息72%、唇50%の10条件で改良候補の周期性0.98超・音高誤差30 cent未満・RMS0.01超。推定値は自己相関の目標近傍探索で、真の基音や聴感を保証しない。44.1 kHzの誤差は約−24.12/−5.26/−0.55/+1.29/+1.20 cent。
- 息0/20/45/72/100%、唇0/50/100%、上記音高・レートの150条件で有限値、2秒の長さ、再生ピーク0.7以下、息0で完全無音を検査。これらは全条件の音高や発振を保証するものではない。再現用: `node experiments/test-brass-67.mjs`（同じ実験HTMLのエンジンを読み込む）。
- 未確認: Node CLIでの実行、ブラウザ/iOS実機、実演録音との聴覚比較、全パラメータの音高・発振、過渡・スペクトル・放射モデル。main未統合、Pages未公開。次: 特に65 Hz付近の補正、息と唇の全域で発振条件を評価、実機試聴。その後に本体への統合を判断。巨大ファイルの取得禁止を維持。


## 6.8 DEV: 実演録音優先・過渡残差保持
- VSCO 2 CE（CC0、https://versilian-studios.com/vsco-community/）の検証済み録音を個別ファイルとして同梱。出典とSHA256はaudio/recordings/SOURCES.json。未取得録音は既存URLを維持。
- 実演録音を初期選択に変更。既存方式は保持。新方式は時変STFTの複素位相と音高変動を保持し、滑らかな倍音マスクと正のスペクトルフラックスに応じた残差を加える独自実装。Pulsetable/SMS完全移植ではない。
- 参考: https://mtg.upf.edu/node/251 ; https://www.mdpi.com/2076-3417/6/5/127 ; https://www.audiolabs-erlangen.de/resources/MIR/2026_DittmarSBM_PulsetableSynthesis_DAFx
- Actionsで録音形式、JS構文、マスク境界と倍音中心の分離を検証。聴覚・実機・実録音の再合成評価は未確認。main未統合。


## 7.0 DEV: 定常部の倍音安定化
- Acquilino et al., ISMIR 2023, pp.684–691, Fig.5: https://archives.ismir.net/ismir2023/paper/000081.pdf 。高評価音のスペクトルピークが時間的に安定していたとの観察。透明感や合成音改善の因果関係は未実証。
- 独自実験: 定常部の倍音振幅/包絡比、相対位相、音高比を7フレーム近傍で平滑化し、発音・減衰部は保持。残差雑音の混合量も調整。0%は旧方式。専門家評価データによる学習は未実施。
- 本体の実演合成モードに安定化スライダーを追加。数値・ブラウザ試験を設定。聴覚評価は未実施。


## 7.1 DEV: 金管の発音時間と輝き
- Dannenberg et al. 1998, https://www.cs.cmu.edu/~rbd/papers/tptenv98/tptenv98.htm : アーティキュレーションと強弱によって包絡線形状が変化。https://pubmed.ncbi.nlm.nih.gov/22280689/ : 強奏時の非線形伝播と高周波成分。今回の実装は物理的衝撃波シミュレーションではない。
- 16録音の既存モデルを用い、発音部分の時間伸縮を定常部から分離。強奏層スペクトルをエネルギー保存で発音付近に混合する独立スライダーを追加。どちらも0なら旧方式。32倍音・従来の安定化を維持。時間・混合係数は聴覚検証用の設計値。旧モデルの64フレーム・分析窓による時間解像度制約あり。トランペットのみ。聴覚評価は未実施。
