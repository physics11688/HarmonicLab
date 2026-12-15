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
| 管楽器の物理モデル | 未実装 |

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
