# Harmonic Lab — 音色の実験室

吹奏楽部の中高生が、楽器の音を聴きながら倍音・気柱の共鳴・音律を学ぶWeb教材です。

公開先（GitHub Pages 有効化後）： https://physics11688.github.io/HarmonicLab/

## 使い方

ブラウザで `index.html` を開くか、公開先のURLにアクセスしてください。インストール不要です。

- 13楽器の内蔵サンプル音源、32倍音・包絡線の編集
- 元の音と加工音、倍音単体、加算合成の聴き比べ
- 音波・反射・定在波・気柱の共鳴・倍音列・純正律・平均律・和音・温度のガイド

同梱音源とガイドはネットなしでも動作します。実演録音モードは外部サイトへの接続が必要です。内蔵音源はTimGM6mbによる生成単音であり、著名奏者の録音平均ではありません。

## 公開

GitHub Pages の Settings → Pages → Deploy from a branch → main / (root) を指定します。

## ファイル

- `index.html`: Webアプリ本体（CSS、JavaScript、内蔵音源を含む）
- `COPYING-soundfont.txt`, `GPL-2.txt`: 音源の出典とライセンス（元のSoundFontは記載の上流から取得できます）

音源の著作権・ライセンスは同梱の `COPYING-soundfont.txt` を参照してください。教材は提供された「吹奏楽部員のための 気柱の共鳴」（36枚）をもとに再構成しています。元のPowerPoint自体は公開パッケージに含めていません。