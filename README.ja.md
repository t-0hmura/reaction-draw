# `reaction-draw` skill v2.1.0

[![License](https://img.shields.io/github/license/t-0hmura/reaction-draw)](LICENSE) [![Release](https://img.shields.io/github/v/release/t-0hmura/reaction-draw)](https://github.com/t-0hmura/reaction-draw/releases/latest)

[English](README.md) | 日本語

**AIエージェント**に、**化学構造式**と巻矢印つきの**反応機構**を描かせるskillのプラグインです。有機反応の説明や、教科書的な反応名、手書きの画像、論文をもとにして、PNG、SVG、CDXML形式の画像を作成させることができます。

IUPACの反応機構の描画規則と、化学描画アプリ[Octet Draw](https://github.com/SamChemMan/Octet-Draw)をベースにskill化しています。

> 反応機構図は、内部のプログラムがレイアウトを最適化して出力するため、エージェントによる描画の手直しは基本的に行う必要がありません。したがって描画自体にかかるtokenの消費は最小限に抑えられています（by [@kokekokko-km](https://github.com/kokekokko-km)）。


## 使用例

有機反応、残基ラベル付きの酵素反応、金属錯体、ラジカル、遷移状態、ポリマー（by [@dribrahimsalama](https://github.com/dribrahimsalama)）に対応しています。

> 論文のPDF（doi:10.1002/anie.202111217）をもとに、BezA のメチル基転移の反応機構を描いてください。SAM が GPP の C6 をメチル化して C7 カチオンが生じ、続いて Glu170 が C6 のプロトンを引き抜きます。

| ![BezA のメチル基転移の反応機構](docs/example/beza_mechanism.png) |
| :--- |

---

> 求核アシル置換の反応機構例を描いてください。

| ![求核アシル置換の反応機構](skills/reaction-draw/templates/acyl_substitution.png) |
| :--- |


## インストール方法

AIエージェントに次のように依頼してください。[導入手順](docs/install.ja.md)には OS 別のコマンドを掲載しています。

> https://github.com/t-0hmura/reaction-draw の導入手順に沿って、スキルのインストール、Python 環境の構築、動作確認、見本の作図まで進めてください。


## 使い方

エージェントに、たとえば次のように指示します。

> この論文で提案されている反応機構を、reaction-draw スキルで巻矢印の図にしてください。

エージェントは同梱のスクリプトで作図と検査を行い、図を CDXML、SVG、PNG の3形式で渡します。

図をさらに微調整したいときは、直したい箇所を、以下の例のような文面や画像で説明して修正を指示してください。エージェントが入力ファイルを直して描き直します。

> 赤丸の箇所は余白あけて、青丸の箇所は結合伸ばしてください。
> ![分子の間の余白に赤丸、Ado の結合に青丸を付けた BezA の図](docs/adjusting_before.png)

エージェント（Claude Sonnet 5.5）が、この画像と上の指示から描き直した図です。

| ![分子の間の余白が広がり、Ado の結合が伸びた同じ図](docs/adjusting_after_ja.png) |
| :--- |

## ベンチマークしたモデル

Claude の 2 モデルと GPT の 2 モデル（effort: high）に反応機構を描く 12 問を出題しました。Sol 6.2 high は全 12 問で合格しました。Sonnet 5.5 high は 10 問、Haiku 5.5 high は 7 問、Luna 6 high は 6 問で合格しました。1 枚あたりの所要時間の中央値は、Sonnet 5.5 high が約 2.5 分、Haiku 5.5 high が約 5 分、Sol 6.2 high が約 3 分、Luna 6 high が約 4.5 分でした。詳細は [docs/benchmark](docs/benchmark/README.ja.md) を参照してください。

## 限界

反応機構が複雑な場合や、論文で原子の移動が省略されている場合は、図に誤りが生じることがあります。反応の説明を補うか、修正箇所を具体的に指示してください。

## ライセンス

`reaction-draw` skillは、Apache License 2.0 の下で配布されます。Octet Draw（Apache-2.0）のビルド済みのコードを同梱しています。詳細は `LICENSE` と `NOTICE` を見てください。

## ヘルプ

質問、問題の報告や機能の要望は [Issues](https://github.com/t-0hmura/reaction-draw/issues) へお寄せください。
