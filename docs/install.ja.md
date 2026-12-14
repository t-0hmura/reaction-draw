# インストール方法

お使いのエージェントに合う方法を1つ選び、スキルを追加します。続けて[必要な環境](#必要な環境)を整え、[見本の作図](#環境検査と試し描き)まで行ってください。

## skills CLI

```bash
npx skills add t-0hmura/reaction-draw
```

更新:

```bash
npx skills update
```

## GitHub CLI

```bash
gh skill install t-0hmura/reaction-draw reaction-draw
```

更新:

```bash
gh skill update
```

## Claude Code プラグイン

```bash
claude plugin marketplace add t-0hmura/reaction-draw
claude plugin install reaction-draw@t-0hmura
```

更新:

```bash
claude plugin marketplace update t-0hmura
claude plugin update reaction-draw@t-0hmura
```

## Codex プラグイン

```bash
codex plugin marketplace add t-0hmura/reaction-draw
codex plugin add reaction-draw@t-0hmura
```

更新:

```bash
codex plugin marketplace upgrade t-0hmura
codex plugin add reaction-draw@t-0hmura
```

## Antigravity プラグイン

```bash
agy plugin install https://github.com/t-0hmura/reaction-draw
```

更新: 同じコマンドを再実行します。

## 手動でのクローン

```bash
git clone https://github.com/t-0hmura/reaction-draw ~/reaction-draw
mkdir -p ~/.claude/skills && ln -s ~/reaction-draw/skills/reaction-draw ~/.claude/skills/reaction-draw                  # Claude Code
mkdir -p ~/.agents/skills && ln -s ~/reaction-draw/skills/reaction-draw ~/.agents/skills/reaction-draw                  # Codex
mkdir -p ~/.gemini/config/skills && ln -s ~/reaction-draw/skills/reaction-draw ~/.gemini/config/skills/reaction-draw    # Antigravity
```

更新:

```bash
git -C ~/reaction-draw pull
```

<a id="requirements"></a>

## 必要な環境

スキルを更新しても使えるように、専用の仮想環境をスキルの外に作ります。以下のコマンドは、インストール先の `SKILL.md` があるディレクトリで実行します。すでに専用環境があれば、まず `rdpy` を設定して `--check-env` を実行し、不足分だけを補います。

`venv` と `pip` を使える Python 3.9 以上が必要です。以下は Python 3.12 の例です。必要に応じて [Python](https://www.python.org/downloads/) を導入するか、最初のコマンドを利用できるバージョンに合わせてください。Google Chrome が使えれば、Chromium のダウンロードは省略できます。

### macOS・Linux

```bash
python3.12 -m venv "$HOME/.venvs/reaction-draw"
rdpy="$HOME/.venvs/reaction-draw/bin/python"
"$rdpy" -m pip install rdkit playwright
"$rdpy" -m playwright install chromium
"$rdpy" scripts/draw_figure.py --check-env
```

### Windows PowerShell

```powershell
py -3.12 -m venv "$HOME\.venvs\reaction-draw"
$rdpy = "$HOME\.venvs\reaction-draw\Scripts\python.exe"
& $rdpy -m pip install rdkit playwright
& $rdpy -m playwright install chromium
& $rdpy scripts\draw_figure.py --check-env
```

### 環境検査と試し描き

`MISSING` と表示された項目を補い、同じ Python で再検査します。管理者権限が必要な変更は、対象と理由を伝えて許可を得てから行います。Debian・Ubuntu では、必要に応じて次のように対処します。

- 標準の Python に `venv` がなければ `python3-venv` を導入します。
- ブラウザ用のライブラリが不足していれば `"$rdpy" -m playwright install-deps chromium` を実行します。
- 文字幅の検査に失敗したら Arial または Liberation Sans（`fonts-liberation`）を導入します。

`ENVIRONMENT OK` と表示されたら、新しい一時ディレクトリに見本を描きます。

**macOS・Linux**

```bash
out=$(mktemp -d)
"$rdpy" scripts/draw_figure.py templates/proton_transfer.json --out "$out"
```

**Windows PowerShell**

```powershell
$out = Join-Path ([IO.Path]::GetTempPath()) ([guid]::NewGuid().ToString())
& $rdpy scripts\draw_figure.py templates\proton_transfer.json --out $out
```

`RESULT: all checks pass` の表示を確認します。`$out` にある `figure.png`、`figure.svg`、`figure.cdxml` の3つがすべて空でなければ導入完了です。使用した Python のパスと出力先を利用者に伝えます。次のセッションでも `rdpy` に同じパスを設定して作図してください。
