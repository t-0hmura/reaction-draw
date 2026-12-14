# Installation

Choose one method to install the skill for your agent. Then [set up the environment](#requirements) and [draw the sample](#environment-check-and-test-drawing).

## skills CLI

```bash
npx skills add t-0hmura/reaction-draw
```

Update:

```bash
npx skills update
```

## GitHub CLI

```bash
gh skill install t-0hmura/reaction-draw reaction-draw
```

Update:

```bash
gh skill update
```

## Claude Code plugin

```bash
claude plugin marketplace add t-0hmura/reaction-draw
claude plugin install reaction-draw@t-0hmura
```

Update:

```bash
claude plugin marketplace update t-0hmura
claude plugin update reaction-draw@t-0hmura
```

## Codex plugin

```bash
codex plugin marketplace add t-0hmura/reaction-draw
codex plugin add reaction-draw@t-0hmura
```

Update:

```bash
codex plugin marketplace upgrade t-0hmura
codex plugin add reaction-draw@t-0hmura
```

## Antigravity plugin

```bash
agy plugin install https://github.com/t-0hmura/reaction-draw
```

Update: Re-run the same command.

## Manual clone

```bash
git clone https://github.com/t-0hmura/reaction-draw ~/reaction-draw
mkdir -p ~/.claude/skills && ln -s ~/reaction-draw/skills/reaction-draw ~/.claude/skills/reaction-draw                  # Claude Code
mkdir -p ~/.agents/skills && ln -s ~/reaction-draw/skills/reaction-draw ~/.agents/skills/reaction-draw                  # Codex
mkdir -p ~/.gemini/config/skills && ln -s ~/reaction-draw/skills/reaction-draw ~/.gemini/config/skills/reaction-draw    # Antigravity
```

Update:

```bash
git -C ~/reaction-draw pull
```

## Requirements

Use a dedicated Python environment outside the skill folder so updates leave it intact. Run the commands below from the installed folder containing `SKILL.md`. If the environment already exists, set `rdpy` and run `--check-env` first. Install only what is missing.

Use Python 3.9 or later with `venv` and `pip`. The examples use Python 3.12. Use the installed Python in the first command, or install [Python 3.12](https://www.python.org/downloads/) if no suitable version is available. Skip the Chromium download if Google Chrome is available.

### macOS and Linux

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

### Environment check and test drawing

If the check reports `MISSING`, fix each item and rerun the check with the same Python. Ask for approval before making changes that require administrator access. On Debian or Ubuntu, use the following fixes as needed.

- If the system Python lacks `venv`, install `python3-venv`.
- If the browser lacks system libraries, run `"$rdpy" -m playwright install-deps chromium`.
- If the font width check fails, install Arial or Liberation Sans (`fonts-liberation`).

Once the check prints `ENVIRONMENT OK`, draw the sample in a new temporary folder.

**macOS and Linux**

```bash
out=$(mktemp -d)
"$rdpy" scripts/draw_figure.py templates/proton_transfer.json --out "$out"
```

**Windows PowerShell**

```powershell
$out = Join-Path ([IO.Path]::GetTempPath()) ([guid]::NewGuid().ToString())
& $rdpy scripts\draw_figure.py templates\proton_transfer.json --out $out
```

Confirm `RESULT: all checks pass` and check that `$out` contains nonempty `figure.png`, `figure.svg`, and `figure.cdxml`. Report the verified Python path and the output folder. In later sessions, set `rdpy` to the same path and use it for every drawing command.
