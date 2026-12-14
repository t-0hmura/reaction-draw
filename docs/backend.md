# Octet Draw backend

For maintainers. The backend lives in `skills/reaction-draw/scripts/octet/`. `octet_draw.py` renders a **resolved figure** (`resolved/1`, produced by `specutil.resolve()`) using Octet Draw into `figure.cdxml`, `figure.svg`, `figure.png`, and `figure_small.png`, with internal data in `.state.json`. Every step that depends on actual glyph metrics happens here (bond lengthening, charges, arrows, atom numbers, boxes, and titles). `draw_figure.py` invokes it, and `check_rules.py` validates the output ([checks](checks.md)).

`dist/octet-adapter.html` bundles `adapter.ts` with the Octet Draw source at commit `934719abf213e0a8c9725256338bcbc0f305cab6` (version 1.1.1; [SamChemMan/Octet-Draw](https://github.com/SamChemMan/Octet-Draw), Apache-2.0); see `skills/reaction-draw/third_party/octet-draw/NOTICE` for bundled files and local changes. Node.js is required only when [rebuilding the page](#rebuilding-the-page).

The page renders text in Arial or Chrome's fallback (Liberation Sans or Arimo if installed, or another system font), while the exported SVG specifies Arial. `font_check` compares rendered letter and digit widths against Arial's advance widths (Octet's `arial.ts`); a deviation over 1% fails `frame`.

## Script files

In `skills/reaction-draw/scripts/`:

| File | Role |
|---|---|
| `draw_figure.py` | End-to-end pipeline: input → layout → Octet Draw → save, reload, export → checks → previews, `.state.json` |
| `specutil.py` | Input parsing, color definitions, and `resolve()` (produces the resolved figure) |
| `spec_validation.py` | Input validation; compares expected stereochemistry against map-free SMILES labels before layout |
| `layout.py` | Automatic 2D layout of an input file (uses RDKit for stereochemistry and rings) |
| `layout_repair.py` | Bounded layout alternatives, attempted only after a failed check |
| `settle.py` | Final molecule placement in each panel (chosen by a single score) and alternative layouts for candidate scoring |
| `check_rules.py` | Runs applicable checks from 60 declared detectors |
| `svg_geometry.py` | SVG path parsing, glyph bounding boxes, and distance calculations for `check_rules.py` |
| `stereochemistry.py` | CIP stereochemistry comparison between SMILES and saved coordinates/wedges |
| `octet/` | Octet Draw backend scripts and prebuilt adapter page |

## draw_figure.py

Common options and exit codes: [scripts/README.md](../skills/reaction-draw/scripts/README.md#draw_figurepy).

```bash
python draw_figure.py INPUT.json --out DIR [--dpi 600 | --png-width N] [--browser-cmd "ssh HOST /path/to/python"]
                      [--quiet] [--octet CHECKOUT --node-modules DIR]
python draw_figure.py A.json B.json C.json --out DIR --versions   # only on request (a layout revision or several versions): versions drawn at once, each in DIR/<file name>
```

| Stage | Writes into `DIR` |
|---|---|
| resolve | `.state.json` → `resolved`: fully positioned layout ([`resolved/1`](#the-resolved-figure-resolved1)) |
| draw | `figure.cdxml` (for ChemDraw), `figure.svg`, `figure.png` (600 dpi at true size, on white), `figure_small.png` (150 dpi); `.state.json` → `report` (drawing measurements), `reload` (reloaded Octet and CDXML data) |
| check | `.state.json` → `checks`, `summary` (a list of lines): check results, the initial verdict (`checks.initial_drawing`), the selected layout’s score (`checks.first_drawing`) and the full export checks (`checks.result`), backend problems, layout notes, stage timings, true dimensions, and whether the figure fits a single (3.25 in) or double (7 in) ACS column |

The command holds the output lock during [layout selection and verification](#layout-selection-and-verification). It stages the four figure files and their state together, removes the previous set and moves the new files into place, state last. An interruption can leave a partial set. The next run finishes the replacement before drawing. If a run stops before it can produce a figure, the command reports the error and leaves any previous drawing in place.

| Option | Meaning |
|---|---|
| `--png-width` | Set `figure.png` width in px instead of using `--dpi` |
| `--browser-cmd` | Run the browser step on another host that shares the same filesystem paths (Python with Playwright); pass to both `--check-env` and the full run |
| `--octet`, `--node-modules` | Build the page from an Octet Draw checkout instead of using the prebuilt bundle ([rebuilding](#rebuilding-the-page)) |

The environment variables `OCTET_DRAW_BROWSER_CMD`, `OCTET_DRAW_CHECKOUT`, `OCTET_DRAW_NODE_MODULES`, and `OCTET_DRAW_CACHE` set the corresponding defaults, and `OCTET_DRAW_TIMEOUT_SCALE` multiplies the browser's time limits (for example, `5` on a slow machine). An optional `style` block in the input overrides the default ACS dimensions: `font`, `font_size_pt` (10), `bond_length_pt` (14.4), `line_width_pt` (0.6), `bold_width_pt` (2.0), `double_spacing` (0.18), `label_margin_pt` (1.6), `hash_spacing_pt` (2.5), `number_size_pt` (8), `number_font`, and `title_size_pt` (10).

## Run

```bash
python octet_draw.py resolved.json --out out
```

```python
import octet_draw
report = octet_draw.draw(resolved_dict_or_path, 'out', dpi=600)
```

`--out`, `--dpi`, `--png-width`, `--browser-cmd`, `--octet`, and `--node-modules` work the same as in `draw_figure.py` (`out_dir`, `dpi`, `png_width`, `browser_cmd`, `octet_dir`, and `node_modules` in `draw()`). Additional options:

| Option (CLI / `draw()`) | Meaning |
|---|---|
| `--small-dpi N` / `small_dpi` | Resolution for `figure_small.png` (default 150; 0 disables generation) |
| `--browser` / `browser` | `auto` (system Chrome, falling back to Playwright's Chromium), `chrome`, `chromium`, or an executable path |
| `--cache DIR` / `cache_dir` | With `--octet`: build cache directory (defaults to `OCTET_DRAW_CACHE`; if unset, `$XDG_CACHE_HOME/reaction-draw` or `~/.cache/reaction-draw`) |
| `--node PATH` / `node` | With `--octet`: path to the `node` executable |
| `options` (`draw()` only) | Placement options passed by `draw_figure.py`: `repairCharges`, `repairArrows` (with `repairArrowIds`, `reverseCurved`, and `hookSeats`, which keeps a reacting lone pair off the side where a local arrow's hook comes onto the same atom), and `repairNumbers` (with `ownMarginPx`) widen the candidate search; `fixedCurved` and `fixedNumbers` lock saved arrow routes and number positions |

Exit codes: `0` when rendering succeeds (any layout/drawing failures are printed and recorded under `report.problems` in `.state.json`); `2` on invalid input or a failed browser step.

## Layout

`layout.py` follows the layout [rules](rules.md), normalizing all bond lengths to `1.0`:

1. The longest chain runs left to right, chains of *sp* centers (O=C=O, allenes, ketenes, nitriles, alkynes) are drawn straight, and *Z* double bonds are drawn *cis*. Ring molecules use RDKit's 2D layout, rotated so the longest chain runs to the right and then turned by up to 15° so that the bonds lie on the 30° lattice of standard drawings (rings and chains level or upright). A stereocenter whose other bonds cannot take a wedge or hash (ring bonds, multiple bonds, a transition state's partial or 1.5 bonds, and bonds to another stereocenter) shows its H as a bond, and the stereobond goes on it.
2. In subsequent panels, only reacting atoms and their terminal groups are repositioned; rearranged molecules are laid out anew and aligned over their unchanged atoms. So is a molecule with a hydrogen bond inside it (a residue's backbone N–H to the oxyanion it holds): its H faces the acceptor across the ring they close, a four-bond atom of that ring keeps its two ring bonds side by side (its other two bonds point out of the ring), and the branches between them turn until the dotted line has its span and crosses no bond.
3. The first species in a panel is the anchor, and any species sharing an `id` with another panel copies its position. A departed leaving group starts at its former atomic coordinates and shifts outward along the broken bond until clear; when the place it reaches is more than one bond length beyond the contact distance from an atom it bonds to in the new panel, by a forming bond whose arrows point at the middle of the gap between the two atoms, it is seated next to that atom instead. A species linked to an already-placed species by a curved arrow, forming bond, or hydrogen bond is oriented to face it; all other species follow `near` or are placed to the right.
4. Finally, in each panel with two or more molecules, `settle.py` adjusts molecule positions to minimize a single score using translations, seats fitted to hydrogen bonds, and flips of hydrogen-bonded terminal groups around their single bond (or around a double bond to an end whose two other atoms are alike, as in =NH2+, where the flip only swaps them). When the search stops while a dotted line is still predicted to cross or touch, each group holding an end of that line is flipped and the molecules hydrogen-bonded to the group are re-seated one after another (or, when no flip helps, each molecule holding an end of that line is put on each of its seats), and the search runs again from there; this is kept only when the score drops (at most twice per panel). The score accounts for dotted-line crossings, contacts, and spans, clearance between molecules, distance between reacting atoms, and label collisions. Initial positions are only a starting point, and moves are not penalized for distance.
5. Panels are arranged in rows with reaction arrows between them and titles aligned at a uniform height beneath each row.

## What happens

1. Octet document (`octet_draw.py`): Flips the *y*-axis (Octet uses *y*-up), preserves every atom's `ref` in the file, and converts labels, abbreviations, residue names, bond styles, lone pairs, texts, and atom numbers into Octet objects.
2. Page: Loads `dist/octet-adapter.html`, or, with `--octet`, a build cached under a hash of its sources.
3. In the page (`adapter.ts`, with browser sessions reused within the run): Lengthens bonds to expose strokes hidden by labels or to make room for arrows, numbers or marks (residue names and texts placed `near` an atom move with it); writes a label's H on a side at least 5 pt from the bonds that end neither at its atom nor at an atom bonded to it, as `overlap_text_bond` requires; keeps a label's written H on the side the same atom takes in the other panels, unless that puts them on a caption; places each circled charge into the first open slot of eight around its atom; expands boxes; routes curved arrows across a distance field of existing ink and text, turning a local arrow's concave side toward its own atom or bond even when it must cross another bond of that atom; and places atom numbers beside their atoms and titles under their panels. Paired fishhooks aim into the gap between the atoms forming a bond. Routing and SVG export use the same arrowhead outline. The page then saves (`writeOct`) and reloads (`readOct`) the document before rendering, exporting, and measuring the reloaded state. `figure.cdxml` is written by Octet's CDXML writer (`toCdxml`) with enough pages for the drawing, and `chemdraw_compat.py` then adapts it to how ChemDraw reads it: lone pair and radical dots and circled charges where the figure draws them, hydrogen bonds as rows of dots, hidden hydrogens folded into their labels, transition-state carbons without H counts with the dashes of partial bonds on the side the figure draws them, coordination bonds as dative bonds, and room for one-line captions. An annotation records each change; the fresh page undoes them, except the moved marks, and reads the file back using only Octet's CDXML reader.

## Layout selection and verification

The initial drawing receives the full checks, including CDXML. When placement fails a check or leaves a crowded label or arrow, the program compares alternatives in batches. It scores the rendered shapes and keeps each candidate’s settings separate. The drawing can change position and orientation, but a move must preserve the specified stereochemistry.

1. The search compares alternative panel layouts, adds space between close molecules and checks the combined layout. It ranks candidates by failed checks, findings, route warnings and the number of arrow clearance warnings. The current layout wins a tie.
2. Further candidates can move branches, molecules, labels, numbers and charges. It rejects moves that introduce stereochemistry findings.
3. A short hook can lengthen its bond to 1.05, 1.10, 1.15 or 1.20 standard lengths. A separate request for room around a crowded bond can reach 1.40. The longest applicable request for each open-chain bond determines its target length.
4. The search scores up to 30 distinct candidates. If all checks pass at the start of the spacing step, that step has a separate allowance of up to 10 candidates. The record in `checks.retry_counts.first_layout` gives proposals including repeats (`generated`), distinct rendering attempts including errors (`draws`) and the reasons for the selected changes (`accepted`).
5. The program reads the selected output back and runs the full checks, including the CDXML check omitted during candidate scoring. If that export fails verification, it can fall back to an earlier layout from the same run.

## The resolved figure (`resolved/1`)

Produced by `specutil.resolve()` (in bond-length units where `1.0` = `style.bond_length_pt`; *x* right, *y* down, in a single coordinate frame for the figure):

```text
{"format": "resolved/1", "name", "source", "spec_format": 2,
 "style": {font, font_size_pt, bond_length_pt, line_width_pt, bold_width_pt, double_spacing, label_margin_pt,
           hash_spacing_pt, number_size_pt, number_font, title_size_pt},
 "panels": [{"id", "title": {"text", "x", "y"} | null,
             "atoms": [{"ref": "<panel>.<species>:<map>", "el", "label", "x", "y", "charge", "circled", "ion_text",
                        "number", "color", "kind", "h", "species"}],
             "bonds": [{"a", "b", "order": 1 | 2 | 3 | 1.5, "style": "plain" | "wedge" | "hash" | "bold" | "partial" | "1.5", "color", "move"}],
             "curved": [{"id", "from": {"kind": "atom" | "bond", "refs": [...]}, "to": {...}, "electrons": 1 | 2}],
             "hbonds": [[ref, ref]], "lone_pairs": [ref], "boxes": [{"x1", "y1", "x2", "y2", "kind"}],
             "texts": [{"text", "x", "y", "size", "align"}], "angle_exceptions": {ref: reason}}],
 "reaction_arrows": [{"kind": "single" | "equilibrium", "x1", "y1", "x2", "y2", "above", "below", "weight"?: "bold", "ratio"?: number}],
 "colors": the input's colors block or null, "notes": [...]}
```

- Atoms: `el` is the element Octet draws (for abbreviations, the attachment atom, e.g., `O` for `OPP`; for residue roots, `C` or `*`/`R`); `label` is the displayed text (`null` for skeletal carbon); `kind` is `atom`, `abbrev`, or `residue`; `h` is the SMILES implicit H count; `circled` indicates a circled unit charge; `ion_text` formats an ion or 2+ charge as text; `number` is the atom number string or `null`; optional `charge_angle` specifies the circle position in degrees counterclockwise.
- Bonds: `a` is the narrow end of a wedge or hash; `move` is the endpoint (along with its attached side) that shifts when lengthened (the side facing away from neighboring molecules). Styles also include `partial` (dashed single bond, TS only) and `1.5` (bond type 2 with a dashed second line forced to the inner/ring side, preferring the ring with more `1.5` or `partial` bonds when equally small rings tie); their resolved `order` retains the SMILES single/double bond order. A double bond with an end in a hydrogen bond takes its second line's side from the covalent bonds only (Octet would count the dotted line), so a C=O whose O takes hydrogen bonds stays centred.
- Transition states (TS): TS atoms carry `ts: true`; their automatic `brackets` box carries `ts: <species-id>` with a `‡` caption at its upper right. TS H counts are saved in the native `figure-ts-h` annotation and as CDXML `NumHydrogens`.
- Boxes, texts, and arrows: Box `kind` is `box` (default), `rounded`, `oval`, or `brackets`, with optional `color` and `dashed` flags. For texts and titles, `(x, y)` is the vertical midpoint of capital letters, and `x` is the left, center, or right anchor per `align` (titles: center), with optional text `color`. A title with `null` `x`/`y` is placed beneath its panel. Reaction arrows may include an `id`.

## Files

- `figure.svg` roles: `data-role="bond"` (structure ink, including `data-kind="hbond"` and `data-kind="box"`), `data-role="mark"` (circled charges, lone pairs), and `data-role="arrow" data-id="<id>"`; captions are `<text>` elements.
- `.state.json` → `report` (in pt, SVG frame, *x* right, *y* down; `check_rules.py` measures the gaps itself):
  - `atoms`: `{ref: x_pt, y_pt, label_box_pt, moved_pt}`
  - `bonds`: `[a, b, order (0 with hbond: true), length_pt, visible_line_pt, labels, lengthened, length_before_pt, target_pt, stretched_for, stretch_ratio]` (`stretched_for` names the local arrow whose bond was grown)
  - `curved`: `[id, kind, electrons, color, start_head, end_head, start_pt, end_pt, start_ref, end_ref ({kind, refs, distance_pt}: resolved target at each end), bend, length_pt, requested]`
  - `numbers`: `[ref, text, box_pt (glyph ink), size_pt, placed, own_gap_pt, nearest_other_gap_pt, direction_deg]`
  - `charges`: `[ref, charge, kind (circle | text), center_pt, outer_d_pt, default_outer_d_pt, sign_bars, angle_deg]`
  - `texts`: `[text, role (title | text | condition | residue), caption, box_pt, size_pt]` (atom numbers appear only under `numbers`); `label_pieces`: `[ref, text, box_pt (per-glyph ink of C, H, 3 in CH3), size_pt]`; `straight_arrows`
  - Pipeline steps: `lengthening`, `charge_placement`, `boxes_grown`, `routes`, `number_placement`, `titles`
  - `font_check`: `{font, family, checked, measured_px, arial_px, ratio}` (measures a 100 px test line against Arial's advance widths)
  - Diagnostics and metadata: `problems`, `notes`, `reload {lost, cdxml_file_lost}`, `page_errors`, `browser`, `adapter_page`, `files`, `timings_s`
- `.state.json` → `reload` (the saved Octet data read back in memory, in the resolved frame): `atoms [ref, el, text, shown, chemical, charge, circled, h, pairs, color, align, charge_angle, x, y]`, `bonds [a, b, order, style, color]`, `hbonds`, `curved [id, kind (curved | fishhook), from, to, bend, color, start, end]` (arrowheads), `straight`, `captions` (with `role`), `boxes`, `numbers`, `annotations`, `style`, `lost` (properties Octet could not preserve), and `cdxml_only` (the equivalent output when reading `figure.cdxml` standalone, as ChemDraw users see it).

## Rebuilding the page

Required only after modifying `adapter.ts` or updating the Octet Draw commit. Needs Node.js 20 or newer, esbuild (`npm install`; tested with 0.28.2), and an Octet Draw checkout. In `skills/reaction-draw/scripts/octet/`:

```bash
git clone https://github.com/SamChemMan/Octet-Draw && git -C Octet-Draw checkout 934719abf213e0a8c9725256338bcbc0f305cab6
node build.mjs --octet Octet-Draw --out dist/octet-adapter.html --record dist/octet-adapter.json
```

`build.mjs` warns if the checkout is on a different commit. `dist/octet-adapter.json` records the commit hash, esbuild version, SHA-256 digests of the built page and `adapter.ts`, and byte sizes per source file; `octet_draw.py` warns when `adapter.ts` no longer matches the prebuilt page. Update `skills/reaction-draw/third_party/octet-draw/NOTICE` whenever bundled files change. To test changes without rebuilding `dist/`, pass `--octet Octet-Draw` (which builds into the cache).

## Regression test

Run `python tests/run_regression.py --layout --out DIR` to draw the templates, standard inputs and layout cases, as GitHub Actions does on Linux and Windows. With `--baseline PREVIOUS_DIR`, the test also fails on missing cases, newly failed checks at any recorded stage, new final layout warnings for any figure, or a total time above 110% of the baseline. Earlier runs without initial results show those results as unknown. The time comparison uses the same figures in both runs.

## Limits

- At a crowded atom (e.g., three or four bonds, an arrow, and a nearby label), an atom number may have no valid position that satisfies all rules (`backend problem: number ... breaks a rule`); `number_place` then warns, or fails if the number ends up closer to another atom.
- A curved arrow between two bonds sharing an atom is short when the bonds themselves are short.
