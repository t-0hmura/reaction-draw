---
name: reaction-draw
description: Draw chemical structures and electron-pushing mechanisms from papers, hand-drawn images, reaction names, or descriptions using Octet Draw. Templates and a single command produce checked ChemDraw (.cdxml), SVG, and PNG files.
---

# Chemical structures and reaction-mechanism figures

Use the bundled scripts for layout, numbering, arrows, and checks; do not read their source or write your own PDF parser, checker, or renderer.

## Steps

On installation, follow [Environment setup](scripts/README.md#environment-setup) through the test drawing. Use the same Python for all commands, including in new sessions. If a dependency is missing, repair that environment and rerun `python scripts/draw_figure.py --check-env`.

Run the scripts using this folder's path, and keep both the input JSON file ([format and commands](scripts/README.md)) and the output folder (`DIR`) in your working directory.

1. For a paper, search for `mechanism`, `proposed`, `Scheme`, or `Figure` using `pdftotext` or PyMuPDF (if installed), and read only the relevant page and legend. For an image, read the species and arrows directly from it. For a reaction name or description, use the standard textbook mechanism.
2. Before writing the JSON, list every step (including catalyst/cofactor regeneration), each residue with its number, each curved arrow (source → target), charges/protonation states, and *(R)*/*(S)* descriptors. Copy the closest reaction template from [templates/](templates/README.md) and edit only the chemistry. Use the [cofactor templates and examples](templates/README.md#cofactor-examples) for mapped SMILES. Preserve atom maps and cite the figure or page in `source`. Set `"expected_stereo": {"species:map": "R"}` for every stereocenter using the paper's *(R)*/*(S)* descriptors; otherwise, derive it from the compound's standard name or a database entry ([input format](scripts/README.md#input-format)).
3. Run `python scripts/draw_figure.py --check-input input.json` before drawing. Resolve input errors and check each `INPUT WARNING` against the source. Keep intentional choices. For skeletal numbering use `numbers`, reserving `show` for visible element symbols. Then run `python scripts/draw_figure.py input.json --out DIR`. A drawing can take several minutes; set the tool timeout to at least 10 minutes and wait for the `RESULT` line without interrupting it. Leave layout to the script and omit `rows` unless the user requests a specific layout or the final output says `NEXT: LAYOUT FIX`. In the latter case, adjust only the named panel in the input, preserve the chemistry and conformation, check the input again and redraw once within the two-drawing limit. Fix every `input error`, and the `FIX` lines that a `NEXT` line places in the input itself, in the input file and rerun; these runs stop before drawing and do not count. After a drawing, fix a chemistry error (step 4) or a `FIX` line with an `Action` in the input file and rerun once. Never edit the generated drawing manually. Run the drawing command at most twice for a figure; then hand over the figure as it is. These limits apply until the figure is handed over; changes the user asks for afterwards do not count. When the user points at something to change, edit the input file and draw once. Only when the user asks to fix the failed checks, write three differently revised copies of the input that address the `FIX` lines (for example, different `offset`, `rotate`, or `bend` values, abbreviating a non-reacting group, or splitting a crowded step into two panels), draw them at once with `python scripts/draw_figure.py a.json b.json c.json --versions --out DIR`, and hand over the version named in the `BEST` line.
4. Check `figure_small.png` to verify the electron flow against the source, and review the `AUDIT` lines printed with it. Fix any chemistry error in the input file and rerun.
5. Hand over only the figure's `figure.cdxml`, `figure.svg`, `figure.png`, and a 2–4 line caption (citing the source, level of certainty, and abbreviation definitions). Never hand over the source figure or a crop of it. On `RESULT: CHECKS FAILED`, also state that it fails the checks and report its `FIX` lines in plain words; the user can point out what to change or edit `figure.cdxml`. Leave `figure_small.png` (for review) where it was drawn. Do not include PDF, TIFF, or ZIP files unless requested.

## Input file rules

- Copy elements, bond orders, charges, and stereochemistry directly from the source structure, SMILES, paper figure, or editable file.
- Never alter protonation states or the mechanism for drawing convenience. Follow the paper's species and electron flow, asking only if they are unspecified. State the mechanism's certainty (e.g., proposed, likely) in the caption.
- Start a curved arrow from a bond when its source atom has no lone pair.
- Write moving hydrogens explicitly (`[H:n]`).
- List in `show` every carbon whose symbol must be displayed (e.g., terminal methyls, carbons named in the text, or the C of CO₂); do not label every skeletal carbon.
- Number only essential atoms (those referenced in the text or product names, or moving between molecules) using `numbers`, never free text. Number a carbon with the digit alone (`1`, not `C1`); a heteroatom that the source numbers with its symbol may instead have that text as its `label` (`O3`, `N1′`), which shows the number at full size after the symbol.
- Use the dedicated [input keys](references/input-more.md) for radicals, coordination bonds, η/π ligands, oxidation states, and isotopes; never simulate them with charges, extra bonds, or free text.
- Omit `+` signs between species within a panel, as the panel title already identifies them. Use `plus` (never free text) only when the source explicitly shows a `+`.
- For a chair, boat, Haworth or sawhorse view, specify the [projection and atom order](references/input-more.md#projections) from the source.
- Draw transition states only on request: use `"ts": true` with `partial` or `1.5` bonds ([template](templates/ts_diels_alder.json)).
- Draw a polymer (reactant or product) as its repeating unit: a separate species with a dummy atom at each end and `"polymer": true`, e.g., `[*:90][CH2:1][CH2:2][*:91]` for polyethylene. The script adds the brackets and *n*; never write them as free text ([key](references/input-more.md)).
- Arrange the figure to flow left to right (wrapping into rows), with reactants oriented so electron pushing also proceeds left to right. Use another arrangement only when it reads better or is requested.
- The scripts automatically enforce ACS dimensions and checkable IUPAC rules; consult [unautomated IUPAC rules](references/iupac-rules.md) when a drawing choice is not covered here or a `FIX` line is unclear.

## Color

- Default to black unless color is requested. When using color, color heteroatom labels by element and ask whether to distinguish source molecules (substrate, cofactor, transferred group) ([color keys](references/input-more.md#color)).

## Amino-acid residue labels

- Use three-letter codes with residue numbers (`Glu170`), or one-letter codes (`K123`) when requested or used consistently in the source. Maintain one style per figure.
- Explicitly draw the reacting group's atoms, bonds, and charges, and attach arrows directly to them; the residue name is only a display label. Verify residue numbers and chain IDs against the source.
- Draw a residue whose atoms do not change (no arrow, bond, or charge change), such as a His ligand of a metal, as its name bonded directly to the atom it binds, without its side chain: `[Zn+2:1]([*:21])...` with `"residue": {"21": "His94"}`.
- Show each residue once per panel. When a residue's backbone takes part (an oxyanion hole's N–H), draw it as one species with its side chain if that takes part too, end the backbone on both sides with dummy atoms listed in `cut` (wavy truncation marks), and name the residue with a `texts` entry `near` its α carbon. Give a text's `near` atom only (no `dir` or `dist`): the script places it outward from the panel and aligns it toward the atom. Draw consecutive residues shown with their backbone as one chain, each named by its own text. A residue whose side chain alone takes part keeps its `residue` label.
