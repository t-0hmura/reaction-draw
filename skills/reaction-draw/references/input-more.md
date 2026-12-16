# More input keys

Keys for metals, radicals, transition states, free arrow endpoints, and colors. For the basic input format, see [scripts/README.md](../scripts/README.md#input-format).

## Projections

Use a species-level `conformation` to request a perspective view. Supply atom maps in order around the ring. For a chair or boat, list them clockwise as drawn, starting at a tip that points up; the first and fourth positions mark the tips. Together with the directions below, the order fixes the absolute configuration, and the reverse order draws the mirror image. The script may rotate the list, keeping its direction, to start at another atom that can take the upper tip when this keeps an axial bond off the ring or spreads crowded substituents. A chair transition state that shares two bonds with another six-membered ring and has no directions may take its tips in cyclic order to fit both rings together. For a Haworth view the fifth and sixth maps are the near edge.

List directly attached substituent maps in `axial` or `equatorial` for a chair or boat (at a boat tip, `axial` is the flagpole and `equatorial` the bowsprit), or in `up` or `down` for the face of the ring. A Haworth view takes only `up` and `down`. Give a direction for a substituent at each ring stereocenter; a second substituent at the same atom takes the other position. The drawing shows these configurations by the positions, without wedges, and the checks compare them with the SMILES. Keep the stereochemistry in the SMILES. Omit `xy`, `rotate`, `flip` and `geometry` for that species.

```json
{"conformation": {"kind": "chair", "atoms": [3, 2, 10, 13, 7, 9], "equatorial": [21], "axial": [22]}}
```

Replace `chair` with `boat` or `haworth` for the other ring views. For a `sawhorse` view give the front and rear atoms, the three substituents at the front and the three at the rear. Corresponding substituents are anti. Include explicit mapped H atoms in `keep_h` when the view depends on them. With `newman`, the same eight maps give the sawhorse structure and an end-on view along the first bond. Use neutral terminal groups, explicit hydrogens or abbreviations for the six substituents. The end-on view is a set of editable graphics in the CDXML file. See the [2-bromobutane example](examples/anti_elimination.json).

For worked examples see [chair transition state](examples/chair_ts.json), [ring opening](examples/ring_opening.json), [ethylene coordination](examples/ethylene_complex.json), [metal radical](examples/platinum_radical.json) and [enolate](examples/enolate.json).

## Panels

| Key | Meaning |
|---|---|
| `eta` | Haptic attachments: `[{"metal":"metal:1", "atoms":["ring:2","ring:3", "ring:4", "ring:5", "ring:6", "ring:7"], "delocalized":true}]`; draws one plain bond to the ligand center. Requires contiguous atoms from a single ligand. Cyclic ligands default to a delocalized curve; use `false` for a system with one localized bond pattern. |
| `pseudobonds` | Distinct dotted connections between named atoms (using the same pair syntax as `hbonds`); they do not consume valence. |
| `polyhedron` | If `true`, validates the panel as a coordination-polyhedron view: at least seven donor vertices connected by pseudobonds, with no central metal atom. |
| `boxes` | Shapes enclosing species: `[{"species": ["asp"], "pad": 0.35}]` (expands to fit labels). `kind` can be `box` (rectangle, default), `rounded`, `oval`, or `brackets`. |
| `angle_exceptions` | `{"species:map": "reason"}`: allows a chain angle to deviate by more than 10°, with a required reason. |

## Species

| Key | Meaning |
|---|---|
| `wheland` | For a Wheland intermediate, give the six carbon maps in ring order, starting at the sp³ carbon, e.g. `"wheland": [1, 2, 3, 4, 5, 6]`. Write one resonance contributor in SMILES. The drawing shows an open arc along the other five carbons and a circled plus at the ring center. To show individual contributors, omit this key and link their panels with `"kind": "resonance"`. |
| `radicals` | `{"<map>":1}`: number of unpaired electrons (0, 1, or 2). List every atom that carries an unpaired electron; the count must agree with the bracket H count, charge, and bonds. An unpaired electron that the SMILES implies but `radicals` does not list fails the checks, since a missing bracket H gives the same radical. Carbon radical labels are shown; a fishhook starting at an atom leaves its movable dot. Two unpaired electrons use separated dots; radical ions retain both dot and charge. More than two localized unpaired electrons on a single atom are not supported. |
| `oxidation` | `{"<map>":2}`: adds a superscript Roman-numeral oxidation state (`0` for zero); does not affect the formal charge. |
| `geometry` | `{"<center map>":"linear"}` or `{"1":{"kind":"square_planar","ligands":[2,3,4,5]}}`. Ligand order follows the template, defaulting to SMILES neighbor order. Specify the geometry explicitly from the source; it is not inferred from the coordination number. |
| `radical_angles` | Optional atom-map-to-angle override, e.g., `{"1":180}`. Reacting dots face their fishhook target by default, or sit in the open space between the atom's bonds when the fishhook goes into one of them; deviations produce a warning. |
| `ts` | Optional boolean (default `false`). If `true`, draws the species in square brackets with an upper-right ‡. Do not add manual brackets or a dagger. |
| `polymer` | Optional `true` or `{"left": 90, "right": 91, "subscript": "n", "end_style": "bond"}`. Draws a single-strand constitutional repeating unit (CRU/SRU) between two degree-1 dummy endpoints (`left` → `right`) enclosed in IUPAC square brackets `[ ... ]ₙ` crossing both continuation bonds, with lower-right `subscript` (rendered italic for variable letters in SVG and exported as native ChemDraw `<bracketedgroup BracketUsage="SRU">`). `end_style` is `"bond"` (bare continuation termini, default) or `"cut"` (optional wavy truncation marks). Omit `left`/`right` to auto-detect two unannotated dummy atoms. The entire species must be a single connected component with at least one interior atom (separate counterions should be modeled as separate species). Explicit stereochemistry (`@`/`@@`, `/`/`\`) is preserved where supplied; acyclic backbones use 120° zig-zag geometry, while ring-adjacent or bulky-pendant exits may extend or snap horizontally to keep interior ink enclosed. |

Coordination bonds to metals are recognized automatically; `coord` also represents an additional branch of a multicenter bond. Keep these bonds straight. A haptic attachment creates a single native multi-attachment center rather than covalent bonds to every ligand atom. Delocalized rings get an ellipse, while open unbranched systems get an editable headless curve. Open systems with one localized bond pattern must set `delocalized: false`.

Geometry names: `linear`, `angular`, `trigonal_planar`, `t_shaped`, `square_planar`, `square_pyramidal4`, `see_saw`, `trigonal_bipyramidal`, `square_pyramidal`, `octahedral`, `trigonal_prismatic`. Linear centers are drawn at 180°. Wedges and hashes follow the chosen template. While `xy` still overrides final coordinates, angle deviations between 2° and 10° produce warnings; larger deviations, a linear center more than 2° from 180°, bond strokes that differ from the template and forbidden mixed-type adjacent bonds fail. Chelating ligands require explicit coordinates rather than independent branch rotation.

Transition states (TSs) are optional; include one only when requested ([Diels–Alder template](../templates/ts_diels_alder.json), [preview](../templates/ts_diels_alder.png)). In a TS SMILES, represent every forming or breaking bond as a **single bond** with `bond_style: "partial"`, and encode each `"1.5"` bond as a **single or double bond** (the template uses single bonds). Specify intended H counts explicitly inside atom brackets (e.g., `[CH2:1]`); dashed display bonds must not determine them.

## Reaction arrows

| Key | Meaning |
|---|---|
| `weight` | `normal` (default) or `bold` (Octet's bold arrow: 2.0 pt line with a larger head, e.g., for the favored path). |
| `ratio` | `equilibrium` only: forward-to-backward length ratio (default 1; 1.25 makes the back arrow 20% shorter). |
| `from_pt`, `to_pt` | Free endpoints (specify both or neither; see below). |

For arrows that cannot be positioned by the panel layout (e.g., slanted arrows, arrows starting inside a panel, or arrows between two species in the same panel), specify both endpoints:

```json
{"from": "R", "to": "I", "from_pt": {"atom": "R.gpp:6", "dxy": [4, 0]}, "to_pt": {"atom": "I.gpp:6", "dxy": [-3, -1.5]}}
```

Each endpoint specifies an atom (`"panel.species:map"`) and an offset `dxy` in bond lengths (x right, y down; default `[0, 0]`). `from` and `to` are still required to identify and place the panels (specifying the same panel twice is allowed). The arrow's `length` does not affect the drawn arrow itself, but, like `above` and `below`, still counts toward the row's arrow length and panel gap. Arrow labels assume a horizontal arrow and may touch a steep one (causing `overlap_arrow_text` to fail). An arrow between single-column panels in adjacent rows is always vertical, even when endpoints are specified.

## Color

Everything is black unless the input includes a top-level `"colors"` block. Arrows are always `#000000`; no key colors arrows, reaction-condition text, panel titles, or atom numbers.

```json
"colors": {"element": true, "heteroatoms": "element",
  "origin": [{"name": "GPP", "color": "#0072B2", "atoms": ["gpp"]},
             {"name": "methyl from SAM", "color": "#D55E00", "atoms": ["sam:11", "gpp:11"]},
             {"name": "rest of SAM/SAH", "atoms": ["sam"]},
             {"name": "E170", "color": "#CC79A7", "atoms": ["e170"]}]}
```

Specify `element`, `origin`, or both; `"colors": {}` or `{"element": false}` disables coloring.

| Key | Meaning |
|---|---|
| `element` | If `true`, labels (letters, H, charge signs) of atoms other than C, H, and D take the element color, while bonds, C, H, and D stay black. Default palette (≥ 4.5:1 on white): O `#D00000`, N `#0040C0`, S `#9A6A00`, P `#C05000`, F/Cl/Br/I `#007000`, all others (metals, B, Si, Se, etc.) `#7030A0`. Passing an object overrides specific entries: `{"O": "#B00020"}` recolors O, `{"S": null}` keeps S black, `"*"` sets (`null` clears) all other elements, and `"C"` colors C as well. An abbreviation (`OPP`) takes the element of its attachment atom; residue names have no element. |
| `origin` | List of groups `{"name", "color", "atoms"}`. Each `atoms` entry is a species `id` (all panels), `"panel.species"` (single panel), `"species:map"` (single atom across all panels), or an atom map (all species containing it). Atom-level entries take precedence over whole-species entries; assigning the same atom or species to multiple groups is an error. Each group colors its atoms (labels, H, charges, abbreviations, residue text) and bonds **between two of its own atoms**; other bonds **stay black** (one color per bond; black marks the join). `color` defaults to the Okabe–Ito palette in order (`#0072B2`, `#D55E00`, `#009E73`, `#CC79A7`, `#E69F00`, `#56B4E9`); groups beyond the sixth must specify a `color`. |
| `heteroatoms` | When both `element` and `origin` are active: `"element"` (default) keeps heteroatom labels in element color and colors the rest by origin; `"origin"` colors all atoms by origin. |

Colors use `#rrggbb` format. The scripts write explicit colors onto atoms, bonds, and residue names (rather than using Octet's "Colour by Element"), preserving them across `.cdxml` and SVG outputs. Examples: `templates/beza_color_element.json`, `beza_color_origin.json`.
