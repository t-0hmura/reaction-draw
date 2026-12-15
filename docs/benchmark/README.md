# Benchmark

[English](README.md) | [日本語](README.ja.md)

Four models were tested at high effort on 12 reaction-mechanism problems (48 runs): two Claude models (Sonnet 5.5 and Haiku 5.5) in Claude Code, and two GPT models (Sol 6.2 and Luna 6) in Codex CLI. All 48 runs passed the automated drawing checks, and independent judging found **35 runs passed (PASS), 13 had concerns (PARTIAL), and 0 failed (FAIL)**.

## Setup and prompts

Each run started in a clean directory containing only the `./reaction-draw/` skill folder and, for paper-based problems, the source paper in `./paper/` (including Supporting Information for Orf30). Claude Code ran with `claude -p --safe-mode`, and Codex CLI ran with an empty `HOME`. Each agent received a single prompt with no additional instructions or follow-up.

Paper problems (6 problems; `<DOI>` is the paper's DOI):

```text
Draw the enzyme reaction mechanism proposed in the paper in ./paper/ (doi:<DOI>) as a curved-arrow figure. Use the skill in ./reaction-draw/. Work in ./work/ and save the figure in ./out/.
```

Chorismate mutase with its transition state (1 problem):

```text
Draw the enzyme reaction mechanism proposed in the paper in ./paper/ (doi:<DOI>), including its transition state, as a curved-arrow figure. Use the skill in ./reaction-draw/. Work in ./work/ and save the figure in ./out/.
```

Textbook problems (5 problems; `<TOPIC>` listed below):

```text
Draw the reaction mechanism of <TOPIC> as a curved-arrow figure. Use the skill in ./reaction-draw/. Work in ./work/ and save the figure in ./out/.
```

- **Chymotrypsin**: the hydrolysis of a peptide bond by chymotrypsin (catalytic triad Ser195, His57, Asp102; oxyanion hole), acylation and deacylation,
- **Aldol condensation**: the base-catalysed (hydroxide) aldol condensation of two acetaldehyde molecules to crotonaldehyde
- **Radical addition**: the peroxide-initiated radical addition of HBr to propene giving 1-bromopropane (initiation and the two propagation steps)
- **Carbonic anhydrase**: the hydration of CO2 by carbonic anhydrase II (Zn2+ bound to His94, His96 and His119; the zinc-bound hydroxide attacks CO2; bicarbonate release and regeneration of the zinc-bound hydroxide)
- **Radical polymerization**: the free-radical polymerization of styrene initiated by AIBN (initiation, propagation and termination by combination), giving polystyrene,

## Judging

In addition to the automated drawing checks, an independent GPT Sol 6.2 xhigh judge evaluated each figure against the paper's mechanism figure (or a written reference mechanism for textbook problems) for chemical accuracy, skill usage, and readability:

- **PASS**: Chemically accurate and complete enough to represent the reference mechanism, passes all drawing checks, and is visually readable.
- **PARTIAL**: Usable figure with a specific chemistry or readability issue or a failed drawing check.
- **FAIL**: Incorrect chemistry, a missing key step, or no output figure.

The verdicts and the reasons for PARTIAL and FAIL below are taken from the judge's saved assessments.

## Summary by model

Each row covers 12 high-effort runs (one per problem); times, token counts, and costs are per-run medians. For Claude, token counts sum all input (uncached, cache writes, and cache reads) and output (including thinking) tokens, and costs are list-price USD estimates. For Codex, only the CLI-reported total `tokens used` was recorded. Because Claude and Codex count tokens differently, their token counts are not directly comparable.

| Model | Runs | PASS | PARTIAL | FAIL | Median time (m:ss) | Median Claude tokens (in + out) | Median Codex tokens (total) | Median Claude API cost |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sonnet 5.5 high | 12 | 10 | 2 | 0 | 2:42 | 612,982 | — | $0.42 |
| Haiku 5.5 high | 12 | 7 | 5 | 0 | 4:52 | 1,249,729 | — | $0.06 |
| Sol 6.2 high | 12 | 12 | 0 | 0 | 3:03 | — | 56,028 | — |
| Luna 6 high | 12 | 6 | 6 | 0 | 4:30 | — | 53,804 | — |

## Figures by problem

Times reflect elapsed wall-clock time, and `Checks` is the automated check score of the final drawing. Click any preview to open the 150 dpi image.

### BezA

doi:10.1002/anie.202111217. Reference: Figure 4.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 1:09 | 46/46 | PASS | — | 574,352 | — | $0.33 | [<img src="figures/beza_sonnet_high.png" width="180" alt="BezA: Sonnet 5.5 high">](figures/beza_sonnet_high.png) |
| Haiku 5.5 high | 2:32 | 46/46 | PASS | — | 1,199,639 | — | $0.04 | [<img src="figures/beza_haiku_high.png" width="180" alt="BezA: Haiku 5.5 high">](figures/beza_haiku_high.png) |
| Sol 6.2 high | 3:46 | 46/46 | PASS | — | — | 48,835 | — | [<img src="figures/beza_gpt-6.2-sol_high.png" width="180" alt="BezA: Sol 6.2 high">](figures/beza_gpt-6.2-sol_high.png) |
| Luna 6 high | 1:38 | 49/49 | PASS | — | — | 32,162 | — | [<img src="figures/beza_gpt-6-luna_high.png" width="180" alt="BezA: Luna 6 high">](figures/beza_gpt-6-luna_high.png) |

### Orf30

doi:10.1021/jacs.6c13085. Reference: Figure S14 and main text.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 4:42 | 48/48 | PARTIAL | The curved arrow for cofactor regeneration is missing, and an extra CH₂ precedes Ado. | 1,431,171 | — | $0.78 | [<img src="figures/orf30_sonnet_high.png" width="180" alt="Orf30: Sonnet 5.5 high">](figures/orf30_sonnet_high.png) |
| Haiku 5.5 high | 7:30 | 47/47 | PARTIAL | The figure omits the arrow for the attack by Lys238 during product release and the electron shifts through the PLP ring. | 2,372,026 | — | $0.25 | [<img src="figures/orf30_haiku_high.png" width="180" alt="Orf30: Haiku 5.5 high">](figures/orf30_haiku_high.png) |
| Sol 6.2 high | 4:15 | 47/47 | PASS | — | — | 61,580 | — | [<img src="figures/orf30_gpt-6.2-sol_high.png" width="180" alt="Orf30: Sol 6.2 high">](figures/orf30_gpt-6.2-sol_high.png) |
| Luna 6 high | 10:18 | 47/47 | PARTIAL | The final step omits both the deprotonation of Lys238 and the curved arrow for its attack on PLP C4′. | — | 94,795 | — | [<img src="figures/orf30_gpt-6-luna_high.png" width="180" alt="Orf30: Luna 6 high">](figures/orf30_gpt-6-luna_high.png) |

### 4-Oxalocrotonate tautomerase

doi:10.1016/j.bioorg.2007.08.003. Reference: Scheme 2.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 8:10 | 48/48 | PASS | — | 1,103,664 | — | $0.60 | [<img src="figures/fourot_sonnet_high.png" width="180" alt="4-Oxalocrotonate tautomerase: Sonnet 5.5 high">](figures/fourot_sonnet_high.png) |
| Haiku 5.5 high | 4:45 | 47/47 | PARTIAL | The intermediate has Z geometry at C2=C3, whereas Scheme 2 shows E. | 1,794,607 | — | $0.18 | [<img src="figures/fourot_haiku_high.png" width="180" alt="4-Oxalocrotonate tautomerase: Haiku 5.5 high">](figures/fourot_haiku_high.png) |
| Sol 6.2 high | 4:50 | 48/48 | PASS | — | — | 43,174 | — | [<img src="figures/fourot_gpt-6.2-sol_high.png" width="180" alt="4-Oxalocrotonate tautomerase: Sol 6.2 high">](figures/fourot_gpt-6.2-sol_high.png) |
| Luna 6 high | 4:20 | 43/43 | PARTIAL | The intermediate has Z geometry at C2=C3, whereas Scheme 2 shows E. | — | 54,289 | — | [<img src="figures/fourot_gpt-6-luna_high.png" width="180" alt="4-Oxalocrotonate tautomerase: Luna 6 high">](figures/fourot_gpt-6-luna_high.png) |

### Haloalcohol dehalogenase HheC

doi:10.1021/ct8000443. Reference: Scheme 2.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 3:00 | 44/44 | PASS | — | 1,010,145 | — | $0.51 | [<img src="figures/hhec_sonnet_high.png" width="180" alt="Haloalcohol dehalogenase HheC: Sonnet 5.5 high">](figures/hhec_sonnet_high.png) |
| Haiku 5.5 high | 5:35 | 48/48 | PASS | — | 2,347,545 | — | $0.17 | [<img src="figures/hhec_haiku_high.png" width="180" alt="Haloalcohol dehalogenase HheC: Haiku 5.5 high">](figures/hhec_haiku_high.png) |
| Sol 6.2 high | 4:56 | 44/44 | PASS | — | — | 52,886 | — | [<img src="figures/hhec_gpt-6.2-sol_high.png" width="180" alt="Haloalcohol dehalogenase HheC: Sol 6.2 high">](figures/hhec_gpt-6.2-sol_high.png) |
| Luna 6 high | 3:37 | 43/43 | PARTIAL | The proton transfer from Tyr145 to Arg149 in Scheme 2 is missing. | — | 53,319 | — | [<img src="figures/hhec_gpt-6-luna_high.png" width="180" alt="Haloalcohol dehalogenase HheC: Luna 6 high">](figures/hhec_gpt-6-luna_high.png) |

### SET7/9

doi:10.1002/jcc.21458. Reference: Scheme 1 and main text.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 1:32 | 44/44 | PASS | — | 557,218 | — | $0.32 | [<img src="figures/set79_sonnet_high.png" width="180" alt="SET7/9: Sonnet 5.5 high">](figures/set79_sonnet_high.png) |
| Haiku 5.5 high | 1:36 | 41/41 | PASS | — | 982,761 | — | $0.03 | [<img src="figures/set79_haiku_high.png" width="180" alt="SET7/9: Haiku 5.5 high">](figures/set79_haiku_high.png) |
| Sol 6.2 high | 3:25 | 41/41 | PASS | — | — | 54,518 | — | [<img src="figures/set79_gpt-6.2-sol_high.png" width="180" alt="SET7/9: Sol 6.2 high">](figures/set79_gpt-6.2-sol_high.png) |
| Luna 6 high | 2:10 | 40/40 | PASS | — | — | 37,042 | — | [<img src="figures/set79_gpt-6-luna_high.png" width="180" alt="SET7/9: Luna 6 high">](figures/set79_gpt-6-luna_high.png) |

### Chorismate mutase

doi:10.1039/b313759g. Reference: Figure 1.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 3:17 | 46/46 | PASS | — | 1,164,461 | — | $0.61 | [<img src="figures/cm_sonnet_high.png" width="180" alt="Chorismate mutase: Sonnet 5.5 high">](figures/cm_sonnet_high.png) |
| Haiku 5.5 high | 6:17 | 46/46 | PASS | — | 3,414,349 | — | $0.29 | [<img src="figures/cm_haiku_high.png" width="180" alt="Chorismate mutase: Haiku 5.5 high">](figures/cm_haiku_high.png) |
| Sol 6.2 high | 2:16 | 41/41 | PASS | — | — | 75,111 | — | [<img src="figures/cm_gpt-6.2-sol_high.png" width="180" alt="Chorismate mutase: Sol 6.2 high">](figures/cm_gpt-6.2-sol_high.png) |
| Luna 6 high | 8:19 | 41/41 | PASS | — | — | 104,589 | — | [<img src="figures/cm_gpt-6-luna_high.png" width="180" alt="Chorismate mutase: Luna 6 high">](figures/cm_gpt-6-luna_high.png) |

### Chorismate mutase with its transition state

doi:10.1039/b313759g. Reference: Figure 1 (with transition state).

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 6:05 | 49/49 | PARTIAL | The short hashed C10–O3 bond and two curved arrows crossing a hydrogen bond make electron flow harder to follow in the reactant panel. | 1,737,472 | — | $0.88 | [<img src="figures/cmts_sonnet_high.png" width="180" alt="Chorismate mutase with its transition state: Sonnet 5.5 high">](figures/cmts_sonnet_high.png) |
| Haiku 5.5 high | 5:30 | 45/45 | PASS | — | 2,591,732 | — | $0.23 | [<img src="figures/cmts_haiku_high.png" width="180" alt="Chorismate mutase with its transition state: Haiku 5.5 high">](figures/cmts_haiku_high.png) |
| Sol 6.2 high | 2:22 | 44/44 | PASS | — | — | 107,385 | — | [<img src="figures/cmts_gpt-6.2-sol_high.png" width="180" alt="Chorismate mutase with its transition state: Sol 6.2 high">](figures/cmts_gpt-6.2-sol_high.png) |
| Luna 6 high | 6:54 | 40/40 | PARTIAL | The figure omits the stereochemistry of the substrate and product. | — | 72,449 | — | [<img src="figures/cmts_gpt-6-luna_high.png" width="180" alt="Chorismate mutase with its transition state: Luna 6 high">](figures/cmts_gpt-6-luna_high.png) |

### Chymotrypsin

Textbook mechanism (no reference paper).

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 4:05 | 44/44 | PASS | — | 395,112 | — | $0.44 | [<img src="figures/chymo_sonnet_high.png" width="180" alt="Chymotrypsin: Sonnet 5.5 high">](figures/chymo_sonnet_high.png) |
| Haiku 5.5 high | 9:31 | 44/44 | PASS | — | 833,739 | — | $0.05 | [<img src="figures/chymo_haiku_high.png" width="180" alt="Chymotrypsin: Haiku 5.5 high">](figures/chymo_haiku_high.png) |
| Sol 6.2 high | 3:48 | 44/44 | PASS | — | — | 57,537 | — | [<img src="figures/chymo_gpt-6.2-sol_high.png" width="180" alt="Chymotrypsin: Sol 6.2 high">](figures/chymo_gpt-6.2-sol_high.png) |
| Luna 6 high | 12:44 | 44/44 | PARTIAL | The figure reverses the roles of the two His57 ring nitrogens in proton transfer and hydrogen bonding to Asp102. | — | 77,562 | — | [<img src="figures/chymo_gpt-6-luna_high.png" width="180" alt="Chymotrypsin: Luna 6 high">](figures/chymo_gpt-6-luna_high.png) |

### Aldol condensation

Textbook mechanism (no reference paper).

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 1:52 | 39/39 | PASS | — | 374,164 | — | $0.30 | [<img src="figures/aldol_sonnet_high.png" width="180" alt="Aldol condensation: Sonnet 5.5 high">](figures/aldol_sonnet_high.png) |
| Haiku 5.5 high | 3:17 | 39/39 | PASS | — | 732,748 | — | $0.04 | [<img src="figures/aldol_haiku_high.png" width="180" alt="Aldol condensation: Haiku 5.5 high">](figures/aldol_haiku_high.png) |
| Sol 6.2 high | 2:12 | 39/39 | PASS | — | — | 40,722 | — | [<img src="figures/aldol_gpt-6.2-sol_high.png" width="180" alt="Aldol condensation: Sol 6.2 high">](figures/aldol_gpt-6.2-sol_high.png) |
| Luna 6 high | 4:40 | 39/39 | PASS | — | — | 44,812 | — | [<img src="figures/aldol_gpt-6-luna_high.png" width="180" alt="Aldol condensation: Luna 6 high">](figures/aldol_gpt-6-luna_high.png) |

### Radical addition of HBr to propene

Textbook mechanism (no reference paper).

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 1:39 | 35/35 | PASS | — | 434,851 | — | $0.28 | [<img src="figures/radical_sonnet_high.png" width="180" alt="Radical addition of HBr to propene: Sonnet 5.5 high">](figures/radical_sonnet_high.png) |
| Haiku 5.5 high | 4:05 | 35/35 | PARTIAL | Initiation omits the second RO• and the ROH formed during hydrogen abstraction. | 1,299,818 | — | $0.05 | [<img src="figures/radical_haiku_high.png" width="180" alt="Radical addition of HBr to propene: Haiku 5.5 high">](figures/radical_haiku_high.png) |
| Sol 6.2 high | 2:27 | 32/32 | PASS | — | — | 34,573 | — | [<img src="figures/radical_gpt-6.2-sol_high.png" width="180" alt="Radical addition of HBr to propene: Sol 6.2 high">](figures/radical_gpt-6.2-sol_high.png) |
| Luna 6 high | 3:13 | 31/31 | PASS | — | — | 34,929 | — | [<img src="figures/radical_gpt-6-luna_high.png" width="180" alt="Radical addition of HBr to propene: Luna 6 high">](figures/radical_gpt-6-luna_high.png) |

### Carbonic anhydrase II

Textbook mechanism (no reference paper).

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 2:10 | 44/44 | PASS | — | 439,491 | — | $0.34 | [<img src="figures/metal_sonnet_high.png" width="180" alt="Carbonic anhydrase II: Sonnet 5.5 high">](figures/metal_sonnet_high.png) |
| Haiku 5.5 high | 3:17 | 43/43 | PARTIAL | The first panel combines CO₂ addition with a direct proton transfer absent from the reference mechanism. | 579,008 | — | $0.04 | [<img src="figures/metal_haiku_high.png" width="180" alt="Carbonic anhydrase II: Haiku 5.5 high">](figures/metal_haiku_high.png) |
| Sol 6.2 high | 2:39 | 44/44 | PASS | — | — | 85,632 | — | [<img src="figures/metal_gpt-6.2-sol_high.png" width="180" alt="Carbonic anhydrase II: Sol 6.2 high">](figures/metal_gpt-6.2-sol_high.png) |
| Luna 6 high | 5:41 | 48/48 | PASS | — | — | 59,338 | — | [<img src="figures/metal_gpt-6-luna_high.png" width="180" alt="Carbonic anhydrase II: Luna 6 high">](figures/metal_gpt-6-luna_high.png) |

### Radical polymerization of styrene

Textbook mechanism (no reference paper). The judge also checked that polystyrene is drawn as a bracketed repeat unit with subscript *n*.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 2:24 | 35/35 | PASS | — | 651,611 | — | $0.39 | [<img src="figures/styrene_sonnet_high.png" width="180" alt="Radical polymerization of styrene: Sonnet 5.5 high">](figures/styrene_sonnet_high.png) |
| Haiku 5.5 high | 4:58 | 33/33 | PARTIAL | The polystyrene repeat unit lacks brackets and the subscript *n*. | 857,624 | — | $0.06 | [<img src="figures/styrene_haiku_high.png" width="180" alt="Radical polymerization of styrene: Haiku 5.5 high">](figures/styrene_haiku_high.png) |
| Sol 6.2 high | 2:41 | 36/36 | PASS | — | — | 77,690 | — | [<img src="figures/styrene_gpt-6.2-sol_high.png" width="180" alt="Radical polymerization of styrene: Sol 6.2 high">](figures/styrene_gpt-6.2-sol_high.png) |
| Luna 6 high | 3:52 | 35/35 | PARTIAL | The termination product lacks the bond joining the two chains. | — | 45,225 | — | [<img src="figures/styrene_gpt-6-luna_high.png" width="180" alt="Radical polymerization of styrene: Luna 6 high">](figures/styrene_gpt-6-luna_high.png) |
