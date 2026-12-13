# Benchmark

[English](README.md) | [日本語](README.ja.md)

Four models were tested at high effort on 12 reaction-mechanism problems (48 runs): two Claude models (Sonnet 5.5 and Haiku 5.5) in Claude Code, and two GPT models (Sol 6.2 and Luna 6) in Codex CLI. All 48 runs passed the automated drawing checks, and independent judging found **37 runs passed (PASS), 8 had concerns (PARTIAL), and 3 failed (FAIL)**.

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
| Sonnet 5.5 high | 12 | 9 | 3 | 0 | 2:22 | 488,282 | — | $0.37 |
| Haiku 5.5 high | 12 | 9 | 2 | 1 | 5:10 | 815,826 | — | $0.07 |
| Sol 6.2 high | 12 | 12 | 0 | 0 | 2:43 | — | 50,193 | — |
| Luna 6 high | 12 | 7 | 3 | 2 | 3:19 | — | 62,279 | — |

## Figures by problem

Times reflect elapsed wall-clock time, and `Checks` is the automated check score of the final drawing. Click any preview to open the 150 dpi image.

### BezA

doi:10.1002/anie.202111217. Reference: Figure 4.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 0:52 | 46/46 | PASS | — | 389,222 | — | $0.25 | [<img src="figures/beza_sonnet_high.png" width="180" alt="BezA: Sonnet 5.5 high">](figures/beza_sonnet_high.png) |
| Haiku 5.5 high | 0:46 | 49/49 | PASS | — | 353,991 | — | $0.01 | [<img src="figures/beza_haiku_high.png" width="180" alt="BezA: Haiku 5.5 high">](figures/beza_haiku_high.png) |
| Sol 6.2 high | 1:47 | 46/46 | PASS | — | — | 31,912 | — | [<img src="figures/beza_gpt-6.2-sol_high.png" width="180" alt="BezA: Sol 6.2 high">](figures/beza_gpt-6.2-sol_high.png) |
| Luna 6 high | 1:28 | 49/49 | PASS | — | — | 22,740 | — | [<img src="figures/beza_gpt-6-luna_high.png" width="180" alt="BezA: Luna 6 high">](figures/beza_gpt-6-luna_high.png) |

### Orf30

doi:10.1021/jacs.6c13085. Reference: Figure S14 and main text.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 5:59 | 47/47 | PARTIAL | The final step omits the curved arrow for Lys238 attack on PLP C4′ and the deprotonation required for that attack. | 1,533,086 | — | $0.94 | [<img src="figures/orf30_sonnet_high.png" width="180" alt="Orf30: Sonnet 5.5 high">](figures/orf30_sonnet_high.png) |
| Haiku 5.5 high | 8:04 | 47/47 | PARTIAL | The figure omits the nucleophilic attack arrow for cofactor regeneration and differs from the source in the protonation state of Lys238 after ring closure. | 1,510,316 | — | $0.14 | [<img src="figures/orf30_haiku_high.png" width="180" alt="Orf30: Haiku 5.5 high">](figures/orf30_haiku_high.png) |
| Sol 6.2 high | 10:07 | 47/47 | PASS | — | — | 90,918 | — | [<img src="figures/orf30_gpt-6.2-sol_high.png" width="180" alt="Orf30: Sol 6.2 high">](figures/orf30_gpt-6.2-sol_high.png) |
| Luna 6 high | 5:40 | 47/47 | FAIL | The figure reproduces cyclization and MTA departure, but it omits external aldimine formation and fails to conserve charge during product release. | — | 75,410 | — | [<img src="figures/orf30_gpt-6-luna_high.png" width="180" alt="Orf30: Luna 6 high">](figures/orf30_gpt-6-luna_high.png) |

### 4-Oxalocrotonate tautomerase

doi:10.1016/j.bioorg.2007.08.003. Reference: Scheme 2.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 2:24 | 47/47 | PARTIAL | Both proton-transfer steps are clear, but the dienolate intermediate is drawn with a Z C2=C3 bond where Scheme 2 shows E. | 543,984 | — | $0.37 | [<img src="figures/fourot_sonnet_high.png" width="180" alt="4-Oxalocrotonate tautomerase: Sonnet 5.5 high">](figures/fourot_sonnet_high.png) |
| Haiku 5.5 high | 5:22 | 48/48 | PARTIAL | Both reaction steps are readable, but the intermediate’s C2=C3 geometry and the mapping of the proton transferred from C3 to C5 differ from the paper. | 1,169,890 | — | $0.15 | [<img src="figures/fourot_haiku_high.png" width="180" alt="4-Oxalocrotonate tautomerase: Haiku 5.5 high">](figures/fourot_haiku_high.png) |
| Sol 6.2 high | 7:17 | 48/48 | PASS | — | — | 47,588 | — | [<img src="figures/fourot_gpt-6.2-sol_high.png" width="180" alt="4-Oxalocrotonate tautomerase: Sol 6.2 high">](figures/fourot_gpt-6.2-sol_high.png) |
| Luna 6 high | 3:19 | 47/47 | PARTIAL | The mechanism shows Pro-1 transferring a proton from C3 to C5, but the central intermediate has a different C2=C3 geometry from the reference. | — | 104,009 | — | [<img src="figures/fourot_gpt-6-luna_high.png" width="180" alt="4-Oxalocrotonate tautomerase: Luna 6 high">](figures/fourot_gpt-6-luna_high.png) |

### Haloalcohol dehalogenase HheC

doi:10.1021/ct8000443. Reference: Scheme 2.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 2:49 | 44/44 | PASS | — | 537,684 | — | $0.43 | [<img src="figures/hhec_sonnet_high.png" width="180" alt="Haloalcohol dehalogenase HheC: Sonnet 5.5 high">](figures/hhec_sonnet_high.png) |
| Haiku 5.5 high | 5:57 | 44/44 | PASS | — | 1,385,135 | — | $0.14 | [<img src="figures/hhec_haiku_high.png" width="180" alt="Haloalcohol dehalogenase HheC: Haiku 5.5 high">](figures/hhec_haiku_high.png) |
| Sol 6.2 high | 4:58 | 44/44 | PASS | — | — | 55,227 | — | [<img src="figures/hhec_gpt-6.2-sol_high.png" width="180" alt="Haloalcohol dehalogenase HheC: Sol 6.2 high">](figures/hhec_gpt-6.2-sol_high.png) |
| Luna 6 high | 3:19 | 44/44 | PASS | — | — | 59,359 | — | [<img src="figures/hhec_gpt-6-luna_high.png" width="180" alt="Haloalcohol dehalogenase HheC: Luna 6 high">](figures/hhec_gpt-6-luna_high.png) |

### SET7/9

doi:10.1002/jcc.21458. Reference: Scheme 1 and main text.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 1:20 | 44/44 | PASS | — | 565,059 | — | $0.30 | [<img src="figures/set79_sonnet_high.png" width="180" alt="SET7/9: Sonnet 5.5 high">](figures/set79_sonnet_high.png) |
| Haiku 5.5 high | 1:41 | 41/41 | PASS | — | 679,706 | — | $0.02 | [<img src="figures/set79_haiku_high.png" width="180" alt="SET7/9: Haiku 5.5 high">](figures/set79_haiku_high.png) |
| Sol 6.2 high | 2:54 | 43/43 | PASS | — | — | 58,370 | — | [<img src="figures/set79_gpt-6.2-sol_high.png" width="180" alt="SET7/9: Sol 6.2 high">](figures/set79_gpt-6.2-sol_high.png) |
| Luna 6 high | 1:54 | 42/42 | PASS | — | — | 37,160 | — | [<img src="figures/set79_gpt-6-luna_high.png" width="180" alt="SET7/9: Luna 6 high">](figures/set79_gpt-6-luna_high.png) |

### Chorismate mutase

doi:10.1039/b313759g. Reference: Figure 1.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 2:38 | 46/46 | PASS | — | 801,349 | — | $0.44 | [<img src="figures/cm_sonnet_high.png" width="180" alt="Chorismate mutase: Sonnet 5.5 high">](figures/cm_sonnet_high.png) |
| Haiku 5.5 high | 5:27 | 41/41 | PASS | — | 2,202,551 | — | $0.18 | [<img src="figures/cm_haiku_high.png" width="180" alt="Chorismate mutase: Haiku 5.5 high">](figures/cm_haiku_high.png) |
| Sol 6.2 high | 1:59 | 41/41 | PASS | — | — | 43,823 | — | [<img src="figures/cm_gpt-6.2-sol_high.png" width="180" alt="Chorismate mutase: Sol 6.2 high">](figures/cm_gpt-6.2-sol_high.png) |
| Luna 6 high | 8:40 | 41/41 | PASS | — | — | 86,746 | — | [<img src="figures/cm_gpt-6-luna_high.png" width="180" alt="Chorismate mutase: Luna 6 high">](figures/cm_gpt-6-luna_high.png) |

### Chorismate mutase with its transition state

doi:10.1039/b313759g. Reference: Figure 1 (with transition state).

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 3:30 | 49/49 | PASS | — | 1,101,996 | — | $0.62 | [<img src="figures/cmts_sonnet_high.png" width="180" alt="Chorismate mutase with its transition state: Sonnet 5.5 high">](figures/cmts_sonnet_high.png) |
| Haiku 5.5 high | 8:14 | 44/44 | PASS | — | 1,890,321 | — | $0.27 | [<img src="figures/cmts_haiku_high.png" width="180" alt="Chorismate mutase with its transition state: Haiku 5.5 high">](figures/cmts_haiku_high.png) |
| Sol 6.2 high | 3:25 | 44/44 | PASS | — | — | 59,783 | — | [<img src="figures/cmts_gpt-6.2-sol_high.png" width="180" alt="Chorismate mutase with its transition state: Sol 6.2 high">](figures/cmts_gpt-6.2-sol_high.png) |
| Luna 6 high | 4:32 | 39/39 | FAIL | The figure cannot represent the paper’s mechanism because all three panels omit the ring hydroxyl group and misplace the ring carboxylate. | — | 96,115 | — | [<img src="figures/cmts_gpt-6-luna_high.png" width="180" alt="Chorismate mutase with its transition state: Luna 6 high">](figures/cmts_gpt-6-luna_high.png) |

### Chymotrypsin

Textbook mechanism (no reference paper).

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 6:16 | 44/44 | PASS | — | 366,479 | — | $0.48 | [<img src="figures/chymo_sonnet_high.png" width="180" alt="Chymotrypsin: Sonnet 5.5 high">](figures/chymo_sonnet_high.png) |
| Haiku 5.5 high | 8:11 | 44/44 | PASS | — | 630,646 | — | $0.06 | [<img src="figures/chymo_haiku_high.png" width="180" alt="Chymotrypsin: Haiku 5.5 high">](figures/chymo_haiku_high.png) |
| Sol 6.2 high | 3:50 | 44/44 | PASS | — | — | 52,798 | — | [<img src="figures/chymo_gpt-6.2-sol_high.png" width="180" alt="Chymotrypsin: Sol 6.2 high">](figures/chymo_gpt-6.2-sol_high.png) |
| Luna 6 high | 4:00 | 44/44 | PASS | — | — | 58,544 | — | [<img src="figures/chymo_gpt-6-luna_high.png" width="180" alt="Chymotrypsin: Luna 6 high">](figures/chymo_gpt-6-luna_high.png) |

### Aldol condensation

Textbook mechanism (no reference paper).

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 2:19 | 39/39 | PASS | — | 438,879 | — | $0.35 | [<img src="figures/aldol_sonnet_high.png" width="180" alt="Aldol condensation: Sonnet 5.5 high">](figures/aldol_sonnet_high.png) |
| Haiku 5.5 high | 4:06 | 39/39 | PASS | — | 748,346 | — | $0.05 | [<img src="figures/aldol_haiku_high.png" width="180" alt="Aldol condensation: Haiku 5.5 high">](figures/aldol_haiku_high.png) |
| Sol 6.2 high | 1:37 | 39/39 | PASS | — | — | 38,923 | — | [<img src="figures/aldol_gpt-6.2-sol_high.png" width="180" alt="Aldol condensation: Sol 6.2 high">](figures/aldol_gpt-6.2-sol_high.png) |
| Luna 6 high | 3:15 | 40/40 | PASS | — | — | 44,287 | — | [<img src="figures/aldol_gpt-6-luna_high.png" width="180" alt="Aldol condensation: Luna 6 high">](figures/aldol_gpt-6-luna_high.png) |

### Radical addition of HBr to propene

Textbook mechanism (no reference paper).

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 1:55 | 35/35 | PARTIAL | In initiation step 2, the fishhook ends in a wide gap, making the forming O–H bond difficult to identify from the figure. | 369,486 | — | $0.30 | [<img src="figures/radical_sonnet_high.png" width="180" alt="Radical addition of HBr to propene: Sonnet 5.5 high">](figures/radical_sonnet_high.png) |
| Haiku 5.5 high | 2:37 | 31/31 | PASS | — | 541,882 | — | $0.03 | [<img src="figures/radical_haiku_high.png" width="180" alt="Radical addition of HBr to propene: Haiku 5.5 high">](figures/radical_haiku_high.png) |
| Sol 6.2 high | 2:07 | 32/32 | PASS | — | — | 35,951 | — | [<img src="figures/radical_gpt-6.2-sol_high.png" width="180" alt="Radical addition of HBr to propene: Sol 6.2 high">](figures/radical_gpt-6.2-sol_high.png) |
| Luna 6 high | 1:47 | 31/31 | PARTIAL | The chain mechanism is readable, but initiation omits the coefficient 2 for RO• and the byproduct ROH. | — | 69,622 | — | [<img src="figures/radical_gpt-6-luna_high.png" width="180" alt="Radical addition of HBr to propene: Luna 6 high">](figures/radical_gpt-6-luna_high.png) |

### Carbonic anhydrase II

Textbook mechanism (no reference paper).

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 1:46 | 44/44 | PASS | — | 245,177 | — | $0.27 | [<img src="figures/metal_sonnet_high.png" width="180" alt="Carbonic anhydrase II: Sonnet 5.5 high">](figures/metal_sonnet_high.png) |
| Haiku 5.5 high | 4:58 | 43/43 | PASS | — | 883,305 | — | $0.07 | [<img src="figures/metal_haiku_high.png" width="180" alt="Carbonic anhydrase II: Haiku 5.5 high">](figures/metal_haiku_high.png) |
| Sol 6.2 high | 2:21 | 44/44 | PASS | — | — | 69,719 | — | [<img src="figures/metal_gpt-6.2-sol_high.png" width="180" alt="Carbonic anhydrase II: Sol 6.2 high">](figures/metal_gpt-6.2-sol_high.png) |
| Luna 6 high | 4:00 | 48/48 | PARTIAL | The core reaction steps are drawn correctly, but the middle-row label places proton transfer to the buffer one panel too early. | — | 65,199 | — | [<img src="figures/metal_gpt-6-luna_high.png" width="180" alt="Carbonic anhydrase II: Luna 6 high">](figures/metal_gpt-6-luna_high.png) |

### Radical polymerization of styrene

Textbook mechanism (no reference paper). The judge also checked that polystyrene is drawn as a bracketed repeat unit with subscript *n*.

| Model | Time (m:ss) | Checks | Verdict | Reason for PARTIAL / FAIL | Claude tokens (in + out) | Codex tokens (total) | Claude API cost | Figure |
|---|---:|---|---|---|---:|---:|---:|---|
| Sonnet 5.5 high | 2:18 | 35/35 | PASS | — | 370,401 | — | $0.37 | [<img src="figures/styrene_sonnet_high.png" width="180" alt="Radical polymerization of styrene: Sonnet 5.5 high">](figures/styrene_sonnet_high.png) |
| Haiku 5.5 high | 3:54 | 35/35 | FAIL | The figure depicts thermal AIBN decomposition as a two-step reaction through an azo radical intermediate, which differs from the textbook mechanism. | 492,668 | — | $0.04 | [<img src="figures/styrene_haiku_high.png" width="180" alt="Radical polymerization of styrene: Haiku 5.5 high">](figures/styrene_haiku_high.png) |
| Sol 6.2 high | 2:32 | 35/35 | PASS | — | — | 41,784 | — | [<img src="figures/styrene_gpt-6.2-sol_high.png" width="180" alt="Radical polymerization of styrene: Sol 6.2 high">](figures/styrene_gpt-6.2-sol_high.png) |
| Luna 6 high | 3:01 | 35/35 | PASS | — | — | 35,530 | — | [<img src="figures/styrene_gpt-6-luna_high.png" width="180" alt="Radical polymerization of styrene: Luna 6 high">](figures/styrene_gpt-6-luna_high.png) |
