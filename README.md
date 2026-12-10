# `reaction-draw` skill v1.1.0

[![License](https://img.shields.io/github/license/t-0hmura/reaction-draw)](LICENSE) [![Release](https://img.shields.io/github/v/release/t-0hmura/reaction-draw)](https://github.com/t-0hmura/reaction-draw/releases/latest)

English | [日本語](README.ja.md)

This **skill** plugin lets **AI agents** draw **chemical structures and reaction mechanisms** with curved arrows. From a description of an organic reaction, a textbook reaction name, a hand-drawn image or a paper, the agent makes the figure as PNG, SVG and CDXML files.

The skill is built on the IUPAC rules for drawing reaction mechanisms and on the chemical drawing app [Octet Draw](https://github.com/SamChemMan/Octet-Draw).

> The internal program optimizes the layout of each mechanism figure, so the agent rarely needs to touch up the drawing, and the tokens spent on drawing stay at a minimum (by [@kokekokko-km](https://github.com/kokekokko-km)).


## Examples

It can handle organic reactions, enzyme mechanisms with residue labels, metal complexes, radicals and transition states. It can also handle polymers (by [@dribrahimsalama](https://github.com/dribrahimsalama)). Prompts like these give figures like the ones below.

> From the PDF of the paper (doi:10.1002/anie.202111217), draw the methyl-transfer mechanism of BezA: SAM methylates C6 of GPP to give the C7 cation, then Glu170 removes the C6 proton.

| ![BezA methyl-transfer mechanism](docs/example/beza_mechanism.png) |
| :--- |

---

> Draw an example mechanism of nucleophilic acyl substitution.

| ![Nucleophilic acyl substitution mechanism](skills/reaction-draw/templates/acyl_substitution.png) |
| :--- |


## Installation

Ask your AI agent to "install the skill from https://github.com/t-0hmura/reaction-draw". You can install it in one of the ways in [this document](docs/install.md) that fits your environment.


## Usage

Ask the agent, for example:

> Draw the reaction mechanism proposed in this paper as a curved-arrow figure with the reaction-draw skill.

The agent draws the figure with the bundled scripts, then checks and corrects it. The output is usually `[figure].cdxml`, `[figure].svg` and `[figure].png`.

To adjust a figure further, describe what to change in words or on the image, as in the example below, and ask for the fix. The agent edits the input file and redraws the figure.

> Add space at the red circle, and lengthen the bond at the blue circle.
> ![The BezA figure with a red circle on the gap between two molecules and a blue circle on the Ado bond](docs/adjusting_before.png)

The agent (Claude Sonnet 5.5) redrew the figure from this image and the prompt above:

| ![The same figure with more space between the two molecules and a longer Ado bond](docs/adjusting_after.png) |
| :--- |

## Benchmarked models

Four models (two Claude and two GPT) were benchmarked on 11 reaction mechanisms at high effort. Sol 6.2 high (~4 min/figure) and Sonnet 5.5 high (~2.5 min/figure) drew most mechanisms correctly. Haiku 5.5 high (~5 min/figure) produced a usable figure for every problem, though often with minor chemistry gaps, while Luna 6 high (~4 min/figure) missed some enzyme mechanisms. See [docs/benchmark](docs/benchmark/README.md) for details.
## Limitations

The figure may be wrong for complex mechanisms or when the paper leaves some atom movements implicit. In that case, describe the mechanism in more detail, or give specific instructions to correct the figure.

## License

The `reaction-draw` skill is distributed under the Apache License 2.0. It bundles prebuilt code of Octet Draw (Apache-2.0). See `LICENSE` and `NOTICE` for details.

## Help

If you have questions, bug reports or feature requests, please post them in [Issues](https://github.com/t-0hmura/reaction-draw/issues).
