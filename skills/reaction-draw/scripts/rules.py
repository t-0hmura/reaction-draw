# SPDX-License-Identifier: Apache-2.0
"""The rules the checks judge and the drawing page aims at, in one table: check_rules.py reads its limits from here,
and octet_draw.py hands the same table to the page (job.rules), so that adapter.ts routes arrows and seats marks by the
lines the checks draw.  Lengths are in pt, in bond lengths (_BONDS) or as fractions of a bond (along, off); angles in
degrees."""

import re

ROW_WIDTH_PT = 504.0       # two-column width (7 in)
MIN_ATOM_PT = 8.0          # floor for automatic reduction of atom labels


def row_limit_pt(style):
    """Widest unscaled row that still reads at column width. Never enlarge small labels."""
    return ROW_WIDTH_PT * max(1., style['font_size_pt'] / MIN_ATOM_PT)


NUMBERED = re.compile(r'''^([A-Z][a-z]?)(\d+)(['"\u2032\u2033]*)$''')    # an atom's own element and its number (O3, N1')

RULES = {
    # circled charges
    'CHARGE_CLEAR_PT': 0.5,          # a circle keeps this much from other ink, arrows and other atoms' text
    'LETTER_CLEAR_PT': 5.0,          # a circle, and a written H, keeps this much from another atom's letters and bonds
    'CIRCLE_OWN_OVERLAP_PT': 0.5,    # a circle may reach this far into its own letter's glyph box
    'CHARGE_OPEN_DEG': 25,           # a charge sits this far or more from the direction of each of its atom's bonds
    # Number ownership is measured from the ink of the atom symbol.
    'NUMBER_OWN_MARGIN_PT': 1.5,
    'NUMBER_LETTER_CLEAR_PT': 3.0,
    # molecules
    'SPECIES_GAP_BONDS': 0.5,        # white kept between two molecules (species_gap)
    # curved arrows
    'ARROW_CLEAR_BOND': 0.035,       # an arrow this close to ink that is not its own start or end reads as touching it
                                     # (arrows_clear; 0.5 pt at the ACS bond length 14.4 pt)
    'ARC_RATIO_MAX': 2.0,            # a curved arrow's length / the distance between its ends (220 degrees)
    'WRAP_RATIO_MAX': 4.5,           # the same for a bond's electrons into a neighbouring bond of the same atom drawn
                                     # round the far end of that bond, tail and head on the two sides of its line (290 degrees)
    'CROSS_DEG': 30,                 # a curved arrow's body may cross the line of a bond or a hydrogen bond at this angle
    'CROSS_END': 0.25,               # or more, through the middle of the line (this fraction of it from either atom),
    'CROSS_TEXT_PT': 2.0,            # with no letter within this of the crossing
    'HEAD_BOND_PT': 1.0,             # a head at an atom stays this clear of that atom's own bonds
    'HEAD_BESIDE_DEG': 45,           # a head at an atom points within this of the middle of its symbol
    'HEAD_AIM_DEG': 90,              # a head that stops HEAD_AIM_REACH_PT or more short of its atom's symbol points
    'HEAD_AIM_REACH_PT': 3.5,        # within HEAD_AIM_DEG of the symbol's middle (a nearer head may arrive from the side)
    'ALONG_DEG': 20.0,               # a curved arrow that runs within this angle of a line that is not its own,
    'ALONG_NEAR': 0.3,               # closer than this many bond lengths to it,
    'ALONG_LEN': 0.3,                # over this many bond lengths of its course,
    'ALONG_BODY': 0.1,               # this many of them on its body before the head, reads as part of that line
    'HOOK_DEV_MAX': 70,              # a bond's electrons onto its own atom reach it within this of the bond's direction
    'HEAD_AT_ATOM': 0.15,            # a head at a bond, carried on, that meets another bond this near (bond lengths) one of
                                     # its own bond's atoms points at that atom, not at the other bond
    'BOND_END_OFF': 0.25,            # an arrow's tail or head at a bond lies within this (fraction of the drawn line)
                                     # of its middle
    'TAIL_MARGIN_PT': 1.5,           # a tail at a bond lies at least this much nearer the ink of its own bond than the ink
                                     # of any other drawn bond: it is not left between two lines
    'MEET_BONDS': 0.15,              # the tips of the two fishhooks of one forming bond end within this of each other
    'SHORT_ARC_BONDS': 1.0,          # a curved arrow whose ends lie less than this many bond lengths apart is a short arc;
    'HEADS_APART_BONDS': 0.25,       # the heads of two short arcs, or of two arcs neither of which starts where the other
                                     # ends (other than the two fishhooks of one forming bond, or two arrows from one
                                     # source), stay this many bond lengths apart, outline to outline
    'BOND_MIDDLE': [0.2, 0.8],       # an end beside this part of a bond (fractions along it) reads as the bond's
    'GAP_BAND': [0.25, 0.75],        # a head into a forming bond's gap ends this far along it ...
    'GAP_BAND_OFF': 0.2,             # ... within this many bond lengths of its line
    # bond lengths
    'STRETCH_MAX': 1.2,              # a bond a short local curved arrow sits on may grow to this many standard lengths
    'STRETCH_CAP': 1.4,              # the longest a crowded bond is grown to (beyond STRETCH_MAX the length checks warn)
}


class Finding(str):
    """A display string with independent decision data. JSON reports keep the original string format."""
    check = None
    panels = ()

    def __new__(cls, text, atoms=None, arrows=None, value=None, kind=None, texts=None, *,
                warning=False, unit='pt', threshold=None, exception=None, hbonds=()):
        x = str.__new__(cls, text)
        x.explicit_atoms, x.explicit_arrows = atoms is not None, arrows is not None
        x.atoms, x.arrows, x.texts = tuple(atoms or ()), tuple(arrows or ()), tuple(texts or ())
        x.value, x.unit, x.threshold = value, unit if value is not None else None, threshold
        x.kind, x.warning, x.exception = kind, warning, exception
        x.hbonds = tuple(tuple(pair) for pair in hbonds)
        return x

    @property
    def identity(self):
        return self.check, self.kind, self.atoms, self.arrows, self.texts, self.panels, self.exception
