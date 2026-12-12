"""Test how labels read backwards: octet_draw.octet_units against Octet Draw's own units (labels.ts, run in Node), and
which labels Octet garbles read to the left (octet_draw.reversed_badly), so that they are written beside their atom.

Usage: python tests/test_labels.py
"""
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'skills' / 'reaction-draw' / 'scripts' / 'octet'))
from octet_draw import label_readings, octet_units, reversed_badly  # noqa: E402

# label, the units Octet Draw's labels.ts reads it as
UNITS = [
    ('peptide', 'p|e|p|t|i|d|e'),
    ('Peptide', 'P|eptide'),
    ('polystyryl chain', 'p|o|l|y|s|t|y|r|y|l| |c|h|a|i|n'),
    ('R′', 'R|′'),
    ('R″', 'R|″'),
    ("R'", "R'"),
    ('R1', 'R1'),
    ('P1', 'P1'),
    ('P1′', 'P1|′'),
    ("P1'", "P1|'"),
    ('Ado', 'Ado'),
    ('Ph', 'Ph'),
    ('Ac', 'Ac'),
    ('Pep', 'Pep'),
    ('ADPR', 'ADPR'),
    ('Ser195', 'Ser195'),
    ('His57', 'His57'),
    ('Ser', 'Ser'),
    ('OPP', 'O|P|P'),
    ('OP', 'O|P'),
    ('OPPP', 'O|P|P|P'),
    ('CN', 'C|N'),
    ('CO2', 'C|O2'),
    ('SCoA', 'S|Co|A'),
    ('CoA', 'Co|A'),
    ('SACP', 'S|ACP'),
    ('ACP', 'ACP'),
    ('SAM', 'SAM'),
    ('OAc', 'O|Ac'),
    ('NHAc', 'N|H|Ac'),
    ('NHBoc', 'N|H|Boc'),
    ('OTBS', 'O|TBS'),
    ('Enz', 'Enz'),
    ('Enzyme', 'Enzyme'),
    ('Protein', 'Pr|otein'),
    ('Base', 'Base'),
    ('B', 'B'),
    ('Nu', 'Nu'),
    ('Nuc', 'Nuc'),
    ('Substrate', 'S|ubstrate'),
    ('Cofactor', 'Co|factor'),
    ('Lys4', 'Lys4'),
    ('Cys25', 'Cys25'),
    ('Asp102', 'Asp102'),
    ('Glu170', 'Glu170'),
    ('H3', 'H3'),
    ('Me', 'Me'),
    ('Et', 'Et'),
    ('Ar', 'Ar'),
    ('X', 'X'),
    ('PLP', 'PLP'),
    ('PMP', 'PMP'),
    ('FAD', 'FAD'),
    ('NAD', 'NAD'),
    ('NADH', 'N|ADH'),
    ('DNA', 'DNA'),
    ('RNA', 'RNA'),
    ('tRNA', 't|RNA'),
    ('chain', 'c|h|a|i|n'),
    ('polymer', 'p|o|l|y|m|e|r'),
    ('Polymer', 'Po|lymer'),
    ('Pn', 'Pn'),
    ('Rib', 'Rib'),
    ('ribose', 'r|i|b|o|s|e'),
    ('Ura', 'Ura'),
    ('Cyt', 'Cyt'),
    ('Gua', 'Gua'),
    ('Ade', 'Ade'),
    ('Thy', 'Thy'),
    ('Im', 'Im'),
    ('Im-His', 'Im|-|His'),
    ('E', 'E'),
    ('E-Lys', 'E|-|Lys'),
    ('Lys-NH2', 'Lys|-|N|H2'),
    ('Pi', 'Pi'),
    ('PPi', 'P|Pi'),
    ('OPO3', 'O|P|O3'),
    ('dAdo', 'd|Ado'),
    ('5′-dAdo', '5|′|-|d|Ado'),
    ('Ad', 'Ad'),
    ('H4B', 'H4|B'),
    ('FeS', 'Fe|S'),
    ('Cob', 'Cob'),
    ('Cbl', 'Cbl'),
    ('Protein-S', 'Pr|otein|-|S'),
]
GARBLED = {'peptide', 'Peptide', 'polystyryl chain', 'R\u2032', 'R\u2033', 'P1\u2032', "P1'", 'SCoA', 'CoA', 'Protein',
           'Substrate', 'Cofactor', 'NADH', 'tRNA', 'chain', 'polymer', 'Polymer', 'ribose', 'Im-His', 'E-Lys', 'Lys-NH2',
           'PPi', 'dAdo', '5\u2032-dAdo', 'Protein-S'}


def main():
    for label, units in UNITS:
        got = '|'.join(octet_units(label))
        assert got == units, '%s: units %s, Octet reads %s' % (label, got, units)
    garbled = {label for label, _ in UNITS if reversed_badly(label)}
    assert garbled == GARBLED, 'garbled %s, expected %s' % (sorted(garbled ^ GARBLED), sorted(GARBLED))
    assert label_readings('SCoA') == {'SCoA', 'CoAS'} and label_readings('CO2') == {'CO2', 'O2C'}
    assert label_readings('R\u2032') == {'R\u2032'} and label_readings('Ser195') == {'Ser195'}
    print('labels: %d units as Octet reads them, %d garbled read to the left' % (len(UNITS), len(garbled)))


if __name__ == '__main__':
    main()
