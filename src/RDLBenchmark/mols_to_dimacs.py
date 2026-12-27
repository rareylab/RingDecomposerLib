# This file is part of the RingDecomposerLib, licensed
# under BSD New license (see LICENSE in the root directory).
# Copyright (c) 2016
# University of Hamburg, ZBH - Center for Bioinformatics
# Niek Andresen, Florian Flachsenberg, Matthias Rarey
# 
# Please cite:
# 
# Kolodzik, A.; Urbaczek, S.; Rarey, M.
# Unique Ring Families: A Chemically Meaningful Description
# of Molecular Ring Topologies.
# J. Chem. Inf. Model., 2012, 52 (8), pp 2013-2021
# 
# Flachsenberg, F.; Andresen, N.; Rarey, M.
# RingDecomposerLib: An Open-Source Implementation of
# Unique Ring Families and Other Cycle Bases.
# J. Chem. Inf. Model., 2017, 57 (2), pp 122-126

## @file mols_to_dimacs.py
## @brief Convert molecules to .dimacs files for the benchmark, using RDKit.
##
## usage:
##
##     mols_to_dimacs.py -i <input_file> -o <output_directory>
##
## The input is a molecule file (.smi without title line, or .sdf).
## One numbered .dimacs file is written per molecule, such that the
## order by file name is the order in the input file. The number of
## relevant cycles is not calculated on purpose and always set to 0.
## An invalid .dimacs file is written for each molecule that RDKit
## can't read, such that the benchmark reports an error for it.

import argparse
import os
import sys

from rdkit import Chem

# RDL_dimacsGraph_read reads at most 255 characters per line,
# including the leading "c " and the newline
MAX_NAME_BYTES = 252


def open_supplier(filename):
    ext = os.path.splitext(filename)[1].lower()

    if ext == '.smi':
        return Chem.SmilesMolSupplier(filename, delimiter=' \t', smilesColumn=0,
                                      nameColumn=1, titleLine=False, sanitize=True)
    elif ext == '.sdf':
        return Chem.SDMolSupplier(filename, sanitize=True, removeHs=True,
                                  strictParsing=True)

    sys.exit('invalid extension (expected .smi or .sdf): %s' % filename)


def get_name(mol):
    try:
        name = mol.GetProp('_Name') if mol.HasProp('_Name') else ''
    except UnicodeDecodeError as error:
        name = error.object.decode('utf-8', 'replace')
        print('WARNING: name is not valid UTF-8: %s' % name, file=sys.stderr)

    encoded = name.encode('utf-8')
    if len(encoded) > MAX_NAME_BYTES:
        print('WARNING: name truncated: %s' % name, file=sys.stderr)
        name = encoded[:MAX_NAME_BYTES].decode('utf-8', 'ignore')

    return name


def to_dimacs(mol):
    if mol is None:
        return 'c invalid molecule\np invalid\n'

    lines = []
    name = get_name(mol)
    if name:
        lines.append('c %s' % name)
    lines.append('p edge %d %d 0' % (mol.GetNumAtoms(), mol.GetNumBonds()))
    for bond in mol.GetBonds():
        lines.append('e %d %d' % (bond.GetBeginAtomIdx() + 1, bond.GetEndAtomIdx() + 1))

    return '\n'.join(lines) + '\n'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Convert molecules to .dimacs files for the benchmark')
    parser.add_argument('-i', '--input', required=True,
                        help='Input file (.smi or .sdf)')
    parser.add_argument('-o', '--output', required=True,
                        help='Output directory (new or empty)')
    args = parser.parse_args()

    supplier = open_supplier(args.input)

    os.makedirs(args.output, exist_ok=True)
    if os.listdir(args.output):
        sys.exit('output directory is not empty: %s' % args.output)

    for i, mol in enumerate(supplier, 1):
        filename = os.path.join(args.output, '%09d.dimacs' % i)
        with open(filename, 'w', encoding='utf-8', newline='\n') as outfile:
            outfile.write(to_dimacs(mol))
