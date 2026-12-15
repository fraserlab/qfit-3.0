#!/usr/bin/env python

import argparse

from qfit.structure import Structure
from qfit.structure.rotamers import ROTAMERS


def parse_args():
    parser = argparse.ArgumentParser(
        description="Process multiconformer file for refinement."
    )
    parser.add_argument("structure", type=str, help="Path to the structure file")
    return parser.parse_args()


def find_occupancy_groups(multiconformer):
    """Finds the segments whose altloc occupancies have to sum to one.

    A segment is a run of consecutive amino-acid residues of one chain that
    have more than one backbone conformer (more than one CA atom) and the same
    set of altlocs. It ends at a single-conformer residue, at a residue that
    is not an amino acid, where the set of altlocs changes, and at the end of
    the chain. Ending it where the altlocs change keeps every residue of a
    segment in every selection of its group; a residue that lacked one of the
    altlocs would otherwise be constrained to sum to less than one.

    Args:
        multiconformer: The multiconformer Structure.

    Returns:
        One (altlocs, residues) tuple per segment, in file order. altlocs is
        the sorted tuple of altloc labels and residues the list of
        (chain, resseq, icode) of the segment.
    """
    groups = []
    for chain in multiconformer:
        altlocs = None
        residues = []
        for residue in chain:
            residue_altlocs = None
            if (
                residue.resn[0] in ROTAMERS
                and len(residue.extract("name", "CA", "==").q) > 1
            ):
                found = sorted({alt.strip() for alt in residue.altloc} - {""})
                if len(found) > 1:
                    residue_altlocs = tuple(found)
            if residue_altlocs != altlocs:
                if residues:
                    groups.append((altlocs, residues))
                altlocs = residue_altlocs
                residues = []
            if residue_altlocs is not None:
                resseq, icode = residue.id
                residues.append((residue.chain[0], resseq, icode))
        if residues:
            groups.append((altlocs, residues))
    return groups


def _quote(value):
    """Returns a value for a Phenix selection, quoted if it is blank."""
    value = str(value)
    return value if value.strip() else f"'{value}'"


def format_occupancy_params(groups):
    """Formats segments as the occupancy constraints of phenix.refine.

    phenix.refine constrains the occupancies of the selections within one
    constrained_group to sum to one, so each segment becomes one group that
    holds one selection per altloc.

    Args:
        groups: The segments, as returned by find_occupancy_groups.

    Returns:
        The text of the parameter file.
    """
    lines = ["refinement {", "  refine {", "    occupancies {"]
    for altlocs, residues in groups:
        # resid is resseq plus insertion code, so 52 and 52A stay distinct.
        residue_selection = " or ".join(
            f"(chain {_quote(chain)} and resid {resseq}{icode})"
            for chain, resseq, icode in residues
        )
        lines.append("      constrained_group {")
        for altloc in altlocs:
            lines.append(
                f"        selection = altid {altloc} and ({residue_selection})"
            )
        lines.append("      }")
    lines += ["    }", "  }", "}"]
    return "\n".join(lines) + "\n"


def create_refine_restraints(multiconformer, fname="qFit_occupancy.params"):
    """Writes the occupancy constraints for refinement of a qFit model.

    The backbone conformers of a segment move together, so each altloc gets
    one occupancy for the whole segment, and the occupancies of the altlocs of
    a segment are constrained to sum to one.

    Args:
        multiconformer: The multiconformer Structure.
        fname: Path of the parameter file to write.
    """
    with open(fname, "w") as f:
        f.write(format_occupancy_params(find_occupancy_groups(multiconformer)))


def main():
    args = parse_args()
    structure = Structure.fromfile(args.structure).reorder()
    create_refine_restraints(structure)


if __name__ == "__main__":
    main()
