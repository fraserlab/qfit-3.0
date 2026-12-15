`qFit_occupancy.params` written by `create_restraints_file.py` before and after
the fix, for a poly-ALA model with these residues (altlocs in brackets):
chain A: 1, 2 [A B], 3 [A B], 4; chain B: 1, 2 [A B], 2A [A B] (end of file).

- `before.params`: 2 groups with 1 selection each (nothing sums to one); the
  segment at the end of chain B is missing.
- `after.params`: 2 groups with 2 selections each, one per segment; chain B's
  segment is present and 2 and 2A are separate residues.
