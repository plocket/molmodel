# Decision: write PDB coordinates with precision 3, degrade only on overflow

Date: 2026-11
Status: decided. Implemented in `writeCoordToStream()` in src/Pdb.cpp.
Verified by the full test suite (37 of 37 tests pass).

## Context

PDB format fixes the coordinate fields to 8 columns (columns 31-38, 39-46,
47-54 of an ATOM or HETATM record). The standard format is %8.3f, that is,
three decimal places.

A refactor of the writePdb code left `writeCoordToStream()` with a default
precision of 2. The writer then changed 28.165 to 28.16 and shifted all
coordinate columns. TestPdb compares an input PDB string with the string
that molmodel writes back. The comparison failed, and TestPdb failed on all
Simbody versions (3.7, 3.8, and 3.9).

## Options considered

1. Always write precision 3. This matches the PDB standard, but a value
   with 4 or more integer digits overflows the 8-column field and shifts
   all later columns of the record. Rejected as the only rule.
2. Degrade the precision for large values only. The writer keeps 3 decimal
   places for normal values, and gives up decimal places only when the
   value does not fit. Chosen.

## Decision

Write coordinates with precision 3 by default. Check the ranges from the
most extreme down, so each value gets the highest precision that still
fits in 8 columns:

| Range                          | Precision | Example    |
|--------------------------------|-----------|------------|
| -999.999 to 9999.999           | 3         | 9999.999   |
| -9999.99 to -1000, 10000 to 99999.99 | 2   | 10000.00   |
| -99999.9 to -10000, 100000 to 999999.9 | 1 | 100000.0   |
| -9999999 to -100000, 1000000 to 9999999 | 0 | 1000000   |
| below -10000000, 100000000 or more | assert | -        |

An earlier version of this fix ordered the range checks from the least
extreme range up, with `else if`. Only the first match then applied, so
values beyond 100000 kept precision 2 and overflowed the field, and the
"too large" assert never ran. The upstream code had the same defect. The
checks now run from the most extreme range down, and the assert check
comes first.

## Consequences

- The TestPdb round-trip comparison passes again.
- Ordinary coordinates keep full PDB standard precision.
- Very large coordinates stay inside the 8-column field. They lose decimal
  places, but they do not shift the columns of the record.
- A coordinate of 10000000 or more (negative or positive) stops the program
  with an assert. No precision can fit such a value in 8 columns.
