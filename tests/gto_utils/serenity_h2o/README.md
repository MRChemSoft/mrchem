# Serenity test data: H2O, def2-TZVP

Three Serenity systems for the `gto_serenity` unit test (`tests/gto_utils/gto_serenity.cpp`):

| System     | Molecule                | SCF | Basis functions    |
|------------|-------------------------|-----|--------------------|
| `h2o_rhf`  | H2O                     | RHF | spherical (43 AOs) |
| `h2o_uhf`  | H2O+ (charge 1, spin 1) | UHF | spherical (43 AOs) |
| `h2o_cart` | H2O                     | RHF | Cartesian (48 AOs) |

Generated with Serenity 1.6.3 (commit 93b7a52) from the inputs `h2o_*.input` and the geometry `h2o.xyz`
(H2O rotated and shifted so that no atom lies on a coordinate axis and the molecular plane is not a
coordinate plane):

    serenity h2o_rhf.input   # likewise h2o_uhf.input, h2o_cart.input

Settings in the inputs: `densFitJ none` (exact Coulomb instead of Serenity's RI-J default, so that the
orbitals are stationary for exact HF) and SCF thresholds `energyThreshold 1e-9`, `rmsdThreshold 1e-9`.

Each system writes its files into `./<name>/`; kept here: `<name>.settings`, `<name>.xyz`,
`<name>.orbs.*.h5`, `<name>.dmat.*.h5` (used by the unit test only) and `<name>.energies.*`.
`<name>.FockMatrix.*.h5` is not needed and was dropped.

Hand edits:
- `BASISLIBPATH` in the `.settings` files replaced by the placeholder `<serenity>/data/basis/`
  (it was an absolute local path). The reader finds the basis file next to the `.settings` file first.
- `DEF2-TZVP`: Serenity's `data/basis/DEF2-TZVP` (Turbomole format; Serenity is LGPL), trimmed to the
  header comments and the H and O blocks.
