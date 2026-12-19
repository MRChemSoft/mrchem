# Serenity test data: H2O

Five Serenity systems for the `gto_serenity` unit test (`tests/gto_utils/gto_serenity.cpp`); `h2o_rhf` and
`h2o_uhf` are also used by the integration tests `tests/h2o_gto_serenity_rhf_hf` and `tests/h2o_gto_serenity_uhf_hf`:

| System     | Molecule                | SCF | Basis functions              |
|------------|-------------------------|-----|------------------------------|
| `h2o_rhf`  | H2O                     | RHF | spherical (43 AOs)           |
| `h2o_uhf`  | H2O+ (charge 1, spin 1) | UHF | spherical (43 AOs)           |
| `h2o_cart` | H2O                     | RHF | Cartesian (48 AOs)           |
| `h2o_qzvp` | H2O                     | RHF | spherical (117 AOs), up to g |
| `h2o_5z`   | H2O                     | RHF | spherical (201 AOs), up to h |

Basis: def2-TZVP for the first three, def2-QZVP and cc-pV5Z for the last two.

Generated with Serenity 1.6.3 (commit 93b7a52) from the inputs `h2o_*.input` and the geometry `h2o.xyz`
(H2O rotated and shifted so that no atom lies on a coordinate axis and the molecular plane is not a
coordinate plane):

    serenity h2o_rhf.input   # likewise h2o_uhf, h2o_cart, h2o_qzvp, h2o_5z

Settings in the inputs: `densFitJ none` (exact Coulomb instead of Serenity's RI-J default, so that the
orbitals are stationary for exact HF) and SCF thresholds `energyThreshold 1e-9`, `rmsdThreshold 1e-9`.

Each system writes its files into `./<name>/`; kept here: `<name>.settings`, `<name>.xyz`,
`<name>.orbs.*.h5`, `<name>.energies.*` and, for `h2o_rhf` and `h2o_uhf`, `<name>.dmat.*.h5` (used by the
unit test only).
`<name>.FockMatrix.*.h5` is not needed and was dropped.

Hand edits:
- `BASISLIBPATH` in the `.settings` files replaced by the placeholder `<serenity>/data/basis/`
  (it was an absolute local path). The reader finds the basis file next to the `.settings` file first.
- `DEF2-TZVP`, `DEF2-QZVP`, `CC-PV5Z`: Serenity's `data/basis/` files (Turbomole format; Serenity is LGPL),
  trimmed to the header comments and the H and O blocks.
