# Feature Specification: Source-complete Lorentzian perfect-cell algorithms

**Work unit**: `dzackgarza/sage-indefinite-port#15`
**Status**: authoritative issue and pinned-source obligations

## User Scenarios & Testing

### User Story 1 - Total and isotropic perfect-domain traversal (Priority: P1)

A Sage/research consumer asks for the Lorentzian perfect-domain complex of an integral
lattice in both source modes. The port returns the owned traversal object with cells,
adjacencies, stabilizers and transporters over the entire source-supported domain.

**Acceptance**: Unchanged frozen cases in `tests/acceptance/test_perfect_domains.sage`
match their source oracle counts in both modes; source enumeration order, first-success
shell selection and termination rules are preserved.

### User Story 2 - Exact cell and orbit operations (Priority: P1)

A consumer asks for cell equivalence, ambient generators, integral stabilizers,
transporters and source-supported marked-cell orbit classes through the frozen preamble
interfaces. The port returns exact integral witnesses or exact non-existence decisions.

**Acceptance**: The unchanged `tests/acceptance/test_isometry.sage`,
`test_orthogonal_group.sage`, `test_vector_orbits.sage` and `test_isotropic_orbits.sage`
cases that exercise these operations pass, including rank-13/rank-17 null-orbit evidence
and the anisotropic binary dispatch.

## Requirements

- Preserve `references/vendor/polyhedral_common@1592b246` section 12 source branches:
  initial-vector search, upper bound, kernel flipping, one-perfect construction,
  DoFlipping, equivalence, stabilizer, and orbit representatives.
- Keep both `total` and `isotropic` modes and all supported ranks and signatures.
- Use owned lattice, element, morphism and tensor objects; no raw-matrix bypasses,
  bounded heuristic searches, forged stubs or weakened exceptions.
- Keep generic operations at research; the port owns specialized indefinite algorithms.
- Do not modify frozen acceptance fixtures/tests to make a case pass.
- Allcock edgewalk branches belong to #31 and are outside this work unit.

## Success Criteria

1. Every source-supported perfect-cell branch has a production route and a verified
   small mathematical witness.
2. Frozen representative cases pass without changed assertions.
3. Public consumers receive complete integral generators, orbits, stabilizers and
   transporters where the source requires them.
