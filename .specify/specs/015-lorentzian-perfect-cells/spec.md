# Feature Specification: Source-complete Lorentzian perfect-cell algorithms

**Work unit**: `dzackgarza/sage-indefinite-port#15`
**Status**: authoritative issue and pinned-source obligations

## User Scenarios & Testing

### User Story 1 - Total and isotropic perfect-domain traversal (Priority: P1)

A Sage/research consumer asks for the Lorentzian perfect-domain complex of an integral
lattice in both source modes. The port returns the owned traversal object with cells,
adjacencies, stabilizers and transporters over the entire source-supported domain.

**Acceptance**: Unchanged frozen cases in `tests/acceptance/test_perfect_domains.sage`
(`test_perfect_domain_orbit_counts_match_polyhedral_common[case]`,
`test_isotropic_mode_counts_match_polyhedral_common[case]`) match their source oracle
counts in both modes; source enumeration order, first-success shell selection and
termination rules are preserved.

### User Story 2 - Exact cell and orbit operations (Priority: P1)

A consumer asks for cell equivalence, ambient generators, integral stabilizers,
transporters and source-supported marked-cell orbit classes through the frozen preamble
interfaces. The port returns exact integral witnesses or exact non-existence decisions.

**Acceptance**: The unchanged acceptance nodes that exercise #15 operations pass,
including `tests/acceptance/test_isometry.sage::test_lorentzian_pairs_are_isometric`,
`tests/acceptance/test_orthogonal_group.sage` discriminant/O(L) cases that consume
Lorentzian group generation, `tests/acceptance/test_vector_orbits.sage` cases routed
through marked-cell/orbit traversal, and
`tests/acceptance/test_isotropic_orbits.sage` line/plane/flag cases. Rank-13/17 null
orbit cases completed by #90 are retained evidence, not proof of all remaining #15
branches.

## Requirements

- Preserve `references/vendor/polyhedral_common@1592b246/src_lorentzian/lorentzian_perfect.h`
  section 12 source branches: `LORENTZ_FindPositiveVectorsKernel`/`LORENTZ_FindPositiveVectors`,
  `LORENTZ_SearchInitialVector`, `GetUpperBound`, `LORENTZ_Kernel_Flipping` (both schemes
  and exits), `LORENTZ_GetOnePerfect`, `LORENTZ_DoFlipping`, `LORENTZ_TestEquivalence`,
  `LORENTZ_ComputeStabilizer`, `LORENTZ_ExtractGeneratorsFromObjList`,
  `LORENTZ_GetOrbitRepresentative_Kernel`, and the GAP/IndefiniteFormsFundamental
  counterparts in `references/vendor/Indefinite.jl@374a5ebb`.
- Keep both `total` and `isotropic` modes and all supported ranks and signatures.
- Use owned lattice, element, morphism and tensor objects; no raw-matrix bypasses,
  bounded heuristic searches, forged stubs or weakened exceptions.
- Keep generic operations at research; the port owns specialized indefinite algorithms.
- Do not modify frozen acceptance fixtures/tests to make a case pass.
- Test authority follows CONTRIBUTING.md: no self-authored committed tests for this
  implementation; verification uses existing accepted nodes and temporary diagnostics.

## Scope Boundary

Allcock edgewalk branches (initial walls, root extensions, corner/cusp transitions,
oriented binary cycles, nonreflective termination/root/chamber certificates) belong to
#31 and are outside this work unit. Historical absorbed edgewalk text in the work
package is evidence only.

## Success Criteria

1. Every source-supported perfect-cell branch has a production route and a verified
   small mathematical witness (existing accepted node or cited independent source case).
2. Frozen representative cases for #15 operations pass without changed assertions; full
   corpus failures outside the selected sample remain recorded defects, not closure proof.
3. Public consumers receive complete integral generators, orbits, stabilizers and
   transporters where the source requires them.
4. Touched production paths keep the no-raw-matrix/no-bounded-heuristic/no-stub
   constraints, verified by diff/grep evidence recorded in the run/issue.
