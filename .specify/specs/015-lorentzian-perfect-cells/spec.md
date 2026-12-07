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
`tests/acceptance/test_isotropic_orbits.sage` line/plane/flag cases. The vector-orbit
file carries both domains that FR-004 separates:

- **Source-parity null marks** (`LORENTZ_GetOrbitRepresentative_Kernel`,
  `lorentzian_perfect.h:1625-1835`): the E10 square-0 count
  (`test_e10_orbit_counts_match_brandhorst_gonzalez_alonso[0]`), which reaches
  `MarkedCellOrbitAlgorithm(..., 0)` through `isotropic_vector_classes`, and the
  line/plane orbit nodes in `tests/acceptance/test_isotropic_orbits.sage`.
- **Port timelike extension** (nonzero norm inside the closed positive cone):
  E10 squares 2, 4, 6, 8, 10 (`…[2]`, `…[4]`, `…[6]`, `…[8]`, `…[10]`) and the 15
  published representative degrees 2, 4, …, 30
  (`test_published_representatives_are_one_per_orbit[2]` … `[30]`), plus the Enriques
  `U ⊕ E8(-1)` positive even-degree counts
  (`test_primitive_orbit_counts_in_u_plus_e8_match_dutour_sikiric_hulek[2d_…]`).
  These verify orbit **counts and one representative per orbit** under pointed-lattice
  isometry; preserving each form alone is not the assertion.

Spacelike marks (for example Allcock's norm −1 in `I_{2,10}`) are outside the closed positive
cone that the perfect cells cover. `NoLocalMarkTheoremError` reports only that the local
marked-cell theorem does not apply; it is **not** a nonexistence decision for the `O(L)`-orbit
problem. Those classes remain the public fixed-norm orbit responsibility of #18's
recursive/Eichler dispatch (for non-Lorentzian lattices such as K3, the generic recursion).
Rank-13/17 null orbit cases completed by #90 are retained evidence, not proof of all remaining
#15 branches.

## Requirements

- **FR-001.** Preserve `references/vendor/polyhedral_common@1592b246/src_lorentzian/lorentzian_perfect.h`
  section 12 source branches: `LORENTZ_FindPositiveVectorsKernel`/`LORENTZ_FindPositiveVectors`,
  `LORENTZ_SearchInitialVector`, `GetUpperBound`, `LORENTZ_Kernel_Flipping` (both schemes
  and exits), `LORENTZ_GetOnePerfect`, `LORENTZ_DoFlipping`, `LORENTZ_TestEquivalence`,
  `LORENTZ_ComputeStabilizer`, `LORENTZ_ExtractGeneratorsFromObjList`,
  `LORENTZ_GetOrbitRepresentative_Kernel`, and the GAP/IndefiniteFormsFundamental
  counterparts in `references/vendor/Indefinite.jl@374a5ebb`.
- **FR-002.** Keep both `total` and `isotropic` modes and all supported ranks and
  signatures, including the rank-general perfect-cell recursion (no rank cap).
- **FR-003.** Use owned lattice, element, morphism and tensor objects; no raw-matrix
  bypasses, bounded heuristic searches, forged stubs or weakened exceptions.
- **FR-004.** Provide the marked-cell orbit operation in two explicitly separated norm
  domains.
  - *Source parity.* For norm zero, reproduce `LORENTZ_GetOrbitRepresentative_Kernel`:
    marks are the cell's null extreme rays, local orbits are taken under the cell
    automorphism group, marks on a shared facet are identified with their image under the
    side-pairing transporter, and the connected components of that graph are the global
    orbits.
  - *Timelike extension.* For nonzero norm with `sign · norm > 0` (timelike vectors in
    the closed positive cone), the pinned source stops with its "some code needs to be
    written" exception. The port's `MarkedCellOrbitAlgorithm` supplies the additional
    finite local-mark construction: the barycentric subdivision of a cell is invariant
    under its stabilizer, the stabilizer of a maximal flag fixes that flag's face
    barycenters, and one flag per stabilizer orbit covers the cell modulo the stabilizer;
    a point determines its face chain and barycentric coefficients intrinsically, so two
    marks are equivalent exactly when their coefficients agree and a stabilizer element
    carries one chain to the other. Each simplicial cone contains finitely many primitive
    marks of a fixed square because its rays pair nonnegatively, so `q = n` bounds every
    coefficient. Local orbits are combined across facets by the same side-pairing
    transport and connected-component argument as the null case.
  - *Evidence obligations.* For every returned class, the representative is primitive of
    the requested square; returned representatives are pairwise inequivalent; and every
    primitive vector of that square in the covered cone lies in some returned class.
    These are checked against the unchanged published counts and representative sets in
    `tests/acceptance/test_vector_orbits.sage`; see US2 for the exact source-parity and
    timelike selectors.
  - *Spacelike route.* For `sign · norm < 0`, the marked-cell engine raises
    `NoLocalMarkTheoremError`, which records only that the closed-positive-cone cell cover
    does not contain spacelike vectors. The public `primitive_marking_classes` dispatch
    routes those marks to #18's recursion (the generic primitive-embedding/genus route,
    which owns fixed-norm primitive vector classes and their stabilizers/transporters)
    instead of constructing the local engine. The exception must never be reported as an
    emptiness or non-existence result.
- **FR-005.** Keep generic operations at research; the port owns specialized indefinite
  algorithms. #15 does not take over #18's public dispatch, and T9's published consumer
  certification boundary is unchanged.
- **FR-006.** Do not modify frozen acceptance fixtures/tests to make a case pass.
- **FR-007.** Test authority follows CONTRIBUTING.md: no self-authored committed tests for
  this implementation; verification uses existing accepted nodes and temporary diagnostics.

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
