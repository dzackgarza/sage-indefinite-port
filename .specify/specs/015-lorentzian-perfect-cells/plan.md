# Implementation Plan: Source-complete Lorentzian perfect-cell algorithms

## Technical Context

- **Branch**: `itree/15` (continuation from existing commits)
- **Language/runtime**: Sage/Python in `src/sage_indefinite_port/indefinite/`.
- **Primary module**: `lorentzian_cells.py` plus exact helper modules (`facet_certificates.py`,
  `facet_orbits.py`, `exact_isotropic.py`, `marked_lattices.py`) when the source requires.
- **Source authority**: `references/vendor/polyhedral_common@1592b246/src_lorentzian/lorentzian_perfect.h`,
  `references/vendor/Indefinite.jl@374a5ebb` Lorentzian/IndefiniteFormsFundamental GAP.
- **Constraints**: source-faithful semantics, no raw matrix bypasses, no bounded heuristics,
  no frozen-test edits, no performance work except when a small required example cannot
  finish at all.

## Constitution Check

- Full upstream coverage: keep all source-supported modes/branches/ranks.
- Functional work first: verify small witnesses, not whole acceptance corpus.
- Tests: only accepted independent evidence; no self-authored committed tests.
- Boundary: port owns specialized Lorentzian algorithms; research owns generic primitives.
- Allcock edgewalk is #31 only (see spec scope boundary).

## Acceptance mapping

`tests/acceptance/test_perfect_domains.sage` covers FR-001/FR-002 (40 forms × both modes;
ranks 3–6). `tests/acceptance/test_isometry.sage`, `test_orthogonal_group.sage`,
`test_vector_stabilizers.sage` and `test_centralizers.sage` cover cell equivalence,
ambient group generation and integral stabilizers. FR-004's two marked-cell norm domains are
mapped explicitly:

| Norm domain | Route | Unchanged acceptance nodes |
|---|---|---|
| zero (source parity) | `MarkedCellOrbitAlgorithm` null-ray/component graph, corresponding to `LORENTZ_GetOrbitRepresentative_Kernel` | `test_vector_orbits.sage::test_e10_orbit_counts_match_brandhorst_gonzalez_alonso[0]` (through `isotropic_vector_classes`); `test_isotropic_orbits.sage` line/plane nodes |
| timelike, `sign·n > 0` (port extension) | `MarkedCellOrbitAlgorithm._timelike_global_orbits` finite flag/barycentric local marks plus side-pairing transport | `test_vector_orbits.sage::test_e10_orbit_counts_match_brandhorst_gonzalez_alonso[2,4,6,8,10]`; `…::test_published_representatives_are_one_per_orbit[2,4,…,30]`; `…::test_primitive_orbit_counts_in_u_plus_e8_match_dutour_sikiric_hulek[2d_…]` (36 cases) |
| spacelike, `sign·n < 0` | not covered by the perfect cells; `NoLocalMarkTheoremError` is a domain statement, and #18's recursive/Eichler dispatch owns the public class | exercised through the public fixed-norm route, not as a #15 nonexistence answer |

The timelike rows assert orbit counts and one representative per orbit under pointed-lattice
isometry. The local-mark enumeration is finite and complete by the barycentric-subdivision
argument recorded in `MarkedCellOrbitAlgorithm`'s docstring; returned representatives are
primitive of the requested square and pairwise inequivalent. See
`source-audit.md` for the SIP-15-E01 resolution.

## Implementation Strategy

1. Run a read-only audit (subagent) to map #15 source branches to production routes and
   identify any missing/incorrect branches or public-consumer gaps. Record result in
   `.specify/workflows/runs/b73307b5/source-audit.md`.
2. For the first confirmed gap, establish the smallest existing accepted node/witness and
   fix the source-backed branch.
3. Verify the focused node, then only the few other nodes for distinct branches touched.
4. Record evidence in existing issue/run artifacts; commit and push coherent code changes.
5. Open PR from `itree/15` with body containing `Closes #15` only after required
   #15 obligations are satisfied.

## Evidence

- Starting revision: `d2fafa18502ea8848f551302764212d068638138` (`git rev-parse HEAD`).
- Spec/plan/tasks artifacts: `.specify/specs/015-lorentzian-perfect-cells/`.
- Run request record: `.specify/workflows/runs/b73307b5/request.md`.
