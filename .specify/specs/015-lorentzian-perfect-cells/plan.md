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

## Implementation Strategy

1. Run a read-only audit (subagent) to map #15 source branches to production routes and
   identify any missing/incorrect branches or public-consumer gaps.
2. For the first confirmed gap, establish the smallest existing accepted node/witness and
   fix the source-backed branch.
3. Verify the focused node, then only the few other nodes for distinct branches touched.
4. Record evidence in existing issue/run artifacts; commit and push coherent code changes.
5. Open PR from `itree/15` with body containing `Closes #15` only after required
   #15 obligations are satisfied.

## Phase 0/1 Outputs

No `research.md`, `data-model.md`, `quickstart.md`, or `contracts/` are needed: this is a
source-translation continuation with frozen public interfaces and acceptance fixtures.