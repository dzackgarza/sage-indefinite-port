# Feature specification: Source-complete indefinite/Eichler recursion, integral isometries and parabolic actions

Authority: [#18](https://github.com/dzackgarza/sage-indefinite-port/issues/18), issue closed completed 2026-12-19T00:38:04Z at closure commit `3eb09a5ebf216c3fedeb8d794b65d693be44972d`. The original issue retains its complete requirements and acceptance.

#18 is the T8 owner for the pinned indefinite/Eichler recursion and its public Sage/research dispatch. This feature is the owning Spec Kit planning record for that already-closed work unit. It preserves the complete original obligation, source mapping and verification evidence; it adds no new implementation obligation and authorizes no reimplementation.

## Outcome

Through the public lattice objects, for every supported input domain:

- exact full integral $O(L)$ generation and Isom/non-Isom decisions with integral witnesses, including negative and positive decisions;
- approximate/two-hyperbolic-pair models under the actual rational-Witt hypotheses, fixed-norm primitive vector classes, pointed stabilizers/transporters;
- isotropic reduction and parabolic kernels/Levi images;
- rank-general primitive isotropic $k$-plane and partial/complete flag classes;
- integral stabilizers and subgroup-aware transporters;
- preservation of every input parameter, source branch, rank-general induction, exactness and certificate, with independently justified source-backed representative examples.

## Requirements

- FR-001: Exact full integral $O(L)$ generation and Isom/non-Isom decisions with integral witnesses through the public Sage/research dispatch for every supported input domain, with source-complete indefinite/Eichler recursion.
- FR-002: Approximate/two-hyperbolic-pair models under the actual rational-Witt hypotheses, fixed-norm primitive vector classes, and pointed stabilizers/transporters, retaining the Lorentzian perfect-cell callee #15, Allcock edgewalk #31 and exact line stabilizer #70 as their owners' work.
- FR-003: Isotropic reduction and parabolic kernels/Levi images, rank-general primitive isotropic $k$-plane and partial/complete flag classes, integral stabilizers and subgroup-aware transporters through the public lattice objects; no incomplete generic provider callee counts as implementation.
- FR-004: Every source-supported recursive/Eichler branch covered by #18 works through public lattice objects with complete integral generating families, correct positive/negative isometry and orbit results, exhaustive classes, exact pointwise/setwise parabolic actions, mathematical justification and independent source-backed representative examples; no unproved finiteness, sample-only rank restriction, bounded search or omitted source branch introduced or left unresolved by this work.
- FR-005: The source-coverage audit from issue comment 6727208683 is resolved in the documentation consumed by the public route: `IndefiniteReduction` maps to `L.indefinite_reduction()`, `ApproxCanonicalIndefiniteForm` maps to `L.approximate_canonical_presentation()`, and `CombinedAlgorithms.h:2424-2433` flag invariant maps to `IsotropicFlag.invariant()`, with no private placeholder remaining in the translation map.

## Boundaries and exclusions

The full published downstream Enriques/stable-group/K3/classical/D-tower consumer classifications and the final common-revision frozen suite are the independent T9 obligations of #64, not a circular requirement to finish T9 before #18. They remain fully required for project completion. #15 (Lorentzian perfect cells), #31 (Allcock edgewalk), #44 (rank-general isotropic flags consumer coverage) and #70 (exact line stabilizer) retain their own ownership.

## Acceptance

Acceptance is the original #18 acceptance checklist and its published evidence at commits `59d44691`, `ef514fe4` and `3eb09a5ebf216c3fedeb8d794b65d693be44972d` on `main`, including the selected frozen acceptance nodes and public-route checks recorded in the issue and in [tasks.md](tasks.md). This planning record is accepted independently at its published revision; acceptance of this record does not assert new test execution beyond the cited evidence.
