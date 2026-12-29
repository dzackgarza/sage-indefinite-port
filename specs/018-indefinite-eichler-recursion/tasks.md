<!-- GENERATED FROM plan.json — DO NOT EDIT -->

# Tasks: Source-complete indefinite/Eichler recursion, integral isometries and parabolic actions (dzackgarza/sage-indefinite-port#18)

- **Feature:** `018-indefinite-eichler-recursion`
- **Workflow:** `owner-sdd`

## Milestone v1.0: Tasks: Source-complete indefinite/Eichler recursion, integral isometries and parabolic actions
- **Deliverable:** Tasks: Source-complete indefinite/Eichler recursion, integral isometries and parabolic actions
- **Inspect:** `see plan.md`
- **Acceptance:** `just test`
- **Budget:** 6h

### U01 (T001) — 1h [standard]
- [x] T001 (FR-001) Exact full integral $O(L)$ generation and Isom/non-Isom decisions with integral witnesses through public Sage/research dispatch for every supported input domain. Evidence: commit `59d44691` on `main` (implementation/map; final confirmation `ef514fe4`, `Closes #18`); `src/sage_indefinite_port/indefinite/recursive.py` (`orthogonal_group_generators`, `isometry`) and `src/sage_indefinite_port/indefinite/marked_lattices.py:isometry`; Sage 10.8 verification at the implementation revision passed `tests/acceptance/test_isometry.sage::test_conway_sloane_same_genus_pair_is_not_isometric`, `test_isometry_verdicts_match_certified_pairs[hecke_U_vs_U2]`, `test_isometry_verdicts_match_certified_pairs[hecke_U2_A2_by_u]`, `test_isometry_verdicts_match_certified_pairs[hecke_3x3_swapped_basis]`, `test_lorentzian_pairs_are_isometric[LORENTZ_TestIsomorphism0]`; direct `L.indefinite_reduction()`, `L.approximate_canonical_presentation()` and `IsotropicFlag.invariant()` checks returned `LatticeReduction`, `LatticeReduction` and `IsotropicFlagPrefilter` on a hyperbolic plane.
  - Acceptance: see spec.md and plan.md

### U02 (T002) — 1h [standard]
- [x] T002 (FR-002) Approximate/two-hyperbolic-pair models under the actual rational-Witt hypotheses, fixed-norm primitive vector classes, and pointed stabilizers/transporters, retaining #15, #31 and #70 ownership boundaries. Evidence: commit `59d44691` (`ef514fe4` confirmation); `src/sage_indefinite_port/indefinite/eichler.py` (`OrbitCoverModel`, `EichlerEnvelope`, covering) and `src/sage_indefinite_port/indefinite/recursive.py` (`pointed_isometry`, `pointed_automorphism_generators`); Sage verification passed `tests/acceptance/test_vector_stabilizers.sage::test_vector_stabilizer_has_oscars_order` and `tests/acceptance/test_vector_orbits.sage::test_i_2_10_is_transitive_on_norm_minus_one_vectors`. **After:** T001.
  - Acceptance: see spec.md and plan.md

### U03 (T003) — 1h [standard]
- [x] T003 (FR-003) Isotropic reduction and parabolic kernels/Levi images, rank-general primitive isotropic $k$-plane and partial/complete flag classes, integral stabilizers and subgroup-aware transporters through public lattice objects, with no incomplete generic provider callee counted as implementation. Evidence: commit `59d44691` (`ef514fe4` confirmation); `src/sage_indefinite_port/indefinite/isotropic_induction.py` and `src/sage_indefinite_port/indefinite/recursive.py` (`isotropic_stabilizer_action`, `isotropic_quotient_lift`) and `marked_lattices.py` line/plane/flag dispatch; Sage verification passed `tests/acceptance/test_orthogonal_group.sage::test_orthogonal_group_of_the_hyperbolic_plane_has_order_four`, `test_ambiguous_binary_form_has_an_improper_automorphism[hecke_binary_3_1_-3]`, `tests/acceptance/test_isotropic_orbits.sage::test_isotropic_line_orbits_exist_exactly_when_polyhedral_common_finds_isotropic_vectors[IsotropicCases_0]`, `test_i_2_10_isotropic_classes_are_one_odd_and_one_even[rank0-primitive_isotropic_vector_orbits]`; `test_o_plus_n_has_two_line_and_two_plane_orbits` passed in 254.77s on 2026-12-17. **After:** T002.
  - Acceptance: see spec.md and plan.md

### U04 (T004) — 1h [standard]
- [x] T004 (FR-004) Source-complete recursive/Eichler branch coverage with integral generating families, correct positive/negative isometry and orbit results, exhaustive classes, exact pointwise/setwise parabolic actions, mathematical justification and independent source-backed representative examples; no unproved finiteness, sample-only rank restriction, bounded search or omitted source branch. Evidence: commits `59d44691`, `ef514fe4`; representative nodes above passed on Sage 10.8 (2026-12-17) and selected isometry/O(L)/vector-stabilizer/vector-orbit/isotropic-induction nodes plus public reduction/approximate/flag-invariant calls were re-verified at `main` HEAD `3eb09a5e` on 2026-12-19 (Sage 11.0.rc0 container); T9 consumer classifications and final frozen suite remain tracked by #64. **After:** T003.
  - Acceptance: see spec.md and plan.md

### U05 (T005) — 1h [standard]
- [x] T005 (FR-005) Resolve the source-coverage audit from issue comment 6727208683 in the public-route documentation: `IndefiniteReduction` to `L.indefinite_reduction()`, `ApproxCanonicalIndefiniteForm` to `L.approximate_canonical_presentation()`, and `CombinedAlgorithms.h:2424-2433` flag invariant to `IsotropicFlag.invariant()`, with no private placeholder in the map. Evidence: commit `59d44691`; `references/source-to-sage-translation-map.md` §3.2, §11.1 and §11.2; direct public calls re-verified at `3eb09a5e` returned `LatticeReduction`, `LatticeReduction` and `IsotropicFlagPrefilter`. **After:** T004.
  - Acceptance: see spec.md and plan.md

### U06 (T006) — 1h [standard]
- [x] T006 (FR-001–FR-005) Verify public dispatch and the unchanged frozen acceptance evidence at the published closure revision, preserving the original #18 acceptance and the separate T9 #64 obligations. Evidence: issue #18 acceptance checklist verified at `59d44691`/`ef514fe4` and re-verified at `main` HEAD `3eb09a5e` on 2026-12-19; frozen tests/fixtures unchanged; no new implementation was added by this planning feature. **After:** T001–T005.
  - Acceptance: see spec.md and plan.md
