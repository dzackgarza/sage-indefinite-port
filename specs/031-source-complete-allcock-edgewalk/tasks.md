<!-- GENERATED FROM plan.json — DO NOT EDIT -->

# Tasks: Source-complete Allcock edgewalk and reflective fundamental-domain algorithms (dzackgarza/sage-indefinite-port#31)

- **Feature:** `031-source-complete-allcock-edgewalk`
- **Workflow:** `owner-sdd`

## Milestone v1.0: Tasks: Source-complete Allcock edgewalk and reflective fundamental-domain algorithms
- **Deliverable:** Tasks: Source-complete Allcock edgewalk and reflective fundamental-domain algorithms
- **Inspect:** `see plan.md`
- **Acceptance:** `just test`
- **Budget:** 6h

### U01 (T001) — 1h [standard]
- [x] T001 (FR-001) Implement the pinned initial-corner selection and exact simple-cone construction for finite/timelike and ideal/isotropic starts (`option_initial_vertex` `isotropic_vinberg`/`vinberg`, `GetV0_vector`, `get_simple_cone`, `Initial_isotropic_vertex`), producing exact primitive simple roots and wall pairings. Acceptance: the unchanged OSCAR Vinberg selectors (`vinberg_diag_1_-1_-3`, `vinberg_diag_1_-1_-13`, `vinberg_scharlau_U_A2`, `vinberg_I_1_10`) and prescribed ideal-corner witness pass on the recorded port/provider pair. **After:** none.
  - Acceptance: see spec.md and plan.md

### U02 (T002) — 1h [standard]
- [x] T002 (FR-002) Implement primitive simple-root and candidate extension-root construction and the exact wall/corner/edge transitions of `EdgewalkProcedure`/`LORENTZ_RunEdgewalkAlgorithm` (`edgewalk_extensions.py` finite and parabolic extensions; `option_norms` `all`/`K3`). Acceptance: unchanged polyhedral_common `ListReflect_*` and `ListSimpleRootSystem_*` selectors reproduce source simple-root counts and root systems. **After:** T001.
  - Acceptance: see spec.md and plan.md

### U03 (T003) — 1h [standard]
- [x] T003 (FR-003) Implement exact isotropic cusp handling ($k^\perp/k$, norm shell, admissible roots) and the oriented binary rank-two anisotropic/isotropic cycle (`edgewalk_rank2.py`) with the source period/input guards and stopping criterion (`two_dim_lorentzian.h:70-326`). Acceptance: unchanged reflection acceptance isotropic/cusp cases and `witnesses/test_edgewalk_source_options.sage` anisotropic-cycle guards pass. **After:** T001-T002.
  - Acceptance: see spec.md and plan.md

### U04 (T004) — 1h [standard]
- [x] T004 (FR-004) Implement reflective and nonreflective termination with source-valid reasons and all source options (`early_termination`, `compute_all_simple_roots`, `apply_reduction`, `option_norms`, `option_initial_vertex`); nonreflectivity must not be inferred from a bounded or truncated search. Acceptance: `witnesses/test_edgewalk_source_options.sage` (6 passed: FileVertex/FileVertexRoots binary cases, unreduced Vinberg start, exhaustive mode, nonreflectivity certificate) and the named nonreflective selectors. **After:** T001-T003.
  - Acceptance: see spec.md and plan.md

### U05 (T005) — 1h [standard]
- [x] T005 (FR-005) Implement prescribed starting vertices/roots (`FileVertex`, `FileVertexRoots`), coordinate-label frame handling, opposite-signature variants, and exact ambient integral isometry certificates for chamber/root-system equivalence through `edgewalk_fundamental_domain` and `edgewalk_isometry`. Acceptance: `witnesses/test_edgewalk_prescribed_vertex.sage` (`all prescribed scalings of the ideal corner reproduce the recorded chamber`), `test_vinberg_roots_match_oscars_chamber_up_to_isometry`, `test_vinberg_coxeter_diagram_has_oscars_edges` and `test_root_systems_match_allcock[allcock_rk3_1_w0_l1]` pass. **After:** T001-T004.
  - Acceptance: see spec.md and plan.md

### U06 (T006) — 1h [standard]
- [x] T006 (FR-006) Verify the unchanged polyhedral_common, Allcock rank-three, OSCAR Vinberg and E10 expectations from `tests/acceptance/test_reflective.sage` on their required mathematically distinct branches under the #33 branch-representative criterion without dropping any unexercised branch; record the published port/provider pair and independent test provenance. Acceptance: the selector groups recorded on issue #31 pass at `0300513fcf20d774d7a4eccd232e5a8430bb87f1` (e.g. `test_simple_root_counts_match_oscar_vinberg[vinberg_diag_1_-1_-3]`, `test_root_systems_match_allcock[allcock_rk3_1_w0_l1]`, `test_e10_simple_roots_match_dutour_sikiric_hulek`, `test_simple_root_counts_match_polyhedral_common[ListReflect_0]`, `test_root_systems_match_polyhedral_common[ListSimpleRootSystem_0]`, `test_vinberg_coxeter_diagram_has_oscars_edges` and the additional groups listed in the issue), with provider `sage-extensions` `8f03521060c587760763ac79f71a04405ca78211` and Sage 11.0.rc0. **After:** T001-T005.
  - Acceptance: see spec.md and plan.md
