<!-- GENERATED FROM plan.json — DO NOT EDIT -->

# Tasks: Source-complete Lorentzian perfect cells and orbit traversal (dzackgarza/sage-indefinite-port#15)

- **Feature:** `015-lorentzian-perfect-cells`
- **Workflow:** `owner-sdd`

## Milestone v1.0: Tasks: Source-complete Lorentzian perfect cells and orbit traversal
- **Deliverable:** Tasks: Source-complete Lorentzian perfect cells and orbit traversal
- **Inspect:** `see plan.md`
- **Acceptance:** `just test`
- **Budget:** 6h

### U01 (T001) — 1h [standard]
- [x] T001 (FR-001) Compare total and isotropic initialization and positive-vector enumeration in lorentzian_cells.py against LORENTZ_FindPositiveVectorsKernel, GetUpperBound and LORENTZ_GetOnePerfect; complete missing exact branches and first-success multipliers, using focused unchanged oracle specimens and earlier valid mode evidence.
  - Acceptance: see spec.md and plan.md

### U02 (T002) — 1h [standard]
- [x] T002 (FR-002) Complete actual cell flips, facet/ridge enumeration and adjacency certificates against LORENTZ_Kernel_Flipping and LORENTZ_DoFlipping. Establish source completeness and verify focused branches. **After:** T001.
  - Acceptance: see spec.md and plan.md

### U03 (T003) — 1h [standard]
- [x] T003 (FR-002) Complete exact integral cell equivalence/stabilizer/transporter paths against LORENTZ_ComputeStabilizer and LORENTZ_TestEquivalence using preamble configuration operations; verify integral witnesses and frozen equivalence/stabilizer cases. **After:** applicable T001–T002.
  - Acceptance: see spec.md and plan.md

### U04 (T004) — 1h [standard]
- [x] T004 (FR-003) Complete quotient traversal and LORENTZ_ExtractGeneratorsFromObjList; establish actual completeness, cell/facet orbit coverage, component-preserving generators and full group with integral verification. **After:** T001–T003.
  - Acceptance: see spec.md and plan.md

### U05 (T005) — 1h [standard]
- [x] T005 (FR-004) Complete LORENTZ_GetOrbitRepresentative_Kernel and source-supported marked/vector/isotropic orbit branches and transport/stabilizer certificates at their public owner. Preserve accepted rank-13/17 evidence and actual source hypotheses. **After:** T004 and source prerequisites.
  - Acceptance: see spec.md and plan.md

### U06 (T006) — 1h [standard]
- [x] T006 (FR-001–004) Verify public Lorentzian dispatch and full unchanged frozen acceptance at the port and required consumers, including all 40 forms in both modes and original integral equivalence/stabilizer/orbit cases. Include the null-mark isotropic selectors and the timelike fixed-norm vector-orbit selectors as the FR-004 public evidence; correct actual remaining source omissions with focused proof. **After:** T001–T005.
  - Acceptance: see spec.md and plan.md
