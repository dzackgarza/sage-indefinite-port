# Tasks: Source-complete Lorentzian perfect cells and orbit traversal

Authority: [#15](https://github.com/dzackgarza/sage-indefinite-port/issues/15), source revision `25aed9c13a0b643afc30032608ad14087a739385`, issue updated 2026-12-06T11:28:58Z. The original issue retains its complete acceptance.

Use the existing repository work order and real prerequisites. These are the executable tasks for the owning work unit; do not close the issue until its complete original acceptance holds.

- [ ] T001 (FR-001) Compare total and isotropic initialization and positive-vector enumeration in lorentzian_cells.py against LORENTZ_FindPositiveVectorsKernel, GetUpperBound and LORENTZ_GetOnePerfect; complete missing exact branches and first-success multipliers, using focused unchanged oracle specimens and earlier valid mode evidence.
- [ ] T002 (FR-002) Complete actual cell flips, facet/ridge enumeration and adjacency certificates against LORENTZ_Kernel_Flipping and LORENTZ_DoFlipping. Establish source completeness and verify focused branches. **After:** T001.
- [ ] T003 (FR-002) Complete exact integral cell equivalence/stabilizer/transporter paths against LORENTZ_ComputeStabilizer and LORENTZ_TestEquivalence using preamble configuration operations; verify integral witnesses and frozen equivalence/stabilizer cases. **After:** applicable T001–T002.
- [ ] T004 (FR-003) Complete quotient traversal and LORENTZ_ExtractGeneratorsFromObjList; establish actual completeness, cell/facet orbit coverage, component-preserving generators and full group with integral verification. **After:** T001–T003.
- [ ] T005 (FR-004) Complete LORENTZ_GetOrbitRepresentative_Kernel and source-supported marked/vector/isotropic orbit branches and transport/stabilizer certificates at their public owner. Preserve accepted rank-13/17 evidence and actual source hypotheses. **After:** T004 and source prerequisites.
- [ ] T006 (FR-001–004) Verify public Lorentzian dispatch and full unchanged frozen acceptance at the port and required consumers, including all 40 forms in both modes and original integral equivalence/stabilizer/orbit cases. Correct actual remaining source omissions with focused proof. **After:** T001–T005.
