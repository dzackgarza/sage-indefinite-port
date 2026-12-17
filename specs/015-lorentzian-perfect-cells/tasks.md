# Tasks: Source-complete Lorentzian perfect cells and orbit traversal

Authority: [#15](https://github.com/dzackgarza/sage-indefinite-port/issues/15), source revision `25aed9c13a0b643afc30032608ad14087a739385`, issue updated 2026-12-06T11:28:58Z. The original issue retains its complete acceptance.

Use the existing repository work order and real prerequisites. These are the executable tasks for the owning work unit; do not close the issue until its complete original acceptance holds.

- [x] T001 (FR-001) Compare total and isotropic initialization and positive-vector enumeration in lorentzian_cells.py against LORENTZ_FindPositiveVectorsKernel, GetUpperBound and LORENTZ_GetOnePerfect; complete missing exact branches and first-success multipliers, using focused unchanged oracle specimens and earlier valid mode evidence.
- [x] T002 (FR-002) Complete actual cell flips, facet/ridge enumeration and adjacency certificates against LORENTZ_Kernel_Flipping and LORENTZ_DoFlipping. Establish source completeness and verify focused branches. **After:** T001.
- [x] T003 (FR-002) Complete exact integral cell equivalence/stabilizer/transporter paths against LORENTZ_ComputeStabilizer and LORENTZ_TestEquivalence using preamble configuration operations; verify integral witnesses and frozen equivalence/stabilizer cases. **After:** applicable T001–T002.
- [x] T004 (FR-003) Complete quotient traversal and LORENTZ_ExtractGeneratorsFromObjList; establish actual completeness, cell/facet orbit coverage, component-preserving generators and full group with integral verification. **After:** T001–T003.
- [x] T005 (FR-004) Complete LORENTZ_GetOrbitRepresentative_Kernel and source-supported marked/vector/isotropic orbit branches and transport/stabilizer certificates at their public owner. Preserve accepted rank-13/17 evidence and actual source hypotheses. **After:** T004 and source prerequisites.
- [x] T006 (FR-001–004) Verify public Lorentzian dispatch and full unchanged frozen acceptance at the port and required consumers, including all 40 forms in both modes and original integral equivalence/stabilizer/orbit cases. Include the null-mark isotropic selectors and the timelike fixed-norm vector-orbit selectors as the FR-004 public evidence; correct actual remaining source omissions with focused proof. **After:** T001–T005.

## Delivered change

`_negative_direction_in_span` now takes the source's single deterministic negative direction and,
when `GetUpperBound` rejects it, retries with `_source_random_matrix_perturbation` of the span,
as `LORENTZ_GetOneOutsideRay` does (`lorentzian_perfect.h:866–923`; `Lorentzian.g:1136–1139`). The
earlier fallback that negated the ray is not in the source and was removed. Termination is proved
in `references/lorentzian-perfect-domain-proof.md`, section 3. Each source branch and its port
locator are in `source-audit.md`; the per-function source notes are in `source-notes.md`.

## Verification record

Runtime: `/sage/.venv/bin/sage` in `ghcr.io/dzackgarza/sage:develop`. Recorded on `itree/15`
with the production source at `e2225faa`; the later branch commits changed documentation only.

| Selector | Result |
|---|---|
| `tests/acceptance/test_perfect_domains.sage` (40 forms × total/isotropic) | 80 passed; baseline on `main` at the time also 80 passed |
| `test_isometry.sage::test_lorentzian_pairs_are_isometric` | 145 passed |
| `tests/acceptance/test_orthogonal_group.sage` | 32 passed |
| `tests/acceptance/test_vector_orbits.sage` (36 Enriques, 15 E10 representative degrees, E10 counts) | 63 passed |
| Four `test_isotropic_orbits.sage` selectors (I_{2,10} parity, Dutour Sikirić–Hulek stabilizer indices, O^+(N) line/plane orbits, published representatives) | 9 passed |
| Same 329 nodes, last run 2026-12-08 at `ebae0226` | 329 passed |
| `tests/acceptance/test_vector_stabilizers.sage` | 7 passed |
| `tests/acceptance/test_centralizers.sage` | 5 passed |
| Constructed `GetOneOutsideRay` boundary witness, seeds `0` and `20261204` | deterministic ray `(0,0,0,1)`, norm `-1`, rejected (bound `None`); the retry returns `(0,0,0,-1)`, norm `-1`, upper bound `1` |
| Public consumer `L.lorentzian_reduction_complex()` (sage-extensions): `Result_Enumeration_1` rank 3, `Result_Enumeration_33` rank 6 | 2 and 18 cells, equal to the fixture totals; `is_complete()` True |
| Direct witnesses `Result_Enumeration_24/33/39` (ranks 5, 6, 6) | total/isotropic counts 1/2, 18/15, 12/12 |
| Rank probes `diag(1^7,-1)`, `diag(1^8,-1)` (uncommitted) | rank 8 both modes and rank 9 total complete with no unpaired facets; rank 9 isotropic did not finish in 30 minutes |
| Rank-two specimens `U`, `[[2,1],[1,0]]`, `[[2,0],[0,-2]]`, both modes | one cell, complete; `binary_split_primitive_vector_classes(U, 0/2)` one orbit each |
| Anisotropic `diag(1,1,-3)` | isotropic mode raises `ValueError` at once; total mode one cell, complete |
| `IsotropicCases_55` rank three (Gram `[[1440,828,288],[828,480,168],[288,168,59]]`) | `isotropic_classes(lattice(gram), 1)` returns one primitive line class in 0.74 s |

A probe over the 80 frozen cases found the deterministic negative orientation accepted in all 116
calls, so the frozen corpus never enters the forbidden-boundary retry; the constructed witness above
is its only exercise. The stabilizer fixture (`lorentzian_stabilizers_cases.json`, 3 datasets)
generates the same finite discriminant quotient as each recorded upstream generator set. No frozen
test or fixture was changed.

Final delivery verification (closing commit on `main`): representative acceptance nodes for
FR-001/002 (perfect domains in total and isotropic modes), FR-003 (isometry and orthogonal-group
decisions) and FR-004 (null-mark isotropic orbits and timelike fixed-norm vector orbits) were
re-run in Sage 11.0.rc0 with `-p qc_sage_session`; all selected nodes passed. Issue #15 records
the selected nodes and their results. The frozen tests and fixtures remain unchanged.
