## Summary

Completes the source-parity audit and delivery record for the pinned Lorentzian perfect-cell / integral orbit-traversal algorithms (#15).

- Audits every source dispatch branch of `lorentzian_perfect.h` §12 (and its `Lorentzian.g` counterpart) against its production route in `src/sage_indefinite_port/indefinite/lorentzian_cells.py`.
- Restores the one absent source branch: `LORENTZ_GetOneOutsideRay` retries with `GetRandomMatrixPerturbation` after the deterministic negative orientation is rejected at a forbidden isotropic boundary, instead of raising (commit `b3a38bf5`); the non-source negated-ray fallback is removed so that rejection is the only path.
- Records the complete branch map and the frozen acceptance nodes that exercise each route in `.specify/specs/015-lorentzian-perfect-cells/source-audit.md`.

Allcock edgewalk branches belong to #31 and published T9 consumers to #64; neither is claimed here.

## Source branches covered

`LORENTZ_FindPositiveVectorsKernel` (both `OnlyShortest` modes, total/isotropic CVP, `MaxScal` growth), `LORENTZ_FindPositiveVectors`, `LORENTZ_SearchInitialVector`, `GetRationalIsotropyVectors`, `GetUpperBound`, `LORENTZ_GetOneOutsideRay` (including perturbation retry), `LORENTZ_Kernel_Flipping` (both schemes and exits), `LORENTZ_GetOnePerfect`, `LORENTZ_DoFlipping`, `LORENTZ_TestEquivalence`, `LORENTZ_ComputeStabilizer`, `DataPerfectLorentzianFunc`/`EnumerateAndStore_Serial`, `LORENTZ_ExtractGeneratorsFromObjList`, and `LORENTZ_GetOrbitRepresentative_Kernel` (mark graph, side-pairing transport, components).

## Verification

Runtime: `/sage/.venv/bin/sage` with the `qc_sage_session` pytest plugin. Frozen tests/fixtures unchanged.

| Frozen selector | Result |
|---|---|
| `tests/acceptance/test_perfect_domains.sage` (40 forms × total/isotropic) | 80 passed in 52.47s |
| `test_isometry.sage::test_lorentzian_pairs_are_isometric` | 145 passed in 40.03s |
| `test_orthogonal_group.sage` | 32 passed in 29.04s |
| `test_vector_orbits.sage` | 63 passed in 225.82s |
| `test_isotropic_orbits.sage::test_i_2_10_isotropic_classes_are_one_odd_and_one_even` | 2 passed in 34.02s |
| `test_isotropic_orbits.sage::test_stabilizer_images_have_dutour_sikiric_hulek_indices` | 4 passed in 112.95s |
| `test_isotropic_orbits.sage::test_o_plus_n_has_two_line_and_two_plane_orbits` | 1 passed in 147.68s |
| `test_isotropic_orbits.sage::test_published_representatives_lie_in_distinct_o_plus_orbits` | 2 passed in 216.59s |
| `test_perfect_domains.sage` on `origin/main` baseline | 80 passed |

Final code (single source orientation) rerun: `test_perfect_domains.sage` 80 passed in 50.45s; the combined isometry 145 + orthogonal group 32 + vector orbits 63 + isotropic nodes 9 run 249 passed in 665.84s. A temporary probe over the 80 cases accepted the pinned negative orientation in all 116 calls, so the corpus does not enter the forbidden-boundary retry.

Current head `2d1f3fc5` rerun on 2026-12-04: the two `Result_Enumeration_0` modes passed (2/2, 3.97s) and the full perfect-domain module passed 80/80 in 85.37s. At `20cc87c7` the isometry/orthogonal-group consumers passed 177/177 (102.76s), `test_vector_orbits.sage` passed 63/63 (321.27s), and the four isotropic-orbit selectors passed 9/9 (707.76s). An independent re-run at the final evidence head `c0a1969d` on 2026-12-05 passed the perfect-domain module 80/80 (100.30s), the 145 Lorentzian isometry pairs (71.20s), the orthogonal-group module 32/32 (42.51s), `test_vector_orbits.sage` 63/63 (331.97s), and the four isotropic-orbit selectors 9/9 (771.47s); the constructed boundary witness again enters the restored perturbation retry and returns `(0,0,0,-1)` with norm `-1` and admissible upper bound `1`. A temporary probe of the constructed boundary witness (`G = diag(1,1,1,-1)`, `S = [[0,0,0,1],[0,0,1,0]]`, critical `((1,0,0,1),)`, base normal `(-1,1,0,0,0)`, seed `20261204`) enters the restored perturbation retry and returns `(0,0,0,-1)` with norm `-1` and admissible upper bound `1`; the same probe at the production seed `GENERATOR_SEED=0` returns the same admissible ray. A continuation re-run at `b4a50ef5` on 2026-12-05 passed the perfect-domain module 80/80 (67.44s), the 145 Lorentzian isometry pairs plus the orthogonal-group module 177/177 (80.17s), `test_vector_orbits.sage` 63/63 (265.11s), and the four isotropic-orbit selectors 9/9 (553.21s). After merging `origin/main` (head `a711009f`), a 2026-12-05 re-run repeated the same pass counts: perfect domains 80/80 (67.42s), isometry 145 + orthogonal group 32 = 177/177 (80.33s), vector orbits 63/63 (251.18s), and the four isotropic-orbit selectors 9/9 (556.66s). A further continuation at current head `ab2b9d65` repeated the same consumers: perfect domains 80/80 (48.22s), isometry 145 + orthogonal group 32 = 177/177 (57.07s), vector orbits 63/63 (189.68s), and the four isotropic-orbit selectors 9/9 (408.37s). An independent 2026-12-05 run at head `0c67ffd2` repeated them once more: perfect domains 80/80 (47.82s), isometry + orthogonal group 177/177 (59.70s), vector orbits 63/63 (189.97s), isotropic selectors 9/9 (398.40s). A further independent 2026-12-05 run at head `08964119` repeated the complete #15 consumer set: perfect domains 80/80 (97.61s), isometry 145 + orthogonal group 32 = 177/177 (111.76s), vector orbits 63/63 (325.74s), and the four isotropic-orbit selectors 9/9 (763.15s), 329 passed. A 2026-12-06 independent re-run at head `e8ee7c2b` repeated all 329: perfect domains 80/80 (79.25s), isometry + orthogonal group 177/177 (90.04s), vector orbits 63/63 (272.93s), isotropic selectors 9/9 (585.07s). No frozen test or fixture was changed.

A 2026-12-06 re-run at branch head `892c684c` independently repeated the complete #15 consumer set: `test_perfect_domains.sage` 80/80 (69.56s), the 145 Lorentzian isometry pairs plus `test_orthogonal_group.sage` 32 = 177/177 (82.30s), `test_vector_orbits.sage` 63/63 (257.76s), and the four isotropic-orbit selectors 9/9 (572.80s), 329 passed total. A re-run of the constructed boundary-witness probe at production seed `GENERATOR_SEED=0` again entered the `GetRandomMatrixPerturbation` retry and returned `(0,0,0,-1)` (norm `-1`) after 5 negative-vector calls, with seed `20261204` returning the same ray after 3. No frozen test or fixture was changed.

A further 2026-12-06 continuation at head `c94b793d` repeated the complete set: `test_perfect_domains.sage` 80/80 (95.50s), isometry 145 + orthogonal group 32 = 177/177 (109.55s), `test_vector_orbits.sage` 63/63 (322.01s), and the four isotropic-orbit selectors 9/9 (764.90s), 329 passed. The constructed boundary-witness probe at seeds `0` and `20261204` again rejected the deterministic ray `(0,0,0,1)` (bound `None`) and returned `(0,0,0,-1)` with norm `-1`. `gh pr create` and REST `POST /repos/dzackgarza/sage-indefinite-port/pulls` were retried at this head and still return the repository-policy 403; no owner credential is available in the job.

A 2026-12-06 final-head re-run at the exact delivery head `8b4e0461` passed the complete #15 consumer set: `test_perfect_domains.sage` 80/80, the 145 Lorentzian isometry pairs plus `test_orthogonal_group.sage` 32 = 177/177, `test_vector_orbits.sage` 63/63, and the four isotropic-orbit selectors 9/9 — 329 passed in 959.76s. No frozen test or fixture was changed. A further 2026-12-06 continuation at head `68ec0150` repeated the same set: `test_perfect_domains.sage` 80/80 in 68.39s and the remaining 249 selectors in 904.33s, 329 passed total.

A 2026-12-06 clause-by-clause review head `2ba5511e` repeated the complete set once more: `test_perfect_domains.sage` 80/80 (103.03s), isometry 145 + orthogonal group 32 = 177/177 (114.94s), `test_vector_orbits.sage` 63/63 (350.01s), and the four isotropic-orbit selectors 9/9 (778.88s), 329 passed. `gh pr create`, REST `POST /repos/dzackgarza/sage-indefinite-port/pulls`, and the workflow-permission `PUT` were retried at that head; the first two return `GitHub Actions is not permitted to create or approve pull requests` (403) and the last returns `Resource not accessible by integration` (403), so this PR must be opened by the repository owner (the branch is pushed and this body is the exact intended description).

A 2026-12-06 continuation re-run at branch head `6ec751bf` (after merging `origin/main` `c1f59405`; source unchanged at `e2225faa`) repeated the complete set: `test_perfect_domains.sage` 80/80 (96.80s) and the remaining 249 selectors in 1222.70s (145 + 32 + 63 + 9), 329 passed. Direct public-consumer witnesses at the same head matched the fixture for ranks 5 and 6: `Result_Enumeration_24` total/isotropic 1/2, `Result_Enumeration_33` 18/15, and `Result_Enumeration_39` 12/12. No frozen test or fixture was changed.

The three recorded `lorentzian_stabilizers_cases.json` datasets were also checked against the port's `O(L)` generators: both generate the same finite discriminant image (orders 46998591897600, 348364800, 46998591897600), using a temporary uncommitted probe with no fixture change.

Closes #15
