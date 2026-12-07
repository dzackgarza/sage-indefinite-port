# Source audit — #15 Lorentzian perfect-cell / orbit traversal

Read-only audit at branch `itree/15` (base `origin/main` = `123d8bb5`).
Source authority: `references/vendor/polyhedral_common@1592b246/src_lorentzian/lorentzian_perfect.h`
and its GAP counterpart `references/vendor/Indefinite.jl@374a5ebb/indef/lib/Lorentzian.g`.
Port module: `src/sage_indefinite_port/indefinite/lorentzian_cells.py`.

All statuses below are production routes (not test-only helpers). Witnesses are
unchanged frozen acceptance nodes or the source-recorded stabilizer fixture. Edgewalk
belongs to #31 and is excluded.

| Source symbol / branch | Source locator | Port route | Status | Smallest witness |
|---|---|---|---|---|
| `LORENTZ_FindPositiveVectorsKernel`: `OnlyShortest=true` first nonempty shell | `lorentzian_perfect.h:107-390`; `Lorentzian.g:315-393` | `_PositiveVectorEnumerator.vectors` / `vectors_at_multiplier`; `_first_positive_shell` (`lorentzian_cells.py:5974-6317`) | present | `test_perfect_domains.sage::test_perfect_domain_orbit_counts_match_polyhedral_common[Result_Enumeration_0]`; isotropic mode `…::test_isotropic_mode_counts_match_polyhedral_common[Result_Enumeration_0]` |
| `LORENTZ_FindPositiveVectorsKernel`: `OnlyShortest=false` full ball through `MaxScal` | same | `_find_positive_vectors(..., only_shortest=False)`; `_PositiveVectorEnumerator.vectors` | present | exercised by the GAP `SearchInitialVectorOpt(..., false)` route; `_search_initial_vectors` docstring proves it equals first-shell selection |
| total vs isotropic CVP branch (`at_most_dist_vectors` / `fixed_dist_vectors`) | `lorentzian_perfect.h:333-340` | `vectors_at_multiplier` selects `_bounded_distance_dual_lll_solutions` vs `_fixed_distance_dual_lll_solutions` | present | both perfect-domain modes over 40 forms (80/80) |
| `MaxScal` pairing bound / `eVal` increment / break | `lorentzian_perfect.h:356-390` | `max_multiplier` + `vectors` loop; `_integral_direction_pairing_bound` | present | both modes |
| `LORENTZ_FindPositiveVectors` (`RemoveFractionVectorPlusCoeff`) | `lorentzian_perfect.h:397-410`; `Lorentzian.g:293-311` | `_PositiveVectorEnumerator.__init__` via `_primitive_integral_direction` | present | both modes |
| `LORENTZ_SearchInitialVector` bound growth (`+1` GAP, `*2` C++) | `lorentzian_perfect.h:413-429`; `Lorentzian.g:398-428` | `_search_initial_vectors` with `_next_integral_pairing_bound` and multiplier resume | present | isotropic mode needs multiple bounds; 40/40 isotropic cases |
| `GetRationalIsotropyVectors` | `lorentzian_perfect.h:431-518`; `Lorentzian.g:721-728` | `_upper_bound` discriminant branch | present | perfect domains |
| `GetUpperBound`: constant bound, raw doubling, isotropic bound, equality→none, cone exit check | `lorentzian_perfect.h:520-650`; `Lorentzian.g:730-840` | `_upper_bound` (`lorentzian_cells.py:6378-6437`) | present | perfect domains |
| `LORENTZ_GetOneOutsideRay`: deterministic negative vector | `lorentzian_perfect.h:840-904`; `Lorentzian.g:1099-1135` | `_negative_direction_in_span` + `_source_some_negative_vector` (`:6475`, `:6566`) | present | perfect domains: the pinned negative-vector orientation is accepted in 116/116 calls over the 80 frozen cases |
| `LORENTZ_GetOneOutsideRay`: forbidden-boundary random perturbation retry | `lorentzian_perfect.h:905-940`; `Lorentzian.g:1136-1139` | `_negative_direction_in_span` retry loop using `_source_random_matrix_perturbation` (`:5587`, `:6600-6615`) | present and exercised (`b3a38bf5`; source-orientation fix in `e2225faa`) | Constructed rank-4 witness: `G = diag(1,1,1,-1)`, `S = [[0,0,0,1],[0,0,1,0]]`, `critical = ((1,0,0,1),)`, `base_normal = (-1,1,0,0,0)`. The deterministic ray `(0,0,0,1)` has affine-constant bound = isotropic bound = 1, so `_upper_bound` returns `None`; the retry performs 2 perturbations and returns `(0,0,0,-1)` with admissible bound 1. Temporary diagnostic probe, rerun 2026-12-05 at production seed `GENERATOR_SEED=0` and at `20261204`, both returning `(0,0,0,-1)`; not a committed test. The frozen corpus's 116 pinned directions are all accepted, so these inputs do not enter the retry. |
| `LORENTZ_Kernel_Flipping` scheme 1: eNorm≤0 / MaxScal≤0 → upper | `lorentzian_perfect.h:735-760` | `_kernel_flipping` (`:6675-6705`) | present | perfect domains |
| scheme 1: equal set → lower; subset of critical → EXIT 1; proper subset → error; else break | `lorentzian_perfect.h:764-800` | `_kernel_flipping` set comparisons (`:6706-6725`); GAP `IsSubset(A,B)` = B⊆A honoured | present | perfect domains; `Result_Enumeration_0` exercises both exits |
| scheme 2: `ListTotal[0]`, affine shift, EXIT 2 when `CritSet∪{v}⊆ListTotal` | `lorentzian_perfect.h:800-838`; `Lorentzian.g:944-968` | `_kernel_flipping` second loop (`:6726-6745`) | present, follows the GAP authority | perfect domains. The two pinned sources disagree in the exit test: GAP 959-961 tests `IsSubset(Set(ListTotal), Set(ListIsoTest))` with `ListIsoTest = CritSet ∪ {eVect}`, i.e. `CritSet ∪ {v} ⊆ ListTotal`, while the C++ 828 tests only `IsSubset(ListTotal, CritSet)` (= `CritSet ⊆ ListTotal`). The port uses the GAP form, which additionally requires the shifted vector to lie in the new shell. GAP's reversed argument order (`IsSubset(A,B) ⟺ B ⊆ A`) was verified in the running Sage image: `IsSubset([1],[1,2]) = false`, `IsSubset([1,2],[1]) = true`, so scheme 1's EXIT 1 (`CritSet ⊆ ListTotal`) and the proper-subset error check (`ListTotal ⊂ CritSet`) map exactly as written |
| `LORENTZ_GetOnePerfect`: rank loop, full-expanded nullspace, outside ray, flip, normal normalization | `lorentzian_perfect.h:969-1063`; `Lorentzian.g:1090-1240` | `LorentzianPerfectLocalBackend.initial_cell` (`:1312-1346`) | present | perfect domains total/isotropic |
| `LORENTZ_DoFlipping`: facet nullspace, sign choices, critical set as a GAP `Set`, kernel flipping | `lorentzian_perfect.h:1064-1175`; `Lorentzian.g:1221-1232` | `LorentzianPerfectLocalBackend.flip_across` (`:2119-2166`) | present | perfect domains; rank-2 boundary branch returns `None` as the source's non-interior boundary. The cached `cell.affine_nullspace_row` is the unique affine supporting functional of the cell's whole configuration (certified to annihilate it), i.e. the same one-dimensional `NullspaceMat(EXT)` the source recomputes, cached rather than a substitute; the facet direction is still computed from the facet's own nullspace |
| `LORENTZ_TestEquivalence` / `LORENTZ_TestEquivalenceMatrices*` | `lorentzian_perfect.h:1176-1189`, `1887-2095` | `lorentzian_isometry` (`:480`), `LorentzianPerfectComplex.isometry_to` (`:3245`) | present | `test_isometry.sage::test_lorentzian_pairs_are_isometric` 145/145 |
| `LORENTZ_ComputeStabilizer` (finite configuration automorphisms + vertex permutations) | `lorentzian_perfect.h:1190-1220`; `Lorentzian.g:1239-1371` | `cell_stabilizer` (`:1585`), `cell_stabilizer_permutations` (`:1602`), `facet_orbits` (`:2080`) | present | `test_orthogonal_group.sage` 32/32; stabilizer fixture probe: all 3 recorded generator sets and port `O(L)` generators share the same finite discriminant image |
| `DataPerfectLorentzianFunc`: `f_init`, `f_hash`, `f_repr`, `f_adj`, `f_adji_obj`, `EnumerateAndStore_Serial` | `lorentzian_perfect.h:1300-1500` | `perfect_domain_traversal` (`:3424`), `LorentzianPerfectComplex._expand_traversal_once` (`:3175`), `_perfect_form_hash_key` (`:3346`) | present | perfect domains (traversal completes all quotient cells). `f_hash`'s role is a bucket filter only: every bucket candidate is certified by `cell_transporter` before quotient identification (`:3218-3232`, `:3284-3296`), so the large-configuration key's omitted off-diagonal histogram cannot merge inequivalent cells; exact equivalence remains the `LORENTZ_TestEquivalence` route |
| `LORENTZ_ExtractGeneratorsFromObjList` + `LORENTZ_GetGeneratorsAutom*` | `lorentzian_perfect.h:1503-1620` | `component_preserving_generators` (`:3293`), `full_orthogonal_group_generators` (`:3322`), `lorentzian_orthogonal_group_generators` (`:462`) | present | `test_orthogonal_group.sage` 32/32; `test_vector_orbits.sage` 63/63 |
| `LORENTZ_GetOrbitRepresentative`: dim 1 error, dim 2 `TwoDimIsotropic_OrbitRepresentative`, general kernel | `lorentzian_perfect.h:1625-1886`, `1839-1886` | `MarkedCellOrbitAlgorithm` (`:3901`), `global_orbits` (`:4158`), `_timelike_global_orbits` (`:4216`), exact null-class certificates (`:4000`) | present | `test_isotropic_orbits.sage`: `test_i_2_10_isotropic_classes_are_one_odd_and_one_even` 2/2, `test_stabilizer_images_have_dutour_sikiric_hulek_indices` 4/4, `test_o_plus_n_has_two_line_and_two_plane_orbits` 1/1, `test_published_representatives_lie_in_distinct_o_plus_orbits` |
| `LORENTZ_GetOrbitRepresentative_Kernel` (the `LORENTZ_GetOrbitRepresentative` kernel): local orbits, side-pairing transport, connected components | `lorentzian_perfect.h:1663-1835` | `local_stabilizer_orbits` (`:3948`), `transport_marks` (`:3971`), `global_orbits` graph (`:4158-4215`) | present | same isotropic-orbit nodes |

## Coverage conclusion

Every pinned perfect-cell / orbit-traversal dispatch branch listed above has a production
route. The one source branch that was absent — `LORENTZ_GetOneOutsideRay` retry after the
deterministic negative orientation is rejected at a forbidden isotropic boundary — is restored
and follows the pinned `GetRandomMatrixPerturbation`/`GetUpperBound` loop. The port no longer
tries the negated ray: that fallback is not in the source and could accept the boundary value
the source rejects. Over the 80 frozen cases the pinned orientation is accepted 116/116 times,
so the retry is present but not entered by this corpus. No edgewalk branch is claimed here.

The GAP-only helper `LORENTZ_GetDeterminingVectFamily` (Lorentzian.g:441-491) has no
caller anywhere in the pinned sources, so it is unreachable dispatch surface rather than a
missing branch; the stabilizer route taken by the port corresponds to the reachable
`LORENTZ_ComputeStabilizer` (Lorentzian.g:513-540, `lorentzian_perfect.h:1190-1220`).
The source-set comparison in `_kernel_flipping` was rechecked against GAP's argument order:
`IsSubset(A, B)` is true exactly when `B` is contained in `A`, and the port's
`critical_rows.issubset(total_rows)` reproduces `IsSubset(ListTotal, CritSet)`.

Rank-two branch evidence (2026-12-04, `c518b6a3`): the three research#408 forms `U`,
`[[2,1],[1,0]]` and `[[2,0],[0,-2]]` each return one quotient cell and zero adjacencies in
both modes, with `is_complete()` true and no unpaired facets; `binary_split_primitive_vector_classes(U, 0)`
returns one null orbit and `(U, 2)` one square-two orbit, matching `O(U) = {±I, ±swap}`.
Temporary diagnostic probe; no frozen test or fixture changed.

Uncovered-by-design surface: exhaustive long-tail corpora (8,821 isotropic existence forms,
full rank≥5 perfect domains) are frozen long-tail evidence, not the #15 milestone gate. The
#15 corpus itself (40 forms × 2 modes = 80 nodes) is run in full.

## Independent line-by-line re-verification (2026-12-06)

Re-read against the pinned source at `f24e326a` (no production change; these are the routines
that the branch map asserts, checked clause by clause rather than by their witnesses alone):

- `GetUpperBound` (`lorentzian_perfect.h:520-650`) vs `_upper_bound` (`lorentzian_cells.py:6378`):
  the `eCstDir > 0` constant bound and its nonpositive guard, the raw doubling from `iShift = 1`
  by `2` on the affine quadratic `f(s) = A + 2Bs + Cs²`, the isotropic bound from the restricted
  `2×2` Gram `basis * gram * basisᵀ` with `GetRationalIsotropyVectors` roots
  (`(-b ± sqrt(b²-ac))/c`; the `c = 0` branch is unreachable because `C < 0` is enforced), the
  `constant == isotropic → none` return, and `min(bounds)`. The port's unconditional
  `f(upper) ≤ 0` check corresponds to the source's `SANITY_CHECK_LORENTZIAN_PERFECT` cone test, so
  it can only reject an input the checked source rejects. Matches.
- `LORENTZ_GetOnePerfect` (`lorentzian_perfect.h:969-1063`; `Lorentzian.g:1169-1199`) vs
  `initial_cell`: central short positive vector, `SearchInitialVector`,
  `eNSPbas = (-eScal, CentralVect·LorMat)`, then the **rank-general** loop
  `rank(CritSet) < n` over `NullspaceMat(TransposedMat(EXT))`, per-row
  `RemoveFraction(x{[2..n+1]} * Inverse(LorMat))`, `GetOneOutsideRay`, `Kernel_Flipping`, and
  `RemoveFraction` of the returned normal. There is no rank cap in the port; the frozen 80-case
  corpus has ranks 3 through 6 (ten forms each), so the general rank loop is exercised beyond the
  minimal cases, and higher ranks remain an implementation-general path rather than a cap.
- `LORENTZ_DoFlipping` (`lorentzian_perfect.h:1064-1175`; `Lorentzian.g:1204-1234`) vs
  `flip_across`: the first non-incident index `eVert`, the facet nullspace, the `NSP[1]·ListIso[eVert]`
  sign choice (port: dot with the same outside vector, then `RemoveFraction([0, ±direction])`),
  the `eVectB·ListIso[eVert] > 0` base-normal orientation, and GAP `Set(ListIso{eInc})` as a
  duplicate-free lexicographic order (order matters because `CritSet[0]` supplies `MaxScal`).
  Replacing dependent incident rows by an independent subfamily before `NullspaceMat` is
  sign-safe: the nullspace is one-dimensional, and its direction is normalized and sign-fixed
  afterwards, so the resulting `eNSPdir` is the source vector up to the sign the source itself
  fixes. Matches.
- `LORENTZ_Kernel_Flipping` scheme 1 / EXIT 1 / proper-subset error / scheme 2 / EXIT 2: see the
  scheme-2 row above; GAP's reversed `IsSubset(A,B) ⟺ B ⊆ A` was executed in the pinned image.

## Symbol closure over both pinned files (2026-12-07)

The branch table covers the §12 dispatch. To make the map exhaustive rather than limited to the
symbols that table happened to name, this section accounts for every other `LORENTZ_*` and helper
symbol defined in the two pinned files, by reading each definition and its call sites.

### `lorentzian_perfect.h`

| Symbol | Disposition |
|---|---|
| `LORENTZ_GetEXT` (:964) | `MatrixFromVectorFamily(eRec.ListTotal)`, i.e. the plain configuration row matrix; the port equivalent is `LorentzianPerfectCell.rows` as used by `_perfect_form_hash_key` and the rank tests. No separate branch. |
| `LORENTZ_CheckCorrectnessVectorFamily` (:945) | Debug assertion `rank(GetFullExpanded(CritSet)) == n`, called from `LORENTZ_GetOnePerfect` (:1024) and `LORENTZ_DoFlipping` (:1165). The port's loop guard `matrix(critical).rank() < lattice.module_rank()` (`initial_cell`, `:1323`) is the same full-rank condition; augmenting rows by `1` cannot raise the rank above `n`, so the assertion carries no additional computational branch. |
| `LORENTZ_GetGeneratorsAutom_Reduced` (:1531), `LORENTZ_GetGeneratorsAutom_Kernel` (:1574) | Covered by the `LORENTZ_ExtractGeneratorsFromObjList` row (`component_preserving_generators`, `full_orthogonal_group_generators`). |
| `LORENTZ_TestEquivalenceMatrices_Kernel` (:1977), `LORENTZ_TestEquivalenceMatrices_Reduced` (:1887) | Covered by the `LORENTZ_TestEquivalence` row (`lorentzian_isometry`, `LorentzianPerfectComplex.isometry_to`). |
| `GetReducedVector` (:485) | Drops the leading affine coordinate: points are stored as `(1, v)`, directions as `(0, v)`, and the arithmetic works on the trailing coordinates. Port: the same affine-row slicing in `initial_cell` and `flip_across`; no separate branch. |
| `ConcatenateScalarVector` (:495) | Prepends the affine constant to a vector (`1` for an affine point, `0` for a direction, `-eScal` for the nullspace normal). Port: the same affine-row construction in `initial_cell` and `flip_across`. |
| `check_correctness_lorentzian_perfect` (:56) | Input guard: symmetric form with zero radical and positive index one. Port: `_lorentzian_view` rejects a nonzero radical or any positive index other than one, the same guard as the `LORENTZ_IsLorentzian` row. |
| `GetNatureOption` (:43) | Maps the integer option to its printed name; no arithmetic. |
| `ComputeInvariantPerfectForm` (:1212), `INDEF_FORM_Invariant_NonDeg` (:1856) | Form/configuration invariants used as database hash keys; the equivalence decision remains `LORENTZ_TestEquivalence`. Port: `_perfect_form_hash_key`, whose bucket candidates are certified by `cell_transporter` before quotient identification. |
| `WriteEntryGAP`/`WriteEntryPYTHON`/`WriteDetailedEntryGAP`/`serialize`/`NAMELIST_GetStandard_COMPUTE_PERFECT_LORENTZIAN` | Database, serialization and command-line driver code, which the work package excludes; the exact quotient traversal replaces the driver. |

### `Lorentzian.g`

| Symbol | Disposition |
|---|---|
| `LORENTZ_EnumeratePerfect_DelaunayScheme` (:1239) | GAP enumeration driver. It configures the generic `ComputeDelaunayDecomposition`/`DelaunayDatabaseManagement` engine with Lorentzian callbacks, all of which have covered routes: `FindDelaunayPolytope → LORENTZ_GetOnePerfect`, `FindAdjacentDelaunay → LORENTZ_DoFlipping`, `FuncStabilizerDelaunay → LORENTZ_ComputeStabilizer`, `FuncIsomorphismDelaunay → LORENTZ_TestEquivalence`, `FuncInvariant → LORENTZ_Invariant`. The generic engine, its bank/respawn policy and its database are the "database and command-line code (not ported)" the work package excludes; the exact quotient traversal (`perfect_domain_traversal`) replaces them. |
| `LORENTZ_Invariant` (:1234) | `GetScalarMatrixInvariant_Polytope_AddMat`, a bucket invariant only = `_perfect_form_hash_key`, which the `DataPerfectLorentzianFunc` row already certifies cannot merge inequivalent cells. |
| `LORENTZ_OrthogonalGroup_Kernel` (:1422), `LORENTZ_OrthogonalGroup` (:1451) | GAP predecessor of the covered assembly: `-I` plus every cell-stabilizer generator plus every adjacency transporter, with form-preservation and integrality checks = `full_orthogonal_group_generators` (`component_preserving_generators` adjoined with `-1`). |
| `LORENTZ_ComputeFundamentalStabInfo` (:495) | The non-integral fallback reached from `LORENTZ_ComputeStabilizer` (:540); covered by the `LORENTZ_ComputeStabilizer` row (`cell_stabilizer`). |
| `LORENTZ_GetDefiningIneq` (:432) | The unique functional pairing to `1` with the configuration = the cached `cell.affine_nullspace_row` (row `LORENTZ_DoFlipping`). |
| `LORENTZ_SearchInitialVectorOpt` (:398) | The `OnlyShortest` wrapper of `LORENTZ_SearchInitialVector`; covered by the `OnlyShortest` and `LORENTZ_SearchInitialVector` rows. |
| `LORENTZ_TestEquivalence_General` (:660), `LORENTZ_TestEquivalence_CheckAndReturn` (:646) | Covered by the `LORENTZ_TestEquivalence` row (`isometry_to`). |
| `LORENTZ_InvariantOfLorentzianForm` (:1374), `LORENTZ_TestIsomorphismLorentzianMatrices` (:1382) | Whole-form determinant invariant and form isomorphism used by the driver's database; the port's form-isomorphism route is `lorentzian_isometry` (the `TestEquivalenceMatrices*` row). |
| `LORENTZ_CandidateIsotropicVectors_Kernel` (:1459) | For each cell, the norm-zero configuration representatives modulo the permutation stabilizer = the null local orbits of `local_stabilizer_orbits` and the mark-graph rows. |
| `LORENTZ_GetAnsatzGraphInformation` (:544), `LORENTZ_GetAnsatzSubpolytope` (:621) | Defined but never referenced anywhere in the pinned sources (one occurrence each): unreachable dispatch surface, not a missing branch. |
| `LORENTZ_GetDeterminingVectFamily` (:441) | Also unreferenced; its `OnlyShortest=false` call is the branch already covered through `LORENTZ_SearchInitialVectorOpt(..., false)`. |
| `LORENTZ_GetShortPositiveVector` (:971) | The GAP central-vector search called by `LORENTZ_GetOnePerfect` (:1141). Both pinned copies run the Graver 1–2-support `DirectImprovement` around a perturbed positive vector, reset the perturbation when its L1 norm grows, and stop at 500 non-improvements or norm < 10. The C++ `LORENTZ_GetOnePerfect` calls `INDEFINITE_GetShortPositiveVector` (Positivity.h:562), whose witness finder is `GetIntegralPositiveVector_allmeth`; the port's `_source_indefinite_short_positive_vector`/`_positive_direction` translate that C++ route. The GAP copy differs in two heuristic callees only: it obtains the perturbed witness from `FindNegativeVect` (= `GetSomeNegativeVector`, ported for `GetOneOutsideRay`) instead of `GetIntegralPositiveVector_allmeth`, and it resets at `10000 * L1(M)` instead of Positivity.h:660's `1000 * L1(M)`. Both choices change the random search trajectory, not the returned positive-norm contract. The port follows the C++ consumer route with a fixed seed: the 80 frozen counts, which were derived from GAP, match in full, and the rank-7/8 probe shows the traversal closes completely. |
| `SpecialEquationSolving` (:53) | Solves the linear system yielding the equivalence matrix inside `LORENTZ_TestEquivalenceMatrices_Reduced` (:188-233). Port: the exact linear algebra in `LorentzianPerfectComplex.isometry_to` and `lorentzian_isometry`, witnessed by the 145 frozen equivalence pairs. |
| `LORENTZ_AssembleDiagBlocks` (:274) | Block-diagonal assembly used only by `IndefiniteForms.g`; not Lorentzian perfect-cell dispatch. |
| `LORENTZ_IsLorentzian` (:255) | Input guard (`LORENTZ_GetOnePerfect` errors on a non-Lorentzian form); `_lorentzian_view` raises `ValueError` for any signature whose positive index is not `1`. |
| `LORENTZ_ExtendOrthogonalIsotropicIsomorphism` (:115), `LORENTZ_ExtendOrthogonalIsotropicIsomorphism_Dim1` (:4) | Called only from the `IndefiniteForms.g` isotropic-form classification (`:1027-1685`): the isotropic/orthogonal-group mutual extension owned by the isotropic work units (#44/#70), outside §12. |

Conclusion: excluding the two unreferenced GAP functions, the generic Delaunay engine/database the
work package excludes, the `IndefiniteForms.g`-only helpers, the database/serialization/CLI
wrappers, and the isotropic-extension family owned elsewhere, every symbol and branch of both
pinned files maps to a production route. This closure was re-extracted mechanically on 2026-12-07
from every top-level GAP `name:=function` definition and every C++ function signature in the two
files; the table above now also records the trivial affine helpers (`GetReducedVector`,
`ConcatenateScalarVector`), the input guard, the database invariants, and the GAP central-vector
search with its two heuristic differences from the C++ callee.

## Rank-generality probe (2026-12-07)

The frozen corpus covers ranks 3–6, while `LORENTZ_GetOnePerfect`'s rank loop and the quotient
traversal are rank-general. A temporary diagnostic probe in `.tmp/` (not a committed test) exercised
the production entry points above that range on `diag(1^{n},-1)` and `diag(1^{n},-2)`:

| Input | Initial cell | Complete traversal | `O(L)` generators |
|---|---|---|---|
| rank 7 `diag(1⁶,-1)`, total / isotropic | 13 / 12 vectors, augmented rank 7 | 2 cells, `is_complete()` true, 4.70 s / 4.71 s | 174, each integral and `G`-preserving |
| rank 8 `diag(1⁷,-1)`, total / isotropic | 15 / 14 vectors, augmented rank 8 | 2 cells, `is_complete()` true, 28.51 s / 28.67 s | 770 / 773, each integral and `G`-preserving |
| rank 7 / 8 `diag(1ⁿ,-2)`, both modes | 73 / 60 and 99 / 84 vectors, augmented rank 7 / 8 | not run (initial cell only) | — |

The public traversal constructor rejects any unpaired interior facet, so "complete" here means every
facet of every quotient representative is paired, not merely that the search stopped. Raw squares of
an `(n,1)` presentation are nonpositive; the cell's normalized locus is the negated one, exactly as
`LorentzianPerfectCell.__post_init__` enforces. No production source was changed for this probe.

## Specification-audit SIP-15-E01 resolution (2026-12-07)

The independent specification audit at comment `7479120385` (revision `22c9ff37`) raised one HIGH
finding: the #15 specification did not explicitly separate the source-parity null-mark branch from
the port's additional timelike nonzero-norm marked-cell construction, and the plan's acceptance
mapping named isotropic orbits and vector stabilizers but not the public fixed-norm vector-orbit
suite. It also required an explicit spacelike route rather than treating `NoLocalMarkTheoremError`
as a nonexistence answer.

Resolution, without a production change or a new work unit:

- `spec.md` FR-004 now states the norm split. Norm zero reproduces
  `LORENTZ_GetOrbitRepresentative_Kernel` (`lorentzian_perfect.h:1625-1835`): null extreme rays,
  cell-stabilizer local orbits, side-pairing transport, connected components. Nonzero timelike
  norm (`sign·n > 0`) is the port's extension, documented in `MarkedCellOrbitAlgorithm`
  (`lorentzian_cells.py:3897-3935`) and `_timelike_global_orbits` (`:4216`): a stabilizer-invariant
  barycentric subdivision, one maximal flag per stabilizer orbit, intrinsic face-chain/coefficient
  classification, finitely many primitive marks per simplicial cone, and the same transport/component
  assembly. Its evidence obligations are primitivity of the requested square, pairwise
  inequivalence, and exhaustiveness of the covered cone.
- The accepted witnesses are unchanged. Source-parity null marks: E10 square 0
  (`test_e10_orbit_counts_match_brandhorst_gonzalez_alonso[0]`, which reaches
  `MarkedCellOrbitAlgorithm(..., 0)` through `isotropic_vector_classes`) and the line/plane nodes
  of `tests/acceptance/test_isotropic_orbits.sage`. Timelike: E10 squares 2/4/6/8/10
  (`test_e10_orbit_counts_match_brandhorst_gonzalez_alonso`), the 15 published representative
  degrees 2–30 (`test_published_representatives_are_one_per_orbit`), and the 36 Enriques
  `U ⊕ E8(-1)` positive even-degree counts
  (`test_primitive_orbit_counts_in_u_plus_e8_match_dutour_sikiric_hulek`). These compare counts and
  one representative per pointed-isometry orbit, not just form preservation. The full
  `test_vector_orbits.sage` file is 63/63.
- The spacelike route is explicit: for `sign·n < 0`, `NoLocalMarkTheoremError` records only that
  spacelike vectors lie outside the closed positive cone covered by the perfect cells. The public
  fixed-norm class decision stays with #18's recursive/Eichler dispatch (`primitive_marking_classes`
  and the marked-lattice category); for signatures of positive index greater than one, such as K3,
  the generic recursion handles the class. The exception is never an emptiness result. Allcock's
  norm −1 in `I_{2,10}` is spacelike and follows the public route rather than the local theorem.
- `plan.md` has the corresponding FR-004 acceptance table, and `tasks.md` T005/T006/T013 carry the
  mapping. #18's public dispatch responsibilities and the T9 published-consumer certification
  boundary are unchanged; no frozen fixture or test was edited.
