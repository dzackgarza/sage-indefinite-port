# Chamber dispatch for K3 Type II boundaries

Authority: #83 and Scattone, volume 374 of Memoirs AMS (1987), §5.4.7 and Corollary 5.4.8(2); the vendored statement is `references/vendor/arxiv/2502.04301/main.tex:273–282`. Label sources are `main.tex:274–296` and `references/vendor/arxiv/1205.3144/ksba.tex:252–264`, with `tests/fixtures/DATA_SOURCES.md` as fixture provenance.

## Proved dispatch domain

For a nondegenerate even integral input `Λ_{2k} = 2U + 2E8(-1) + <-2k>` with squarefree k (the required `k=1,2` cases), the rank-two totally isotropic ARROWS branch computes `L.O().isotropic_orbit_representatives(1)`. If there is exactly one ambient line orbit and `_hyperbolic_completion` certifies the index-one split, `_chamber_planes_through_line` returns the actual primitive plane inclusions.

The constructor checks that a complement generator has square `−|det M|` and that the remaining perpendicular is even unimodular `II_{1,17}` of rank 18, signature `(1,17)`. The chamber enumeration of `E8(-1)^2 + <-|det M|>` has definite rank 17 and determinant `|det M|`, not unimodularity. Unknown or unavailable conditions return control to the pre-existing general induction. Multiple ambient line classes, missing split, or a `None` chamber family likewise use that complete fallback.

## Separation and exhaustiveness

Scattone maps a primitive isotropic plane E to the definite quotient `E^perp/E`. In squarefree degree, this is a bijection from the ambient O(Λ_{2k})-plane orbits to the quotient genus. Every ambient plane orbit is therefore represented through the computed single line, and distinct returned chamber quotient classes are distinct ambient O(Λ)-plane classes. The walk reaches every class by asserting closure of the Siegel (Conway) mass, not by exhausting a coordinate box or inferring non-isomorphism from a timed-out search.

Since that same bijection supplies separation as well as completeness, an additional all-pairs ambient-isometry deduplication is not needed for the certified one-line family. The new dispatch uses its returned inclusions directly as ordinary ARROWS objects, and the existing final `acting_group` splitting still applies. No previously unknown generalized reflective type is asserted from generalized type alone: generalized types belong to `Span(Phi(Q))`, not to the whole quotient `I^perp/I`, whose determinant may differ from the type model's determinant.

## Frozen tests, types and transports

The operation returns `ARROWS` plane objects only. It performs no fixture lookup or expected-label rejection. It does not alter the accepted root-type provider ordering or fixture data.

The generalized degree-four invariants use the reflective root component names and scales of the actual quotient. Three types contain an orthogonal `<-4>` summand which cannot arise from a norm-two-only ADE comparison. Independent type comparison inspects the generalized type sublattice/invariant, not the quotient as a whole.

Transport uses the full O(Λ_{2k}). A positive specimen transports a returned plane to a nonidentical image under an actual ambient integral isometry and checks its forward and inverse, Gram preservation, and both plane inclusions. Negative evidence distinguishes two genuinely different quotient isometry classes within the one genus `G(k)` using generalized-type invariants, rather than declaring non-equivalence because a search did not return. Existing public full stabilizer-generator operations, `isometry`/`Isom(...).an_element_in`, and subgroup splitting remain responsible for those data.

The provider canonical root-label sequence is `E8+E8+A1`, `D16+A1`, `E7+D10`, `A17`; the fixture's old strings are `A1+D16`, `A1+E8+E8`, `A17`, `D10+E7`. These describe the same four root systems. Any spelling/order correction belongs to the independent mathematical test authority under #33/#95, with its reason recorded before the correction. Production dispatch has no normalization adapter.

## Reconstruction used to isolate the dispatch defect

At port base `9b070d261a0298d9038b53256352ca4724c9980d` with provider `4075696e65a293740cf8380c1b04f569b0c9d98d`, direct one-line calls followed by the maintained chamber constructor returned 4 degree-two planes (`.scratch/results/k3-degree2-chamber-only.log`, peak 3434 MiB) and 9 degree-four planes (`.scratch/results/k3-chamber-only.log`, peak 3440 MiB). The pre-existing default public path did not finish at a 3600 s cap; the alternate public O(L) route reached its subsequent exact-isometry deduplication without completing. These are reconstruction bounds of the operation, not a proof of its old correctness failure.

An all-at-once attempt to compute all generalized types after the degree-four chamber walk stopped at 6144 MiB (peak VmHWM 8108 MiB, exit 143) with no type output. Independent extraction therefore proceeds per class, with no acceptance claimed from that failed probe.

## Executed classification evidence

The measured provider is `4075696e65a293740cf8380c1b04f569b0c9d98d`. The port base is `3e2568dceb354c178d47aa30b22d811f95b52d01`; the integrated `marked_lattices.py` used by the final checks has SHA-256 `e61fa47d92e48d1e8df72080f908ad069b9f3792921dfce51b726f4b40772495`. The corrected fixture has SHA-256 `2473dd9c4894adceea3227348538d67588bdd3269a66183ff794702d0795f955`.

- After case-based dispatch refactoring, the unchanged degree-four frozen assertion passed in 292.70 s (`.scratch/results/k3-degree4-refactored.log`, 3453 MiB peak tree RSS) and the unchanged degree-two assertion passed in 276.45 s (`.scratch/results/k3-degree2-refactored.log`, 3358 MiB). Both runs used `python -B -m pytest` with `qc_sage_session`; earlier non-B invocations failed only in the pytest bytecode-cache collection path.
- The current public degree-four operation returned nine actual planes; their integral coordinates were retained in `.scratch/results/k3-degree4-planes.json` during the run logged in `.scratch/results/k3-transport-moving-eichler.log`. Subsequent invariant and transport checks reconstruct precisely those returned representatives.
- Each actual quotient was checked in its own process. Its generalized type is the sublattice generated by all reflective roots, not the label of the enlarged reflective root system. The verification computes the exact reflection congruence `2Gv = 0 (mod |q(v)|)` by Smith form and enumerates PARI shells only in that sublattice. This avoids storing millions of nonreflective vectors while preserving every reflective root. The generated sublattice was then compared by an exact forward/inverse `Isom` witness against an independently constructed negative-Cartan model. The nine results are:

| returned index | exact generalized-type model | root-span determinant | peak tree RSS |
| --- | --- | --- | --- |
| 0 | `<-4>+E8+E8` | -4 | 483 MiB |
| 1 | `D9+E8` | -4 | 483 MiB |
| 2 | `A3+E7+E7` | -16 | 484 MiB |
| 3 | `<-4>+D8+D8` | -64 | 390 MiB |
| 4 | `A11+E6` | -36 | 484 MiB |
| 5 | `D12+D5` | -16 | 485 MiB |
| 6 | `A1+A1+A15` | -64 | 485 MiB |
| 7 | `D17` | -4 | 486 MiB |
| 8 | `<-4>+D16` | -16 | 485 MiB |

The primary evidence is `.scratch/results/k3-degree4-root-model-{0,...,8}.log`; every index has exactly one exact model isometry. The three `<-4>` summands are present in the independently constructed models, not inferred from norm-two roots. A classifier based only on the full reflective root system can report `C_n` where the root-lattice model is `D_n`; the determinant and exact model isometry distinguish these objects correctly.

## Executed transport evidence

For degree-four plane 0, an Eichler transvection with isotropic coordinate 0 and orthogonal coordinate 2 produces a distinct plane. The direct full-group marked `Isom(...).an_element()` returned a transporter. Its forward and inverse maps preserve the ambient Gram form and both endpoint inclusions. The public `isotropic_stabilizer_generators` operation returned 297 generators; all generators and inverses preserve the Gram form and the plane. `L.O().split_orbit(marked, L.O())` returned exactly the original marked object. This passed in `.scratch/results/k3-stabilizer-transport.log` (594 MiB peak tree RSS).

Planes 0 and 1 have different exact generalized types in the same genus `G(2)`, namely `<-4>+E8+E8` and `D9+E8`, so their quotient classes differ independently of any search. Their public marked `Isom` is empty, as recorded by `NEGATIVE_TRANSPORT_OK` in `.scratch/results/k3-negative-transport.log` (532 MiB peak tree RSS).

For degree two, the current public operation returned four planes with root types `E8+E8+A1`, `E7+D10`, `A17`, `D16+A1`. An Eichler transvection with isotropic coordinate 0 and orthogonal coordinate 2 moves plane 0 to a distinct plane; the direct full-group marked `Isom` transporter and its inverse preserve the ambient Gram form and both endpoint inclusions. The public full stabilizer family has 80 generators, each preserving the Gram form and plane in both directions, and full-group splitting is a singleton. Planes 0 and 1 have distinct root types `E8+E8+A1` and `E7+D10` and empty public marked `Isom`. All checks passed in `.scratch/results/k3-degree2-transport.log` (3363 MiB peak tree RSS).

The alternate wrapper `Isom(...).an_element_in(L.O())` was also exercised. Even with the whole orthogonal group as subgroup it constructs `LeftCosetGSets(O(L))` and raises an assertion at `.scratch/results/k3-transport-moving-eichler.log`. Direct marked `Isom` supplies the required full-group witness; the wrapper failure is a separate provider defect and is not a negative-transport result.

The degree-two labels were corrected only by component order to `D16+A1`, `E8+E8+A1`, `A17`, `E7+D10` under the #33/#95 record `references/k3-degree-two-label-normalization.md` and the bounded independent review in
`.specify/workflows/runs/2780cc4a/contribution-review-1.md`, section 4. Production contains no label normalization or fixture lookup.

## Committed per-class checks (#83)

The checks of `specs/083-k3-type-ii-boundaries/spec.md` act on planes that are read from a committed record, one plane or one pair per node, each node in its own process (`just test-node '<node>'`). Each unit of #83 that adds nodes adds their locators here.

- Record (DEC-2): `tests/specimens/k3_type_ii_planes.json`. For each of the degrees two and four it holds the Gram matrix of `Λ_{2k}` in the frozen basis (D-1) and an ordered list of planes, four and nine, each plane two integer vectors of length 21; the position of a plane in its list is its class index. The object `provenance` names the port commit, the provider commit, the Sage version, the date and, per degree, the command that produced the list: one execution of the public call `isotropic_classes(L, 2)` (`tests/acceptance/consumer.py:213-215`), coordinates read as D-7 states. The record holds no label, type or other expected value. Its loader is `load_record`, `recorded_gram` and `recorded_plane` of `tests/test_oracle_k3_type_ii_classes.py`.
- Primitive totally isotropic planes (User Story 1, scenario 1; FR-003): `tests/test_oracle_k3_type_ii_classes.py::test_recorded_plane_is_primitive_isotropic[degree_2-class_0]` to `[degree_2-class_3]` and `[degree_4-class_0]` to `[degree_4-class_8]`, 13 nodes. Each node builds the Gram matrix of D-1 from its definition, requires the recorded matrix to equal it, and asserts for the two recorded vectors that the three pairings are zero, that the 2 × 21 coordinate matrix has rank 2 and that its 2 × 2 minors have greatest common divisor 1. It uses integer arithmetic only and imports neither the port nor the provider. These nodes are unreviewed until the review of unit T005 is recorded on #83.
