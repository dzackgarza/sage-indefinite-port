# Repair contract: Enriques modular groups

Authority: [#80](https://github.com/dzackgarza/sage-indefinite-port/issues/80), including comment 6941441735. The issue and its unchanged 87-case acceptance remain authoritative. This is a bounded repair contract, not a new feature specification.

## Required public result

For each polarization in `tests/fixtures/enriques_87_polarizations.json`, the existing public Sage/research construction returns the exact infinite integral subgroup `Gamma_h` and computes the published discriminant-image order and line, plane and flag orbit counts. The consumer explicitly requests `Gamma_h.group_generators()`. A finite discriminant image, a coset-index answer or image lifts alone do not discharge that result. The frozen tests and fixtures are not edited by this repair.

The Dutour Sikirić–Hulek definition is `Gamma_h = pi_N^-1(pi_M(O(M,h)))` with surjective discriminant maps (`references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex:481-505`). The Tits-building subsection, lines 1147-1210, owns its use for the same subgroup's boundary counts.

## Defect and design constraint

At provider `4075696e65a293740cf8380c1b04f569b0c9d98d`, `_character_intersection_generating_morphism` computes `q.index()` and unconditionally calls `finite_index_schreier_generating_morphism`. Its Schreier construction enumerates explicit coset representatives. The surjection and unchanged fixtures give `|O(q_N)| = 46,998,591,897,600` and `group_order = 1` for case_87, so this route must enumerate at least 46,998,591,897,600 cosets for the stable positive case. Per-coset and facet optimization cannot remove that lower bound.

The independently accepted design preserves the existing Sage subgroup operation and supplies the missing mathematical construction: a proved finite generating family of the integral discriminant/character kernel, augmented by the provider's checked lifts of generators of the allowed finite image. `OrthogonalCharacterQuotient.subgroup_generator_lifts` supplies the latter and explicitly disclaims full-subgroup generation. No new public option, result type or caller-supplied algorithm choice is introduced.

For each `g` in `Gamma_h`, the lifted image generators factor its finite image. The residual lies in the kernel, so the kernel family and lifts generate all of `Gamma_h`. The real-spinor/positive condition must be retained in the kernel and lift composition; the port's `O_plus()` convention is the normalized real-spinor kernel, not a stable discriminant kernel.

At 349284f4 the port also installs a second route: `character_kernels.install()` (`src/sage_indefinite_port/indefinite/character_kernels.py:1179-1274`, imported from `marked_lattices.py:57`) replaces `IntersectionSubgroups.ParentMethods._character_intersection_generating_morphism`, `LatticeIsometryMor.split_orbit`, `general_image_certificate` and the `OrthogonalCharacterQuotient` methods `image`, `splitting_isometries_from_stabilizer_image` and `splitting_isometries_from_line_class`. The four ticked boxes of #80's body rest on that route, and its kernel theorem is false as stated (#80, comment 8025463981; comment 8023171033 reopened the issue). T005 replaces the installed `_character_intersection_generating_morphism` for this consumer and does not rely on that route's kernel family; T006 owns what is kept of the `split_orbit` and quotient hooks. Neither task's `Paths:` line names `character_kernels.py` yet (`debt.md`, row D1).

## Ordered repair and commit units

Reviewed decomposition run 9d00b4b1 replaced the units T001-T003 below by the tasks T004-T007. `tasks.md` owns task identity, order, paths and acceptance of T004-T006. T007 repeats the acceptance of the three units word for word; it is carried to #95 and stands in the section "T007: carried to #95" below. The unit text below stays as the contract that those tasks discharge: where it names T001's kernel, the provider is T004; Unit 2 is T005; Unit 3 is T006 and T007. The section "T004: caller-visible behaviour of the stable-positive kernel" states the accepted design of T004.

### Unit 1: T001 — exact stable-positive kernel

Paths: `src/sage_indefinite_port/indefinite/**`, `references/**`

Establish a complete integral generating family for `ker(O(N) -> O(q_N)) cap O^+(N)` without enumerating `O(q_N)` or its cosets. The existing `stable_positive_orthogonal_generators` is only an explicit-Schreier wrapper and does not satisfy this requirement. Construct the family at the port's indefinite-arithmetic owner, using source-backed Eichler/isotropic constructions or a complete independently proved alternative. Preserve every required sign and integrality condition. Record the generation proof, source hypotheses and any N-specific descent or exceptional argument in maintained research source. A candidate family whose elements merely preserve the form and discriminant is incomplete until generation is proved.

Acceptance: exact integral forward and inverse actions and a complete generation certificate for the stable positive kernel; no `q_N` element or coset enumeration. Independently established small-kernel/conflicting-hypothesis specimens check the construction before it is composed with image lifts.

### Unit 2: T002 — compose the public preimage generators

Paths: `src/sage_indefinite_port/indefinite/**`, `references/**`

Use T001's stable-positive kernel and the provider's maintained `discriminant_generator_lifts()` to supply the exact infinite integral `Gamma_h` generating family through the existing subgroup boundary, replacing the full-coset Schreier route for this consumer. Do not reimplement the provider's finite-image quotient or checked lifts in the port. Retain a witness/factorization argument distinguishing the kernel family from the image lifts.

Acceptance: the consumer obtains exact integral generators without building the full finite quotient; the image of the returned generators equals the retained finite image, every lift is admitted by `Gamma_h`, and the residual-kernel argument proves generation of the whole subgroup. The public operation preserves exact integral stabilizers and required transporter/Schreier behavior integral to the consumer, without requiring per-facet optimization. case_87 exercises trivial-image composition independently of image-lift enumeration.

### Unit 3: T003 — reproduce the published consumers

Paths: `src/sage_indefinite_port/indefinite/**`, `references/**`

Run the smallest actual public specimens for trivial and nontrivial allowed images and verify exact image orders and orbit results against the unchanged fixtures. Retain a fast known case as a control, alongside case_87's stable-positive extreme. Compare actual public group actions and exact facet orbit/stabilizer records against independently known nontrivial and fast controls, preserving exact integral stabilizers and required transporter/Schreier behavior rather than accepting finite-image substitutes. Then complete all 87 unchanged `test_enriques_modular_groups_match_dutour_sikiric_hulek` cases at one published port/provider pair. Record actual finished per-case runtimes and outcomes, with unrun, timed-out, incomplete and mathematically failed cases reported separately and never converted into finished runtime results. Keep #64's aggregate six-hour condition at its existing owner.

Acceptance: all 87 published group orders and line/plane/flag orbit tuples match through the same public route at one common delivered revision. Exact integral stabilizers, required transporter/Schreier behavior, actual public group actions and exact facet orbit/stabilizer records agree with independently known nontrivial and fast controls. Every completed per-case execution records its actual finished runtime. No skip, expected failure, altered fixture, finite-image substitute, reduced parameter domain, required per-facet optimization or timeout lower bound presented as a finished runtime is allowed.

## T004: caller-visible behaviour of the stable-positive kernel

Accepted product design: run c5a29b1b, design B, independent review `design-review-1.md` of that run (accepted, no holding finding). This section states the behaviour that T004 delivers and the reasons; `references/stable-discriminant-kernel-rewriting.md` (section "Interface") is the maintained normative contract of the module, the certificate schema and the replay obligations, and lands with T004.

### Caller, call and result

The caller is a mathematician or program that uses the port's Sage API and needs a finite list of exact integral matrices generating `K(L) = ker(O(L) -> O(q_L)) cap O^+(L)`, with evidence that the list generates.

The call is the existing method, with its existing return shape:

```python
index, generators = EichlerRecursion().stable_positive_orthogonal_generators(lattice)
```

`index` is `[O(L) : K(L)]`; `generators` is a tuple of isometries of `lattice` with exact integral matrices and integral inverses. No option, argument or configuration is added.

- **Recognized lattices.** The method takes the proved route exactly when the Gram matrix of `lattice`, in the lattice's own basis order, equals the block-diagonal sum of distinct standard blocks of one of the block sets `{U}`, `{U(2)}`, `{E8(-2)}`, `{U, U(2)}`, `{U, E8(-2)}`, `{U, U(2), E8(-2)}`, in any order of the blocks. The standard blocks are `U` = `[[0,1],[1,0]]`, `U(2)` = `[[0,2],[2,0]]`, and `E8(-2)` = the 8 x 8 matrix with `-4` on the diagonal, `2` at the positions `(1,2), (2,3), (3,4), (4,5), (5,6), (6,7), (3,8)` and their transposes (1-based) and `0` elsewhere. The Gram matrix of `tests/fixtures/unpolarized_enriques.json` is the block order `("U", "U(2)", "E8(-2)")`, the Enriques lattice `N`.
- **Result on a recognized lattice.** The generators are the ordered kernel family of the reference (section "Supported hypotheses and the kernel family"): the involutions `s`, `c`, `j` and Eichler transvections, of sizes 1, 0, 1, 6, 18 and 39 for the six block sets in the order listed above. The index is derived by replaying the stabilizer-chain certificate of the block set (the packaged certificate for the block order `("U", "U(2)", "E8(-2)")`; every other recognized order, including the other block orders of `N`, is built on the spot, and the build time for a permuted order of `N` is unmeasured) and is returned only when the replayed product of orbit sizes equals the closed-formula order of `{+1,-1}^[p>0] x O(q_L)`, with `p` the positive index of inertia and `|O(q_L)| = |O^+_{2m}(2)| = 2 * 2^(m(m-1)) * (2^m - 1) * prod_{i=1}^{m-1} (2^(2i) - 1)`, `m = [U(2) in L] + 4 [E8(-2) in L]` (`1` when `m = 0`). For `N`: `index == 93997183795200` and 39 generators. The public method's return for `N` is observed by an implementer diagnostic only (first call 27.7 s, second 0.2 s at 53a2f28a, packaged block order) and carries no acceptance authority at T004. No element or coset of `O(q_L)` is formed; only points of the discriminant module (1024 for `N`) and their orbit transporters are enumerated.
- **Recognition is of the standard block Gram only.** A lattice isometric to `N` whose Gram matrix is not one of these block-diagonal matrices is not recognized, and the method takes the unchanged existing route (the explicit Schreier construction over the joint discriminant and real-spinor image), which for `N` does not finish (section "Defect and design constraint"). T004 performs no change of basis. Transport from the consumer's basis (the anti-invariant lattice that the public `_gamma_h(...)` construction builds) to the standard block basis, and back for the returned generators, is T005's, whose unit declares both `recursive.py` and `stable_congruence.py`.
- **Every other lattice** keeps the existing route and its existing results unchanged.
- **Repeated call.** The same call returns the same family and index; the certificate replay of a block order runs once per process.
- **Callers.** At 349284f4 no code in the port, its tests or the provider calls `stable_positive_orthogonal_generators`. Unit 1 names this method as the wrapper to make effective. The published consumer's call is `_gamma_h(...).group_generators()`; T005 connects it to T004's family.

### Evidence path for a caller who checks the claim

Module `sage_indefinite_port.indefinite.stable_congruence`; matrices are integer column matrices `M` with `M^T G M = G`, and the matrix of `g o h` is `M_g * M_h`.

- `recognized_blocks(gram)` returns the supported block order whose standard Gram matrix is exactly `gram`, or `None`; it never raises.
- `stable_positive_kernel_generators(gram, blocks)` returns the ordered kernel family; `stable_positive_kernel_generator_names(blocks)` returns the parallel names.
- `factor_stable_positive_kernel_element(gram, blocks, g)` returns a signed word (a list of syllables `[i, k]`, `i` a 1-based index into the family, `k` a nonzero exponent, evaluated left to right as a matrix product) whose value is `g`; `evaluate_signed_word(family, word)` reproduces `g`. The factorization is complete: it terminates on every element of `K(L)` and has no iteration cap.
- `load_enriques_stable_positive_kernel_certificate()` returns the packaged certificate of `N`; `build_stable_positive_kernel_certificate(gram, blocks)` builds one; `verify_stable_positive_kernel_certificate(certificate)` replays it and returns the orbit sizes and the derived indices `[Gamma : K]` and its part over the discriminant stages, for the group `Gamma` generated by the certificate's ambient lifts and the kernel family. The certificate has no index field. `certified_kernel_index(blocks)` returns `[O(L) : K(L)]` after requiring the replayed product to equal `classical_character_order(blocks)`.
- The certificate has a spinor stage (the two real spinor signs) and one stage per discriminant base class (ten for `N`). Each stage records its orbit, one transporter per orbit point, the stabilizer lifts kept as generators of the next stage and, for every Schreier generator, the residual word in the kernel family; it also records the words that prove the family normal in `Gamma`. The schema is closed: an unknown field is rejected.

Errors, all subclasses of `ValueError`:

| Situation | Exception |
| --- | --- |
| A block name outside `U`, `U(2)`, `E8(-2)`; a repeated or empty block list; the block set `{U(2), E8(-2)}`; a Gram matrix that is not exactly the block sum of the declared blocks in the declared order | `StableKernelHypothesisError` |
| A matrix offered for factorization that is not integral, not an isometry, has real spinor sign `-1`, or acts nontrivially on the discriminant module | `StableKernelMembershipError` |
| A certificate that fails a replay obligation (a missing, extra or wrong residual, a wrong transporter or lift, an unknown field), or whose replayed product differs from the closed-formula order | `StableKernelCertificateError` |

Recovery from a failed replay of the packaged file: rebuild it with `build_stable_positive_kernel_certificate` and commit the result. The public method raises on a failed replay; it never returns an index that the replay did not derive.

### Precedent and rejected alternatives

- Sage 10.10, `sage/modules/free_quadratic_module_integer_symmetric.py`, `FreeQuadraticModule_integer_symmetric.orthogonal_group` (line 1154): one method call returns a matrix group with exact integral generators and no algorithm choice; for an indefinite lattice it raises `NotImplementedError` (lines 1244 and 1284). The port keeps that shape: one call, exact matrices, an exception outside the domain of a hypothesis.
- GAP reference manual (the copy shipped with Sage 10.10, `share/gap/doc/ref/chap43.txt`), section 43.6 "Stabilizer Chains" and Schreier's lemma: the standard record for generators with a derived index is a base, orbits, transversal elements and Schreier generators, the index being the product of the orbit lengths. The difference here: `O(N)` is infinite, so the chain runs on the finite discriminant module and the real spinor signs, and each Schreier generator keeps its residual in the kernel as a word.
- The paper (`references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex:481-505`, `1147-1210`) uses the group through generators and its finite quotient and publishes orders and orbit counts; it prescribes no interface.

| Design | Decision | Reason |
| --- | --- | --- |
| A. Keep the explicit Schreier route for `N` | Rejected | At least 46,998,591,897,600 cosets; it does not return |
| B. Same method and return shape; on the recognized block sums return the proved family and derive the index by certificate replay | Selected | Meets Unit 1 with no caller decision; costs one module, one packaged file, one maintained proof and one acceptance node |
| C. A new public function or option that selects the kernel algorithm | Rejected | "No new public option, result type or caller-supplied algorithm choice is introduced" |
| D. Return generators with the index asserted from the closed formula only | Rejected | Generation is not shown; "a matrix list whose index is merely asserted is insufficient" (T004) |

Labelled default: the certificate of `N` is a packaged JSON file that the port replays, not a value rebuilt on each call. The file is data that the port verifies, not an asserted result.

### Acceptance and scope

Acceptance is T004's in `tasks.md`: the single node `tests/test_enriques_kernel_certificate.py::test_stable_positive_kernel_generation_certificate`, authored by the separate mathematical test authority. That node exercises the module's entry points and the packaged certificate; it does not call `EichlerRecursion`. The public composition through `_gamma_h(...).group_generators()` is asserted by T005's node. T004's acceptance does not assert the return of `EichlerRecursion().stable_positive_orthogonal_generators`. Out of scope for T004: image lifts and the `Gamma_h` composition (T005), orbit, stabilizer and transporter records (T006), the 87 cases (T007), any change of basis, any new public name on `EichlerRecursion`, and any edit of `tests/acceptance` or `tests/fixtures`.

Coverage scan (speckit-clarify taxonomy), answered here without questions: functional scope, out-of-scope and the single caller role are stated above; entities are the lattice Gram, block order, kernel family, signed word and certificate, with identity by exact Gram equality and block order; there is no lifecycle beyond the once-per-process replay; the journey and the error states are the sections above; integration is the provider's lattice objects through the existing `EichlerRecursion` boundary and the certificate JSON of schema `sage-indefinite-port/stable-positive-kernel-certificate/v1`; edge cases are the conflicting-hypothesis and unrecognized-basis cases above; rejected alternatives are tabled; terms follow the reference's "Conventions"; completion is the acceptance node. Accessibility, localization, security, compliance, rate limiting, concurrency, observability, and performance or scale targets do not apply to a pure function of exact matrices, and the request states none.

## T007: carried to #95

Artifact analysis 1 of run c5a29b1b (`analysis-1.md`, findings H1 and H2) found that T007, as the last unit of #80, ran all 87 frozen cases before the code of #83, #93 and #94 existed, and that its acceptance command could not collect a `.sage` node. The owner's recorded rule for this work places runs of the complete upstream fixtures for parity after the full code is written, as long-tail work; correctness is first established on small, minimal, non-trivial examples. The earlier route's run of the 87 cases took 8057.904 s (#80 body). [#95](https://github.com/dzackgarza/sage-indefinite-port/issues/95) (T11) already owns the complete unchanged frozen corpus at one port/provider pair, which contains these 87 cases.

T007 therefore leaves the task list of #80 and is carried to #95 with its identity, description and acceptance unchanged, except for the command, which now states the loader. #80's units are T004, T005 and T006; their nodes establish the result on the small specimens (the block sums of T004, case_87, case_86, case_3 and the unpolarized `N`). Nothing of Unit 3's acceptance is dropped: the all-87 clause is discharged at #95, and #80's third checklist item ("all 87 cases at a common released port/provider pair") is discharged there with it.

Loader. `just test-node` runs `ci/one_node.py`, which collects Python files only. The `.sage` collector is the pytest plugin `qc_sage_session` of `ai-review-ci`, which `just ci-provision-sage` clones to `.tmp/ci/ai-review-ci` and `just ci-witness` and `just ci-acceptance` load. The carried command puts that plugin on the path and loads it; no recipe changes.

- Paths: `references/enriques-87-delivery.md`, `tests/acceptance/test_enriques_complete_delivery.sage`
- Prerequisites: T006 of #80; the code of #83, #93 and #94.
- Evidence (pending): No all-87 common-revision execution or actual finished per-case runtime ledger exists; ci/one_node.py intentionally rejects an unqualified 87-item node.
- Description: from T001,T002,T003: execute the unchanged test_enriques_modular_groups_match_dutour_sikiric_hulek function for each of the 87 frozen case dictionaries, in one nonparametrized independently authored aggregate test process at one published port/provider pair. Use the original function and assertions, not a reimplemented oracle. Record measured wall seconds and outcome for every actual case completion, distinguish unrun/timed-out/incomplete/failed cases, and retain the common revisions and T004-T006 control evidence in the delivery record. Keep #64's aggregate six-hour condition at its existing owner.
- Acceptance: The single check `tests/acceptance/test_enriques_complete_delivery.sage::test_complete_enriques_delivery` passes at the common delivered commit, run privately by `PYTHONPATH="$PWD/.tmp/ci/ai-review-ci/tool-artifacts/pytest_plugins" PYTEST_ADDOPTS='-p qc_sage_session' just test-node 'tests/acceptance/test_enriques_complete_delivery.sage::test_complete_enriques_delivery'`. The nonparametrized check first reruns T004's, T005's and T006's acceptance functions, then invokes the unchanged frozen test function once for every case 1 through 87, recording one actual `ENRIQUES_CASE_FINISHED` JSON line with measured wall seconds, outcome, port revision and the same provider revision for each completion. It asserts exactly 87 distinct passed cases, the unchanged fixture hashes fb282f0e2973b48077c0fec1745b4d8934a1a8b71685f9143daf063c05c8c338 and fa2688f1db5f9b130b326cc0088d1e680048bfd48a5d73ab4eedac46106a239f, and no skip/xfail/reduced-domain substitution; a timeout or unrun case cannot print a finished line or pass. Original acceptance, word for word: T001: exact integral forward and inverse actions and a complete generation certificate for the stable positive kernel; no `q_N` element or coset enumeration. Independently established small-kernel/conflicting-hypothesis specimens check the construction before it is composed with image lifts. T002: the consumer obtains exact integral generators without building the full finite quotient; the image of the returned generators equals the retained finite image, every lift is admitted by `Gamma_h`, and the residual-kernel argument proves generation of the whole subgroup. The public operation preserves exact integral stabilizers and required transporter/Schreier behavior integral to the consumer, without requiring per-facet optimization. case_87 exercises trivial-image composition independently of image-lift enumeration. T003: all 87 published group orders and line/plane/flag orbit tuples match through the same public route at one common delivered revision. Exact integral stabilizers, required transporter/Schreier behavior, actual public group actions and exact facet orbit/stabilizer records agree with independently known nontrivial and fast controls. Every completed per-case execution records its actual finished runtime. No skip, expected failure, altered fixture, finite-image substitute, reduced parameter domain, required per-facet optimization or timeout lower bound presented as a finished runtime is allowed.

## Existing evidence and test authority

The existing Acceptance run 44012530790 and issue #80's mathematical lower-bound comment are the red evidence for the ineffective route. Independent causal review `e83845b8` and product-design review `design-review-1.md` accepted this diagnosis and design. No new mathematical assertion or frozen test expectation is authored by the implementation contributor. Existing independently authored oracle specimens remain the executable checks; any new required mathematical test must come from the repository's separate mathematical test authority.

The existing `references/complexity/boundary-components.md` assertion that the stable subgroup is generated by Eichler transvections is not itself a generation proof and is not accepted on that basis. Provider `TRAPS.md` likewise distinguishes known kernel candidates from the still-open completeness result. These limitations must be resolved in Unit 1, not written around.
