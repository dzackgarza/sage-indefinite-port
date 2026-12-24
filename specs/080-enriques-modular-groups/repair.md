# Repair contract: Enriques modular groups

Authority: [#80](https://github.com/dzackgarza/sage-indefinite-port/issues/80), including comment 6941441735. The issue and its unchanged 87-case acceptance remain authoritative. This is a bounded repair contract, not a new feature specification.

## Required public result

For each polarization in `tests/fixtures/enriques_87_polarizations.json`, the existing public Sage/research construction returns the exact infinite integral subgroup `Gamma_h` and computes the published discriminant-image order and line, plane and flag orbit counts. The consumer explicitly requests `Gamma_h.group_generators()`. A finite discriminant image, a coset-index answer or image lifts alone do not discharge that result. The frozen tests and fixtures are not edited by this repair.

The Dutour Sikirić–Hulek definition is `Gamma_h = pi_N^-1(pi_M(O(M,h)))` with surjective discriminant maps (`references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex:481-505`). The Tits-building subsection, lines 1147-1210, owns its use for the same subgroup's boundary counts.

## Defect and design constraint

At provider `4075696e65a293740cf8380c1b04f569b0c9d98d`, `_character_intersection_generating_morphism` computes `q.index()` and unconditionally calls `finite_index_schreier_generating_morphism`. Its Schreier construction enumerates explicit coset representatives. The surjection and unchanged fixtures give `|O(q_N)| = 46,998,591,897,600` and `group_order = 1` for case_87, so this route must enumerate at least 46,998,591,897,600 cosets for the stable positive case. Per-coset and facet optimization cannot remove that lower bound.

The independently accepted design preserves the existing Sage subgroup operation and supplies the missing mathematical construction: a proved finite generating family of the integral discriminant/character kernel, augmented by the provider's checked lifts of generators of the allowed finite image. `OrthogonalCharacterQuotient.subgroup_generator_lifts` supplies the latter and explicitly disclaims full-subgroup generation. For T005 the lifts are read instead from the port's existing checked routine `character_kernels._joint_image_lifts` on the provider's quotient, because the provider's routine did not return in 513 s on case_86 (section "T005: caller-visible behaviour of the public `Gamma_h` family"; `debt.md`, row DR3). No new public option, result type or caller-supplied algorithm choice is introduced.

For each `g` in `Gamma_h`, the lifted image generators factor its finite image. The residual lies in the kernel, so the kernel family and lifts generate all of `Gamma_h`. The real-spinor/positive condition must be retained in the kernel and lift composition; the port's `O_plus()` convention is the normalized real-spinor kernel, not a stable discriminant kernel.

At 349284f4 the port also installs a second route: `character_kernels.install()` (`src/sage_indefinite_port/indefinite/character_kernels.py:1179-1274`, imported from `marked_lattices.py:57`) replaces `IntersectionSubgroups.ParentMethods._character_intersection_generating_morphism`, `LatticeIsometryMor.split_orbit`, `general_image_certificate` and the `OrthogonalCharacterQuotient` methods `image`, `splitting_isometries_from_stabilizer_image` and `splitting_isometries_from_line_class`. The four ticked boxes of #80's body rest on that route, and its kernel theorem is false as stated (#80, comment 8025463981; comment 8023171033 reopened the issue). T005 replaces the installed `_character_intersection_generating_morphism` for this consumer and does not rely on that route's kernel family; T006 owns what is kept of the `split_orbit` and quotient hooks. T005's `Paths:` line names `character_kernels.py`; T006's does not yet (`debt.md`, row D1). The section "T005: caller-visible behaviour of the public `Gamma_h` family" states which subgroups take T005's route.

## Ordered repair and commit units

Reviewed decomposition run 9d00b4b1 replaced the units T001-T003 below by the tasks T004-T007. `tasks.md` owns task identity, order, paths and acceptance of T004-T006. T007 repeats the acceptance of the three units word for word; it is carried to #95 and stands in the section "T007: carried to #95" below. The unit text below stays as the contract that those tasks discharge: where it names T001's kernel, the provider is T004; Unit 2 is T005; Unit 3 is T006 and T007. The section "T004: caller-visible behaviour of the stable-positive kernel" states the accepted design of T004. The section "T005: caller-visible behaviour of the public `Gamma_h` family" states the accepted design of T005.

### Unit 1: T001 — exact stable-positive kernel

Paths: `src/sage_indefinite_port/indefinite/**`, `references/**`

Establish a complete integral generating family for `ker(O(N) -> O(q_N)) cap O^+(N)` without enumerating `O(q_N)` or its cosets. The existing `stable_positive_orthogonal_generators` is only an explicit-Schreier wrapper and does not satisfy this requirement. Construct the family at the port's indefinite-arithmetic owner, using source-backed Eichler/isotropic constructions or a complete independently proved alternative. Preserve every required sign and integrality condition. Record the generation proof, source hypotheses and any N-specific descent or exceptional argument in maintained research source. A candidate family whose elements merely preserve the form and discriminant is incomplete until generation is proved.

Acceptance: exact integral forward and inverse actions and a complete generation certificate for the stable positive kernel; no `q_N` element or coset enumeration. Independently established small-kernel/conflicting-hypothesis specimens check the construction before it is composed with image lifts.

### Unit 2: T002 — compose the public preimage generators

Paths: `src/sage_indefinite_port/indefinite/**`, `references/**`

Use T001's stable-positive kernel and the image lifts of the port's existing checked routine `character_kernels._joint_image_lifts`, called on the provider's finite-character quotient, to supply the exact infinite integral `Gamma_h` generating family through the existing subgroup boundary, replacing the full-coset Schreier route for this consumer. Do not reimplement the provider's finite-image quotient in the port, and write no new lift construction. (Until run a64c8303 this unit named the provider's maintained `discriminant_generator_lifts()` as the source of the lifts; that call did not return in 513 s on case_86, section "T005" and `debt.md`, row DR3.) Retain a witness/factorization argument distinguishing the kernel family from the image lifts.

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

- `recognized_blocks(gram)` takes a Sage matrix and returns the supported block order whose standard Gram matrix is exactly `gram`, or `None` when `gram` equals no supported standard Gram matrix.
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

## T005: caller-visible behaviour of the public `Gamma_h` family

Accepted product design: run a64c8303, design C, independent reviews `design-review-1.md` (redesign: H1) and `design-review-2.md` (accepted, no finding) of that run, and, for the source of the lift part after `spec-review-1.md` (repair: H1), `design-review-3.md` (accepted; debt D1). This section states the behaviour that T005 delivers and the reasons. `contracts/public-family-words.md` states the two operations `stable_positive_kernel_transport` and `public_family_kernel_word`; this section adds how the transport is obtained, when the route is taken and what the family is. Provider locators are at `sage_extensions` 8e99cb6 (`src/sage_extensions/categories/`), port locators at ff239dcc.

### Caller, call and result

The caller is a mathematician or program that uses the port's Sage API for the Enriques modular group `Gamma_h` and needs a finite list of exact integral isometries that generates it. The caller builds the subgroup by the existing public calls (`tests/acceptance/test_boundaries.sage:251-255`):

```python
anti_invariant_group = involution.polarized(polarization).coinvariant_extension_subgroup()
anti_invariant = anti_invariant_group.supergroup().domain()
group = anti_invariant_group.intersection(anti_invariant.O_plus())
```

and then makes the existing call, with its existing return shape:

```python
generators = group.group_generators()
```

No option, argument, configuration, result type or extra call is added, and nothing is computed when the subgroup is constructed.

- **Result.** A finite ordered family of isometries of `anti_invariant`, each with an exact integral matrix and an integral inverse, each admitted by `group`, that generates `group`. Write `gram` for the Gram matrix of the lattice on `module_generating_set()` in that order, `(blocks, P) = stable_positive_kernel_transport(gram)` and `G_1, ..., G_m = stable_positive_kernel_generators(standard_gram(blocks), blocks)`. The family is the kernel part `P * G_1 * P^{-1}, ..., P * G_m * P^{-1}`, in T004's order, followed by the lift part, the value of the port's existing `character_kernels._joint_image_lifts(group.finite_character_quotient())` (`character_kernels.py:313-374`), as returned and in the order in which that routine returns it (labelled default: kernel part first; no test depends on the order, and `public_family_kernel_word` finds each transported generator by its position). That routine is called on the provider's quotient object and uses the provider's permutation factor model and word section; it raises `ArithmeticError` unless the joint image that it finds has order `subgroup_image_order()`, each lift carries its requested character image, each lift is admitted by the subgroup, and the lifted images generate a group of that order. No lift construction is written for T005 and the provider's quotient is not reimplemented.
- **Trivial allowed image.** When `group.finite_character_quotient().subgroup_image_order() == 1` the lift part is empty and `_joint_image_lifts` is not called. `subgroup_image_order` reads the order from the generated image and lists no image element (`orthogonal_quotients.py:1138-1151`); it is the test that the installed hook already uses (`character_kernels.py:381`).
- **case_87** (`group_order = 1`): the 39 transported kernel generators and nothing else. **case_86** (`group_order = 2`): the same 39, then the routine's lifts (measured: two, of which one is the identity and the other has determinant `-1`; the identity is left in the family as returned, labelled default); the subgroup of `O(q_N)` generated by the discriminant morphisms of the family equals the retained image as a subgroup.
- **The old routes are not entered** for a subgroup that takes this route: neither `finite_index_schreier_generating_morphism` (the provider's full-coset route, `predicate_subgroups.py:2434-2454`) nor the kernel family of `character_kernels` (`_joint_kernel_generators`). The lift routine `_joint_image_lifts` of the same module is not part of that kernel family: it does not call `_joint_kernel_generators` and reads no Schreier data.
- **Repeated call.** `group_generators()` returns the retained family (the provider caches the selected resolution, `predicate_subgroups.py:38-60`); the transport of a Gram matrix is computed once per process.
- **Why the family generates** (section "Defect and design constraint"): for `g` in `group`, the lifts factor the joint (discriminant and spinor) image of `g`, because their images generate the retained joint image; the residual acts trivially on the discriminant module and has real spinor sign `+1`, so it lies in `K(L)`, which the kernel part generates (T004, transported by `P`).

### When the route is taken (dispatch condition)

The provider's hook `_character_intersection_generating_morphism` is reached by every two-member intersection whose members contain a character kernel (`predicate_subgroups.py:2286-2306`), and `contains_character_kernel` is true for a determinant kernel, a spinor kernel or discriminant preimages alone (`predicate_subgroups.py:435-441`). The kernel part generates `K(L)`, whose elements all have real spinor sign `+1`, and the lift part lies in `G` with images that generate the retained image (`_joint_image_lifts` raises otherwise). "Kernel family plus lifts" is therefore a generating family of `G` only when `K(L) ⊆ G ⊆ O^+(L)`: it contains non-members when `K(L) ⊄ G`, and when `G ⊄ O^+(L)` the residual of an element of `G` need not lie in `K(L)`.

The route of this section is taken exactly when all of the following hold for the intersection subgroup `G` of `O(L)`; they are evaluated in this order, and the first that fails ends the test:

1. `G.contains_character_kernel()` and `q = G.finite_character_quotient()` exists (as the installed hook tests today, `character_kernels.py:1250-1260`).
2. `q.spinor_kernel` is true and `q.determinant_kernel` is false (`orthogonal_quotients.py:361-362`; the flags are set by `O_plus()`, `lattices.py:6262`, and `special_orthogonal_group()`, `lattices.py:5332`, and merged by the intersection, `predicate_subgroups.py:2247-2253`). With complete character data this is `K(L) ⊆ G ⊆ O^+(L)`.
3. `q` retains a discriminant preimage (`q._has_discriminant`, the condition that the installed hook already tests). Inferred default: the installed hook calls the lift routine only under this condition today (`character_kernels.py:1257-1260`), so T005 does not widen the domain of `_joint_image_lifts`; without it the subgroup keeps today's route.
4. The lattice `L` has a transport: it is isometric to the standard lattice of a supported block set (next subsection).

Every other subgroup keeps the route it has today (the installed `character_kernels` route and its own fallback to the provider), unchanged. What is kept of that route is T006's (section "Defect and design constraint"). The consumer's subgroup meets 1-4.

The hook does not choose the route by catching an exception (the rule of T009, POLICY.NO_EXCEPTION_CONTROL_FLOW, for this module): condition 4 is evaluated by the private computation that also yields the transport and that answers "no transport" as a value; `stable_positive_kernel_transport` raises `StableKernelHypothesisError` on that answer. The ordinary call `group.group_generators()` raises none of the three `StableKernel*` errors for a subgroup that fails the condition.

The replacement is made in one place: `generating_morphism` of `character_kernels.install()` (`src/sage_indefinite_port/indefinite/character_kernels.py:1250-1268`), which is the function installed as `IntersectionSubgroups.ParentMethods._character_intersection_generating_morphism`. No second patch of the same provider method is added in `recursive.py` or elsewhere. The selected morphism has the shape that the hook already returns: `G.supergroup().free_cover(finite_ordered_set(family))._corestrict_to_subgroup(G)` (`character_kernels.py:391-393`), with the kernel part turned into isometries of `L` by `_isometry_from_column_matrix(L, L, .)` (`recursive.py:452`). `character_kernels.py` is in T005's `Paths:` line (`debt.md`, row D1).

### The transport `P`

`stable_positive_kernel_transport(gram)` is obtained as follows (`debt.md`, row DR1).

1. **Candidate block order.** The six supported block sets have pairwise distinct pairs (rank, absolute determinant): `("U",)` (2, 1); `("U(2)",)` (2, 4); `("E8(-2)",)` (8, 256); `("U", "U(2)")` (4, 4); `("U", "E8(-2)")` (10, 256); `("U", "U(2)", "E8(-2)")` (12, 1024). `blocks` is the block order of this list whose pair equals that of `gram`; `gram` that is not a square symmetric integer matrix, or whose pair is none of the six, has no transport. `blocks` is always one of these six orders, also when `gram` is the standard Gram matrix of another order of the same blocks.
2. **Identity.** When `gram == standard_gram(blocks)`, `P` is the identity matrix.
3. **Otherwise the product's existing isometry operation.** `P` is the column matrix (`_column_matrix`, `recursive.py:407`) of `EichlerRecursion().isometry(S, L)` (`recursive.py:3082`), where `S` and `L` are the provider lattices with Gram matrices `standard_gram(blocks)` and `gram`. That operation returns an isometry or `None`; `None` means no transport. No search is written for T005.
4. **Checked and retained.** Before it is returned, `P` is required to be an integer matrix with integer inverse and `P.transpose() * gram * P == standard_gram(blocks)`; a failure is `StableKernelCertificateError`. The value for a Gram matrix is retained for the process, so two calls with equal `gram` return equal values.

Measured for this section at port ff239dcc and provider 8e99cb6 (probe scripts and logs: `.specify/workflows/runs/a64c8303/probes/`; these are diagnostics, not acceptance evidence):

- The Gram matrix of the public lattice of the polarized construction is the same for case_87 and case_86: `U + U(2) + E8(-2)` with the `E8` block in the Bourbaki labelling (edges 1-3, 2-4, 3-4, 4-5, 5-6, 6-7, 7-8). `recognized_blocks` returns `None` on it. This confirms row S1 of `debt.md` on the polarized construction. The two subgroups were built in 7.4 s and 1.9 s after import.
- `EichlerRecursion().isometry(S, L)` for that Gram matrix returned in 8.2 s on the first call and 4.5 s on a second call with a new `EichlerRecursion` object, with equal matrices, and the two matrix identities hold. On the non-isometric pair `U + U(2) + E8(-2)` and `U + U + E8(-2)` it returned `None` in under 0.1 s.
- The lift part on case_86 (`probes/lift3_probe.log`, rc=0, 71.2 s in all): `subgroup_image_order()` returned 2 in 36.8 s; `_joint_image_lifts` returned 2 lifts in 16.2 s, both admitted by `group`, with integral matrices and integral inverses, both isometries of the public Gram matrix; one lift is the identity and the other has determinant `-1`; a second call in the same process took 8.4 s and returned equal matrices. On case_87 `subgroup_image_order()` returned 1 at once and the lift routine was not called. The independent design reviewer's own run of the same script agrees (41.3 s, 14.5 s, 7.9 s; `design-review-3.md`).
- The rejected source: the provider's `group.discriminant_generator_lifts()` on case_86 did not return in 513 s (`probes/lift_probe.log`, rc=124 under `timeout 560`; last output GAP's `#I  Trying regular permutation representation of group of order >10^6`). The measured fact is no return in 513 s; non-termination is not claimed. The docstring of `_joint_image_lifts` (`character_kernels.py:313-326`) records the reason. The defect is reported to the provider's owner (`debt.md`, row DR3).
- Names the old-route rejection covers (independent specification reviewer's probe, `probes/guard2_probe.log`, rc=0): on case_86, `subgroup_image_order()` constructs one provider `_TransversalCosets` object, for a two-element quotient (`Cyclic group C_2 of order 2` and its subgroup; stack `predicate_subgroups.py:1942 coset_space`, `g_sets.py:305 preimage_coset_space`, `groups.py:753`); none is constructed on case_87. During the case_86 build, order, lifts and admission, none of `finite_index_schreier_generators`, `finite_index_schreier_generating_morphism` and `_joint_kernel_generators` was called. The old-route rejection of T005's node is therefore on those three names (the bullet "The old routes are not entered" names the second and third; the first is the generators form of the same provider full-coset route, recorded by T004's node), not on the `_TransversalCosets` constructor, which T004's node also records (`tests/test_enriques_kernel_certificate.py:1045-1051`) and which the specified route calls once on case_86.
- The composed route, step by step, on the subgroups built by the public calls of `_gamma_h` (independent analysis reviewer's probe, `probes/admit_probe.log`, rc=0, 79.7 s in all for both cases): on case_87 and case_86 `recognized_blocks` is `None` on the public Gram matrix; the transport `P` is returned in 8.1 s and in 3.9 s, the same matrix, with `P.transpose() * gram * P == standard_gram(blocks)` and determinant `-1`; all 39 matrices `P * G_i * P^{-1}` are integral isometries of the public Gram matrix (determinants `1` and `-1` both occur), satisfy `is_stable_positive_kernel_element` there, round-trip through `_isometry_from_column_matrix`, and 39 of 39 are admitted by `group` on each case (4.2 s and 4.3 s). On case_87 `subgroup_image_order()` is 1 at once and no lift is asked for; on case_86 it is 2 in 33.9 s and `_joint_image_lifts` returns 2 lifts in about 14 s (log times 65.4 s to 79.7 s). The morphism shape of the hook, `free_cover(finite_ordered_set(family))._corestrict_to_subgroup(G)`, builds at once on both. The kernel witness `w = M_3 * M_11^{-1} * M_31 * M_6` (positions in the transported family, counted from 1) is factored by `factor_stable_positive_kernel_element` on `P^{-1} * w * P` at once into a word of 6 syllables, which `evaluate_signed_word` evaluates in the public family exactly to `w`. Not measured: the call `group.group_generators()` through the replaced hook (the replacement is T005's code), the node (it does not exist yet), the subgroup equality of the discriminant image, and the image-lift-times-kernel witness. T004's first public call for `N` took 27.7 s (section "T004", implementer diagnostic). The node is run when it is authored; a command that reaches 10 minutes is a finding, not a reason to wait longer.

### Evidence path for a caller who checks the claim

As `contracts/public-family-words.md` states: the caller reads `blocks, P = stable_positive_kernel_transport(gram)` and verifies the two matrix identities; reads `W = public_family_kernel_word(gram, family, k)` for `k` in `K(L)` and verifies `evaluate_signed_word(family, W, rank=n) == k`. For `g` in `G` outside `K(L)` the caller factors the discriminant image of `g` in the images of the lift part, multiplies `g` by the inverse of that lift word and reads the word of the kernel element that remains. T005 adds no word function for the image part (the contract: the node checks it "by its own means").

Labelled default: `public_family_kernel_word` locates `P * G_i * P^{-1}` in `family` by exact matrix equality and uses the first position at which it occurs.

Errors of the two operations, all existing subclasses of `ValueError` of the module:

| Situation | Exception |
| --- | --- |
| `gram` has no transport (steps 1 and 3 above) | `StableKernelHypothesisError` |
| `matrix_` is not integral, not an isometry of `gram`, has real spinor sign `-1` or acts nontrivially on the discriminant module | `StableKernelMembershipError` |
| some `P * G_i * P^{-1}` is not a member of `family`; a computed `P` fails its two identities | `StableKernelCertificateError` |

With the unit goes row V2 of `debt.md`: `_integer_matrix` raises its typed error (the class of its `error` argument) for an argument that is not a sequence of rows, where it raises a plain `TypeError` today.

`references/stable-discriminant-kernel-rewriting.md`, section "Python entry points", lists the two operations with the transport rule of this section.

### Precedent and rejected alternatives

- Sage 10.10, `sage/modules/free_quadratic_module_integer_symmetric.py`, `orthogonal_group` (line 1154): one call on the object returns exact integral generators with no algorithm option; `NotImplementedError` for an indefinite lattice (lines 1244, 1284).
- The provider: generators are read by `group_generators()` (`group/groups.py:6548`), and the family is the one that the constructing owner fixed with `_fix_selected_generating_morphism(subgroup, generating_morphism, *, replace=False)` (`predicate_subgroups.py:38-60`: "Retain `E ->> H` from a free group as `H`'s selected resolution, realized at first read"). The provider supplies a proved family to an existing subgroup object in this way for the Coble form and `Tco` (`lattices.py:5002-5008`, `5235-5241`), and its `kernel_image_generating_morphism` (`predicate_subgroups.py:1991-2050`) is the same "kernel generators, then lifts of image generators" family, kernel first.
- GAP reference manual (the copy shipped with Sage 10.10, `share/gap/doc/ref/chap40.txt`, lines 7-8 and 179-180): the full preimage of a subgroup under a homomorphism is computed from the kernel (`KernelOfMultiplicativeGeneralMapping`) and preimages of generators (`PreImagesRepresentative`); the caller chooses nothing. The difference here: the group is infinite and the kernel family comes from T004's proof.
- The paper publishes orders and orbit counts and prescribes no interface.

| Design | Decision | Reason |
| --- | --- | --- |
| A. Keep the provider's full-coset Schreier route | Rejected | At least 46,998,591,897,600 cosets for case_87 |
| B. Keep the installed `character_kernels` kernel family | Rejected | Its kernel theorem is false as stated (#80, comment 8025463981) |
| C. Same call `group.group_generators()`; the selected generating morphism is the transported T004 kernel family, then the lifts of the port's existing checked routine `_joint_image_lifts`, under the dispatch condition | Selected | Meets Unit 2 with no caller decision; costs two functions in `stable_congruence.py`, one composition at the installed hook, the entry-point lines of the reference and one acceptance node |
| C with the lift part read from the provider's `discriminant_generator_lifts()` | Rejected (`spec-review-1.md` of run a64c8303, H1; `design-review-3.md`) | No return in 513 s on case_86; the existing routine returns the two lifts in 14.5 to 17.2 s. Correcting the provider first would put a second repository and a pin change in front of a result that the existing routine supplies |
| D. A new public function or option | Rejected | T005: "introduce no public option, result type or caller-selected algorithm" |
| E. Return image lifts only | Rejected | "image lifts alone do not discharge that result" (section "Required public result") |
| Dispatch on the lattice alone | Rejected (design review 1, H1) | Returns non-members, or only `G cap O^+(L)`, for determinant-kernel and discriminant-only intersections on an accepted lattice |
| A basis search or a relabelling table written for the transport | Rejected (`debt.md`, DR1) | The existing isometry operation returns `P` in 8.2 s on the consumer's lattice |

### Acceptance and scope

Acceptance is T005's in `tasks.md`: the single node `tests/test_enriques_gamma_h_composition.py::test_public_preimage_generation_and_residual_factorization`, authored by the separate mathematical test authority, on case_87 and case_86. Red evidence at this step: the node file is absent at ff239dcc (`.specify/workflows/runs/1c0f6c89/red-main-8b32f49c.log`, rc=4, zero items: evidence of absence, not of an owned failure), and the two operation names occur in no file of `src` or `tests`.

Review before the box (analysis 1 of run a64c8303, finding H1; CONTRIBUTING.md, "Mandatory mathematical review" and "Requirements applying to every test", item 3: "A reviewer distinct from both the test author and implementer must inspect every test before it has acceptance authority."). Before the T005 box is checked, an independent mathematical reviewer, distinct from the test author of the node and from the implementers of #80 (T004, T009, T005, and T006 for its own node) and appointed for the owner by the coordinating session and not by an author or an implementer, reviews the node and its reference text in `references/stable-discriminant-kernel-rewriting.md` as they stand for the unit's commit, and posts the record as a comment on #80 with the items T010 lists (`tasks.md`, T005 description, which states them in full). The claim is one of generation, so the review establishes that the returned family generates the subgroup. The box is checked only on the decision `accepted` with the reviewed files unchanged; a rejected or unresolved assertion leaves the box unchecked and returns to planning. The same condition stands in T006's description for its node `tests/test_enriques_public_records.py` and `references/enriques-public-records.md`. It is a sentence of each task and not a unit of its own: T004's review became the returned unit T010 only because T004 was committed without an inspectable review record (`debt.md`, row R1). No new test and no other gate. Cost: one review per node; the route that T005's node exercises is measured at 79.7 s for both cases (the list "Measured for this section" of "The transport `P`").

Out of scope for T005: orbit, stabilizer and transporter records and what is kept of the `split_orbit` and quotient hooks of `character_kernels` (T006); the 87 cases (#95); a word function for the image part; any new public name outside the two operations of the contract; any change of the provider; any edit of `tests/acceptance` or `tests/fixtures`.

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
