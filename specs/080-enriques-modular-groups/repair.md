# Repair contract: Enriques modular groups

Authority: [#80](https://github.com/dzackgarza/sage-indefinite-port/issues/80), including comment 6941441735. The issue and its unchanged 87-case acceptance remain authoritative. This is a bounded repair contract, not a new feature specification.

## Required public result

For each polarization in `tests/fixtures/enriques_87_polarizations.json`, the existing public Sage/research construction returns the exact infinite integral subgroup `Gamma_h` and computes the published discriminant-image order and line, plane and flag orbit counts. The consumer explicitly requests `Gamma_h.group_generators()`. A finite discriminant image, a coset-index answer or image lifts alone do not discharge that result. The frozen tests and fixtures are not edited by this repair.

The Dutour Sikirić–Hulek definition is `Gamma_h = pi_N^-1(pi_M(O(M,h)))` with surjective discriminant maps (`references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex:481-505`). The Tits-building subsection, lines 1147-1210, owns its use for the same subgroup's boundary counts.

## Defect and design constraint

At provider `4075696e65a293740cf8380c1b04f569b0c9d98d`, `_character_intersection_generating_morphism` computes `q.index()` and unconditionally calls `finite_index_schreier_generating_morphism`. Its Schreier construction enumerates explicit coset representatives. The surjection and unchanged fixtures give `|O(q_N)| = 46,998,591,897,600` and `group_order = 1` for case_87, so this route must enumerate at least 46,998,591,897,600 cosets for the stable positive case. Per-coset and facet optimization cannot remove that lower bound.

The independently accepted design preserves the existing Sage subgroup operation and supplies the missing mathematical construction: a proved finite generating family of the integral discriminant/character kernel, augmented by the provider's checked lifts of generators of the allowed finite image. `OrthogonalCharacterQuotient.subgroup_generator_lifts` supplies the latter and explicitly disclaims full-subgroup generation. No new public option, result type or caller-supplied algorithm choice is introduced.

For each `g` in `Gamma_h`, the lifted image generators factor its finite image. The residual lies in the kernel, so the kernel family and lifts generate all of `Gamma_h`. The real-spinor/positive condition must be retained in the kernel and lift composition; the port's `O_plus()` convention is the normalized real-spinor kernel, not a stable discriminant kernel.

## Ordered repair and commit units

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

## Existing evidence and test authority

The existing Acceptance run 44012530790 and issue #80's mathematical lower-bound comment are the red evidence for the ineffective route. Independent causal review `e83845b8` and product-design review `design-review-1.md` accepted this diagnosis and design. No new mathematical assertion or frozen test expectation is authored by the implementation contributor. Existing independently authored oracle specimens remain the executable checks; any new required mathematical test must come from the repository's separate mathematical test authority.

The existing `references/complexity/boundary-components.md` assertion that the stable subgroup is generated by Eichler transvections is not itself a generation proof and is not accepted on that basis. Provider `TRAPS.md` likewise distinguishes known kernel candidates from the still-open completeness result. These limitations must be resolved in Unit 1, not written around.
