# Feature Specification: Degree-two and degree-four K3 Type II boundary classes and their types

**Feature Directory**: `specs/083-k3-type-ii-boundaries`

**Created**: 2026-12-24

**Status**: Reviewed `aligned` (specification review of run b8f19366); plan approved, tasks on main (`add39e49`). Run 75721647 (unit T001) added to DEC-12 the compared #93 precedent and the reason for the budget entries, with the matching words of the coverage table; no requirement, scenario or decision changed

**Authority**: [#83](https://github.com/dzackgarza/sage-indefinite-port/issues/83) (issue updated 2026-12-03T13:53:16Z), with its audit comment 7206036542 (finding SIP-083-F01). The issue retains its complete acceptance. Starting revision: port `349284f4b9b1ee5501d3d77c6b898f9b8bc6a480`, provider `dzackgarza/sage-extensions` `8e99cb6a672787d1c53a577f8567da3ebc5a0720`. The repair contract `specs/083-k3-type-ii-boundaries/repair.md` of the earlier run stays in force for the production dispatch that it specified; this specification governs what #83 still requires after that dispatch landed (commits `bfd50cc3`, `4f158005`).

**Input**: the body of #83:

> Compute, through the unchanged public Sage/research route, both published K3 Type II boundary classifications:
>
> - `test_degree_four_k3_has_nine_type_ii_components`, including the **nine** Type II components;
> - `test_degree_two_k3_type_ii_components_and_root_types`, including the complete published degree-two component classification and its root types.
>
> These are exact lattice/subgroup orbit and root-system computations, not merely existence of a boundary or enumeration under a larger group.
>
> **Done when.** Both original frozen assertions complete correctly at one published port/provider pair with the source-supported subgroup, integral stabilizer/transport data and root types, and independently justified published expectations. Preserve the original test inputs, source references, assumptions and normalization. The 17 November 2026 long probe timed out these K3 cases after 600 s; a timeout establishes neither an answer nor a correctness failure. If there is a missing effective orbit/stabilizer algorithm, implement it as functionality at its existing mathematical owner.

The audit comment 7206036542 adds: the degree-four frozen assertion "checks only that the family has cardinality nine"; "A length-nine family with repeated or wrong representatives would satisfy that assertion's numerical predicate"; the recommendation is to "identify the computed primitive isotropic planes up to the prescribed group and match their `I^perp/I` quotient-lattice invariants to the existing nine degree-four fixture labels", to "Preserve both unchanged assertions", and not to "conflate generalized reflective types with ADE norm-two types".

## Purpose and design rationale

A mathematician who uses the port through Sage has the lattice `Lambda_{2k} = 2U + 2E8(-1) + <-2k>` for `k = 1` or `2` and needs the Type II boundary components of the moduli space `F_{2k}` of polarized K3 surfaces: the `O(Lambda_{2k})`-orbits of primitive isotropic planes `E`, one actual plane of each, and for each plane the definite quotient `E^perp/E` with its published label. The user then computes with the planes: stabilizers, transporters between planes, and the splitting of a class along a subgroup. Stated without mechanism: "give me one actual plane per boundary curve of `F_2` and of `F_4`, tell me which published curve each one is, and let me move between planes of one class and trust that planes of different classes are different."

The call that the user makes exists and is not changed by this feature. At the starting revision the dispatch that produces the two families is on `main`; on local Sage 10.10 the degree-four frozen node passed in 453 s and the public degree-two operation returned four planes in 504 s, whose quotients have rank 17, determinant -2 and norm-two root types `E8+E8+A1`, `E7+D10`, `A17`, `D16+A1`, each computed in under 1 s per plane (measurements of the commissioning investigation; see *Measurements* at the end). What the user cannot yet do:

1. Trust the identification of the returned planes. No committed check reads a degree-four quotient, a generalised-type model, a transporter or a stabilizer. The only record of such checks (`references/k3-type-ii-boundaries.md`, sections "Executed classification evidence" and "Executed transport evidence") cites `.scratch` logs and a private run file that exist in no repository, and was produced by the run that implemented the dispatch.
2. Inspect the independent review of the three-string correction of the degree-two labels in the frozen fixture: `references/k3-degree-two-label-normalization.md` cites `.specify/workflows/runs/2780cc4a/contribution-review-1.md`, which is in no repository; #33 has no amendment for it and #95 does not list it.
3. Ask the subgroup-restricted witness question with the whole group: `isomorphisms(sublattice_category(), m, m').an_element_in(L.O())` raises `AssertionError: LeftCosetGSets is parameterized by an object of Category of subgroups, and Orthogonal group O(...) is not one` at provider `8e99cb6`. The repair contract's acceptance step 3 names this operation.
4. Point to one published port/provider pair at which both unchanged frozen nodes and the checks of item 1 were executed in the CI environment: the latest Acceptance run (49797820484, 2026-12-16, at `dbb9ba99`) predates the dispatch.

The selected design (alternative D of the accepted product design, review `design-review-1` of run `b8f19366`: accepted, no holding finding): the caller's interaction stays as it is; beside it stand independently authored and independently reviewed checks, each on one identified plane or one pair of planes loaded from a committed record of integer coordinates; the provider's whole-group case is repaired at the provider; the fixture correction gets an inspectable review record; and, last, everything is executed once at one published pair. The alternatives that were compared:

| Alternative | Decision and ground |
| --- | --- |
| A. Close #83 on the two frozen assertions as they pass today | Rejected. The degree-four assertion is count-only (audit SIP-083-F01); CONTRIBUTING.md, *Acceptance of the port*: executable tests are witnesses on their inputs, and exhaustiveness and inequivalence are established, not inferred from a count |
| B. Strengthen the frozen tests or the fixture to read the nine types | Rejected. AGENTS.md, *Tests and acceptance*: frozen acceptance modules and fixtures are not edited; audit: "Preserve both unchanged assertions" |
| C. Have the operation return labels, or reject a family that does not match the published labels | Rejected. `repair.md`: "Production returns only actual ARROWS objects and no fixture-label metadata or rejection oracle" |
| D. Checks beside the frozen tests on identified planes; review records on the issues; the whole-group case repaired at the provider; one published-pair execution last | Selected. It is the audit's recommendation, the repair contract's acceptance steps 2 to 5, and the usual certification of a classification by a complete invariant |
| E. A port-independent re-derivation of the genera `G(1)` and `G(2)` with their Siegel masses | Not introduced. Neither #83 nor the audit asks for it: the published theorem gives the cardinalities and the complete invariant (D-3), so `n` planes with `n` pairwise distinct published types are complete and irredundant |

Prior art for the certificate. A classification routine in a computer algebra system returns bare representatives, and a caller identifies them by invariants: Sage's `Genus.representatives()` (Sage 10.10, `src/sage/quadratic_forms/genera/genus.py:2970-3096`) produces the classes by neighbour iteration and stops when the Conway mass is reached (line 3092) and returns lattices without names; the provider's chamber walk has the same shape (`sage_extensions/categories/isotropic_orbits.py:1631-1680` at `8e99cb6`: mass closure inside the walk, bare planes out). A returned family is certified against a published list by computing a complete invariant of each returned object and exhibiting a bijection with the list. An abstract label is compared with a concrete lattice by an explicit isometry onto an independently constructed model, verified by integer matrix multiplication; a label printed by the routine under test is not a comparison (the earlier run met the trap that the audit predicts: a classifier that names the full reflective root system reports `C_n` where the generalised-type lattice is `D_n`, `references/k3-type-ii-boundaries.md` at `349284f4`, end of "Executed classification evidence"). A transporter is checked by arithmetic alone; a negative decision is justified by an invariant that differs, never by a search that returned nothing (#83: "a timeout establishes neither an answer nor a correctness failure"). The committed precedent for such checks in this repository is `tests/test_oracle_marked_transport.py` (at `349284f4`): its docstring proves the expected group independently and the assertions are checked against that proof, "not values produced by the port".

## Definitions and sources

Every repository locator below is at port revision `349284f4` unless a provider revision is named. "main.tex" is `references/vendor/arxiv/2502.04301/main.tex` (Jones, *Type II degenerations of K3 surfaces of degree 4*); "ksba.tex" is `references/vendor/arxiv/1205.3144/ksba.tex`.

**D-1. Lattices and the frozen basis.** `Lambda_{2k}` is the lattice with Gram matrix the block sum `U, U, E8(-1), E8(-1), <-2k>`, where `U = [[0,1],[1,0]]` and `E8(-1)` is the negative of Sage's `CartanMatrix(["E", 8])`; this is `_lambda_2k(k)` of `tests/acceptance/test_boundaries.sage:195-198`. Its basis `b_0, ..., b_20` in this order is the *frozen basis*: `b_0, b_1` span the first `U`, `b_2, b_3` the second, `b_4, ..., b_11` and `b_12, ..., b_19` the two `E8(-1)`, and `b_20` has norm `-2k`. `Lambda_{2k}` is even of rank 21, signature (2,19) and determinant of absolute value `2k`. Degree two is `k = 1`; degree four is `k = 2`.

**D-2. Planes, quotients, classes.** A *plane* is a primitive totally isotropic sublattice `E` of rank 2. Its *quotient* is `Q(E) = E^perp/E`, a negative definite even lattice of rank 17 with `|det Q(E)| = 2k`. Two planes are in one *class* when an element of `O(Lambda_{2k})` carries one onto the other as sublattices. The group is the full integral orthogonal group `O(Lambda_{2k})`: this is the "source-supported subgroup" of #83 (the fixture `tests/fixtures/k3_modular_strata.json`, field `type_ii_correspondence.group`: `O(Lambda_{2k})`; main.tex:277-282; `repair.md`, step 3: "Use full O(Lambda_{2k})"). The degree-two source words the correspondence "modulo Gamma_d" with `Gamma_d` of finite index (ksba.tex:251, 262); main.tex:277-282 supplies the `O(Lambda_{2k})` form of the bijection with boundary curves for every `k`, and that form is the one the fixture and the frozen consumers use for `k = 1` too.

**D-3. The published classification.**

- Scattone's correspondence (main.tex:277-282, citing Scattone 5.4.7): for a rank-two isotropic `I` in `Lambda_{2k}`, `I^perp/I in G(k) <-> I modulo O(Lambda_{2k}) <-> the boundary curve C_I`, where `G(k)` is the genus of `<-2k> + E8 + E8` (main.tex:271). The fixture states its hypothesis (`type_ii_correspondence.statement`): for squarefree `k`, `E -> E^perp/E` is a bijection from the classes onto `G(k)`. `k = 1` and `k = 2` are squarefree.
- Degree two (ksba.tex:252-264): the boundary of `F_2` has four Type II curves; they are labelled by the root sublattice `R` of `E^perp/E`, which in degree two determines the class, and the four are `2E_8+A_1`, `E_7+D_10`, `D_16+A_1`, `A_17`. (The remark's "rank 18" is a slip of that text: `21 - 4 = 17`; main.tex:288 says rank 17, and the measured rank is 17.)
- Degree four (main.tex:285-296, citing Scattone, Section 6.3): for a lattice `L`, `Phi(L) = { v in L : v primitive, (v,v) < 0, R_v(L) = L }` with `R_v(w) = w - 2 (v,w)/(v,v) v`; the *generalised type* of `L` is the lattice `Span(Phi(L))`. For `I` in `Lambda_4` the generalised type of `I^perp/I` is one of nine rank-17 lattices, "and the generalised type distinguishes the isomorphism classes of lattices in G(2)"; hence nine boundary curves.

**D-4. Published types, fixture labels and model invariants.** The fixture spells a type with its summands in its own order. A *model* of a type is the orthogonal direct sum of the negatives of the Cartan matrices of its ADE summands and of the 1 x 1 matrix `[-4]` for each `<-4>`. Determinants and numbers of roots follow from `det A_n = n+1`, `det D_n = 4`, `det E_6, E_7, E_8 = 3, 2, 1`, and `|roots| = n(n+1)` for `A_n`, `2n(n-1)` for `D_n`, `72, 126, 240` for `E_6, E_7, E_8` (Bourbaki, *Groupes et algèbres de Lie*, Ch. IV-VI, Planches I-VII); the vectors of norm -2 of a model are exactly the roots of its ADE summands, because a vector with a non-zero `<-4>` coordinate has norm at most -4.

Degree four (fixture field `degree_four_polarized_k3.type_ii_generalised_types`):

| Published (main.tex:293-294) | Fixture label | `|det|` of the model | Vectors of norm -2 in the model |
| --- | --- | --- | --- |
| `A_11+E_6` | `A11+E6` | 36 | 204 |
| `A_1+A_1+A_15` | `A1+A1+A15` | 64 | 244 |
| `D_8+D_8+<-4>` | `<-4>+D8+D8` | 64 | 224 |
| `D_12+D_5` | `D12+D5` | 16 | 304 |
| `D_16+<-4>` | `<-4>+D16` | 16 | 480 |
| `E_7+E_7+A_3` | `A3+E7+E7` | 16 | 264 |
| `E_8+E_8+<-4>` | `<-4>+E8+E8` | 4 | 480 |
| `E_8+D_9` | `D9+E8` | 4 | 384 |
| `D_17` | `D17` | 4 | 544 |

The nine pairs (`|det|`, number of vectors of norm -2) are pairwise different, so the nine models are pairwise non-isometric.

Degree two (fixture field `degree_two_polarized_k3.type_ii_root_types`, as corrected, see D-9): `D16+A1`, `E8+E8+A1`, `A17`, `E7+D10`, for the published `D_16+A_1`, `2E_8+A_1`, `A_17`, `E_7+D_10`. The label is the value of the provider's `norm_two_root_types()`, whose documented contract (`sage_extensions/categories/lattices.py:10215-10251` at `8e99cb6`) is: the type of the root system of norm-two vectors of an even definite lattice, components joined by `+`, `E` before `D` before `A`, decreasing rank within one letter.

**D-5. Reflective vectors of a quotient (derivation; the test author re-establishes it).** Let `Q` be in `G(k)`, `k = 1` or `2`, so `Q` is even, negative definite, and `Q^vee/Q` is cyclic of order `2k` with the discriminant form of `<-2k>`. Let `v` in `Q` be primitive with `(v,v) = -n` and `(v,Q) = dZ`. Then `v/d` is in `Q^vee` and has order `d` modulo `Q`, so `d` divides `2k`; `d` divides `n`; and `R_v(Q) = Q` exactly when `n` divides `2d`.

- `k = 1`: `d = 1` gives `n = 2`. `d = 2` gives `n` in `{2, 4}` and `v/2` of order 2 in `Q^vee/Q`, whose norm is `-1/2` modulo `2Z`; `-n/4 = -1/2` forces `n = 2`. So `Phi(Q)` is the set of vectors of norm -2, and the generalised type is the root sublattice `R` of ksba.tex:263.
- `k = 2`: `d = 1` gives `n = 2`. `d = 2` gives `n` in `{2, 4}` and `v/2` of order 2, whose norm is `-1` modulo `2Z` (twice the generator `g` with `q(g) = -1/4`); so `n = 4`. `d = 4` gives `n` in `{4, 8}` and `v/4` a generator, of norm `-1/4` modulo `2Z`; `-n/16 = -1/4` modulo 2 forces `n = 4`. So `Phi(Q)` is the set of vectors of norm -2 together with the vectors `v` of norm -4 with `v/2` in `Q^vee`. A vector of norm -4 is primitive, because `Q` is even and has no vector of norm -1.

A check may therefore enumerate `Phi(Q)` as: all vectors of norm -2, and the vectors of norm -4 of the sublattice `Q cap 2 Q^vee`. The definition of D-3 remains the authority; a check that uses this description cites this derivation and its reviewer verifies it.

**D-6. What certifies a classification.** Let `E_1, ..., E_n` be planes of `Lambda_{2k}` (`n = 4` for `k = 1`, `n = 9` for `k = 2`) such that (i) each is a primitive totally isotropic sublattice of rank 2, and (ii) the types of `Q(E_1), ..., Q(E_n)` (root type for `k = 1`, generalised type for `k = 2`) are pairwise different and are exactly the `n` published types. Then the `E_i` are one plane of each class: different types give non-isometric quotients, hence different classes by D-3; and the published number of classes is `n`. No search, mass computation or pairwise isometry test of ambient planes is part of this argument.

**D-7. The public calls.** With the frozen consumer `tests/acceptance/consumer.py` (lines 161-231) and `L = lattice(_lambda_2k(k))`:

- classification: `isotropic_classes(L, 2)`, that is `tuple(sublattice_category().primitive_marking_classes(totally_isotropic_source(2), L))`: one marked lattice per class;
- a plane from coordinates: `marked_sublattice(L, [element(L, r_1), element(L, r_2)])`; its sublattice: `sublattice_of(marked)`; coordinates of a returned plane: `coordinates(marked.arrow()(g))` for `g` in `basis(marked.arrow().domain())`;
- quotient: `sublattice_of(marked).isotropic_reduction()`; degree-two label: `.norm_two_root_types()`;
- transporter question: `isomorphisms(sublattice_category(), m, m')`, with `.is_empty()`, `.an_element()` and `.an_element_in(H)`; the ambient isometry of an isomorphism is `underlying_isometry(iso)`; its integer matrix is `rows_of(...)`;
- stabilizer: `L.O().isotropic_stabilizer_generators(P)` with `P` the plane as an isotropic subobject of `L` (provider `sage_extensions/categories/lattice_morphisms.py:5718` and `isotropic_orbits.py:2121-2131` at `8e99cb6`; it is the marked-lattice automorphism question `automorphism_group_generators` of the port for the plane). `P` is `sublattice_of(marked)`; if the operation does not accept that object, `P` is `L.primitive_isotropic_subobject(v_1, v_2)`, the form that the port's dispatch constructs (`src/sage_indefinite_port/indefinite/marked_lattices.py:3857`). Both name the same plane and the same operation;
- splitting along a subgroup: `L.O().split_orbit(marked, H)` (provider `lattice_morphisms.py:5078`).

**D-8. Eichler transvection.** For `e` isotropic in `L` and `a` in `L` with `(a,e) = 0`, `t(e,a)(x) = x - (a,x) e + (e,x) a - (1/2)(a,a)(e,x) e`. It is an integral isometry of an even lattice `L` with inverse `t(e,-a)`. A check verifies both statements by integer arithmetic on the matrices and relies on no citation for them.

**D-9. The fixture correction.** On 2026-12-19 three strings of `tests/fixtures/k3_modular_strata.json`, `degree_two_polarized_k3.type_ii_root_types`, were changed in component order only: `A1+D16 -> D16+A1`, `A1+E8+E8 -> E8+E8+A1`, `D10+E7 -> E7+D10` (`A17` unchanged); the reason and the chronology are in `references/k3-degree-two-label-normalization.md` (reason recorded at 07:24:13Z, fixture edited at 07:24:24Z; SHA-256 after: `2473dd9c4894adceea3227348538d67588bdd3269a66183ff794702d0795f955`). The fixture's other consumer, `tests/acceptance/test_vector_orbits.sage:87`, reads only `k3_unimodular_lattice.tested_represented_norms` and is unaffected. The rule for such a correction is AGENTS.md, *Tests and acceptance*: "A legitimate fixture/API correction goes through #33 with its reason recorded before the change"; #95 ("Frozen-fixture corrections pending") lists the corrections on which the full-corpus certification runs.

**D-10. The whole-group case at the provider.** `Mor.an_element_in(H)` of a core homset of marked lattices is documented in the consumer as "An isomorphism of marked lattices whose isometry lies in the subgroup, or None" (`consumer.py:229-231`). At provider `8e99cb6`, `_apex_isomorphism_in_subgroup` (`src/sage_extensions/categories/abstract_categories/cat.py:1484-1503`) always forms the left cosets of `H` in its supergroup; when `H` is the ambient group object `L.O()` itself, which is not an object of the category of subgroups, it raises the assertion quoted above. Reproduced on a small lattice at `349284f4` / `8e99cb6` (1.8 s): `L = U + <-2>` with Gram `[[0,1,0],[1,0,0],[0,0,-2]]` and basis `e, f, g`; for the marked sublattices `<e>` and `<f>`, `.is_empty()` is `False`, `.an_element()` returns an isomorphism and `.an_element_in(L.O())` raises; for `<e>` and `<g>`, `.is_empty()` is `True` and `.an_element_in(L.O())` returns `None`. On the definite lattice with Gram `[[2,0],[0,2]]` the whole-group call already returns an isomorphism. The owner of the marked-lattice question interface, including "subgroup-restricted witness methods", is the open issue [sage-extensions#58](https://github.com/dzackgarza/sage-extensions/issues/58); no provider issue records this defect.

## Decisions

Each decision is a requirement of this specification. "Default" marks a choice among equally valid options, made here so that no later role decides it. "Inferred" marks a choice of the planner that is not a sentence of #83, the audit or the repair contract.

- **DEC-1 (no new surface).** No public function, option, result type, label metadata on returned objects, rejection against published labels or packaged data is added to the port. The only behaviour that changes for a caller is at the provider (DEC-9). The new files of the port are one specimen record, one test module, budget entries, and edits of two reference documents.
- **DEC-2 (specimen record).** The checks act on planes loaded from one committed file, `tests/specimens/k3_type_ii_planes.json` (default path; it is outside the frozen `tests/fixtures/`). Content: for each degree, the Gram matrix of D-1 and an ordered list of planes, each plane two integer vectors of length 21 in the frozen basis; and a provenance object with the port commit, the provider commit, the Sage version, the date and the command that produced the list. The position of a plane in its list is its *class index* (`class_0`, ...). The record carries no label, type or other expected value: it is input data under test. It is written once by the independent test author, from one execution of the public classification per degree (one command per degree) with the coordinates read as D-7 states.
- **DEC-3 (fallback for the record; inferred).** If a recording command does not finish within the command limit of the author's environment, that is a finding of the unit and the method changes: the affected degree's planes are written down directly as `<b_0, w>` with `w` an explicit primitive isotropic vector of the complement `U + 2E8(-1) + <-2k>` spanned by `b_2, ..., b_20`, chosen by the test author so that the types of D-4 are realised. Such a record needs no classification run; the checks below apply to it unchanged, and the link to the public operation is User Story 6 in both cases.
- **DEC-4 (type assignment is a certificate, not an oracle).** The test module holds, for each degree, an assignment `class index -> published type` (fixture spelling of D-4). The authority of the expected result is the published list; which plane carries which type is not published and depends on the order of the record. Each per-class node verifies its entry of the assignment by computation (User Stories 1 and 2), and one node per degree verifies that the assignment is a bijection onto the fixture's list. An assignment entry that a per-class node does not confirm fails that node; the test author corrects a wrong entry only by redoing the computation, never by reading an output of the port's classifier as a label.
- **DEC-5 (degree two by root type; inferred).** In degree two the per-class check compares `norm_two_root_types()` of the quotient with the assigned label; no model isometry is required, because by D-5 the generalised type is the root sublattice and the published label is its root type.
- **DEC-6 (degree four by exact model isometry).** In degree four the per-class check computes `S = Span(Phi(Q))` from the definition of D-3 (D-5 permitted), constructs the model of the assigned type from Cartan matrices as D-4 states, and exhibits an integer matrix `T` with `|det T| = 1` and `T^t G_S T = G_model`, where `G_S` is the Gram matrix of a basis of `S`. How `T` is found is free; it is evidence by its verification. A component label of a reflective root system (in particular a `C_n` label), the determinant alone, or the quotient `Q` itself in place of `S`, is not the comparison.
- **DEC-7 (transport and stabilizer checks on every class; inferred multiplicity).** #83 asks for "integral stabilizer/transport data"; `repair.md`, step 3, asks for a positive witness, a negative witness and the stabilizer family. The planner fixes one positive transporter node, one negative node and one stabilizer node per class (13 classes), so that no class that #83 names is left to a sample. The multiplicity is the planner's, not a sentence of #83. Order (default): `class_0` of each degree first, the specimens of the earlier record; then the other classes. A node that does not finish within its budget is a finding of its unit, answered by a smaller witness on the same plane (a different Eichler move, DEC-8) or a change of method, never by dropping the class or weakening an assertion.
- **DEC-8 (Eichler move; default).** The positive transporter of a class uses the plane `E` and its image `E' = t(e,a)(E)` with `(e,a)` the first pair of the list `(b_0,b_2), (b_0,b_3), (b_1,b_2), (b_1,b_3), (b_2,b_0), (b_2,b_1), (b_3,b_0), (b_3,b_1)` for which `E' != E` as sublattices. If no pair of the list moves the plane, the test author extends the list by pairs `(b_i, a)` with `a` a basis vector orthogonal to `b_i`, `i` in `{0,1,2,3}`, and records the pair used in the node's parameters.
- **DEC-9 (the whole-group case is repaired at the provider).** The port adds no workaround. The defect of D-10 is reported on sage-extensions#58 with the input contract, the failed consumer and the exact provider revision (AGENTS.md, *Source-faithful implementation*: "A defect in a generic research operation is reported at its research issue with the input contract, failed consumer and exact provider revision"), and the repair is work in `dzackgarza/sage-extensions` on its `main`, with its own independent test author, implementer and reviewer. It is not a pull request to any third party. Contract after the repair: for a core homset `M` of marked lattices with ambient lattice `L` and `G = L.O()` the ambient group object, `M.an_element_in(G)` returns an isomorphism of `M` when `M` is non-empty (the witness of `M.an_element()`: every witness lies in `G`, so no coset construction is needed) and `None` when `M` is empty; it does not raise. For a proper subgroup object `H` the existing behaviour is unchanged.
- **DEC-10 (review records on the issues; closes design-review finding D1).** Reviews are recorded in the issue history (CONTRIBUTING.md, *Requirements applying to every test*, closing paragraph, CONTRIBUTING.md:74: "Reviews can be recorded in the existing review/issue history; this rule does not require a new tracking service or form"). The review of the checks is one comment per reviewed node family on #83. For the fixture correction of D-9 there are three records: (a) a comment on #33 that is the amendment: the reason, the three string changes, the source lines ksba.tex:252-264 and the provider label contract of D-4, and the locator of `references/k3-degree-two-label-normalization.md`; (b) a comment on #95 with the result of a fresh independent review of the correction (User Story 5); (c) one checked line added to the list "Frozen-fixture corrections pending" in the body of #95 that names the fixture field and links (a) and (b). The earlier review file cannot be inspected and is not cited as the acceptance.
- **DEC-11 (stabilizer checks certify membership; closes D2).** The stabilizer node certifies that every returned generator is an element of the stabilizer of the plane. It does not certify that the family generates the stabilizer. Generation is the obligation of the operation's owner: the port's plane stabilizer route was delivered under #18 (closed 2026-12-19; `specs/018-indefinite-eichler-recursion/spec.md`, FR-003: "integral stabilizers ... through the public lattice objects"), with #70 the owner of the line case and #78 (open) the owner of the v1 exact-stabilizer witnesses. This feature changes no generator algorithm. So that the limit is on record at the open owner, the review comment of the stabilizer family on #83 states it, and one comment on #78 names the K3 plane stabilizer families as membership-checked only under #83.
- **DEC-12 (budgets; closes D3).** Every node that this feature adds to the port has, before it lands, its derived time budget: the theory under `references/complexity/`, the model under `ci/test_budget_models/` and the entry of `ci/test_budgets.json` (AGENTS.md, *Tests and acceptance*: "a new or changed test gets its budget there before it lands"; `references/complexity/README.md`: the plugin "refuses a collected node without an entry"). A budget is derived, not read off a measured runtime. Precedent compared (design review 1 of run 75721647, finding F1): #93 added its `tests/test_*.py` nodes with no model and no entry (`specs/093-classical-polarization-indices/plan.md:30` and `spec.md:258` at `4bc6e807`: the table and the plugin cover `tests/acceptance` only, and `just test-node` runs `ci.one_node` without the plugin). This feature does not follow that precedent, because its nodes do not stay under `just test-node` alone: User Story 6, scenario 2, executes every node of DEC-15 in one Acceptance workflow run, whose recipe `ci-acceptance` runs `ci/pytest_batches.py` with `-p ci.test_budgets` (`justfile:145`, `ci/pytest_batches.py:44` at `4bc6e807`), and that plugin raises a usage error for a collected node without an entry (`ci/test_budgets.py:51-53`). Each node therefore gets its entry in the unit that adds it, not in the unit of User Story 6. The provider check follows the provider repository's own rules.
- **DEC-13 (reference documents cite committed locators).** `references/k3-type-ii-boundaries.md` and `references/k3-degree-two-label-normalization.md` are corrected so that no acceptance statement in them rests on a `.scratch` path, a `.ultramath` path or the private file `.specify/workflows/runs/2780cc4a/contribution-review-1.md`: each such statement is replaced by the locator of the committed node that now establishes it and the URL of its review comment, or is marked as the earlier run's unreviewed diagnostic. The mathematical content of "Proved dispatch domain" and "Separation and exhaustiveness" is kept.
- **DEC-14 (order of evidence).** The checks of User Stories 1 to 4 are established on single planes and pairs from the record, one node at a time. The execution at one published pair, and the link between the record and a fresh call of the public operation, are the last units of the work, and nothing depends on them (owner: "running the full test suite from the fixtures from the upstream repos in order to guarantee parity is a long-tail issue that needs to come far after the actual full set of code is actually written").
- **DEC-15 (names; default).** Test module: `tests/test_oracle_k3_type_ii_classes.py`. Nodes: `test_recorded_plane_is_primitive_isotropic`, `test_degree_two_quotient_root_type`, `test_degree_two_types_are_the_four_published`, `test_degree_four_generalised_type_is_the_published_model`, `test_degree_four_types_are_the_nine_published`, `test_transporter_to_eichler_image`, `test_planes_of_different_types_are_not_isomorphic`, `test_stabilizer_generators_preserve_the_plane`, `test_fresh_classification_matches_the_record`. Parameter ids: `degree_2-class_0` to `degree_2-class_3`, `degree_4-class_0` to `degree_4-class_8` for nodes over both degrees; `class_i` for nodes of one degree; `degree_2`, `degree_4` for the last node. The test author may rename a node only together with every locator that cites it. How the assertions of one node are distributed over further nodes is fixed by the plan; an overrun changes the partition or the method, never an assertion.

## User Scenarios & Testing *(mandatory)*

The user is the owner, working in a Sage session with the provider and the port installed. There is no screen: each action below is a call or a command, with its result. The caller's journey is the same before and after this feature: `planes = isotropic_classes(L, 2)` (minutes; it is the classification itself), then per plane the quotient and its type, then transporter, stabilizer and splitting questions on a plane or a pair. Nothing is configured, stored or deferred. The checks are evidence beside the call, not a step in it; each acts on one plane or one pair loaded from the record of DEC-2 and never repeats the classification.

### User Story 1 - Each degree-two class is identified with its published curve (Priority: P1)

The user reduces a returned degree-two plane and reads its root type. The prediction is that the four planes are one of each of the four curves of `F_2`.

**Why this priority**: #83: "the complete published degree-two component classification and its root types"; the frozen assertion compares the sorted list of labels only, and says neither which plane carries which type nor that the recorded vectors are planes.

**Independent Test**: `just test-node 'tests/test_oracle_k3_type_ii_classes.py::test_degree_two_quotient_root_type[class_0]'` (and `class_1` to `class_3`), and `...::test_degree_two_types_are_the_four_published`.

**Acceptance Scenarios**:

1. **Given** the two recorded vectors of a degree-two class, **When** the node `test_recorded_plane_is_primitive_isotropic[degree_2-class_i]` evaluates them with the Gram matrix of D-1, **Then** the three pairings are zero, the 2 x 21 coordinate matrix has rank 2 and its 2 x 2 minors have greatest common divisor 1.
2. **Given** the plane of class `i` built by `marked_sublattice`, **When** the check forms `Q = sublattice_of(marked).isotropic_reduction()`, **Then** `Q` has rank 17, is negative definite and even, `|det Q| = 2`, and `Q.norm_two_root_types()` equals the label that the assignment of DEC-4 gives to class `i`.
3. **Given** the degree-two assignment, **When** `test_degree_two_types_are_the_four_published` compares it with the fixture, **Then** the assigned labels are pairwise different and, sorted, equal the sorted fixture list `degree_two_polarized_k3.type_ii_root_types`; with scenarios 1 and 2 for the four classes and D-6, the four recorded planes are one plane of each class.

---

### User Story 2 - Each degree-four class is identified with its published generalised type (Priority: P1)

The user reduces a returned degree-four plane and wants the published name of its curve. The prediction is that the nine planes carry the nine generalised types of Scattone's list, including the three with a `<-4>` summand.

**Why this priority**: this is the audit's finding: the frozen degree-four assertion is a count, and the norm-two root type cannot see the `<-4>` summands.

**Independent Test**: `just test-node 'tests/test_oracle_k3_type_ii_classes.py::test_degree_four_generalised_type_is_the_published_model[class_3]'` (one node per class, each in its own process), and `...::test_degree_four_types_are_the_nine_published`.

**Acceptance Scenarios**:

1. **Given** the two recorded vectors of a degree-four class, **When** `test_recorded_plane_is_primitive_isotropic[degree_4-class_i]` evaluates them, **Then** the assertions of User Story 1, scenario 1, hold.
2. **Given** the quotient `Q` of class `i`, **Then** `Q` has rank 17, is negative definite and even, and `|det Q| = 4`.
3. **Given** `Q`, **When** the check computes `Phi(Q)` and a basis of `S = Span(Phi(Q))`, **Then** every vector used is primitive in `Q`, has negative norm and satisfies `2 (v,w)/(v,v) in Z` for every `w` of a basis of `Q`; `S` has rank 17; and the check either uses the definition directly or cites D-5 for its enumeration.
4. **Given** `S` and the model of the type that the assignment gives to class `i`, built as D-4 states, **When** the check exhibits `T` (DEC-6), **Then** `T` is an integer matrix with `|det T| = 1` and `T^t G_S T = G_model`; for the three types with a `<-4>` summand the model contains the block `[-4]` and the isometry is onto the whole model.
5. **Given** the degree-four assignment, **When** `test_degree_four_types_are_the_nine_published` examines it, **Then** the assigned labels are pairwise different and, sorted, equal the sorted fixture list `degree_four_polarized_k3.type_ii_generalised_types`; the nine models have the determinants and numbers of vectors of norm -2 of the table of D-4, computed by the node from its own models, and these nine pairs are pairwise different; with scenarios 1 to 4 for the nine classes and D-6, the nine recorded planes are one plane of each class.

---

### User Story 3 - Planes of one class are carried onto each other, planes of different classes are not, and stabilizer generators stabilize (Priority: P1)

The user asks for an isometry between two planes of one class, asks the same question for two planes of different classes, and asks for the stabilizer of a plane and for the splitting of its class along the whole group.

**Why this priority**: #83, "Done when": "integral stabilizer/transport data"; `repair.md`, acceptance step 3.

**Independent Test**: `just test-node 'tests/test_oracle_k3_type_ii_classes.py::test_transporter_to_eichler_image[degree_4-class_0]'`, `...::test_planes_of_different_types_are_not_isomorphic[degree_4-class_0]`, `...::test_stabilizer_generators_preserve_the_plane[degree_4-class_0]`, and the same for each other class of each degree (DEC-7).

**Acceptance Scenarios**:

1. **Positive transporter.** **Given** the plane `E` of a class and the Eichler move of DEC-8, **When** the check verifies the move, **Then** the matrix of `t(e,a)` and the matrix of `t(e,-a)` are integral, their product is the identity, `t(e,a)` preserves the Gram matrix of D-1, and `E' = t(e,a)(E)` differs from `E` as a sublattice. **When** the user asks `isomorphisms(sublattice_category(), m, m').an_element()` for the marked planes of `E` and `E'`, **Then** it returns an isomorphism whose ambient isometry `g` has an integer matrix with integer inverse, preserves the Gram matrix, and satisfies `g(E) = E'` as sublattices (equal saturated integer spans).
2. **The same question restricted to the whole group.** **Given** the same pair, **When** the user asks `.an_element_in(L.O())`, **Then** it returns an isomorphism (not `None`, no exception) whose ambient isometry has the properties of scenario 1. This assertion holds from the provider revision that contains the repair of User Story 4; in the task list that repair is a prerequisite of the unit that lands this assertion.
3. **Negative decision.** **Given** the plane of class `i` and the plane of class `i+1` (cyclically within the degree; default pairing, so that every class occurs), **When** the user asks `isomorphisms(sublattice_category(), m_i, m_{i+1}).is_empty()`, **Then** the answer is `True`, and `.an_element_in(L.O())` is `None` from the provider revision of scenario 2. The node asserts first that the two assigned types differ and cites the per-class nodes of User Story 1 or 2 that establish the two types; the reason recorded for the negative decision is the different type (D-3), not the empty search.
4. **Stabilizer membership.** **Given** the plane `E` of a class, **When** the user asks `L.O().isotropic_stabilizer_generators(P)` (D-7), **Then** the family is non-empty and every generator has an integer matrix with integer inverse, preserves the Gram matrix, and carries `E` onto `E` as a sublattice, and so does its inverse. The node states in its docstring that it certifies membership and not generation (DEC-11).
5. **Whole-group splitting.** **Given** the plane of a class, **When** the user asks `L.O().split_orbit(m, L.O())`, **Then** the result has exactly one element and its plane equals `E` as a sublattice.

---

### User Story 4 - The restricted witness question accepts the whole group (Priority: P1, provider)

A caller of the provider restricts a marked-lattice isomorphism question to a group and passes the whole orthogonal group. The prediction is the unrestricted answer.

**Why this priority**: the operation is the one that `repair.md`, step 3, names (`Isom(...).an_element_in`); today it raises. The repair is in `dzackgarza/sage-extensions`; User Story 3, scenarios 2 and 3, consume it.

**Independent Test**: in `dzackgarza/sage-extensions`, one independently authored node on `L = U + <-2>` of D-10 (seconds), named and placed by that repository's test author under that repository's rules.

**Acceptance Scenarios**:

1. **Given** `L = U + <-2>` with basis `e, f, g` and the marked sublattices `<e>` and `<f>`, **When** the caller asks `.an_element_in(L.O())`, **Then** it returns an isomorphism whose ambient isometry is an integral isometry of `L` with integral inverse carrying `<e>` onto `<f>`. Independent ground for existence: the map `e -> f, f -> e, g -> g` preserves the Gram matrix of D-10.
2. **Given** `<e>` and `<g>`, **When** the caller asks `.an_element_in(L.O())`, **Then** it returns `None`. Independent ground: `e` has norm 0 and `g` has norm -2, and an isometry preserves norms.
3. **Given** a proper subgroup object `H` for which the provider's existing tests assert `an_element_in(H)` (`tests/lattices/test_congruence_subgroups.sage:41-42`, `tests/lattices/test_congruence_vector_stabilizers.sage:91` at `8e99cb6`), **Then** those assertions hold unchanged after the repair.
4. **Given** the defect, **Then** a comment on sage-extensions#58 states the input contract of DEC-9, the failed consumer (this feature, with the specimen of D-10 and the rank-21 call of User Story 3) and the provider revision `8e99cb6a672787d1c53a577f8567da3ebc5a0720`, and the repair's commit on the provider's `main` is linked from that comment.

---

### User Story 5 - Every check and the fixture correction have an attributable independent review (Priority: P1)

A reviewer who neither wrote the checks nor implemented the dispatch (run `2780cc4a`) or the provider repair reviews each node family and its cited sources and tries to falsify each assertion. A second review covers the fixture correction of D-9.

**Why this priority**: CONTRIBUTING.md: "A test lacking current independent review may be run as a diagnostic but must not support a mathematical correctness or completion claim"; #83: "independently justified published expectations".

**Independent Test**: a reader opens the section "Review record" of `references/k3-type-ii-boundaries.md`, follows each URL to a comment on #83, #95 or #33, and finds there what the scenarios state.

**Acceptance Scenarios**:

1. **Given** the nodes of User Stories 1 and 2, **When** the reviewer opens main.tex:270-296 and ksba.tex:252-264, checks D-5 and D-6, recomputes for at least the three `<-4>` classes and one other class the set `Phi(Q)` and the isometry onto the model by a route other than the test's, and checks that the models are built from Cartan matrices and not from any output of the port, and accepts the remaining five degree-four classes and the four degree-two classes on that general argument (D-5, D-6, models from Cartan matrices, each node's `T` verified by integer arithmetic; CONTRIBUTING.md, "A single genuinely general argument can cover a parameterized family"), stating so in the record, **Then** a comment on #83 records, per node: the node, the port and provider revisions, the test author, the distinct reviewer, the reasoning or reproduced result, the date and the decision.
2. **Given** the nodes of User Story 3, **When** the reviewer checks that the positive witness is verified by arithmetic in both directions, that the negative decision rests on the differing type, that the stabilizer node claims membership only, and that the whole-group assertions are present, **Then** a comment on #83 records the same items and states the limit of DEC-11; and a comment on #78 names the K3 plane stabilizer families as membership-checked only.
3. **Given** the fixture correction of D-9, **When** a reviewer distinct from the author of the correction compares the three changed strings with ksba.tex:263 and with the provider label contract of D-4 and confirms by a structural comparison of the fixture at the commits before and after the correction that exactly the three paths `degree_two_polarized_k3.type_ii_root_types[0]`, `[1]`, `[3]` changed, **Then** the three records of DEC-10 exist: the amendment comment on #33, the review comment on #95 (reviewer, source lines, method, date, decision, and the statement that `tests/acceptance/test_vector_orbits.sage:87` reads only `tested_represented_norms`), and the checked line in the body of #95.
4. **Given** a rejected assertion, **Then** it returns to its author and is corrected before the family supports any claim; the review record lists only accepted nodes as accepted.

---

### User Story 6 - Everything holds at one published pair, and the record matches a fresh classification (Priority: P2, long tail)

The user wants one recorded execution, in the CI environment, in which the two unchanged frozen nodes and every node of this feature pass at one published port revision and one provider revision, and wants to know that the recorded planes are the classes that a fresh public call returns.

**Why this priority**: #83: "Both original frozen assertions complete correctly at one published port/provider pair". It is last by DEC-14; no other story depends on it.

**Independent Test**: a reader opens the section "Published-pair execution" of `references/k3-type-ii-boundaries.md`, follows the run URL, and can rerun any listed node with `just test-node` in `ghcr.io/dzackgarza/sage:develop` at the recorded revisions.

**Acceptance Scenarios**:

1. **Fresh call against the record.** **Given** the published pair, **When** `test_fresh_classification_matches_the_record[degree_2]` and `[degree_4]` each make the public call `isotropic_classes(L, 2)` once, **Then** the number of returned planes is 4, respectively 9, and there is a bijection between the returned planes and the recorded classes under which each returned plane either equals its recorded plane as a sublattice or has the type of that class (root type in degree two; generalised type by exact model isometry in degree four, one class at a time).
2. **One execution.** **Given** the published `main` commit of the port that contains the record, the test module with its budgets and accepted reviews, and the provider commit on the provider's `main` that contains the repair of User Story 4, **When** one Acceptance workflow run on the research image executes `tests/acceptance/test_boundaries.sage::test_degree_two_k3_type_ii_components_and_root_types`, `tests/acceptance/test_boundaries.sage::test_degree_four_k3_has_nine_type_ii_components` and every node of DEC-15, **Then** each passes, with no skip, expected failure, changed assertion or changed fixture.
3. **The record of it.** **Given** that run, **Then** `references/k3-type-ii-boundaries.md`, section "Published-pair execution", states the run URL, the port commit, the provider commit, the image reference and Sage version, the SHA-256 of `tests/fixtures/k3_modular_strata.json`, and per node its outcome; a node that did not finish is recorded as unfinished, with no claim, and the story is then not complete; a comment on #83 links the section.

---

### Edge Cases

- **A recorded pair that is not a plane.** If the two vectors are not isotropic, not orthogonal, dependent or not primitive, `test_recorded_plane_is_primitive_isotropic` fails for that class and names the failed property; no other node of that class supports a claim.
- **Two recorded planes of one type, or a type outside the published list.** The per-class node of the wrongly assigned class fails (the model isometry does not exist, or the label differs), or the bijection node fails; the classification claim of D-6 is then not established. Nothing in production rejects or relabels a plane (DEC-1).
- **A quotient whose norm-two roots have rank below 17.** This is the ordinary case of the three `<-4>` types (rank 16); the degree-four check uses `Span(Phi(Q))`, not the root sublattice.
- **A reflective root system labelled `C_n`.** The lattice spanned is the `D_n` lattice of the published type; the check compares lattices by isometry, not labels (DEC-6).
- **An Eichler move that fixes the plane.** The next pair of DEC-8 is used; the node records the pair.
- **An empty homset.** `.is_empty()` is `True`, `.an_element_in(L.O())` is `None` (DEC-9); `.an_element()` on an empty homset raises `ValueError` at `8e99cb6` and no check calls it there.
- **A computation that does not finish.** #83: "a timeout establishes neither an answer nor a correctness failure". The node is unfinished; its unit changes the witness or the method (DEC-7) and no negative or positive claim is recorded.
- **The provider repair not yet on the provider's `main`.** User Stories 1 and 2 and scenarios 1, 4 and 5 of User Story 3 need no provider change; scenarios 2 and 3 of User Story 3 (the `an_element_in` assertions) have the repair as a prerequisite in the task list.
- **The published pair moves.** A later commit of either repository does not invalidate the record of User Story 6, which names its two revisions; the periodic re-review of CONTRIBUTING.md applies to the nodes as to every test.
- **Lattices other than `Lambda_2` and `Lambda_4`.** Out of scope here; see *Out of scope, with owner*.

## Requirements *(mandatory)*

### Functional Requirements

- **FR-001**: The two frozen nodes `tests/acceptance/test_boundaries.sage::test_degree_two_k3_type_ii_components_and_root_types` and `::test_degree_four_k3_has_nine_type_ii_components` pass unchanged through the unchanged public consumer of D-7. No file under `tests/acceptance/` or `tests/fixtures/` is edited by this feature, and no published expectation is changed.
- **FR-002**: The specimen record of DEC-2 (or DEC-3) is committed, written by the independent test author, and contains four degree-two and nine degree-four planes and its provenance, and no expected value.
- **FR-003**: Each recorded pair of vectors spans a primitive totally isotropic plane of `Lambda_{2k}`, checked as User Story 1, scenario 1, states.
- **FR-004**: Each of the four degree-two quotients has rank 17, `|det| = 2` and the assigned published root type, and the four assigned types are the four published types once each (User Story 1).
- **FR-005**: For each of the nine degree-four quotients, `Span(Phi(Q))` is isometric, by an exhibited and verified integral isometry, to the independently constructed model of the assigned published generalised type, the three `<-4>` types being matched with their `<-4>` summand; the nine assigned types are the nine published types once each, and the nine models are pairwise non-isometric by the invariants of D-4 (User Story 2).
- **FR-006**: For each class of each degree: a positive transporter between the plane and an Eichler image, verified by integer arithmetic, unrestricted and restricted to the whole group; a negative decision against the plane of another class, justified by the differing type; the stabilizer family verified for membership; and the whole-group splitting equal to the class itself (User Story 3, with the multiplicity and order of DEC-7).
- **FR-007**: The provider's `an_element_in` meets the contract of DEC-9, with an independently authored and independently reviewed check on the specimen of D-10, delivered on the `main` of `dzackgarza/sage-extensions`; the defect and the repair are recorded on sage-extensions#58 (User Story 4). No pull request to a third-party repository is opened, and the port contains no workaround.
- **FR-008**: The checks of FR-002 to FR-006 are written by one independent test author who implemented neither the dispatch of run `2780cc4a` nor the provider repair. The module docstring and each node cite the definitions of this specification by their source locators (D-1 to D-8) for their inputs and asserted results.
- **FR-009**: Every node of FR-003 to FR-006 has an accepted independent review by a reviewer distinct from the test author and from the implementers, recorded on #83 as User Story 5 states; the limit of DEC-11 is recorded on #83 and on #78.
- **FR-010**: The fixture correction of D-9 has the three records of DEC-10 on #33 and #95, from a fresh independent review (User Story 5, scenario 3).
- **FR-011**: Every node added to the port has its derived budget before it lands (DEC-12).
- **FR-012**: `references/k3-type-ii-boundaries.md` and `references/k3-degree-two-label-normalization.md` are corrected as DEC-13 states, and `references/k3-type-ii-boundaries.md` gains the sections "Review record" (per reviewed node family: the URL of the review comment, the reviewed commit, the decision) and "Published-pair execution".
- **FR-013**: The link between the record and a fresh call of the public operation, and one execution of both frozen nodes and every node of this feature at one published port revision and one provider revision in the CI environment, are established and recorded as User Story 6 states.
- **FR-014**: The units of FR-013 are the last units of the work; no other unit has them as a prerequisite (DEC-14).
- **FR-015**: The production dispatch of `repair.md` is not changed by this feature. If a check of FR-003 to FR-006 fails on a plane that the public operation returned, that is a defect of the operation at its owner (#83 for the dispatch, the provider issue for a provider operation): it is recorded there with the failing node, and the check is not weakened.

### Key Entities

- **Degree**: 2 or 4 (`k = 1` or `2`), with its lattice `Lambda_{2k}` in the frozen basis (D-1).
- **Plane**: two integer vectors of length 21 spanning a primitive totally isotropic sublattice; identified in the record by degree and class index.
- **Quotient**: `E^perp/E` of a plane (D-2).
- **Type**: the root type of a degree-two quotient; the generalised type `Span(Phi(Q))` of a degree-four quotient; one of the published types of D-4.
- **Model**: the block-diagonal lattice of a published type (D-4).
- **Assignment**: the map class index -> published type of a degree (DEC-4).
- **Specimen record**: `tests/specimens/k3_type_ii_planes.json` (DEC-2).
- **Transporter**: an integral isometry of `Lambda_{2k}` carrying one plane onto another; **stabilizer family**: the generators returned for a plane.
- **Review record**: a comment on #83, #95 or #33 and its line in the reference document (DEC-10, FR-012).
- **Published pair**: one commit on the port's `main` and one commit on the provider's `main`, with the Acceptance run that executed the nodes (User Story 6).

## Success Criteria *(mandatory)*

### Measurable Outcomes

- **SC-001**: The owner makes the unchanged public call for `Lambda_2` and `Lambda_4` and obtains four and nine planes; the two frozen nodes pass unchanged.
- **SC-002**: For each of the 13 classes the owner can run one node on one recorded plane that identifies its quotient with one published type; the four degree-two types and the nine degree-four generalised types, the three with `<-4>` included, each occur once.
- **SC-003**: For each class the owner obtains a verified integral transporter to a moved copy of the plane, both unrestricted and restricted to the whole group, a negative decision against a plane of another class that is justified by the differing type, and a stabilizer family every member of which is verified to stabilize the plane.
- **SC-004**: Asking the restricted witness question with the whole orthogonal group returns the unrestricted answer instead of raising.
- **SC-005**: Every one of these nodes, and the degree-two label correction of the frozen fixture, has an accepted, attributable independent review that the owner can open from the reference document or from #95.
- **SC-006**: One record shows both frozen nodes and all nodes of this feature passing at one published port revision and one provider revision in the CI environment, with the recorded planes matched to a fresh classification.

## Coverage of the clarification taxonomy

Each category of the `speckit-clarify` taxonomy is answered here from the sources; no question is open.

| Category | Answer |
| --- | --- |
| Functional scope and behaviour | Goals and success criteria: SC-001 to SC-006. Out of scope: section below. Roles: the owner as caller and reader; independent test author, reviewers, provider test author and implementer, the operator of the published-pair run (FR-007 to FR-010, FR-013). |
| Domain and data model | Key Entities; D-1 to D-10. Identity: a plane by degree and class index; a node by its pytest id; a type by its fixture label. Lifecycle: the record is written once (DEC-2); nothing persists in the package (DEC-1). Scale: 2 lattices of rank 21, 13 planes, 9 models of rank 17. |
| Interaction and flow | The caller's journey is the unchanged calls of D-7; the evidence is reached by `just test-node` and the reference document (User Stories 1 to 6). No screen. Error and empty states: Edge Cases (a failing node names the class and the failed property; an empty homset answers `True` / `None`). Accessibility and localization: not applicable (no interface is added). |
| Non-functional attributes | None is required by #83 beyond exactness. No runtime limit, timeout, retry, performance target or hardening item is specified (runbook, *Order of development*). The per-node budget of DEC-12 is the repository's existing rule (AGENTS.md, *Tests and acceptance*: "Every collected test has a time budget derived from the complexity theory of its algorithm, never from a measured runtime."); the budget plugin enforces it in the Acceptance runs, and DEC-12 states why these nodes get entries although #93's nodes under `tests/` have none. The budget is derived by the rule's own theory, not a number of this specification. Observability: node outcomes through the repository's existing test tooling; the published-pair section. Security, privacy, compliance: not applicable (no data, no service). |
| Integration and dependencies | Provider `dzackgarza/sage-extensions`, tracked at its `main` (`pyproject.toml:7`): the calls of D-7 and the repair of DEC-9. Fixture `tests/fixtures/k3_modular_strata.json` (read only). Pinned texts: D-3. Issues: #83, #33, #95, #78, sage-extensions#58. CI: the Acceptance workflow on `ghcr.io/dzackgarza/sage:develop`. Data format: the JSON record of DEC-2. Versions: the starting revisions of the header; the published pair of User Story 6. |
| Edge cases and failure handling | Edge Cases; FR-015. Rate limiting and concurrent edits: not applicable. |
| Constraints and tradeoffs | Frozen modules and fixtures are not edited (FR-001); no new surface and no production label logic (DEC-1); no port workaround for the provider (DEC-9); role separation (FR-008, FR-009); alternatives and their rejection: *Purpose and design rationale*. |
| Terminology | D-1 to D-4 fix the terms: "plane", "quotient", "class", "type", "root type" (degree two, norm-two roots), "generalised type" (`Span(Phi(Q))`, degree four), "model", "assignment", "record", "whole group" (`L.O()`), "published pair". "Label" always means a string of the fixture; "type" always means the lattice or root system that it names. |
| Completion signals | Each story names its nodes or records and its acceptance scenarios; FR-001 to FR-015; SC-001 to SC-006. |
| Placeholders | None. Every default and every inferred choice is a labelled decision (DEC-2, DEC-3, DEC-5, DEC-7, DEC-8, DEC-15). |

## Assumptions

- The provider keeps the public operations of D-7, all of which the frozen consumer or the earlier record of #83 already use.
- The theorem of D-3 is used as published (Scattone, as vendored in main.tex:277-296 and ksba.tex:252-264); the reviewer of User Story 5 opens the vendored lines. The fixture's hypothesis "squarefree `k`" is met by `k = 1, 2`.
- The research image is `ghcr.io/dzackgarza/sage:develop` (AGENTS.md); the Acceptance workflow runs by manual dispatch and installs the provider's published `main` and records its commit (AGENTS.md, *Tests and acceptance*). How the nodes of this feature enter an Acceptance corpus (`ci/acceptance_tier2.txt` already lists both frozen K3 nodes) is fixed by the plan.
- Comments can be added to the closed issue #33; it is the place that AGENTS.md names for a fixture amendment.
- The agents that carry out the units post the issue comments and the edit of the body of #95; no step of this feature needs the owner.

## Measurements

Measured by the commissioning investigation `9b4f136a` at port `349284f4`, provider `8e99cb6`, local Sage 10.10 (not requirements, and not budgets): the degree-four frozen node passed in 453 s (wall 481 s); the public degree-two operation returned four planes in 504 s; degree-two reduction and root type took under 1 s per plane; the whole-group wrapper raised after 37.4 s on a degree-two plane. Measured for this specification at the same revisions: the whole-group defect reproduces on `U + <-2>` in 1.8 s (D-10). Reported by the earlier run and not reproduced since (its logs are in no repository): 80 and 297 stabilizer generators for `class_0` of degree two and four, peak memory 3363 MiB and 594 MiB for the degree-two and degree-four transport checks, about 485 MiB per degree-four type computation in its own process, and a stop at 6144 MiB of an attempt to compute all nine types in the process of the classification. Not measured: the time of the degree-four type computation per class and of the transporter, negative and stabilizer nodes.

## Out of scope, with owner

| Item | Owner |
| --- | --- |
| The production dispatch for `Lambda_{2k}` and its proof of domain | `repair.md` of this feature (landed, `bfd50cc3`, `4f158005`); `references/k3-type-ii-boundaries.md`, "Proved dispatch domain" |
| Generation (completeness) of the plane stabilizer family | #18 (`specs/018-indefinite-eichler-recursion`, FR-003); line case #70; open witnesses #78 (DEC-11) |
| Splitting of a K3 class along a proper finite-index subgroup | Closed for the stable `O^+` case: #82 (closed as completed, 2026-12-24) delivered the stable-subgroup separation through the provider's `split_orbit`. The one splitting algorithm for all marked objects and arbitrary finite-index subgroups is owned by the open #43; its runtime by #92. The two frozen K3 consumers use the whole group (D-2), so nothing of #83 depends on either |
| Classical polarization indices; D-tower component counts | #93; #94 |
| Certification of the complete frozen corpus at one pair, and its aggregate runtime | #95 |
| A port-independent derivation of the genera `G(1)`, `G(2)` and their masses | Not required (alternative E) |
| Runtime of the two classifications | #92 (T11), after functionality; nothing here depends on it |
