# Feature Specification: Classical polarization indices in degrees 2, 6 and 10

**Feature Directory**: `specs/093-classical-polarization-indices`

**Created**: 2026-12-24

**Status**: Draft

**Owning issue**: [#93](https://github.com/dzackgarza/sage-indefinite-port/issues/93), with its audit comment 7279785243 (finding SIP-093-F01) and comment 7618772615. The issue retains its complete acceptance. Starting revision: port `349284f4b9b1ee5501d3d77c6b898f9b8bc6a480`, provider `dzackgarza/sage-extensions` `8e99cb6a672787d1c53a577f8567da3ebc5a0720`.

**Input**: the body of #93:

> Through the unchanged public Sage/research consumer, complete all three original assertions `test_classical_polarization_indices[degree_2]`, `[degree_6]`, `[degree_10]` in `tests/acceptance/test_boundaries.sage`. Compute the **exact** integral/subgroup index and whatever stabilizer/image/transport data the frozen assertion requires; never substitute a finite image for an infinite subgroup or change a published expectation.
>
> Use the pinned published sources/fixtures already retained in #33/#64/#83. Preserve their precise degree, lattice, subgroup and normalization conventions. Return all three correct source values on a common released port/provider pair; independently verify the index computation and integral group action. The 17 November long probe timed out all three at 600s; this is an unfinished result, not evidence of a mathematical mismatch.
>
> This is the classical-index part of the original combined #83, separately reviewable from K3 Type-II classification (#83) and D-tower counts (the next T9 sibling). Repair the exact missing mathematical operation at its existing port/provider owner; no independent discovery or extra administrative gate is required.

Comment 7618772615 corrects one reference of the body: #33 is closed, so "the fixtures retained in #33/#64/#83" are the files under `tests/fixtures/` together with #64 and #83.

## Purpose and design rationale

A mathematician who uses the port through Sage has a numerical polarization `h` in `U + E8(-1)` and needs the modular group `Gamma_h^+` of Dutour Sikirić–Hulek: its index in `O^+(N)`, which is the degree of `M_{En,h} -> M_{En}`, and the group itself as integral generators, because the same generators are the input of the cusp and orbit computations of #80 and #82. For the three classical polarizations (case 1 of degree 2, case 4 of degree 6, case 7 of degree 10) the degrees are published.

The call that the user makes exists and is not changed by this feature. The three frozen nodes pass on local Sage 10.10 (collected locally with the shim of `debt.md` A1): `degree_6` and `degree_10` measured at the starting revision `349284f4`, `degree_2` measured at its parent `66dc884a` (`66dc884a..349284f4` changes `recursive.py`; logs in the run evidence of the investigation that commissioned this work; 94 to 105 s per node). T005 and T007 establish all three again at their own revisions. What is missing is the ground for trusting the result. The two frozen assertions read only the order of the image of the returned generators in the finite group `O(D(N))`. The audit on #93 exhibits a finite group `F` with the same image in all three cases and infinite index in `O^+(N)`; a generator family for `F` would pass the frozen assertions. The issue forbids exactly this substitution ("never substitute a finite image for an infinite subgroup") and asks for an independent verification of the index computation and of the integral group action.

The selected design is therefore: the caller's interaction stays as it is, and beside it stands independently authored and independently reviewed evidence that the returned generators generate `Gamma_h^+` exactly. The alternatives that were compared and rejected:

| Alternative | Why it is rejected |
| --- | --- |
| Keep only the two frozen numerical assertions | `F` passes them (audit SIP-093-F01) |
| Change the frozen test or its fixture to assert more | AGENTS.md, *Tests and acceptance*: frozen acceptance modules and fixtures are not edited; the audit: "Preserve the frozen assertions", "no oracle change is needed" |
| A second generator construction made for #93 | the audit: "Reuse #80's kernel construction; do not create another independent group-generation task"; #93: "Repair the exact missing mathematical operation at its existing port/provider owner" |
| A public option or result type for "certified" generators, or a stored certificate in the package | no user need: a caller already expects generators to generate; nothing in the request asks for a new surface |

Prior art for the certificate. A subgroup defined as the preimage of a finite group under an onto homomorphism is certified by the extension argument: for `K <= G = pi^{-1}(H)`, `K = G` exactly when `pi(K) = H` and `ker(pi) <= K`. This repository states and proves that argument in `references/enriques-kernel-generation.md`, section "Image-lift extension" (at `349284f4`), and the audit comment 7279785243 states it for this case ("equality of images plus inclusion of `ker(pi_N | O^+(N))` in `K` suffices"). #80 T005 applies it to the same public route on cases 86 and 87 (`specs/080-enriques-modular-groups/tasks.md` at `349284f4`: subgroup equality "not cardinality alone", kernel witnesses "as exact words in the returned public family", "A family containing only finite-image lifts therefore fails"). The source computes the index as `[O^+(F_2^10) : bar Gamma_h]` (`references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex:697-700`).

## Definitions and sources

Every locator below is at port revision `349284f4`. The pinned source is `references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex` (Dutour Sikirić–Hulek, *Moduli of polarised Enriques surfaces: computational aspects*), written "source" below.

**D-1. Lattices.** `E10 = U + E8(-1)`, with the Gram matrix and basis of `tests/fixtures/e10_fundamental_domain.json` (field `gram`; the first two basis vectors span `U`). `M = U(2) + E8(-2) = E10(2)`, `N = U + U(2) + E8(-2)`. `M` is the invariant and `N` the anti-invariant lattice of the Enriques involution `rho(x,y,z,u,v) = (z,-y,x,v,u)` on the K3 lattice `3U + 2E8(-1)`; `M` embeds by `(x,u) -> (x,0,x,u,u)` and `N` by `(y,z,v) -> (z,y,-z,v,-v)` (source 455-470).

**D-2. Discriminant groups and their identification.** `D(L) = L^vee / L`. `D(M)` and `D(N)` are `F_2^10`; `O(D(N))` is the orthogonal group of even type `O^+(F_2^10)` of order `2^21 * 3^5 * 5^2 * 7 * 17 * 31 = 46998591897600` (source 334-336 and 700). Because `M` and `N` are orthogonal complements in the unimodular K3 lattice, the K3 lattice modulo `M + N` is the graph of a bijection `gamma: D(M) -> D(N)` with `q_N(gamma(x)) = -q_M(x)` (source 481-487; Nikulin, *Integral symmetric bilinear forms and some of their applications*, Proposition 1.5.1). The source identifies the two groups by `gamma`, "and hence also `O(D(M))` and `O(D(N))`": `phi -> gamma phi gamma^{-1}`. Under the embeddings of D-1, `gamma` sends the class of `x/2` (`x` in `M`) to the class of the same `x/2` in the `U(2) + E8(-2)` summand of `N`; the class of the `U` summand is trivial.

**D-3. Maps and groups.** `pi_M: O(M) -> O(D(M))` and `pi_N: O(N) -> O(D(N))` are the natural maps; both are onto (source 481, 337). `O^+(N)` is the subgroup of real spinor norm 1, the subgroup that preserves a connected component of the type IV domain of `N` (source 301-302); equivalently, an isometry is in `O^+(N)` exactly when it preserves the orientation of the positive definite 2-planes of `N tensor R`. In this normalization a reflection in `v` has real spinor norm `+1` exactly when `(v,v) < 0`; the source fixes it by the statement that the reflection in a vector of norm 2 of the summand `U` acts trivially on `D(N)` and has real spinor norm `-1` (source 319-321). Hence `pi_N` restricted to `O^+(N)` is onto `O(D(N))` (source 337-340), with kernel the stable positive kernel `K(N) = ker(pi_N) cap O^+(N)`.

**D-4. The modular group.** For `h` in `M(1/2) = E10` primitive of positive norm, `O(M,h) = O(E10,h)` is the stabilizer of `h`, `H_h = gamma pi_M(O(M,h)) gamma^{-1} <= O(D(N))`, `Gamma_h = pi_N^{-1}(H_h)` and `Gamma_h^+ = Gamma_h cap O^+(N)` (source 471-498). By D-3, `[O^+(N) : Gamma_h^+] = |O(D(N))| / |H_h|`.

**D-5. The public call.** The consumer is `_gamma_h` of `tests/acceptance/test_boundaries.sage:241-255` with its cached setup `_enriques_transport` (lines 223-238):

```python
involution = Involutions.I_En                       # sage_extensions.catalogue
invariant = involution.primitive_extension().invariant
transport = lattice(E10_gram).twist(2).Isom(invariant).an_element()
polarization = invariant.inclusion()(transport(element(transport.domain(), face_polarization)))
anti_invariant_group = involution.polarized(polarization).coinvariant_extension_subgroup()
anti_invariant = anti_invariant_group.supergroup().domain()
group = anti_invariant_group.intersection(anti_invariant.O_plus())
```

followed by `group.group_generators()` and, per generator, `discriminant_morphism()`. "Public lattices" `M_pub`, `N_pub` are `invariant` and `anti_invariant` of this call; "public family" is the tuple `group.group_generators()` in the returned order; `tau` is `transport`. The provider defines the returned group as the preimage of `gamma rho(O(L^f, h)) gamma^{-1}` with `gamma = involution.primitive_extension().glue()` (`sage_extensions/categories/lattice_centralizers.py`, `coinvariant_extension_subgroup`, at provider `8e99cb6`).

**D-6. The three cases.** From `tests/fixtures/enriques_87_polarizations.json` (field `face_polarization`, in the basis of D-1) and `tests/fixtures/enriques_classical_indices.json`:

| Case | Degree `h^2` | `face_polarization` | `gamma_h_over_stable_order` | `index_in_O_plus_N` | Published count |
| --- | --- | --- | --- | --- | --- |
| 1 | 2 | `(-1,-1,0,0,0,0,0,0,0,0)` | 696729600 | 67456 | `2^7 * 17 * 31` double plane representations (Barth–Peters, *Automorphisms of Enriques surfaces*, Invent. Math. 73 (1983), Theorem 3.9, p. 398) |
| 4 | 6 | `(-2,-2,-1,1,1,-2,-2,-2,2,-1)` | 17418240 | 2698240 | `2^11 * 5 * 17 * 31` sextic realizations (Barth–Peters, Theorem 3.10), halved because `h` and `h + K_S` give projectively inequivalent models: `2^10 * 5 * 17 * 31` (source 1291-1297) |
| 7 | 10 | `(-3,-3,-2,2,1,-4,-4,-3,3,-3)` | 3628800 | 12951552 | `2^14 * 3 * 17 * 31` Reye congruences (Barth–Peters, Theorem 3.11), halved likewise: `2^13 * 3 * 17 * 31` (source 1305-1311) |

The degree-2 prose of the pinned preprint prints `2^7 * 7 * 31` and a quotient that follows from it (source 1275, 1278-1280); the fixture records both under `prepublication_erratum`. The fixture values stand and no expectation is changed.

**D-7. Stabilizer of `h` from the Coxeter data.** `O(E10) = {1,-1} x W(E10)` (fixture `e10_fundamental_domain.json`, field `orthogonal_group_equals_weyl_group`, with the fixture's `source` locators). `W(E10)` preserves the positive cone and `-1` exchanges its two halves, so no element `-w` fixes a vector of positive norm: `O(E10,h) = W(E10)_h`. The ten `simple_roots` of the fixture (labels -1, 0, 1, ..., 8, norm -2) bound a fundamental chamber; a vector whose pairings with all ten are non-negative lies in the closed chamber, and the stabilizer in a Coxeter group of a point of the closed chamber is the standard parabolic subgroup `W_J` generated by the simple reflections that fix it (Humphreys, *Reflection groups and Coxeter groups*, Theorem 1.12(c) for finite groups and Section 5.13 for the Tits cone). For the three cases (pairings of `h` with the ten simple roots in fixture order, computed by the planner and recomputed by the design reviewer from the fixtures):

| Case | Pairings `(h, alpha)` | Labels of `J` (the fixture's `walls`) | Type of `J` | `|W_J|` | Elements of `W_J` trivial on `E10/2E10` | `|H_h|` |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | `(0,1,0,0,0,0,0,0,0,0)` | -1, 1, 2, ..., 8 | `A1 + E8` | `2 * 696729600 = 1393459200` | `{1, -1 on the E8(-1) summand}` | 696729600 |
| 4 | `(0,0,1,0,0,0,0,0,0,0)` | -1, 0, 2, ..., 8 | `A2 + E7` | `6 * 2903040 = 17418240` | `{1}` | 17418240 |
| 7 | `(0,0,0,0,0,0,0,0,0,1)` | -1, 0, 1, ..., 7 | `A9` | `10! = 3628800` | `{1}` | 3628800 |

Since `D(M) = (1/2)M / M` is `E10/2E10`, `pi_M(O(M,h))` is the group of reductions modulo 2 of `W_J`, and `|H_h| = |W_J|` divided by the number of elements of `W_J` that are trivial modulo 2. The sixth column is a statement that User Story 1 establishes by finite computation; it is not an input of any check.

**D-8. Certificate lemma.** Let `S` be a finite family in `O(N)` and `K = <S>`. Suppose

- (a) every element of `S` is an integral isometry of `N` with integral inverse, has real spinor norm `+1`, and acts on `D(N)` by an element of `H_h`;
- (b) the subgroup of `O(D(N))` generated by the actions of `S` equals `H_h` (equality of subgroups; equality of orders alone is not (b));
- (c) `K` contains a generating family of `K(N)`.

Then `K = Gamma_h^+` and `[O^+(N) : K] = 46998591897600 / |H_h|`. Proof: (a) gives `K <= Gamma_h^+`. For `g` in `Gamma_h^+`, (b) gives `k` in `K` with `pi_N(k) = pi_N(g)`; then `k^{-1} g` lies in `K(N)`, which is in `K` by (c), so `g` is in `K`. The index is D-4. (a) alone gives one containment only; (a) and (b) together do not give equality, as D-9 shows. Sources: `references/enriques-kernel-generation.md`, "Image-lift extension"; audit comment 7279785243 on #93.

**D-9. The finite lift group and the audit's isometry.** On the standard model `N_std = U + E10(2)` (Gram `diag([[0,1],[1,0]], 2 * gram)` with `gram` of D-1; basis `e, f` of `U`, then the basis of D-1, whose first two vectors `a, c` span `U(2)` with `(a,c) = 2`), with `gamma` of D-2 (the class of `x/2` goes to the class of the same `x/2`): `F = <1_U + s_j : j in J>` where `s_j` is the reflection of `E10` in the simple root of label `j`. `F` satisfies (a) and (b). The map `t: e -> e, f -> f + a, a -> a, c -> c - 2e`, identity on the last eight basis vectors, is an integral isometry with integral inverse (`f -> f - a`, `c -> c + 2e`), acts trivially on `D(N_std)` (`a/2 -> a/2`, `c/2 -> c/2 - e`), lies on the real path `f -> f + s a, c -> c - 2 s e` (`0 <= s <= 1`) from the identity and so has real spinor norm `+1`; hence `t` is in `K(N_std)`. Every generator of `F` fixes the vector `f`, so every word in them does, and `t(f) = f + a != f`: `t` is not in `F`, and `F` fails (c).

**D-10. What #80 supplies.** This feature has no production code of its own. It consumes two results of `specs/080-enriques-modular-groups/tasks.md`:

- #80 T004: the certified generating family of the stable positive kernel. Interface (`references/stable-discriminant-kernel-rewriting.md`, section "Python entry points", on `main` since `1a64945e`; module `sage_indefinite_port.indefinite.stable_congruence`): `standard_gram(blocks)` is the block-diagonal Gram matrix; `stable_positive_kernel_generators(gram, blocks)` returns the ordered family (39 matrices for `blocks = ("U", "U(2)", "E8(-2)")`, in the column convention of that document) that generates `K(L)`; `evaluate_signed_word(matrices, word, rank=None)` returns the exact product of a signed word, a list of syllables `[index, exponent]` with 1-based `index` into `matrices`. Its acceptance node `tests/test_enriques_kernel_certificate.py::test_stable_positive_kernel_generation_certificate` is the independent replay that the 39 matrices generate `K(N)`.
- #80 T005: the public route `_gamma_h(...).group_generators()` returns a generating family of `Gamma_h^+` composed from T004's kernel family and image lifts, and the port supplies, for an integral isometry `g` of `N_pub` that lies in the stable positive kernel `K(N_pub)`, a signed word in the public family (syllables as above, indices into the public family in its returned order) whose exact value is `g`. This is the operation with which #80 T005's acceptance node `tests/test_enriques_gamma_h_composition.py::test_public_preimage_generation_and_residual_factorization` evaluates its kernel witnesses "as exact words in the returned public family"; this feature calls that same operation and no other, and only on elements of `K(N_pub)` (the 40 transported witnesses of DEC-4), which is the case that T005's acceptance covers. The operation is `public_family_kernel_word(gram, family, matrix_)` of `sage_indefinite_port.indefinite.stable_congruence`, and beside it T005 delivers `stable_positive_kernel_transport(gram) -> (blocks, P)`, the integral isometry `P` from the standard lattice to the lattice with Gram matrix `gram` by which T005 carries T004's family. Both are stated at their owner in `specs/080-enriques-modular-groups/contracts/public-family-words.md`, and T005's description links that contract (closes specification-review finding S3).

A word is evidence by its exact evaluation: the check multiplies integer matrices and compares with the witness. Where a word came from needs no trust.

## Decisions

Each decision is a requirement of this specification. "Default" marks a choice among equally valid options, made here so that no later role decides it.

- **DEC-1 (reviews are recorded on the issue; closes design-review finding D1).** Each independent review is one comment on #93. CONTRIBUTING.md, *Requirements applying to every test*, item 3: "Reviews can be recorded in the existing review/issue history; this rule does not require a new tracking service or form." No review file is created under `references/`. So that a reader of a test finds its review from the test's cited source, the section "Review record" of `references/classical-polarization-indices.md` lists, per reviewed node family, the URL of the review comment, the reviewed commit and the decision. The "Review record" is the last section of that document and is an index of reviews, not mathematical content: no test cites it (FR-006 names the cited sections), and a line added to it changes no cited section, no input and no assertion, so it does not invalidate an approval under CONTRIBUTING.md, *Requirements applying to every test*, item 3. Any other change of the document is a change of a cited source and invalidates the approvals of the nodes that cite the changed section (closes specification-review finding S1).
- **DEC-2 (governing source of the lemma; closes D2).** The certificate lemma is cited to `references/enriques-kernel-generation.md`, "Image-lift extension", and to audit comment 7279785243, and is proved in D-8. No handbook section and no GAP manual statement is cited for it.
- **DEC-3 (identification of `D(M)` with `D(N)`; closes D3).** In the public lattices the identification is the provider's glue anti-isometry `gamma_pub = involution.primitive_extension().glue()` of D-5, and the transport from `E10(2)` to `M_pub` is the cached `tau` of the frozen consumer. The reference image is `H_h^pub = <gamma_pub pi_M(tau s_j tau^{-1}) gamma_pub^{-1} : j in J>`, with `s_j` computed by the check from the fixture. The check verifies, by evaluating on all 1024 classes, that `gamma_pub` is a bijection `D(M_pub) -> D(N_pub)` with `q_N(gamma_pub(x)) = -q_M(x)`, and verifies that `tau` is an integral isometry of `E10(2)` onto `M_pub`. A bijective anti-isometry is determined by these two properties only up to `O(D(N))`, so the check also verifies that `gamma_pub` is the `gamma` of D-2, the graph of the K3 lattice: for each of the 1024 classes `x` of `D(M_pub)`, with a representative `x'` of `x` in the dual of `M_pub` and a representative `y'` of `gamma_pub(x)` in the dual of `N_pub`, the rational vector `i_M(x') + i_N(y')` has integral coordinates on the basis of the K3 lattice `involution.primitive_extension().lattice`, where `i_M = primitive_extension().invariant_inclusion()` and `i_N = primitive_extension().orthogonal_complement_inclusion()` extended rationally. The statement does not depend on the representatives, because `i_M(M_pub) + i_N(N_pub)` lies in the K3 lattice. The pairs of classes `(x, y)` with `i_M(x') + i_N(y')` integral are the graph of `gamma` (D-2), which has 1024 elements; the assertion places the 1024 pairs `(x, gamma_pub(x))` in it, so `gamma_pub = gamma` as maps. The provider defines `glue()` as `lattice.glue_map(invariant, orthogonal_complement)` (`sage_extensions/categories/lattice_centralizers.py`, class `IsometryPrimitiveExtension`, at provider `8e99cb6`); the assertion checks that definition on this instance and does not rely on it. Scope: were another anti-isometry `a gamma` (`a` in `O(D(N))`) used on both sides, the certified group would be the conjugate of `Gamma_h^+` by a lift of `a` in `O^+(N)` (D-3), of the same index; the assertion excludes that reading, so the certified group is `Gamma_h^+` of D-4 itself (closes S2). The order `|H_h|` and the index are established without the port and without the provider (User Story 1); the comparison of subgroups inside `O(D(N_pub))` necessarily uses the provider's `gamma_pub` and `tau`, because they fix which conjugate of `H_h` the public call means. The check takes nothing from the port for the reference image.
- **DEC-4 (kernel witnesses).** Write `B = ("U", "U(2)", "E8(-2)")` and `N_B` for the lattice with Gram matrix `standard_gram(B)` of D-10 (basis `e, f` of `U`, then `a, c` of `U(2)`, then eight vectors of `E8(-2)`). The witnesses of condition (c) are the 39 matrices `stable_positive_kernel_generators(standard_gram(B), B)` and the isometry `t` of D-9 written on `N_B` (`e -> e, f -> f + a, a -> a, c -> c - 2e`, identity on the last eight basis vectors; the verification of D-9 uses only the pairings of `e, f, a, c` and holds verbatim on `N_B`): 40 witnesses per case. They are carried to `N_pub` by conjugation with one integral isometry `psi: N_B -> N_pub`. `K(N)` is defined by the lattice alone, so conjugation by any isometry carries a generating family of `K(N_B)` to a generating family of `K(N_pub)`; the check verifies that `psi` is unimodular and carries `standard_gram(B)` to the Gram matrix of `N_pub`. Default: `psi` is the matrix `P` that `stable_positive_kernel_transport` of D-10 returns at the Gram matrix of `N_pub`; the check asserts that the returned blocks are `B` and verifies `P` as stated, so `P` needs no trust. With this `psi` each of the 39 transported witnesses is a conjugate of a T004 generator by the transport that the public family itself uses, and the word of the transported `t` costs the factorization of `t` on `N_B`; an isometry from the provider's `Isom(...).an_element()` would give witnesses whose factorization on the standard lattice has no bound on its entries (closing note of specification review 1; the default was changed after that review and no assertion changed).
- **DEC-5 (word source and verification).** For each transported witness the check requests the word of D-10 (#80 T005) in the public family and asserts that `evaluate_signed_word(public family, word)` equals the witness exactly. A witness without a word, or with a word of another value, fails the node.
- **DEC-6 (negative control on one case, in the standard model).** The negative control is run for case 7 (`A9`, nine reflections), on `N_std` of D-9. The argument is the same in the three cases (D-9 uses no property of `J`), and one case shows the mechanism. Default: case 7, the smallest image.
- **DEC-7 (no new surface).** No public function, option, result type or packaged data file is added by this feature. The new files are test modules under `tests/`, one reference document under `references/` and one delivery record under `references/`.
- **DEC-8 (order of evidence).** The derivation, the certificate and the negative control are established on the three rank-12 specimens that #93 names (and their rank-10 Coxeter data), on local Sage, one node at a time. The execution of all nodes at one released pair on the research image is the last unit of the work, and nothing depends on it (owner: "running the full test suite from the fixtures ... in order to guarantee parity is a long-tail issue that needs to come far after the actual full set of code is actually written").
- **DEC-9 (partition into nodes is not behaviour).** The assertions of each user story are fixed below. Default: one node per case for each user story, with exactly the node names stated below (ten nodes with the three frozen ones). A node is split into several nodes of the same module, or the method by which the words of DEC-5 are obtained is changed, only after an observed overrun of the ten-minute command limit by that node, and then by the unit that observed it; no unit of this feature is conditional on a measurement made after the plan (closes D4 and S4: an overrun changes the partition or the method of obtaining words, never an assertion).

## User Scenarios & Testing *(mandatory)*

The user is the owner, working in a Sage session with the provider and the port installed. There is no screen; each "action" below is a call or a command, with its result.

### User Story 1 - The three image groups and indices are derived without the port (Priority: P1)

The user wants to know that the published degree is the index of the group that the definition describes, by a derivation that does not run the code under test. Given only the E10 Coxeter data and `h`, the image group `pi_M(O(M,h))`, its order and the index are computed and agree with the published values.

**Why this priority**: #93 asks to "independently verify the index computation". Every later check compares with these values; they need no part of #80 and can be established first.

**Independent Test**: `just test-node 'tests/test_classical_polarization_expected.py::test_parabolic_stabilizer_image_and_index[degree_2]'` (and `[degree_6]`, `[degree_10]`). The module imports nothing from `sage_indefinite_port` and nothing from `sage_extensions`; it reads `tests/fixtures/e10_fundamental_domain.json`, `tests/fixtures/enriques_87_polarizations.json` and `tests/fixtures/enriques_classical_indices.json`.

**Acceptance Scenarios**:

1. **Given** the fixture Gram matrix, the ten simple roots and the `face_polarization` of the case, **When** the check pairs `h` with the ten simple roots, **Then** `h^2` is the degree, all pairings are non-negative and equal the row of D-7, and the labels of the roots orthogonal to `h` equal the fixture's `walls` for the case.
2. **Given** the set `J`, **When** the check computes the Cartan matrix of the roots of `J` from the Gram matrix, **Then** its Coxeter type is the type of D-7 (`A1 + E8`, `A2 + E7`, `A9`) and `|W_J|`, computed from the type by the orders `|W(A_n)| = (n+1)!`, `|W(E7)| = 2903040 = 2^10 * 3^4 * 5 * 7`, `|W(E8)| = 696729600 = 2^14 * 3^5 * 5^2 * 7` (Humphreys, *Reflection groups and Coxeter groups*, Section 2.11, table of orders), is the value of D-7.
3. **Given** the simple reflections `s_j` (`j` in `J`) as integer matrices on the basis of D-1, **When** the check verifies that each preserves the Gram matrix and fixes `h`, and generates the subgroup of `GL_10(F_2)` of their reductions modulo 2, **Then** the order of that subgroup is `gamma_h_over_stable_order` of the fixture row (696729600, 17418240, 3628800), and it equals `|W_J|` divided by the number of elements of D-7's sixth column; for case 1 the check exhibits `-1` on the `E8(-1)` summand as an element of `W_J` that is trivial modulo 2.
4. **Given** `|O^+(F_2^10)|` computed from the classical formula `2 q^{n(n-1)} (q^n - 1) prod_{i=1}^{n-1} (q^{2i} - 1)` for the order of the orthogonal group of a non-degenerate quadratic form of even (plus) type on `F_q^{2n}` (Dieudonné, *La géométrie des groupes classiques*, 2nd ed., Springer 1963, Chap. I §16 and Chap. II §10, and Kondō, *The moduli space of Enriques surfaces and Borcherds products*, J. Algebraic Geom. 11 (2002), §1: the citations of source 336, which states the resulting order) at `q = 2`, `n = 5`, **When** it is divided by the order of scenario 3, **Then** the quotient is `index_in_O_plus_N` of the fixture row (67456, 2698240, 12951552) and equals `2^7 * 17 * 31`, `2^10 * 5 * 17 * 31`, `2^13 * 3 * 17 * 31` respectively; the formula's value equals `2^21 * 3^5 * 5^2 * 7 * 17 * 31`.

---

### User Story 2 - The public generators are certified to generate `Gamma_h^+` (Priority: P1)

The user makes the unchanged public call of D-5 for the `h` of case 1, 4 or 7 and uses `group.group_generators()`. The user's prediction is that these matrices generate `Gamma_h^+`. The check establishes that prediction by conditions (a), (b) and (c) of D-8, against a reference image built without the port.

**Why this priority**: this is the requirement of #93 that the frozen assertions cannot establish ("never substitute a finite image for an infinite subgroup"; "independently verify ... integral group action").

**Independent Test**: `just test-node 'tests/test_classical_polarization_certificate.py::test_public_generators_generate_gamma_h_plus[degree_10]'` (and `[degree_2]`, `[degree_6]`). The node makes the public call exactly as D-5 states it, with the same catalogue involution, the same cached transport and the same expression; it does not import the frozen test module.

**Acceptance Scenarios**:

1. **Given** the public call for the case, **When** the check verifies DEC-3, **Then** `tau` is an integral isometry of `E10(2)` onto `M_pub`, the transported `h` is the polarization that the call uses, `gamma_pub` is a bijective anti-isometry `D(M_pub) -> D(N_pub)`, and for each of the 1024 classes `x` of `D(M_pub)` the sum of representatives of `x` and of `gamma_pub(x)`, included in the K3 lattice tensor `Q`, is integral on the basis of the K3 lattice (`gamma_pub` is the `gamma` of D-2).
2. **(a)** **Given** the public family, **When** each generator is examined, **Then** its matrix on the basis of `N_pub` is integral with integral inverse, preserves the Gram matrix of `N_pub`, has real spinor norm `+1` in the convention of D-3, and its action on `D(N_pub)` is an element of `H_h^pub`.
3. **(b)** **Given** the actions on `D(N_pub)` of the public family, **When** the subgroup that they generate is compared with `H_h^pub`, **Then** the two are equal as subgroups of `O(D(N_pub))` (each generating set lies in the group generated by the other), its order is the fixture's `gamma_h_over_stable_order`, and `46998591897600` divided by it is the fixture's `index_in_O_plus_N`.
4. **(c)** **Given** the 40 witnesses of DEC-4 transported by a verified `psi`, **When** the word of DEC-5 is requested for each, **Then** each word evaluates, by exact integer matrix multiplication in the public family, to its witness.
5. **Given** scenarios 2 to 4, **Then** by D-8 the public family generates `Gamma_h^+` and its index in `O^+(N)` is the published degree; the node passes only when all hold.

---

### User Story 3 - The certificate rejects the audit's finite group (Priority: P1)

The user substitutes the finite lift group `F` for the returned family. The two frozen assertions would still hold. The certificate must reject `F`, so that the user knows that the check of User Story 2 distinguishes what the frozen assertions do not.

**Why this priority**: it is the audit's own counterexample; a certificate that accepted it would not answer #93.

**Independent Test**: `just test-node 'tests/test_classical_polarization_certificate.py::test_certificate_rejects_the_finite_lift_group[degree_10]'`. The node works on `N_std` of D-9 and makes no public call.

**Acceptance Scenarios**:

1. **Given** `F` of D-9 for case 7, **When** conditions (a) and (b) are checked by the same procedure as in User Story 2, with the reference image generated by the reductions modulo 2 of the `s_j` on the classes `x/2`, **Then** both hold, the image has order 3628800 and `46998591897600 // 3628800 = 12951552`: `F` passes everything that the frozen assertions read.
2. **Given** the isometry `t` of D-9, **When** the check verifies it, **Then** `t` is integral with integral inverse, preserves the Gram matrix of `N_std`, acts trivially on `D(N_std)` and has real spinor norm `+1`: it is a witness that condition (c) must cover.
3. **Given** the generators of `F`, **When** each is applied to the basis vector `f`, **Then** each fixes `f`, and `t(f) = f + a != f`. The proposition that the node asserts is the invariant: `t` is in `K(N_std)` (scenario 2) and `t` is not in `<F>`, because every element of `<F>` fixes `f` and `t` does not; hence `<F>` does not contain `K(N_std)` and condition (c) of D-8 fails for `F`. The node passes exactly when scenarios 1 and 2 hold, every generator of `F` fixes `f`, and `t(f) != f`. No word is requested for `F`: the word operation of D-10 is defined for the public family only.

---

### User Story 4 - Each check has an attributable independent review (Priority: P1)

A reviewer who is neither the author of the checks nor an implementer of #80 T004 or T005 reviews the checks of User Stories 1 to 3 and their reference document under CONTRIBUTING.md, *Mandatory mathematical review*, and tries to falsify each assertion.

**Why this priority**: CONTRIBUTING.md: "A test lacking current independent review may be run as a diagnostic but must not support a mathematical correctness or completion claim."

**Independent Test**: a reader opens the section "Review record" of `references/classical-polarization-indices.md`, follows each URL to a comment on #93, and finds there, for every node of the family: the node, the port and provider revisions, the test author, the distinct reviewer, the reviewer's reasoning or independently reproduced result, the date and the decision. What is the same for every node of a family (the revisions, the test author, the reviewer, the date, an argument that covers the family) is stated once in the comment; what differs per node (the node, its reproduced numbers, its decision) is stated per node. CONTRIBUTING.md, *Mandatory mathematical review*: "One mathematical argument can authorize an entire parameterized family when the argument truly covers the parameters; repeated forms and templates are not required." Where the nodes call nothing of the provider, the comment says so in place of a provider revision.

**Acceptance Scenarios**:

1. **Given** the three nodes of User Story 1 and the sections of the reference document that they cite, **When** the reviewer opens each cited source at its locator, rederives the stabilizer statement and the three types from the fixture, and recomputes the three orders of `H_h` by a method other than the test's (for example from the kernel of reduction modulo 2 on `W_J`), **Then** the review comment records the reproduced orders and indices and the decision for each node.
2. **Given** the four nodes of User Stories 2 and 3, **When** the reviewer checks the lemma D-8 and its use of the surjectivity of `pi_N` on `O^+(N)`, the identification of DEC-3 and its sign, that condition (c) rests on exact words and on #80 T004's accepted generation certificate, and that the negative node fails for a family of finite-image lifts, **Then** the review comment records the reasoning and the decision for each node.
3. **Given** a rejected assertion, **Then** it is returned to its author and corrected before the reviewed family supports any claim; the record lists only accepted nodes as accepted. The review comment of that pass states the rejection; no line is added to "Review record" by a pass that rejects a node of the family. The line is written by the pass that accepts every node of the family, at the corrected commit, and links that accepting comment, which may link the earlier one. A wrong locator in a cited section of the reference document or in the docstring of the test module is handled as a rejection of that pass: the reviewer states the correct locator in the comment and does not edit cited sections; the correction is the test author's, and the reviewer reviews again at the corrected commit.

---

### User Story 5 - All nodes hold at one released pair (Priority: P2, long tail)

The user wants one recorded execution in which the three unchanged frozen nodes and the nodes of User Stories 1 to 3 all pass at one published port revision and one provider revision, on the research image.

**Why this priority**: #93: "Return all three correct source values on a common released port/provider pair". It is the last unit by DEC-8; no other story depends on it.

**Independent Test**: a reader opens `references/classical-polarization-delivery.md` and, at the recorded revisions in `ghcr.io/dzackgarza/sage:develop` after `just ci-provision-sage` and `just ci-provision-julia`, reruns any listed `.py` node with `just test-node '<node>'` and any of the three frozen `.sage` nodes with `PYTHONPATH="$PWD/.tmp/ci/ai-review-ci/tool-artifacts/pytest_plugins" PYTEST_ADDOPTS='-p qc_sage_session' just test-node '<node>'` (plain `just test-node` does not collect `.sage` nodes; the plugin directory is cloned by `ci-provision-sage`).

**Acceptance Scenarios**:

1. **Given** the published `main` commit of the port that contains the checks of User Stories 1 to 3 with their accepted reviews and #80 T004 and T005, and the provider commit installed by the repository's acceptance provisioning, **When** each of the ten nodes (three frozen: `tests/acceptance/test_boundaries.sage::test_classical_polarization_indices[degree_2]`, `[degree_6]`, `[degree_10]`; three of User Story 1; three of User Story 2; one of User Story 3; and any further nodes that DEC-9 creates) is executed in its own process on the research image, **Then** each passes, with no skip, expected failure, changed assertion or changed fixture.
2. **Given** that execution, **Then** the delivery record states, per node, the outcome and the measured wall time, and once the port revision, the provider revision, the Sage version, the image reference and the SHA-256 of `tests/fixtures/enriques_classical_indices.json`; a node that did not finish is recorded as unfinished with no runtime, and the story is then not complete.

---

### Edge Cases

- **A polarization outside the closed chamber.** The parabolic statement of D-7 needs `h` in the closed fundamental chamber. The check of User Story 1 asserts the ten non-negative pairings before it uses the statement; it does not move a vector into the chamber. The three cases satisfy the hypothesis.
- **Reduction modulo 2 is not faithful on `W_J`.** In case 1 the order of the image is half the order of `W_J`. The check asserts the image order from the generated group, not from `|W_J|`, and exhibits the nontrivial kernel element.
- **The preprint's degree-2 prose.** The printed `2^7 * 7 * 31` is the recorded erratum; the check compares with the fixture and with Barth–Peters Theorem 3.9, never with the erroneous line.
- **Equal orders, different subgroups.** Condition (b) is asserted by mutual containment; a family whose image is a different conjugate of `H_h` of the same order fails.
- **A word that does not evaluate to its witness, or no word.** The node of User Story 2 fails and names the witness (its index among the 40 and, for the 39, its name from `stable_positive_kernel_generator_names`).
- **A generator with real spinor norm `-1` or a non-integral inverse.** Condition (a) fails for that generator and the node names its position in the public family.
- **Cases other than 1, 4 and 7.** Out of scope here; see *Out of scope, with owner*.
- **#80 T004 or T005 not yet on `main`.** User Stories 1 and 3 need neither (the negative control verifies `t` by its own exact computation). User Story 2 needs both; in the task list they are prerequisites of its unit.

## Requirements *(mandatory)*

### Functional Requirements

- **FR-001**: The three frozen nodes `tests/acceptance/test_boundaries.sage::test_classical_polarization_indices[degree_2]`, `[degree_6]`, `[degree_10]` pass unchanged through the unchanged public consumer of D-5. No file under `tests/acceptance/` or `tests/fixtures/` is edited, and no published expectation is changed.
- **FR-002**: For each of cases 1, 4 and 7, `pi_M(O(M,h))`, its order and `[O^+(N) : Gamma_h^+]` are derived from the E10 Coxeter data and `h` alone, as User Story 1 states, by a check that imports neither the port nor the provider, and equal the fixture values and the published counts of D-6.
- **FR-003**: For each of cases 1, 4 and 7, the generators returned by the unchanged public call satisfy conditions (a), (b) and (c) of D-8, checked as User Story 2 states, with the reference image of DEC-3, the witnesses of DEC-4 and the words of DEC-5.
- **FR-004**: The finite lift group `F` of D-9 satisfies conditions (a) and (b), checked by the same procedure as for the public family, and fails condition (c) by the invariant of User Story 3 (every generator of `F` fixes `f`; the kernel element `t` does not), as User Story 3 states.
- **FR-005**: The production operation is the public `Gamma_h` route owned by #80 (T004: certified kernel family; T005: public composition and words). This feature adds no generator construction, no public function, option or result type and no packaged data (DEC-7).
- **FR-006**: The checks of FR-002 to FR-004 and the reference document are written by one independent test author who implements neither #80 T004 nor #80 T005. Each check cites, in its module docstring, the sections of `references/classical-polarization-indices.md` and the source locators that cover its inputs and its asserted results; the section "Review record" is never among the cited sections (DEC-1).
- **FR-007**: `references/classical-polarization-indices.md` states, with the locators of this specification: the definitions D-1 to D-5, the table of cases, the stabilizer derivation D-7, the lemma D-8 with its proof, the finite lift group and `t` of D-9, the identification of DEC-3, the witness transport of DEC-4, and the section "Review record" of DEC-1.
- **FR-008**: Every node of FR-002 to FR-004 has an accepted independent review by a reviewer distinct from the test author and from the implementers of #80 T004 and T005, recorded as DEC-1 states and containing what User Story 4 states.
- **FR-009**: One execution at one released port revision and one provider revision on the research image, in which the three frozen nodes and every node of FR-002 to FR-004 pass, is recorded in `references/classical-polarization-delivery.md` as User Story 5 states.
- **FR-010**: The released-pair execution of FR-009 is the last unit of the work; no other unit has it as a prerequisite (DEC-8).

### Key Entities

- **Case**: one of the three rows of D-6: case number, degree, `face_polarization`, published image order and index, published count with its locator.
- **Coxeter datum**: the Gram matrix of `E10` and its ten labelled simple roots (fixture); the set `J` of a case and its type.
- **Reference image**: `pi_M(O(M,h))` as the group of reductions modulo 2 of `W_J` (User Story 1), and its transport `H_h^pub` to `O(D(N_pub))` by `tau` and `gamma_pub` (DEC-3).
- **Public family**: the ordered tuple `group.group_generators()` of the public call for a case.
- **Witness**: one of the 40 elements of DEC-4, on the standard lattice and transported to `N_pub`.
- **Word**: a signed word in the public family whose exact product is a witness.
- **Finite lift group `F`** and **isometry `t`**: D-9.
- **Review record**: a comment on #93 and its line in the reference document (DEC-1).
- **Delivery record**: `references/classical-polarization-delivery.md` (User Story 5).

## Success Criteria *(mandatory)*

### Measurable Outcomes

- **SC-001**: The owner makes the unchanged public call for each of the three classical polarizations and obtains the published image orders 696729600, 17418240, 3628800 and degrees 67456, 2698240, 12951552; the three frozen nodes pass unchanged.
- **SC-002**: For each of the three cases the owner can run one node that derives the image group, its order and the index from the E10 Coxeter data without the port, and it passes with the published values.
- **SC-003**: For each of the three cases the owner can run one node that certifies that the returned generators generate exactly `Gamma_h^+`, and it passes; the finite lift group satisfies (a) and (b) by the same procedure and fails (c) by the invariant of User Story 3, shown by a passing negative node.
- **SC-004**: Every one of these nodes has an accepted, attributable independent review that the owner can open from the reference document.
- **SC-005**: One delivery record shows all the nodes passing at one published port revision and one provider revision on the research image.

## Coverage of the clarification taxonomy

Each category of the `speckit-clarify` taxonomy is answered here from the sources; no question is open.

| Category | Answer |
| --- | --- |
| Functional scope and behaviour | Goals and success criteria: SC-001 to SC-005. Out of scope: section below. Roles: the owner as caller and reader; test author, reviewer, implementers of #80, parity operator (FR-005, FR-006, FR-008; User Story 5). |
| Domain and data model | Key Entities; D-1 to D-10. Identity: a case is identified by its case number; a node by its pytest id; a witness by its index and name. No lifecycle or stored state: nothing persists in the package (DEC-7). Scale: three cases, rank 10 and 12, 40 witnesses per case. |
| Interaction and flow | The caller's journey is the unchanged call of D-5; the evidence is reached by `just test-node` and the two documents (User Stories 1 to 5). No screen. Error states: Edge Cases (a failing node names the generator or witness). Accessibility and localization: not applicable (no interface is added). |
| Non-functional attributes | None is required by #93 beyond exactness. No performance target, retry or hardening item is specified. Test budgets: at `349284f4` the budget table `ci/test_budgets.json` and the plugin `ci/test_budgets.py` cover the nodes of `tests/acceptance/` only (all 26838 entries; none of the 18 existing `tests/test_*.py` modules has one), and `just test-node` runs `ci.one_node` without the plugin; the new nodes are under `tests/`, outside that table, like the existing 18 modules, and this feature adds no entry and no model to it. The three frozen nodes keep their existing entries unchanged. Every node is run in its own process under the ten-minute command limit (closes S8). Observability: each node's outcome and time are recorded by the repository's existing test tooling; the delivery record of User Story 5. Security, privacy, compliance: not applicable (no data, no service). |
| Integration and dependencies | Provider `dzackgarza/sage-extensions` (the catalogue involution, `primitive_extension().glue()`, `Isom`, `O_plus`, `coinvariant_extension_subgroup`): D-5, DEC-3. Port features #80 T004 and T005: D-10. Fixtures and pinned source: D-1, D-6, D-7. Versions: the starting revisions in the header; the released pair of User Story 5. |
| Edge cases and failure handling | Edge Cases. Rate limiting and concurrent edits: not applicable. |
| Constraints and tradeoffs | Frozen modules and fixtures are not edited (FR-001); no second construction and no new surface (FR-005); alternatives and their rejection: *Purpose and design rationale*; independence of roles (FR-006, FR-008). |
| Terminology | D-1 to D-5 fix the terms: `M`, `N`, `E10`, `D(L)`, `gamma`, `pi_M`, `pi_N`, `O^+`, `K(N)` ("stable positive kernel"), `H_h`, `Gamma_h^+`, "public family", "witness", "word". "Image" always means a subgroup of `O(D(N))`; "index" always means `[O^+(N) : Gamma_h^+]`. |
| Completion signals | Each story names its nodes or record and its acceptance scenarios; FR-001 to FR-010; SC-001 to SC-005. |
| Placeholders | None. Every default is a labelled decision (DEC-4, DEC-6). |

## Assumptions

- #80 T004 and T005 land as `specs/080-enriques-modular-groups/tasks.md` describes them; their task IDs are kept by any amendment of that task list. The task list of this feature names them as prerequisites of the unit of User Story 2; nothing else of this feature needs them.
- The provider keeps the public objects of D-5 (`Involutions.I_En`, `primitive_extension()` with `invariant` and `glue()`, `twist`, `Isom(...).an_element()`, `polarized(...)`, `coinvariant_extension_subgroup()`, `O_plus()`, `intersection`, `group_generators()`, `discriminant_morphism()`), which the frozen consumer already uses, except `glue()`, which is the provider's public method at `8e99cb6`.
- The research image is `ghcr.io/dzackgarza/sage:develop` (AGENTS.md); "released pair" means a commit on the published `main` of the port together with the provider commit that the repository's acceptance provisioning installs, both recorded.
- Humphreys' statements cited in D-7 are standard; the independent reviewer opens the text (User Story 4, scenario 1), since the design reviewer recorded that it had not.

## Out of scope, with owner

| Item | Owner |
| --- | --- |
| The construction of the kernel family and of the public generators, and the word operation | #80 T004, T005 (`specs/080-enriques-modular-groups/tasks.md`) |
| The other 84 cases and the 87-case delivery | #95 (T007 of #80, carried there: `specs/080-enriques-modular-groups/repair.md`, section "T007: carried to #95") |
| Orbit counts of isotropic lines, planes and flags | #80 T006, #82 |
| Inclusion of the three frozen nodes in the certification of the complete frozen corpus | #95, #64 |
| K3 Type-II classification and the D-tower counts | #83 and its T9 sibling |
