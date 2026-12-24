# Classical polarization indices in degrees 2, 6 and 10

This note states the definitions, conventions and derivations that the checks
of issue [#93](https://github.com/dzackgarza/sage-indefinite-port/issues/93)
cite. The section numbers D-1 to D-7 are those of
`specs/093-classical-polarization-indices/spec.md`. Every locator is at port
revision `349284f4`. The pinned source is
`references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex` (Dutour
Sikirić–Hulek, *Moduli of polarised Enriques surfaces: computational
aspects*), written "source" below, with line numbers.

Sections D-1 to D-7 are cited by
`tests/test_classical_polarization_expected.py`. The last section, "Review
record", is an index of reviews and is cited by no test.

## D-1. Lattices

`E10 = U + E8(-1)`, with the Gram matrix `G` and the basis of
`tests/fixtures/e10_fundamental_domain.json` (field `gram`; source 515-529).
The first two basis vectors span `U`, the last eight span `E8(-1)`. The
bilinear form is written `(x, y) = x^T G y`; roots have norm `-2`.

`M = U(2) + E8(-2) = E10(2)`: the same group with the form `2 (x, y)`.
`N = U + U(2) + E8(-2)`.

`M` is the invariant and `N` the anti-invariant lattice of the Enriques
involution `rho(x, y, z, u, v) = (z, -y, x, v, u)` on the K3 lattice
`3U + 2E8(-1)`. `M` is embedded by `(x, u) -> (x, 0, x, u, u)` and `N` by
`(y, z, v) -> (z, y, -z, v, -v)` (source 455-470).

## D-2. Discriminant groups and their identification

`D(L) = L^vee / L` with the quadratic form `q_L(x + L) = (x, x) mod 2Z`.

`E10` is unimodular, so `M^vee = (1/2) M` and `D(M) = (1/2)M / M`. The map
`x -> x/2` identifies `E10 / 2 E10 = F_2^10` with `D(M)`, and

    q_M(x/2) = 2 (x, x) / 4 = (x, x)/2  mod 2Z,

so on `F_2^10` the quadratic form is `x -> (x, x)/2 mod 2`, with polar form
the reduction of `G` modulo 2. `D(N)` is `F_2^10` as well (the summand `U`
is unimodular), and `O(D(N))` is the orthogonal group of even type
`O^+(F_2^10)`, of order `2^21 * 3^5 * 5^2 * 7 * 17 * 31 = 46998591897600`
(source 334-336 and 700).

Because `M` and `N` are orthogonal complements of each other in the
unimodular K3 lattice, the K3 lattice modulo `M + N` is the graph of a
bijection `gamma: D(M) -> D(N)` with `q_N(gamma(x)) = -q_M(x)` (source
481-487; Nikulin, *Integral symmetric bilinear forms and some of their
applications*, Proposition 1.5.1). The source identifies the two groups by
`gamma`, "and hence also `O(D(M))` and `O(D(N))`": `phi -> gamma phi
gamma^{-1}`.

Under the embeddings of D-1, `gamma` sends the class of `m/2`, `m = (x, u)`
in `M`, to the class of `n/2` with `n = (0, x, u)` in the summand
`U(2) + E8(-2)` of `N`: the images are `(x/2, 0, x/2, u/2, u/2)` and
`(x/2, 0, -x/2, u/2, -u/2)`, and their sum `(x, 0, 0, u, 0)` is in the K3
lattice. The classes of the summand `U` of `N` are trivial.

## D-3. Maps and groups

`pi_M: O(M) -> O(D(M))` and `pi_N: O(N) -> O(D(N))` are the natural maps;
both are onto (source 481, 337). `O(M) = O(E10)` as groups of matrices, and
under the identification of D-2 `pi_M(g)` is the reduction of the matrix of
`g` modulo 2.

`O^+(N)` is the subgroup of real spinor norm 1, the subgroup that preserves
a connected component of the type IV domain of `N` (source 301-302);
equivalently, an isometry is in `O^+(N)` exactly when it preserves the
orientation of the positive definite 2-planes of `N tensor R`.

Convention for the real spinor norm: a reflection in `v` has real spinor
norm `+1` exactly when `(v, v) < 0`. The source fixes this normalization by
the statement that the reflection in a vector of norm 2 of the summand `U`
acts trivially on `D(N)` and has real spinor norm `-1` (source 319-321).

Hence `pi_N` restricted to `O^+(N)` is onto `O(D(N))` (source 337-340): an
element of `O(N)` of real spinor norm `-1` is multiplied by that
reflection, which does not change its image. The kernel of the restriction
is the stable positive kernel `K(N) = ker(pi_N) cap O^+(N)`.

## D-4. The modular group

For `h` in `M(1/2) = E10` primitive of positive norm (source 471-498):

- `O(M, h) = O(E10, h)` is the stabilizer of `h`;
- `H_h = gamma pi_M(O(M, h)) gamma^{-1} <= O(D(N))`;
- `Gamma_h = pi_N^{-1}(H_h)` and `Gamma_h^+ = Gamma_h cap O^+(N)`.

By D-3, `pi_N` maps `O^+(N)` onto `O(D(N))` and `Gamma_h^+` is the preimage
of `H_h` under this map, so

    [O^+(N) : Gamma_h^+] = |O(D(N))| / |H_h| = 46998591897600 / |H_h|.

`|H_h| = |pi_M(O(M, h))|`, because conjugation by `gamma` is a bijection.
The source computes the degree of `M_{En,h} -> M_{En}` as this index,
`[O^+(F_2^10) : bar Gamma_h]` (source 697-700).

## D-5. The public call

The consumer is `_gamma_h` of `tests/acceptance/test_boundaries.sage:241-255`
with its cached setup `_enriques_transport` (lines 223-238):

```python
involution = Involutions.I_En                       # sage_extensions.catalogue
invariant = involution.primitive_extension().invariant
transport = lattice(E10_gram).twist(2).Isom(invariant).an_element()
polarization = invariant.inclusion()(transport(element(transport.domain(), face_polarization)))
anti_invariant_group = involution.polarized(polarization).coinvariant_extension_subgroup()
anti_invariant = anti_invariant_group.supergroup().domain()
group = anti_invariant_group.intersection(anti_invariant.O_plus())
```

followed by `group.group_generators()` and, per generator,
`discriminant_morphism()`. The "public lattices" `M_pub`, `N_pub` are
`invariant` and `anti_invariant` of this call; the "public family" is the
tuple `group.group_generators()` in the returned order; `tau` is
`transport`. The provider defines the returned group as the preimage of
`gamma rho(O(L^f, h)) gamma^{-1}` with
`gamma = involution.primitive_extension().glue()`
(`sage_extensions/categories/lattice_centralizers.py`,
`coinvariant_extension_subgroup`, at provider `8e99cb6`).

No check of sections D-1 to D-7 makes this call.

## D-6. The three cases

From `tests/fixtures/enriques_87_polarizations.json` (fields
`face_polarization`, in the basis of D-1, and `walls`; source, table
`table_subgroups1`, lines 709, 712, 715) and
`tests/fixtures/enriques_classical_indices.json`:

| Case | Degree `h^2` | `face_polarization` | `gamma_h_over_stable_order` | `index_in_O_plus_N` | Published count |
| --- | --- | --- | --- | --- | --- |
| 1 | 2 | `(-1,-1,0,0,0,0,0,0,0,0)` | 696729600 | 67456 | `2^7 * 17 * 31` double plane representations (Barth–Peters, *Automorphisms of Enriques surfaces*, Invent. Math. 73 (1983), Theorem 3.9, p. 398) |
| 4 | 6 | `(-2,-2,-1,1,1,-2,-2,-2,2,-1)` | 17418240 | 2698240 | `2^11 * 5 * 17 * 31` sextic realizations (Barth–Peters, Theorem 3.10), halved because `h` and `h + K_S` give projectively inequivalent models: `2^10 * 5 * 17 * 31` (source 1291-1297) |
| 7 | 10 | `(-3,-3,-2,2,1,-4,-4,-3,3,-3)` | 3628800 | 12951552 | `2^14 * 3 * 17 * 31` Reye congruences (Barth–Peters, Theorem 3.11), halved likewise: `2^13 * 3 * 17 * 31` (source 1305-1311) |

`67456 = 2^7 * 17 * 31`, `2698240 = 2^10 * 5 * 17 * 31`,
`12951552 = 2^13 * 3 * 17 * 31`, and in each row
`gamma_h_over_stable_order * index_in_O_plus_N = 46998591897600`.

Erratum of the degree-2 prose. The pinned preprint prints `2^7 * 7 * 31`
for the number of double plane representations and a quotient that follows
from it (source 1275, 1278-1280). The printed index `2^7 * 7 * 31 = 27776`
would give a group of order `46998591897600 / 27776 = 1692057600`, which is
not the order `2^14 * 3^5 * 5^2 * 7 = 696729600` of the source's own table
(case 1, line 709); with that order the index is
`46998591897600 / 696729600 = 67456 = 2^7 * 17 * 31`, the count of
Barth–Peters, Theorem 3.9. The fixture records
both printed locators under `prepublication_erratum`. The fixture values
stand and no expectation is changed.

## D-7. Stabilizer of h from the Coxeter data

**The group.** Let `alpha_{-1}, alpha_0, ..., alpha_8` be the ten
`simple_roots` of `tests/fixtures/e10_fundamental_domain.json` (labels -1,
0, 1, ..., 8; norm -2; source 532-546), `s_i` the reflection
`v -> v + (v, alpha_i) alpha_i`, with matrix `1 + alpha_i alpha_i^T G` on
column coordinates, and `W(E10)` the group that the ten `s_i` generate.
`O(E10) = {1, -1} x W(E10)` (fixture field
`orthogonal_group_equals_weyl_group`, with the fixture's `source` locators;
source 589-592 writes the statement as `O(U + E8(-1)) = W(U + E8(-1))`).

**Reduction to `W(E10)`.** The form has signature `(1, 9)`, so the vectors
of positive norm form two open cones `C` and `-C`, and two vectors of
positive norm lie in the same cone exactly when their pairing is positive.
For `v` of positive norm and a root `alpha` of norm -2,
`(v, s_alpha(v)) = (v, v) + (v, alpha)^2 > 0`, so every reflection in a
root, and therefore `W(E10)`, preserves `C`; `-1` exchanges `C` and `-C`.
If `-w` (`w` in `W(E10)`) fixed a vector `h` of positive norm, `w` would
send `h` to `-h` in the other cone. Hence `O(E10, h) = W(E10)_h`, under
either reading of the source's statement.

**The stabilizer is a standard parabolic subgroup.** The ten roots are a
basis of `E10 tensor R`, with `(alpha_i, alpha_i) = -2` and
`(alpha_i, alpha_j)` in `{0, 1}` for `i != j`. With `B = -(x, y)/2`,
`B(alpha_i, alpha_i) = 1`, `B(alpha_i, alpha_j) = -cos(pi / m_ij)` with
`m_ij = 2` or `3`, and `s_i(v) = v - 2 B(v, alpha_i) alpha_i`: the `s_i`
are the geometric representation of the Coxeter group with these `m_ij`,
which is faithful (Humphreys, *Reflection groups and Coxeter groups*,
Sections 5.3 and 5.4). `B` is nondegenerate and identifies the space with
its dual, so the closed fundamental chamber of the dual representation is
`{v : B(v, alpha_i) >= 0 for all i} = {v : (v, alpha_i) <= 0 for all i}`.
The stabilizer in a Coxeter group of a point of the closed chamber is the
standard parabolic subgroup `W_J` generated by the simple reflections that
fix it (Humphreys, Theorem 1.12(c) for finite groups and Section 5.13 for
the Tits cone). A vector `h` whose pairings with the ten simple roots are
all non-negative has `-h` in that closed chamber, and `h` and `-h` have the
same stabilizer and the same orthogonal simple roots. Therefore

    O(E10, h) = W_J = <s_j : j in J>,   J = {j : (h, alpha_j) = 0}.

`(W_J, {s_j})` is the Coxeter group of the subdiagram on `J` (Humphreys,
Section 5.5), so when that subdiagram is of finite type `|W_J|` is the
product of the orders of its components: `|W(A_n)| = (n+1)!`,
`|W(E7)| = 2903040 = 2^10 * 3^4 * 5 * 7`,
`|W(E8)| = 696729600 = 2^14 * 3^5 * 5^2 * 7` (Humphreys, Section 2.11,
table of orders). The types of the three subdiagrams in the table below
are the Cartan types that Sage recognises for the Cartan matrices of the
roots of `J` (`CartanMatrix(...).cartan_type()`), which the test compares
with the table.

**The three cases.** Pairings of `h` with the ten simple roots in fixture
order (labels -1, 0, 1, ..., 8):

| Case | Pairings `(h, alpha)` | Labels of `J` (the fixture's `walls`) | Type of `J` | `|W_J|` | Elements of `W_J` trivial on `E10/2E10` | `|H_h|` |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | `(0,1,0,0,0,0,0,0,0,0)` | -1, 1, 2, ..., 8 | `A1 + E8` | `2 * 696729600 = 1393459200` | `{1, -1 on the E8(-1) summand}` | 696729600 |
| 4 | `(0,0,1,0,0,0,0,0,0,0)` | -1, 0, 2, ..., 8 | `A2 + E7` | `6 * 2903040 = 17418240` | `{1}` | 17418240 |
| 7 | `(0,0,0,0,0,0,0,0,0,1)` | -1, 0, 1, ..., 7 | `A9` | `10! = 3628800` | `{1}` | 3628800 |

**The image.** By D-2 and D-3, `pi_M(O(M, h))` is the group of reductions
modulo 2 of `W_J`, generated by the reductions of the `s_j`, `j` in `J`,
and `|H_h| = |pi_M(O(M, h))|` is `|W_J|` divided by the number of elements
of `W_J` that are trivial modulo 2.

The sixth column is established by finite computation and is not an input
of any check: the order of the subgroup of `GL_10(F_2)` generated by the
reductions is computed from the generators, `|W_J|` is computed from the
type, and their quotient is the number of elements of `W_J` trivial modulo
2 (2, 1, 1). In case 1 the roots of labels 1, ..., 8 have zero coordinates
on `U` and span the summand `E8(-1)`; the 15th power of the product of
their eight reflections is an element of `W_J` equal to
`diag(1, 1, -1, ..., -1)`, which is `-1` on `E8(-1)`, not the identity, and
trivial modulo 2. (The Coxeter number of `E8` is 30 and its exponents 1, 7,
11, 13, 17, 19, 23, 29 are odd, so the 15th power of a Coxeter element has
all eigenvalues -1: Humphreys, Sections 3.16 to 3.19. The check multiplies
the matrices and does not use this.)

**The form on `F_2^10`.** The reductions preserve `x -> (x, x)/2 mod 2`
(D-2). This form is nondegenerate (`det G = -1`) and has
`2^9 + 2^4 = 528` singular vectors, zero included, the count of the even
type; the odd type has `2^9 - 2^4 = 496` (Taylor, *The Geometry of the
Classical Groups*, Theorem 11.5 and its count of singular vectors). The
order of its orthogonal group is

    |O^+_{2n}(q)| = 2 q^{n(n-1)} (q^n - 1) prod_{i=1}^{n-1} (q^{2i} - 1)

at `q = 2`, `n = 5` (Dieudonné, *La géométrie des groupes classiques*, 2nd
ed., Springer 1963, Chap. I §16 and Chap. II §10, and Kondō, *The moduli
space of Enriques surfaces and Borcherds products*, J. Algebraic Geom. 11
(2002), §1: the citations of source 336, which states the resulting
order): `2 * 2^20 * 31 * (3 * 15 * 63 * 255) = 2^21 * 3^5 * 5^2 * 7 * 17 *
31 = 46998591897600`.

**The indices.** `46998591897600 / |H_h|` is 67456, 2698240, 12951552 in
cases 1, 4, 7: the values of D-6.

## Review record

