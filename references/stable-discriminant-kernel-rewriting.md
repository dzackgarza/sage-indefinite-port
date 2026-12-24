# Stable positive discriminant kernel: generating family, factorization and replayable certificate

Owner: issue #80, task T004 (`specs/080-enriques-modular-groups/tasks.md`).
Implementation: `src/sage_indefinite_port/indefinite/stable_congruence.py`.
Packaged certificate: `src/sage_indefinite_port/indefinite/certificates/enriques_stable_positive_kernel.json`.
Independent mathematical review (T010): https://github.com/dzackgarza/sage-indefinite-port/issues/80#issuecomment-8032297088, reviewed revision b278b6f3, decision: accepted.

For an even lattice `L` write `K(L) = ker(O(L) -> O(q_L)) ∩ O^+(L)`: the integral
isometries that act trivially on the discriminant module `A_L = L^vee / L` and have
trivial normalized real spinor sign. For `N = U + U(2) + E8(-2)` this is the group `K`
of T004.

## Interface

This section is the contract between the implementation and the separately authored
acceptance check. Everything in it is normative.

### Conventions

* **Lattice and basis.** A lattice is given by its Gram matrix `G` (symmetric, integral,
  even diagonal, nondegenerate) in a fixed basis `b_1, ..., b_n`; `(x, y) = x^T G y` on
  coordinate columns.
* **Isometries are column matrices.** An isometry `g` is the matrix `M` in `GL_n(ZZ)`
  whose column `j` holds the coordinates of `g(b_j)`; `M^T G M = G`. The matrix of
  `g o h` is `M_g * M_h` (ordinary matrix product). The exact inverse of an isometry is
  `G^{-1} M^T G`, which must be integral.
* **Standard blocks.** A supported lattice is an orthogonal sum of *distinct* standard
  blocks, named by strings:
  * `"U"`: Gram `[[0,1],[1,0]]`, basis `e, f`.
  * `"U(2)"`: Gram `[[0,2],[2,0]]`, basis `e', f'`.
  * `"E8(-2)"`: basis `d_1, ..., d_8`, Gram with `-4` on the diagonal and `2` at the
    positions `(1,2), (2,3), (3,4), (4,5), (5,6), (6,7), (3,8)` and their transposes
    (1-based), `0` elsewhere. This is the block of
    `tests/fixtures/unpolarized_enriques.json`.

  `blocks` is a sequence of these names; the Gram matrix of the lattice is the
  block-diagonal sum of the standard blocks in the order given. The fixture Gram of `N`
  is the lattice with `blocks = ("U", "U(2)", "E8(-2)")`.
* **Real spinor sign.** `positive_frame` is a list of `p` integer coordinate vectors
  spanning a maximal positive definite subspace (`p` is the positive index of inertia;
  the list is empty for a negative definite lattice). With `P` the `n x p` matrix having
  these vectors as columns, `sigma(M) = sign det(P^T G M P)` in `{+1, -1}`, and
  `sigma(M) = +1` when `p = 0`. The determinant is never zero for an isometry, and
  `sigma` does not depend on the frame. It is a homomorphism `O(L) -> {+1,-1}`; a
  reflection in a vector of negative norm has `sigma = +1`, in a vector of positive norm
  `sigma = -1`. `O^+(L) = ker sigma` (the Gritsenko-Hulek-Sankaran normalization used by
  the provider's `O_plus()`).
* **Discriminant classes in dual coordinates.** A point `x` of `L^vee` is recorded by its
  dual-coordinate vector `c` in `ZZ^n`, `c_i = (x, b_i)`. `x` lies in `L` exactly when
  `c` lies in `G * ZZ^n`; two integer vectors `c, c'` denote the same class of `A_L`
  exactly when `G^{-1} (c - c')` is integral. An isometry `M` sends the class of `c` to
  the class of `M . c := (M^{-1})^T c = G M G^{-1} c`. This is a left action:
  `(M_1 M_2) . c = M_1 . (M_2 . c)`. `M` acts trivially on `A_L` exactly when
  `(M - 1) G^{-1}` is integral. For `N` there are `1024` classes.
* **Joint character.** `chi(M) = (sigma(M), action of M on A_L)`. `K(L) = ker chi`.
* **Signed words.** A signed word in an ordered family `(g_1, ..., g_m)` is a JSON list
  of syllables `[i, k]` with `1 <= i <= m` and `k` a nonzero integer (negative exponents
  are inverses). Its value is the matrix product
  `M_{i_1}^{k_1} * M_{i_2}^{k_2} * ... * M_{i_r}^{k_r}` in list order. The empty list is
  the identity. Adjacent syllables may repeat an index.

### Supported hypotheses and the kernel family

The construction is proved (section "Generation proof" of this document) for the block
sets

`{U}`, `{U(2)}`, `{E8(-2)}`, `{U, U(2)}`, `{U, E8(-2)}`, `{U, U(2), E8(-2)}`

in any order of the blocks. Every other request is a conflicting hypothesis and is
rejected with `StableKernelHypothesisError`; in particular

* a block name outside the three standard names, a repeated block, or an empty `blocks`;
* the block set `{U(2), E8(-2)}` (no unimodular hyperbolic plane: the descent of the
  proof does not apply and no family is asserted);
* a Gram matrix that is not exactly the block-diagonal sum of the declared blocks in the
  declared order (wrong size, wrong entries, not symmetric, not integral).

`t(u, a)` denotes the Eichler transvection of an isotropic `u` and an `a` with
`(u, a) = 0`:

`t(u, a)(x) = x - (a, x) u + (u, x) a - (1/2)(a, a)(u, x) u`.

The kernel family of a supported block set is the following ordered list (items whose
blocks are absent are skipped; the order below is the order of the returned family and
of the certificate's `kernel_family`):

1. `s` (needs `U`): `e <-> f`, identity on the other blocks.
2. `c` (needs `U` and `U(2)`): `-1` on `U + U(2)`, identity on `E8(-2)`.
3. `j` (needs `E8(-2)`): `-1` on `E8(-2)`, identity on the other blocks.
4. (needs `U` and `U(2)`): `t(e', e), t(e', f), t(f', e), t(f', f)`.
5. (needs all three): `t(e', d_1), ..., t(e', d_8), t(f', d_1), ..., t(f', d_8)`.
6. (needs `U` and `E8(-2)`): `t(e, d_1), ..., t(e, d_8), t(f, d_1), ..., t(f, d_8)`.

Sizes: `{U}`: 1 (`K = {1, s}`). `{U(2)}`: 0 (`K` is trivial; the family is empty).
`{E8(-2)}`: 1 (`K = {1, j}`). `{U, U(2)}`: 6. `{U, E8(-2)}`: 18. `N`: 39.

### Python entry points

Module `sage_indefinite_port.indefinite.stable_congruence`. Matrix arguments may be Sage
integer matrices or nested sequences of Python/Sage integers, except the argument of
`recognized_blocks`, which is a Sage matrix; returned matrices are Sage
matrices over `ZZ` in the column convention above. Where a function takes `gram` and
`blocks`, they are passed together: `blocks` is the hypothesis, `gram` the lattice it is
claimed for. The two operations of T005 at the end of the list take `gram` alone, for a
lattice given on any basis.

```python
class StableKernelHypothesisError(ValueError): ...
class StableKernelMembershipError(ValueError): ...
class StableKernelCertificateError(ValueError): ...

def standard_gram(blocks) -> Matrix
    # Block-diagonal Gram matrix of the declared blocks, in order.

def recognized_blocks(gram) -> tuple[str, ...] | None
    # `gram` is a Sage matrix. The block order (a tuple of block names of a supported
    # block set) whose standard_gram is exactly `gram`, or None when `gram` equals no
    # supported standard Gram matrix. Used by the consumer to decide whether a lattice
    # is in the proved domain.

def stable_positive_kernel_generators(gram, blocks) -> tuple[Matrix, ...]
    # The ordered kernel family above (possibly empty). No orbit, group or certificate
    # is computed. Raises StableKernelHypothesisError on conflicting hypotheses.

def stable_positive_kernel_generator_names(blocks) -> tuple[str, ...]
    # Names parallel to the family: "s", "c", "j", "t(e',e)", "t(e',f)", "t(f',e)",
    # "t(f',f)", "t(e',d1)", ..., "t(f',d8)", "t(e,d1)", ..., "t(f,d8)".

def real_spinor_sign(gram, matrix, positive_frame=None) -> int
    # sigma(matrix) in {+1, -1}. With positive_frame=None a frame is computed from gram.

def acts_trivially_on_discriminant(gram, matrix) -> bool

def is_stable_positive_kernel_element(gram, matrix) -> bool
    # matrix is integral, an isometry of gram, sigma = +1 and trivial on A_L.

def evaluate_signed_word(matrices, word) -> Matrix
    # Value of a signed word (syllable list) in the ordered family `matrices`.
    # `matrices` must be nonempty unless the word is empty and `rank` is given:
    # evaluate_signed_word((), [], rank=n) is the n x n identity.

def factor_stable_positive_kernel_element(gram, blocks, matrix) -> list[list[int]]
    # Complete factorization: a signed word W in stable_positive_kernel_generators(gram,
    # blocks) with evaluate_signed_word(family, W, rank=n) == matrix. Terminates for
    # every element of K(L). Raises StableKernelMembershipError when `matrix` is not an
    # element of K(L) (not integral, not an isometry, sigma = -1, or nontrivial on A_L),
    # and StableKernelHypothesisError on conflicting hypotheses. The returned word is
    # checked by exact evaluation before it is returned.
    # There is no iteration cap and no size limit: StableKernelMembershipError is a
    # verdict of non-membership and is never raised because a descent is long. The
    # number of syllables is not bounded by a function of the rank; it can grow like
    # the square root of the largest entry (section "Factorization procedure"), so
    # the running time on a genuine element is unbounded in the entries.

def build_stable_positive_kernel_certificate(gram, blocks) -> dict
    # Builds the certificate (schema below) for the declared lattice: ambient lifts,
    # spinor stage, one discriminant stage per base class, Schreier residual words and
    # normality words. Enumerates points of A_L and their transporters only.
    # For N this takes minutes; the packaged file is its committed output.

def load_enriques_stable_positive_kernel_certificate() -> dict
    # The packaged certificate for N, parsed from
    # sage_indefinite_port/indefinite/certificates/enriques_stable_positive_kernel.json.

def verify_stable_positive_kernel_certificate(certificate) -> dict
    # Full replay of every statement listed under "Replay obligations". Returns
    #   {"orbit_sizes": [int, ...],            # one per stage, in stage order
    #    "kernel_index_in_ambient": int,       # product of all orbit sizes
    #    "kernel_index_in_positive": int,      # product over the discriminant stages
    #    "kernel_family_size": int,
    #    "schreier_records": int}              # number of residual records replayed
    # Raises StableKernelCertificateError on any failed obligation, including a missing,
    # extra or wrong residual, and StableKernelHypothesisError when the certificate's
    # lattice does not carry its declared blocks. The indices are derived from the
    # replayed orbits; the certificate contains no index field. The schema below is
    # closed: an object with a field the schema does not list (at the top level, in
    # "lattice", in a kernel_family or ambient_lifts entry, in a normality entry, in
    # a stage, or in an orbit entry) raises StableKernelCertificateError.
    # "kernel_index_in_ambient" is [Gamma : K(L)] for the group Gamma generated by the
    # certificate's ambient_lifts and kernel_family; the verifier does not decide
    # whether Gamma = O(L).

def classical_character_order(blocks) -> int
    # |{+1,-1}^[p>0] x O(q_L)| by closed formula: p the positive index of inertia,
    # |O(q_L)| = |O^+_{2m}(2)| with m = [U(2) in blocks] + 4 [E8(-2) in blocks]
    # (1 for m = 0). Values: {U}: 2, {U(2)}: 4, {E8(-2)}: 348364800, {U, U(2)}: 4,
    # {U, E8(-2)}: 696729600, N: 93997183795200.

def certified_kernel_index(blocks) -> int
    # [O(L) : K(L)] for a supported block order (a tuple). Replays the packaged
    # certificate for ("U", "U(2)", "E8(-2)") and a certificate built on the spot for
    # every other supported order, and requires the replayed [Gamma : K(L)] to equal
    # classical_character_order(blocks); by the section "Indices for the supported
    # block sets" that equality proves Gamma = O(L). Raises
    # StableKernelCertificateError when the replay fails or the product differs (the
    # value [Gamma : K] is then not returned), StableKernelHypothesisError on
    # conflicting hypotheses. Cached per block order.

def stable_positive_kernel_transport(gram) -> tuple[tuple[str, ...], Matrix]
    # (blocks, P) for the Gram matrix of a lattice L on any basis: P is an integer
    # matrix with integer inverse and P.transpose() * gram * P == standard_gram(blocks);
    # column j of P holds the coordinates, on the basis of L, of the image of the j-th
    # basis vector of the standard lattice. Transport rule: `blocks` is the one of the
    # six orders ("U",), ("U(2)",), ("E8(-2)",), ("U", "U(2)"), ("U", "E8(-2)"),
    # ("U", "U(2)", "E8(-2)") whose standard Gram matrix has the rank and the absolute
    # determinant of `gram` (the six pairs (2, 1), (2, 4), (8, 256), (4, 4), (10, 256),
    # (12, 1024) are distinct), also when `gram` is the standard Gram matrix of another
    # order of the same blocks. P is the identity when gram == standard_gram(blocks);
    # otherwise it is the column matrix of the isometry that the port's
    # EichlerRecursion().isometry returns from the standard lattice to L, checked by
    # the two identities above before it is returned (StableKernelCertificateError if
    # one fails). No search is made. The value is retained for the process: equal
    # `gram` gives equal values, and the returned P is immutable.
    # Raises StableKernelHypothesisError when `gram` is not a square symmetric integer
    # matrix, when its rank and absolute determinant are those of no supported block
    # set, or when L is not isometric to the standard lattice of `blocks`.
    # For a lattice isometric to N, blocks == ("U", "U(2)", "E8(-2)").

def public_family_kernel_word(gram, family, matrix) -> list[list[int]]
    # For an ordered family of integer matrices that contains every transported kernel
    # generator P * G_i * P^{-1} (G_1, ..., G_m = stable_positive_kernel_generators(
    # standard_gram(blocks), blocks), (blocks, P) = stable_positive_kernel_transport(
    # gram)) and for `matrix` in K(L): a signed word W in `family` with
    # evaluate_signed_word(family, W, rank=n) == matrix. The word of P^{-1} * matrix * P
    # by factor_stable_positive_kernel_element(standard_gram(blocks), blocks, .) is
    # rewritten syllable by syllable: [i, e] becomes [p_i, e], p_i the first position
    # (from 1) at which P * G_i * P^{-1} occurs in `family`, by exact matrix equality.
    # Raises StableKernelMembershipError when `matrix` is not an element of K(L) (not
    # integral, wrong size, not an isometry of `gram`, sigma = -1, or nontrivial on
    # A_L), StableKernelCertificateError when some P * G_i * P^{-1} is not a member of
    # `family`, and StableKernelHypothesisError when `gram` has no transport.
    # Membership is decided before the family is read. A word in an element of the
    # public family outside K(L) has an image-lift part and is not in the domain.
```

For the packaged certificate, `kernel_family[k]["matrix"]` equals
`stable_positive_kernel_generators(gram_N, ("U", "U(2)", "E8(-2)"))[k]` for every `k`.

### Certificate JSON schema

All matrices are lists of rows of integers in the column convention. Indices into
generator families are 1-based; indices into an orbit list are 0-based.

```
{
  "schema": "sage-indefinite-port/stable-positive-kernel-certificate/v1",
  "lattice": {
    "blocks": ["U", "U(2)", "E8(-2)"],      # the declared hypothesis
    "gram": [[...], ...]                    # n x n
  },
  "positive_frame": [[...], ...],           # p integer vectors of length n (may be [])
  "kernel_family": [                        # the family Y = (y_1, ..., y_m), ordered
    {"name": "s", "matrix": [[...], ...]}, ...
  ],
  "ambient_lifts": [                        # the family S_0 = (x_1, ..., x_l), ordered
    {"name": "z", "matrix": [[...], ...]}, ...
  ],
  "normality": [                            # one entry for every lift i and e in {1,-1}
    {"lift": i, "exponent": e,
     "words": [W_1, ..., W_m]}              # x_i^e * y_k * x_i^{-e} = value of W_k in Y
  ],
  "stages": [                               # stage 0 is the spinor stage, then the
    {                                       # discriminant stages in order
      "action": "spinor" | "discriminant",
      "base_point": 1 | [c_1, ..., c_n],    # +1 for "spinor"; dual coordinates otherwise
      "orbit": [
        {"point": 1 | -1 | [c_1, ..., c_n], # orbit[0] is the base point
         "parent": null | q,                # orbit index q < own index (null at index 0)
         "generator": null | g}             # signed 1-based index into this stage's
      ],                                    # generator family S_j
      "schreier_residuals": [               # shape |S_j| x |orbit|
        [W, ...], ...                       # entry [g-1][p]: signed word in Y
      ],
      "stabilizer_lifts": [[g, p], ...]     # defines S_{j+1}; must be [] in the last stage
    }, ...
  ]
}
```

Meaning of a stage `j` with generator family `S_j` (matrices; `S_0` is `ambient_lifts`):

* **Action.** `"spinor"`: `M . eps = sigma(M) * eps` on `{+1, -1}`. `"discriminant"`:
  `M . c = G M G^{-1} c` on dual-coordinate classes; recorded points are arbitrary
  integer representatives and are compared as classes.
* **Transporters.** `T_0 = 1`. For an orbit entry with `parent = q` and `generator = g`:
  `T = S_{|g|}^{sign(g)} * T_q`, and its `point` is `S_{|g|}^{sign(g)} . point_q`. Hence
  `T_p . base_point = point_p` for every orbit index `p`. Orbit points are pairwise
  distinct classes.
* **Schreier generators.** For `g = 1..|S_j|` and every orbit index `p`, the class
  `S_g . point_p` is the orbit point of a unique index `q`, and
  `u(g, p) = T_q^{-1} * S_g * T_p` fixes the base point.
* **Stabilizer lifts.** `S_{j+1}` is the ordered family `(u(g, p) for [g, p] in
  stabilizer_lifts)`. No other matrices enter a stage.
* **Residuals.** Sift `u = u(g, p)` through the later stages `i = j+1, j+2, ...` in
  order: the point `u . base_point_i` must be the orbit point of stage `i` at some index
  `r`; replace `u` by `T_{i,r}^{-1} * u`. After the last stage the remaining matrix `R`
  must equal the value of the signed word `schreier_residuals[g-1][p]` in the kernel
  family. Thus `u(g, p) = T_{j+1,r_{j+1}} * ... * T_{last,r_last} * R`.

### Replay obligations

`verify_stable_positive_kernel_certificate` checks, and an independent replay can check
with integer matrix arithmetic alone:

0. The certificate, its `lattice`, every `kernel_family` and `ambient_lifts` entry,
   every `normality` entry, every stage and every orbit entry is a JSON object with
   exactly the fields of the schema: a missing field and an unknown field are both
   rejected. `name` is a string.
1. `gram` is the block sum of `blocks`; `positive_frame` spans a positive definite
   subspace of dimension equal to the positive index of inertia.
2. Every `kernel_family` and `ambient_lifts` matrix is an integral isometry with integral
   exact inverse. Every `kernel_family` matrix has `sigma = +1` and acts trivially on
   `A_L`.
3. `normality` has exactly one entry per `(lift, exponent)` with `lift` in `1..l` and
   `exponent` in `{1, -1}`, each with `m` words, and every stated conjugation identity
   holds exactly.
4. Stage 0 has action `"spinor"`, all later stages `"discriminant"`. In every stage the
   orbit tree is well formed, the transporters carry the base point to the recorded
   points, the points are pairwise distinct classes, and the orbit is closed under every
   generator of `S_j` (and therefore under inverses). A discriminant orbit has at most
   `|A_L|` points.
5. `schreier_residuals` has exactly `|S_j|` rows of exactly `|orbit|` words; every
   Schreier generator sifts through all later stages and leaves exactly the value of its
   recorded word. `stabilizer_lifts` entries are in range, and the last stage has none.

What the replay proves (section "Certificate theorem"): with `Gamma` the group generated
by `ambient_lifts` and `kernel_family`, the group `<kernel_family>` is normal in `Gamma`,
equals `ker(chi | Gamma)`, and `[Gamma : <kernel_family>]` is the product of the orbit
sizes; `[Gamma ∩ O^+ : <kernel_family>]` is the product over the discriminant stages.
For `N` the replay gives orbit sizes with product `93997183795200` and discriminant
product `46998591897600 = |O(q_N)|`, so `chi(Gamma)` is all of `{+1,-1} x O(q_N)`; with
the generation theorem (`<kernel_family> = K(N)`) this gives `Gamma = O(N)`,
`[O(N) : K] = 93997183795200` and `[O^+(N) : K] = 46998591897600`.

Neither the builder nor the verifier forms an element, a coset or a transversal of
`O(q_N)`: the only finite objects are discriminant classes (at most 1024 per stage),
one transporter per orbit point, and one residual word per (generator, orbit point).

## Result

**Theorem 1 (generation).** Let `L` be the orthogonal sum of the distinct standard blocks
of one of the supported block sets. The kernel family of the Interface generates
`K(L)`. For `N = U + U(2) + E8(-2)` these are 39 explicit integral isometries.

**Theorem 2 (certificate).** If a certificate passes the replay obligations, then, with
`Gamma = <ambient_lifts, kernel_family>` and `K' = <kernel_family>`: `K'` is normal in
`Gamma`, `K' = ker(chi | Gamma)`, and `[Gamma : K']` is the product of the orbit sizes.

**Corollary (Enriques indices).** For `N`: `Gamma = O(N)`,
`[O(N) : K] = 93997183795200` and `[O^+(N) : K] = 46998591897600`.

**Corollary (all supported block sets).** For every supported block set the group
`Gamma` generated by the ambient lifts and the kernel family is `O(L)`, and
`[O(L) : K(L)]` is `2, 4, 348364800, 4, 696729600, 93997183795200` for `{U}`, `{U(2)}`,
`{E8(-2)}`, `{U, U(2)}`, `{U, E8(-2)}`, `N` (section "Indices for the supported block
sets"). `certified_kernel_index` checks the equality that proves this on every call.

Theorem 1 is proved by an explicit Euclidean descent, which is also the complete
factorization procedure (`factor_stable_positive_kernel_element`). Theorem 2 is a
finite replay that uses only integer matrix arithmetic. The two are independent: the
replay never calls the descent, and the descent proof never uses the certificate.

## Source hypotheses

1. **Lattice.** `N = U + U(2) + E8(-2)` in the basis of
   `tests/fixtures/unpolarized_enriques.json`; `K = ker(O(N) -> O(q_N)) ∩ O^+(N)` with
   `O^+` the kernel of the real spinor norm in the Gritsenko-Hulek-Sankaran
   normalization (arXiv:0810.1614, section 1), which is the provider's `O_plus()`.
   The Dutour Sikirić-Hulek groups `Gamma_h` are defined through this `N`
   (`references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex:481-505`).
2. **Why the classical Eichler theorem is not the source.** Gritsenko-Hulek-Sankaran,
   *Abelianisation of orthogonal groups and the fundamental group of modular varieties*
   (J. Algebra 322 (2009)), Proposition 3.3 states that the stable positive group of
   `U + U_1 + L_0` is generated by the transvections `t(e, a), t(f, a)` when *both*
   planes are unimodular. `N` contains one unimodular plane and one plane scaled by 2,
   so that statement does not apply; `repair.md` records the same limitation for the
   assertion in `references/complexity/boundary-components.md`. Theorem 1 is the
   `N`-specific replacement. Its proof below is complete and elementary; it borrows
   from Eichler's method only the transvection formula and the Euclidean descent idea.
3. **Two facts about `E8`.** (a) The covering radius of `E8` (roots of norm 2) is 1:
   every point of `E8 ⊗ RR` is within squared distance 1 of a lattice point (Conway and
   Sloane, *Sphere Packings, Lattices and Groups*, Chapter 4, section 8.1, and
   Chapter 21). (b) `E8` is the union of `D8` and `D8 + (1/2,...,1/2)`, and the nearest
   point of `D8` is found by rounding and repairing the parity of the coordinate sum
   (ibid., Chapter 20, sections 2 and 4). (b) is the decoder `_e8_reduce`; (a) is the
   bound it guarantees, which the code also asserts on every call.
4. **Minkowski's lemma.** A finite-order element of `GL_n(ZZ)` congruent to the identity
   modulo 2 has order at most 2 (Minkowski 1887; Newman, *Integral Matrices*, Theorem
   IX.7).
5. **Order of the finite orthogonal group** (used only in the Corollary).
   `|O^+_{2m}(2)| = 2 * 2^{m(m-1)} * (2^m - 1) * prod_{i=1}^{m-1} (2^{2i} - 1)`; for
   `m = 5` this is `46998591897600`. `q_N` has plus type because `A_N` is the orthogonal
   sum of the hyperbolic plane spanned by `e'/2, f'/2` and `E8/2E8`, whose form has
   plus type. The same value is recorded with the surjectivity of `O(N) -> O(q_N)` in
   `references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex:332-336, 481`. The
   Corollary does not assume surjectivity; it derives it.

Conflicting hypotheses are rejected, not approximated: a Gram matrix that is not the
declared block sum, an unknown or repeated block, and the block set `{U(2), E8(-2)}`
raise `StableKernelHypothesisError`. For `U(2) + E8(-2) = E10(2)` the kernel is the
level-2 congruence subgroup of `W(E10)`; the descent below needs an isotropic vector of
divisor 1 and makes no claim there.

## Generation proof

Notation: `e, f` is the basis of `U`, `e', f'` of `U(2)` (`(e', f') = 2`), `D = E8(-2)`
with basis `d_i`. For `d` in `D` write `h(d) = -(d, d)/2`, the norm of `d` in `E8`; it
is a nonnegative even integer. `L_1 = U + D` is the orthogonal complement of `U(2)` in
`N`, and `N = U(2) + L_1`.

**Lemma 0 (the family lies in `K`).** Let `u` in `L` be isotropic and `a` in `L` with
`(u, a) = 0`. Then `t(u, a)` is an integral isometry in `K(L)`, `t(u, a) t(u, b) =
t(u, a + b)`, and `t(u, a)` fixes `u`. The involutions `s, c, j` lie in `K(L)`.

*Proof.* Integrality holds because `(a, a)` is even. The isometry property and the
additivity in `a` are direct computations with `(u, u) = (u, a) = (u, b) = 0`. For `x`
in `L^vee` the numbers `(a, x), (u, x)` are integers, so `t(u, a)(x) - x` lies in `L`:
the action on `A_L` is trivial. `r -> t(u, r a)`, `r` real, is a path of real isometries
from the identity, and `sigma` is continuous on `O(L ⊗ RR)` with values `+1, -1`, so
`sigma(t(u, a)) = +1`. `s` is the reflection in `e - f` of norm `-2`: it fixes the frame
vector `e + f`, so `sigma = +1`, and it is the identity on the non-unimodular blocks.
`c` negates both frame vectors `e + f` and `e' + f'` (determinant `+1` on the frame)
and acts on `A_{U(2)}`, a group of exponent 2, as `-1 = +1`. `j` fixes the frame and
acts on `A_D` of exponent 2 as `-1 = +1`. QED.

**Lemma 1 (reduction in `E8(-2)`).** For `d` in `D` and an integer `q >= 1` there is
`y` in `D` with `h(d - q y) <= q^2`.

*Proof.* Hypothesis 3(a) applied to the point `d / q`. QED. `_e8_reduce` computes such
a `y` exactly (nearest point of `D8` and of its translate) and asserts the inequality.

**Lemma 2.** An isometry of `D = E8(-2)` acting trivially on `A_D` is `+1` or `-1`.

*Proof.* `A_D = (1/2)D / D`, so such a `g`, viewed in `O(E8)`, is congruent to 1 modulo
`2 E8`. `O(E8)` is finite, so `g^2 = 1` by hypothesis 4. For `x` in `E8` both
`(x + g x)/2 = x + (g x - x)/2` and `(x - g x)/2` lie in `E8`, hence `E8` is the
orthogonal sum of the `+1` and `-1` eigenlattices of `g`. `E8` is indecomposable, so one
of them is zero. QED.

In the transvection formulas below, for `v = alpha e + beta f + m` with `m` in
`U(2) + D` and `a` in `D`:

* `t(f, a) v = alpha e + (beta - (a, m) - (a,a) alpha / 2) f + (m + alpha a)`,
* `t(e, a) v = (alpha - (a, m) - (a,a) beta / 2) e + beta f + (m + beta a)`,

and for `u = gamma e' + delta f' + n` with `n` in `L_1` and `a` in `L_1`:

* `t(f', a) u = gamma e' + (delta - (a, n) - (a,a) gamma) f' + (n + 2 gamma a)`,
* `t(e', a) u = (gamma - (a, n) - (a,a) delta) e' + delta f' + (n + 2 delta a)`.

### Step A: the image of `e'` (block sets containing `U` and `U(2)`)

Let `g` be in `K(L)` and `u = g(e')`. Since `g` is trivial on `A_L` and `e'/2` is in
`L^vee`, `u - e'` lies in `2L`. Write `u = gamma e' + delta f' + 2 n'` with `gamma` odd,
`delta` even and `n' = alpha' e + beta' f + d'` in `L_1`. These parities are preserved by
every element of `K(L)`. Isotropy of `u` reads

`gamma delta + (n', n') = 0`, `(n', n') = 2 alpha' beta' - 2 h(d')`.   (1)

`t(f', a)` replaces `n'` by `n' + gamma a` and `t(e', a)` replaces it by `n' + delta a`
(`a` in `L_1`); the coefficient not named is then determined by (1).

**Lemma A (small representatives).** Let `q >= 1` and `n'` in `L_1`. Reduce `d'` to
`d'' = d' - q y` with `H := h(d'') <= q^2` (Lemma 1), let `a_0, b_0` be the residues of
`alpha', beta'` modulo `q`, and choose

1. if `a_0 != 0`: `alpha''` the residue of least absolute value (`0 < |alpha''| <= q/2`)
   and `beta''` congruent to `b_0` with `alpha'' beta''` nearest to `H`;
2. else if `b_0 != 0`: the same with the roles of `alpha, beta` exchanged;
3. else `(alpha'', beta'') = (0, 0)` if `2H < q^2`, and `(q, q)` otherwise.

Then `n'' = alpha'' e + beta'' f + d''` is congruent to `n'` modulo `q L_1`, and
`|(n'', n'')| < q^2` in cases 1 and 2, and in case 3 unless `2H = q^2`.

*Proof.* In cases 1 and 2 the products `alpha'' beta''` available form an arithmetic
progression of step `|alpha''| q <= q^2/2`, so the nearest one is within `q^2/4` of `H`
and `|(n'',n'')| = 2|alpha'' beta'' - H| <= q^2/2`. In case 3 the value is `2H < q^2`
or `2q^2 - 2H`, and `H <= q^2` gives `2q^2 - 2H < q^2` exactly when `2H > q^2`. QED.

**Descent.** Repeat, with the state `(gamma, delta, n')`:

* (A0) If `|gamma| = 1`: apply `t(f', -gamma n')`. Then `n' = 0`, and (1) gives
  `delta = 0`: `u = gamma e'`. Stop.
* (A2) If `delta != 0` and `|delta| < |gamma|`: apply Lemma A with `q = |delta|` through
  `t(e', a)`. The exceptional case of Lemma A (case 3 with `2H = q^2`) cannot occur.
  In that case Lemma A selects `n'' = q e + q f + d''`, and
  `(n'', n'') = 2 q^2 - 2H = q^2`. The move `t(e', a)` leaves `delta` unchanged, so
  relation (1) for the image gives the new `gamma = -(n'', n'')/delta = ∓q`. Here
  `q = |delta|` is even, so the new `gamma` would be even; but `gamma` is odd for the
  image of `e'` under every element of `K(L)`, and `t(e', a) g` is in `K(L)`. Hence
  `|(n'', n'')| < delta^2` and by (1) the new `gamma` satisfies `|gamma| < |delta|`.
  (The argument concerns only the representative that Lemma A selects. Other elements
  of the coset `n' + q L_1` can have other norms: for `q = 4` and `H = 8` the coset
  contains elements `n''` with `(n'', n'') = -96`, which is not of the form
  `q^2 (2ij - 1)`; an earlier version of this step asserted that form for the whole
  coset.)
* (A3) If `delta = 0`: let `c` be the positive generator of `{(a, n') : a in L_1}`
  (`n' != 0`, because `u` is primitive and `|gamma| > 1`). `t(e', a)` leaves `n'` and
  `delta = 0` unchanged and replaces `gamma` by `gamma - 2 (a, n')`. If the residue of
  `gamma` modulo `2c` of least absolute value is smaller than `|gamma|`, move to it.
* (A1) Otherwise apply Lemma A with `q = |gamma|` through `t(f', a)`. Here `q` is odd
  and `H` is even, so `2H != q^2`, and `|(n'', n'')| < gamma^2`; by (1) the new `delta`
  satisfies `|delta| < |gamma|`.

*Termination.* `|gamma|` never increases and it decreases at least every third step.
(A2) and a successful (A3) decrease it. After (A1) either `delta != 0`, and the next
step is (A2); or `delta = 0`, and then the next (A3) succeeds: in cases 1 and 2 of
Lemma A the number `c` divides `(f, n'') = alpha''` (or `(e, n'') = beta''`), so
`c <= (|gamma| - 1)/2` and the least residue of `gamma` modulo `2c` has absolute value
at most `c < |gamma|`. In case 3 with `(0, 0)`: `(n'', n'') = -2H = 0` forces `d'' = 0`
and `n'' = 0`, contradicting primitivity for `|gamma| > 1`. In case 3 with `(q, q)`:
`(n'', n'') = 2q^2 - 2H` vanishes only for `H = q^2`, which is odd while `H` is even; so
`delta != 0`. Hence the descent reaches (A0).

If it ends with `u = -e'`, apply `c`. All moves are family elements: `t(e', a)` and
`t(f', a)` for `a` in `L_1` are products of powers of items 4 and 5 of the family by the
additivity of Lemma 0.

### Step B: the image of `f'`

Now `g(e') = e'`. Then `(e', g(f')) = 2` and `g(f') - f'` is in `2L`, so
`g(f') = gamma e' + f' + 2 n'` with `n'` in `L_1` and, by isotropy, `gamma = -(n', n')`.
Since `t(e', a) f' = f' + 2a - (a, a) e'`, the element `t(e', -n') g` fixes `e'` and `f'`.

### Step C: the images of `e` and `f` (block sets containing `U`)

Now `g` fixes `U(2)` pointwise (or `U(2)` is absent), so `g` preserves `L_1 = U + D`,
acts trivially on `A_{L_1} = A_D` and has `sigma = +1`. Let
`v = g(e) = alpha e + beta f + d`. It is isotropic, `alpha beta = h(d)`, which is even,
and `(v, g(f)) = 1`, so exactly one of `alpha, beta` is odd. If `alpha` is even apply
`s`. With `alpha` odd repeat:

* (C0) If `|alpha| = 1`: apply `t(f, -alpha d)`; then `d = 0` and `beta = 0`. Stop.
* (C1) Apply `t(f, a)` with `d + alpha a` reduced modulo `alpha` (Lemma 1). Then
  `|beta| = h(d)/|alpha| <= |alpha|`, and the inequality is strict because `beta` is
  even and `alpha` is odd. `beta = 0` would give `d = 0` and `|alpha| = 1`.
* (C2) Apply `t(e, a)` with `d + beta a` reduced modulo `beta`. Then
  `|alpha| = h(d)/|beta| <= |beta|`, again strictly by parity.

The odd number `|alpha|` strictly decreases through (C1), (C2), so (C0) is reached and
`g(e) = e` or `-e`. For the block sets without `E8(-2)`, `v = alpha e + beta f` is
isotropic and primitive, so it is `±e` or `±f`, and at most the swap is applied.

*The case `g(e) = -e` does not occur.* Then `g(f) = -f + x e + d` with `2x = (d, d)`,
and `t(e, d) g` maps `e -> -e`, `f -> -f`. It preserves `D`, acts trivially on `A_D`, so
it is `-1_U + (±1)_D` by Lemma 2, of spinor sign `-1` (it negates the frame vector
`e + f` and fixes `e' + f'`). All factors have `sigma = +1`: contradiction.

So `g(e) = e`, `g(f) = x e + f + d` with `2x = -(d, d)`, and since
`t(e, a) f = f + a - (a, a) e / 2`, the element `t(e, -d) g` fixes `e` and `f`.

### Step D and conclusion

The remaining element fixes `U` and `U(2)` pointwise and acts on `D` trivially on `A_D`:
by Lemma 2 it is the identity or `j`. Hence every `g` in `K(L)` is a product of family
elements, which proves Theorem 1 for `{U, U(2), E8(-2)}`, `{U, U(2)}` (take `D = 0`,
`H = 0` throughout), `{U, E8(-2)}` (steps C, D) and `{U}` (step C: `K = {1, s}`).
`{E8(-2)}` is Lemma 2 (`sigma` is trivial on a negative definite lattice): `K = {1, j}`.
`{U(2)}`: an isometry maps `e'` to one of `±e', ±f'`; triviality on `A` excludes `±f'`,
and `-1` has `sigma = -1`: `K = 1`. QED.

## Factorization procedure

`factor_stable_positive_kernel_element` first checks membership in `K(L)` (integral,
isometry, `sigma = +1`, `(M - 1) G^{-1}` integral) and then runs steps A to D on the
matrix, multiplying on the left by family elements `k_1, k_2, ..., k_r` until the
identity is reached; the input is `k_1^{-1} k_2^{-1} ... k_r^{-1}`, returned as a signed
word after merging adjacent equal indices. The proof above is the proof that it
terminates for every element of `K(L)`. Every strict-decrease claim of the proof is
asserted at run time and a violation raises `StableKernelMembershipError`, so an input
outside the proved domain cannot produce a wrong word; the returned word is evaluated
and compared with the input before it is returned.

*No cap.* The loops of steps A and C have no iteration limit. Each pass checks the
strict decrease of the positive odd integer `|gamma|` (step A, at least every third
pass) or `|alpha|` (step C), so they terminate on every input, and
`StableKernelMembershipError` is raised only by the membership checks and by a violated
decrease, never because a descent is long.

*Cost.* The word length is **not** that of a Euclidean algorithm in the entries (it is
not logarithmic). The proof bounds it only linearly: a pass of step C lowers the odd
number `|alpha|` by at least 2 and appends at most 16 syllables, so step C contributes
at most `8 |alpha| + 17` syllables, `alpha` the odd one of the two `U`-coefficients of
the image of `e` when step C starts; step A likewise takes at most about
`3 |gamma| / 2` passes, `gamma` the `e'`-coefficient of `g(e')`. Long words do occur. In `U + E8(-2)` let
`u = 2e + 2f + d_1 + d_3` (isotropic) and `g_K = t(u, K (e - f))`. The entries of `g_K`
are quadratic in `K` (largest absolute value `8K^2 + 4K`), and the descent makes exactly
`2K` transvection moves and returns exactly `4K` syllables, for every `K` tried:
`K = 1, 2, 3, 10, 100, 2000, 150000` (for `K = 150000`: 600000 syllables, 94 seconds,
word re-evaluated exactly to `g_K`). So the syllable count grows at least like the
square root of the largest entry. The cause is that the decoder of Lemma 1 guarantees
only `h <= q^2` (covering radius 1, attained at the deep holes of `E8`), which gives
`|beta| < |alpha|` in (C1) but no factor: near a deep hole `|alpha|` decreases by a
bounded amount per pass. The independent review of this task reports the same on a
random product of five family elements of `K(N)` (43240 step-C passes, 241309
syllables); that run is the reviewer's and is not reproduced here. A word of length
logarithmic in the entries would need a different reduction and is not claimed.

## Certificate theorem

Let `S_0 = ambient_lifts`, `Y = kernel_family`, `Gamma = <S_0, Y>`, `K' = <Y>`, and let
stage `j` (`j = 0..r`) have generators `S_j`, base point `b_j`, orbit `O_j` with
transporters `T_p` (`T_p . b_j = p`), and `S_{j+1}` its selected Schreier generators;
`S_{r+1}` is empty. Assume the replay obligations hold.

*Normality.* Obligation 2 gives `K' ⊆ ker chi`. Obligation 3 gives `x K' x^{-1} ⊆ K'`
for `x` and `x^{-1}`, `x` in `S_0`; conjugation by elements of `Y` preserves `K'`. So
`K'` is normal in `Gamma`.

*The chain.* Put `A_j = <S_j> K'` for `j = 0..r+1`; these are subgroups because `K'` is
normal, `A_0 = Gamma`, `A_{r+1} = K'`, and `A_{j+1} ⊆ A_j` because every element of
`S_{j+1}` is a word `T_q^{-1} s T_p` in `S_j`. Every element of `A_{j+1}` fixes `b_j`:
the Schreier generators do by construction and `K'` fixes every point.

*Each step has index `|O_j|`.* Let `C = union over p in O_j of T_p A_{j+1}`, a subset of
`A_j` containing 1. For `s` in `S_j` and `p` in `O_j` with `q = s . p`, obligation 5
gives `s T_p = T_q u(s, p)` and `u(s, p) = T_{j+1, r_{j+1}} ... T_{r, r_r} R` with `R`
in `K'` and each `T_{i, .}` a word in `S_i ⊆ A_{j+1}`; hence `s T_p` lies in
`T_q A_{j+1}`. Because `s` permutes `O_j` (obligation 4), the same identity read
backwards gives `s^{-1} T_q` in `T_p A_{j+1}`. For `k` in `K'`,
`k T_p = T_p (T_p^{-1} k T_p)` lies in `T_p K'`. So `C` is stable under left
multiplication by the generators of `A_j` and their inverses, and `C = A_j`: at most
`|O_j|` cosets. The cosets `T_p A_{j+1}` are distinct for distinct `p` because
`A_{j+1}` fixes `b_j`. So `[A_j : A_{j+1}] = |O_j|`.

*Conclusion.* `[Gamma : K'] = prod |O_j|`, and `[A_1 : K']` is the product over the
discriminant stages; `A_1` is the stabilizer of the spinor point `+1` in `Gamma`, that
is `Gamma ∩ O^+`. Finally an element of `ker(chi | Gamma)` fixes every base point, so
by the coset decomposition it lies in `A_1`, then in `A_2`, ..., then in
`A_{r+1} = K'`. QED.

**Residuals cannot be omitted.** Schreier's lemma gives generators of a point
stabilizer only from *all* Schreier generators. If one replaces them by a few "lifts"
with the same finite image and discards the differences, the group generated can be a
proper subgroup with the same image. Example: the free group on `a, b` mapping to
`(1 2), (3 4)`. Keeping at each stage only the Schreier words with trivial image and a
generating set of the stabilizer image yields `a^2` together with the kernel of
`<b, a b a^{-1}>`, a group on at most 4 generators, while the kernel is free of rank 5.
In a certificate every Schreier generator therefore carries its residual word, and the
normality records account for the conjugates that Schreier's lemma would otherwise
produce one orbit at a time; the verifier rejects a missing residual
(obligation 5). The construction of `references/enriques-kernel-generation.md`
(`character_kernels._joint_kernel_generators`) retains only the trivial-image Schreier
words of a reduced family and has no normality or residual record; the example shows
that its written argument does not establish generation. T004 does not use it.

## Enriques specialization

*Ambient lifts.* `z = -1_U` (spinor sign `-1`, trivial on `A_N`) and the ten
reflections `r_1, ..., r_8` in `d_1, ..., d_8`, `r_9` in `e' - theta`, `r_10` in
`f' - e'`, where `theta = 2d_1 + 4d_2 + 6d_3 + 5d_4 + 4d_5 + 3d_6 + 2d_7 + 3d_8` is the
highest root of the `E8` block. These are the reflections in the vectors of norm `-4`
of `U(2) + E8(-2) = E10(2)` corresponding to a simple system of `E10`; nothing about
`W(E10)` is used beyond the matrices.

*Stages.* Spinor stage on `{+1, -1}`, then the ten base classes `e'/2, f'/2, d_1/2,
..., d_8/2`, a basis of `A_N` over `FF_2`. Replayed orbit sizes:

`2, 527, 256, 120, 56, 27, 16, 10, 6, 2, 1`.

The stabilizer of `e'/2` is generated modulo `K` by `r_1..r_9` (the affine `E8`
reflections, which fix `e'`), that of `e'/2, f'/2` by `r_1..r_8` (`W(E8)`), and the
remaining eight stages take place inside the finite group `W(E8)`, where the stabilizer
lifts are Schreier generators with bounded entries. The certificate holds 9306 Schreier
records; 151 have a nontrivial residual word (words of the form
`t(f', -theta) j`, `t(e', -theta) j` written in the family, and `j`), and 858 normality
words.

*Proof of the Corollary.* By Theorem 2, `|chi(Gamma)| = [Gamma : ker(chi | Gamma)]` is
the product `93997183795200 = 2 * 46998591897600`. `chi(O(N))` is contained in
`{+1,-1} x O(q_N)`, of order `2 * 46998591897600` by hypothesis 5. Hence
`chi(Gamma) = chi(O(N)) = {+1,-1} x O(q_N)`. By Theorem 1, `Gamma` contains
`K = ker chi`, so `Gamma = O(N)`, `[O(N) : K] = 93997183795200` and
`[O^+(N) : K] = 46998591897600`. In particular `O(N) -> O(q_N)` is onto and `O(N)` is
generated by the 11 ambient lifts and the 39 kernel generators. QED.

*The other block sets.* The same argument is carried out, and checked in code, for
every supported block set in the section "Indices for the supported block sets".

*No enumeration of `O(q_N)`.* The builder and the verifier act on at most 1024
dual-coordinate classes per stage and keep one transporter per orbit point
(1023 transporters in all) and one word per Schreier generator. The builder asks GAP
only for the orders of point stabilizers in the permutation action on 1026 points, to
decide which Schreier generators to keep as lifts; the verifier does not use GAP.

*Regeneration.* The packaged file is the output of

```python
from sage_indefinite_port.indefinite import stable_congruence as sc
import json
blocks = ("U", "U(2)", "E8(-2)")
cert = sc.build_stable_positive_kernel_certificate(sc.standard_gram(blocks), blocks)
json.dump(cert, open("enriques_stable_positive_kernel.json", "w"), separators=(",", ":"))
```

(about two minutes with Sage 10.10; the replay takes about 40 seconds).

*Consumer.* `EichlerRecursion.stable_positive_orthogonal_generators` returns the family
as owned isometries with `certified_kernel_index(blocks) = [O(L) : K(L)]` for every
recognized block sum, and keeps its explicit Schreier construction for all other
lattices. Composition with image lifts for `Gamma_h` is T005 (next section).

## Generation of the public `Gamma_h^+` family (T005)

Owner: issue #80, task T005 (`specs/080-enriques-modular-groups/tasks.md`, Unit 2).
Acceptance node:
`tests/test_enriques_gamma_h_composition.py::test_public_preimage_generation_and_residual_factorization`.
This section is the reference text of that node, written by the node's test author: the
source, the input correspondence, the hypotheses, the proof that the returned family
generates the subgroup, and the assertion of the node that discharges each hypothesis.
The independent mathematical review that T005's description requires before its box is
checked had not been made when this text was written; until its record is posted on
#80 the node has no acceptance authority.

### Statement

Let `L` be an even nondegenerate lattice, `rho: O(L) -> O(q_L)` the action on
`A_L = L^vee / L` and `sn: O(L) -> {+1, -1}` the real spinor sign of the Conventions, so
that `O^+(L) = ker sn` and `K(L) = ker rho ∩ ker sn`.

**Proposition 3 (composition).** Let `G` be a subgroup of `O(L)` with
`K(L) ⊆ G ⊆ O^+(L)` and let `F` be a subset of `G` such that

1. `F` contains a generating set of `K(L)`, and
2. the subgroup of `O(q_L)` generated by `rho(F)` contains `rho(G)`.

Then `F` generates `G`. Moreover every `g` in `G` is a product `w r` with `w` a word in
`F` such that `rho(w) = rho(g)` and `r = w^{-1} g` in `K(L)`.

**Lemma 4 (transport).** Let `S` and `L` be lattices with Gram matrices `G_S` and `G_L`
and let `P` in `GL_n(ZZ)` satisfy `P^T G_L P = G_S`. Then `g -> P g P^{-1}` is an
isomorphism `O(S) -> O(L)` that carries `K(S)` onto `K(L)`. In particular, if
`G_1, ..., G_m` generate `K(S)` then `P G_1 P^{-1}, ..., P G_m P^{-1}` generate `K(L)`.

**Theorem 5 (the public family).** Let `N` be the anti-invariant lattice of the Enriques
involution on the K3 lattice `Lambda`, with the basis of the provider's public lattice
object, `h` a polarization and `Gamma_h^+ = pi_N^{-1}(bar Gamma_h) ∩ O^+(N)` the group of
Dutour Sikirić-Hulek. Let `F` be a finite family of integral isometries of `N` such that

- (H1) every member of `F` has real spinor sign `+1` and its action on `A_N` lies in
  `bar Gamma_h`;
- (H2) `F` contains `P G_i P^{-1}` for `i = 1, ..., 39`, where `G_1, ..., G_39` is the
  kernel family of the standard lattice `S = U + U(2) + E8(-2)` (Theorem 1) and `P` is an
  integer matrix with integer inverse and `P^T G_N P = G_S`;
- (H3) the actions of the members of `F` on `A_N` generate `bar Gamma_h`.

Then `F` generates `Gamma_h^+`.

### Source

- The groups: Dutour Sikirić and Hulek, *Moduli of polarized Enriques surfaces --
  computational aspects*, arXiv:2302.01679, vendored at
  `references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex`. Lines 477-480 define
  `O(M, h)`; lines 481-487 identify `(D(M), q_M)` with `(D(N), -q_N)` through the K3
  lattice; lines 489-498 define `Gamma_h = pi_N^{-1}(pi_M(O(M, h)))` and
  `Gamma_h^+ = Gamma_h ∩ O^+(N)`; lines 500-503 define `bar Gamma_h = pi_M(O(M, h))`;
  lines 301-302 and 320-321 fix `O^+` as the kernel of the real spinor norm in the
  normalization in which a reflection in a vector of negative norm has norm `+1`.
- The stabilizer of a polarization: lines 513-547 give the Gram matrix of
  `M(1/2) = U + E8(-1)` and the ten simple roots of a fundamental domain of its Weyl
  group; lines 666-670 take the cone `H` on the dual vectors as "our chosen fundamental
  domain of the group `O(U + E_8(-1))`" and state that "the stabilizer of a point `x` in
  `H` is generated by the reflections corresponding to the facets of `H` in which `x` is
  contained", with the reference Humphreys, *Reflection groups and Coxeter groups*,
  Theorem 4.8 and Theorem 1.12.c, and conclude that "a group `Gamma_h^+` is determined by
  the set of roots to which `h` is orthogonal to". This text imports that statement for
  `O(M, h) = O(M(1/2), h)` (line 479) as the paper applies it.
- The table rows: line 814, case 87, `S = ∅`, order 1; line 813, case 86, `S = {4}`,
  order 2. The frozen copies are `tests/fixtures/enriques_87_polarizations.json` (rows
  `case = 87, 86`: `walls`, `face_polarization`, `group_order`) and
  `tests/fixtures/e10_fundamental_domain.json` (`gram`, `simple_roots`).
- The glue: for a primitive sublattice `M` of an even unimodular lattice `Lambda` with
  orthogonal complement `N`, the group `Lambda / (M + N)` is the graph of an isomorphism
  `gamma: A_M -> A_N` with `q_N(gamma y) = -q_M(y)` (paper lines 481-487; Nikulin,
  *Integral symmetric bilinear forms and some of their applications*, Izv. Akad. Nauk
  SSSR Ser. Mat. 43 (1979), section 1; the proposition number is not given here because
  the text was not open when this was written, and the proof that this text uses is
  written out below).
- The kernel family: Theorem 1 of this document (reviewed, T010).

### Input correspondence

- **The subgroup.** The node builds the subgroup object by the public calls of
  `_gamma_h` (`tests/acceptance/test_boundaries.sage:224-255`), which it restates and
  does not import: `Involutions.I_En`; `primitive_extension()` with its `invariant`
  lattice `M` and K3 lattice `Lambda`; an isometry `E10(2) -> M` taken from the `Isom`
  homset; the polarization `h` of the fixture carried to `M` and included in `Lambda`;
  `polarized(h).coinvariant_extension_subgroup()`; its ambient lattice `N`; the
  intersection with `N.O_plus()`. The port is loaded by importing
  `sage_indefinite_port.indefinite.marked_lattices`, as the acceptance consumer's
  `require` does, before the subgroups are built.
- **Coordinates.** The Gram matrix of `N` and the matrix of an isometry are taken on
  `module_generating_set()` in that order, column `j` holding the image of the `j`-th
  basis vector (the Conventions of this document and of
  `specs/080-enriques-modular-groups/contracts/public-family-words.md`).
- **`bar Gamma_h` in these coordinates.** The node reads the two inclusions
  `M -> Lambda` and `N -> Lambda` as integer matrices `B_M`, `B_N`, checks that they
  reproduce the Gram matrices, that `M` and `N` are orthogonal and primitive (all
  elementary divisors 1), that `Lambda` is even unimodular and that
  `|det [B_M | B_N]| = 2^10`. The columns of `[B_M | B_N]^{-1}` are the components
  `(m, n)` in `M^vee + N^vee` of the basis vectors of `Lambda`. For the root `alpha`
  (label 4) carried to `M` by the same isometry as `h`, the node solves
  `2 m = alpha` modulo `2M` over `FF_2` for an element `lambda = m + a` of `Lambda` and
  takes `a`, so that `a + N = gamma(alpha/2 + M)`.
- **The published walls and orders.** The node computes the simple roots orthogonal to
  `h` from the fixture's Gram matrix and roots, and compares them with the fixture's
  `walls` and the published sets (`∅` and `{4}`); the order of the parabolic subgroup
  (1, and 2 for one root) is compared with `group_order` and the published orders.

### Hypotheses

1. `Lambda` is even unimodular, `M` is primitive in `Lambda` and `N = M^perp`. (Checked
   in the node on the provider's matrices as listed above; `M` and `N` are the invariant
   and anti-invariant lattices of the catalogue involution.)
2. `A_N` is 2-elementary: `2 N^vee ⊆ N`. (Checked: `2 G_N^{-1}` is integral.) `N` has
   signature `(2, 10)` and `|det| = 2^10`. (Checked.)
3. The ten fixture roots bound a fundamental domain `H` of `O(U + E8(-1))` in the sense
   of the paper, `h` lies in `H`, and the subgroup of `O(U + E8(-1))` fixing `h` is
   generated by the reflections in the fixture roots orthogonal to `h`. (Imported from
   the paper, lines 530-533 and 666-670, quoted under "Source". Checked in the node:
   the lattice is even unimodular of signature `(1, 9)`; the roots have norm `-2`, form
   a `ZZ`-basis and have the Coxeter diagram `T_{2,3,7}`; `(h, h) > 0` and
   `(h, r) >= 0` for the ten roots; the reflection in the root 4 fixes `h` in case 86
   and moves it in case 87.)
4. Theorem 1 for the block set `{U, U(2), E8(-2)}`: the 39 named matrices generate
   `K(S)`. (This document; the node rebuilds the 39 matrices from their definitions and
   checks that each lies in `K(S)`.)
5. The subgroup object is `Gamma_h^+`: the provider's
   `coinvariant_extension_subgroup()` is `pi_N^{-1}(bar Gamma_h)` and `O_plus()` is
   `O^+(N)`. (The provider's construction. The node does not take the equality on
   trust for the image: it compares the provider's retained image
   `group.discriminant_image()` with the independently computed `bar Gamma_h`, as
   subgroups, and checks the provider's membership predicate on the independent lift
   `s_v` below, admitted in case 86 and refused in case 87.)

### Proof

*Proposition 3.* `<F> ⊆ G` because `F ⊆ G`. Let `g` in `G`. By hypothesis 2 of the
Proposition `rho(g)` lies in `<rho(F)> = rho(<F>)`, so there is a word `w` in `F` and
inverses with `rho(w) = rho(g)`. Put `r = w^{-1} g`. Then `rho(r) = 1`, and `sn(r) = 1`
because `w` and `g` lie in `G ⊆ O^+(L)` and `sn` is a homomorphism. Hence `r` lies in
`K(L)`, which is generated by a subset of `F` (hypothesis 1), and `g = w r` lies in
`<F>`. QED.

The inclusion `G ⊆ O^+(L)` is used: without it the residual of an element of `G` may
have spinor sign `-1`. The inclusion `K(L) ⊆ G` is used for `F ⊆ G`.

*Lemma 4.* `(P g P^{-1})^T G_L (P g P^{-1}) = P^{-T} g^T G_S g P^{-1} = G_L` for `g` in
`O(S)`, and conjugation by `P^{-1}` is the inverse map. Extended rationally, `P` is an
isometry `S ⊗ QQ -> L ⊗ QQ` with `P(S) = L`, hence `P(S^vee) = L^vee`. Therefore
`(P g P^{-1} - 1) L^vee = P (g - 1) S^vee`, which lies in `L = P(S)` exactly when
`(g - 1) S^vee ⊆ S`: the conjugate acts trivially on `A_L` exactly when `g` acts
trivially on `A_S`. If `V` is a maximal positive definite subspace of `S ⊗ RR` then
`P V` is one of `L ⊗ RR`, orthogonal projection commutes with `P`, and the compression
of `P g P^{-1}` to `P V` is the conjugate by `P` of the compression of `g` to `V`; the
two determinants are equal, so `sn(P g P^{-1}) = sn(g)`. QED.

*The glue.* Let `lambda = m + n` and `lambda' = m' + n'` be elements of `Lambda` with
components in `M ⊗ QQ` and `N ⊗ QQ`. The components lie in `M^vee` and `N^vee`, because
`(m, x) = (lambda, x)` is an integer for `x` in `M`. If `m` lies in `M` then
`n = lambda - m` lies in `Lambda ∩ (N ⊗ QQ) = N` (primitivity), and symmetrically, so
`Lambda / (M + N)` projects injectively to `A_M` and to `A_N`; its order is `2^10`, the
order of both, so it is the graph of an isomorphism `gamma: A_M -> A_N`. From
`(lambda, lambda') = (m, m') + (n, n')` in `ZZ`:
`b_N(gamma y, gamma y') = -b_M(y, y')` in `QQ/ZZ`. A pair `(g_M, g_N)` in
`O(M) x O(N)` preserves `Lambda` exactly when `rho(g_N) = gamma rho(g_M) gamma^{-1}`;
this is the identification of `O(D(M))` with `O(D(N))` under which
`bar Gamma_h = gamma pi_M(O(M, h)) gamma^{-1}`.

*The reflection on `A_M`.* `M = E10(2)`, so `M^vee = M/2` and, for a root `alpha` of
`E10` (`b_M(alpha, alpha) = -4`),
`s_alpha(y) = y + (1/2) b_M(y, alpha) alpha = y + 2 b_M(y, alpha/2) (alpha/2)`. For `y`
in `M^vee` the number `2 b_M(y, alpha/2)` is an integer and `2 (alpha/2)` lies in `M`,
so `rho(s_alpha)` is the transvection `y -> y + c(y) (alpha/2)` with
`c(y) = 2 b_M(y, alpha/2) mod 2`. With `a + N = gamma(alpha/2 + M)`:
`gamma rho(s_alpha) gamma^{-1} (z) = z + c(gamma^{-1} z) a`, and
`c(gamma^{-1} z) = -2 b_N(z, a) = 2 b_N(z, a) mod 2`. Hence

`gamma rho(s_alpha) gamma^{-1} = t_a: z -> z + 2 b_N(z, a) a`.

On the dual basis `d_j = G_N^{-1} e_j`: `t_a(d_j) - d_j = 2 a_j a`, where `a_j` are the
coordinates of `a`. `t_a` is not the identity when `a` is not in `N`, because `b_N` is
nondegenerate on `A_N`, and `t_a^2 = 1`.

*An integral lift of `t_a`.* Let `x` in `a + N` with `(x, x) = -1` and `v = 2x`. By
hypothesis 2, `v` lies in `N`, and `(v, v) = -4`. The reflection is
`s_v(y) = y - 2 (y, v)/(v, v) v = y + 2 (y, x) x`. For `y` in `N`, `(y, x)` is an integer
and `s_v(y) = y + (y, x) v` lies in `N`; `s_v` is an involution, so it is an integral
isometry. For `y` in `N^vee`, `2 (y, x) = (y, v)` is an integer, `(y, x) = (y, a)` modulo
`ZZ` and `x = a` modulo `N`, so `s_v(y) - y = 2 b_N(y, a) a` modulo `N`: `rho(s_v) = t_a`.
The spinor sign of `s_v` is `+1` because `(v, v) < 0`. (The node finds two such `x` by a
bounded search and checks each of these statements on the matrices; the product of the
two reflections lies in `K(N)`.)

*`bar Gamma_h` for the two cases.* By hypothesis 3 and the cited stabilizer statement,
`O(M, h)` is generated by the reflections in the simple roots orthogonal to `h`.

- Case 87: `(h, r) = 1` for all ten roots, `O(M, h) = 1`, `bar Gamma_h = 1` and
  `Gamma_h^+ = K(N)`.
- Case 86: `(h, r) = 0` exactly for the root `alpha` with label 4,
  `O(M, h) = {1, s_alpha}`, and `bar Gamma_h = {1, t_a}` of order 2.

*Theorem 5.* `G = Gamma_h^+` satisfies `K(N) ⊆ G ⊆ O^+(N)` by its definition as the
intersection of the full preimage of a subgroup of `O(q_N)` with `O^+(N)`, and
`rho(G) ⊆ bar Gamma_h`. By (H1), `F ⊆ G`. By (H2) and Lemma 4 with Theorem 1, `F`
contains the generating set `P G_1 P^{-1}, ..., P G_39 P^{-1}` of `K(N)`. By (H3),
`<rho(F)> = bar Gamma_h ⊇ rho(G)`. Proposition 3 gives `<F> = G`. QED.

Theorem 5 uses no property of `P` beyond the two identities of (H2), and no property of
the lift part of `F` beyond (H1) and (H3). It does not use the surjectivity of
`O^+(N) -> O(q_N)`: in case 86 the inclusion `bar Gamma_h ⊆ rho(Gamma_h^+)` is given by
the element `s_v`.

### What the node executes

For each of the two cases, on the family `F` returned by the public call
`group.group_generators()`:

| Hypothesis | Assertion of the node |
| --- | --- |
| integrality | every member has an integer column matrix `y` with `y^T G_N y = G_N`; `G_N^{-1} y^T G_N` is integral, is the inverse, and equals the column matrix of the provider's inverse element |
| (H1) | `real_spinor_sign = +1` (compression to a maximal positive frame found by rational Gram-Schmidt); the action on `A_N` (the classes of `y d_j - d_j`) is in the expected set `{1}` or `{1, t_a}`; the provider's predicate admits the member (`g in group`) |
| (H2) | `(blocks, P) = stable_positive_kernel_transport(G_N)` with `blocks = ("U", "U(2)", "E8(-2)")`, `P` integral, `det P = ±1`, `P^T G_N P = G_S`; each `P G_i P^{-1}`, with `G_i` rebuilt in the node, occurs in `F`; in case 87, `F` has exactly these 39 members |
| (H3) | the set of actions on `A_N` reached from the identity by right multiplication with members of `F` is closed and equals the expected set (the search is refused beyond the published order); the subgroup of the provider's `O(A_N)` generated by the discriminant morphisms of `F` equals, by mutual membership of generators, the retained image `group.discriminant_image()` and the image built from `s_v` (or the trivial subgroup); its cardinality is the published order |
| route | during the public call none of the provider's `finite_index_schreier_generators`, `finite_index_schreier_generating_morphism` and the port's `_joint_kernel_generators` is entered; in case 87 also none of `_joint_image_lifts`, `discriminant_generator_lifts`, `subgroup_generator_lifts` |

The factorization of Proposition 3 is then carried out on elements that the node builds
without the family:

- kernel elements `-1`, `s_v s_v'`, `-(s_v s_v')` (built on the public Gram matrix), the
  conjugates `P w P^{-1}` of kernel elements `w` of `S` (an Eichler transvection, a
  reflection of norm `-2` in `U`, a transvection along a non-coordinate isotropic vector,
  a conjugate by an isometry outside `K(S)`, a product), and a mixed product; each is
  checked to lie in `K(N)` by the node's predicates, and the word
  `public_family_kernel_word(G_N, F, k)` must evaluate to it exactly, in the node's own
  evaluation and in `evaluate_signed_word`, and use only positions of transported kernel
  generators;
- in case 86, `g = s_v k` for two kernel elements `k`: the node takes the word `w` of
  the action of `g` from its own search (a word in the lift part), checks that
  `r = w^{-1} g` is a nonidentity element of `K(N)`, and requires
  `w · public_family_kernel_word(G_N, F, r)` to evaluate to `g` exactly.

Refusals: `public_family_kernel_word` raises `StableKernelMembershipError` for `s_v`
(in `Gamma_h^+` in case 86, outside `K(N)`), for the conjugate of the reflection in
`d_1` and for the conjugate of `-1_U` (spinor sign `-1`), and
`StableKernelCertificateError` for the lift part alone and for `F` with one transported
kernel generator removed.

### What is not claimed

- The witnesses are instances of the factorization, not the proof of generation; the
  proof is Proposition 3 with (H1)-(H3) checked on the whole returned family.
- Nothing is claimed for subgroups outside `K(L) ⊆ G ⊆ O^+(L)`, for the other 85 cases
  (carried to #95), or about orbit and stabilizer records (T006).
- The equality of the provider's subgroup object with the paper's `Gamma_h^+`
  (hypothesis 5) is the provider's construction; the node checks its retained image and
  its membership predicate against the independent values and does not reprove it.

## Indices for the supported block sets

Theorem 2 gives `[Gamma : K']` for `Gamma = <ambient_lifts, kernel_family>`; it does not
say that `Gamma` is all of `O(L)`. That is proved here for each supported block set, by
one argument and one integer comparison.

*The target group.* Let `p` be the positive index of inertia of `L` (`p = 0` exactly for
`{E8(-2)}`, where `sigma` is trivial). The joint character `chi` is injective on
`O(L)/K(L)` with values in `T = {+1,-1}^{[p > 0]} x O(q_L)`, so
`[O(L) : K(L)] <= |T|`. `A_L` is the orthogonal sum of `A_{U(2)}` (if `U(2)` is a
block; basis `e'/2, f'/2`, `q(x e'/2 + y f'/2) = x y mod 2`, a hyperbolic plane over
`FF_2`) and `A_{E8(-2)} = E8/2E8` with `q = h/2 mod 2` (if `E8(-2)` is a block; plus
type of dimension 8, hypothesis 5). `U` contributes nothing. Hence `q_L` is a
nondegenerate quadratic form of plus type on `FF_2^{2m}`, `m = [U(2)] + 4 [E8(-2)]`, and
`|O(q_L)| = |O^+_{2m}(2)|` by the formula of hypothesis 5 (`1` for `m = 0`):

| block set | `p > 0` | `m` | `|O(q_L)|` | `|T|` |
|---|---|---|---|---|
| `{U}` | yes | 0 | 1 | 2 |
| `{U(2)}` | yes | 1 | 2 | 4 |
| `{E8(-2)}` | no | 4 | 348364800 | 348364800 |
| `{U, U(2)}` | yes | 1 | 2 | 4 |
| `{U, E8(-2)}` | yes | 4 | 348364800 | 696729600 |
| `{U, U(2), E8(-2)}` | yes | 5 | 46998591897600 | 93997183795200 |

`classical_character_order(blocks)` evaluates `|T|` by this closed formula.

**Proposition.** If a certificate for a supported block set passes the replay and the
product of its orbit sizes equals `|T|`, then `Gamma = O(L)` and
`[O(L) : K(L)] = |T|`; in particular `chi : O(L) -> T` is onto.

*Proof.* By Theorem 1, `K' = <kernel_family> = K(L)`, so `K(L) ⊆ Gamma ⊆ O(L)`. By
Theorem 2, `[Gamma : K(L)]` is the product of the orbit sizes, which is `|T|`. Then
`|T| = [Gamma : K(L)] <= [O(L) : K(L)] <= |T|`, so the indices agree and
`Gamma = O(L)`. QED.

*The check.* `certified_kernel_index(blocks)` replays the certificate, compares the
product with `classical_character_order(blocks)` and raises
`StableKernelCertificateError` on a difference, so the value it returns is
`[O(L) : K(L)]` and never an unexamined `[Gamma : K]`. Replayed orbit sizes (spinor
stage first) and products, for the lifts of `_Model.ambient_lifts`:

| block set | ambient lifts | orbit sizes | product |
|---|---|---|---|
| `{U}` | `z = -1_U` | `2` | 2 |
| `{U(2)}` | `z = -1`, `s' : e' <-> f'` | `2, 2, 1` | 4 |
| `{E8(-2)}` | `r_1..r_8` | `1, 120, 56, 27, 16, 10, 6, 2, 1` | 348364800 |
| `{U, U(2)}` | `z = -1_U`, `s'` | `2, 2, 1` | 4 |
| `{U, E8(-2)}` | `z = -1_U`, `r_1..r_8` | `2, 120, 56, 27, 16, 10, 6, 2, 1` | 696729600 |
| `N` | `z`, `r_1..r_10` | `2, 527, 256, 120, 56, 27, 16, 10, 6, 2, 1` | 93997183795200 |

Every product equals `|T|`. Two of the values are also the classical orders of finite
groups, which is an independent confirmation and not part of the proof:
`|O(U)| = 4 = 2 * |K|` (`O(U) = {±1, ±s}`, `K = {1, s}`), `|O(U(2))| = 4` with `K = 1`,
and `|O(E8(-2))| = |W(E8)| = 696729600 = 348364800 * |{1, j}|`.
