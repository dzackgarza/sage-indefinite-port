# Contract: the kernel transport and kernel words of the public `Gamma_h` family (#80 T005)

Owner: [#80](https://github.com/dzackgarza/sage-indefinite-port/issues/80), task T005 of `specs/080-enriques-modular-groups/tasks.md`. Consumers: T005's own acceptance node (the kernel part of its witnesses) and the unit of User Story 2 of `specs/093-classical-polarization-indices` ([#93](https://github.com/dzackgarza/sage-indefinite-port/issues/93)).

T005 composes the public generating family of a subgroup `G` of `O(L)` that contains the stable positive kernel `K(L)` from T004's kernel family and the image lifts of the port's existing checked routine (`character_kernels._joint_image_lifts`) on the provider's quotient. The subgroups for which the public route returns that family are those with `K(L) ⊆ G ⊆ O^+(L)` on a lattice that has a transport; `specs/080-enriques-modular-groups/repair.md`, section "T005: caller-visible behaviour of the public `Gamma_h` family", states that condition and how `P` is obtained. T004's family is defined on a standard Gram matrix (`recognized_blocks` accepts only a Gram matrix exactly equal to `standard_gram(blocks)`), and the public lattice `L` (for the Enriques consumer, `N_pub = anti_invariant` of `tests/acceptance/test_boundaries.sage:241-255`) comes with another basis. T005 therefore constructs an isometry from the standard lattice to `L`, and T005's task text requires it to "retain an exact witness/factorization proof separating image words from residual-kernel words". This contract names the two operations through which that isometry and the kernel words are read. It adds no public option, result type or caller-selected algorithm: both are functions of the port module that T005 already edits, beside T004's entry points.

## Conventions

Those of `references/stable-discriminant-kernel-rewriting.md`, section "Python entry points" (T004): matrices are Sage matrices over `ZZ` or nested sequences of integers; an isometry of a lattice with a chosen basis is the matrix whose column `j` holds the coordinates of the image of the `j`-th basis vector; a signed word is a list of syllables `[index, exponent]` with 1-based `index` into an ordered family and nonzero integer `exponent`; `evaluate_signed_word(matrices, word, rank=None)` is its exact value.

For a provider lattice `L`, "the Gram matrix of `L`" is the Gram matrix on the basis `L.module_generating_set()`, in that order, and the matrix of an isometry of `L` is taken on the same basis (the convention of `_column_matrix` in `src/sage_indefinite_port/indefinite/recursive.py`).

## Operations

Module `sage_indefinite_port.indefinite.stable_congruence`.

```python
def stable_positive_kernel_transport(gram) -> tuple[tuple[str, ...], Matrix]
```

- Input: the Gram matrix of a lattice `L` on some basis.
- Output: `(blocks, P)`. `blocks` is a block order supported by T004. `P` is a square integer matrix with integer inverse and `P.transpose() * gram * P == standard_gram(blocks)`: column `j` of `P` holds the coordinates, on the given basis of `L`, of the image of the `j`-th basis vector of the standard lattice.
- For a lattice isometric to `U + U(2) + E8(-2)`, `blocks == ("U", "U(2)", "E8(-2)")`.
- The value is a function of `gram`: two calls with equal `gram` return equal values, in one process.
- The public family that T005 returns for a subgroup of `O(L)` contains the matrices `P * G_i * P^{-1}`, where `G_1, ..., G_m` is `stable_positive_kernel_generators(standard_gram(blocks), blocks)` and `P` is the value of this operation at the Gram matrix of `L`.
- Raises `StableKernelHypothesisError` when `L` is not isometric to the standard lattice of a supported block set.
- `blocks` is one of the six orders `("U",)`, `("U(2)",)`, `("E8(-2)",)`, `("U", "U(2)")`, `("U", "E8(-2)")`, `("U", "U(2)", "E8(-2)")`; `P` is the identity when `gram == standard_gram(blocks)`.

```python
def public_family_kernel_word(gram, family, matrix_) -> list[list[int]]
```

- Input: `gram`, the Gram matrix of `L`; `family`, the ordered tuple of the matrices of the generators that the public route returned for a subgroup of `O(L)` that contains `K(L)` (for the Enriques consumer: the matrices of `group.group_generators()` in the returned order); `matrix_`, an integer matrix.
- Output, for `matrix_` in `K(L)`: a signed word `W` in `family` with `evaluate_signed_word(family, W, rank=n) == matrix_` exactly (`n` the rank).
- Method, which is part of the contract because it fixes what the operation computes: with `(blocks, P) = stable_positive_kernel_transport(gram)`, the operation factors `P^{-1} * matrix_ * P` by T004's `factor_stable_positive_kernel_element(standard_gram(blocks), blocks, .)` and rewrites each syllable `[i, e]` of the result as `[p_i, e]`, where `p_i` is the position in `family` of `P * G_i * P^{-1}`. For `matrix_ = P * g * P^{-1}` the work is therefore the factorization of `g` on the standard lattice; for `g = G_i` the word is `[[p_i, 1]]`.
- Raises `StableKernelMembershipError` when `matrix_` is not in `K(L)`, and `StableKernelCertificateError` when some `P * G_i * P^{-1}` is not a member of `family`. Membership is exact matrix equality, and `p_i` is the first position at which the matrix occurs.

An element of `G` outside `K(L)` is not in the domain of this operation: its word has an image-lift part, which T005's acceptance node checks on case_86 by its own means.

## Evidence

A word is evidence by its exact evaluation and `P` by the two matrix identities above; a consumer verifies both and trusts neither. The operations are exercised by T005's acceptance node (kernel witness of case_87 and the kernel part of the witness of case_86) and by `tests/test_classical_polarization_certificate.py::test_public_generators_generate_gamma_h_plus[degree_2|degree_6|degree_10]` of #93.

## Milestone

The operations are delivered by T005 (Unit 2 of `specs/080-enriques-modular-groups/tasks.md`), in the files that its `Paths:` line already names (`src/sage_indefinite_port/indefinite/stable_congruence.py`, `references/stable-discriminant-kernel-rewriting.md`, whose "Python entry points" section lists them).
