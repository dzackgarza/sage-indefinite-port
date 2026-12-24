r"""Exact generators of the stable positive discriminant kernel.

For an even lattice `L` let
`K(L) = \ker(O(L) \to O(q_L)) \cap O^+(L)`: the integral isometries acting
trivially on the discriminant module with trivial normalized real spinor sign.
For orthogonal sums of distinct standard blocks ``U``, ``U(2)`` and ``E8(-2)``
(in particular the Enriques lattice `N = U \oplus U(2) \oplus E_8(-2)`) this
module supplies

* an explicit finite generating family of `K(L)` (Eichler transvections and
  three involutions);
* a complete factorization of every element of `K(L)` as a signed word in
  that family, by an Eichler-type Euclidean descent;
* a replayable stabilizer-chain certificate (spinor stage, then one stage per
  discriminant base class) whose transporters, stabilizer lifts and Schreier
  residual words determine `[O(L) : K(L)]` without forming any element or
  coset of `O(q_L)`;
* for a lattice isometric to one of these block sums on another basis, the
  transport `P` to the standard basis and the words of kernel elements in a
  family that contains the transported generators `P G_i P^{-1}` (issue #80,
  T005).

The proofs, the certificate theorem and the JSON schema are maintained in
``references/stable-discriminant-kernel-rewriting.md`` (issue #80, T004).

Conventions.  Isometries are integer column matrices `M` with
`M^T G M = G`; the matrix of `g \circ h` is `M_g M_h`.  A discriminant class
is an integer dual-coordinate vector `c` modulo `G \mathbf Z^n`, and `M`
sends it to `G M G^{-1} c`.  A signed word is a list of syllables ``[i, k]``
(1-based index, nonzero exponent) evaluated left to right as a matrix product.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from functools import cache, lru_cache
from importlib import resources

from sage.arith.misc import xgcd
from sage.matrix.constructor import identity_matrix, matrix
from sage.matrix.special import block_diagonal_matrix
from sage.modules.free_module_element import vector
from sage.rings.integer_ring import ZZ
from sage.rings.rational_field import QQ
from sage.structure.element import Matrix, Vector

CERTIFICATE_SCHEMA = "sage-indefinite-port/stable-positive-kernel-certificate/v1"

_E8_EDGES = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (2, 7))

_SUPPORTED_BLOCK_SETS = (
    frozenset({"U"}),
    frozenset({"U(2)"}),
    frozenset({"E8(-2)"}),
    frozenset({"U", "U(2)"}),
    frozenset({"U", "E8(-2)"}),
    frozenset({"U", "U(2)", "E8(-2)"}),
)


class StableKernelHypothesisError(ValueError):
    """The declared block hypothesis conflicts with the lattice or is unsupported."""


class StableKernelMembershipError(ValueError):
    """A matrix offered for factorization is not an element of the stable positive kernel."""


class StableKernelCertificateError(ValueError):
    """A replay obligation of a stable positive kernel certificate fails."""


# ---------------------------------------------------------------------------
# Standard blocks and exact integer helpers
# ---------------------------------------------------------------------------


def _block_gram(name: str):
    if name == "U":
        return matrix(ZZ, [[0, 1], [1, 0]])
    if name == "U(2)":
        return matrix(ZZ, [[0, 2], [2, 0]])
    if name == "E8(-2)":
        gram = matrix(ZZ, 8, 8, lambda i, j: -4 if i == j else 0)
        for i, j in _E8_EDGES:
            gram[i, j] = gram[j, i] = 2
        return gram
    raise StableKernelHypothesisError(
        f"unknown block {name!r}: the standard blocks are 'U', 'U(2)' and 'E8(-2)'"
    )


def _checked_blocks(blocks) -> tuple[str, ...]:
    if isinstance(blocks, str):
        raise StableKernelHypothesisError("blocks must be a sequence of block names, not one string")
    blocks = tuple(blocks)
    if not blocks:
        raise StableKernelHypothesisError("an empty block list declares no lattice")
    for name in blocks:
        if name not in ("U", "U(2)", "E8(-2)"):
            raise StableKernelHypothesisError(
                f"unknown block {name!r}: the standard blocks are 'U', 'U(2)' and 'E8(-2)'"
            )
    if len(set(blocks)) != len(blocks):
        raise StableKernelHypothesisError(f"the blocks {blocks!r} repeat a standard block")
    if frozenset(blocks) not in _SUPPORTED_BLOCK_SETS:
        raise StableKernelHypothesisError(
            f"the block set {sorted(blocks)!r} is outside the proved domain: the descent needs "
            "the unimodular hyperbolic plane U next to U(2) + E8(-2)"
        )
    return blocks


def standard_gram(blocks):
    r"""Block-diagonal Gram matrix of the declared standard blocks, in order."""
    blocks = _checked_blocks(blocks)
    return block_diagonal_matrix([_block_gram(name) for name in blocks], subdivide=False).change_ring(ZZ)


def _integer_matrix(entries, what: str, error=StableKernelHypothesisError):
    if not isinstance(entries, (Matrix, Sequence)) or not all(isinstance(row, (Vector, Sequence)) for row in entries):
        raise error(f"{what} is not an integer matrix: not a sequence of rows")
    rows = [list(row) for row in entries]
    if not rows or any(len(row) != len(rows[0]) for row in rows):
        raise error(f"{what} is not an integer matrix: ragged or empty")
    for row in rows:
        for entry in row:
            if isinstance(entry, bool) or entry not in ZZ:
                raise error(f"{what} is not an integer matrix: non-integral entry {entry!r}")
    return matrix(ZZ, rows)


def recognized_blocks(gram) -> tuple[str, ...] | None:
    r"""The supported block order whose standard Gram matrix is exactly ``gram``, if any."""
    import itertools

    for block_set in _SUPPORTED_BLOCK_SETS:
        for order in itertools.permutations(sorted(block_set)):
            candidate = block_diagonal_matrix([_block_gram(name) for name in order], subdivide=False)
            if candidate.dimensions() == gram.dimensions() and candidate == gram:
                return tuple(order)
    return None


class _Model:
    r"""A lattice carrying a checked standard-block hypothesis."""

    def __init__(self, gram, blocks):
        self.blocks = _checked_blocks(blocks)
        expected = standard_gram(self.blocks)
        gram = _integer_matrix(gram, "gram")
        if gram.dimensions() != expected.dimensions() or gram != expected:
            raise StableKernelHypothesisError(
                f"the Gram matrix is not the block-diagonal sum of the declared blocks {self.blocks!r}"
            )
        self.gram = expected
        self.rank = expected.nrows()
        self.gram_inverse = expected.change_ring(QQ).inverse()
        offset = 0
        self.e = self.f = self.e2 = self.f2 = None
        self.d: tuple[int, ...] = ()
        for name in self.blocks:
            if name == "U":
                self.e, self.f = offset, offset + 1
                offset += 2
            elif name == "U(2)":
                self.e2, self.f2 = offset, offset + 1
                offset += 2
            else:
                self.d = tuple(range(offset, offset + 8))
                offset += 8
        self.has_u = self.e is not None
        self.has_u2 = self.e2 is not None
        self.has_d = bool(self.d)

    # -- coordinates ------------------------------------------------------

    def unit(self, index: int):
        result = vector(ZZ, self.rank)
        result[index] = 1
        return result

    def pairing(self, x, y):
        return x * self.gram * y

    def positive_frame(self):
        frame = []
        if self.has_u:
            frame.append(self.unit(self.e) + self.unit(self.f))
        if self.has_u2:
            frame.append(self.unit(self.e2) + self.unit(self.f2))
        return tuple(frame)

    # -- isometries -------------------------------------------------------

    def transvection(self, u, a):
        r"""Matrix of `t(u,a)(x) = x - (a,x)u + (u,x)a - \tfrac12(a,a)(u,x)u`."""
        gu, ga = self.gram * u, self.gram * a
        half_norm = (a * ga) // 2
        result = identity_matrix(ZZ, self.rank)
        result -= u.column() * ga.row()
        result += a.column() * gu.row()
        result -= half_norm * (u.column() * gu.row())
        return result

    def reflection(self, r):
        norm = self.pairing(r, r)
        gr = self.gram * r
        columns = []
        for index in range(self.rank):
            coefficient = QQ(2 * gr[index]) / norm
            columns.append(self.unit(index) - ZZ(coefficient) * r)
        return matrix(ZZ, columns).transpose()

    def diagonal_signs(self, negative: Sequence[int]):
        result = identity_matrix(ZZ, self.rank)
        for index in negative:
            result[index, index] = -1
        return result

    def swap(self, i: int, j: int):
        result = identity_matrix(ZZ, self.rank)
        result[i, i] = result[j, j] = 0
        result[i, j] = result[j, i] = 1
        return result

    def inverse(self, isometry):
        return (self.gram_inverse * isometry.transpose() * self.gram).change_ring(ZZ)

    # -- the kernel family ------------------------------------------------

    @lru_cache(maxsize=None)
    def kernel_family(self) -> tuple[tuple[str, object], ...]:
        family: list[tuple[str, object]] = []
        if self.has_u:
            family.append(("s", self.swap(self.e, self.f)))
        if self.has_u and self.has_u2:
            family.append(("c", self.diagonal_signs((self.e, self.f, self.e2, self.f2))))
        if self.has_d:
            family.append(("j", self.diagonal_signs(self.d)))
        if self.has_u and self.has_u2:
            for u_name, u in (("e'", self.e2), ("f'", self.f2)):
                for a_name, a in (("e", self.e), ("f", self.f)):
                    family.append((f"t({u_name},{a_name})", self.transvection(self.unit(u), self.unit(a))))
        if self.has_u and self.has_u2 and self.has_d:
            for u_name, u in (("e'", self.e2), ("f'", self.f2)):
                for position, a in enumerate(self.d, start=1):
                    family.append((f"t({u_name},d{position})", self.transvection(self.unit(u), self.unit(a))))
        if self.has_u and self.has_d:
            for u_name, u in (("e", self.e), ("f", self.f)):
                for position, a in enumerate(self.d, start=1):
                    family.append((f"t({u_name},d{position})", self.transvection(self.unit(u), self.unit(a))))
        for _, element in family:
            element.set_immutable()
        return tuple(family)

    @lru_cache(maxsize=None)
    def family_index(self) -> dict[str, int]:
        return {name: position for position, (name, _) in enumerate(self.kernel_family(), start=1)}

    # -- ambient lifts and base points of the certificate -----------------

    def ambient_lifts(self) -> tuple[tuple[str, object], ...]:
        lifts: list[tuple[str, object]] = []
        if self.has_u:
            lifts.append(("z", self.diagonal_signs((self.e, self.f))))
        elif self.has_u2:
            lifts.append(("z", self.diagonal_signs((self.e2, self.f2))))
        if self.has_d:
            for position, a in enumerate(self.d, start=1):
                lifts.append((f"r{position}", self.reflection(self.unit(a))))
        if self.has_u2 and self.has_d:
            theta = self._highest_root()
            lifts.append(("r9", self.reflection(self.unit(self.e2) - theta)))
            lifts.append(("r10", self.reflection(self.unit(self.f2) - self.unit(self.e2))))
        if self.has_u2 and not self.has_d:
            lifts.append(("s'", self.swap(self.e2, self.f2)))
        return tuple(lifts)

    def _highest_root(self):
        # The highest root of E8 in the Dynkin basis of the standard block
        # (branch node third, arms of length 2, 4 and 1).
        coefficients = (2, 4, 6, 5, 4, 3, 2, 3)
        theta = vector(ZZ, self.rank)
        for index, coefficient in zip(self.d, coefficients, strict=True):
            theta[index] = coefficient
        assert self.pairing(theta, theta) == -4
        return theta

    def discriminant_base_points(self):
        points = []
        for index in (self.e2, self.f2, *self.d):
            if index is None:
                continue
            column = self.gram.column(index)
            points.append(vector(ZZ, [entry // 2 for entry in column]))
        return tuple(points)


@lru_cache(maxsize=None)
def _standard_model(blocks: tuple[str, ...]) -> _Model:
    return _Model(standard_gram(blocks), blocks)


def _model(gram, blocks) -> _Model:
    r"""The model of a declared block hypothesis, after checking it against ``gram``."""
    blocks = _checked_blocks(blocks)
    expected = standard_gram(blocks)
    gram = _integer_matrix(gram, "gram")
    if gram.dimensions() != expected.dimensions() or gram != expected:
        raise StableKernelHypothesisError(
            f"the Gram matrix is not the block-diagonal sum of the declared blocks {blocks!r}"
        )
    return _standard_model(blocks)


# ---------------------------------------------------------------------------
# Characters
# ---------------------------------------------------------------------------


def _rational_positive_frame(gram):
    r"""Integer vectors spanning a maximal positive definite subspace of ``gram``."""
    rank = gram.nrows()
    form = gram.change_ring(QQ)
    basis = [vector(QQ, rank, {i: 1}) for i in range(rank)]
    orthogonal = []
    while basis:
        pivot = next((k for k, x in enumerate(basis) if x * form * x != 0), None)
        if pivot is None:
            pair = next(
                ((i, j) for i in range(len(basis)) for j in range(i + 1, len(basis))
                 if basis[i] * form * basis[j] != 0),
                None,
            )
            if pair is None:
                raise StableKernelHypothesisError("the Gram matrix is degenerate")
            basis[pair[0]] = basis[pair[0]] + basis[pair[1]]
            pivot = pair[0]
        head = basis.pop(pivot)
        norm = head * form * head
        orthogonal.append(head)
        basis = [x - ((x * form * head) / norm) * head for x in basis]
    frame = []
    for x in orthogonal:
        if x * form * x > 0:
            scale = x.denominator()
            frame.append(vector(ZZ, [ZZ(entry * scale) for entry in x]))
    return tuple(frame)


def _positive_index(gram) -> int:
    return len(_rational_positive_frame(gram))


def _spinor_sign(gram, isometry, frame) -> int:
    if not frame:
        return 1
    columns = matrix(ZZ, [list(x) for x in frame]).transpose()
    determinant = (columns.transpose() * gram * isometry * columns).det()
    if determinant == 0:
        raise StableKernelMembershipError("the matrix does not preserve the form: its positive frame degenerates")
    return 1 if determinant > 0 else -1


def real_spinor_sign(gram, matrix_, positive_frame=None) -> int:
    r"""The normalized real spinor sign `\operatorname{sign}\det(P^T G M P)`."""
    gram = _integer_matrix(gram, "gram")
    isometry = _integer_matrix(matrix_, "matrix", StableKernelMembershipError)
    if positive_frame is None:
        frame = _rational_positive_frame(gram)
    else:
        frame = tuple(vector(ZZ, list(x)) for x in positive_frame)
    return _spinor_sign(gram, isometry, frame)


def acts_trivially_on_discriminant(gram, matrix_) -> bool:
    r"""Whether `(M - 1) G^{-1}` is integral."""
    gram = _integer_matrix(gram, "gram")
    isometry = _integer_matrix(matrix_, "matrix", StableKernelMembershipError)
    difference = (isometry - identity_matrix(ZZ, gram.nrows())) * gram.change_ring(QQ).inverse()
    return all(entry in ZZ for entry in difference.list())


def is_stable_positive_kernel_element(gram, matrix_) -> bool:
    r"""Integral isometry with trivial real spinor sign and trivial discriminant action."""
    gram = _integer_matrix(gram, "gram")
    isometry = _integer_matrix(matrix_, "matrix", StableKernelMembershipError)
    if isometry.dimensions() != gram.dimensions():
        return False
    if isometry.transpose() * gram * isometry != gram:
        return False
    return real_spinor_sign(gram, isometry) == 1 and acts_trivially_on_discriminant(gram, isometry)


# ---------------------------------------------------------------------------
# Signed words
# ---------------------------------------------------------------------------


def _checked_word(word, size: int, error=ValueError):
    syllables = []
    if not isinstance(word, (list, tuple)):
        raise error(f"a signed word is a list of [index, exponent] syllables, not {word!r}")
    for syllable in word:
        if not isinstance(syllable, (list, tuple)) or len(syllable) != 2:
            raise error(f"a syllable is a pair [index, exponent], not {syllable!r}")
        index, exponent = syllable
        if isinstance(index, bool) or isinstance(exponent, bool) or index not in ZZ or exponent not in ZZ:
            raise error(f"a syllable has integer entries, not {syllable!r}")
        index, exponent = int(index), int(exponent)
        if not 1 <= index <= size or exponent == 0:
            raise error(f"the syllable {syllable!r} is out of range for a family of {size} generators")
        syllables.append((index, exponent))
    return syllables


def _exact_inverse(element):
    inverse = element.change_ring(QQ).inverse()
    return inverse.change_ring(ZZ)


def evaluate_signed_word(matrices, word, rank=None):
    r"""Value `M_{i_1}^{k_1} \cdots M_{i_r}^{k_r}` of a signed word in an ordered family."""
    family = [_integer_matrix(element, "a family matrix", ValueError) for element in matrices]
    if family:
        size = family[0].nrows()
    elif rank is not None:
        size = int(rank)
    else:
        raise ValueError("an empty family needs the rank of the identity matrix")
    result = identity_matrix(ZZ, size)
    inverses: dict[int, object] = {}
    for index, exponent in _checked_word(word, len(family)):
        base = family[index - 1]
        if exponent < 0:
            if index not in inverses:
                inverses[index] = _exact_inverse(base)
            base = inverses[index]
            exponent = -exponent
        result = result * (base if exponent == 1 else base**exponent)
    return result


# ---------------------------------------------------------------------------
# The E8 decoder used by the Euclidean descent
# ---------------------------------------------------------------------------


@lru_cache(maxsize=1)
def _e8_standard_frame():
    r"""Doubled standard coordinates of the Dynkin basis of `E_8`.

    Row `i` is twice the coordinate vector of `d_i` in the model
    `E_8 = D_8 \cup (D_8 + \tfrac12\mathbf 1) \subset \mathbf R^8`; the rows have
    Gram matrix four times the positive `E_8` Cartan matrix of the standard block.
    """
    import itertools

    roots = []
    for i, j in itertools.combinations(range(8), 2):
        for si in (2, -2):
            for sj in (2, -2):
                root = [0] * 8
                root[i], root[j] = si, sj
                roots.append(tuple(root))
    for signs in itertools.product((1, -1), repeat=8):
        if signs.count(-1) % 2 == 0:
            roots.append(signs)
    cartan = [[2 if i == j else 0 for j in range(8)] for i in range(8)]
    for i, j in _E8_EDGES:
        cartan[i][j] = cartan[j][i] = -1

    def dot(x, y):
        return sum(a * b for a, b in zip(x, y, strict=True))

    chosen: list[tuple[int, ...]] = []

    def extend() -> bool:
        position = len(chosen)
        if position == 8:
            return True
        for root in roots:
            if all(dot(root, chosen[k]) == 4 * cartan[position][k] for k in range(position)):
                chosen.append(root)
                if extend():
                    return True
                chosen.pop()
        return False

    if not extend():
        raise AssertionError("the standard E8 block has no simple system in the D8 model")
    frame = matrix(ZZ, chosen)
    assert frame * frame.transpose() == 4 * matrix(ZZ, cartan)
    return frame, frame.change_ring(QQ).inverse(), matrix(ZZ, cartan)


def _nearest_d8(doubled, modulus):
    r"""Nearest point of `D_8` to `doubled/(2 modulus)`, as doubled integer coordinates."""
    rounded = [(entry + modulus) // (2 * modulus) for entry in doubled]
    if sum(rounded) % 2:
        errors = [entry - 2 * modulus * value for entry, value in zip(doubled, rounded, strict=True)]
        worst = max(range(8), key=lambda k: abs(errors[k]))
        rounded[worst] += 1 if errors[worst] > 0 else -1
    return [2 * value for value in rounded]


def _e8_reduce(coordinates, modulus):
    r"""A lattice vector `y` of `E_8` minimizing the norm of `x - modulus y`.

    ``coordinates`` are Dynkin-basis coordinates of `x`.  Returns `(y, r)` with
    `r = x - modulus\,y` and `(r, r)_{E_8} \le modulus^2` (covering radius one).
    """
    frame, frame_inverse, cartan = _e8_standard_frame()
    modulus = abs(int(modulus))
    x = vector(ZZ, list(coordinates))
    doubled = [int(entry) for entry in x * frame]
    candidates = []
    first = _nearest_d8(doubled, modulus)
    candidates.append(first)
    shifted = _nearest_d8([entry - modulus for entry in doubled], modulus)
    candidates.append([value + 1 for value in shifted])
    best = min(
        candidates,
        key=lambda point: sum((entry - modulus * value) ** 2 for entry, value in zip(doubled, point, strict=True)),
    )
    y = vector(QQ, best) * frame_inverse
    y = vector(ZZ, [ZZ(entry) for entry in y])
    remainder = x - modulus * y
    norm = remainder * cartan * remainder
    if norm > modulus * modulus:
        raise AssertionError("the E8 decoder left a remainder outside the covering radius")
    return y, remainder


# ---------------------------------------------------------------------------
# Euclidean descent: complete factorization in the kernel family
# ---------------------------------------------------------------------------


def _centered(value, modulus):
    r"""Representative of ``value`` modulo ``modulus`` of least absolute value."""
    modulus = abs(modulus)
    residue = value % modulus
    return residue if 2 * residue <= modulus else residue - modulus


def _nearest_integer(numerator, denominator):
    if denominator < 0:
        numerator, denominator = -numerator, -denominator
    return (2 * numerator + denominator) // (2 * denominator)


class _Descent:
    r"""Left-multiply an element of `K(L)` by family elements until it is the identity.

    The loops carry no iteration cap.  Each pass either stops or strictly
    decreases a positive odd integer (`|\gamma|` in step A, `|\alpha|` in step
    C), and that decrease is checked on every pass, so they terminate on every
    input; the number of passes is not bounded by a constant (it can grow like
    the square root of the largest entry, see the reference document).
    """

    def __init__(self, model: _Model, element):
        self.model = model
        self.current = element
        self.syllables: list[tuple[int, int]] = []
        self.names = model.family_index()
        self.family = [entry for _, entry in model.kernel_family()]

    # Every move multiplies ``current`` on the left by k; the original element is
    # the product of the inverses of the moves in the order they were applied.

    def _apply_named(self, name: str):
        index = self.names[name]
        self.current = self.family[index - 1] * self.current
        self.syllables.append((index, 1))  # s, c and j are involutions

    def _apply_transvection(self, u_name: str, u_index: int, coefficients: dict[int, int], labels: dict[int, str]):
        r"""Apply `t(u, a)` with `a = \sum coefficients[i] b_i`; record `t(u,a)^{-1}`."""
        a = vector(ZZ, self.model.rank)
        for index, coefficient in coefficients.items():
            a[index] = coefficient
        if a.is_zero():
            return
        self.current = self.model.transvection(self.model.unit(u_index), a) * self.current
        for index, coefficient in coefficients.items():
            if coefficient:
                self.syllables.append((self.names[f"t({u_name},{labels[index]})"], -int(coefficient)))

    def _labels(self, with_u: bool) -> dict[int, str]:
        model = self.model
        labels = {index: f"d{position}" for position, index in enumerate(model.d, start=1)}
        if with_u:
            labels[model.e] = "e"
            labels[model.f] = "f"
        return labels

    def _fail(self, reason: str):
        raise StableKernelMembershipError(
            f"the Euclidean descent left the stable positive kernel ({reason}); the matrix is not an element of it"
        )

    # -- step A/B: restore e' and f' with t(e', .), t(f', .) over L1 = U (+ E8(-2)) ----

    def _half_l1(self, column):
        model = self.model
        if any(column[index] % 2 for index in (model.e, model.f, *model.d)):
            self._fail("an image of e' or f' is not congruent to it modulo 2N")
        return int(column[model.e]) // 2, int(column[model.f]) // 2, [int(column[index]) // 2 for index in model.d]

    def _small_representative(self, alpha, beta, d, modulus):
        r"""`n'' \equiv n' \pmod{modulus}` in `U \oplus E_8(-2)` with `|(n'',n'')| < modulus^2`."""
        modulus = abs(modulus)
        if d:
            _, remainder = _e8_reduce(d, modulus)
            _, _, cartan = _e8_standard_frame()
            height = int(remainder * cartan * remainder)  # (n'', n'') = 2 alpha beta - 2 height
            remainder = [int(entry) for entry in remainder]
        else:
            remainder, height = [], 0
        a0, b0 = alpha % modulus, beta % modulus
        if a0:
            new_alpha = _centered(alpha, modulus)
            new_beta = b0 + modulus * _nearest_integer(height - new_alpha * b0, new_alpha * modulus)
        elif b0:
            new_beta = _centered(beta, modulus)
            new_alpha = modulus * _nearest_integer(height, new_beta * modulus)
        elif 2 * height < modulus * modulus:
            new_alpha = new_beta = 0
        else:
            new_alpha = new_beta = modulus
        return new_alpha, new_beta, remainder

    def _move_l1(self, u_name, u_index, old, new, modulus_value):
        r"""Apply `t(u, a)` with `n' \mapsto n' + modulus\_value \cdot a`."""
        model = self.model
        (alpha, beta, d), (new_alpha, new_beta, new_d) = old, new
        coefficients = {
            model.e: (new_alpha - alpha) // modulus_value,
            model.f: (new_beta - beta) // modulus_value,
        }
        for index, before, after in zip(model.d, d, new_d, strict=True):
            coefficients[index] = (after - before) // modulus_value
        self._apply_transvection(u_name, u_index, coefficients, self._labels(with_u=True))

    def _restore_scaled_plane(self):
        model = self.model
        l1 = (model.e, model.f, *model.d)
        stalled = 0
        while True:
            column = self.current.column(model.e2)
            gamma, delta = int(column[model.e2]), int(column[model.f2])
            if gamma % 2 == 0 or delta % 2:
                self._fail("the image of e' is not congruent to e' modulo 2N")
            alpha, beta, d = self._half_l1(column)
            if abs(gamma) == 1:
                target = (0, 0, [0] * len(d))
                self._move_l1("f'", model.f2, (alpha, beta, d), target, gamma)
                break
            if delta != 0 and abs(delta) < abs(gamma):
                # Lemma A2: t(e', a) moves n' modulo delta and leaves |gamma| < |delta|.
                new = self._small_representative(alpha, beta, d, delta)
                self._move_l1("e'", model.e2, (alpha, beta, d), new, delta)
                if abs(int(self.current[model.e2, model.e2])) >= abs(delta):
                    self._fail("no strict decrease of the e' coefficient")
                continue
            if delta == 0:
                # gamma -> gamma - 2 (a, n'): reduce gamma modulo twice the content of n'.
                half = vector(ZZ, model.rank)
                half[model.e], half[model.f] = alpha, beta
                for index, value in zip(model.d, d, strict=True):
                    half[index] = value
                pairings = model.gram * half
                content, combination = 0, {index: 0 for index in l1}
                for index in l1:
                    content, left, right = xgcd(content, int(pairings[index]))
                    combination = {k: int(left) * v for k, v in combination.items()}
                    combination[index] += int(right)
                content = int(content)
                if content:
                    quotient = _nearest_integer(gamma, 2 * content)
                    if quotient and abs(gamma - 2 * quotient * content) < abs(gamma):
                        self._apply_transvection(
                            "e'", model.e2,
                            {index: quotient * value for index, value in combination.items()},
                            self._labels(with_u=True),
                        )
                        stalled = 0
                        continue
            # Lemma A1: t(f', a) moves n' modulo gamma and leaves |delta| < |gamma|.
            new = self._small_representative(alpha, beta, d, gamma)
            self._move_l1("f'", model.f2, (alpha, beta, d), new, gamma)
            if abs(int(self.current[model.f2, model.e2])) >= abs(gamma):
                self._fail("no strict decrease of the f' coefficient")
            stalled = stalled + 1 if delta == 0 else 0
            if stalled > 2:
                self._fail("the descent on the image of e' is stationary")
        column = self.current.column(model.e2)
        if int(column[model.e2]) == -1:
            self._apply_named("c")
        if self.current.column(model.e2) != model.unit(model.e2):
            self._fail("the image of e' is not reduced to e'")
        # Step B: g(f') = f' + n + gamma e' with n in 2 L1; t(e', -n/2) restores f'.
        column = self.current.column(model.f2)
        if int(column[model.f2]) != 1:
            self._fail("the image of f' does not pair to 2 with e'")
        alpha, beta, d = self._half_l1(column)
        self._move_l1("e'", model.e2, (alpha, beta, d), (0, 0, [0] * len(d)), 1)
        if self.current.column(model.f2) != model.unit(model.f2):
            self._fail("the image of f' is not reduced to f'")

    # -- step C: restore e and f with t(e, .), t(f, .) over E8(-2) and the swap s ----

    def _move_d(self, u_name, u_index, shift):
        self._apply_transvection(
            u_name, u_index,
            {index: int(value) for index, value in zip(self.model.d, shift, strict=True)},
            self._labels(with_u=False),
        )

    def _restore_unimodular_plane(self):
        model = self.model
        while True:
            column = self.current.column(model.e)
            alpha, beta = int(column[model.e]), int(column[model.f])
            if (alpha + beta) % 2 == 0:
                self._fail("the image of e is not primitive of divisor one")
            if alpha % 2 == 0:
                self._apply_named("s")
                continue
            d = [int(column[index]) for index in model.d]
            if abs(alpha) == 1:
                if model.has_d:
                    self._move_d("f", model.f, [-alpha * value for value in d])
                break
            if not model.has_d:
                self._fail("an isotropic vector of U has a coefficient of absolute value above one")
            shift, _ = _e8_reduce(d, alpha)
            sign = 1 if alpha > 0 else -1
            self._move_d("f", model.f, [-sign * int(value) for value in shift])
            column = self.current.column(model.e)
            beta = int(column[model.f])
            if abs(beta) >= abs(alpha) or beta == 0:
                self._fail("no strict decrease of the f coefficient")
            d = [int(column[index]) for index in model.d]
            shift, _ = _e8_reduce(d, beta)
            sign = 1 if beta > 0 else -1
            self._move_d("e", model.e, [-sign * int(value) for value in shift])
            if abs(int(self.current[model.e, model.e])) >= abs(beta):
                self._fail("no strict decrease of the e coefficient")
        if self.current.column(model.e) != model.unit(model.e):
            self._fail("the image of e is not reduced to e")
        column = self.current.column(model.f)
        if int(column[model.f]) != 1:
            self._fail("the image of f does not pair to 1 with e")
        if model.has_d:
            self._move_d("e", model.e, [-int(column[index]) for index in model.d])
        if self.current.column(model.f) != model.unit(model.f):
            self._fail("the image of f is not reduced to f")

    def run(self) -> list[list[int]]:
        model = self.model
        if model.has_u and model.has_u2:
            self._restore_scaled_plane()
        if model.has_u:
            self._restore_unimodular_plane()
        identity = identity_matrix(ZZ, model.rank)
        if model.has_d and self.current != identity:
            self._apply_named("j")
        if self.current != identity:
            self._fail("a nontrivial element remains after the descent")
        word: list[list[int]] = []
        for index, exponent in self.syllables:
            if word and word[-1][0] == index:
                word[-1][1] += exponent
                if word[-1][1] == 0:
                    word.pop()
            else:
                word.append([index, exponent])
        return word


def _factor(model: _Model, element) -> list[list[int]]:
    word = _Descent(model, element).run()
    family = [entry for _, entry in model.kernel_family()]
    if evaluate_signed_word(family, word, rank=model.rank) != element:
        raise AssertionError("the descent word does not evaluate to the factored element")
    return word


def stable_positive_kernel_generators(gram, blocks) -> tuple:
    r"""The ordered generating family of `K(L)` for a supported block hypothesis."""
    return tuple(entry for _, entry in _model(gram, blocks).kernel_family())


def stable_positive_kernel_generator_names(blocks) -> tuple[str, ...]:
    r"""Names parallel to :func:`stable_positive_kernel_generators`."""
    blocks = _checked_blocks(blocks)
    return tuple(name for name, _ in _model(standard_gram(blocks), blocks).kernel_family())


def factor_stable_positive_kernel_element(gram, blocks, matrix_) -> list[list[int]]:
    r"""A signed word in the kernel family whose value is the given element of `K(L)`."""
    model = _model(gram, blocks)
    element = _integer_matrix(matrix_, "matrix", StableKernelMembershipError)
    if element.dimensions() != model.gram.dimensions():
        raise StableKernelMembershipError("the matrix has the wrong size for the lattice")
    if element.transpose() * model.gram * element != model.gram:
        raise StableKernelMembershipError("the matrix is not an isometry of the lattice")
    if _spinor_sign(model.gram, element, model.positive_frame()) != 1:
        raise StableKernelMembershipError("the matrix has real spinor sign -1")
    if not acts_trivially_on_discriminant(model.gram, element):
        raise StableKernelMembershipError("the matrix acts nontrivially on the discriminant module")
    return _factor(model, element)


# ---------------------------------------------------------------------------
# Transport to a lattice given on another basis (issue #80, T005)
# ---------------------------------------------------------------------------

# One block order for each supported block set.  Their pairs (rank, |det|) are
# pairwise distinct: (2, 1), (2, 4), (8, 256), (4, 4), (10, 256), (12, 1024).
_TRANSPORT_BLOCK_ORDERS = (
    ("U",),
    ("U(2)",),
    ("E8(-2)",),
    ("U", "U(2)"),
    ("U", "E8(-2)"),
    ("U", "U(2)", "E8(-2)"),
)


@cache
def _kernel_transport(gram):
    r"""``(blocks, P)`` with `P^T \cdot gram \cdot P` the standard Gram matrix of ``blocks``, or ``None``.

    ``gram`` is an immutable Sage matrix.  ``None`` is the answer "no
    transport": ``gram`` is not a square symmetric matrix of integers, its rank
    and absolute determinant are those of no supported block set, or the
    lattice is not isometric to the standard lattice of the one candidate.
    The isometry is the one that the port's ``EichlerRecursion().isometry``
    returns; no search is made here.  The value is retained for the process.
    The answer depends on the entries only and not on the base ring, because
    Sage matrices with equal entries over ``ZZ`` and ``QQ`` are equal with
    equal hashes and so are one key of the retained values.
    """
    if not gram.is_square() or not gram.is_symmetric() or any(entry not in ZZ for entry in gram.list()):
        return None
    standards = {blocks: standard_gram(blocks) for blocks in _TRANSPORT_BLOCK_ORDERS}
    candidates = {(standard.nrows(), abs(standard.det())): blocks for blocks, standard in standards.items()}
    blocks = candidates.get((gram.nrows(), abs(gram.det())))
    if blocks is None:
        return None
    standard = standards[blocks]
    if gram == standard:
        transport = identity_matrix(ZZ, gram.nrows())
    else:
        from sage_extensions.all import ZZ as ProviderZZ
        from sage_extensions.all import Lattices

        from sage_indefinite_port.indefinite.recursive import (
            EichlerRecursion,
            _column_matrix,
        )

        def lattice(form):
            return Lattices(ProviderZZ)([[int(entry) for entry in row] for row in form.rows()])

        isometry = EichlerRecursion().isometry(lattice(standard), lattice(gram))
        if isometry is None:
            return None
        transport = _column_matrix(isometry)
        if (
            transport.dimensions() != gram.dimensions()
            or transport.det() not in (1, -1)
            or transport.transpose() * gram * transport != standard
        ):
            raise StableKernelCertificateError(
                f"the isometry found from the standard lattice of {blocks!r} does not satisfy "
                "P^T * gram * P == standard_gram(blocks) with P invertible over the integers"
            )
    transport.set_immutable()
    return blocks, transport


def _transported_kernel_family(blocks, transport) -> tuple:
    r"""The matrices `P G_i P^{-1}` for the kernel family `G_i` of ``standard_gram(blocks)``, in its order."""
    inverse = _exact_inverse(transport)
    family = stable_positive_kernel_generators(standard_gram(blocks), blocks)
    return tuple(transport * generator * inverse for generator in family)


def stable_positive_kernel_transport(gram) -> tuple:
    r"""``(blocks, P)``: a supported block order and an isometry from its standard lattice to ``gram``.

    `P` is an integer matrix with integer inverse and
    `P^T \cdot gram \cdot P` equal to ``standard_gram(blocks)``; column `j`
    holds the coordinates, on the basis of ``gram``, of the image of the
    `j`-th standard basis vector.  ``blocks`` is the one of the six orders
    ``("U",)``, ``("U(2)",)``, ``("E8(-2)",)``, ``("U", "U(2)")``,
    ``("U", "E8(-2)")``, ``("U", "U(2)", "E8(-2)")`` with the rank and absolute
    determinant of ``gram``, and `P` is the identity when ``gram`` is its
    standard Gram matrix.  Equal ``gram`` gives equal values in one process.
    Conjugation by `P` carries `K` of the standard lattice onto `K(L)`
    (``references/stable-discriminant-kernel-rewriting.md``, Lemma 4).

    Raises :class:`StableKernelHypothesisError` when the lattice is not
    isometric to the standard lattice of a supported block set.
    """
    gram = _integer_matrix(gram, "gram")
    gram.set_immutable()
    found = _kernel_transport(gram)
    if found is None:
        raise StableKernelHypothesisError(
            "the lattice is not isometric to the standard lattice of a supported block set"
        )
    return found


def public_family_kernel_word(gram, family, matrix_) -> list[list[int]]:
    r"""A signed word in ``family`` whose value is the element ``matrix_`` of `K(L)`.

    ``family`` is an ordered family of integer matrices that contains every
    transported kernel generator `P G_i P^{-1}`, with ``(blocks, P)`` the
    value of :func:`stable_positive_kernel_transport` at ``gram``.  The word
    of `P^{-1} \cdot matrix\_ \cdot P` in the kernel family of the standard
    lattice (:func:`factor_stable_positive_kernel_element`) is rewritten
    syllable by syllable: ``[i, e]`` becomes ``[p_i, e]`` with ``p_i`` the
    first position (from 1) at which `P G_i P^{-1}` occurs in ``family``.

    Raises :class:`StableKernelMembershipError` when ``matrix_`` is not in
    `K(L)`, :class:`StableKernelCertificateError` when some `P G_i P^{-1}` is
    not a member of ``family`` and :class:`StableKernelHypothesisError` when
    ``gram`` has no transport.
    """
    blocks, transport = stable_positive_kernel_transport(gram)
    element = _integer_matrix(matrix_, "matrix", StableKernelMembershipError)
    if element.dimensions() != transport.dimensions():
        raise StableKernelMembershipError("the matrix has the wrong size for the lattice")
    word = factor_stable_positive_kernel_element(
        standard_gram(blocks), blocks, _exact_inverse(transport) * element * transport
    )
    first_position: dict = {}
    for position, member in enumerate(family, start=1):
        member = _integer_matrix(member, "a family matrix", StableKernelCertificateError)
        member.set_immutable()
        first_position.setdefault(member, position)
    positions = []
    for index, generator in enumerate(_transported_kernel_family(blocks, transport), start=1):
        generator.set_immutable()
        if generator not in first_position:
            raise StableKernelCertificateError(
                f"the family does not contain the transported kernel generator number {index}"
            )
        positions.append(first_position[generator])
    return [[positions[index - 1], exponent] for index, exponent in word]


# ---------------------------------------------------------------------------
# Stabilizer chain: actions, builder
# ---------------------------------------------------------------------------


class _Actions:
    r"""The spinor and discriminant actions of a lattice with a positive frame."""

    def __init__(self, gram, frame):
        self.gram = gram
        self.rank = gram.nrows()
        self.gram_inverse = gram.change_ring(QQ).inverse()
        self.frame = tuple(frame)
        self._columns = matrix(ZZ, [list(x) for x in self.frame]).transpose() if self.frame else None
        self._left = self._columns.transpose() * gram if self.frame else None

    def spinor(self, isometry) -> int:
        if not self.frame:
            return 1
        determinant = (self._left * isometry * self._columns).det()
        if determinant == 0:
            raise StableKernelCertificateError("a matrix degenerates the positive frame")
        return 1 if determinant > 0 else -1

    def class_key(self, point):
        r"""Canonical key of a dual-coordinate class: `G^{-1}c` modulo `\mathbf Z^n`."""
        image = self.gram_inverse * vector(QQ, list(point))
        return tuple(entry - entry.floor() for entry in image)

    def dual_matrix(self, isometry):
        r"""The integer matrix `G M G^{-1}` of the dual-coordinate action."""
        return (self.gram * isometry * self.gram_inverse).change_ring(ZZ)

    def act(self, action: str, isometry, point, dual=None):
        if action == "spinor":
            return self.spinor(isometry) * int(point)
        dual = self.dual_matrix(isometry) if dual is None else dual
        return dual * vector(ZZ, list(point))

    def key(self, action: str, point):
        return int(point) if action == "spinor" else self.class_key(point)

    def inverse(self, isometry):
        inverse = self.gram_inverse * isometry.transpose() * self.gram
        if any(entry not in ZZ for entry in inverse.list()):
            raise StableKernelCertificateError("an isometry has a non-integral inverse")
        return inverse.change_ring(ZZ)


def _orbit_tree(actions: _Actions, action: str, generators, base_point):
    r"""Breadth-first orbit of ``base_point`` with one transporter per point."""
    inverses = [actions.inverse(g) for g in generators]
    moves = []
    for position, (g, g_inverse) in enumerate(zip(generators, inverses, strict=True), start=1):
        moves.append((position, g, None if action == "spinor" else actions.dual_matrix(g)))
        moves.append((-position, g_inverse, None if action == "spinor" else actions.dual_matrix(g_inverse)))
    identity = identity_matrix(ZZ, actions.rank)
    points = [base_point]
    parents: list[tuple[int | None, int | None]] = [(None, None)]
    transporters = [identity]
    transporter_inverses = [identity]
    index = {actions.key(action, base_point): 0}
    cursor = 0
    while cursor < len(points):
        for signed, g, dual in moves:
            image = actions.act(action, g, points[cursor], dual)
            key = actions.key(action, image)
            if key not in index:
                index[key] = len(points)
                points.append(image)
                parents.append((cursor, signed))
                transporters.append(g * transporters[cursor])
                transporter_inverses.append(transporter_inverses[cursor] * (inverses[abs(signed) - 1] if signed > 0 else generators[abs(signed) - 1]))
        cursor += 1
    return points, parents, transporters, transporter_inverses, index


def _all_points(model: _Model):
    r"""The two spinor points and all classes spanned by the discriminant base points."""
    base = model.discriminant_base_points()
    classes = [vector(ZZ, model.rank)]
    for point in base:
        classes = classes + [x + point for x in classes]
    return classes


def _permutation(actions: _Actions, isometry, classes, class_index):
    from sage.libs.gap.libgap import libgap

    dual = actions.dual_matrix(isometry)
    images = [class_index[actions.class_key(dual * c)] + 1 for c in classes]
    size = len(classes)
    images += [size + 1, size + 2] if actions.spinor(isometry) == 1 else [size + 2, size + 1]
    return libgap.PermList(images)


def build_stable_positive_kernel_certificate(gram, blocks) -> dict:
    r"""Build the replayable stabilizer-chain certificate of `K(L)`.

    Stage 0 is the action on the two real spinor signs; the later stages act
    on the discriminant classes through the base classes `e'/2, f'/2, d_i/2`.
    Each stage records its orbit with one transporter per point, the Schreier
    generators chosen as generators of the next stage, and for every Schreier
    generator the kernel word left after sifting it through the later stages.
    GAP is used only to decide which Schreier generators to keep (subgroup
    orders of point stabilizers in the permutation action on at most 1026
    points); the certificate is verified without it.
    """
    from sage.libs.gap.libgap import libgap

    model = _model(gram, blocks)
    actions = _Actions(model.gram, model.positive_frame())
    family = model.kernel_family()
    lifts = model.ambient_lifts()
    classes = _all_points(model)
    class_index = {actions.class_key(c): position for position, c in enumerate(classes)}
    if len(class_index) != len(classes) or len(classes) != abs(model.gram.det()):
        raise AssertionError("the discriminant base classes do not form a basis of the discriminant module")

    stage_specs = [("spinor", 1)] + [("discriminant", point) for point in model.discriminant_base_points()]
    generators = [entry for _, entry in lifts]
    stages = []
    for action, base_point in stage_specs:
        points, parents, transporters, transporter_inverses, index = _orbit_tree(actions, action, generators, base_point)
        duals = [None if action == "spinor" else actions.dual_matrix(g) for g in generators]
        schreier = []
        for g, dual in zip(generators, duals, strict=True):
            row = []
            for p, point in enumerate(points):
                q = index[actions.key(action, actions.act(action, g, point, dual))]
                row.append(transporter_inverses[q] * g * transporters[p])
            schreier.append(row)
        # Choose Schreier generators whose images generate the point stabilizer.
        selected: list[tuple[int, int]] = []
        if generators:
            perms = [_permutation(actions, g, classes, class_index) for g in generators]
            group = libgap.Group(perms) if perms else libgap.Group(libgap.eval("()"))
            if action == "spinor":
                gap_point = len(classes) + 1
            else:
                gap_point = class_index[actions.class_key(base_point)] + 1
            target = int(libgap.Size(libgap.Stabilizer(group, gap_point)))
            chosen_perms: list = []
            current = 1
            order = [(g, 0) for g in range(len(generators))] + [
                (g, p) for p in range(1, len(points)) for g in range(len(generators))
            ]
            for g, p in order:
                if current == target:
                    break
                element = schreier[g][p]
                perm = _permutation(actions, element, classes, class_index)
                if chosen_perms and bool(perm in libgap.Group(chosen_perms)):
                    continue
                if not chosen_perms and bool(libgap.IsOne(perm)):
                    continue
                chosen_perms.append(perm)
                selected.append((g, p))
                current = int(libgap.Size(libgap.Group(chosen_perms)))
            if current != target:
                raise AssertionError("the Schreier generators do not generate the point stabilizer image")
        stages.append({
            "action": action, "base_point": base_point, "points": points, "parents": parents,
            "transporters": transporters, "transporter_inverses": transporter_inverses,
            "index": index, "generators": generators, "schreier": schreier, "selected": selected,
        })
        generators = [schreier[g][p] for g, p in selected]
    if generators:
        raise AssertionError("the base classes do not exhaust the joint character")

    def encode_point(action, point):
        return int(point) if action == "spinor" else [int(entry) for entry in point]

    encoded_stages = []
    for position, stage in enumerate(stages):
        residuals = []
        for row in stage["schreier"]:
            words = []
            for element in row:
                for later in stages[position + 1:]:
                    image = actions.act(later["action"], element, later["base_point"])
                    r = later["index"][actions.key(later["action"], image)]
                    element = later["transporter_inverses"][r] * element
                words.append(_factor(model, element))
            residuals.append(words)
        encoded_stages.append({
            "action": stage["action"],
            "base_point": encode_point(stage["action"], stage["base_point"]),
            "orbit": [
                {"point": encode_point(stage["action"], point), "parent": parent, "generator": signed}
                for point, (parent, signed) in zip(stage["points"], stage["parents"], strict=True)
            ],
            "schreier_residuals": residuals,
            "stabilizer_lifts": [[g + 1, p] for g, p in stage["selected"]],
        })

    normality = []
    for position, (_, lift) in enumerate(lifts, start=1):
        lift_inverse = actions.inverse(lift)
        for exponent, left, right in ((1, lift, lift_inverse), (-1, lift_inverse, lift)):
            normality.append({
                "lift": position, "exponent": exponent,
                "words": [_factor(model, left * y * right) for _, y in family],
            })

    def encode_matrix(element):
        return [[int(entry) for entry in row] for row in element.rows()]

    return {
        "schema": CERTIFICATE_SCHEMA,
        "lattice": {"blocks": list(model.blocks), "gram": encode_matrix(model.gram)},
        "positive_frame": [[int(entry) for entry in x] for x in model.positive_frame()],
        "kernel_family": [{"name": name, "matrix": encode_matrix(entry)} for name, entry in family],
        "ambient_lifts": [{"name": name, "matrix": encode_matrix(entry)} for name, entry in lifts],
        "normality": normality,
        "stages": encoded_stages,
    }


def load_enriques_stable_positive_kernel_certificate() -> dict:
    r"""The packaged certificate of `K(N)` for `N = U \oplus U(2) \oplus E_8(-2)`."""
    package = resources.files("sage_indefinite_port.indefinite") / "certificates"
    with (package / "enriques_stable_positive_kernel.json").open("r", encoding="utf-8") as handle:
        return json.load(handle)


# ---------------------------------------------------------------------------
# Certificate replay
# ---------------------------------------------------------------------------


def _require(condition: bool, message: str):
    if not condition:
        raise StableKernelCertificateError(message)


def _field(mapping, key: str, where: str):
    _require(isinstance(mapping, dict) and key in mapping, f"{where} has no field {key!r}")
    return mapping[key]


def _exact_keys(mapping, keys: tuple[str, ...], where: str):
    r"""The schema is closed: ``mapping`` is an object with exactly the fields ``keys``."""
    _require(isinstance(mapping, dict), f"{where} is not a JSON object")
    for key in keys:
        _require(key in mapping, f"{where} has no field {key!r}")
    unknown = sorted(str(key) for key in mapping if key not in keys)
    _require(not unknown, f"{where} has the unknown field(s) {unknown!r}")


_CERTIFICATE_KEYS = ("schema", "lattice", "positive_frame", "kernel_family", "ambient_lifts", "normality", "stages")
_STAGE_KEYS = ("action", "base_point", "orbit", "schreier_residuals", "stabilizer_lifts")


def _certificate_matrix(entries, rank: int, what: str):
    element = _integer_matrix(entries, what, StableKernelCertificateError)
    _require(element.dimensions() == (rank, rank), f"{what} is not a {rank} x {rank} matrix")
    return element


def _word_value(family, family_inverses, word, rank: int, what: str):
    result = identity_matrix(ZZ, rank)
    for index, exponent in _checked_word(word, len(family), StableKernelCertificateError):
        base = family[index - 1] if exponent > 0 else family_inverses[index - 1]
        exponent = abs(exponent)
        result = result * (base if exponent == 1 else base**exponent)
    return result


def verify_stable_positive_kernel_certificate(certificate) -> dict:
    r"""Replay a certificate and derive the kernel indices from its orbits.

    Every obligation of the section "Replay obligations" of
    ``references/stable-discriminant-kernel-rewriting.md`` is checked with
    exact integer matrix arithmetic.  The replay proves that the kernel family
    generates a normal subgroup of the group `\Gamma` generated by it and the
    ambient lifts, that this subgroup is the kernel of the joint spinor and
    discriminant character on `\Gamma`, and that its index is the product of
    the orbit sizes.
    """
    _exact_keys(certificate, _CERTIFICATE_KEYS, "the certificate")
    _require(_field(certificate, "schema", "the certificate") == CERTIFICATE_SCHEMA, "unknown certificate schema")
    lattice = _field(certificate, "lattice", "the certificate")
    _exact_keys(lattice, ("blocks", "gram"), "the lattice record")
    blocks = _field(lattice, "blocks", "the lattice record")
    model = _model(_field(lattice, "gram", "the lattice record"), blocks)
    gram, rank = model.gram, model.rank

    frame_entries = _field(certificate, "positive_frame", "the certificate")
    _require(isinstance(frame_entries, list), "positive_frame is a list of vectors")
    frame = []
    for entry in frame_entries:
        _require(isinstance(entry, list) and len(entry) == rank and all(x in ZZ and not isinstance(x, bool) for x in entry),
                 "a positive frame vector is a list of n integers")
        frame.append(vector(ZZ, entry))
    _require(len(frame) == _positive_index(gram), "the positive frame does not have the positive index of inertia")
    if frame:
        columns = matrix(ZZ, [list(x) for x in frame]).transpose()
        restricted = columns.transpose() * gram * columns
        _require(all(restricted[:k, :k].det() > 0 for k in range(1, len(frame) + 1)),
                 "the positive frame does not span a positive definite subspace")
    actions = _Actions(gram, frame)

    def isometries(key: str):
        records = _field(certificate, key, "the certificate")
        _require(isinstance(records, list), f"{key} is a list")
        elements = []
        for position, record in enumerate(records, start=1):
            _exact_keys(record, ("name", "matrix"), f"{key}[{position}]")
            _require(isinstance(record["name"], str), f"{key}[{position}]: the name is a string")
            element = _certificate_matrix(_field(record, "matrix", f"{key}[{position}]"), rank, f"{key}[{position}]")
            _require(element.transpose() * gram * element == gram, f"{key}[{position}] is not an isometry")
            elements.append(element)
        return elements

    family = isometries("kernel_family")
    family_inverses = [actions.inverse(y) for y in family]
    identity = identity_matrix(ZZ, rank)
    for position, (y, y_inverse) in enumerate(zip(family, family_inverses, strict=True), start=1):
        _require(y * y_inverse == identity, f"kernel_family[{position}] has a wrong inverse")
        _require(actions.spinor(y) == 1, f"kernel_family[{position}] has real spinor sign -1")
        _require(all(entry in ZZ for entry in ((y - identity) * actions.gram_inverse).list()),
                 f"kernel_family[{position}] acts nontrivially on the discriminant module")
    lifts = isometries("ambient_lifts")
    lift_inverses = [actions.inverse(x) for x in lifts]
    for position, (x, x_inverse) in enumerate(zip(lifts, lift_inverses, strict=True), start=1):
        _require(x * x_inverse == identity, f"ambient_lifts[{position}] has a wrong inverse")

    # Normality of <kernel_family> under every ambient lift and its inverse.
    normality = _field(certificate, "normality", "the certificate")
    _require(isinstance(normality, list), "normality is a list")
    seen = set()
    for record in normality:
        _exact_keys(record, ("lift", "exponent", "words"), "a normality record")
        lift, exponent = _field(record, "lift", "a normality record"), _field(record, "exponent", "a normality record")
        _require(lift in ZZ and exponent in (1, -1) and 1 <= lift <= len(lifts) and (lift, exponent) not in seen,
                 "a normality record has a wrong or repeated (lift, exponent)")
        seen.add((int(lift), int(exponent)))
        words = _field(record, "words", "a normality record")
        _require(isinstance(words, list) and len(words) == len(family), "a normality record needs one word per kernel generator")
        left = lifts[lift - 1] if exponent == 1 else lift_inverses[lift - 1]
        right = lift_inverses[lift - 1] if exponent == 1 else lifts[lift - 1]
        for k, (y, word) in enumerate(zip(family, words, strict=True), start=1):
            _require(left * y * right == _word_value(family, family_inverses, word, rank, "a normality word"),
                     f"the conjugate of kernel generator {k} by ambient lift {lift}^{exponent} is not its recorded word")
    _require(len(seen) == 2 * len(lifts), "normality lacks a (lift, exponent) record")

    # Replay the stages: orbit trees first, then every Schreier generator.
    stage_records = _field(certificate, "stages", "the certificate")
    _require(isinstance(stage_records, list) and stage_records, "stages is a nonempty list")
    class_count = abs(gram.det())
    replayed = []
    generators = lifts
    for position, record in enumerate(stage_records):
        where = f"stage {position}"
        _exact_keys(record, _STAGE_KEYS, where)
        action = _field(record, "action", where)
        _require(action == ("spinor" if position == 0 else "discriminant"),
                 "stage 0 is the spinor stage and every later stage is a discriminant stage")

        def decode(point, action=action, where=where):
            if action == "spinor":
                _require(point in (1, -1) and not isinstance(point, bool), f"{where}: a spinor point is +1 or -1")
                return int(point)
            _require(isinstance(point, list) and len(point) == rank and all(x in ZZ and not isinstance(x, bool) for x in point),
                     f"{where}: a discriminant point is a list of n integers")
            return vector(ZZ, point)

        base_point = decode(_field(record, "base_point", where))
        if action == "spinor":
            _require(base_point == 1, "the spinor base point is +1")
        generator_inverses = [actions.inverse(g) for g in generators]
        duals = [None if action == "spinor" else actions.dual_matrix(g) for g in generators]
        orbit = _field(record, "orbit", where)
        _require(isinstance(orbit, list) and orbit, f"{where}: the orbit is a nonempty list")
        points, transporters, transporter_inverses, index = [], [], [], {}
        for p, entry in enumerate(orbit):
            _exact_keys(entry, ("point", "parent", "generator"), f"{where} orbit[{p}]")
            point = decode(_field(entry, "point", f"{where} orbit[{p}]"))
            parent, signed = _field(entry, "parent", f"{where} orbit[{p}]"), _field(entry, "generator", f"{where} orbit[{p}]")
            if p == 0:
                _require(parent is None and signed is None, f"{where}: orbit[0] is the base point")
                _require(actions.key(action, point) == actions.key(action, base_point), f"{where}: orbit[0] is not the base point")
                transporter = transporter_inverse = identity
            else:
                _require(parent in ZZ and not isinstance(parent, bool) and 0 <= parent < p,
                         f"{where} orbit[{p}]: the parent must be an earlier orbit index")
                _require(signed in ZZ and not isinstance(signed, bool) and signed != 0 and abs(signed) <= len(generators),
                         f"{where} orbit[{p}]: the generator index is out of range")
                g = generators[abs(signed) - 1] if signed > 0 else generator_inverses[abs(signed) - 1]
                g_inverse = generator_inverses[abs(signed) - 1] if signed > 0 else generators[abs(signed) - 1]
                transporter = g * transporters[parent]
                transporter_inverse = transporter_inverses[parent] * g_inverse
                _require(transporter * transporter_inverse == identity, f"{where} orbit[{p}]: wrong transporter inverse")
            image = actions.act(action, transporter, base_point)
            _require(actions.key(action, image) == actions.key(action, point),
                     f"{where} orbit[{p}]: the transporter does not carry the base point to the recorded point")
            key = actions.key(action, point)
            _require(key not in index, f"{where} orbit[{p}]: the point repeats an earlier orbit point")
            index[key] = p
            points.append(point)
            transporters.append(transporter)
            transporter_inverses.append(transporter_inverse)
        if action == "discriminant":
            _require(len(points) <= class_count, f"{where}: more orbit points than discriminant classes")
        schreier = []
        for g_position, (g, dual) in enumerate(zip(generators, duals, strict=True), start=1):
            row = []
            for p, point in enumerate(points):
                key = actions.key(action, actions.act(action, g, point, dual))
                _require(key in index, f"{where}: the orbit is not closed under generator {g_position} at orbit[{p}]")
                element = transporter_inverses[index[key]] * g * transporters[p]
                row.append(element)
            schreier.append(row)
        selected = _field(record, "stabilizer_lifts", where)
        _require(isinstance(selected, list), f"{where}: stabilizer_lifts is a list")
        next_generators = []
        for pair in selected:
            _require(isinstance(pair, list) and len(pair) == 2 and all(x in ZZ and not isinstance(x, bool) for x in pair)
                     and 1 <= pair[0] <= len(generators) and 0 <= pair[1] < len(points),
                     f"{where}: a stabilizer lift [g, p] is out of range")
            next_generators.append(schreier[pair[0] - 1][pair[1]])
        replayed.append({
            "action": action, "base_point": base_point, "index": index,
            "transporter_inverses": transporter_inverses, "schreier": schreier,
            "residuals": _field(record, "schreier_residuals", where), "size": len(points),
        })
        generators = next_generators
    _require(not generators, "the last stage must not select stabilizer lifts")

    records = 0
    for position, stage in enumerate(replayed):
        where = f"stage {position}"
        residuals = stage["residuals"]
        _require(isinstance(residuals, list) and len(residuals) == len(stage["schreier"]),
                 f"{where}: schreier_residuals needs exactly one row per stage generator")
        for g_position, (row, words) in enumerate(zip(stage["schreier"], residuals, strict=True), start=1):
            _require(isinstance(words, list) and len(words) == stage["size"],
                     f"{where}: schreier_residuals row {g_position} needs exactly one word per orbit point")
            for p, (element, word) in enumerate(zip(row, words, strict=True)):
                for later_position, later in enumerate(replayed[position + 1:], start=position + 1):
                    key = actions.key(later["action"], actions.act(later["action"], element, later["base_point"]))
                    _require(key in later["index"],
                             f"{where}: the Schreier generator ({g_position}, {p}) leaves the orbit of stage {later_position}")
                    element = later["transporter_inverses"][later["index"][key]] * element
                _require(element == _word_value(family, family_inverses, word, rank, "a residual word"),
                         f"{where}: the residual of the Schreier generator ({g_position}, {p}) is not its recorded word")
                records += 1

    sizes = [stage["size"] for stage in replayed]
    total = 1
    for size in sizes:
        total *= size
    positive = 1
    for size in sizes[1:]:
        positive *= size
    return {
        "orbit_sizes": sizes,
        "kernel_index_in_ambient": total,
        "kernel_index_in_positive": positive,
        "kernel_family_size": len(family),
        "schreier_records": records,
    }


def classical_character_order(blocks) -> int:
    r"""The order of `\{\pm 1\}^{[p > 0]} \times O(q_L)` for a supported block set.

    `p` is the positive index of inertia (the real spinor sign is trivial on a
    negative definite lattice).  `A_L` is an `\mathbf F_2`-quadratic space of
    plus type and dimension `2m`, `m = [U(2) \in L] + 4\,[E_8(-2) \in L]`, so
    `|O(q_L)| = |O^+_{2m}(2)| = 2 \cdot 2^{m(m-1)} (2^m - 1) \prod_{i=1}^{m-1} (2^{2i} - 1)`
    for `m \ge 1` and `1` for `m = 0`.  This is a closed formula; no element
    of `O(q_L)` is formed.
    """
    blocks = _checked_blocks(blocks)
    m = (1 if "U(2)" in blocks else 0) + (4 if "E8(-2)" in blocks else 0)
    order = 1
    if m:
        order = 2 * 2 ** (m * (m - 1)) * (2**m - 1)
        for i in range(1, m):
            order *= 2 ** (2 * i) - 1
    positive = "U" in blocks or "U(2)" in blocks
    return (2 if positive else 1) * order


@lru_cache(maxsize=None)
def certified_kernel_index(blocks: tuple[str, ...]) -> int:
    r"""`[O(L) : K(L)]`, derived by replaying the certificate of the declared blocks.

    For `N` the packaged certificate is replayed; for the small block sets the
    certificate is built and replayed on the spot.  The replay gives
    `[\Gamma : K(L)]` for the group `\Gamma` generated by the ambient lifts and
    the kernel family.  `\Gamma = O(L)` is then decided here, not assumed: the
    joint character embeds `O(L)/K(L)` into `\{\pm 1\}^{[p>0]} \times O(q_L)`,
    so `[\Gamma : K(L)] \le [O(L) : K(L)] \le` :func:`classical_character_order`,
    and the replayed product is required to equal that order.  A certificate
    whose lifts miss part of the image raises
    :class:`StableKernelCertificateError` instead of returning `[\Gamma : K]`.
    """
    blocks = _checked_blocks(blocks)
    if blocks == ("U", "U(2)", "E8(-2)"):
        certificate = load_enriques_stable_positive_kernel_certificate()
    else:
        certificate = build_stable_positive_kernel_certificate(standard_gram(blocks), blocks)
    index = verify_stable_positive_kernel_certificate(certificate)["kernel_index_in_ambient"]
    expected = classical_character_order(blocks)
    _require(
        index == expected,
        f"the replayed index {index} of the certificate for {blocks!r} is not the order {expected} of the "
        "joint spinor and discriminant character group: the ambient lifts do not generate O(L) modulo the kernel",
    )
    return index
