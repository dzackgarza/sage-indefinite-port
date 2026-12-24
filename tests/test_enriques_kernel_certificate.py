r"""Independent replay of the stable-positive kernel generation certificate (issue #80, T004).

Subject.  ``N = U + U(2) + E8(-2)`` (the frozen Gram matrix of
``tests/fixtures/unpolarized_enriques.json``), ``q_N`` its discriminant
quadratic form on ``A_N = N^vee/N``, and

    K = ker(O(N) -> O(q_N))  cap  O^+(N),

where ``O^+(N)`` is the kernel of the real spinor norm in the
Gritsenko--Hulek--Sankaran normalization used by Dutour Sikiric--Hulek,
arXiv:2302.01679 (``references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex``
lines 301-302 and 315-321): a reflection in ``v`` has real spinor norm
``+1`` exactly when ``(v, v) < 0``.

Everything in the section "Independent expectations" is computed in this file
from the Gram matrix alone, with plain Sage matrices over ZZ and QQ.  None of
it reads a value produced by the implementation under test.  The certificate
schema, the conventions (column matrices, dual-coordinate classes, signed
words), the named kernel family and the entry points are those fixed by the
section "Interface" of ``references/stable-discriminant-kernel-rewriting.md``;
the replay of the certificate is this file's own code and its own argument
(see the comment above ``replay_certificate``).

Sources of the expected values.

* Order of the finite orthogonal group.  For a nondegenerate quadratic form
  of type ``eps`` on ``F_q^{2n}``,

      |O^eps_{2n}(q)| = 2 q^{n(n-1)} (q^n - eps) prod_{i=1}^{n-1} (q^{2i} - 1)

  (Kleidman--Liebeck, *The Subgroup Structure of the Finite Classical
  Groups*, Table 2.1.C; Taylor, *The Geometry of the Classical Groups*,
  p. 141; Dieudonne, *La geometrie des groupes classiques*, Chap. II
  Sect. 10, the reference of arXiv:2302.01679 line 336).  The type is read
  from the number of singular vectors, ``q^{2n-1} + eps q^{n-1}`` including
  zero (Taylor, Theorem 11.5 and its count of singular vectors).  The value
  is cross-checked by Witt's theorem: ``O^+_{2n}(2)`` is simply transitive on
  ordered hyperbolic bases, and a plus-type space of dimension ``2k`` has
  ``(2^k - 1)(2^{k-1} + 1)`` nonzero singular vectors ``e``, each with
  ``2^{2k-2}`` singular ``f`` satisfying ``b(e, f) = 1``.  The published value
  ``2^21 3^5 5^2 7 17 31`` is arXiv:2302.01679 line 336.

* Indices.  ``O(N) -> O(q_N)`` is surjective (Nikulin, *Integral symmetric
  bilinear forms*, Theorem 3.6.3, as cited at arXiv:2302.01679 line 337;
  ``N`` is even, indefinite and ``rank N = 12 >= l(A_N) + 2``).  The
  isometry ``-id_U + id`` acts trivially on ``A_N`` and has real spinor norm
  ``-1`` (arXiv:2302.01679 lines 320-321; verified below), so the joint
  character ``O(N) -> {+1, -1} x O(q_N)`` is surjective with kernel ``K``:

      [O(N) : K] = 2 |O(q_N)|,      [O^+(N) : K] = |O(q_N)|.

* Real spinor sign.  For ``g`` in ``O(p, q)`` and a maximal positive definite
  subspace ``P``, the sign of the determinant of the compression
  ``P -> gP -> P`` (orthogonal projection) is a character of ``O(p, q)`` that
  takes the value ``-1`` on a reflection in a positive vector and ``+1`` on a
  reflection in a negative vector (O'Neill, *Semi-Riemannian Geometry*,
  Chap. 9, Lemma 6 and Corollary 7).  By Cartan--Dieudonne it is therefore the
  real spinor norm in the normalization above.  The reflection values are
  rechecked here on explicit vectors.

* Kernel witnesses.  Explicit integral matrices; membership in ``K`` is
  decided in this file by ``g^T G g = G``, integrality of
  ``(g - 1) G^{-1}`` (triviality on ``N^vee/N``) and the spinor sign.

* Small specimens.  ``O(U(m)) = {1, -1, s, -s}`` with ``s`` the swap of the
  two isotropic basis vectors: an isometry permutes the four primitive
  isotropic vectors ``+-e, +-f`` (the only primitive solutions of
  ``2 m x y = 0``), so its matrix has columns among them.  The groups ``K``
  below are then read off by the three membership conditions on these four
  matrices.
"""

import itertools
import json
import pathlib

from sage.matrix.constructor import matrix
from sage.matrix.special import block_diagonal_matrix, identity_matrix
from sage.misc.misc_c import prod
from sage.modules.free_module_element import vector
from sage.rings.integer_ring import ZZ
from sage.rings.rational_field import QQ

FIXTURE = pathlib.Path(__file__).parent / "fixtures" / "unpolarized_enriques.json"

EXPECTED_O_QN_ORDER = 46998591897600
EXPECTED_INDEX_IN_O = 93997183795200
EXPECTED_INDEX_IN_O_PLUS = 46998591897600
MAX_CLASSES_PER_ACTION = 1024
SLOW_DESCENT_MULTIPLE = 100001


# ---------------------------------------------------------------------------
# Independent expectations.  Matrices act on column coordinate vectors:
# ``g`` is an isometry of the Gram matrix ``G`` when ``g^T G g = G``.
# ---------------------------------------------------------------------------


def is_integral_isometry(G, g):
    return all(x in ZZ for x in g.list()) and g.transpose() * G * g == G


def exact_integral_inverse(G, g):
    """The inverse of an isometry, ``G^{-1} g^T G``, checked exactly and integral."""
    n = G.nrows()
    inverse = G.inverse() * g.transpose() * G
    assert inverse * g == identity_matrix(QQ, n) and g * inverse == identity_matrix(QQ, n)
    assert all(x in ZZ for x in inverse.list()), "the inverse is not integral"
    return inverse.change_ring(ZZ)


def acts_trivially_on_discriminant(G, g):
    """``g`` fixes every class of ``N^vee/N``: ``(g - 1) N^vee`` lies in ``N``, with ``N^vee = G^{-1} ZZ^n``."""
    return all(x in ZZ for x in ((g - identity_matrix(ZZ, G.nrows())) * G.inverse()).list())


def maximal_positive_frame(G):
    """Columns spanning a maximal positive definite subspace, and the signature pair.

    Rational Gram--Schmidt: an orthogonal basis of the whole space is built,
    so by Sylvester's law the positive members span a maximal positive
    definite subspace.
    """
    n = G.nrows()
    GQ = G.change_ring(QQ)
    remaining = [vector(QQ, column) for column in identity_matrix(QQ, n).columns()]
    orthogonal = []
    while remaining:
        pick = next((v for v in remaining if v * GQ * v != 0), None)
        if pick is None:
            pick = next(v + w for v, w in itertools.combinations(remaining, 2) if v * GQ * w != 0)
        orthogonal.append(pick)
        projected = [v - (v * GQ * pick) / (pick * GQ * pick) * pick for v in remaining]
        remaining = list(matrix(QQ, projected).row_space().basis())
    assert len(orthogonal) == n
    assert all(v * GQ * w == 0 for v, w in itertools.combinations(orthogonal, 2))
    positive = [v for v in orthogonal if v * GQ * v > 0]
    return matrix(QQ, len(positive), n, positive).transpose(), (len(positive), n - len(positive))


def real_spinor_sign(G, frame, g):
    """Sign of the determinant of the compression of ``g`` to the positive frame (``+1`` on a negative definite form)."""
    if frame.ncols() == 0:
        return 1
    GQ = G.change_ring(QQ)
    compression = (frame.transpose() * GQ * frame).inverse() * frame.transpose() * GQ * g * frame
    determinant = compression.det()
    assert determinant != 0
    return 1 if determinant > 0 else -1


def in_stable_positive_kernel(G, frame, g):
    return (
        is_integral_isometry(G, g)
        and acts_trivially_on_discriminant(G, g)
        and real_spinor_sign(G, frame, g) == 1
    )


def reflection(G, v):
    v = vector(ZZ, v)
    return identity_matrix(QQ, G.nrows()) - (2 / (v * G * v)) * v.column() * (v.row() * G)


def eichler_transvection(G, e, a):
    r"""``x -> x + (x,a) e - (x,e) a - (a,a)/2 (x,e) e`` for isotropic ``e`` and ``a`` orthogonal to ``e``."""
    e = vector(ZZ, e)
    a = vector(ZZ, a)
    assert e * G * e == 0 and e * G * a == 0
    return (
        identity_matrix(QQ, G.nrows())
        + e.column() * (a.row() * G)
        - a.column() * (e.row() * G)
        - (a * G * a) / 2 * e.column() * (e.row() * G)
    )


def classical_orthogonal_order(n, q, eps):
    return 2 * q ** (n * (n - 1)) * (q**n - eps) * prod(q ** (2 * i) - 1 for i in range(1, n))


def discriminant_class(x):
    """The class of a dual vector modulo the lattice: fractional parts of its lattice coordinates."""
    return tuple(c - c.floor() for c in vector(QQ, x))


def discriminant_classes(G):
    """All classes of ``N^vee/N``.  Module points only; no isometry is enumerated."""
    n = G.nrows()
    dual_generators = [vector(QQ, column) for column in G.inverse().columns()]
    zero = discriminant_class(vector(QQ, n))
    seen = {zero}
    frontier = [zero]
    while frontier:
        new = []
        for x in frontier:
            for generator in dual_generators:
                y = discriminant_class(vector(QQ, x) + generator)
                if y not in seen:
                    seen.add(y)
                    new.append(y)
        frontier = new
    return seen


def act_on_class(g, x):
    return discriminant_class(g * vector(QQ, x))


def group_closure(generators, n, bound):
    """The finite group generated by integral matrices, refused beyond ``bound`` elements."""
    identity = identity_matrix(ZZ, n)
    identity.set_immutable()
    elements = {identity}
    frontier = [identity]
    while frontier:
        new = []
        for x in frontier:
            for generator in generators:
                y = matrix(ZZ, generator) * x
                y.set_immutable()
                if y not in elements:
                    assert len(elements) < bound, "the generated group exceeds the specimen's bound"
                    elements.add(y)
                    new.append(y)
        frontier = new
    return elements


def enriques_expectations():
    """Gram matrix of ``N`` with every independently established expectation about it."""
    G = matrix(ZZ, json.loads(FIXTURE.read_text())["lattice"]["gram"])
    U = matrix(ZZ, [[0, 1], [1, 0]])
    # N = U + U(2) + E8(-2): the last block is -2 times an even unimodular positive
    # definite form of rank 8, which is E8 by uniqueness (Serre, Cours d'arithmetique, V.2.3).
    assert G == block_diagonal_matrix(U, 2 * U, G[4:, 4:])
    E8 = -G[4:, 4:] / 2
    assert all(x in ZZ for x in E8.list()) and E8.is_symmetric() and E8.det() == 1
    assert E8.change_ring(ZZ).is_positive_definite() and all(E8[i, i] % 2 == 0 for i in range(8))

    frame, signature = maximal_positive_frame(G)
    assert signature == (2, 10)

    # q_N on the 1024 classes of A_N.
    classes = discriminant_classes(G)
    assert len(classes) == MAX_CLASSES_PER_ACTION == abs(G.det())
    assert all(discriminant_class(2 * vector(QQ, x)) == discriminant_class(vector(QQ, 12)) for x in classes)
    values = {x: vector(QQ, x) * G * vector(QQ, x) for x in classes}
    assert all(value in ZZ for value in values.values()), "q_N takes values in ZZ/2ZZ"
    singular = [x for x in classes if ZZ(values[x]) % 2 == 0]
    # nondegenerate polar form: no nonzero class is orthogonal to all classes
    zero = discriminant_class(vector(QQ, 12))
    for x in classes:
        if x != zero:
            assert any((vector(QQ, x) * G * vector(QQ, y)) not in ZZ for y in classes)
    n = 5
    assert len(singular) in (2 ** (2 * n - 1) + 2 ** (n - 1), 2 ** (2 * n - 1) - 2 ** (n - 1))
    eps = 1 if len(singular) == 2 ** (2 * n - 1) + 2 ** (n - 1) else -1
    assert eps == 1 and len(singular) == 528
    order = classical_orthogonal_order(n, 2, eps)
    witt_count = prod((2**k - 1) * (2 ** (k - 1) + 1) * 2 ** (2 * k - 2) for k in range(1, n + 1))
    assert order == witt_count == 2**21 * 3**5 * 5**2 * 7 * 17 * 31 == EXPECTED_O_QN_ORDER

    # The spinor sign on reflections: -1 on positive vectors, +1 on negative vectors.
    basis = identity_matrix(ZZ, 12).columns()
    e1, f1, e2, f2 = basis[:4]
    r = basis[4:]
    for v, sign in ((e1 + f1, -1), (e1 - f1, 1), (e2 + f2, -1), (e2 - f2, 1), (r[0], 1), (r[7], 1)):
        s = reflection(G, v)
        assert is_integral_isometry(G, s) and real_spinor_sign(G, frame, s) == sign

    # Joint surjectivity onto the sign factor inside the discriminant kernel.
    minus_U = block_diagonal_matrix(-identity_matrix(ZZ, 2), identity_matrix(ZZ, 10))
    assert is_integral_isometry(G, minus_U) and acts_trivially_on_discriminant(G, minus_U)
    assert real_spinor_sign(G, frame, minus_U) == -1
    assert 2 * order == EXPECTED_INDEX_IN_O and order == EXPECTED_INDEX_IN_O_PLUS

    # Independent kernel witnesses.
    non_kernel_reflection = reflection(G, r[0]).change_ring(ZZ)  # norm -4, divisor 2
    witnesses = {
        "eichler(e1, r1)": eichler_transvection(G, e1, r[0]),
        "eichler(e2, e1 + r3)": eichler_transvection(G, e2, e1 + r[2]),
        "eichler(f2, f1 + r5)": eichler_transvection(G, f2, f1 + r[4]),
        "reflection(e1 - f1)": reflection(G, e1 - f1),
        "reflection(e1 + f1) reflection(e1 + f1 + e2)": reflection(G, e1 + f1) * reflection(G, e1 + f1 + e2),
        "-1 on E8(-2)": block_diagonal_matrix(identity_matrix(ZZ, 4), -identity_matrix(ZZ, 8)),
        "-1": -identity_matrix(ZZ, 12),
    }
    witnesses = {name: g.change_ring(ZZ) for name, g in witnesses.items()}
    witnesses["conjugate by reflection(r1)"] = (
        non_kernel_reflection
        * witnesses["eichler(e2, e1 + r3)"]
        * exact_integral_inverse(G, non_kernel_reflection)
    )
    witnesses["product"] = (
        witnesses["eichler(e1, r1)"]
        * witnesses["-1 on E8(-2)"]
        * witnesses["eichler(f2, f1 + r5)"]
        * exact_integral_inverse(G, witnesses["reflection(e1 - f1)"])
        * witnesses["conjugate by reflection(r1)"]
        * witnesses["reflection(e1 + f1) reflection(e1 + f1 + e2)"]
    )
    # Witnesses built on isotropic vectors and roots outside the coordinate planes.
    u = 2 * e1 + 2 * f1 + r[0] + r[2]  # the second line orbit of the fixture (plane I_2_2)
    w = e2 + f2 + r[0]
    assert u * G * u == 0 and w * G * w == 0
    further = {
        "reflection(e1 + f1 + r1)": reflection(G, e1 + f1 + r[0]),
        "reflection(e1 + f1 + e2 - f2)": reflection(G, e1 + f1 + e2 - f2),
        "reflection(e1 + f1) reflection(3e1 + f1 + r1)": reflection(G, e1 + f1) * reflection(G, 3 * e1 + f1 + r[0]),
        "eichler(u, e2)": eichler_transvection(G, u, e2),
        "eichler(u, e1 - f1)": eichler_transvection(G, u, e1 - f1),
        "eichler(w, e1)": eichler_transvection(G, w, e1),
        "eichler(w, r2 - e2)": eichler_transvection(G, w, r[1] - e2),
        "eichler(w, 5 r7 + 3 f1)": eichler_transvection(G, w, 5 * r[6] + 3 * f1),
    }
    witnesses.update({name: g.change_ring(ZZ) for name, g in further.items()})
    non_members = {
        "reflection(r1)": non_kernel_reflection,
        "-1 on U": minus_U,
        "reflection(e1 + f1)": reflection(G, e1 + f1).change_ring(ZZ),
        "swap of U(2)": block_diagonal_matrix(identity_matrix(ZZ, 2), U, identity_matrix(ZZ, 8)),
        "reflection(r6 + r7)": reflection(G, r[5] + r[6]).change_ring(ZZ),
    }
    # K is normal in O(N): a long product of conjugates of witnesses by isometries outside K.
    pool = list(witnesses.values())
    outside = list(non_members.values())
    long_product = identity_matrix(ZZ, 12)
    for step in range(24):
        h = outside[step % len(outside)]
        long_product = long_product * h * pool[(7 * step + 3) % len(pool)] * exact_integral_inverse(G, h)
    witnesses["product of 24 conjugates"] = long_product
    for name, g in witnesses.items():
        assert in_stable_positive_kernel(G, frame, g), name
        assert g != identity_matrix(ZZ, 12), name
    for name, g in non_members.items():
        assert is_integral_isometry(G, g) and not in_stable_positive_kernel(G, frame, g), name
    assert not acts_trivially_on_discriminant(G, non_members["reflection(r1)"])
    assert not acts_trivially_on_discriminant(G, non_members["swap of U(2)"])
    return {
        "gram": G,
        "frame": frame,
        "classes": classes,
        "order": order,
        "witnesses": witnesses,
        "non_members": non_members,
    }


def hyperbolic_plane_expectations(m):
    """``U(m)``: its four isometries, ``K``, and the two indices, by direct decision."""
    G = matrix(ZZ, [[0, m], [m, 0]])
    frame, signature = maximal_positive_frame(G)
    assert signature == (1, 1)
    isometries = []
    for entries in itertools.product((-1, 0, 1), repeat=4):
        g = matrix(ZZ, 2, 2, entries)
        if is_integral_isometry(G, g):
            g.set_immutable()
            isometries.append(g)
    assert len(isometries) == 4
    kernel = {g for g in isometries if in_stable_positive_kernel(G, frame, g)}
    positive = [g for g in isometries if real_spinor_sign(G, frame, g) == 1]
    return {
        "gram": G,
        "frame": frame,
        "isometries": isometries,
        "kernel": kernel,
        "index_in_O": ZZ(len(isometries)) // len(kernel),
        "index_in_O_plus": ZZ(len(positive)) // len(kernel),
        "discriminant_image_order": len(
            {tuple(sorted((x, act_on_class(g, x)) for x in discriminant_classes(G))) for g in isometries}
        ),
    }


def small_specimen_expectations():
    identity = identity_matrix(ZZ, 2)
    swap = matrix(ZZ, [[0, 1], [1, 0]])
    for g in (identity, swap):
        g.set_immutable()
    U = hyperbolic_plane_expectations(1)
    # A_U = 0: every isometry is stable, and K = O^+(U) = {1, swap}.
    assert U["kernel"] == {identity, swap} and (U["index_in_O"], U["index_in_O_plus"]) == (2, 1)
    assert U["discriminant_image_order"] == 1
    U2 = hyperbolic_plane_expectations(2)
    # A_{U(2)} = (ZZ/2)^2: -1 is stable with spinor sign -1 and the swap moves a class, so K = 1
    # while ker(O -> O(q)) = {1, -1} is not trivial.  |O(q)| = |O^+_2(2)| = 2.
    assert U2["kernel"] == {identity} and (U2["index_in_O"], U2["index_in_O_plus"]) == (4, 2)
    assert U2["discriminant_image_order"] == 2 == classical_orthogonal_order(1, 2, 1)
    assert acts_trivially_on_discriminant(U2["gram"], -identity)
    U3 = hyperbolic_plane_expectations(3)
    # A_{U(3)} = (ZZ/3)^2: O(U(3)) -> O(q) is injective, so the discriminant kernel itself is trivial.
    assert U3["kernel"] == {identity} and (U3["index_in_O"], U3["index_in_O_plus"]) == (4, 2)
    assert U3["discriminant_image_order"] == 4
    assert not any(acts_trivially_on_discriminant(U3["gram"], g) for g in U3["isometries"] if g != identity)
    return {"U": U, "U(2)": U2, "U(3)": U3}


def hyperbolic_root_expectations():
    """``U + E8(-2)``, signature ``(1, 9)``.

    ``A = E8/2E8`` with ``q`` of plus type on ``F_2^8``.  ``O(L) -> O(q)`` is onto (Nikulin, Theorem 1.14.2:
    even, indefinite, ``rank = 10 >= l(A) + 2``), and ``-1`` on ``U`` is stable with spinor sign ``-1``, so
    ``[O : K] = 2 |O^+_8(2)|`` and ``[O^+ : K] = |O^+_8(2)| = 348364800``.
    """
    G = block_sum(("U", "E8(-2)"))
    frame, signature = maximal_positive_frame(G)
    assert signature == (1, 9)
    columns = identity_matrix(ZZ, 10).columns()
    e, f = columns[:2]
    d = columns[2:]
    minus_U = block_diagonal_matrix(-identity_matrix(ZZ, 2), identity_matrix(ZZ, 8))
    assert is_integral_isometry(G, minus_U) and acts_trivially_on_discriminant(G, minus_U)
    assert real_spinor_sign(G, frame, minus_U) == -1
    order = classical_orthogonal_order(4, 2, 1)
    assert order == 348364800 and len([x for x in discriminant_classes(G)
                                       if ZZ(vector(QQ, x) * G * vector(QQ, x)) % 2 == 0]) == 2**7 + 2**3
    u = 2 * e + 2 * f + d[0] + d[2]
    assert u * G * u == 0
    witnesses = {
        "reflection(e - f)": reflection(G, e - f),
        "reflection(e + f + d1)": reflection(G, e + f + d[0]),
        "eichler(u, e - f)": eichler_transvection(G, u, e - f),
        "eichler(f, 3 d4 - d8)": eichler_transvection(G, f, 3 * d[3] - d[7]),
        "reflection(e + f) reflection(3e + f + d1)": reflection(G, e + f) * reflection(G, 3 * e + f + d[0]),
    }
    witnesses = {name: g.change_ring(ZZ) for name, g in witnesses.items()}
    # A slow descent.  With a = K (e - f) the transvection t(u, a) = t(u, e - f)^K has entries of size K^2,
    # and a descent through the unit transvections of the family removes them one step at a time: about 2K
    # decoder steps and 4K syllables.  K = 100001 puts both counts past 10^5; a factorization that gives up
    # at a fixed number of steps of that size refuses a genuine element of K(L).
    # Membership is asserted below with the other witnesses, by this file's own predicates.
    slow = eichler_transvection(G, u, SLOW_DESCENT_MULTIPLE * (e - f)).change_ring(ZZ)
    assert slow == witnesses["eichler(u, e - f)"] ** SLOW_DESCENT_MULTIPLE
    assert max(abs(x) for x in slow.list()) >= SLOW_DESCENT_MULTIPLE**2
    outside = reflection(G, d[4]).change_ring(ZZ)
    witnesses["product"] = (
        outside * witnesses["eichler(u, e - f)"] * outside
        * witnesses["reflection(e + f + d1)"] * witnesses["eichler(f, 3 d4 - d8)"]
    )
    witnesses[f"eichler(u, {SLOW_DESCENT_MULTIPLE} (e - f))"] = slow
    for name, g in witnesses.items():
        assert in_stable_positive_kernel(G, frame, g) and g != identity_matrix(ZZ, 10), name
    non_members = {"-1": -identity_matrix(ZZ, 10), "-1 on U": minus_U, "reflection(d5)": outside,
                   "reflection(e + f)": reflection(G, e + f).change_ring(ZZ)}
    for name, g in non_members.items():
        assert is_integral_isometry(G, g) and not in_stable_positive_kernel(G, frame, g), name
    return {"gram": G, "frame": frame, "witnesses": witnesses, "non_members": non_members,
            "index_in_O": 2 * order, "index_in_O_plus": order}


def hyperbolic_sum_expectations():
    """``U + U(2)``: the smallest specimen with infinite ``K``.

    ``A = (ZZ/2)^2`` with ``|O(q)| = |O^+_2(2)| = 2``.  The swap of ``U(2)`` moves a class and has spinor
    sign ``+1``; ``-1`` on ``U`` is stable with spinor sign ``-1``.  So the joint character is onto
    ``{+1, -1} x O(q)`` and ``[O : K] = 4``, ``[O^+ : K] = 2``.
    """
    U = matrix(ZZ, [[0, 1], [1, 0]])
    G = block_diagonal_matrix(U, 2 * U)
    frame, signature = maximal_positive_frame(G)
    assert signature == (2, 2) and len(discriminant_classes(G)) == 4
    e, f, e2, f2 = identity_matrix(ZZ, 4).columns()
    swap = block_diagonal_matrix(identity_matrix(ZZ, 2), U)
    minus_U = block_diagonal_matrix(-identity_matrix(ZZ, 2), identity_matrix(ZZ, 2))
    assert is_integral_isometry(G, swap) and not acts_trivially_on_discriminant(G, swap)
    assert real_spinor_sign(G, frame, swap) == 1
    assert is_integral_isometry(G, minus_U) and acts_trivially_on_discriminant(G, minus_U)
    assert real_spinor_sign(G, frame, minus_U) == -1
    assert classical_orthogonal_order(1, 2, 1) == 2
    u = e + e2
    a = 2 * f - f2
    assert u * G * u == 0 and u * G * a == 0
    witnesses = {
        "-1": -identity_matrix(ZZ, 4),
        "reflection(e - f + e')": reflection(G, e - f + e2),
        "reflection(e + f) reflection(e + f + e')": reflection(G, e + f) * reflection(G, e + f + e2),
        "eichler(e + e', 2f - f')": eichler_transvection(G, u, a),
        "eichler(f', 3e)": eichler_transvection(G, f2, 3 * e),
    }
    witnesses = {name: g.change_ring(ZZ) for name, g in witnesses.items()}
    witnesses["conjugate by the swap of U(2)"] = swap * witnesses["eichler(e + e', 2f - f')"] * swap
    witnesses["product"] = (
        witnesses["reflection(e - f + e')"]
        * witnesses["eichler(f', 3e)"]
        * witnesses["conjugate by the swap of U(2)"]
        * exact_integral_inverse(G, witnesses["reflection(e + f) reflection(e + f + e')"])
    )
    for name, g in witnesses.items():
        assert in_stable_positive_kernel(G, frame, g) and g != identity_matrix(ZZ, 4), name
    non_members = {"swap of U(2)": swap, "-1 on U": minus_U, "reflection(e + f)": reflection(G, e + f).change_ring(ZZ)}
    for name, g in non_members.items():
        assert is_integral_isometry(G, g) and not in_stable_positive_kernel(G, frame, g), name
    return {"gram": G, "frame": frame, "witnesses": witnesses, "non_members": non_members,
            "index_in_O": 4, "index_in_O_plus": 2}


# ---------------------------------------------------------------------------
# The kernel family named by the interface, rebuilt here from its definitions
# (references/stable-discriminant-kernel-rewriting.md, "Supported hypotheses
# and the kernel family"): t(u, a)(x) = x - (a,x) u + (u,x) a - (a,a)/2 (u,x) u.
# ---------------------------------------------------------------------------


def standard_block(name):
    if name == "U":
        return matrix(ZZ, [[0, 1], [1, 0]])
    if name == "U(2)":
        return matrix(ZZ, [[0, 2], [2, 0]])
    assert name == "E8(-2)"
    block = -4 * identity_matrix(ZZ, 8)
    for i, j in ((1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (3, 8)):
        block[i - 1, j - 1] = block[j - 1, i - 1] = 2
    return block


def block_sum(blocks):
    return block_diagonal_matrix([standard_block(name) for name in blocks], subdivide=False)


def named_kernel_family(blocks):
    G = block_sum(blocks)
    n = G.nrows()
    columns = identity_matrix(ZZ, n).columns()
    offset = {}
    position = 0
    for name in blocks:
        offset[name] = position
        position += standard_block(name).nrows()

    def scalar_on(names, scalar):
        diagonal = [1] * n
        for name in names:
            for i in range(standard_block(name).nrows()):
                diagonal[offset[name] + i] = scalar
        return matrix.diagonal(ZZ, diagonal)

    def t(u, a):
        return eichler_transvection(G, u, -a).change_ring(ZZ)

    family = []
    has = lambda *names: all(name in offset for name in names)
    if has("U"):
        e, f = columns[offset["U"]], columns[offset["U"] + 1]
        swap = identity_matrix(ZZ, n)
        swap[offset["U"] : offset["U"] + 2, offset["U"] : offset["U"] + 2] = matrix(ZZ, [[0, 1], [1, 0]])
        family.append(("s", swap))
    if has("U", "U(2)"):
        family.append(("c", scalar_on(("U", "U(2)"), -1)))
    if has("E8(-2)"):
        family.append(("j", scalar_on(("E8(-2)",), -1)))
        d = [columns[offset["E8(-2)"] + i] for i in range(8)]
    if has("U(2)"):
        e2, f2 = columns[offset["U(2)"]], columns[offset["U(2)"] + 1]
    if has("U", "U(2)"):
        family += [("t(e',e)", t(e2, e)), ("t(e',f)", t(e2, f)), ("t(f',e)", t(f2, e)), ("t(f',f)", t(f2, f))]
    if has("U", "U(2)", "E8(-2)"):
        family += [(f"t(e',d{i + 1})", t(e2, d[i])) for i in range(8)]
        family += [(f"t(f',d{i + 1})", t(f2, d[i])) for i in range(8)]
    if has("U", "E8(-2)"):
        family += [(f"t(e,d{i + 1})", t(e, d[i])) for i in range(8)]
        family += [(f"t(f,d{i + 1})", t(f, d[i])) for i in range(8)]
    return family


# ---------------------------------------------------------------------------
# Independent replay of a certificate in the published schema
# "sage-indefinite-port/stable-positive-kernel-certificate/v1".
#
# What a successful replay proves.  Let Y be the kernel family, S_0 the ambient
# lifts, H = <Y> and Gamma = <S_0, Y>.
#   (a) Every y in Y is an integral isometry with spinor sign +1 that fixes
#       every class of A_L, so H lies in ker(chi).
#   (b) The normality words give x^e y x^-e in H for every lift x, so H is
#       normal in Gamma and Gamma_j := <S_j> H is a group for every stage j.
#   (c) In stage j the recorded orbit is the Gamma_j-orbit of the base point
#       (closed under S_j, hence under inverses on a finite set; H acts
#       trivially), and the T_p form a transversal.  By Schreier's lemma the
#       stabilizer of the base point in Gamma_j is generated by the
#       u(g, p) = T_q^-1 S_g T_p together with the T_p^-1 y T_p, which lie in H
#       by (b).  Each u(g, p) is replayed as T_{j+1,r} ... T_{last,r'} R with R
#       the value of a word in Y; T_{i,r} lies in <S_i>, and <S_i> lies in
#       <S_{j+1}> for i > j because S_{i+1} consists of Schreier generators of
#       stage i.  So the stabilizer is Gamma_{j+1}.
#   (d) The last stage has no stabilizer lifts, so the common stabilizer of all
#       base points in Gamma is H; ker(chi | Gamma) lies between them, so
#       H = ker(chi | Gamma) and [Gamma : H] is the product of the orbit sizes.
# The replay does not prove H = K(L); that is the generation theorem, tested
# below only through factorizations of independent witnesses.
# ---------------------------------------------------------------------------

SCHEMA = "sage-indefinite-port/stable-positive-kernel-certificate/v1"


class ReplayRejection(AssertionError):
    pass


def require(condition, message):
    if not condition:
        raise ReplayRejection(message)


def is_plain_integer(value):
    return isinstance(value, int) and not isinstance(value, bool)


def integer_matrix(rows, n):
    require(isinstance(rows, list) and len(rows) == n, "matrix with a wrong number of rows")
    for row in rows:
        require(isinstance(row, list) and len(row) == n and all(is_plain_integer(x) for x in row),
                "matrix row that is not a list of integers of the right length")
    return matrix(ZZ, n, n, rows)


def word_value(family, inverses, word, n):
    require(isinstance(word, list), "a signed word must be a list of syllables")
    value = identity_matrix(ZZ, n)
    for syllable in word:
        require(isinstance(syllable, list) and len(syllable) == 2 and all(is_plain_integer(x) for x in syllable),
                "malformed syllable")
        index, exponent = syllable
        require(1 <= index <= len(family) and exponent != 0, "syllable out of range")
        factor = family[index - 1] if exponent > 0 else inverses[index - 1]
        value = value * factor ** abs(exponent)
    return value


def replay_certificate(certificate):
    require(isinstance(certificate, dict), "certificate is not an object")
    require(set(certificate) == {"schema", "lattice", "positive_frame", "kernel_family", "ambient_lifts",
                                 "normality", "stages"}, "certificate keys differ from the schema")
    require(certificate["schema"] == SCHEMA, "unknown schema")
    lattice = certificate["lattice"]
    require(isinstance(lattice, dict) and set(lattice) == {"blocks", "gram"}, "lattice keys differ from the schema")
    blocks = lattice["blocks"]
    require(isinstance(blocks, list) and blocks and len(set(blocks)) == len(blocks)
            and all(name in ("U", "U(2)", "E8(-2)") for name in blocks), "undeclared or repeated block")
    G = block_sum(blocks)
    n = G.nrows()
    require(integer_matrix(lattice["gram"], n) == G, "the Gram matrix is not the block sum of the declared blocks")
    Ginv = G.inverse()
    exponent = ZZ(Ginv.denominator())
    scaled_dual = (exponent * Ginv).change_ring(ZZ)  # c -> exponent * x for the dual vector x with (x, b_i) = c_i
    class_count = abs(G.det())
    identity = identity_matrix(ZZ, n)
    own_frame, (p, _) = maximal_positive_frame(G)

    frame_rows = certificate["positive_frame"]
    require(isinstance(frame_rows, list) and len(frame_rows) == p, "positive_frame has the wrong dimension")
    if p:
        for row in frame_rows:
            require(isinstance(row, list) and len(row) == n and all(is_plain_integer(x) for x in row),
                    "malformed positive_frame vector")
        P = matrix(ZZ, frame_rows).transpose()
        require((P.transpose() * G * P).is_positive_definite(), "positive_frame is not positive definite")

    def sigma(M):
        return real_spinor_sign(G, own_frame, M) if p else 1

    def inverse_of(M):
        inv = Ginv * M.transpose() * G
        require(M.transpose() * G * M == G, "a matrix is not an isometry")
        require(all(x in ZZ for x in inv.list()), "an isometry has a non-integral inverse")
        inv = inv.change_ring(ZZ)
        require(inv * M == identity and M * inv == identity, "inverse identity fails")
        return inv

    def family_of(entries):
        require(isinstance(entries, list), "generator family is not a list")
        matrices = []
        for entry in entries:
            require(isinstance(entry, dict) and set(entry) == {"name", "matrix"} and isinstance(entry["name"], str),
                    "generator entry differs from the schema")
            matrices.append(integer_matrix(entry["matrix"], n))
        return matrices

    Y = family_of(certificate["kernel_family"])
    Yinv = [inverse_of(y) for y in Y]
    for y in Y:
        require(sigma(y) == 1, "a kernel family member has spinor sign -1")
        require(acts_trivially_on_discriminant(G, y), "a kernel family member moves a discriminant class")
    lifts = family_of(certificate["ambient_lifts"])
    lift_inverses = [inverse_of(x) for x in lifts]

    # normality
    normality = certificate["normality"]
    require(isinstance(normality, list), "normality is not a list")
    seen = set()
    for entry in normality:
        require(isinstance(entry, dict) and set(entry) == {"lift", "exponent", "words"}, "normality entry keys")
        i, e, words = entry["lift"], entry["exponent"], entry["words"]
        require(is_plain_integer(i) and 1 <= i <= len(lifts) and e in (1, -1) and is_plain_integer(e)
                and (i, e) not in seen, "normality entry out of range or repeated")
        seen.add((i, e))
        require(isinstance(words, list) and len(words) == len(Y), "normality entry with a wrong number of words")
        x, xinv = (lifts[i - 1], lift_inverses[i - 1]) if e == 1 else (lift_inverses[i - 1], lifts[i - 1])
        for y, word in zip(Y, words):
            require(x * y * xinv == word_value(Y, Yinv, word, n), "a normality identity fails")
    require(len(seen) == 2 * len(lifts), "normality does not cover every lift and exponent")

    # pass 1: orbits, transporters and the generator families S_j
    stages = certificate["stages"]
    require(isinstance(stages, list) and stages, "no stages")
    replayed = []
    S = lifts
    Sinv = lift_inverses
    for number, stage in enumerate(stages):
        require(isinstance(stage, dict) and set(stage) == {"action", "base_point", "orbit", "schreier_residuals",
                                                           "stabilizer_lifts"}, "stage keys differ from the schema")
        action = stage["action"]
        require(action == ("spinor" if number == 0 else "discriminant"), "stage with a wrong action")
        if action == "spinor":
            def key_of(point):
                require(is_plain_integer(point) and point in (1, -1), "malformed spinor point")
                return point

            def move(M, key):
                return sigma(M) * key

            limit = 2
            require(stage["base_point"] == 1 and is_plain_integer(stage["base_point"]), "spinor base point is not +1")
        else:
            def key_of(point):
                require(isinstance(point, list) and len(point) == n and all(is_plain_integer(x) for x in point),
                        "malformed dual-coordinate point")
                return tuple(x % exponent for x in scaled_dual * vector(ZZ, point))

            def move(M, key):
                return tuple(x % exponent for x in M * vector(ZZ, key))

            limit = class_count
        base_key = key_of(stage["base_point"])
        orbit = stage["orbit"]
        require(isinstance(orbit, list) and 1 <= len(orbit) <= limit, "orbit size outside the point set")
        keys = []
        transporters = []
        for index, entry in enumerate(orbit):
            require(isinstance(entry, dict) and set(entry) == {"point", "parent", "generator"}, "orbit entry keys")
            key = key_of(entry["point"])
            if index == 0:
                require(entry["parent"] is None and entry["generator"] is None and key == base_key,
                        "orbit[0] is not the base point")
                T = identity
            else:
                q, g = entry["parent"], entry["generator"]
                require(is_plain_integer(q) and 0 <= q < index, "orbit parent out of range")
                require(is_plain_integer(g) and 1 <= abs(g) <= len(S), "orbit generator out of range")
                step = S[g - 1] if g > 0 else Sinv[-g - 1]
                require(move(step, keys[q]) == key, "an orbit point is not the image of its parent")
                T = step * transporters[q]
                require(move(T, base_key) == key, "a transporter does not carry the base point to its point")
            keys.append(key)
            transporters.append(T)
        index_of = {key: index for index, key in enumerate(keys)}
        require(len(index_of) == len(keys), "orbit points are not pairwise distinct classes")
        images = []
        for s in S:
            row = []
            for key in keys:
                image = index_of.get(move(s, key))
                require(image is not None, "the orbit is not closed under a generator")
                row.append(image)
            images.append(row)
        transporter_inverses = [inverse_of(T) for T in transporters]

        def schreier(g, point, S=S, images=images, transporters=transporters, inverses=transporter_inverses):
            return inverses[images[g - 1][point]] * S[g - 1] * transporters[point]

        lifts_here = stage["stabilizer_lifts"]
        require(isinstance(lifts_here, list), "stabilizer_lifts is not a list")
        next_S = []
        for pair in lifts_here:
            require(isinstance(pair, list) and len(pair) == 2 and all(is_plain_integer(x) for x in pair)
                    and 1 <= pair[0] <= len(S) and 0 <= pair[1] < len(orbit), "stabilizer lift out of range")
            u = schreier(*pair)
            require(move(u, base_key) == base_key, "a stabilizer lift moves the base point")
            next_S.append(u)
        residuals = stage["schreier_residuals"]
        require(isinstance(residuals, list) and len(residuals) == len(S), "schreier_residuals has a wrong number of rows")
        for row in residuals:
            require(isinstance(row, list) and len(row) == len(orbit), "schreier_residuals row of a wrong length")
        replayed.append({"S": S, "base_key": base_key, "move": move,
                         "base_vector": None if action == "spinor" else vector(ZZ, base_key), "index_of": index_of, "size": len(orbit),
                         "transporter_inverses": transporter_inverses, "schreier": schreier, "residuals": residuals})
        S = next_S
        Sinv = [inverse_of(u) for u in S]
    require(not S, "the last stage declares stabilizer lifts")

    # pass 2: every Schreier generator sifts through the later stages to its recorded residual word
    records = 0
    word_cache = {}
    for number, stage in enumerate(replayed):
        later = replayed[number + 1 :]
        for g in range(1, len(stage["S"]) + 1):
            for point in range(stage["size"]):
                u = stage["schreier"](g, point)
                require(stage["move"](u, stage["base_key"]) == stage["base_key"], "a Schreier generator moves the base point")
                for other in later:
                    r = other["index_of"].get(tuple(x % exponent for x in u * other["base_vector"]))
                    require(r is not None, "a Schreier generator leaves a later orbit")
                    u = other["transporter_inverses"][r] * u
                word = stage["residuals"][g - 1][point]
                cache_key = json.dumps(word)
                if cache_key not in word_cache:
                    value = word_value(Y, Yinv, word, n)
                    value.set_immutable()
                    word_cache[cache_key] = value
                require(u == word_cache[cache_key], "a Schreier residual is not the value of its recorded word")
                records += 1
    sizes = [stage["size"] for stage in replayed]
    return {
        "orbit_sizes": sizes,
        "kernel_index_in_ambient": prod(sizes),
        "kernel_index_in_positive": prod(sizes[1:]),
        "kernel_family_size": len(Y),
        "schreier_records": records,
        "class_count": class_count,
        "kernel_family": Y,
        "ambient_lifts": lifts,
    }


def replay_rejects(certificate):
    try:
        replay_certificate(certificate)
    except ReplayRejection:
        return True
    return False


def plain(value):
    """Nested lists, dicts, strings, None and Python integers, as after a JSON round trip."""
    if isinstance(value, dict):
        return {str(key): plain(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [plain(item) for item in value]
    if value is None or isinstance(value, str):
        return value
    assert not isinstance(value, (bool, float)) and value in ZZ, f"not certificate data: {value!r}"
    return int(value)


def nontrivial_residual_positions(certificate, replay):
    """Positions of the residual words whose value is not the identity: omitting one changes a statement."""
    Y = replay["kernel_family"]
    n = len(certificate["lattice"]["gram"])
    gram = matrix(ZZ, certificate["lattice"]["gram"])
    inverses = [exact_integral_inverse(gram, y) for y in Y]
    identity = identity_matrix(ZZ, n)
    values = {}
    positions = []
    for j, stage in enumerate(certificate["stages"]):
        for g, row in enumerate(stage["schreier_residuals"]):
            for p, word in enumerate(row):
                key = json.dumps(word)
                if key not in values:
                    values[key] = word_value(Y, inverses, word, n) != identity
                if values[key]:
                    positions.append((j, g, p))
    return positions


def mutated(certificate, change):
    copy = json.loads(json.dumps(certificate))
    change(copy)
    return copy


def omit_residual_word(position):
    def change(certificate):
        j, g, p = position
        certificate["stages"][j]["schreier_residuals"][g][p] = []

    return change


def falsify_residual_word(position):
    """Record the identity where the residual is not trivial, and the first kernel generator where it is."""

    def change(certificate):
        j, g, p = position
        row = certificate["stages"][j]["schreier_residuals"][g]
        n = len(certificate["lattice"]["gram"])
        Y = [matrix(ZZ, entry["matrix"]) for entry in certificate["kernel_family"]]
        gram = matrix(ZZ, certificate["lattice"]["gram"])
        assert Y and Y[0] != identity_matrix(ZZ, n)
        trivial = word_value(Y, [exact_integral_inverse(gram, y) for y in Y], row[p], n) == identity_matrix(ZZ, n)
        row[p] = [[1, 1]] if trivial else []

    return change


def residual_positions(certificate):
    return [
        (j, g, p)
        for j, stage in enumerate(certificate["stages"])
        for g, row in enumerate(stage["schreier_residuals"])
        for p in range(len(row))
    ]


def residual_mutations(certificate, replay, every=True):
    """Omitted and falsified residual records, first and last; emptied words where a residual is not trivial.

    With ``every=False`` only one omission (the first record deleted), the falsified last record and the
    first emptied nontrivial word are produced: each rejection of a late record costs a whole replay.
    """
    positions = residual_positions(certificate)
    assert positions
    nontrivial = nontrivial_residual_positions(certificate, replay)
    changes = [delete_residual_record(positions[0]), falsify_residual_word(positions[-1])]
    changes += [omit_residual_word(nontrivial[0])] if nontrivial else []
    if every:
        changes += [delete_residual_record(positions[-1]), delete_residual_row, falsify_residual_word(positions[0])]
        changes += [omit_residual_word(nontrivial[-1])] if nontrivial else []
    return changes


def delete_residual_record(position):
    def change(certificate):
        j, g, p = position
        del certificate["stages"][j]["schreier_residuals"][g][p]

    return change


def delete_residual_row(certificate):
    del certificate["stages"][0]["schreier_residuals"][-1]


def coset_stage(certificate):
    certificate["stages"][-1]["action"] = "cosets"


def element_enumeration_stage(certificate):
    # a stage whose points are not discriminant classes but matrices of isometries
    stage = certificate["stages"][-1]
    n = len(certificate["lattice"]["gram"])
    one = [[int(i == j) for j in range(n)] for i in range(n)]
    stage["base_point"] = one
    stage["orbit"][0]["point"] = one


def oversized_orbit(certificate):
    # more recorded points than A_L has classes: repeat the base class until the orbit is too long
    stage = certificate["stages"][-1]
    n = len(certificate["lattice"]["gram"])
    classes = abs(matrix(ZZ, certificate["lattice"]["gram"]).det())
    while len(stage["orbit"]) <= classes:
        stage["orbit"].append({"point": stage["base_point"], "parent": 0, "generator": 1})
        for row in stage["schreier_residuals"]:
            row.append([])


def unknown_field(level):
    """A field the schema does not list, in one object of the named level (replay obligation 0)."""

    def change(certificate):
        target = {
            "certificate": lambda: certificate,
            "lattice": lambda: certificate["lattice"],
            "kernel_family entry": lambda: certificate["kernel_family"][-1],
            "ambient_lifts entry": lambda: certificate["ambient_lifts"][-1],
            "normality entry": lambda: certificate["normality"][-1],
            "stage": lambda: certificate["stages"][-1],
            "orbit entry": lambda: certificate["stages"][-1]["orbit"][-1],
        }[level]()
        assert isinstance(target, dict) and "note" not in target
        target["note"] = "not in the schema"

    return change


UNKNOWN_FIELD_LEVELS = ("certificate", "lattice", "kernel_family entry", "ambient_lifts entry", "normality entry",
                        "stage", "orbit entry")


def redeclare_blocks(blocks):
    def change(certificate):
        certificate["lattice"]["blocks"] = list(blocks)

    return change


# ---------------------------------------------------------------------------
# Refusal of element and coset enumeration.  The finite objects of the
# construction are discriminant classes (at most |A_L| <= 1024 per stage), one
# transporter per orbit point and one word per (generator, orbit point).  The
# guard records, while the implementation runs, every call of the GAP and
# Sage operations that list the elements, the cosets or a transversal of a
# group, and every construction of the provider's explicit coset space (the
# full-coset Schreier route of specs/080-enriques-modular-groups/repair.md).
# A recorded call is a violation unless it lists a group whose order is known
# and at most 1024.  Limits: a GAP function object fetched before the guard
# was installed, and loops written without these operations, are not seen;
# the latter are bounded by the node's time budget (|O(q_N)| > 4.6e13).
# ---------------------------------------------------------------------------

GAP_ENUMERATIONS = (
    "Elements", "AsList", "AsSSortedList", "Enumerator", "Iterator", "RightCosets", "RightCoset",
    "RightTransversal", "DoubleCosets", "DoubleCosetRepsAndSizes", "CosetTable", "FactorCosetAction",
)
GAP_GROUP_LISTINGS = ("Elements", "AsList", "AsSSortedList", "Enumerator", "Iterator")


class EnumerationGuard:
    def __init__(self):
        self.calls = []
        self._python = []

    def _record(self, owner, name, size):
        original = getattr(owner, name)
        guard = self

        def recording(*args, **kwargs):
            guard.calls.append((f"{owner.__name__}.{name}", size(*args)))
            return original(*args, **kwargs)

        self._python.append((owner, name, owner.__dict__.get(name), name in owner.__dict__))
        setattr(owner, name, recording)

    def __enter__(self):
        from sage.libs.gap.libgap import libgap

        self._libgap = libgap
        libgap.eval("T004_ENUMERATION_LOG := [];")
        for name in GAP_ENUMERATIONS:
            known = "HasSize(arg[1])" if name in GAP_GROUP_LISTINGS else "false"
            libgap.eval(f"T004_ORIGINAL_{name} := {name};")
            libgap.eval(f'MakeReadWriteGlobal("{name}");')
            libgap.eval(
                f"{name} := function(arg) "
                f"if Length(arg) > 0 and IsGroup(arg[1]) then "
                f'if {known} and IsInt(Size(arg[1])) then Add(T004_ENUMERATION_LOG, ["{name}", Size(arg[1])]); '
                f'else Add(T004_ENUMERATION_LOG, ["{name}", -1]); fi; '
                f"elif Length(arg) > 0 and IsRightCoset(arg[1]) then "
                f'Add(T004_ENUMERATION_LOG, ["{name}", -1]); fi; '
                f"return CallFuncList(T004_ORIGINAL_{name}, arg); end;"
            )
        from sage.groups.libgap_mixin import GroupMixinLibGAP
        from sage.groups.perm_gps.permgroup import PermutationGroup_generic

        for name in ("list", "__iter__", "iteration"):
            self._record(PermutationGroup_generic, name, lambda group, *rest: int(group.order()))
        self._record(PermutationGroup_generic, "cosets", lambda *rest: -1)
        for name in ("list", "__iter__"):
            self._record(GroupMixinLibGAP, name, lambda *rest: -1)
        # The provider's explicit coset space and full-coset Schreier route, where the installed provider
        # revision still has them under these names (private names of sage-extensions; absent names are skipped).
        import importlib

        for module_name, owner_path, names in (
            ("sage_extensions.categories.group.groups", ("_TransversalCosets",), ("__init__",)),
            ("sage_extensions.categories.group.predicate_subgroups", ("PredicateSubgroups", "ParentMethods"),
             ("finite_index_schreier_generators", "finite_index_schreier_generating_morphism")),
        ):
            try:
                owner = importlib.import_module(module_name)
                for part in owner_path:
                    owner = getattr(owner, part)
            except (ImportError, AttributeError):
                continue
            for name in names:
                if hasattr(owner, name):
                    self._record(owner, name, lambda *rest: -1)
        return self

    def __exit__(self, *exc):
        for owner, name, original, owned in reversed(self._python):
            if owned:
                setattr(owner, name, original)
            else:
                delattr(owner, name)
        for name in GAP_ENUMERATIONS:
            self._libgap.eval(f"{name} := T004_ORIGINAL_{name};")
            self._libgap.eval(f'MakeReadOnlyGlobal("{name}");')
        self.calls += [(str(name), int(size)) for name, size in self._libgap.eval("T004_ENUMERATION_LOG").sage()]
        return False

    def violations(self):
        return sorted({call for call in self.calls if not 0 <= call[1] <= MAX_CLASSES_PER_ACTION})


def guard_self_test():
    """The guard sees GAP transversals and large element listings; it is silent on matrix arithmetic."""
    from sage.groups.perm_gps.permgroup_named import SymmetricGroup
    from sage.libs.gap.libgap import libgap

    with EnumerationGuard() as guard:
        libgap.RightTransversal(libgap.SymmetricGroup(4), libgap.AlternatingGroup(4))
        SymmetricGroup(7).list()
        SymmetricGroup(3).list()
        big = libgap.SymmetricGroup(7)
        assert big.Size() == 5040
        big.Elements()
    seen = set(guard.violations())
    assert {("Elements", 5040), ("PermutationGroup_generic.list", 5040), ("RightTransversal", -1)} <= seen
    assert all(size != 6 for _, size in seen) and ("PermutationGroup_generic.list", 6) in guard.calls
    with EnumerationGuard() as guard:
        (matrix(ZZ, [[0, 1], [1, 0]]) ** 3).det()
    assert guard.calls == []
    assert len(libgap.Elements(libgap.SymmetricGroup(3))) == 6


def raises(exception_type, call, *args):
    try:
        call(*args)
    except exception_type:
        return True
    return False


def test_stable_positive_kernel_generation_certificate():
    r"""Issue #80, T004 (``specs/080-enriques-modular-groups/tasks.md``, Unit 1, field ``acceptance``).

    * ``|O(q_N)|`` from the classical formula: ``enriques_expectations``.
    * Replay of the spinor stage and the ten discriminant stages, at most 1024 classes per action, every
      transporter, stabilizer lift, Schreier residual and exact integral inverse: ``replay_certificate`` on the
      packaged certificate, compared with the implementation's own verifier.
    * ``[O(N) : K] = 93997183795200`` and ``[O^+(N) : K] = 46998591897600``: the replayed orbit sizes against
      the classical order.
    * Signed words on independent kernel witnesses: ``check_factorizations``; the word returned for each
      witness is evaluated here and must equal the witness, and non-members must be refused.
    * Specimens: ``U`` (``K = {1, s}``), ``U(2)`` (the trivial-kernel specimen), ``U + U(2)`` and
      ``U + E8(-2)`` (infinite ``K``), ``E8(-2)`` (``K = {1, -1}``), and conflicting hypotheses (a declaration that the Gram matrix does not carry,
      and lattices outside the proved block sets), which must be refused.
    * An omitted residual, and a certificate or a run that enumerates elements or cosets, are rejected.
    """
    enriques = enriques_expectations()
    specimens = small_specimen_expectations()
    hyperbolic_sum = hyperbolic_sum_expectations()
    hyperbolic_root = hyperbolic_root_expectations()
    guard_self_test()
    G = enriques["gram"]
    blocks_N = ("U", "U(2)", "E8(-2)")
    assert block_sum(blocks_N) == G
    expected_family = named_kernel_family(blocks_N)
    assert len(expected_family) == 39
    for name, y in expected_family:
        assert in_stable_positive_kernel(G, enriques["frame"], y), name

    # ----- the implementation under test is first touched here -----
    from sage_indefinite_port.indefinite import stable_congruence as impl

    assert issubclass(impl.StableKernelHypothesisError, ValueError)
    assert issubclass(impl.StableKernelMembershipError, ValueError)
    assert issubclass(impl.StableKernelCertificateError, ValueError)

    def check_factorizations(gram, blocks, frame, members, non_members):
        family = [matrix(ZZ, y) for y in impl.stable_positive_kernel_generators(gram, blocks)]
        named = named_kernel_family(blocks)
        assert family == [y for _, y in named]
        assert tuple(impl.stable_positive_kernel_generator_names(blocks)) == tuple(name for name, _ in named)
        inverses = [exact_integral_inverse(gram, y) for y in family]
        n = gram.nrows()
        for name, g in members.items():
            assert in_stable_positive_kernel(gram, frame, g), name
            assert impl.is_stable_positive_kernel_element(gram, g) is True, name
            word = impl.factor_stable_positive_kernel_element(gram, blocks, g)
            word = plain(word)
            assert word_value(family, inverses, word, n) == g, name
            assert matrix(ZZ, impl.evaluate_signed_word(tuple(family), word, rank=n)) == g, name
        for name, g in non_members.items():
            assert not in_stable_positive_kernel(gram, frame, g), name
            assert impl.is_stable_positive_kernel_element(gram, g) is False, name
            assert raises(impl.StableKernelMembershipError, impl.factor_stable_positive_kernel_element, gram, blocks, g), name
        return family

    def check_rejections(certificate, changes, hypothesis_changes=()):
        for change in changes:
            wrong = mutated(certificate, change)
            assert replay_rejects(wrong), change
            assert raises(impl.StableKernelCertificateError, impl.verify_stable_positive_kernel_certificate, wrong), change
        for change in hypothesis_changes:
            wrong = mutated(certificate, change)
            assert replay_rejects(wrong), change
            assert raises(impl.StableKernelHypothesisError, impl.verify_stable_positive_kernel_certificate, wrong), change

    def check_built_certificate(gram, blocks, index_in_O, index_in_O_plus):
        certificate = plain(impl.build_stable_positive_kernel_certificate(gram, blocks))
        own = replay_certificate(certificate)
        assert own["kernel_family"] == [y for _, y in named_kernel_family(blocks)]
        assert (own["kernel_index_in_ambient"], own["kernel_index_in_positive"]) == (index_in_O, index_in_O_plus)
        assert all(size <= own["class_count"] for size in own["orbit_sizes"][1:])
        theirs = impl.verify_stable_positive_kernel_certificate(certificate)
        assert {key: plain(theirs[key]) for key in theirs} == {key: own[key] for key in theirs}
        return certificate, own

    with EnumerationGuard() as guard:
        # ----- small specimens -----
        identity2 = identity_matrix(ZZ, 2)
        swap = matrix(ZZ, [[0, 1], [1, 0]])
        U, U2 = specimens["U"], specimens["U(2)"]
        family_U = check_factorizations(U["gram"], ("U",), U["frame"], {"1": identity2, "swap": swap},
                                        {"-1": -identity2, "-swap": -swap})
        assert group_closure(family_U, 2, 4) == U["kernel"]
        check_built_certificate(U["gram"], ("U",), U["index_in_O"], U["index_in_O_plus"])
        # U(2): the trivial-kernel specimen.  The family is empty although the discriminant kernel is {1, -1}.
        family_U2 = check_factorizations(U2["gram"], ("U(2)",), U2["frame"], {"1": identity2},
                                         {"-1": -identity2, "swap": swap, "-swap": -swap})
        assert family_U2 == [] and group_closure(family_U2, 2, 4) == U2["kernel"]
        assert plain(impl.factor_stable_positive_kernel_element(U2["gram"], ("U(2)",), identity2)) == []
        check_built_certificate(U2["gram"], ("U(2)",), U2["index_in_O"], U2["index_in_O_plus"])
        # U + U(2): infinite K, both the spinor and the discriminant character nontrivial.
        H = hyperbolic_sum
        check_factorizations(H["gram"], ("U", "U(2)"), H["frame"], H["witnesses"], H["non_members"])
        small, small_own = check_built_certificate(H["gram"], ("U", "U(2)"), H["index_in_O"], H["index_in_O_plus"])
        assert small_own["orbit_sizes"][0] == 2
        check_rejections(
            small,
            residual_mutations(small, small_own) + [coset_stage, element_enumeration_stage, oversized_orbit]
            + [unknown_field(level) for level in UNKNOWN_FIELD_LEVELS],
            [redeclare_blocks(("U", "E8(-2)")), redeclare_blocks(("U(2)", "U")), redeclare_blocks(("U", "U"))],
        )
        # E8(-2), negative definite: O(E8(-2)) = W(E8) of order 696729600 and W(E8)/{1,-1} = O^+_8(2)
        # (Bourbaki, Lie VI Sect. 4 Exercise 1); sigma = +1 on a negative definite lattice.  So K = {1, -1}
        # and [O : K] = [O^+ : K] = |O^+_8(2)|.
        E8 = standard_block("E8(-2)")
        frame_E8, signature_E8 = maximal_positive_frame(E8)
        assert signature_E8 == (0, 8) and classical_orthogonal_order(4, 2, 1) == 696729600 // 2
        family_E8 = check_factorizations(
            E8, ("E8(-2)",), frame_E8, {"1": identity_matrix(ZZ, 8), "-1": -identity_matrix(ZZ, 8)},
            {"reflection(d1)": reflection(E8, identity_matrix(ZZ, 8).column(0)).change_ring(ZZ)})
        assert family_E8 == [-identity_matrix(ZZ, 8)]
        _, E8_own = check_built_certificate(E8, ("E8(-2)",), 348364800, 348364800)
        assert E8_own["orbit_sizes"][0] == 1
        # U + E8(-2): signature (1, 9).
        R = hyperbolic_root
        check_factorizations(R["gram"], ("U", "E8(-2)"), R["frame"], R["witnesses"], R["non_members"])
        check_built_certificate(R["gram"], ("U", "E8(-2)"), R["index_in_O"], R["index_in_O_plus"])
        # the blocks of N in another order: the same named family in the permuted basis
        permuted = ("E8(-2)", "U", "U(2)")
        frame_permuted, _ = maximal_positive_frame(block_sum(permuted))
        permuted_family = check_factorizations(block_sum(permuted), permuted, frame_permuted, {}, {})
        assert len(permuted_family) == 39
        assert all(in_stable_positive_kernel(block_sum(permuted), frame_permuted, y) for y in permuted_family)

        # ----- conflicting hypotheses -----
        U3 = specimens["U(3)"]["gram"]
        swap.set_immutable()
        assert swap not in U2["kernel"]  # the family of U is false for U(2)
        conflicts = [
            (U2["gram"], ("U",)),
            (U["gram"], ("U(2)",)),
            (U3, ("U",)),
            (U3, ("U(3)",)),
            (G, ("U", "U(2)")),
            (G, ("U(2)", "U", "E8(-2)")),
            (block_sum(("U", "U")), ("U", "U")),
            (block_sum(("U(2)", "E8(-2)")), ("U(2)", "E8(-2)")),
            (matrix(ZZ, 0, 0), ()),
        ]
        for gram, blocks in conflicts:
            assert raises(impl.StableKernelHypothesisError, impl.stable_positive_kernel_generators, gram, blocks), blocks
            assert raises(impl.StableKernelHypothesisError, impl.build_stable_positive_kernel_certificate, gram, blocks), blocks
            assert raises(impl.StableKernelHypothesisError, impl.factor_stable_positive_kernel_element, gram, blocks,
                          identity_matrix(ZZ, gram.nrows())), blocks

        # ----- N: the returned family is the named family; witnesses factor through it -----
        family = check_factorizations(G, blocks_N, enriques["frame"], enriques["witnesses"], enriques["non_members"])
        assert [y for _, y in expected_family] == family
        assert matrix(ZZ, impl.standard_gram(blocks_N)) == G
        for name, g in list(enriques["witnesses"].items()) + list(enriques["non_members"].items()):
            assert impl.real_spinor_sign(G, g) == real_spinor_sign(G, enriques["frame"], g), name
            assert impl.acts_trivially_on_discriminant(G, g) == acts_trivially_on_discriminant(G, g), name

        # ----- the proved domain and the closed-formula character orders -----
        supported = {("U",): U["index_in_O"], ("U(2)",): U2["index_in_O"], ("E8(-2)",): 348364800,
                     ("U", "U(2)"): H["index_in_O"], ("U", "E8(-2)"): R["index_in_O"],
                     blocks_N: EXPECTED_INDEX_IN_O}
        for blocks, index in supported.items():
            assert tuple(impl.recognized_blocks(block_sum(blocks))) == blocks, blocks
            assert impl.classical_character_order(blocks) == index, blocks
        assert tuple(impl.recognized_blocks(block_sum(permuted))) == permuted
        for gram in (U3, block_sum(("U", "U")), block_sum(("U(2)", "E8(-2)")), matrix(ZZ, 0, 0), -G,
                     matrix(QQ, 2, 2, [0, 1, 1, 0]) / 2, "U"):
            assert impl.recognized_blocks(gram) is None, gram
        for blocks in (("U",), ("U(2)",), ("U", "U(2)")):
            assert impl.certified_kernel_index(blocks) == supported[blocks], blocks
        assert raises(impl.StableKernelHypothesisError, impl.certified_kernel_index, ("U(2)", "E8(-2)"))

        # ----- N: replay of the packaged certificate -----
        certificate = plain(impl.load_enriques_stable_positive_kernel_certificate())
        own = replay_certificate(certificate)
        assert own["kernel_family"] == family and matrix(ZZ, certificate["lattice"]["gram"]) == G
        sizes = own["orbit_sizes"]
        assert len(sizes) == 11 and sizes[0] == 2, "a spinor stage and ten discriminant stages"
        assert own["class_count"] == MAX_CLASSES_PER_ACTION and all(size <= MAX_CLASSES_PER_ACTION for size in sizes[1:])
        # [Gamma : H] is the product of the orbit sizes and equals the order 2 |O(q_N)| of the whole target of
        # chi, so chi is onto on Gamma and therefore on O(N): [O(N) : K] = 2 |O(q_N)|, [O^+(N) : K] = |O(q_N)|.
        assert own["kernel_index_in_positive"] == enriques["order"] == EXPECTED_INDEX_IN_O_PLUS
        assert own["kernel_index_in_ambient"] == 2 * enriques["order"] == EXPECTED_INDEX_IN_O
        theirs = impl.verify_stable_positive_kernel_certificate(certificate)
        assert set(theirs) == {"orbit_sizes", "kernel_index_in_ambient", "kernel_index_in_positive",
                               "kernel_family_size", "schreier_records"}
        assert {key: plain(theirs[key]) for key in theirs} == {key: own[key] for key in theirs}

        # ----- N: an omitted residual, a coset or element stage, an unknown field in the last orbit entry of
        # the last stage, and a conflicting declaration are rejected -----
        check_rejections(
            certificate,
            residual_mutations(certificate, own, every=False) + [coset_stage, element_enumeration_stage]
            + [unknown_field("orbit entry")],
            [redeclare_blocks(("U", "E8(-2)", "U(2)"))],
        )

    assert guard.violations() == [], f"element or coset enumeration during the construction: {guard.violations()}"
