r"""Per-class checks of the K3 Type II boundary classes of degree two and four (issue #83).

Subject.  ``tests/specimens/k3_type_ii_planes.json`` records, for the lattices
``Lambda_2`` and ``Lambda_4`` of polarized K3 surfaces, four and nine pairs of
integer vectors.  The nodes of this module act on one recorded pair, or on two
recorded pairs, at a time.  The record carries no label, type or other
expected value: it is input data under test.  Every expected result below is
taken from a definition or a published statement, cited where it is used,
and never from an output of the port's classification.

Governing specification: ``specs/083-k3-type-ii-boundaries/spec.md``, section
"Definitions and sources", items D-1 to D-8, and "User Scenarios & Testing".
"main.tex" is ``references/vendor/arxiv/2502.04301/main.tex`` (Jones, *Type II
degenerations of K3 surfaces of degree 4*); "ksba.tex" is
``references/vendor/arxiv/1205.3144/ksba.tex``.

Definitions and their source locators.

* D-1 (lattices and the frozen basis).  ``Lambda_{2k}`` has Gram matrix the
  block sum ``U, U, E8(-1), E8(-1), <-2k>`` with ``U = [[0, 1], [1, 0]]`` and
  ``E8(-1)`` the negative of Sage's ``CartanMatrix(["E", 8])``: the function
  ``_lambda_2k`` of ``tests/acceptance/test_boundaries.sage:195-198``; the
  lattice is ``<-d> + 2 E8 + 2 U`` of ksba.tex:251 and ``Lambda_{2k}`` of
  main.tex:277.  Its basis ``b_0, ..., b_20`` in this order is the *frozen
  basis*.  Degree two is ``k = 1``, degree four is ``k = 2``.
* D-2 (planes, quotients, classes).  A *plane* is a primitive totally
  isotropic sublattice ``E`` of rank 2; its *quotient* is ``E^perp / E``; two
  planes are in one *class* when an element of the full integral orthogonal
  group ``O(Lambda_{2k})`` carries one onto the other (main.tex:277-282;
  ``tests/fixtures/k3_modular_strata.json``, field
  ``type_ii_correspondence.group``).
* D-3 (the published classification).  Scattone's correspondence
  ``I^perp/I in G(k) <-> I modulo O(Lambda_{2k}) <-> C_I`` (main.tex:277-282,
  with ``G(k)`` the genus of ``<-2k> + E8 + E8``, main.tex:271); degree two:
  four Type II curves, labelled by the root sublattices ``2E_8+A_1``,
  ``E_7+D_10``, ``D_16+A_1``, ``A_17`` (ksba.tex:252-264); degree four: the
  set ``Phi(L)`` of reflective vectors, the generalised type
  ``Span(Phi(L))`` and its nine values (main.tex:285-296).
* D-4 (published types, fixture labels, models).  Fixture fields
  ``degree_two_polarized_k3.type_ii_root_types`` and
  ``degree_four_polarized_k3.type_ii_generalised_types`` of
  ``tests/fixtures/k3_modular_strata.json``; the nine degree-four types of
  main.tex:293-294; a model is the orthogonal sum of the negatives of the
  Cartan matrices of the ADE summands and of ``[-4]`` for each ``<-4>``
  (Bourbaki, *Groupes et algebres de Lie*, Ch. IV-VI, Planches I-VII, for
  determinants and numbers of roots).
* D-5 (reflective vectors of a quotient): the derivation of the
  specification, section D-5, from the definition of main.tex:288-289.
* D-6 (what certifies a classification): ``n`` primitive totally isotropic
  planes whose quotients have pairwise different types that are exactly the
  ``n`` published types are one plane of each class (specification, section
  D-6, from main.tex:277-282, ksba.tex:263 and main.tex:292-296).
* D-7 (the public calls): ``tests/acceptance/consumer.py:161-231``
  (``marked_sublattice``, ``sublattice_of``, ``isotropic_classes``,
  ``isomorphisms``, ``underlying_isometry``).
* D-8 (Eichler transvection): ``t(e, a)(x) = x - (a, x) e + (e, x) a
  - (1/2)(a, a)(e, x) e`` for isotropic ``e`` and ``a`` with ``(a, e) = 0``
  (specification, section D-8; a node that uses it verifies the isometry and
  its inverse by integer arithmetic).

The record (specification, DEC-2).  ``degrees["2"]`` and ``degrees["4"]`` each
hold ``gram``, the Gram matrix of D-1, and ``planes``, an ordered list of
pairs of integer vectors of length 21 in the frozen basis.  The position of a
pair in its list is its class index.  ``provenance`` states how the lists
were produced.  The loader below returns exactly these data.

``test_recorded_plane_is_primitive_isotropic`` (User Story 1, scenario 1).
Input: the two recorded vectors ``v_1, v_2`` of one class and the Gram matrix
``G`` of D-1, which the node builds from the definition and with which the
recorded matrix has to agree.  Asserted, in this order:

1. isotropy: ``(v_1, v_1) = (v_1, v_2) = (v_2, v_2) = 0`` with
   ``(x, y) = x^T G y``.  The span of ``v_1, v_2`` is then totally isotropic,
   because the form is bilinear (D-2).
2. rank: the 2 x 21 matrix ``M`` with rows ``v_1, v_2`` has rank 2.
3. primitivity: the greatest common divisor of the 2 x 2 minors of ``M`` is
   1.  Reason: by the Smith normal form there are ``P`` in ``GL_2(Z)`` and
   ``Q`` in ``GL_21(Z)`` with ``P M Q = (diag(s_1, s_2) | 0)``, ``s_1 | s_2``
   (Newman, *Integral Matrices*, Chapter II).  The greatest common divisor of
   the 2 x 2 minors is the same for ``M`` and ``P M Q``: by the Cauchy-Binet
   formula each minor of a product is an integer combination of the minors
   of a factor, and ``P``, ``Q`` are invertible over ``Z``.  For
   ``(diag(s_1, s_2) | 0)`` it is ``s_1 s_2``.  The rows of ``M Q`` span the
   same lattice as ``s_1 e_1, s_2 e_2``, whose index in its saturation
   ``Z e_1 + Z e_2`` is ``s_1 s_2``, and ``Q`` is an automorphism of
   ``Z^21``; so the row lattice of ``M`` has index ``s_1 s_2`` in its
   saturation.  The frozen basis is a basis of ``Lambda_{2k}``, so the
   sublattice spanned by ``v_1, v_2`` is primitive in ``Lambda_{2k}`` exactly
   when that product is 1.

The node imports nothing from the port (``sage_indefinite_port``) and
nothing from the provider (``sage_extensions``): it is integer arithmetic on
Sage matrices over ``ZZ``.
"""

import json
import pathlib

import pytest
from sage.arith.misc import gcd
from sage.combinat.root_system.cartan_matrix import CartanMatrix
from sage.matrix.constructor import matrix
from sage.matrix.special import block_diagonal_matrix
from sage.modules.free_module_element import vector
from sage.rings.integer_ring import ZZ

RECORD = pathlib.Path(__file__).parent / "specimens" / "k3_type_ii_planes.json"

# D-3: four Type II curves in degree two (ksba.tex:254), nine in degree four
# (main.tex:296).  The class indices of a degree are 0, ..., count - 1.
CLASS_COUNT = {2: 4, 4: 9}

PLANES = [(degree, index) for degree, count in CLASS_COUNT.items() for index in range(count)]
PLANE_IDS = [f"degree_{degree}-class_{index}" for degree, index in PLANES]


def frozen_gram(degree):
    """The Gram matrix of ``Lambda_{2k}``, ``2k = degree``, in the frozen basis (D-1)."""
    hyperbolic = matrix(ZZ, [[0, 1], [1, 0]])
    e8 = -matrix(ZZ, CartanMatrix(["E", 8]))
    return block_diagonal_matrix([hyperbolic, hyperbolic, e8, e8, matrix(ZZ, [[-degree]])], subdivide=False)


def load_record():
    """The committed record of DEC-2, as parsed JSON."""
    return json.loads(RECORD.read_text())


def recorded_gram(degree):
    """The Gram matrix that the record holds for the degree, over ``ZZ``."""
    return matrix(ZZ, load_record()["degrees"][str(degree)]["gram"])


def recorded_plane(degree, index):
    """The two recorded vectors of the class ``index`` of the degree, in the frozen basis."""
    planes = load_record()["degrees"][str(degree)]["planes"]
    assert len(planes) == CLASS_COUNT[degree], (
        f"record: degree {degree} holds {len(planes)} planes, expected {CLASS_COUNT[degree]} (D-3)"
    )
    first, second = planes[index]
    for row in (first, second):
        assert len(row) == 21 and all(type(entry) is int for entry in row), (
            f"record: degree {degree}, class {index}: a vector is not 21 integers"
        )
    return vector(ZZ, first), vector(ZZ, second)


@pytest.mark.parametrize(("degree", "index"), PLANES, ids=PLANE_IDS)
def test_recorded_plane_is_primitive_isotropic(degree, index):
    """User Story 1, scenario 1: the recorded pair spans a plane in the sense of D-2."""
    gram = frozen_gram(degree)
    assert recorded_gram(degree) == gram, f"record: the Gram matrix of degree {degree} is not that of D-1"
    first, second = recorded_plane(degree, index)

    pairings = {
        "(v_1, v_1)": first * gram * first,
        "(v_1, v_2)": first * gram * second,
        "(v_2, v_2)": second * gram * second,
    }
    nonzero = {name: value for name, value in pairings.items() if value != 0}
    assert not nonzero, f"isotropy fails: {nonzero}"

    coordinates = matrix(ZZ, [first, second])
    rank = coordinates.rank()
    assert rank == 2, f"rank fails: the coordinate matrix has rank {rank}, not 2"

    minors_gcd = gcd(coordinates.minors(2))
    assert minors_gcd == 1, f"primitivity fails: the 2 x 2 minors have greatest common divisor {minors_gcd}, not 1"
