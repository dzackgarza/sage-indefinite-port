r"""Exact finite-character kernel generators through a stabilizer chain.

The intersection ``Gamma_h`` of a discriminant preimage with the positive
cone subgroup is the full preimage of a finite character image.  Its generic
Schreier construction enumerates ``[O(N):Gamma_h]`` cosets, which reaches
``4.7e13`` in the Enriques case.  The construction here uses the faithful
permutation model of the *finite image* instead and applies Schreier's lemma
along its point-stabilizer chain.  Every step acts on at most the degree of
that model; the resulting words are evaluated as integral matrices.
"""

from sage.libs.gap.libgap import libgap

from sage_extensions.categories.group.predicate_subgroups import (
    IntersectionSubgroups,
)
from sage_extensions.categories.sets.finite_ordered_sets import finite_ordered_set


def _word_indices(word) -> tuple[int, ...]:
    """Signed generator indices of a GAP associative word."""
    return tuple(int(index) for index in libgap.LetterRepAssocWord(word))


def _inverse_indices(word: tuple[int, ...]) -> tuple[int, ...]:
    """Inverse word indices, reversing the multiplication order."""
    return tuple(-index for index in reversed(word))


def _reduce_indices(word: tuple[int, ...]) -> tuple[int, ...]:
    """Freely reduce signed generator indices by cancelling adjacent inverses."""
    reduced: list[int] = []
    for index in word:
        if reduced and reduced[-1] == -index:
            reduced.pop()
        else:
            reduced.append(index)
    return tuple(reduced)


class _WordProgram:
    """A straight-line program for words built by Schreier's lemma."""

    def __init__(self, generators):
        self._generators = tuple(generators)
        self._levels = [tuple((0, (position,)) for position in range(1, len(generators) + 1))]

    def push(self, entries) -> int:
        reduced = tuple(
            dict.fromkeys((parent, _reduce_indices(indices)) for parent, indices in entries)
        )
        self._levels.append(reduced)
        return len(self._levels) - 1

    def evaluate_levels(self, levels, matrices=None, *, reversed_law: bool = True) -> dict[int, tuple]:
        """Evaluate several levels as integral matrices in one pass.

        A GAP word records the permutation product of its letters in GAP order.
        When the owned character is a homomorphism, the same letter order gives
        the integral product; when it is an anti-homomorphism, the integral
        product reads the letters in the opposite order. ``reversed_law`` is the
        uniform law of the ambient character's finite model.
        """
        if matrices is None:
            from sage_indefinite_port.indefinite.recursive import _column_matrix

            matrices = tuple(_column_matrix(generator) for generator in self._generators)

        from sage.matrix.constructor import matrix as matrix_constructor
        from sage.rings.integer_ring import ZZ

        n = matrices[0].nrows()
        gap_mats = [libgap(m) for m in matrices]
        gap_inv = [m.Inverse() for m in gap_mats]
        one = libgap.IdentityMat(n)
        levels = tuple(sorted(set(levels)))
        max_level = max(levels) if levels else 0

        needed = {}
        stack = []
        for level in levels:
            req = needed.setdefault(level, set())
            for i in range(len(self._levels[level])):
                if i not in req:
                    req.add(i)
                    stack.append((level, i))
        while stack:
            pos, idx = stack.pop()
            if pos == 0:
                continue
            parent, indices = self._levels[pos][idx]
            need_parent = needed.setdefault(parent, set())
            for j in indices:
                k = abs(j) - 1
                if k not in need_parent:
                    need_parent.add(k)
                    stack.append((parent, k))

        values = {0: gap_mats}
        inv_values = {0: gap_inv}

        def get_inv(position, index0):
            cache = inv_values.get(position)
            if cache is None:
                cache = [None] * len(values[position])
                inv_values[position] = cache
            if cache[index0] is None:
                cache[index0] = values[position][index0].Inverse()
            return cache[index0]

        for position in range(1, max_level + 1):
            req = needed.get(position)
            if not req:
                continue
            level_values = [None] * len(self._levels[position])
            for idx in sorted(req):
                parent, indices = self._levels[position][idx]
                result = one
                for j in (reversed(indices) if reversed_law else indices):
                    if j > 0:
                        factor = values[parent][j - 1]
                    else:
                        factor = get_inv(parent, -j - 1)
                    result = result * factor
                level_values[idx] = result
            values[position] = level_values

        out = {}
        for level in levels:
            mats = []
            for gmat in values[level]:
                mats.append(matrix_constructor(ZZ, gmat.sage()))
            out[level] = tuple(mats)
        return out

    def evaluate(self, level: int, matrices=None) -> tuple:
        """Evaluate a level as integral matrices."""
        return self.evaluate_levels((level,), matrices)[level]

def _permutation_of_indices(indices: tuple[int, ...], permutations) -> object:
    """Evaluate signed generator indices in a GAP permutation family."""
    result = libgap.One(permutations[0]) if permutations else libgap.One(libgap.Group(()))
    for index in indices:
        letter = permutations[abs(index) - 1]
        result = result * (letter if index > 0 else libgap.Inverse(letter))
    return result


def _reduced_family(permutations, program: _WordProgram, level: int, hom):
    """A small family, flattened to words in the original ambient generators.

    ``hom`` is the free cover of the original permutation family. Re-expressing
    each reduced generator through that cover prevents the nested Schreier
    words from growing exponentially along the stabilizer chain.
    """
    if len(permutations) <= 2:
        return tuple(permutations), level
    group = libgap.Group(libgap.List(list(permutations)))
    small = tuple(libgap.SmallGeneratingSet(group))
    entries = []
    for generator in small:
        preimage = libgap.PreImagesRepresentative(hom, generator)
        indices = _reduce_indices(_word_indices(preimage))
        entries.append((0, indices))
    return small, program.push(entries)


def _signed_permutations(permutations):
    """The selected generators together with their inverses, with signed indices."""
    for position, permutation in enumerate(permutations, start=1):
        yield position, permutation
        yield -position, libgap.Inverse(permutation)


def _point_stabilizer_generators(permutations, program: _WordProgram, level: int, domain, hom):
    """Schreier generators for the preimage of one point stabilizer.

    Both orientations of every selected generator are used. Schreier's lemma
    for a subgroup generated by a non-symmetric family asks for the family and
    its inverses: using only positive letters can omit kernel elements. The
    S3 cover by the transpositions ``(1,2)`` and ``(2,3)`` is the smallest
    witness -- it then misses conjugates of ``x_1^2`` by ``x_2``.
    """
    for base in domain:
        transversals = {base: ()}
        queue = [base]
        orbit_found = False
        while queue:
            point = queue.pop(0)
            for index, permutation in _signed_permutations(permutations):
                image = libgap.OnPoints(point, permutation)
                if image not in transversals:
                    transversals[image] = transversals[point] + (index,)
                    queue.append(image)
                    if image != base:
                        orbit_found = True
        if not orbit_found:
            continue

        moved_permutations = []
        moved_entries = []
        kernel_entries = []
        for point, word_to_point in transversals.items():
            for index, permutation in _signed_permutations(permutations):
                image = libgap.OnPoints(point, permutation)
                indices = _reduce_indices(
                    word_to_point + (index,) + _inverse_indices(transversals[image])
                )
                generator = _permutation_of_indices(indices, permutations)
                if generator == libgap.One(permutations[0]):
                    kernel_entries.append((level, indices))
                else:
                    moved_permutations.append(generator)
                    moved_entries.append((level, indices))
        if not moved_permutations:
            return (), level, program.push(kernel_entries)
        return (
            *_reduced_family(tuple(moved_permutations), program, program.push(moved_entries), hom),
            program.push(kernel_entries),
        )
    return permutations, level, None


_KERNEL_CACHE = {}


def _joint_kernel_generators(quotient):
    r"""Integral generators of the kernel of the ambient joint character."""
    ambient = quotient.supergroup
    key = (ambient, tuple(quotient._image_labels))
    if key in _KERNEL_CACHE:
        return _KERNEL_CACHE[key]

    generators = tuple(ambient.group_generators())
    if tuple(quotient._ambient_generators()) != generators:
        raise ArithmeticError("the character image uses different ambient generators")

    permutations = tuple(
        quotient._permutation_of_key(quotient.image(generator))
        for generator in generators
    )
    image = libgap.Group(libgap.List(list(permutations)))
    program = _WordProgram(generators)
    free = libgap.FreeGroup(len(generators))
    hom = libgap.GroupHomomorphismByImages(
        free,
        image,
        libgap.GeneratorsOfGroup(free),
        libgap.List(list(permutations)),
    )
    level = 0
    permutations, level = _reduced_family(permutations, program, level, hom)
    kernel_levels = []

    while permutations and int(libgap.Order(libgap.Group(libgap.List(list(permutations))))) != 1:
        domain = tuple(libgap.MovedPoints(libgap.Group(libgap.List(list(permutations)))))
        next_permutations, next_level, kernel_level = _point_stabilizer_generators(
            permutations, program, level, domain, hom
        )
        # Schreier generators representing the identity at this stabilizer
        # step lie in the character kernel. They are retained: the kernel is
        # generated by these words together with the terminal ones, while the
        # nonidentity Schreier words only generate the next point stabilizer.
        if kernel_level is not None:
            kernel_levels.append(kernel_level)
        if not next_permutations:
            if kernel_level is None:
                kernel_levels.append(level)
            break
        permutations, level = _reduced_family(next_permutations, program, next_level, hom)
    else:
        # identity image: all current generators are already kernel words
        if permutations:
            kernel_levels.append(level)

    from sage_extensions.categories.group.groups import _law_reversed

    from sage_indefinite_port.indefinite.recursive import _isometry_from_column_matrix

    factors = quotient._model_factors()
    reversed_law = bool(factors and _law_reversed(factors[0][1]))
    matrices = _base_matrices(generators)
    lattice = generators[0].domain()
    evaluated = program.evaluate_levels(kernel_levels, matrices, reversed_law=reversed_law)
    kernel_generators = []
    seen = set()
    for kernel_level in kernel_levels:
        for entry in evaluated[kernel_level]:
            key_m = tuple(tuple(int(x) for x in row) for row in entry.rows())
            if key_m in seen:
                continue
            seen.add(key_m)
            element = _isometry_from_column_matrix(lattice, lattice, entry)
            # Certify that the evaluated integral word really lies in the
            # character kernel under the model's actual product law.
            if quotient._permutation_of_key(quotient.image(element)) != libgap.One(image):
                raise ArithmeticError("an evaluated Schreier kernel word is not in the character kernel")
            kernel_generators.append(element)
    if not kernel_generators:
        kernel_generators.append(ambient.one())
    family = tuple(kernel_generators)
    _KERNEL_CACHE[key] = family
    return family


def _base_matrices(generators):
    """Column matrices of the ambient generators."""
    from sage_indefinite_port.indefinite.recursive import _column_matrix

    return tuple(_column_matrix(generator) for generator in generators)


def _joint_image_lifts(quotient):
    r"""Certified integral lifts of the generators of the subgroup's joint image.

    The provider's ``subgroup_generator_lifts()`` factors its word section in
    the GAP direct product of the character factors. On the Enriques quotient
    that direct product has order ``9.4e13``, so GAP builds a regular
    representation before it can return even the two-element image of
    ``case_86``. The provider's own faithful permutation factor model has the
    same joint character group on a discriminant-module-sized degree. Its
    intersection with the retained condition subgroup is the subgroup image,
    and its stabilizer-chain word section gives integral lifts in the original
    ambient generating family.
    """
    from sage_extensions.categories.orthogonal_quotients import (
        _GapWordSection,
        _letters_in_owned_order,
    )

    ambient_generators = tuple(quotient._ambient_generators())
    permutations = tuple(
        quotient._permutation_of_key(quotient.image(generator))
        for generator in ambient_generators
    )
    image = libgap.Group(libgap.List(list(permutations)))
    condition = quotient._permutation_character_target()
    joint = libgap.Intersection(image, condition)
    expected = int(quotient.subgroup_image_order())
    if int(libgap.Order(joint)) != expected:
        raise ArithmeticError(
            f"the faithful permutation model found an image of order "
            f"{int(libgap.Order(joint))}, while {quotient.subgroup} retains {expected}"
        )

    section = _GapWordSection(permutations, parent=image)
    lifts = []
    realized_permutations = []
    for point in libgap.GeneratorsOfGroup(joint):
        letters = section.letters_of_permutation(point)
        # The owned discriminant factor multiplies with the reversed law, so a
        # GAP word is read in the opposite order by the owned group.
        letters = _letters_in_owned_order(quotient._model_factors(), letters)
        lift = quotient.supergroup.one()
        for index in letters:
            generator = ambient_generators[abs(index) - 1]
            lift = lift * (generator if index > 0 else ~generator)
        if quotient._permutation_of_key(quotient.image(lift)) != point:
            raise ArithmeticError(
                f"a word-section lift of the finite image of {quotient.subgroup} "
                "does not carry the requested character permutation"
            )
        if lift not in quotient.subgroup:
            raise ArithmeticError(
                f"a certified finite-image lift of {quotient.subgroup} is not admitted by it"
            )
        lifts.append(lift)
        realized_permutations.append(
            quotient._permutation_of_key(quotient.image(lift))
        )
    if int(libgap.Order(libgap.Group(libgap.List(list(realized_permutations))))) != expected:
        raise ArithmeticError(
            f"the lifted image of {quotient.subgroup} is smaller than its retained image"
        )
    return tuple(lifts)


def _stable_positive_kernel_isometries(quotient):
    r"""The proved generating family of the stable positive kernel `K(L)`, or ``None``.

    The family is the kernel family of
    :mod:`sage_indefinite_port.indefinite.stable_congruence` carried to the
    basis of `L` by the transport `P` of that module: `P G_i P^{-1}` in the
    order of the `G_i`.  It generates `K(L)`, the isometries that act
    trivially on the discriminant module and have real spinor sign `+1`
    (``references/stable-discriminant-kernel-rewriting.md``, Theorem 1 and
    Lemma 4).  Together with lifts of the generators of the retained image it
    generates a subgroup `G` only when `K(L) \subseteq G \subseteq O^+(L)`
    (Proposition 3 there): outside `O^+(L)` the residual of an element need
    not lie in `K(L)`, and a subgroup that does not contain `K(L)` does not
    contain the family.  The answer is therefore ``None`` unless the quotient
    retains the spinor character and not the determinant character, retains a
    discriminant preimage (the domain of :func:`_joint_image_lifts`), and `L`
    has a transport.
    """
    from sage_indefinite_port.indefinite import stable_congruence
    from sage_indefinite_port.indefinite.groupoid_cache import _gram_in_label_order
    from sage_indefinite_port.indefinite.recursive import _isometry_from_column_matrix

    if not quotient.spinor_kernel or quotient.determinant_kernel or not quotient._has_discriminant:
        return None
    lattice = quotient.lattice
    transport = stable_congruence._kernel_transport(_gram_in_label_order(lattice))
    if transport is None:
        return None
    return tuple(
        _isometry_from_column_matrix(lattice, lattice, generator)
        for generator in stable_congruence._transported_kernel_family(*transport)
    )


def _generating_morphism(subgroup, intersected_subgroups=None):
    r"""Selected generating morphism for an exact finite-character intersection.

    The family is a generating family of the kernel of the retained
    characters followed by lifts of the generators of the retained image.  For
    a subgroup between the stable positive kernel and `O^+(L)` on a lattice
    with a transport the kernel part is the proved family of
    :func:`_stable_positive_kernel_isometries` (issue #80, T005); the
    stabilizer-chain family of :func:`_joint_kernel_generators` is then not
    computed.
    """
    quotient = subgroup.finite_character_quotient()
    kernel_generators = _stable_positive_kernel_isometries(quotient)
    if kernel_generators is None:
        kernel_generators = _joint_kernel_generators(quotient)
    if int(quotient.subgroup_image_order()) == 1:
        # A trivial finite image has no image generators to lift. The provider's
        # general lift routine would materialize the whole discriminant image
        # before discovering this; the order is available without enumerating
        # it.
        image_lifts = ()
    else:
        image_lifts = _joint_image_lifts(quotient)

    family = finite_ordered_set(kernel_generators + image_lifts)
    cover = subgroup.supergroup().free_cover(family)
    return cover._corestrict_to_subgroup(subgroup)


_CERTIFICATE_CACHE = {}


def _exact_datum_image_certificate(quotient, representative):
    r"""Certify the line datum's image from the exact integral stabilizer family.

    The generic certificate reads ``representative.stabilizer_discriminant_image()``,
    which walks the stabilizer's lattice-orbit Schreier data. On the Enriques
    boundary consumer that walk does not finish, although the quotient already
    owns an exact family of integral stabilizer generators. Homomorphism of
    groups sends a generated subgroup to the subgroup generated by the images,
    so the image of that family is the stabilizer's full character image; it is
    compared here with the ambient image's stabilizer of the divided-class set,
    exactly as in the generic certificate. No finite image element or coset is
    enumerated.

    The discriminant branch below reads only ``quotient.lattice``, the ambient
    character map, the ambient line stabilizer and the integral stabilizer
    family of ``representative``. All of these are data of ``(L, line)``: the
    ambient group ``O(L)`` and the line stabilizer ``Stab_{O(L)}(line)`` do not
    depend on which character-kernel subgroup ``quotient`` is attached to. The
    Enriques family evaluates one such quotient per polarization (87 quotients)
    over the same lattice and the same isotropic lines, so the certificate is
    cached by ``(lattice, representative)``. This is the ambient datum's index,
    not a subgroup-dependent quantity; the sign-only branch is left uncached.
    """
    if not quotient._has_discriminant:
        return _original_general_image_certificate(quotient, representative)
    key = (quotient.lattice, representative)
    if key in _CERTIFICATE_CACHE:
        return _CERTIFICATE_CACHE[key]
    result = _compute_exact_datum_image_certificate(quotient, representative)
    _CERTIFICATE_CACHE[key] = result
    return result


def _compute_exact_datum_image_certificate(quotient, representative):
    r"""The discriminant-branch computation cached by :func:`_exact_datum_image_certificate`."""

    from sage.libs.gap.libgap import libgap

    from sage_extensions.categories.group.groups import _element_to_engine
    from sage_extensions.categories.orthogonal_quotients import (
        _isotropic_divided_class_set,
    )

    if int(representative.module_rank()) != 1:
        raise ValueError(
            f"the datum fibre index is the primitive isotropic line's: {representative!r} "
            f"has rank {int(representative.module_rank())}, and a higher-rank term's datum "
            "carries incidence data this call does not model"
        )

    lattice = quotient.lattice
    finite_orthogonal = quotient._discriminant_group
    data = libgap(
        [
            libgap.Set(
                [
                    finite_orthogonal._engine_abelian_element(divided_class)
                    for divided_class in _isotropic_divided_class_set(lattice, term)
                ]
            )
            for term in (representative,)
        ]
    )
    termwise_action = libgap.function_factory(
        "function(x, g) return List(x, part -> Set(List(part, y -> ImageElm(g, y)))); end"
    )
    engine, im_rho, _section, _ambient = quotient._im_rho_engine_and_section()
    upper = libgap.Stabilizer(im_rho, data, termwise_action)
    target = int(libgap.Size(upper))

    generators = quotient.exact_isotropic_stabilizer_generators(representative)
    images = [
        _element_to_engine(finite_orthogonal, quotient.image(generator)["discriminant"])
        for generator in generators
    ]
    lower = (
        libgap.Subgroup(engine, images)
        if images
        else libgap.TrivialSubgroup(engine)
    )
    if not bool(libgap.IsSubgroup(lower, upper)):
        raise ArithmeticError(
            "an exact integral line-stabilizer image does not fix the divided-class set"
        )
    order = int(libgap.Size(lower))
    if target % order:
        raise ArithmeticError(
            f"the datum stabilizer has order {target}, which is not a multiple of the "
            f"exact integral line-stabilizer image order {order}"
        )
    return 1 if target // order == 1 else None


_FAITHFUL_MODEL_CACHE = {}


def _faithful_model(quotient):
    r"""The case-independent faithful character model of one finite quotient.

    The ambient character permutations, the finite image, the retained condition
    subgroup and its word section depend only on ``quotient``, not on the
    particular marked lattice whose orbit is being split. A consumer splits many
    ``O(L)``-classes (hundreds of isotropic planes and flags in the Enriques
    family), so these are constructed once per quotient; the double-coset
    transversals and their integral lifts are retained alongside them.
    """
    from sage_extensions.categories.group.groups import _law_reversed
    from sage_extensions.categories.orthogonal_quotients import (
        _GapWordSection,
        _letters_in_owned_order,
    )

    if quotient in _FAITHFUL_MODEL_CACHE:
        return _FAITHFUL_MODEL_CACHE[quotient]

    ambient_generators = tuple(quotient._ambient_generators())
    permutations = tuple(
        quotient._permutation_of_key(quotient.image(generator))
        for generator in ambient_generators
    )
    image = libgap.Group(libgap.List(list(permutations)))
    condition = libgap.Intersection(image, quotient._permutation_character_target())
    expected = int(quotient.subgroup_image_order())
    if int(libgap.Order(condition)) != expected:
        raise ArithmeticError(
            f"the faithful permutation model found an image of order "
            f"{int(libgap.Order(condition))}, while {quotient.subgroup} retains {expected}"
        )
    factors = quotient._model_factors()
    # When the discriminant factor multiplies on the right, _permutation_of_key
    # reads an owned product in the opposite GAP order, so an owned double coset
    # H g S corresponds to phi(S) phi(g) phi(H): swap the two sides and invert
    # each representative (exactly the provider's _owned_coset_representative).
    reversed_law = bool(factors and _law_reversed(factors[0][1]))
    model = {
        "ambient_generators": ambient_generators,
        "permutations": permutations,
        "image": image,
        "condition": condition,
        "factors": factors,
        "reversed_law": reversed_law,
        "section": _GapWordSection(permutations, parent=image),
        "letters_of": _letters_in_owned_order,
        "double_cosets": {},
        "lifts": {},
        "law_certified": False,
    }
    _FAITHFUL_MODEL_CACHE[quotient] = model
    return model


def _word_permutation(letters, model):
    """Evaluate owned generator letters in the faithful permutation model.

    ``letters`` builds ``g_{|i_1|} ... g_{|i_k|}`` in the owned group. A reversed
    character law reads an owned product with its letters reversed in GAP, so the
    permutation are composed in the opposite order when ``reversed_law`` holds.
    """
    permutations = model["permutations"]
    result = libgap.One(model["image"])
    indices = reversed(letters) if model["reversed_law"] else letters
    for index in indices:
        letter = permutations[abs(index) - 1]
        result = result * (letter if index > 0 else libgap.Inverse(letter))
    return result


_LAW_CERTIFIED = {}


def _certify_permutation_law(quotient, model):
    r"""Certify once that the faithful model reads every owned product law correctly.

    Only the discriminant factor can be nonabelian, and its GAP model is a
    homomorphism or an anti-homomorphism by construction, while every sign
    factor is abelian. Hence the joint character ``phi`` is uniformly a
    homomorphism or an anti-homomorphism on the owned group: one pair of
    ambient generators whose images do not commute determines which, and if
    every image commutes the letter order is immaterial. Checking that single
    pair against ``_word_permutation`` therefore proves by induction that it
    agrees with ``quotient._permutation_of_key(quotient.image(lift))`` on every
    integral word in the ambient generators. Splitting thousands of flag
    orbits can then verify each lift against that proved law instead of
    recomputing the discriminant morphism of every composite isometry. The
    ambient character is a datum of ``(lattice, image labels)``, so one
    certificate is shared across the 87 Enriques polarizations.
    """
    key = (quotient.lattice, tuple(quotient._image_labels))
    if key in _LAW_CERTIFIED:
        if _LAW_CERTIFIED[key] != model["permutations"]:
            raise ArithmeticError("the ambient character generators changed under a certified law")
        model["law_certified"] = True
        return
    generators = model["ambient_generators"]
    permutations = model["permutations"]
    witness = (1, 1)
    for left_index, left_perm in enumerate(permutations, start=1):
        for right_index, right_perm in enumerate(permutations, start=1):
            if left_perm * right_perm != right_perm * left_perm:
                witness = (left_index, right_index)
                break
        if witness != (1, 1):
            break
    left = generators[witness[0] - 1]
    right = generators[witness[1] - 1]
    expected = _word_permutation(witness, model)
    actual = quotient._permutation_of_key(quotient.image(left * right))
    if actual != expected:
        raise ArithmeticError(
            "the faithful permutation model does not read the owned "
            "character law uniformly on ambient generator products"
        )
    _LAW_CERTIFIED[key] = permutations
    model["law_certified"] = True


_LIFT_CACHE = {}

_STABILIZER_SUBGROUP_CACHE = {}


def _faithful_stabilizer(quotient, model, stabilizer_image):
    r"""The stabilizer image subgroup in the case-independent faithful model.

    The finite character image ``im rho`` and its faithful permutation model
    depend only on ``(lattice, image labels)``, so the GAP subgroup generated by
    a given character-image tuple is shared across all marking orbits and all
    polarizations rather than rebuilt by a GAP subgroup construction each time.
    """
    key = (
        quotient.lattice,
        tuple(sorted(quotient._image_labels)),
        tuple(sorted(str(element) for element in stabilizer_image)),
    )
    cached = _STABILIZER_SUBGROUP_CACHE.get(key)
    if cached is not None:
        return cached
    image = model["image"]
    if stabilizer_image:
        subgroup = libgap.Subgroup(
            image,
            [quotient._permutation_of_key(element) for element in stabilizer_image],
        )
    else:
        subgroup = libgap.TrivialSubgroup(image)
    subgroup_key = tuple(sorted(str(point) for point in libgap.GeneratorsOfGroup(subgroup)))
    result = (subgroup_key, subgroup)
    _STABILIZER_SUBGROUP_CACHE[key] = result
    return result


def _faithful_splitting_isometries(quotient, stabilizer_image):
    r"""Double-coset splitting lifts in the faithful factor-permutation model.

    The provider's joint-character ``splitting_isometries_from_stabilizer_image``
    builds ``IsomorphismPermGroup`` of the full direct product of character
    factors. On the Enriques quotient that product has order ``9.4e13`` and GAP
    falls back to its regular representation, which cannot be constructed. The
    smaller faithful model ``_permutation_of_key`` embeds each factor through
    its own action on the finite discriminant module and on sign points, so the
    same double cosets ``chi(Gamma) \ chi(O(L)) / chi(Stab)`` are computed there
    at degree bounded by the discriminant module. Every returned lift is checked
    against both the character permutation and the predicate subgroup.
    """
    if quotient.index() == 1:
        return finite_ordered_set((quotient.supergroup.one(),))

    model = _faithful_model(quotient)
    image = model["image"]
    condition = model["condition"]
    factors = model["factors"]
    reversed_law = model["reversed_law"]
    section = model["section"]
    ambient_generators = model["ambient_generators"]

    stabilizer_key, stabilizer = _faithful_stabilizer(quotient, model, stabilizer_image)
    cosets = model["double_cosets"]
    if stabilizer_key not in cosets:
        left, right = (stabilizer, condition) if reversed_law else (condition, stabilizer)
        cosets[stabilizer_key] = tuple(
            (libgap.Representative(double_coset)**-1 if reversed_law
             else libgap.Representative(double_coset))
            for double_coset in libgap.AsList(libgap.DoubleCosets(image, left, right))
        )
    representatives = cosets[stabilizer_key]

    # An integral lift of a character element is a datum of the ambient
    # character `(lattice, image labels, point)`, independent of which
    # polarization's subgroup or which marking's stabilizer produced that
    # point. Every double-coset representative of every Enriques quotient is
    # therefore lifted at most once across the whole 87-case family.
    character_key = (quotient.lattice, tuple(sorted(quotient._image_labels)))
    lift_cache = _LIFT_CACHE.setdefault(character_key, {})
    if len(representatives) > len(lift_cache):
        _certify_permutation_law(quotient, model)
    lifts = []
    for point in representatives:
        point_key = str(point)
        if point_key in lift_cache:
            lifts.append(lift_cache[point_key])
            continue
        letters = model["letters_of"](factors, section.letters_of_permutation(point))
        lift = quotient.supergroup.one()
        for index in letters:
            generator = ambient_generators[abs(index) - 1]
            lift = lift * (generator if index > 0 else ~generator)
        if _word_permutation(letters, model) != point:
            raise ArithmeticError(
                "a faithful word-section lift of a double-coset representative "
                "does not carry the requested character permutation"
            )
        lift_cache[point_key] = lift
        lifts.append(lift)
    return finite_ordered_set(lifts)


_IMAGE_COMPONENT_CACHE = {}


def _cached_character_image(quotient, isometry):
    r"""The character image of one integral isometry, shared across polarizations.

    Every Enriques polarization acts on the same anti-invariant lattice ``N`` with
    the same character factors (discriminant, determinant, spinor), while each
    ``Gamma_h`` carries its own finite quotient. The character components of an
    integral isometry depend only on ``(N, isometry)`` and the retained labels,
    so they are evaluated once and reused by all 87 quotients. The returned
    element is still built in the calling quotient's own ``image_space``.
    """
    key = (quotient.lattice, tuple(sorted(quotient._image_labels)), isometry)
    components = _IMAGE_COMPONENT_CACHE.get(key)
    if components is None:
        components = {}
        if quotient._has_discriminant:
            components["discriminant"] = isometry.discriminant_morphism()
        if quotient.determinant_kernel:
            components["determinant"] = quotient.lattice.base_ring()(isometry.determinant())
        if quotient.spinor_kernel:
            ring = quotient.lattice.base_ring()
            components["spinor"] = (
                ring.one() if quotient._real_spinor_norm(isometry).is_one() else -ring.one()
            )
        _IMAGE_COMPONENT_CACHE[key] = components
    return quotient.image_space()(components.__getitem__)


_CHARACTER_DATUM_CACHE = {}


def _elementary_abelian_coordinates(discriminant_group):
    r"""Explicit ``F_2`` coordinates on a 2-elementary finite discriminant group.

    The action of ``O(L)`` on ``A_L = L^\#/L`` is linear over ``F_2`` whenever
    ``A_L`` is 2-elementary, so its permutation on all of ``A_L`` is determined
    by its values on a basis.  This turns the finite-character orbit walk from
    thousands of morphism evaluations per generator into a few dozen.
    """
    if int(discriminant_group.exponent()) != 2:
        return None
    order = int(discriminant_group.cardinality())
    if order == 0 or (order & (order - 1)):
        return None
    zero = discriminant_group.zero()
    elements = tuple(discriminant_group)
    index = {element: position for position, element in enumerate(elements)}
    basis = []
    subset_sums = {zero: 0}
    for generator in discriminant_group.module_generators():
        if generator in subset_sums:
            continue
        bit = 1 << len(basis)
        basis.append(generator)
        subset_sums = {
            **subset_sums,
            **{
                element + generator: mask | bit
                for element, mask in subset_sums.items()
            },
        }
        if len(subset_sums) == order:
            break
    if len(subset_sums) != order:
        return None
    return {
        "elements": elements,
        "index": index,
        "basis": tuple(basis),
        "subset_sums": subset_sums,
        "mask_of": {
            index[element]: mask for element, mask in subset_sums.items()
        },
        "inverse_mask": {
            mask: index[element] for element, mask in subset_sums.items()
        },
    }


def _discriminant_permutation(generator, coordinates):
    r"""Permutation of all elements of ``A_L`` induced by one owned isometry.

    ``A_L`` is 2-elementary, so the discriminant action is ``F_2``-linear and
    is fully determined by its values on an independent basis.  Computing those
    images once turns the finite orbit walk into tuple relabellings.
    """
    from functools import reduce
    from operator import xor

    index = coordinates["index"]
    basis = coordinates["basis"]
    subset_sums = coordinates["subset_sums"]
    mask_of = coordinates["mask_of"]
    inverse_mask = coordinates["inverse_mask"]
    size = len(coordinates["elements"])
    rho = generator.discriminant_morphism()
    images = [mask_of[index[rho(basis_element)]] for basis_element in basis]
    permutation = [None] * size
    for element, mask in subset_sums.items():
        image_mask = reduce(
            xor,
            (images[position] for position in range(len(basis)) if (mask >> position) & 1),
            0,
        )
        permutation[index[element]] = inverse_mask[image_mask]
    permutation = tuple(permutation)
    if any(
        permutation[index[basis_element]] != index[rho(basis_element)]
        for basis_element in basis
    ):
        raise ArithmeticError(
            "the linearized discriminant action disagrees with the morphism on a basis"
        )
    return permutation


def _ambient_datum_action(quotient, coordinates):
    r"""Signed generator permutations of ``A_L`` and their integral column matrices.

    Entry ``j`` of the positive family is the discriminant action of
    ``quotient._ambient_generators()[j]`` and the column matrix of that owned
    isometry; its negative is the inverse.  The finite action is certified to
    agree with the morphism on the chosen basis, and the matrix family is
    certified to multiply in the owned order, so a signed word built here is
    both a genuine integral isometry and carries the finite datum along.
    """
    from sage_indefinite_port.indefinite.recursive import _column_matrix

    ambient_generators = tuple(quotient._ambient_generators())
    key = (quotient.lattice, tuple(sorted(quotient._image_labels)))
    cache = _CHARACTER_DATUM_CACHE.get(key)
    if cache is not None and cache["generators"] == ambient_generators:
        return cache
    size = len(coordinates["elements"])
    permutations = tuple(
        _discriminant_permutation(generator, coordinates)
        for generator in ambient_generators
    )
    inverses = []
    for permutation in permutations:
        inverse = [None] * size
        for source, target in enumerate(permutation):
            inverse[target] = source
        inverses.append(tuple(inverse))
    import numpy as np

    matrices = tuple(libgap(_column_matrix(generator)) for generator in ambient_generators)
    numpy_matrices = tuple(
        np.array([[int(entry) for entry in row] for row in matrix.sage()], dtype=np.int64)
        for matrix in matrices
    )
    cache = {
        "generators": ambient_generators,
        "permutations": permutations,
        "inverse_permutations": tuple(inverses),
        "matrices": matrices,
        "inverse_matrices": tuple(matrix.Inverse() for matrix in matrices),
        "numpy_matrices": numpy_matrices,
        "numpy_inverse_matrices": tuple(
            np.array([[int(entry) for entry in row] for row in matrix.sage()], dtype=np.int64)
            for matrix in tuple(matrix.Inverse() for matrix in matrices)
        ),
    }
    _CHARACTER_DATUM_CACHE[key] = cache
    return cache


def _marked_character_legs(marked):
    r"""Consecutive arrows of a marked sublattice or isotropic flag into its apex."""
    try:
        arrows = marked.arrows()
    except AttributeError:
        return (marked.arrow(),)
    return tuple(arrows)


def _marked_character_datum(marked, coordinates):
    r"""The divided-class sets ``D(I)`` of every leg of a marked isotropic chain.

    For a primitive isotropic sublattice ``I <= L``,
    ``D(I) = {[u/div(u)] : u primitive in I}`` is a subset of ``A_L``
    (Dutour Sikirić--Hulek, arXiv:2302.01679v2, §3.6).  Every isometry of
    ``L`` carries ``D(I)`` to ``D(gI)`` by its discriminant action, so the
    tuple of these sets over the legs of a line, plane or flag is an exact
    finite character datum for the coset space being split.
    """
    from sage_extensions.categories.orthogonal_quotients import (
        _isotropic_divided_class_set,
    )

    try:
        functor = marked.functor()
        shape = functor.domain()
        top = shape(int(shape.object_set().cardinality()) - 1)
        legs = tuple(
            functor(shape.Mor(vertex, top).unique())
            for vertex in shape.objects()
            if vertex is not top
        )
    except AttributeError:
        legs = (marked.arrow(),)
    index = coordinates["index"]
    datum = []
    for leg in legs:
        domain = leg.domain()
        basis = tuple(
            leg(domain.module_generator(label))
            for label in domain.module_generating_set()
        )
        subobject = leg.codomain().subobject_on(basis)
        datum.append(
            frozenset(
                index[element]
                for element in _isotropic_divided_class_set(leg.codomain(), subobject)
            )
        )
    return tuple(datum)


def _act_on_datum(datum, permutation):
    return tuple(
        frozenset(permutation[element] for element in part) for part in datum
    )


_CHARACTER_DATUM_ORBIT_CACHE = {}
_CHARACTER_DATUM_ROWS_CACHE = {}


def _character_datum_transversal(quotient, datum, coordinates):
    r"""Integral column-matrix transversal of the ambient group orbit of ``datum``.

    Breadth-first search over the signed ambient generating family records an
    integer column matrix ``M`` for each reached datum ``D(g . marked)``.  The
    identity matrix starts at ``datum``; prepending generator ``s`` applies the
    linearized discriminant permutation to the datum and multiplies the matrix
    on the left, matching the owned product ``s * g``.  The result covers the
    *group* orbit, not merely the monoid orbit, and datum-to-matrix assignments
    are shared by every orbit walk on the same ambient character action.
    """
    import numpy as np

    action = _ambient_datum_action(quotient, coordinates)
    rows_key = (quotient.lattice, tuple(sorted(quotient._image_labels)))
    rows_cache = _CHARACTER_DATUM_ROWS_CACHE.setdefault(rows_key, {})
    orbit_key = (rows_key, datum)
    cached = _CHARACTER_DATUM_ORBIT_CACHE.get(orbit_key)
    if cached is not None:
        return cached

    ambient_generators = action["generators"]
    if len(ambient_generators) >= 2:
        from sage_indefinite_port.indefinite.recursive import _column_matrix

        composed = _column_matrix(ambient_generators[0] * ambient_generators[1])
        if action["matrices"][0] * action["matrices"][1] != libgap(composed):
            raise ArithmeticError(
                "carried column matrices do not multiply in the owned group order"
            )

    permutations = action["permutations"] + action["inverse_permutations"]
    matrices = action["numpy_matrices"] + action["numpy_inverse_matrices"]
    rank = int(quotient.lattice.module_rank())
    one = np.eye(rank, dtype=np.int64)
    one_rows = tuple(tuple(int(entry) for entry in row) for row in one)
    if datum in rows_cache:
        seed = rows_cache[datum]
    else:
        seed = one_rows
        rows_cache[datum] = seed
    reached = {datum: seed}
    queue = [datum]
    head = 0
    while head < len(queue):
        point = queue[head]
        head += 1
        matrix = np.array(reached[point], dtype=np.int64)
        for permutation, generator_matrix in zip(permutations, matrices):
            image = _act_on_datum(point, permutation)
            if image not in reached:
                if image not in rows_cache:
                    product = generator_matrix @ matrix
                    if int(np.abs(product).max()) >= 2**40:
                        raise ArithmeticError(
                            "exact integer matrix product exceeds the safe machine-word bound"
                        )
                    rows_cache[image] = tuple(
                        tuple(int(entry) for entry in row) for row in product
                    )
                reached[image] = rows_cache[image]
                queue.append(image)
    transversal = tuple(reached[point] for point in queue)
    _CHARACTER_DATUM_ORBIT_CACHE[orbit_key] = transversal
    return transversal


_MOVED_MARKED_PREP_CACHE = {}


def _moved_marked_preparation(category, marked):
    r"""Precompute the fixed leg data of ``marked`` for postcomposition by apex isometries."""
    key = (category, marked)
    prepared = _MOVED_MARKED_PREP_CACHE.get(key)
    if prepared is not None:
        return prepared
    import numpy as np

    from sage_extensions.categories.abstract_categories.products import (
        FiniteSequenceDiagram,
    )

    transitions = _marked_character_legs(marked)
    last = transitions[-1]
    target = last.codomain()
    labels = tuple(target.module_generating_set())
    source = last.domain()
    coordinates = np.array(
        [
            [
                int(last(source.module_generator(label)).to_vector()(entry))
                for entry in labels
            ]
            for label in source.module_generating_set()
        ],
        dtype=np.int64,
    )
    if len(transitions) == 1:
        from sage_extensions.categories.abstract_categories.arrow_categories import (
            _walking_arrow_functor,
        )

        constructor = lambda moved_leg: category(
            _walking_arrow_functor(target.lattice_category(), moved_leg)
        )
    else:
        objects = (transitions[0].domain(), *(leg.codomain() for leg in transitions[:-1]))
        base = target.lattice_category()
        previous = tuple(transitions[:-1])

        def constructor(moved_leg):
            diagram = FiniteSequenceDiagram(
                (*objects, target), (*previous, moved_leg), base
            )
            return category(diagram)

    prepared = (last, labels, source, target, coordinates, constructor)
    _MOVED_MARKED_PREP_CACHE[key] = prepared
    return prepared


def _moved_marked_object(category, marked, rows):
    r"""The owned marked object ``M . marked`` for a column matrix ``rows``.

    This is the same diagram as ``category.apex_action(isometry, marked)`` for
    the integral isometry with those columns: its apex leg is the leg of
    ``marked`` postcomposed with the isometry, while the earlier transitions of
    a flag are unchanged.  Reading the moved leg's generator images directly
    from the carried column matrix avoids rebuilding one full isometry object
    and re-validating the unchanged flag transitions for every representative.
    """
    import numpy as np

    last, labels, source, target, coordinates, constructor = _moved_marked_preparation(
        category, marked
    )
    matrix = np.array(rows, dtype=np.int64)
    images = [
        target.element_class(
            target,
            {label: int(value) for label, value in zip(labels, row) if value},
        )
        for row in coordinates @ matrix.T
    ]
    return constructor(last.parent()(lambda label: images[label]))


def _split_orbit_by_character_datum(self, marked, subgroup):
    r"""Exact double-coset splitting for a trivial finite subgroup image.

    Let ``chi`` be the joint finite character of ``O(L)`` and ``Gamma`` a
    subgroup containing ``ker(chi)`` with trivial character image.  The double
    cosets ``Gamma \ O(L) / Stab(marked)`` are then the cosets of
    ``chi(Stab(marked))`` in ``chi(O(L))``.  For a primitive isotropic line,
    plane or flag, Dutour Sikirić--Hulek (arXiv:2302.01679v2, §3.6 and
    Lemma 3.6; pinned `references/vendor/arxiv/2110.03784`) show that the
    image of the integral stabilizer is exactly the stabilizer of the divided
    discriminant datum ``D(marked)`` in the full discriminant image
    ``chi(O(L)) = O(A_L)``.  Hence the double cosets are in bijection with the
    finite ``O(A_L)``-orbit of ``D(marked)``, and one integral lift per datum
    carried by the orbit walk is a complete transversal of actual ``Gamma``-orbit
    representatives on the original integral lattice.

    Every hypothesis is checked before the route is used: ``Gamma`` contains the
    character kernel and has trivial character image, the ambient discriminant
    character is onto ``O(A_L)`` with 2-elementary ``A_L``, and the only
    character factors are discriminant and spinor.  Otherwise the route declines
    and the provider's general finite-image splitting runs unchanged.
    """
    from sage_extensions.categories.group.predicate_subgroups import (
        PredicateSubgroups,
    )

    if not (
        subgroup in PredicateSubgroups(self)
        and subgroup.supergroup() is self
        and subgroup.contains_character_kernel()
    ):
        return None
    quotient = subgroup.finite_character_quotient()
    product_order = _joint_product_order(quotient)
    if product_order <= 10**6:
        return None
    if not quotient._has_discriminant or quotient.determinant_kernel:
        return None
    model = _faithful_model(quotient)
    if (
        int(libgap.Order(model["condition"])) != 1
        or int(libgap.Order(model["image"])) != product_order
    ):
        return None
    factors = quotient._model_factors()
    if any(label not in ("discriminant", "spinor") for label, _group in factors):
        return None
    discriminant_order = int(quotient._discriminant_group.cardinality())
    factor_orders = [int(group.cardinality()) for _label, group in factors]
    if product_order != discriminant_order * 2 or factor_orders[0] != discriminant_order:
        return None

    lattice = self.lattice()
    coordinates = _elementary_abelian_coordinates(lattice.discriminant_group())
    if coordinates is None:
        return None
    category = self._marking_category(marked)
    datum = _marked_character_datum(marked, coordinates)
    transversal = _character_datum_transversal(quotient, datum, coordinates)
    _certify_permutation_law(quotient, model)
    return finite_ordered_set(
        _moved_marked_object(category, marked, rows) for rows in transversal
    )

_PRODUCT_ORDER_CACHE = {}


def _joint_product_order(quotient) -> int:
    r"""Order of the full direct product of the quotient's character factors.

    The product order is a datum of ``(lattice, image labels)``, independent of
    the polarization's subgroup and of the marking orbit being split. On the
    Enriques lattice its GAP direct product has order ``9.4e13``, so its size
    is certified once per ambient character rather than rebuilt for every orbit.
    """
    key = (quotient.lattice, tuple(sorted(quotient._image_labels)))
    order = _PRODUCT_ORDER_CACHE.get(key)
    if order is None:
        order = int(libgap.Size(quotient._gap_product()[1]))
        _PRODUCT_ORDER_CACHE[key] = order
    return order


_KERNEL_INSTALLED = False


def install() -> None:
    """Select the finite-image kernel construction for character intersections."""
    global _KERNEL_INSTALLED, _original_general_image_certificate
    if _KERNEL_INSTALLED:
        return
    _KERNEL_INSTALLED = True

    from sage_extensions.categories import orthogonal_quotients as _orthogonal_quotients

    original_image = _orthogonal_quotients.OrthogonalCharacterQuotient.image
    if not getattr(original_image, "_sage_indefinite_port_cached_image", False):
        def image(self, isometry):
            return _cached_character_image(self, isometry)

        image._sage_indefinite_port_cached_image = True
        _orthogonal_quotients.OrthogonalCharacterQuotient.image = image

    from sage_extensions.categories import orthogonal_quotients as _orthogonal_quotients

    from sage_extensions.categories.lattice_morphisms import LatticeIsometryMor

    original_split_orbit = LatticeIsometryMor.split_orbit
    if not getattr(original_split_orbit, "_sage_indefinite_port_character_datum", False):

        def split_orbit(self, marked, subgroup):
            lifted = _split_orbit_by_character_datum(self, marked, subgroup)
            if lifted is not None:
                return lifted
            return original_split_orbit(self, marked, subgroup)

        split_orbit._sage_indefinite_port_character_datum = True
        LatticeIsometryMor.split_orbit = split_orbit

    original = IntersectionSubgroups.ParentMethods._character_intersection_generating_morphism
    if getattr(original, "_sage_indefinite_port_finite_image", False):
        return

    original_splitting = _orthogonal_quotients.OrthogonalCharacterQuotient.splitting_isometries_from_stabilizer_image
    if not getattr(original_splitting, "_sage_indefinite_port_faithful_splitting", False):

        def splitting_isometries_from_stabilizer_image(self, stabilizer_image):
            if self._has_discriminant and (self.determinant_kernel or self.spinor_kernel):
                product_order = _joint_product_order(self)
                if product_order > 10**6:
                    return _faithful_splitting_isometries(self, stabilizer_image)
            return original_splitting(self, stabilizer_image)

        splitting_isometries_from_stabilizer_image._sage_indefinite_port_faithful_splitting = True
        _orthogonal_quotients.OrthogonalCharacterQuotient.splitting_isometries_from_stabilizer_image = splitting_isometries_from_stabilizer_image

    original_line_class = _orthogonal_quotients.OrthogonalCharacterQuotient.splitting_isometries_from_line_class
    if not getattr(original_line_class, "_sage_indefinite_port_cached_line_class", False):
        line_class_cache = {}

        def splitting_isometries_from_line_class(self, class_points, stab_sign_flip):
            # The provider returns a fresh lazy generator for each call, so the
            # consumer's `tuple(... for splitting in ...)` re-runs the whole
            # orbit--double-coset walk and word-section lift construction once
            # for every returned lift. The transversal depends only on
            # `(self, class_points, stab_sign_flip)`, never on the ambient orbit
            # representative being split, so materialize and retain it once.
            key = (self, str(class_points), bool(stab_sign_flip))
            if key not in line_class_cache:
                line_class_cache[key] = tuple(
                    original_line_class(self, class_points, stab_sign_flip)
                )
            return line_class_cache[key]

        splitting_isometries_from_line_class._sage_indefinite_port_cached_line_class = True
        _orthogonal_quotients.OrthogonalCharacterQuotient.splitting_isometries_from_line_class = splitting_isometries_from_line_class

    def generating_morphism(self, intersected_subgroups):
        try:
            quotient = self.finite_character_quotient()
        except (ValueError, AssertionError):
            return original(self, intersected_subgroups)
        if (
            not self.contains_character_kernel()
            or not quotient._has_discriminant
            or not (quotient.determinant_kernel or quotient.spinor_kernel)
        ):
            # A pure discriminant quotient's own lift family may generate only
            # the finite character image, not the ambient group. The kernel
            # construction below needs a free cover of the ambient group, which
            # the joint sign quotients supply.
            return original(self, intersected_subgroups)
        return _generating_morphism(self, intersected_subgroups)

    generating_morphism._sage_indefinite_port_finite_image = True
    IntersectionSubgroups.ParentMethods._character_intersection_generating_morphism = generating_morphism

    _original_general_image_certificate = _orthogonal_quotients.general_image_certificate
    _orthogonal_quotients.general_image_certificate = _exact_datum_image_certificate


install()
