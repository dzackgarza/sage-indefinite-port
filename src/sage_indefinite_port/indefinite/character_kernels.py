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

    def evaluate_levels(self, levels, matrices=None) -> dict[int, tuple]:
        """Evaluate several levels as integral matrices in one pass."""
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
                # The finite permutation model reverses morphism composition,
                # so a GAP word is evaluated in the owned group in reverse.
                for j in reversed(indices):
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
    program = _WordProgram(generators)
    free = libgap.FreeGroup(len(generators))
    hom = libgap.GroupHomomorphismByImages(
        free,
        libgap.Group(libgap.List(list(permutations))),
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

    from sage_indefinite_port.indefinite.recursive import _isometry_from_column_matrix

    matrices = _base_matrices(generators)
    lattice = generators[0].domain()
    evaluated = program.evaluate_levels(kernel_levels, matrices)
    kernel_generators = []
    seen = set()
    for kernel_level in kernel_levels:
        for entry in evaluated[kernel_level]:
            key_m = tuple(tuple(int(x) for x in row) for row in entry.rows())
            if key_m in seen:
                continue
            seen.add(key_m)
            element = _isometry_from_column_matrix(lattice, lattice, entry)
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


def _generating_morphism(subgroup, intersected_subgroups=None):
    r"""Selected generating morphism for an exact finite-character intersection."""
    quotient = subgroup.finite_character_quotient()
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


_KERNEL_INSTALLED = False


def install() -> None:
    """Select the finite-image kernel construction for character intersections."""
    global _KERNEL_INSTALLED, _original_general_image_certificate
    if _KERNEL_INSTALLED:
        return
    _KERNEL_INSTALLED = True

    original = IntersectionSubgroups.ParentMethods._character_intersection_generating_morphism
    if getattr(original, "_sage_indefinite_port_finite_image", False):
        return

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

    from sage_extensions.categories import orthogonal_quotients as _orthogonal_quotients

    _original_general_image_certificate = _orthogonal_quotients.general_image_certificate
    _orthogonal_quotients.general_image_certificate = _exact_datum_image_certificate


install()
