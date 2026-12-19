# Provider hand-off: full-group marked `an_element_in` asserts

## Observed contract failure

At provider `4075696e65a293740cf8380c1b04f569b0c9d98d`, a marked-lattice core
homset's `an_element_in(H)` raises instead of returning its already computed
witness when `H` is the whole ambient orthogonal group `G = O(L)`. The
operation should accept this degenerate subgroup case: every witness in `G`
already belongs to `H = G`, so no finite-coset construction is necessary.

The exact failing path in `.scratch/results/k3-transport-moving-eichler.log` is:

```text
Arrow category core Mor.an_element_in(L.O())
  -> Cat._core_isomorphism_in
  -> _apex_isomorphism_in_subgroup
  -> FiniteGSets(stabilizer).transporter_on_left_cosets
  -> ambient.has_selected_left_cosets(subgroup)
  -> LeftCosetGSets(subgroup)
  -> objects.py:232
AssertionError: LeftCosetGSets is parameterized by an object of
Category of subgroups, and Orthogonal group O(...) is not one
```

The specimen is a positive transporter between a degree-four K3 primitive
isotropic plane and its distinct image under an integral Eichler transvection
of `Lambda_4`, with `H = G = O(Lambda_4)`. Direct
`Isom(...).an_element()` returns the required full-group witness and passes
forward/inverse Gram and endpoint checks in
`.scratch/results/k3-stabilizer-transport.log`; thus this is specifically the
subgroup-wrapper failure, not absence of a marked isomorphism.

## Suspected owner boundary

`_apex_isomorphism_in_subgroup` and the finite left-coset path belong to the
provider's abstract categories, not to the port. A full-group fast path should
return the direct witness without constructing `LeftCosetGSets(G)`. Proper
subgroups retain the existing finite-coset algorithm. Do not infer negative
transport from this assertion.

The port did not edit the provider or add a compatibility workaround. The full
`O(Lambda_4)` transport acceptance uses direct `Isom(...).an_element()` instead.
