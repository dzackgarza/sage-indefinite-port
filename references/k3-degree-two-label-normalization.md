# Degree-two K3 Type II root-label normalization (#33/#95)

**Status:** reason recorded before the fixture change; correction authored by
the independent mathematical test author and accepted by the distinct reviewer
`smxu7ilwr/m1`, whose bounded decision is recorded in
`.specify/workflows/runs/2780cc4a/contribution-review-1.md`, section 4.
Extractor and prose reconciliation does not alter the accepted mathematical
correction.

## Authority and scope

This record is written under the separation of authority in
`CONTRIBUTING.md:14-20,165-171`: the independent mathematical test author,
distinct from the implementation contributor editing
`src/sage_indefinite_port/indefinite/marked_lattices.py`, may correct a frozen
fixture's expected values only through the #33 procedure with the reason
recorded before the change; #95 is the corresponding unchanged frozen-corpus
certification obligation (`AGENTS.md:143,337-342`). The implementation
contributor did not author this correction; a reviewer distinct from both the
implementer and this test author must still review and accept it
(`CONTRIBUTING.md:19,155-163`).

Bounded scope of this record and its correction:

- only the three fixture strings listed below change;
- no production code, test script, frozen assertion, source file, or run is
  modified, committed, pushed, or advanced;
- all four mathematical root systems, all counts, inputs, assertions and other
  fixture content remain unchanged.

## Reason

The frozen degree-two assertion
`tests/acceptance/test_boundaries.sage:201-208` compares

```python
sorted(sublattice_of(plane).isotropic_reduction().norm_two_root_types()
       for plane in planes)
    == sorted(case["type_ii_root_types"])
```

so both sides are compared as literal canonical label strings. The provider's
canonical label contract for `norm_two_root_types()` is documented at
`sage_extensions/categories/lattices.py:10215-10251` (provider revision
`4075696e65a293740cf8380c1b04f569b0c9d98d`): components are joined by `+`,
with `E` before `D` before `A` and decreasing rank within one letter. Its
implementation `_norm_two_root_types` at
`sage_extensions/categories/definite_lattices.py:521-537` realizes this with
`_NORM_TWO_LETTER_ORDER = {"E": 0, "D": 1, "A": 2}` and the sort key
`(letter_order, -rank, label)`. For the four degree-two root systems this
produces exactly

`E8+E8+A1`, `D16+A1`, `E7+D10`, `A17`.

The frozen fixture `tests/fixtures/k3_modular_strata.json:50-55` instead stored
`A1+D16`, `A1+E8+E8`, `A17`, `D10+E7`. Those are the same four root systems
with the summands in lexicographic rather than provider-canonical component
order. The fixture provenance `tests/fixtures/DATA_SOURCES.md:162-178` and the
extractor `references/extract/k3_strata.py:47-88` show the source of that
ordering: line 73 sorts the extracted components with Python `sorted(...)`
before writing the JSON, which alphabetizes `A1+...`/`D10+E7` independently of
the provider's documented serialization order. It is a spelling/order artifact,
not a different mathematical classification.

The published source `references/vendor/arxiv/1205.3144/ksba.tex:252-264`
(vendored verbatim in `KSBA Arxiv/ksba.tex`) states at line 256 that the
degree-two boundary has four Type II curves meeting in one Type III point and
at line 263 that the four Type II components correspond to the root lattices
`2E_8+ A_1`, `E_7+D_{10}`, `D_{16}+ A_1`, and `A_{17}`. The three corrected
aliases preserve exactly these four root systems:

- `A1+D16` -> `D16+A1` (commutativity of the direct sum; matches `D_{16}+A_1`);
- `A1+E8+E8` -> `E8+E8+A1` (commutativity and multiplicity; same as `2E_8+A_1`);
- `D10+E7` -> `E7+D10` (commutativity of the direct sum; matches `E_7+D_{10}`);
- `A17` unchanged (matches `A_{17}`).

These are isomorphisms of the corresponding negative-definite ADE root
lattices; no rank, determinant, discriminant form, root-system type, published
count, or assertion changes.

## Failed degree-two evidence

`.scratch/results/k3-degree2-fixed.log` records the current frozen node at the
provider revision above. The count assertion at line 207 passed (the fixture's
`baily_borel_boundary.type_ii_curves` is 4 and no failure is raised there),
and the failure is exactly the literal string comparison at line 208:

```
>       assert sorted(sublattice_of(plane).isotropic_reduction().norm_two_root_types() for plane in planes) == sorted(case["type_ii_root_types"])
E       AssertionError: assert ['A17', 'D16+...', 'E8+E8+A1'] == ['A1+D16', 'A...17', 'D10+E7']
E         At index 0 diff: 'A17' != 'A1+D16'
```

The pytest display abbreviates the middle of each four-element list; the
first/last visible provider outputs `A17` and `E8+E8+A1`, the four
representative planes, and the provider canonical-label implementation agree
with the four canonical strings above; the mismatch is only the three
non-canonical fixture aliases.

An independent Sage check on explicitly constructed root lattices (using the
provider file at `/repos/sage-extensions/src/sage_extensions/categories/definite_lattices.py`,
whose SHA-256 `f9c3d0bb0c2bd4b1313b06fa7e34845819488e87b93b039d3b15a7f41b3afea7`
matches the vendored read at `4075696e...`) returned:

```
A1+D16 -> D16+A1
A1+E8+E8 -> E8+E8+A1
A17 -> A17
D10+E7 -> E7+D10
sorted provider == ['A17', 'D16+A1', 'E7+D10', 'E8+E8+A1']
sorted old fixture == ['A1+D16', 'A1+E8+E8', 'A17', 'D10+E7']
sorted new fixture == ['A17', 'D16+A1', 'E7+D10', 'E8+E8+A1']
```

The old sorted fixture list is unequal to the provider list; the corrected
sorted fixture list equals it.

## Exact correction

`tests/fixtures/k3_modular_strata.json`, `degree_two_polarized_k3.type_ii_root_types`:

| index | old | new |
| --- | --- | --- |
| 0 | `A1+D16` | `D16+A1` |
| 1 | `A1+E8+E8` | `E8+E8+A1` |
| 2 | `A17` | `A17` (unchanged) |
| 3 | `D10+E7` | `E7+D10` |

No other JSON value, key, ordering, source locator, or file content is changed.

## Chronology (UTC)

1. `2026-12-19T07:24:13Z` — this reason, source locators, provider revision,
   failed-log evidence and proposed three-string correction recorded in this
   reference file, 11 seconds before editing the fixture.
2. `2026-12-19T07:24:24Z` — fixture edited in place via an atomic
   same-directory temporary file. The raw diff is exactly three lines in
   `tests/fixtures/k3_modular_strata.json`: line 51 `"A1+D16"` ->
   `"D16+A1"`, line 52 `"A1+E8+E8"` -> `"E8+E8+A1"`, line 54 `"D10+E7"` ->
   `"E7+D10"`; line 53 `"A17"` is unchanged. Python JSON structural
   comparison reports exactly the three paths
   `degree_two_polarized_k3.type_ii_root_types[0,1,3]` differing and no other
   key, value, list length, order, or source locator change. SHA-256 before
   `57f2c795fa404565d8d1237deadcdf3c3ce25e890a0f9265078a8816ee9e04fc`;
   after `2473dd9c4894adceea3227348538d67588bdd3269a66183ff794702d0795f955`.
3. `2026-12-19T07:25Z` — evidence and changes recorded in
   `.ultramath/k3-normalization-author/report.md`; independent review was
   pending at that time and was completed later as recorded below. No commit,
   push, production-code edit, test-script edit, or run advancement was performed.

## Independent review decision

The distinct non-author reviewer `smxu7ilwr/m1` independently checked
(i) the four published root systems in `ksba.tex:252-264`; (ii) the provider
contract and `_norm_two_root_types` implementation at revision
`4075696e65a293740cf8380c1b04f569b0c9d98d`; (iii) the exact three-string
fixture change; and (iv) the independent red/green degree-two logs.
The reviewer's attributable decision at
`.specify/workflows/runs/2780cc4a/contribution-review-1.md`, section 4,
is **Bounded normalization sub-decision: ACCEPT**. It establishes that the
changed strings preserve the four mathematical root systems, use the
provider's documented canonical serialization, and constitute a legitimate
bounded #33 correction. It does not cite the prior test author's pending
verification request as a review acceptance.

The unchanged frozen degree-two assertion subsequently passed in
`.scratch/results/k3-degree2-normalized-pytest.log`. The extractor/prose
reconciliation was independently regenerated byte-for-byte as recorded below;
it does not change the accepted root systems.

## Extractor/prose reconciliation follow-up

### Reason

The accepted fixture correction changed only the three non-canonical degree-two
component spellings, but `references/extract/k3_strata.py` still lexicographically
sorts ADE summands and would regenerate the rejected aliases. The degree-two
prose in `tests/fixtures/DATA_SOURCES.md` retains two of those aliases. This
follow-up reconciles those two sources with the accepted provider component
order `E` before `D` before `A`, with decreasing rank within one letter. It
preserves the accepted outer fixture order `[D16+A1, E8+E8+A1, A17, E7+D10]`
by retaining the deterministic outer sort on the pre-normalization
lexicographic labels; it does not re-sort the canonical labels themselves.
No root system, citation, fixture value, production code, test, run state, or
other generated value is changed.

### Follow-up chronology (UTC)

1. `2026-12-19T09:04:40Z` — reason and bounded ordering rule recorded before editing the
   extractor or prose; byte-for-byte regeneration and a scoped diff inspection
   are required verification for the follow-up.
2. `2026-12-19T09:08:20Z` — reconciled the extractor and degree-two prose as scoped. Direct
   `python3 -B references/extract/k3_strata.py` regeneration succeeded; `cmp`
   confirmed byte-for-byte identity with the pre-run accepted fixture and
   SHA-256 remained `2473dd9c4894adceea3227348538d67588bdd3269a66183ff794702d0795f955`.
   The required outer list remained `[D16+A1, E8+E8+A1, A17, E7+D10]`.
   Scoped `git diff --check` passed and the diff was inspected.
