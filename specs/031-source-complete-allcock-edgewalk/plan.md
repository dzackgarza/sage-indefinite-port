# Implementation plan: Source-complete Allcock edgewalk and reflective fundamental-domain algorithms

Authority: [#31](https://github.com/dzackgarza/sage-indefinite-port/issues/31), pinned source `references/vendor/polyhedral_common@1592b246`, issue updated 2026-12-18T20:33:13Z. The original issue retains its complete acceptance.

## Source and owners

Translate the actual pinned Allcock edgewalk, not a substitute Vinberg computation:

- `references/vendor/polyhedral_common@1592b246/src_lorentzian/edgewalk.h` (`GetV0_vector`, `get_simple_cone`, `Get_DataMapping`, `EdgewalkProcedure`, `LORENTZ_RunEdgewalkAlgorithm`, `StandardEdgewalkAnalysis`, isomorphism traversal), `LORENTZ_FundDomain_AllcockEdgewalk.cpp`, `LORENTZ_FundDomain_AllcockEdgewalk_Isomorphism.cpp` and `two_dim_lorentzian.h:70-326`;
- source correspondence and branch map: `references/edgewalk-source-correspondence.md`; design context: `references/port-design.md`, `references/source-to-sage-translation-map.md`, `references/preamble-api.md`;
- port owner modules: `src/sage_indefinite_port/indefinite/edgewalk.py` (public `edgewalk_fundamental_domain`, `edgewalk_isometry`, corner/cusp/walk/termination), `edgewalk_extensions.py` (finite/parabolic extension rules), `edgewalk_rank2.py` (oriented binary anisotropic/isotropic cycle) and `edgewalk_scalars.py` (exact owned scalar conversion);
- existing owners to reuse rather than reimplement: indefinite reduction (`indefinite_reduction.py`), Lorentzian cell utilities (`lorentzian_cells.py`), exact integral isometry/equivalence and the public Sage/research lattice consumers.

The reflection-group edgewalk includes corner/edge/root transitions, isotropic cusp handling and the rank-two cycle. The perfect-cell search remains #15; Eichler recursion and marked isometries remain #18. The shared path is an architectural reference, not shared implementation ownership.

## Repository state that counts as completion

- `edgewalk_fundamental_domain` and `edgewalk_isometry` are exported, unfinished-marker-free public entry points; no `unfinished(31)` marker remains in `src/sage_indefinite_port/indefinite/`.
- The unchanged `tests/acceptance/test_reflective.sage` polyhedral_common, Allcock rank-three, OSCAR Vinberg and E10 cases pass on their required mathematically distinct branches, using the #33 owner-approved branch-representative criterion without dropping any unexercised branch.
- No frozen test or fixture is changed; returned generators/roots/walls/chambers are exact; nonreflectivity is never inferred from a bounded search; no absent source leaf or false termination decision remains.
- The published port/provider pair and independent test provenance are recorded (port `0300513fcf20d774d7a4eccd232e5a8430bb87f1`, provider `sage-extensions` `8f03521060c587760763ac79f71a04405ca78211`, Sage 11.0.rc0).

## Non-goals

- Reopening or duplicating the completed Allcock implementation or acceptance evidence.
- Moving the #15 perfect-domain cell search, #18 Eichler/marked-isometry algorithms, or #68/#70 isometry and line-stabilizer owners into this feature.
- A substitute Vinberg-only computation or an evidence-only record that claims more than the branch-representative sample.
- Changing the frozen acceptance modules, fixtures, budgets or the shared Spec Kit workflow.

## Task design and ordering

| Task | Outcome | After |
| --- | --- | --- |
| T001 | Initial corner selection and exact simple-cone construction for finite and ideal/isotropic starts | none |
| T002 | Primitive simple-root/candidate extension construction and exact wall/corner/edge transitions | T001 |
| T003 | Exact isotropic cusps and the oriented binary rank-two anisotropic/isotropic cycle with source stopping criterion | T001-T002 |
| T004 | Reflective/nonreflective termination reasons and source options, without bounded-search inference | T001-T003 |
| T005 | Prescribed starts, coordinate changes, opposite-signature variants and exact integral chamber/isometry certificates | T001-T004 |
| T006 | Unchanged frozen acceptance on required distinct branches with published port/provider provenance | T001-T005 |

Each task names the focused acceptance selectors or witnesses in `tasks.md`; the unchanged frozen acceptance remains the final certification. Source correspondence is recorded per module and branch in `references/edgewalk-source-correspondence.md`, and each task's acceptance is fixed by the named command or fixture value.

## Risks and boundaries

- The edgewalk shares lattice reductions, cell utilities and isometry operations with #15/#18/#68/#70; changes there must preserve each owner's contract and the frozen acceptance.
- Nonreflectivity exists only with a source-valid reason; bounded probing cannot establish it. Exhaustive mode (`early_termination=False`) and `compute_all_simple_roots=False` must preserve source output semantics.
- A branch-representative sample is branch evidence, not exhaustion of the complete frozen corpus; the issue text records the unexhausted remainder as unclaimed.
- Historical #15 source evidence is reusable, but checkboxes and commit history alone cannot substitute for acceptance and independent provenance.
