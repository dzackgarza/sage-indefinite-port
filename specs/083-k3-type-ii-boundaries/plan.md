# Implementation Plan: Degree-2 and degree-4 K3 Type II boundary classes and their published types

**Branch**: `wt/plan-83` | **Date**: 2026-12-24 | **Spec**: [spec.md](spec.md)

**Input**: `specs/083-k3-type-ii-boundaries/spec.md`, reviewed `aligned` (run b8f19366, `spec-review-1.md`; debt S1 to S3 closed in the specification), corrected after `plan-review-1.md`, `plan-review-2.md` and `plan-review-3.md` (see *Corrections after plan review 1*, *Corrections after plan review 2* and *Correction after plan review 3*), for [#83](https://github.com/dzackgarza/sage-indefinite-port/issues/83). `repair.md` of this directory stays in force for the landed dispatch.

## Summary

The public call `isotropic_classes(L, 2)` already returns four and nine planes for `Lambda_2` and `Lambda_4`, and the two frozen nodes pass on counts and sorted degree-two labels. What #83 still lacks is evidence per class: which plane carries which published type (in degree four the frozen assertion is a count), verified integral transport and stabilizer data, a provider that answers the restricted witness question for the whole group, attributable independent reviews, a reviewed record of the degree-two fixture correction, and one execution at a published pair. The plan adds one committed record of 13 planes, one test module whose nodes each act on one plane or one pair, three review units, one documents unit, one provider-delivery unit, one budget unit for the frozen nodes, one unit that makes the budget builder run again, and two late parity units. The provider repair is specified in its own repository as [sage-extensions#687](https://github.com/dzackgarza/sage-extensions/issues/687) (sub-issue of sage-extensions#58) and is delivered by the local unit T015. No file under `src/`, `tests/acceptance/` or `tests/fixtures/` changes.

## Technical Context

**Language/Version**: Python 3 in Sage 10.10 (`sage` on the host; `ghcr.io/dzackgarza/sage:develop` in CI).

**Primary Dependencies**: Sage (integer matrices, `IntegralLattice`, short vectors of definite forms); provider `sage-extensions` tracked at its `main` (`pyproject.toml:7`); the public objects of spec D-7.

**Storage**: one committed JSON record, `tests/specimens/k3_type_ii_planes.json` (spec DEC-2): input data, no expected value.

**Testing**: one node per process with `just test-node 'tests/<file>::<node>'` (`ci.one_node`, justfile:34).

**Target Platform**: Linux. **Project Type**: mathematical library; this feature is a record, tests and documents.

**Performance Goals / Constraints / Scale**: none stated by the request. 13 planes in rank 21; quotients of rank 17.

## Simplification (Frontier Simplify, before_plan hook)

Compared with the simplest design that meets #83 (per-class checks, their reviews, the provider repair, the published-pair record):

- No new caller surface, result type, label metadata or packaged data (spec DEC-1). The checks are ordinary pytest nodes in one module.
- No certificate file or validator. The type assignment is a dictionary in the test module that each per-class node confirms by computation (DEC-4).
- No review file under `references/`: a review is a comment on #83, #95, #33 or #78 and one line of "Review record" (DEC-10).
- No port workaround for the whole-group defect; the repair is four hours of provider work in #687, dispatched by T015 (DEC-9).
- No new CI workflow. The published-pair unit uses the existing Acceptance workflow with the `tier2` corpus, to which the new nodes are added as lines of `ci/acceptance_tier2.txt`.
- Budgets are kept although `just test-node` does not load `ci.test_budgets` and `ci/test_budgets.json` holds only `tests/acceptance` nodes at `349284f4`: DEC-12 states them, and `ci/pytest_batches.py:44` loads the plugin in the Acceptance workflow, which refuses a node without an entry. The builder at `349284f4` keeps only `tests/acceptance/test_*.sage` nodes (`ci/build_test_budgets.py:35-45`) and loads the model modules of `ORDER = "ABCDFEG"` (line 15), so T001 changes the builder (stated in T001) and each test unit then writes theory, model and entries in its own commit. The builder does not run at `349284f4`: it raises `KeyError: 'inconsistent_with_table'` at `ci/test_budget_models/B.py:721`, because `tests/fixtures/enriques_classical_indices.json` has held only the key `consistent_with_table` since `1f1b678c`. T017 corrects that line first and lands the one existing entry that the rebuild then changes, so that every later rebuild starts from a committed table equal to the builder's output. The two frozen K3 nodes have entries of 4.42 s and 0.882 s that price the route before the dispatch (`ci/test_budgets.json:26852-26853`, `ci/test_budget_models/B.py:684-694`); T016 corrects them and is the one budget unit, because it changes no test.
- Only `plan.md` is written at this stage: the specification already holds the definitions, the data format (DEC-2) and the provider contract (DEC-9), so `research.md`, `data-model.md`, `contracts/` and `quickstart.md` would restate it.
- Four milestones, because four results can be inspected separately: the types, the group-side data, the records, the published pair.

## Changes of the specification after its review

None of substance. The three debt edits of `spec-review-1.md` were made (D-2 sentence on `Gamma_d`; out-of-scope owner row now #82 closed, #43 open, #92; User Story 5 scenario 1 general-argument clause; DEC-10 locator CONTRIBUTING.md:74).

Partition fixed here, as DEC-15 leaves it to the plan:

- User Story 3 scenario 5 (whole-group splitting, `L.O().split_orbit(m, L.O())`) is asserted in `test_stabilizer_generators_preserve_the_plane[...]`, on the same plane.
- User Story 3 scenario 2 and the `.an_element_in(L.O()) is None` clause of scenario 3 are added to `test_transporter_to_eichler_image[...]` and `test_planes_of_different_types_are_not_isomorphic[...]` by T008, after the provider repair. Until T008 those nodes assert scenarios 1 and 3 (`.is_empty()`), which hold at provider `8e99cb6`. No assertion is dropped; T008 only adds.

## Constitution Check

| Rule | Where it is met |
| --- | --- |
| AGENTS.md, *Tests and acceptance*: frozen modules and fixtures are not edited | no unit has a path under `tests/acceptance/` or `tests/fixtures/`; FR-001 |
| AGENTS.md: "A legitimate fixture/API correction goes through #33 with its reason recorded before the change" | T010 writes the amendment on #33 and the review on #95 (DEC-10) |
| AGENTS.md: a new test gets its budget before it lands | T017 first makes the builder run at all (`B.py:721`) and commits its output, so that "no changed key" can hold for every later rebuild; T001 (which then makes the builder admit the module), T002, T003, T004, T006, T007, T012 each write theory, model and entries in the commit that adds the nodes; T008 re-derives the entries of the 26 nodes it changes, in its commit; T016 re-derives the entries of the two frozen K3 nodes for the dispatched route and records their prices; each test unit also records the price of every node it adds (T008: of the 26 it changes), from the passed single-node run of its acceptance |
| AGENTS.md, *Source-faithful implementation*: a defect of a generic research operation is reported at its research issue | sage-extensions#687 (sub-issue of sage-extensions#58), with its T003 comment on sage-extensions#58; delivered by T015 |
| CONTRIBUTING.md, *Jurisdiction*: independent test author, distinct reviewer | roles below |
| AGENTS.md: no whole module or family as an inner-loop step | every acceptance is single nodes through `just test-node` |
| Owner (request, message 2): small non-trivial examples first; parity last | every node of v1.1 to v1.3 acts on one recorded plane or one pair; the fresh classification and the published-pair run are v1.4 and nothing depends on them (FR-014) |
| Owner: a provider change is a task in `dzackgarza/sage-extensions`, never an upstream pull request | #687, dispatched by T015 and delivered on the provider's `main` |
| Runbook, *Complete planning* | the provider contract, check and milestone are written in #687; the local unit T015 links to that milestone and is accepted on its delivered result (runbook, *Native Git checkpoints*); no unit here plans, specifies or decides |

No violation; the Complexity Tracking table is empty.

## Roles

| Role | Units | Constraint |
| --- | --- | --- |
| Independent test author A | T017, T001 to T004, T006 to T008, T011, T012, T016 | implemented neither the dispatch of run `2780cc4a` nor #687 T002; is not R (FR-008) |
| Independent reviewer R | T005, T009, T010, T013 | is not A; implemented neither the dispatch nor #687 T002; did not write the fixture correction of 2026-12-19 |
| Provider delivery operator | T015 | dispatches #687 T001, T002, T003 in `dzackgarza/sage-extensions` to three distinct agents, as #687 states; is none of the three, and is neither A nor R |
| Provider test author, implementer, reviewer | sage-extensions#687 T001, T002, T003 (within T015) | three distinct agents, as #687 states |
| Parity operator | T014 | writes no test and changes no assertion |

## Project Structure

```text
specs/083-k3-type-ii-boundaries/
├── spec.md, repair.md, checklists/
└── plan.md                                  # this file
tests/
├── specimens/k3_type_ii_planes.json         # T001 (new directory; outside the frozen tests/fixtures)
└── test_oracle_k3_type_ii_classes.py        # T001 to T004, T006 to T008, T012
references/
├── k3-type-ii-boundaries.md                 # T001, T002, T003, T004, T006 sections and locators; T005, T009, T010, T013, T015 "Review record"; T011; T014
├── k3-degree-two-label-normalization.md     # T011
└── complexity/
    ├── boundary-components.md               # budget theory: each test unit; section "K3 lattices of degree 2 and 4" rewritten by T016
    └── triage.md                            # price rows T016 and every test unit (T001-T004, T006-T008, T012); tier-2 row T012
ci/
├── build_test_budgets.py                    # T001 (admits the module; loads model K)
├── test_budget_models/K.py                  # new model module of this feature: T001, extended by each test unit
├── test_budget_models/nodes.txt             # node ids appended by each test unit
├── test_budget_models/B.py                  # T017 (line 721, the fixture key); T016 (lines 684-694, the two frozen K3 nodes)
├── test_budgets.json                        # rebuilt by T017, by each test unit and by T016
└── acceptance_tier2.txt                     # T012
justfile                                     # private _accept-083-* recipes, appended after the last recipe
```

**Structure Decision**: one test module beside the existing `tests/test_*.py` modules; the record under `tests/specimens/`. No file under `src/`.

## Interface consumed from the provider

| Capability | State at `8e99cb6` | Provider |
| --- | --- | --- |
| `marked_sublattice`, `sublattice_of(...).isotropic_reduction()`, `norm_two_root_types()`, `isomorphisms(...).is_empty()`, `.an_element()`, `underlying_isometry`, `rows_of` | available (spec D-7) | existing |
| `L.O().isotropic_stabilizer_generators(P)` | available (`lattice_morphisms.py:5718`, `isotropic_orbits.py:2121-2131`) | existing; port route of #18 |
| `L.O().split_orbit(m, L.O())` returns `(m,)` | available (`lattice_morphisms.py:5078`, `subgroup is self`) | existing |
| `.an_element_in(L.O())` returns the unrestricted answer | raises (spec D-10) | local unit T015, which delivers [sage-extensions#687](https://github.com/dzackgarza/sage-extensions/issues/687) milestone v1.1 (its T001 to T003) on the provider's `main`; consumed by T008 |

## Milestones and units

Version 1 is the whole of #83; nothing of the request is assigned to a later version. Each unit is one commit. Every node runs in its own process. Each test unit adds, in its commit, the budget of its nodes, derived and not read off a runtime (DEC-12): the theory in a section "K3 Type II per-class checks (#83)" of `references/complexity/boundary-components.md`; the model in `ci/test_budget_models/K.py` (function `estimates()` returning `{node: (seconds, reason)}`, unit costs read from `ci/test_budget_models/unit_costs.json`, as the existing modules do); the node ids appended to `ci/test_budget_models/nodes.txt`; and `ci/test_budgets.json` rebuilt with `python3 ci/build_test_budgets.py`; its `"budgets"` and `"basis"` are never edited by hand, and its `"prices"` entries are written by the unit that measures them and kept by the builder (`ci/build_test_budgets.py:51-56`). "Budget paths" below means exactly: `references/complexity/boundary-components.md`, `ci/test_budget_models/K.py`, `ci/test_budget_models/nodes.txt`, `ci/test_budgets.json`. "Price path" means `references/complexity/triage.md`.

Limit applied by Acceptance (`ci/test_budgets.py:41-43`): a node with an entry under `"prices"` is stopped at 3 x price + 10 s, any other node at its derived budget. A derived budget is the time a correct implementation needs and is no kill limit (`ci/test_budgets.py:27-33`); at `349284f4` every one of the 29 nodes with a non-zero price in the committed table (`"prices"` holds 32 entries; three are recorded as 0.0) passes in 18 to 5160 times its derived budget (analysis 1, finding A1), so a node left without a price is stopped before it finishes. This plan therefore records a price for all 71 nodes that T014 executes: the two frozen K3 nodes (T016) and each of the 69 nodes of DEC-15, priced by the unit that adds it (T001 13, T002 5, T003 4, T004 6, T006 6, T007 33, T012 2). The derived budget of DEC-12 is still written for every node and stays in `"budgets"`.

Price record of a test unit (one rule, used by T001 to T004, T006 to T008 and T012). The unit's acceptance already runs each of its nodes once, alone in its own process, with `just test-node`. The call time of that passed run is the node's price: pytest reports it when the same command is run with `PYTEST_ADDOPTS='--durations=0 --durations-min=0'` in the environment (the `call` line; the recipe and `ci/one_node.py` are unchanged), and a time printed as `0.00s` is recorded as 0.01. The unit writes the price as the node's entry under `"prices"` of `ci/test_budgets.json` after the node id is in `nodes.txt`, rebuilds with `python3 ci/build_test_budgets.py` (the builder keeps the price of a node of `nodes.txt` and writes the file in its own form, so the committed file equals the builder's output), and adds a row of the table of `references/complexity/triage.md` with the port and provider revisions (`triage.md:35`: a price is the least recorded passed call time). No run is added to the unit and no measured time enters `"budgets"`. A node that does not pass gets no price and is answered as its unit states. T008 changes the body of 26 nodes, so it replaces their 26 prices and rows by the call times of the passed runs its acceptance makes.

### Milestone v1.1: Each of the 13 recorded planes is identified with one published type

Deliverable: `tests/specimens/k3_type_ii_planes.json`; the nodes `test_recorded_plane_is_primitive_isotropic` (13), `test_degree_two_quotient_root_type` (4), `test_degree_two_types_are_the_four_published`, `test_degree_four_generalised_type_is_the_published_model` (9), `test_degree_four_types_are_the_nine_published`; an accepted independent review on #83.
Inspect: `just test-node 'tests/test_oracle_k3_type_ii_classes.py::test_degree_four_generalised_type_is_the_published_model[class_0]'` (any class; the three `<-4>` classes show the `[-4]` block of the model); the review comment linked from "Review record" of `references/k3-type-ii-boundaries.md`.
Acceptance: `just _accept-083-types` (the two bijection nodes and `class_0` of each per-class node).

- **Unit 1: T017** (A; Budget: 1h; prerequisites: none). Paths: `ci/test_budget_models/B.py`, `ci/test_budgets.json`. Makes the budget builder run at the starting revision. At `349284f4`, `python3 ci/build_test_budgets.py` raises `KeyError: 'inconsistent_with_table'` at `ci/test_budget_models/B.py:721`, which iterates `ci["consistent_with_table"] + ci["inconsistent_with_table"]`, while `tests/fixtures/enriques_classical_indices.json` (read only, not edited) holds the single key `consistent_with_table`. The unit changes line 721 to iterate `ci["consistent_with_table"]` only, changes no other line of `B.py`, and rebuilds `ci/test_budgets.json` with `python3 ci/build_test_budgets.py`, never by hand. Needs no Sage. Acceptance: `python3 ci/build_test_budgets.py` exits 0, and `git diff ci/test_budgets.json` shows exactly the change of the budget and of the basis of `tests/acceptance/test_boundaries.sage::test_dawes_buildings_have_the_published_counts[dawes_L2_gamma2]` (budget 0.0968 to 0.0997; basis `counts=2,2,3` to `counts=3,2,4`), with no key added or removed and no entry under `"prices"` changed. Measured at this planning stage on a `git archive` export of `349284f4` (plan review 2, repeated by the plan author): the unrepaired builder raises; with the one-line change it writes 26838 budgets and the diff is exactly that entry.
- **Unit 2: T001** (A; Budget: 4h; prerequisites: T017, whose repaired builder and committed table its rebuild and its "no removed or changed key" use). Paths: `tests/specimens/k3_type_ii_planes.json`, `tests/test_oracle_k3_type_ii_classes.py`, `references/k3-type-ii-boundaries.md`, `ci/build_test_budgets.py`, the budget paths, the price path, `justfile`. Changes `ci/build_test_budgets.py` in three stated pieces and no other: (1) `ORDER` becomes `"ABCDFEGK"`, so `ci/test_budget_models/K.py` is loaded last; (2) `current_functions` gains the key `tests/test_oracle_k3_type_ii_classes.py` with the `def test_...(` names of that file, read by the same regular expression, so the node filter of lines 41-46 admits the module's nodes beside those of `tests/acceptance/test_*.sage`; (3) the comment of lines 33-34 states both sources. No existing entry changes: after the rebuild, `git diff ci/test_budgets.json` shows added keys only. Creates `ci/test_budget_models/K.py` and appends this unit's 13 node ids to `ci/test_budget_models/nodes.txt`. Writes the record as DEC-2 states: one execution of the public call of D-7 per degree, one command per degree, coordinates read as D-7 states, with the provenance object. Each of the two recording commands is started as a background process whose output is written under `.tmp/` and read after the process has ended (no command waits on it, the form of T016 piece 2), so that the author's command limit does not apply to it and the rest of the unit proceeds meanwhile. DEC-3 stays the fallback for a recording command that fails or does not end within the unit: the affected degree is then written as DEC-3 states (`<b_0, w>` with explicit `w`), and the finding is recorded in the provenance. Writes the module docstring (definitions cited by their section of the specification), the loader, and `test_recorded_plane_is_primitive_isotropic` for the 13 parameters of DEC-15 (User Story 1 scenario 1). Adds the recipe `_accept-083-types`, which names the six nodes of the milestone acceptance and runs each of them whose node id is a line of `ci/test_budget_models/nodes.txt`, so that it runs the two plane nodes at this commit and all six after T004, with no later edit of the `justfile`. Acceptance: the 13 nodes pass; the record holds 4 and 9 planes and no label or type; `python3 ci/build_test_budgets.py` succeeds and `ci/test_budgets.json` holds a budget, a basis and a price for each of the 13 nodes, with no removed or changed key; `triage.md` holds their 13 rows.
- **Unit 3: T002** (A; Budget: 3h; prerequisites: T001, whose record and loader it uses). Paths: the module, `references/k3-type-ii-boundaries.md`, the budget paths, the price path. Writes the degree-two assignment (DEC-4), `test_degree_two_quotient_root_type[class_0..class_3]` (User Story 1 scenario 2, DEC-5) and `test_degree_two_types_are_the_four_published` (scenario 3). Acceptance: the five nodes pass and each has its price and its row.
- **Unit 4: T003** (A; Budget: 4h; prerequisites: T001). Paths: as T002. Writes the procedure for `Phi(Q)` and a basis of `S = Span(Phi(Q))` (D-3, D-5 re-established by the author), the nine models from Cartan matrices (D-4), the degree-four assignment, `test_degree_four_types_are_the_nine_published` (User Story 2 scenario 5: labels, and determinants and norm -2 counts computed from the node's own models), and `test_degree_four_generalised_type_is_the_published_model` for the three classes assigned a type with a `<-4>` summand (scenarios 2 to 4, DEC-6). Acceptance: the four nodes pass and each has its price and its row; each exhibited `T` is verified by `|det T| = 1` and `T^t G_S T = G_model`.
- **Unit 5: T004** (A; Budget: 4h; prerequisites: T003, whose procedures and models it uses). Paths: as T002. Extends `test_degree_four_generalised_type_is_the_published_model` to the other six classes. Acceptance: the six nodes pass and each has its price and its row. A class whose `T` is not found within the unit is a finding answered by a change of method (DEC-6: how `T` is found is free), never by dropping the class.
- **Unit 6: T005** (R; Budget: 3h; prerequisites: T002, T004). Paths: `references/k3-type-ii-boundaries.md`. Reviews the nodes of T001 to T004 as User Story 5 scenario 1 states, posts one comment on #83 with the per-node items it lists, and adds the "Review record" line (URL, reviewed commit, decision per node). Acceptance: the comment exists with a decision for every node; the line links it. A rejected assertion returns to A as a unit inserted before the first unfinished unit (runbook, *Publication of a unit*).

### Milestone v1.2: Transport, negative decision, stabilizer membership and whole-group splitting on every class

Deliverable: `test_transporter_to_eichler_image`, `test_planes_of_different_types_are_not_isomorphic`, `test_stabilizer_generators_preserve_the_plane`, 13 parameters each, including the whole-group assertions; the provider repair of #687 on the provider's `main` with its review; an accepted independent review on #83 and the limit of DEC-11 on #78.
Inspect: `just test-node 'tests/test_oracle_k3_type_ii_classes.py::test_transporter_to_eichler_image[degree_4-class_0]'`, likewise the other two nodes; the review comment linked from "Review record".
Acceptance: `just _accept-083-transport` (the three nodes on `degree_2-class_0` and `degree_4-class_0`).

- **Unit 7: T006** (A; Budget: 4h; prerequisites: T002 and T004, whose per-class type nodes the negative node cites and whose assignment it reads). Paths: the module, `references/k3-type-ii-boundaries.md`, the budget paths, the price path, `justfile`. Writes the Eichler transvection of D-8 with its integer verification and the pair selection of DEC-8, and the three nodes for `degree_2-class_0` and `degree_4-class_0`: User Story 3 scenario 1; scenario 3 with `.is_empty()` and the assertion that the two assigned types differ; scenario 4 (membership, docstring states DEC-11) and scenario 5. Adds `_accept-083-transport`. Acceptance: the six nodes pass and each has its price and its row. A node that does not finish within its budget is answered as DEC-7 states (another Eichler pair of DEC-8, or a change of method on the same plane).
- **Unit 8: T007** (A; Budget: 4h; prerequisites: T006). Paths: the module, the budget paths, the price path. Extends the three nodes to the remaining 11 classes. Acceptance: the 33 nodes pass, each in its own process, and each has its price and its row; an overrun is answered as in T006.
- **Unit 9: T015, "Deliver https://github.com/dzackgarza/sage-extensions/issues/687 milestone v1.1"** (provider delivery operator; Budget: 4h; prerequisites: none). Paths: `references/k3-type-ii-boundaries.md` (one line under "Review record", which the unit creates as the last section if no unit has yet created it: the URL of the review comment of #687 T003 and the repair's commit on the provider's `main`). Implementation in another repository of the owner (runbook, *Native Git checkpoints*): the unit links directly to milestone v1.1 of sage-extensions#687, which this planning stage specified in full (contract, acceptance check, T001 1h, T002 2h, T003 1h), and dispatches it in `dzackgarza/sage-extensions` under that repository's own rules and workflow, on that repository's `main`, with no pull request. It writes nothing of the contract and decides nothing. Acceptance, on the milestone's delivered result: on the provider's `main`, the node of #687 T001 on `U + <-2>` passes and the two existing locators `tests/lattices/test_congruence_subgroups.sage:41-42` and `tests/lattices/test_congruence_vector_stabilizers.sage:91` pass unchanged; the review comment of #687 T003 exists on #687; the comment on sage-extensions#58 exists and states the input contract, the failed consumer (#83), the provider revision `8e99cb6a672787d1c53a577f8567da3ebc5a0720` and the repair's commit; that commit is linked in a comment on #83; the "Review record" line of `references/k3-type-ii-boundaries.md` holds both links. Ready at once: it has no prerequisite here, and #687 T001 has none in the provider.
- **Unit 10: T008** (A; Budget: 3h; prerequisites: T007, T015). Paths: the module, the budget paths, the price path. Adds User Story 3 scenario 2 to the transporter node and the clause `.an_element_in(L.O()) is None` of scenario 3 to the negative node, for all 13 parameters. Each of the 26 changed nodes gains one rank-21 call `.an_element_in(L.O())`, so the unit re-derives their 26 entries in the same commit: the theory section gains the term of that call (by the contract of #687 it is the unrestricted witness or emptiness decision, with no coset construction, so its count is that of the `.an_element()` or `.is_empty()` call already priced for the node), `K.py` adds it to the 26 nodes, and `ci/test_budgets.json` is rebuilt. The 26 prices and their rows of `triage.md` are replaced by the call times of the passed runs of this unit's acceptance (price record above), since the prices of T006 and T007 are those of the nodes before the added call. Acceptance: the 26 nodes pass at the provider `main` commit that contains #687 T002; `git diff ci/test_budgets.json` changes exactly these 26 budgets, their bases and their prices; the 26 rows of `triage.md` name that provider commit.
  - What T008 uses from T015: the repair of #687 on the provider's `main`, under the accepted contract "`an_element_in(L.O())` returns the witness of `an_element()` when the homset is non-empty and `None` when it is empty".
  - What T008 uses from T007: the 26 nodes on all 13 parameters, their budget entries and the price entries and rows that it replaces.
- **Unit 11: T009** (R; Budget: 3h; prerequisites: T008). Paths: `references/k3-type-ii-boundaries.md`. Reviews as User Story 5 scenario 2 states, posts the comment on #83 (with the limit of DEC-11), posts the comment on #78 naming the K3 plane stabilizer families as membership-checked only, and adds the "Review record" line. Acceptance: both comments exist; the line links them.

### Milestone v1.3: The fixture correction and the reference documents rest on inspectable records

Deliverable: the amendment comment on #33, the review comment and the checked line on #95, and the two reference documents with no acceptance statement resting on `.scratch`, `.ultramath` or the private file of run `2780cc4a`.
Inspect: open "Review record" of `references/k3-type-ii-boundaries.md` and follow each URL; `grep -n '\.scratch\|\.ultramath\|2780cc4a' references/k3-type-ii-boundaries.md references/k3-degree-two-label-normalization.md` shows only lines marked as the earlier run's unreviewed diagnostic.
Acceptance: `just _accept-083-records` (the two degree bijection nodes; the documents are read, not executed).

- **Unit 12: T010** (R; Budget: 2h; prerequisites: none). Paths: `references/k3-type-ii-boundaries.md`, `justfile`. Does User Story 5 scenario 3: compares the three strings with ksba.tex:263 and the label contract of D-4; compares the fixture structurally at the commits before and after the correction of 2026-12-19 (`git show <commit>:tests/fixtures/k3_modular_strata.json`, read only); posts the three records of DEC-10 (comment on #33, comment on #95, checked line in the body of #95) and adds the "Review record" line. Adds the recipe `_accept-083-records`, written by the same rule (it runs each of the two bijection nodes whose id is a line of `ci/test_budget_models/nodes.txt`; this unit has no prerequisite). Acceptance: the three records exist and are linked.
- **Unit 13: T011** (A; Budget: 2h; prerequisites: T005, T009, T010, whose node locators and comment URLs it cites). Paths: `references/k3-type-ii-boundaries.md`, `references/k3-degree-two-label-normalization.md`. Corrects both documents as DEC-13 states, keeping "Proved dispatch domain" and "Separation and exhaustiveness". Acceptance: the `grep` of *Inspect* above.

### Milestone v1.4: Everything passes at one published pair, and the record matches a fresh classification (long tail)

Deliverable: section "Published-pair execution" of `references/k3-type-ii-boundaries.md` and its link on #83.
Inspect: open the section, follow the run URL; rerun any listed node with `just test-node` in `ghcr.io/dzackgarza/sage:develop` at the recorded revisions.
Acceptance: `just _accept-083-parity`, which a push can run in seconds and which executes no Sage: it runs `python3 ci/build_test_budgets.py` and fails on a resulting difference of `ci/test_budgets.json`; it lists `python3 ci/plan_acceptance.py nodes tier2 <job>` over every job of `python3 ci/plan_acceptance.py matrix tier2` and fails unless the listing holds the two frozen K3 nodes and the 69 nodes of DEC-15; and it fails unless `"prices"` of `ci/test_budgets.json` holds each of these 71 nodes (the two frozen K3 nodes and the 69 nodes of DEC-15). The execution of the frozen nodes and of every new node is T014's and is no part of a push.

- **Unit 14: T016** (A; Budget: 4h; prerequisites: T017, whose repaired builder its rebuild uses and whose committed table makes "no other key changes" hold). Paths: `references/complexity/boundary-components.md`, `ci/test_budget_models/B.py`, `ci/test_budgets.json`, `references/complexity/triage.md`. Corrects the budget of the two frozen nodes `tests/acceptance/test_boundaries.sage::test_degree_two_k3_type_ii_components_and_root_types` and `::test_degree_four_k3_has_nine_type_ii_components`, which no unit edits (FR-001), for the route that the public call takes since `bfd50cc3` and `4f158005` (`repair.md`). Two pieces, both done, in this order:
  1. Derived budget (DEC-12). Rewrites the section "K3 lattices of degree 2 and 4" of `references/complexity/boundary-components.md`, which prices `h^2` rank-17 isometry tests of the route before the dispatch, as the count of the dispatched route read from the source: one call `L.O().isotropic_orbit_representatives(1)` in rank 21; the chamber construction `_chamber_planes_through_line` in the rank-18 complement `II_{1,17}`, counted to its stop at the Siegel mass of the genus of `<-2k> + 2E8(-1)`; per returned plane one reduction to the rank-17 quotient and, in degree two, one root-type computation. Rewrites `ci/test_budget_models/B.py:684-694` from that section with unit costs of `ci/test_budget_models/unit_costs.json` and no measured duration, and rebuilds `ci/test_budgets.json`.
  2. Price rows (the pricing route of this plan for these nodes). Runs each of the two frozen nodes once, alone in its own process, as a background process whose pytest report is written under `.tmp/` and read after the process has ended (no command waits on it): the node is run alone with the `.sage` collection plugin `qc_sage_session` as the environment supplies it (the local single-node runner, or in the CI image after `just ci-provision-sage`), since plain `just test-node` does not collect `.sage` nodes. The recipe `just ci-provision-sage` is for the CI image only and is not run on a development host. Writes for each node the call time of its passed run as its entry under `"prices"` of `ci/test_budgets.json` (the builder keeps recorded prices, `ci/build_test_budgets.py:51-56`) and as a row of the table of `references/complexity/triage.md` with the port and provider revisions (`triage.md:35`: a price is the least recorded passed call time). Acceptance then stops each node at 3 x price + 10 s (`ci/test_budgets.py:41-43`), whatever the derived value of piece 1 is; the derived value stays in `"budgets"` as DEC-12 requires and is no limit for these two nodes. Expected magnitude, from the specification's *Measurements* and not a requirement: about 500 s per node.
  Acceptance: both nodes have a passed single-node run recorded in `triage.md`; `"prices"` holds both; `"budgets"` and `"basis"` of both name the chamber route; no other key of `ci/test_budgets.json` changes. A node that does not pass is a defect of the operation at its owner (FR-015) and returns as a unit inserted before T016; no price is written for it.
- **Unit 15: T012** (A; Budget: 4h; prerequisites: T002, T004, T007, T016). Paths: the module, the budget paths, `references/complexity/triage.md`, `ci/acceptance_tier2.txt`, `justfile`. Writes `test_fresh_classification_matches_the_record[degree_2]` and `[degree_4]` (User Story 6 scenario 1; each makes the public call once), with their derived entries in `K.py` (the chamber-route count of T016's section, once per node, plus the per-plane comparison with the record) and their node ids in `nodes.txt`. Runs each of the two nodes once with `just test-node`, as a background process whose report is written under `.tmp/` and read after it has ended, and records the call time of each passed run as its price (price record above; entry under `"prices"`, row of `triage.md`). Appends every node of DEC-15 (69 nodes) to `ci/acceptance_tier2.txt` after its last line, and corrects the tier-2 row of `references/complexity/triage.md` and the sentence after the table that counts its priced and unpriced nodes (node count; content "the published-result reproductions that the #64 table requires, and the per-class K3 Type II checks of #83"). Adds `_accept-083-parity`. Acceptance: `just _accept-083-parity` passes; both new nodes have a recorded passed run. A node that does not pass is answered as FR-015 states and returns as a unit inserted before T012; its execution is not moved to T014.
  - What T012 uses: from T002 and T004 the record's loader, the type procedures of both degrees and the assignment (the per-plane alternative "of the class's type"); from T007 the 39 transport, negative and stabilizer nodes on all 13 parameters with their budget entries, which the tier-2 listing asserts (`ci/plan_acceptance.py:74-75`); from T016 the chamber-route section and model that its two entries apply. It uses nothing that T008 adds: T008 changes assertions inside nodes whose ids and entries exist after T007.
- **Unit 16: T013** (R; Budget: 1h; prerequisites: T012). Paths: `references/k3-type-ii-boundaries.md`. Reviews the two nodes of T012 (the bijection and the per-plane alternative "equal as sublattice, or of the class's type"), posts the comment on #83 and adds the "Review record" line. Acceptance: the comment exists; the line links it.
- **Unit 17: T014** (parity operator; Budget: 4h; prerequisites: T005, T009, T010, T011, T013, T016). Paths: `references/k3-type-ii-boundaries.md`. At the published `main` commit that contains T001 to T013, T015's linked repair on the provider's `main`, and T016, and therefore a price for each of the 71 nodes it executes, dispatches one run of the Acceptance workflow with corpus `tier2` (`.github/workflows/acceptance.yml`, input `corpus`), which provisions the provider's published `main` (`just ci-provision-sage`; commit in `research_commit` of the results). Writes "Published-pair execution" as User Story 6 scenario 3 states, from the run's results, and posts the comment on #83 that links it. A node that did not finish is recorded as unfinished, with no claim; the story is then not complete and the unfinished node returns to its owner as a unit (FR-015: a failure on a returned plane is a defect of the operation at its owner). Acceptance: the section names the run URL, both commits, the image and Sage version, the fixture SHA-256 and each node's outcome.

Budgets: v1.1 19h (T017 1, T001 4, T002 3, T003 4, T004 4, T005 3); v1.2 18h (T006 4, T007 4, T015 4, T008 3, T009 3); v1.3 4h (T010 2, T011 2); v1.4 13h (T016 4, T012 4, T013 1, T014 4). The provider milestone #687 v1.1 is 4h (T001 1h, T002 2h, T003 1h) and is the 4h of T015, not an addition. Seventeen units; every unit is at most 4h and every milestone at most 48h.

## Execution order evidence

Order authority: the `prerequisites` of the task list; within the feature the first ready unit, as `speckit-flow bind` selects.

| Unit | Capability it needs | Provided by (existing at port `349284f4` / provider `8e99cb6`, or unit) |
| --- | --- | --- |
| T017 | `python3`; `ci/build_test_budgets.py`, the model modules of `ORDER`, `ci/test_budget_models/unit_costs.json`, `nodes.txt`; the fixture `tests/fixtures/enriques_classical_indices.json` with its one key (read only) | existing at `349284f4`; no Sage. The builder that runs is what the unit itself produces: line 721 of `B.py` is its one change |
| T001 | public call `isotropic_classes(L, 2)` on `Lambda_2`, `Lambda_4`; Gram matrices of D-1; `just test-node`; a builder that runs and reproduces the committed table, and that writes entries for the module's nodes | T017 (the builder runs; the committed table equals its output); landed dispatch (`repair.md`, `bfd50cc3`, `4f158005`); `tests/acceptance/consumer.py:213-215`; justfile:34; the builder at `349284f4` does not admit the module (`ci/build_test_budgets.py:15`, `:35-45`), so T001 itself changes it in the same commit (three stated pieces); fallback DEC-3 needs Sage only |
| T002 | record, loader; `marked_sublattice`, `isotropic_reduction`, `norm_two_root_types`; fixture list | T001; provider (D-7); `tests/fixtures/k3_modular_strata.json` (read only) |
| T003 | record, loader; `isotropic_reduction`; short vectors of a definite form; Cartan matrices | T001; provider; Sage |
| T004 | procedures, models, assignment | T003 |
| T005 | the nodes; main.tex:270-296, ksba.tex:252-264; write access to #83 | T001 to T004; pinned sources under `references/vendor`; `gh` |
| T006 | assignment and per-class type nodes of both degrees; `isomorphisms(...).is_empty()`, `.an_element()`, `underlying_isometry`, `rows_of`; `isotropic_stabilizer_generators`; `split_orbit(m, L.O())` | T002, T004; provider (interface table) |
| T007 | the three nodes and the Eichler procedure | T006 |
| T015 | milestone v1.1 of sage-extensions#687, specified in full; the provider's workflow and `main` | #687 (open, sub-issue of sage-extensions#58, T001 ready at once); provider `8e99cb6` |
| T008 | `.an_element_in(L.O())` without the assertion (first use of the capability unavailable at `8e99cb6`, `cat.py:1484-1503`); the 26 nodes, their entries and their prices; the builder admitting the module and keeping prices (`build_test_budgets.py:51-56`) | T015; T007; T001 (through T007) |
| T009 | the nodes with the whole-group assertions; write access to #83, #78 | T008; `gh` |
| T010 | fixture history; ksba.tex:263; write access to #33, #95 | `git` history of `tests/fixtures/k3_modular_strata.json`; pinned source; `gh` |
| T011 | node locators and review URLs | T005, T009, T010 |
| T016 | the dispatched route on `main`; `B.py:684-694`; a builder that runs, reproduces the committed table and keeps prices (`build_test_budgets.py:51-56`); `.sage` collection plugin; `triage.md` table | landed dispatch; existing; T017 (the builder runs; the committed table equals its output); the plugin `qc_sage_session` as the environment supplies it (the local single-node runner, or the CI image after `just ci-provision-sage`); existing. Both nodes are in `nodes.txt:10-11` and pass the builder's filter at `349284f4`, so nothing of T001 is used |
| T012 | record, loader, type procedures and assignment of both degrees; the 39 nodes of v1.2 with entries; chamber-route budget section and model; `ci/plan_acceptance.py` reading `ci/acceptance_tier2.txt` and asserting a budget for every tier-2 node (plan_acceptance.py:69-75) | T002, T004; T007; T016; existing |
| T013 | the two nodes | T012 |
| T014 | reviewed nodes on published `main`; provider `main` with #687 T002; Acceptance workflow, `tier2`; an entry for every node (`ci/pytest_batches.py:44`) and a limit above the runtime of each of the 71 nodes (the two frozen K3 nodes and the 69 nodes of DEC-15) | T001 to T013; T015 (through T008); `.github/workflows/acceptance.yml`; the entries of each test unit; a price for each of the 71 nodes, limit 3 x price + 10 s (`ci/test_budgets.py:41-43`): T016 (2 frozen nodes), T001 (13), T002 (5), T003 (4), T004 (6), T006 (6), T007 (33), T012 (2); T008 replaces the prices of the 26 transporter and negative nodes (4 of T006, 22 of T007). Every pricing unit is a prerequisite of T014 directly or through T005, T009, T013; `_accept-083-parity` asserts the 71 prices |

T017, T010 and T015 are ready at once; T001 and T016 are ready when T017 is done. The cross-repository work is the local unit T015, which links to milestone v1.1 of #687 and is accepted on its delivered result; no unit has a qualified reference into another repository. No unit outside v1.4 depends on a unit of v1.4 (FR-014). Graph: T017 -> {T001, T016}; T001 -> {T002, T003}; T003 -> T004; {T002, T004} -> {T005, T006}; T006 -> T007; {T007, T015} -> T008 -> T009; {T005, T009, T010} -> T011; {T002, T004, T007, T016} -> T012 -> T013; {T005, T009, T010, T011, T013, T016} -> T014. Acyclic. T012 and T013 do not wait for the provider repair.

Shared files: `references/complexity/boundary-components.md`, `references/complexity/triage.md` and `ci/test_budgets.json` are edited by T016 and by the test units; `ci/test_budget_models/B.py` is edited by T017 (line 721 only) and afterwards by T016 (lines 684-694 only); `references/k3-type-ii-boundaries.md` is also edited by T015 (one "Review record" line); T016 touches only the section "K3 lattices of degree 2 and 4", `B.py`, the two frozen nodes' keys and its two price rows, and `ci/test_budgets.json` is always the builder's output, in which the `"prices"` entries are those the units wrote and the builder kept. `justfile` is also edited by the plans of #93 and #80; each recipe of this feature is appended after the last recipe, touching no existing line. No file under `specs/080-enriques-modular-groups/` or `specs/093-classical-polarization-indices/` is edited.

## Requirement coverage

| Requirement | Units |
| --- | --- |
| FR-001 (frozen nodes unchanged) | no unit edits them; T014 runs them |
| FR-002 (record) | T001 |
| FR-003 (primitive isotropic planes) | T001 |
| FR-004 (degree two) | T002 |
| FR-005 (degree four) | T003, T004 |
| FR-006 (transport, negative, stabilizer, splitting) | T006, T007, T008 |
| FR-007 (provider contract) | T015, which delivers sage-extensions#687 T001 to T003 |
| FR-008 (independent author) | roles; T001 |
| FR-009 (reviews; DEC-11 on #83, #78) | T005, T009, T013 |
| FR-010 (fixture correction records) | T010 |
| FR-011 (budgets) | T017 (the builder runs); each test unit, on the builder change of T001; T008 for the 26 nodes it changes |
| FR-012 (reference documents) | T011; "Review record" T005, T009, T010, T013; "Published-pair execution" T014 |
| FR-013 (fresh call, published pair) | T016 (limits under which the frozen nodes can finish), T012, T013, T014 |
| FR-014 (last, no dependants) | order evidence |
| FR-015 (dispatch unchanged) | no path under `src/` |
| SC-001 to SC-006 | T014 (with T016); T002 to T004; T006 to T008; T015; T005, T009, T010; T014 |

## Debt

| ID | Item | Owner |
| --- | --- | --- |
| P1 | The cost of the 39 transport, negative and stabilizer nodes in rank 21 is not measured (design review D4; DEC-7 inferred). | T006 measures `class_0` first; an overrun changes the Eichler pair or the method in T006/T007 |
| P2 | Whether the recording command of DEC-2 ends within the unit is not known for degree four (measured 453 s and 504 s for the two classifications on the investigation's host). | T001: the two commands run as background processes read after they end, so no command limit applies; DEC-3 is the fallback for a command that fails |
| R1-P8 | T014's 4h contains one `tier2` run. `references/complexity/triage.md:29` gives the tier-2 job timeout as 165 minutes before this feature adds 69 priced nodes, four of them at about 500 s (limit about 1510 s each; the prices of the other 65 are not known before their units run); `ci/plan_acceptance.py` packs jobs by cost, so the added cost opens further parallel jobs, but the run's wall time on the runner is not known. | T014: the unit dispatches the run and writes the section from its results in a later session if the run outlasts the first; an overrun of 4h is recorded on #83 with the run URL and changes no assertion |
| R1-obs | `references/complexity/triage.md:26` describes tier 2 as published-result reproductions; this feature adds 69 nodes of another kind. | closed in the plan: T012 corrects that row |

## Corrections after plan review 1

`.specify/workflows/runs/b8f19366/plan-review-1.md` returned repair. Each finding and where it is corrected:

| Finding | Correction |
| --- | --- |
| P1 (holding): Acceptance stops the frozen K3 nodes at 4.42 s and 0.882 s | new unit T016 (derived chamber-route budget and price rows for the two frozen nodes), prerequisite of T012 and T014; T012 prices its two fresh-call nodes the same way. Pricing route named: price rows, limit 3 x price + 10 s; the derived budget is rewritten as DEC-12 requires and is not the limit of these four nodes |
| P2 (holding): the provider repair was no local task and #687 had no parent | new local unit T015 "Deliver https://github.com/dzackgarza/sage-extensions/issues/687 milestone v1.1" in v1.2, prerequisite of T008 in place of the qualified reference; FR-007 and SC-004 assigned to it; #687 attached as sub-issue of sage-extensions#58 (REST, done at this planning stage: `GET repos/dzackgarza/sage-extensions/issues/687/parent` returns #58); #687 T001 budget set to 1h so that the milestone, and T015, is 4h |
| P3 (holding): the builder cannot write entries for the module | T001: `ci/build_test_budgets.py` in Paths with the three stated pieces, `K.py`, `nodes.txt`; "budget paths" defined once and listed in every test unit |
| P4 (holding): T008 changes 26 nodes with no budget path | T008: budget paths, re-derivation of the 26 entries, budget 2h -> 3h; Constitution Check row names T008 |
| P5 (holding): T012's prerequisite T008 supplies nothing used | T012: prerequisites T002, T004, T007, T016, each with what is used |
| P6 (debt) | T010 Paths gain `justfile` |
| P7 (debt) | v1.4 acceptance is `_accept-083-parity`, a listing and builder check that a push can run; the frozen nodes execute in T016 (once, for their price) and T014 |
| P8 (debt) | Debt row R1-P8, owner T014 |

Nothing of the specification, its nodes, its assertions or the four milestones changed.

## Corrections after plan review 2

`.specify/workflows/runs/b8f19366/plan-review-2.md` returned repair. Each finding and where it is corrected:

| Finding | Correction |
| --- | --- |
| Q1 (holding): the builder raises at `ci/test_budget_models/B.py:721` at `349284f4`, so T001's acceptance cannot pass, and its repair changes one existing entry | new unit T017, first in v1.1 (1h; Paths `ci/test_budget_models/B.py`, `ci/test_budgets.json`), prerequisite of T001 and T016; execution-order rows T017, T001, T016, the ready-at-once sentence and the graph; Constitution Check budgets row; v1.1 sum 19h; FR-011 row. The acceptances of T001, T016, T008 and `_accept-083-parity` are unchanged and now hold as written |
| Q2 (debt): T015 had no path | T015 Paths: `references/k3-type-ii-boundaries.md`, one "Review record" line with the #687 review URL and the repair's commit; its acceptance names that line |

The positions "Unit n" of the list moved by one; no task identifier changed. Nothing of the specification, its nodes, its assertions or the four milestones changed, and no other unit's content changed beyond the two prerequisite edges.

## Correction after plan review 3

`.specify/workflows/runs/b8f19366/plan-review-3.md` returned approve with one debt finding.

| Finding | Correction |
| --- | --- |
| R3-1 (debt): T016 piece 2 prescribed the CI-only recipe `just ci-provision-sage` and a literal command that does not suit a development host | T016 piece 2 and the T016 row of *Execution order evidence*: the node is run alone with the `.sage` collection plugin `qc_sage_session` as the environment supplies it. The acceptance (a recorded passed single-node run) is unchanged; T012 refers to piece 2 only for the price record |

## Complexity Tracking

Empty.

## Corrections after analysis 1

`.specify/workflows/runs/b8f19366/analysis-1.md` returned one holding finding and four debt findings. The specification is unchanged: the correction taken for A1 is the first the report states, which contradicts no rule (DEC-12 requires the derived budget, which every node keeps in `"budgets"`; a price is the repository's separate record of a measured passing time, `references/complexity/triage.md:35`, and is the kill limit by `ci/test_budgets.py:41-43`). The alternative of the report, removing the 69 nodes from the Acceptance run, would change User Story 6 scenario 2 and was not taken.

| Finding | Correction |
| --- | --- |
| A1 (holding): 67 of the 69 new nodes had no price, so Acceptance would stop each at its derived budget and T014 could not pass | the paragraph "Limit applied by Acceptance" and the price record rule after it; price path in the Paths of T001 to T004 and T006 to T008; acceptances of those units; T008 replaces the 26 prices and rows it invalidates; `_accept-083-parity` asserts 71 prices; T014 and its *Execution order evidence* row name all 71 nodes; Constitution Check budgets row; Debt R1-P8 wording. No unit, prerequisite, budget or run is added: each price is read from the single-node run that the unit's acceptance already makes |
| C1 (debt): T001 ran the two rank-21 classifications as commands under the author's command limit | T001: both recording commands run as background processes read after they end; DEC-3 stays the fallback for a command that fails; Debt P2 reworded |
| C2 (debt): memory of a ten-node Acceptance batch is not measured | row C2 of `debt.md`, owner T014 |
| C3 (debt): `ci/test_budget_models/unit_costs.json` and `unit_costs.py` are in no unit's Paths | row C3 of `debt.md`, owner the first test unit that needs a primitive |
| C4 (debt): the header read as if `ci/test_budgets.json` were never edited by hand, while units write `"prices"` | header of *Milestones and units* and *Shared files*: `"prices"` entries are written by the measuring unit and kept by the builder |
