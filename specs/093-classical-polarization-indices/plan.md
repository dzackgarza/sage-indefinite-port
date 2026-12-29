# Implementation Plan: Classical polarization indices in degrees 2, 6 and 10

**Branch**: `wt/plan-93` | **Date**: 2026-12-24 | **Spec**: [spec.md](spec.md)

**Input**: `specs/093-classical-polarization-indices/spec.md`, reviewed `aligned` (run 55f927c3, `spec-review-1.md`), for [#93](https://github.com/dzackgarza/sage-indefinite-port/issues/93). Starting revision: port `349284f4`, provider `dzackgarza/sage-extensions` `8e99cb6`.

## Sources and execution

[Issue 93](https://github.com/dzackgarza/sage-indefinite-port/issues/93), [the audit](https://github.com/dzackgarza/sage-indefinite-port/issues/93#issuecomment-7279785243), [the follow-up](https://github.com/dzackgarza/sage-indefinite-port/issues/93#issuecomment-7618772615) and [the specification](spec.md) define version 1. Run `55f927c3` records specification alignment and approval at plan review 2. Use [the structured plan](plan.json) for the exact obligations, paths and prerequisites of every unit, including the two corrections before review. All work stays outside `src/`, `tests/acceptance/` and `tests/fixtures/`.

## Summary

The caller's public call is unchanged and the three frozen nodes pass locally (`degree_6` and `degree_10` measured at the starting revision `349284f4`, `degree_2` at its parent `66dc884a`; T005 and T007 establish all three again). #93 still lacks: an index derivation that does not run the port (User Story 1), a certificate that the returned generators generate the infinite group `Gamma_h^+` (User Story 2), the proof that the certificate rejects the audit's finite group (User Story 3), independent reviews of those checks (User Story 4), and one recorded execution at a released pair (User Story 5). This feature adds test modules, one reference document and one delivery record. It adds no production code: the production operation is the public route of #80 (T004 kernel family, T005 composition), whose two read operations for the kernel transport and kernel words are stated at #80 in `specs/080-enriques-modular-groups/contracts/public-family-words.md`.

## Technical Context

**Language/Version**: Python 3 in Sage 10.10 (`sage` on the host; `ghcr.io/dzackgarza/sage:develop` for the released-pair unit).

**Primary Dependencies**: Sage (integer matrices, GAP through `libgap` for finite groups); provider `sage-extensions` (the public objects of spec D-5) in the certificate module only; port module `sage_indefinite_port.indefinite.stable_congruence` (T004 and T005 entry points) in the certificate module only.

**Storage**: none.

**Testing**: one node per process. A `.py` node: `just test-node 'tests/<file>::<node>'` (`ci.one_node`). A frozen `.sage` node of `tests/acceptance/`: `PYTHONPATH="$PWD/.tmp/ci/ai-review-ci/tool-artifacts/pytest_plugins" PYTEST_ADDOPTS='-p qc_sage_session' just test-node '<node>'`. `ci/one_node.py` has no collector for `.sage` files and the repository has no `conftest.py`; plain `just test-node` on a `.sage` node ends "ERROR: not found", exit 4 (measured at `349284f4`, `plan-review-1.md` P1). The collector is the plugin `qc_sage_session` of `ai-review-ci/tool-artifacts/pytest_plugins`, which `just ci-provision-sage` clones to `.tmp/ci/ai-review-ci` (justfile:82) and which `ci-witness` loads the same way (justfile:103, 106); the recipe `test-node` appends an existing `PYTHONPATH` to its own. With these two variables the recipe collects exactly one node (`--collect-only`, same report).

**Target Platform**: Linux. **Project Type**: mathematical library; this feature is tests and documents.

**Performance Goals / Constraints / Scale**: not stated by the request. Three cases, ranks 10 and 12, 40 kernel witnesses per case.

## Simplification (Frontier Simplify, before_plan hook)

Compared with the simplest design that meets #93 (the checks, their reviews, the record):

- No certificate file, validator, result type, option or stored data (spec DEC-7). The checks are ordinary pytest nodes.
- No budget model and no `ci/test_budgets.json` entry: that table covers `tests/acceptance` only at `349284f4` (spec, coverage table).
- No new CI workflow. The released-pair unit runs the ten nodes itself in a container of the research image.
- No review file under `references/`: a review is one comment on #93 and one line of the reference document (DEC-1).
- Four milestones, because there are four results a person can inspect separately and the first two need nothing of #80. Seven units: three check units, three review units (CONTRIBUTING.md makes a review a precondition of any correctness claim) and the delivery record.

## Changes of the specification after its review

All follow review remarks and change no assertion; the plan reviewer should read them as part of this plan.

| Place | Change | Reason |
| --- | --- | --- |
| D-10, second bullet | names `public_family_kernel_word` and `stable_positive_kernel_transport` and links the #80 contract | finding S3 (the callable was described by role only) |
| DEC-4, default | `psi` is the `P` of `stable_positive_kernel_transport` at the Gram matrix of `N_pub`, verified by the check, in place of the provider's `Isom(...).an_element()` | closing paragraph of `spec-review-1.md`: an arbitrary `psi` gives witnesses whose factorization on the standard lattice is unbounded in the entries; with the port's own transport each of the 39 words is one syllable by the contract and `t` costs its factorization on `N_B` |
| User Story 5, Independent Test | the three frozen `.sage` nodes are rerun with the `qc_sage_session` plugin variables after `just ci-provision-sage`; `.py` nodes keep plain `just test-node` | `plan-review-1.md` P1: plain `just test-node` does not collect `.sage` nodes (exit 4) |
| D-10, second bullet; *Out of scope, with owner* | #80 T005's acceptance node is named `tests/test_enriques_gamma_h_composition.py::test_public_preimage_generation_and_residual_factorization`; the 87-case delivery is owned by #95 | the repair of #80's task list by run c5a29b1b (analysis 1 of that run, findings H1 and H2): T005's node became a `.py` file and T007 of #80 was carried to #95; task IDs T004 and T005 of #80 are unchanged |

Why the certificate is unchanged: `K(N)` depends on the lattice only, so the conjugates of the 39 generators of #80 T004 by any verified isometry `N_B -> N_pub` generate `K(N_pub)`; the check verifies `P` by `P^T G_pub P = standard_gram(B)` and integrality of `P^{-1}`, and verifies every word by exact evaluation.

## Constitution Check

| Rule | Where it is met |
| --- | --- |
| AGENTS.md, *Tests and acceptance*: frozen modules and fixtures are not edited | no unit has a path under `tests/acceptance/` or `tests/fixtures/`; FR-001 |
| CONTRIBUTING.md, *Jurisdiction*: tests are written by an independent test author and reviewed by a distinct reviewer | roles below; T002, T004, T006 |
| CONTRIBUTING.md, item 1: each test cites an inspectable, specific, versioned source | T001, T003, T005 write the cited sections of `references/classical-polarization-indices.md` with the locators of spec D-1 to D-10 |
| AGENTS.md: no whole module or family as an inner-loop step | every acceptance is single nodes, one process each: `.py` nodes through plain `just test-node`; the three frozen `.sage` nodes through `just test-node` with the `qc_sage_session` plugin variables of *Testing* (T007 only) |
| Small specimens before parity | Derive the three indices from the E10 data in v1.1. Prove the generation criterion on the rank-12 cases in v1.2 and reproduce the indices at one released pair in v1.4. |
| Runbook, *Complete planning* | the interface that User Story 2 consumes is written at #80; no unit plans, specifies or decides |

No violation; the Complexity Tracking table is empty.

## Roles

| Role | Units | Constraint |
| --- | --- | --- |
| Independent test author A | T001, T008, T009, T003, T005 | implements neither #80 T004 nor #80 T005; is not R; appointed for the owner by the coordinating session and not by an author or an implementer (CONTRIBUTING.md item 3) |
| Independent reviewer R | T002, T004, T006 | is not A; implements neither #80 T004 nor #80 T005 (FR-008); appointed for the owner by the coordinating session and not by an author or an implementer (CONTRIBUTING.md item 3) |
| Implementers of #80 | #80 T004, #80 T005 | neither A nor R |
| Parity operator | T007 | writes no test and changes no assertion |

## Project Structure

```text
specs/093-classical-polarization-indices/
├── spec.md, plan.md, debt.md, tasks.md, checklists/requirements.md
specs/080-enriques-modular-groups/
├── contracts/public-family-words.md      # interface consumed from #80 T005 (written by this plan)
└── tasks.md                              # T005 description links the contract
references/
├── classical-polarization-indices.md     # T001, T003, T005 (sections); T002, T004, T006 (Review record lines)
└── classical-polarization-delivery.md    # T007
tests/
├── test_classical_polarization_expected.py     # T001: test_parabolic_stabilizer_image_and_index[degree_2|degree_6|degree_10]
└── test_classical_polarization_certificate.py  # T003: test_certificate_rejects_the_finite_lift_group[degree_10]
                                                # T005: test_public_generators_generate_gamma_h_plus[degree_2|degree_6|degree_10]
justfile                                  # private recipes _accept-093-expected (T001), _accept-093-control (T003),
                                          # _accept-093-certificate (T005), _accept-093-frozen (T007)
```

**Structure Decision**: tests under `tests/` beside the 18 existing `tests/test_*.py` modules; documents under `references/`. No file under `src/`.

## Interface consumed from #80

Stated in full in `specs/080-enriques-modular-groups/contracts/public-family-words.md`; module `sage_indefinite_port.indefinite.stable_congruence`.

| Callable | Provider | Used by |
| --- | --- | --- |
| `standard_gram(blocks)`, `stable_positive_kernel_generators(gram, blocks)`, `stable_positive_kernel_generator_names(blocks)`, `evaluate_signed_word(matrices, word, rank=None)` | #80 T004 (`references/stable-discriminant-kernel-rewriting.md`, "Python entry points", `main` since `1a64945e`) | T005 |
| `stable_positive_kernel_transport(gram) -> (blocks, P)` | #80 T005 (contract) | T005 |
| `public_family_kernel_word(gram, family, matrix_) -> word` | #80 T005 (contract) | T005 |

The generation certificate behind condition (c) is #80 T004's acceptance node `tests/test_enriques_kernel_certificate.py::test_stable_positive_kernel_generation_certificate`; this feature does not repeat it.

## Milestones and units

Task IDs T001 to T009 below are those of this feature; the prerequisites from #80 are T004, T005 and T010.

Version 1 is the whole of #93; nothing of the request is assigned to a later version. Each unit is one commit. Every node is run in its own process.

### Milestone v1.1: The three indices are derived from the E10 Coxeter data without the port

Deliverable: The E10 Coxeter data determines the stabilizer image and index for degrees 2, 6 and 10. The derivations and their source have an accepted independent review.
Inspect: `just test-node 'tests/test_classical_polarization_expected.py::test_parabolic_stabilizer_image_and_index[degree_10]'` (likewise `[degree_2]`, `[degree_6]`); read the reference document and the review comment linked from its "Review record".
Acceptance: `just _accept-093-expected` (the three nodes).

- **Unit 1: T001** (author A; budget 3h; prerequisites: none). Paths: `tests/test_classical_polarization_expected.py`, `references/classical-polarization-indices.md`, `justfile`. Writes the reference document's sections for spec D-1 to D-7 and the table of cases, with every locator of the specification, and an empty last section "Review record"; writes the module with the four acceptance scenarios of User Story 1 for each case; adds the recipe. The module imports nothing from `sage_indefinite_port` or `sage_extensions`. Acceptance: the three nodes pass, each asserting scenarios 1 to 4 of User Story 1.
- **Unit 8: T008** (author A, 1h, after T001). Check the Coxeter types with Sage’s Cartan-type recognition and correct the reference record. Retain all three cases and the review requirements of contribution audit 1.
- **Unit 9: T009** (author A, 1h, after T008). Apply the source corrections requested in [the first independent review](https://github.com/dzackgarza/sage-indefinite-port/issues/93#issuecomment-8037350246). Preserve the inputs, assertions and expected values. T002 reviews that corrected revision.
- **Unit 2: T002** (reviewer R, 2h, after T001 and T009). Paths: `references/classical-polarization-indices.md`. Reviews the three nodes as User Story 4, scenarios 1 and 3, state, posts one comment on #93 with the content User Story 4 lists, and adds the "Review record" line (URL, reviewed commit, decision per node). Acceptance: the comment exists with an accepting decision for each of the three nodes and the reproduced orders and indices; the line links it. A rejected assertion returns to A as a unit inserted before the first unfinished unit (runbook, *Publication of a unit*).

### Milestone v1.2: Certify the public generators and reject the finite lift group

Deliverable: For degrees 2, 6 and 10 the public generators satisfy the independently reviewed generation certificate. The finite lift group fails it in degree 10.
Inspect: Run the finite-lift control and the three public-generator nodes. Compare the certificate with the proof in `references/classical-polarization-indices.md` and the independent review of each node.
Acceptance: `just _accept-093-control && just _accept-093-certificate`

- **Unit 3: T003** (author A; budget 3h; prerequisites: T001, whose reflections `s_j` and reference document it extends). Paths: `tests/test_classical_polarization_certificate.py`, `references/classical-polarization-indices.md`, `justfile`. Adds the sections for D-8 (lemma and proof) and D-9 after the existing sections and before "Review record", changing no existing section; writes the node with the three scenarios of User Story 3 and, in the same module, the procedures for conditions (a) and (b) that T005 reuses (integrality with integral inverse, Gram preservation, real spinor norm in the convention of D-3, action on the discriminant group, subgroup equality by mutual containment). Acceptance: the node passes.
- **Unit 4: T004** (reviewer R; budget 2h; prerequisites: T003). Paths: `references/classical-polarization-indices.md`. Reviews the negative node, D-8 and D-9 (the lemma, its use of the surjectivity of `pi_N` on `O^+(N)`, the verification of `t`, the invariant), posts one comment on #93 and adds the "Review record" line. Acceptance: as T002, with an accepting decision for this node.

- **Unit 5: T005** (author A; budget 4h; prerequisites: T003; `dzackgarza/sage-indefinite-port#80:T004`; `dzackgarza/sage-indefinite-port#80:T005` and `dzackgarza/sage-indefinite-port#80:T010`). Paths: `tests/test_classical_polarization_certificate.py`, `references/classical-polarization-indices.md`, `justfile`. Adds the sections for DEC-3 (identification and the K3-graph assertion) and DEC-4 (witness transport) before "Review record"; writes the three nodes with scenarios 1 to 5 of User Story 2: the public call exactly as D-5; `tau` and `gamma_pub` verified, `gamma_pub` on all 1024 classes including integrality in the K3 lattice; conditions (a) and (b) with the procedures of T003 against `H_h^pub`, a generator with real spinor norm `-1` or without an integral inverse failing (a) with its position in the public family named; for (c), `(blocks, P) = stable_positive_kernel_transport(G_pub)` with `blocks == B` and `P` verified, the 40 witnesses `P w P^{-1}` (`w` the 39 generators of #80 T004 and `t` on `N_B`), a word from `public_family_kernel_word(G_pub, family, witness)` for each, and exact equality of `evaluate_signed_word(family, word)` with the witness. Default partition: one node per case (DEC-9). T005 adds to the module and the reference document only: it changes no line of the node `test_certificate_rejects_the_finite_lift_group[degree_10]`, of the condition procedures of T003, or of the sections T004 reviewed. If it has to change any of these, T006 reviews that node and those sections again and its comment and "Review record" line carry an accepting decision for that node as well. Acceptance: the three nodes pass, and `just _accept-093-control` still passes.
  - What T005 uses from each prerequisite: T003, the condition procedures and the module; #80 T004, the four callables of the table above and the accepted generation certificate; #80 T005, the public family composed from the family of #80 T004 and the two contract callables.
- **Unit 6: T006** (reviewer R; budget 3h; prerequisites: T005). Paths: `references/classical-polarization-indices.md`. Reviews the three nodes as User Story 4 scenario 2 states (the identification of DEC-3 and its sign, that (c) rests on exact words and on #80 T004's accepted certificate), posts one comment on #93 and adds the "Review record" line. Acceptance: as T002, with an accepting decision for each of these three nodes (and for the node of T003 if T005 changed it).

### Milestone v1.4: Reproduce the three polarization indices at one released port and provider pair

Deliverable: A Sage user can reproduce the three indices and the certificate on a single released pair from the ten recorded node results, exact revisions, fixture digest, image and commands.
Inspect: Open `references/classical-polarization-delivery.md`. On the recorded image and revisions repeat one frozen degree and its two independent checks. Verify the negative control and all ten outcomes in the record.
Acceptance: `just _accept-093-delivery`

The proof and counterexample can be used independently of any installation. FR-009 and User Story 5 additionally require the released port to contain those reviewed checks. T007 is a single unit because one experiment supplies all three values and all controls on the same revisions. Record any further DEC-9 nodes with the original ten.

- **Unit 7: T007** (parity operator; budget 4h; prerequisites: T002, T004, T006). Paths: `references/classical-polarization-delivery.md`, `justfile`. At the published `main` commit that contains T001 to T006 (and therefore #80 T004 and T005, prerequisites of T005): as its first step obtains the runtime and starts a container of `ghcr.io/dzackgarza/sage:develop` with the checkout mounted and `SAGE_BIN=/sage/.venv/bin/sage`, runs `just ci-provision-sage` and `just ci-provision-julia` (the repository's acceptance provisioning, which installs the provider's published head and whose commit is read with `git -C .tmp/ci/sage-extensions rev-parse HEAD`), then runs each of the ten nodes in its own process: the seven `.py` nodes with `just test-node '<node>'`, and the three frozen nodes `tests/acceptance/test_boundaries.sage::test_classical_polarization_indices[degree_2]`, `[degree_6]`, `[degree_10]` with `PYTHONPATH="$PWD/.tmp/ci/ai-review-ci/tool-artifacts/pytest_plugins" PYTEST_ADDOPTS='-p qc_sage_session' just test-node '<node>'` (the plugin directory exists after `just ci-provision-sage`; plain `just test-node` does not collect `.sage` nodes). The recipe `_accept-093-frozen` that this unit adds runs exactly these three commands. The unit's commit and the milestone push that runs `_accept-093-frozen` are made in this same provisioned container, where `.tmp/ci/ai-review-ci` and the provisioned Sage exist; a push made from another shell sets `SAGE_BIN` to that container's Sage launcher and runs in the same checkout, so that the recipe finds the plugin directory and the provisioned Sage. Writes the record User Story 5 scenario 2 states: per node the outcome and wall time; once the port revision, provider revision, Sage version, image reference and digest, and the SHA-256 of `tests/fixtures/enriques_classical_indices.json`. A node that does not pass is recorded as it ended, and the unit is then not complete: the failure returns to the owner of the failing node (A for a check, #80 for the public route, `dzackgarza/ai-review-ci` for the `.sage` loader `qc_sage_session`: row A1 of `debt.md`) as a unit inserted before T007. Adds the recipe. Acceptance: the record lists ten passing nodes at one port revision and one provider revision, with no skip, expected failure, changed assertion or changed fixture.

Budgets: v1.1 7h, v1.2 12h, v1.4 4h. Every unit is at most 4h and every milestone at most 48h. The independent reviews remain prerequisites for the combined result.

## Execution order evidence

Order authority: the `prerequisites` of the task list; within the feature the first ready unit, as `speckit-flow bind` selects.

| Unit | Capability it needs | Provided by (existing at `349284f4`, or unit) |
| --- | --- | --- |
| T001 | E10 Gram matrix, simple roots, `walls`, `face_polarization`, published orders and indices | `tests/fixtures/e10_fundamental_domain.json`, `enriques_87_polarizations.json`, `enriques_classical_indices.json`; Sage and GAP on the host; `just test-node` (justfile:34) |
| T008 | the three Coxeter types and the reference calculation | T001, Sage Cartan-type recognition |
| T009 | the corrected calculation and citations | T008, the first independent review on #93 |
| T002 | the nodes and cited sections; the pinned source; the cited texts that are not in the repository (Humphreys, *Reflection groups and Coxeter groups*; the further texts of debt row I2); write access to #93 comments | T001, T009, `references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex`; the web from an environment with network access (a full text of Humphreys was located by one search in analysis 1 of run 8aef95c3; Taylor was not located; a text R cannot open is handled as debt row I2 states); `gh` |
| T003 | the reference document and the reflections of T001; exact integer matrices on `N_std` | T001; Sage |
| T004 | the node and sections of T003 | T003 |
| T005 | condition procedures; public call of D-5; provider `glue()`, `invariant_inclusion()`, `orthogonal_complement_inclusion()`, `lattice`; the callables of #80 T004; the contract callables of #80 T005; public family containing the transported kernel family | T003; frozen consumer `tests/acceptance/test_boundaries.sage` lines 223-255 with its helpers `lattice` and `element` (`tests/acceptance/consumer.py:61, 69`, imported unchanged) and provider `8e99cb6` (`lattice_centralizers.py`, class `IsometryPrimitiveExtension`); #80 T004; #80 T005 with `specs/080-enriques-modular-groups/contracts/public-family-words.md`; #80 T010 (the accepted review of #80 T004's certificate, comment 8032297088 on #80, reviewed revision `b278b6f3`; checked on `main` at `74b5ad81`) |
| T006 | the nodes and sections of T005 | T005 |
| T007 | the reviewed checks on published `main`; the research image; acceptance provisioning | T002, T004, T006; `ghcr.io/dzackgarza/sage:develop` (AGENTS.md); `just ci-provision-sage`, `just ci-provision-julia` (justfile:62, 86); `just test-node` (justfile:34) for the seven `.py` nodes; for the three frozen `.sage` nodes the plugin `qc_sage_session` in `.tmp/ci/ai-review-ci/tool-artifacts/pytest_plugins`, cloned by `ci-provision-sage` (justfile:82) and loaded as `ci-witness` loads it (justfile:103, 106), passed to `just test-node` through `PYTHONPATH` and `PYTEST_ADDOPTS='-p qc_sage_session'`; the image's runtime is the one of the place where T007 runs: the host launcher of the shared math container guide (AGENTS.md, first section; `ai-review-ci` `SAGE-CONTAINER.md`, *Use the image*) on a workstation, or a job container of that image. Obtaining that runtime is the first step of T007 |

The E10 derivation and the finite-lift counterexample are independent of #80. T005 consumes [#80](../080-enriques-modular-groups/tasks.md) T004, T005 and T010 under [the family and word contract](../080-enriques-modular-groups/contracts/public-family-words.md). Check completion at the published revision. T007 uses the accepted reviews T002, T004 and T006. No unit depends on T007.

## Requirement coverage

| Requirement | Units |
| --- | --- |
| FR-001 (frozen nodes unchanged) | no unit edits them; T007 runs them |
| FR-002, SC-002 | T001, T008 |
| FR-003, SC-003 (positive) | T005 |
| FR-004, SC-003 (negative) | T003 |
| FR-005 | T005 exercises the public interface. All edits stay outside `src/`. |
| FR-006, FR-007 | T001, T008, T009, T003, T005 |
| FR-008, SC-004 | T002, T004, T006 |
| FR-009, FR-010, SC-001, SC-005 | T007 |

## Debt

`debt.md`: S3 closed by the #80 contract and the D-10 edit; S-note closed by the DEC-4 default. From `plan-review-1.md`: P1 (holding) corrected in *Testing*, *Constitution Check*, v1.4, T007, the T007 evidence row and User Story 5 of `spec.md`; P2, P3, P4, P7 closed by edits of T007's evidence row, T005, the acceptances of T002, T004, T006, and T005's evidence row; P5 (the #80 contract and T005 sentence were unpublished; ai#203) is closed: both are on `main` at `a5ae633f`, published before #80 T005 was bound; P6 (`specs/080-enriques-modular-groups/tasks.md` T005 to T007 named plain `just test-node` for `.sage` nodes) is closed by the repair of that task list by run c5a29b1b. From `plan-review-2.md`: N1 closed by the sentence of T007 on the place of its commit and push. Open row A1 (owner T007): on local Sage 10.10 the frozen module `tests/acceptance/test_boundaries.sage` compiles under `qc_sage_session` only with a local shim; its behaviour on the research image is not measured. Not planned here, with owners: spec, *Out of scope, with owner*. From `analysis-1.md` (first analysis; no holding finding): E1 closed by the publication `a5ae633f`; E2 closed in the same commit by the clause added to #80 T005's acceptance; N1 ("and across processes") deleted from the contract before publication; I1, I3, U1, U2 closed by edits of `spec.md`, this plan and `tasks.md`; I2 (the sub-letter of Humphreys' Theorem 1.12 cited in D-7) is an open row of `debt.md` with owner T002. From run 4efc527d (the T001 run): F1, F2: see `debt.md`; F1 is closed by the edge `dzackgarza/sage-indefinite-port#80:T010` of T005, F2 is open with owner T11 (#92); the findings E1, U1, U2, I1, I2 of its `analysis-1.md` are closed by edits of `tasks.md` and this plan.

## Complexity Tracking

Empty.
