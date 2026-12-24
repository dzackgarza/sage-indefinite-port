# Specification Quality Checklist: Classical polarization indices in degrees 2, 6 and 10

**Purpose**: Validate specification completeness and quality before proceeding to planning
**Created**: 2026-12-24
**Feature**: [spec.md](../spec.md)

## Content Quality

- [x] No implementation details (languages, frameworks, APIs)
- [x] Focused on user value and business needs
- [x] Written for non-technical stakeholders
- [x] All mandatory sections completed

## Requirement Completeness

- [x] No [NEEDS CLARIFICATION] markers remain
- [x] Requirements are testable and unambiguous
- [x] Success criteria are measurable
- [x] Success criteria are technology-agnostic (no implementation details)
- [x] All acceptance scenarios are defined
- [x] Edge cases are identified
- [x] Scope is clearly bounded
- [x] Dependencies and assumptions identified

## Feature Readiness

- [x] All functional requirements have clear acceptance criteria
- [x] User scenarios cover primary flows
- [x] Feature meets measurable outcomes defined in Success Criteria
- [x] No implementation details leak into specification

## Notes

- "No implementation details": the product is a mathematical library whose user-facing surface is its public Sage calls and its test nodes. The specification names the existing public call (D-5), the interface that #80 T004 and T005 supply (D-10) and the node names that the accepted product design gives the user. It prescribes no algorithm, data structure or finite-group engine for the checks beyond the assertions. The stakeholder is the owner, a mathematician; the text is written in the mathematics of the pinned source.
- Mandatory sections of the template: User Scenarios & Testing, Requirements, Success Criteria, Assumptions are present. The sections before them (purpose and design rationale, definitions and sources, decisions) and the clarification-taxonomy table are required by the `specify` gate of the workflow.
- The four debt findings of the product design review are closed by DEC-1 (D1), DEC-2 (D2), DEC-3 (D3) and DEC-9 (D4, completed in the plan).
- Validation pass 1 (2026-12-24): all items pass. Corrections made during the pass: source locators of D-2 to D-4 checked against the pinned file; the two standard lattices (`N_std` of D-9, `N_B` of DEC-4) given distinct names.
- Specification review 1 (run 55f927c3, `spec-review-1.md` in the run directory): aligned, no holding finding, debt S1 to S8. Closed in the specification: S1 (DEC-1, FR-006: the "Review record" is not a cited section), S2 (DEC-3 and User Story 2 scenario 1: `gamma_pub` is asserted to be the graph of the K3 lattice on all 1024 classes), S4 (DEC-9: default one node per case; a split only after an observed overrun), S5 (User Story 3 scenario 3 and FR-004: the node's proposition is the invariant), S6 ("ten"), S7 (locators for the Weyl group orders and the orthogonal group order), S8 (coverage table: scope of the budget table). S3: D-10 narrowed to elements of `K(N_pub)`; the callable at its #80 owner is row S3 of `debt.md`, closed by the plan.
- Checklist review (gate `review-requirements/checklist` of run 55f927c3, 2026-12-24), against `spec.md` as it stands after the plan stage and its two reviews. Each item was checked again on the text: no `[NEEDS CLARIFICATION]` marker (search: none); FR-001 to FR-010 each name the user story, decision or definition that states their acceptance; SC-001 to SC-005 are stated as what the owner runs or opens and its result; the eight edge cases each name the assertion or the owner that covers them; *Out of scope, with owner* and *Assumptions* bound the scope. Deficiencies found and corrected at their source during this review: D-10 named #80 T005's acceptance node by its earlier `.sage` path, and *Out of scope, with owner* gave #80 T007 as owner of the 87-case delivery; the repair of #80's task list by run c5a29b1b made that node `tests/test_enriques_gamma_h_composition.py` and carried T007 to #95, and both places of `spec.md` now say so (`plan.md`, *Changes of the specification after its review*). No requirement, scenario or assertion changed. No further review artifact is required by the gate: this file is the requirements checklist of the feature.
