# Specification Quality Checklist: D-tower boundary component counts for N = 14, 17 and 19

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

- "No implementation details": the product is a mathematical library whose user-facing surface is its public Sage calls and its test nodes. The specification names the existing public call (D-5), the two existing places of the split (prior art; DEC-8) and the node names the user runs. For the conditional branch D2 it states the required result and its ownership, not an algorithm. The stakeholder is the owner, a mathematician; the text is written in the mathematics of the pinned sources.
- Mandatory sections of the template (User Scenarios & Testing, Requirements, Success Criteria, Assumptions) are present. The sections before them and the clarification-taxonomy table are required by the `specify` gate of the workflow.
- Debt of product design review 2 (run b386a59d, `design-review-2.md`): G1 closed by DEC-10; G2 by D-11 and DEC-2; G3 by DEC-5, FR-003, FR-005 and User Story 7, scenarios 2 and 4; G4 by D-11 (the absent file is not relied on); G5 by D-12 and DEC-6 (AGENTS.md:30 and *Source-faithful implementation*, item 2); G6 by DEC-6 (threshold per set `S`).
- Content of this specification that the accepted design left to later roles and that is fixed here as labelled defaults or derivations, for the specification reviewer's attention: the plane invariant `tau` (D-8) and the hand-built planes (D-9), which make "multiplicities with transporter witnesses on the port's output" testable; the moved-copy rule of DEC-3 (after #83 DEC-8); the cut order and the replacement specimens of DEC-2; the comparison of the N = 17, 19 quotients with the published root sublattices (User Story 7, scenario 3; source 4464-4504), which is the "independently comparable" data of #94; file and node names (DEC-13). None changes the caller's interaction.
- Validation pass 1 (2026-12-24): all items pass. Corrected during the pass: locators of D-5 (test lines 161-169, consumer 213-215) and D-12 (163-164) against the files at `349284f4`; D-8 (b) and D-9 completed for the decoration `t`. D-9 and D-8 were derived by hand; no lattice computation was run.
- Specification review 1 (run b386a59d, `spec-review-1.md`, verdict repair): S1 corrected in the design (product-design.md, "Revision after specification review 1") and here in DEC-10, DEC-6 row B, FR-013, FR-014, User Story 7 scenario 5 and "Out of scope" (a run is separate from its start and read units and is bounded only by its runner; R1 360 minutes, then R2; each end files a named task). S2 in DEC-5 and User Story 4 scenarios 3 and 4 (ends a and b). S3 in D-11 (capped record; specimen S4) and DEC-2 (conjugate alternates removed; an exhausted chain files a task). S4 in User Story 4 scenario 1. S5 in DEC-3. These edits were prepared before design review 3 and are confirmed or corrected at the specify stage that follows it.
- Validation pass 2 (2026-12-24): all items pass after the edits above. No computation was run; the split on `2U(2)` (S4) is argued by hand and marked inferred.
- Product design review 3 (run b386a59d, `design-review-3.md`, verdict redesign; third design review, so no fourth: owners in the run's `review-not-converged.md`): H1 corrected in place in the design and here in DEC-10, DEC-12, FR-012, FR-013 (late nodes run with `just test-node`; no budget stops a late run); H2 by withdrawing the traversal runs P1 and P2 (DEC-10, User Story 7 scenario 5, FR-013, FR-014, Key Entities); H3 in DEC-10 (documented limits, host named by the R2 setup task); H4 in DEC-10 end (4)(ii) (cost task under #92).
- Specification review 2 (run b386a59d, `spec-review-2.md`, verdict repair; the design has had its three reviews, so its gate is `not_converged` again with owners in the run's `review-not-converged.md`): T1 corrected in place in the design (section 5, scenario 6) and here in DEC-10 ("Runs", "What bounds a run"), FR-013, User Story 3 and User Story 7 Independent Tests, User Story 7 scenario 5, Key Entities, Assumptions (a `.sage` node runs through `just test-node` only with the ai-review-ci plugin directory on `PYTHONPATH` and `PYTEST_ADDOPTS='-p qc_sage_session'`; "node not collected" is a wrong invocation). T2 in DEC-10 (`faulthandler_timeout` below the runner limit; the limit record is elapsed time, runner and stack; "items completed", "peak memory", "counts so far" deleted) and User Story 7 scenario 5. T3 in DEC-10 ("Rerun at a new pair", end (2)), FR-013 and User Story 7 scenario 1. T4 in Assumptions. T5 in DEC-2 and User Story 1 scenario 1.
- Validation pass 3 (2026-12-24): all items pass after the edits above. Run by the author: the corrected invocation on `N_3` with `faulthandler_timeout=5` (passed, 11.3 s, stack written). No other computation.
- Specification review 3 (run b386a59d, `spec-review-3.md`, verdict repair; the third, so no fourth: owners in the run's `review-not-converged.md`, "Third pass"): U1 corrected in place in DEC-10, end (4) (the cost task is filed for the code that the stack names, in the repository of its frames; the unchanged rerun is kept only for a record with no readable stack); U2 in DEC-13 (the late module's file name is outside the collected patterns); U3 in DEC-2 and User Story 1 scenario 1; U4 in DEC-1 and DEC-10 "Units" (the workflow unit).
- Validation pass 4 (2026-12-24, run 014f640a, checklist stage after plan review 4 approved the plan): all items pass on `spec.md` as it stands (unchanged since specification review 3's corrections). Checked by reading: no `[NEEDS CLARIFICATION]`, `TODO` or `TBD` in the text; the four mandatory sections are present; each of the seven user stories has its scenarios (Stories 3 and 5 as one Given/Then each) and an independent test (Story 6 through the nodes its scenarios name); FR-001 to FR-015 each name the story, decision or record that accepts them; SC-001 to SC-007 are outcomes the owner can observe; Edge Cases, Assumptions and "Out of scope, with owner" are present and each out-of-scope item has an owner. The U1 text is in DEC-10 end (4). No computation was run. Not verified in this pass: the mathematics of D-8 and D-9 (reviewed in the three specification reviews; reviewed again by the units of User Story 2).
- Analysis 1 (run 014f640a, `analysis-1.md`, the author submitted `repair`): corrected in `spec.md` DEC-9 and FR-014 (the one bounded exception for the two real N = 14 line cases, H2), DEC-10 and Assumptions (the host of runner R2 is a cloud host; no personal machine of the owner), User Story 4 scenario 1 and Assumptions (the question for the appendix is put at #94, M4), DEC-13 and FR-015 (names the plan added, L2). No requirement was removed and no `[NEEDS CLARIFICATION]` was added; the other corrections are in `plan.md`, *Corrections after analysis 1*.
- Analysis 2 (run 014f640a, `analysis-2.md`, no holding finding; the author submitted `consistent`): debt N1 to N4 closed by short edits of `spec.md`: DEC-10, D1, Assumptions and the scope table (an R2 setup that finds no cloud host ends in the cost task and the rerun on R1; `debt.md`, row A2-N1; N1), DEC-12 (the budget invocation, N2), User Story 4 scenario 1 (the route of the copy read is recorded, N3) and scenario 2 (generator and source record, N4). No requirement was removed and no `[NEEDS CLARIFICATION]` was added; the other corrections are in `plan.md`, *Corrections after analysis 2*.
