# Tasks: Source-complete Lorentzian perfect-cell algorithms

## Phase 1: Audit and witness selection

- [x] T001 Read the full work package and current issue #15 acceptance record.
- [x] T002 Establish starting revision and branch identity (`itree/15` = `123d8bb5`).
- [ ] T003 Map pinned source branches to current production routes using a fresh read-only audit.
- [ ] T004 Select the first confirmed missing/incorrect branch and one smallest independently justified witness.

## Phase 2: Source-faithful implementation

- [ ] T005 Implement the complete required branch/operation at its owning port module.
- [ ] T006 Preserve enum order, termination, certificates, exact witnesses and public interfaces.
- [ ] T007 Verify the focused mathematical node with the Sage runner.
- [ ] T008 Re-run only nodes for genuinely distinct mathematical branches touched by the change.

## Phase 3: Delivery

- [ ] T009 Commit the coherent source change with source/customer justification.
- [ ] T010 Push `itree/15` to `origin/itree/15`.
- [ ] T011 Open or update an open PR from `itree/15` whose body contains `Closes #15`.
- [ ] T012 Record exact verification evidence on the owning issue.

## Dependencies

T003 blocks T004/T005. T005 blocks T007/T008. T009 requires completed verification.
T011 requires T009/T010. No performance/timing/scale targets are in scope.
