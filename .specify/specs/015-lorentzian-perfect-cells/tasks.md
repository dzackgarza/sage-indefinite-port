# Tasks: Source-complete Lorentzian perfect-cell algorithms

## Phase 1: Audit and witness selection

- [x] T001 Read the full work package and current issue #15 acceptance record. Evidence: work package file read in full at intake; request.md.
- [x] T002 Establish starting revision and branch identity (`itree/15` = `d2fafa18`). Evidence: `git rev-parse HEAD`, `git status --short`, `git branch`.
- [ ] T003 Map pinned source branches to current production routes using a fresh read-only audit. Output: `.specify/workflows/runs/b73307b5/source-audit.md` with source symbol/branch/locator, port locator, status, and smallest accepted witness.
- [ ] T004 Select the first confirmed missing/incorrect branch and one smallest independently justified witness. Evidence: existing accepted fixture or cited source case recorded in issue/run. #31 edgewalk branches are excluded.

## Phase 2: Source-faithful implementation

- [ ] T005 Implement the complete required branch/operation at its owning port module (`src/sage_indefinite_port/indefinite/lorentzian_cells.py` or direct helper at its owner).
- [ ] T006 Preserve enum order, termination, certificates, exact witnesses and public interfaces; verify diff contains no raw-matrix bypass, bounded heuristic, forged stub or weakened exception.
- [ ] T007 Verify the focused mathematical node with `just test-node '<exact node>'` in the Sage runtime and record exact selector, exit status and output.
- [ ] T008 Re-run only nodes for genuinely distinct mathematical branches touched by the change (not full modules/CI families).

## Phase 3: Delivery

- [ ] T009 Commit the coherent source change with source/customer justification and run commit-tier syntax checks.
- [ ] T010 Push `itree/15` to `origin/itree/15`.
- [ ] T011 Open or update an open PR from `itree/15` whose body contains `Closes #15`.
- [ ] T012 Record exact verification evidence on the owning issue.

## Dependencies

T003 blocks T004/T005. T005 blocks T007/T008. T009 requires completed verification.
T011 requires T009/T010. No performance/timing/scale targets are in scope.
