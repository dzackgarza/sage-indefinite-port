# Feature Specification: Development feedback loop

**Feature Branch**: `000-feedback-loop`
**Created**: 2026-12-12
**Status**: Draft (records the measured current state; unmet requirements are marked)
**Input**: Global Spec Kit constitution defaults (feedback-loop spec, test tiers,
feedback cadence, timing history) applied to this repository's `justfile`,
`ci/`, AGENTS.md ("Mathematical implementation feedback loop", "Tests and
acceptance", "Commit, publication and diagnostics") and workflows.

This is the one specification of how a change to sage-indefinite-port is
exercised while it is being made, and the only one that states timing. What a
test may assert, and who may author and review it, is CONTRIBUTING.md's
jurisdiction and is not restated here.

## Current state (measured at 22c9ff3)

| Recipe | Visibility | What it runs |
| --- | --- | --- |
| `test-node node` | public | exactly one collected pytest node (`tests/path.py::test[param]`) under `${SAGE_BIN:-sage}` through `ci/one_node.py`, which refuses a selection of more than one item; `-q --maxfail=1`; no time bound |
| `test-commit` | private | central `sage.just test-commit`: syntax of staged Python, JSON and TOML |
| `test-push` | private | central `sage.just test-push`: syntax of outgoing committed files |
| `test-ci` | private | central `sage.just test-ci`: nonblocking diagnostic collection |
| `ambient` | private | central scheduled audit |
| `readme-example` | private | the README example as a doctest |
| `ci-witness`, `ci-acceptance`, `ci-provision-*`, `ci-julia-key` | private | CI-only acceptance and provisioning |

Per-test budgets: `ci/test_budgets.json`, built by `ci/build_test_budgets.py`
from the complexity models in `ci/test_budget_models/` and the theory in
`references/complexity/`, gives every collected node its budget; the plugin
`ci/test_budgets.py` sets each node's pytest-timeout from it, refuses a
collected node without an entry and logs one `BUDGET` line per test. The
plugin is loaded by `ci-witness` and `ci/pytest_batches.py` (Acceptance), not
by `test-node`.

Workflows: `readme.yml` runs the README example on every push;
`long-witnesses.yml` runs on pushes that touch `witnesses/` and on dispatch;
`acceptance.yml` (frozen suite, sharded, `tier1`/`tier2`/`full`) and
`review-pr.yml` (central `test-ci` tier and gates) run only on manual
dispatch; `ambient.yml` runs the scheduled audit.

## User Scenarios & Testing

### User Story 1 - One mathematical obligation per edit (Priority: P1)

A contributor correcting one source step runs the single node that witnesses
it, before and after the change, and then the few nodes for genuinely
distinct branches the change touched (AGENTS.md).

**Independent Test**: `just test-node 'tests/<file>.py::<test>[<param>]'`
runs that one node; `just test-node tests/<file>.py` exits 2.

**Acceptance Scenarios**:

1. **Given** a selection that expands to more than one item, **When**
   `test-node` collects it, **Then** it stops with a usage error before any
   test runs.
2. **Given** a node whose budget is exceeded, **When** it runs under
   `test-node`, **Then** it is stopped at its budget (not met; see FR-002).

### User Story 2 - Hooks gate only what is leaving (Priority: P1)

**Independent Test**: stage a Python file with a syntax error and run
`just test-commit`; the commit tier rejects it naming the file.

### User Story 3 - Each pushed revision is tested by CI (Priority: P2)

AGENTS.md: "Push so CI tests the exact revision."

**Independent Test**: push a commit to `main` that breaks an accepted node;
a workflow run on that commit reports it.

## Requirements

- **FR-001**: The public focused recipe MUST run exactly one collected node
  and refuse any wider selection. *Current state: met (`test-node`,
  `ci/one_node.py`).*
- **FR-002**: The focused run MUST be bounded: by the node's complexity
  budget from `ci/test_budgets.json`, within the shared focused bound.
  *Current state: not met; `test-node` loads neither `ci.test_budgets` nor a
  timeout, so a slow or hung node runs unbounded.*
- **FR-003**: `test-commit` and `test-push` MUST check only staged and
  outgoing files and MUST NOT run mypy, the suite, formatters or review.
  *Current state: met.*
- **FR-004**: Every collected node MUST have a budget derived from the
  complexity theory of its algorithm, never from a measured runtime, before
  it lands (AGENTS.md, references/complexity). *Current state: enforced at
  collection by `ci/test_budgets.py` wherever the plugin is loaded.*
- **FR-005**: A pushed revision MUST be exercised by CI (AGENTS.md).
  *Current state: partly met; on push only the README example (and, for
  `witnesses/` changes, the long witnesses) run. The `test-ci` tier in
  `review-pr.yml` and the frozen Acceptance run only on manual dispatch.*
- **FR-006**: The frozen Acceptance runs only by manual dispatch and is the
  separate final gate; its result does not select the next task (AGENTS.md).
  *Current state: met.*
- **FR-007**: Timing history MUST be kept where the global default says it
  ships with the repository. *Current state: budgets are versioned in
  `ci/test_budgets.json`; each run's `BUDGET` lines and report log go to the
  CI log and `.tmp/ci/results/`, out of Git. The conflict between the global
  default and the central implementation is
  [dzackgarza/ai#84](https://github.com/dzackgarza/ai/issues/84).*

## Success Criteria

- **SC-001**: One mathematical case runs with a single public command and a
  wider selection is refused.
- **SC-002**: No hook runs the suite.
- **SC-003**: A focused run cannot exceed its node's budget (not met while
  FR-002 is not met).

## Assumptions

- Sage is provided by `SAGE_BIN` or the shared research image
  (`ghcr.io/dzackgarza/sage:develop`); Sage source is never built on the host.
