# sage-indefinite-port constitution

The existing repository governing sources are [AGENTS.md](../../AGENTS.md), [CONTRIBUTING.md](../../CONTRIBUTING.md), [README.md](../../README.md). Preserve their requirements and the original mathematical and technical acceptance criteria.

Every authorized work unit follows the [shared native Spec Kit workflow](https://github.com/dzackgarza/ai/blob/main/spec-kit/workflows/README.md). The global policy supplies the common constitution defaults and required contribution alignment; the existing repository-specific rules govern the substantive work. The owning issue and its existing feature artifacts retain requirements, dependencies, proofs, tests and delivery evidence. No local copy of the global workflow or Frontier extension is required.

## Where the principles are stated

This constitution does not restate the repository's policies; it names where each binding rule is stated.

| Rule | Stated in |
| --- | --- |
| Separation of mathematical specification, independent test authorship, implementation, independent review and owner acceptance; requirements on every test; authorized kinds of test; mandatory mathematical review; acceptance of the port | [CONTRIBUTING.md](../../CONTRIBUTING.md) |
| Work priority, full upstream coverage, the functional MVP phase, one authoritative work tree, sources of authority, source-faithful implementation, the mathematical implementation feedback loop, tests and acceptance (frozen acceptance modules and fixtures, the #33 branch-representative criterion), commit and publication | [AGENTS.md](../../AGENTS.md) |
| Per-test budgets derived from complexity theory | [references/complexity](../../references/complexity/README.md) |
| Open work, its order and acceptance | the repository's issues and each issue's feature artifacts under `specs/` |

## Engineering defaults particular to this repository

### E1. Test tiers

The focused tier is `just test-node` (exactly one node); the commit and push tiers are the central syntax checks; `test-ci` is a nonblocking diagnostic collection; the frozen Acceptance workflow, run by manual dispatch, is the final gate.

### E2. Feedback loop

The development feedback loop, its current state and its unmet requirements are specified in [specs/000-feedback-loop/spec.md](../../specs/000-feedback-loop/spec.md).

## Governance

An amendment names the source it follows from and updates the version and date.

**Version**: 1.0.0 | **Ratified**: 2026-12-12 | **Last Amended**: 2026-12-12
