## Summary

Source-complete implementation and audit of the pinned Lorentzian perfect-cell and integral orbit-traversal algorithms (#15), exercised through the public Sage consumers.

- Restores the one pinned dispatch branch that had no production route: `LORENTZ_GetOneOutsideRay` retries with `GetRandomMatrixPerturbation` when the deterministic negative orientation ends at a forbidden isotropic boundary (`lorentzian_perfect.h:840-925`; `Lorentzian.g:1099-1139`). The non-source negated-ray fallback is removed, so the source's rejection/perturbation loop is the only path.
- Audits every `LORENTZ_*` and helper symbol in the two pinned files against a production route in `src/sage_indefinite_port/indefinite/lorentzian_cells.py`; the branch map and its frozen witnesses are in `.specify/specs/015-lorentzian-perfect-cells/source-audit.md`.
- Covers both total and isotropic modes, both `OnlyShortest` routes, the total/isotropic CVP branches, `MaxScal` growth, flip schemes 1 and 2 and both exits, facet/ridge completeness, exact integral cell equivalences, stabilizers and transporters, the quotient traversal, marked-cell isotropic orbits, and the ambient `O(L)` / component-preserving group assembly.
- Exercises the rank-general paths beyond the frozen corpus range with a rank-7/rank-8 probe: initial cell, complete traversal, and integral form-preserving generators.
- Separates FR-004's source-parity null-mark branch from the port's timelike nonzero-norm extension, attaches the unchanged public vector-orbit counts and representatives, and records the spacelike domain boundary (`NoLocalMarkTheoremError` is not a nonexistence answer; #18's public dispatch owns those classes). See `.specify/specs/015-lorentzian-perfect-cells/source-audit.md`.

No frozen test, fixture, or expected result is changed. Allcock edgewalk branches belong to #31 and published T9 consumers to #64; neither is claimed here.

## Verification

Runtime: Sage in the research image, with `sage-extensions` at `d0a096dfe088fdc51017a107fdfe86e75c0975e8` (the `main` revision recorded in the installed package's `direct_url.json`). Production source at `e2225faa`; the frozen tests and fixtures are unchanged from `main`.

| Frozen selector | Result |
|---|---|
| `tests/acceptance/test_perfect_domains.sage` (40 forms × total/isotropic, ranks 3–6) | 80 passed in 71.85s |
| `tests/acceptance/test_isometry.sage::test_lorentzian_pairs_are_isometric` | 145 passed |
| `tests/acceptance/test_orthogonal_group.sage` | 32 passed |
| `tests/acceptance/test_vector_orbits.sage` | 63 passed |
| `tests/acceptance/test_isotropic_orbits.sage` four named nodes | 9 passed |
| **Total** | **329 passed** in 726.82s (`80` in 51.30s and `249` in 675.52s at delivery head `ebae0226`, provider `d0a096df`) |

The 145 Lorentzian equivalence pairs, the three `lorentzian_stabilizers_cases.json` generator sets (all generating the same finite discriminant image), and the U+E8 isotropic marked orbit retain their unchanged frozen data. `GENERATOR_SEED=0` makes the source's random-perturbation retry deterministic; the constructed forbidden-boundary witness enters the restored retry and returns an admissible negative ray rather than failing.

The frozen #15 corpus is run in full. The wider 8,821-form and 8,595-case corpora are long-tail evidence outside this node's milestone gate.

Closes #15
