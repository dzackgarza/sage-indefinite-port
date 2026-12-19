# Implementation plan: Source-complete indefinite/Eichler recursion, integral isometries and parabolic actions

Authority: [#18](https://github.com/dzackgarza/sage-indefinite-port/issues/18), issue closed completed 2026-12-19T00:38:04Z at closure commit `3eb09a5ebf216c3fedeb8d794b65d693be44972d`. The original issue retains its complete acceptance.

## Planning status

This feature is the owning Spec Kit planning record for the closed #18 work unit. It preserves the original source-grounded scope, task identity, order and verification evidence; every task is checked against the published evidence on `main`. It authorizes no new Eichler implementation, no reopening of #18 and no cosmetic authority-only artifact.

## Source and port mapping

Use the pinned sources in `references/vendor/Indefinite.jl@374a5ebb` (`IndefiniteForms.g`, `GroupAction.g`, `Lorentzian.g:115–249`, `Fundamental.g:471–516, 751–794`), `references/vendor/polyhedral_common@1592b246` (`CombinedAlgorithms.h`), `references/source-to-sage-translation-map.md` §§7–15, and `references/port-design.md`.

Owned production modules and public dispatch:

- `src/sage_indefinite_port/indefinite/recursive.py`: `orthogonal_group_generators`, `isometry`, `pointed_isometry`, `pointed_automorphism_generators`, `isotropic_stabilizer_action`, `isotropic_quotient_lift` and the Eichler/pointed/isotropic recursion.
- `src/sage_indefinite_port/indefinite/eichler.py`: `OrbitCoverModel`, `EichlerEnvelope`, covering representatives, approximate/two-hyperbolic-pair assembly and source generating families.
- `src/sage_indefinite_port/indefinite/isotropic_induction.py`: `IsotropicInduction`, stabilizer/action/flag/plane/line routes, Levi image and parabolic kernels.
- `src/sage_indefinite_port/indefinite/marked_lattices.py`: public `isometry` and `automorphism_group_generators`, primitive marking classes and line/plane/flag dispatch.
- `src/sage_indefinite_port/indefinite/indefinite_reduction.py` and `isotropic_induction.py`: public reduction, approximate canonical presentation and flag invariant routes named in FR-005.

Retained owners/callees: #15 Lorentzian perfect-cell routine, #31 Allcock edgewalk, #70 exact line stabilizer, and generic sage-extensions stabilizer/coset/kernel/preimage/integral-structure operations. No C++ compilation and no raw-matrix bypass of owned lattice/morphism/homset/tensor interfaces.

## Acceptance and evidence

The frozen acceptance authority is `.github/workflows/acceptance.yml` with `tests/fixtures/oracle_manifest.yaml` and the unchanged frozen acceptance modules. The published evidence is recorded on issue #18 and in [tasks.md](tasks.md): commits `59d44691` (source-route map), `ef514fe4` (confirmation) and `3eb09a5ebf216c3fedeb8d794b65d693be44972d` (closure confirmation), including the selected isometry, $O(L)$, vector-stabilizer, vector-orbit and isotropic-induction nodes and the direct public-route calls at `3eb09a5e`.

## Verification record

The issue body records Sage 10.8 verification on the implementation revision (2026-12-17) and re-verification on `main` HEAD `3eb09a5e` (2026-12-19, Sage 11.0.rc0 container). Frozen tests and fixtures were not changed by this planning record. T9 consumer classifications and the final common-revision frozen suite remain tracked by #64.
