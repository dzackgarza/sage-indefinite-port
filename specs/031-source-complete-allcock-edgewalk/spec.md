# Feature specification: Source-complete Allcock edgewalk and reflective fundamental-domain algorithms

Authority: [#31](https://github.com/dzackgarza/sage-indefinite-port/issues/31), pinned source `references/vendor/polyhedral_common@1592b246` (`1592b2463bc7a04d94e900bf8efbada607405d8d`), issue updated 2026-12-18T20:33:13Z. The original issue retains its complete acceptance.

#31 owns the reflection-group edgewalk of a Lorentzian lattice: the actual pinned Allcock edgewalk for the reflection subgroup $W(L) \le O(L)$ through the public Sage/research lattice consumers. This is an original-source port obligation restored from the absorbed #15 record, not a beyond-v1 enhancement and not a substitute Vinberg computation.

## Scope and ownership

- #31 owns the reflection-group edgewalk: initial corner, primitive roots and candidate extensions, wall/corner/edge transitions, isotropic cusps, reflective and nonreflective termination, prescribed starting vertices/roots and source options, coordinate changes, opposite-signature variants and the oriented binary rank-two anisotropic/isotropic cycle.
- The Lorentzian perfect-domain cell search and its quotient traversal remain in #15; Eichler recursion and marked-isometry algorithms remain in #18; exact integral isometry (#68) and line stabilizers (#70) retain their owners. The common path is an architectural reference, not shared implementation ownership.
- The unchanged frozen acceptance in `tests/acceptance/test_reflective.sage` is preserved in full; the #33 owner-approved branch-representative criterion applies without dropping any unexercised branch.
- The historical duplicate closure of #31 into #15 did not prove its mathematical requirements complete. Source-backed evidence recorded on the old #15 and on #31 remains usable evidence; checkboxes or commit history alone do not establish completion.

## Requirements

- **FR-001**: `edgewalk_fundamental_domain` accepts a hyperbolic lattice (signature $(n,1)$) and supplies an initial finite/timelike or ideal/isotropic corner, constructing exact primitive simple roots and their wall pairings from the pinned source (`edgewalk.h` `GetV0_vector`, `get_simple_cone`, `Initial_isotropic_vertex`, `LatticeProjectionFramework`). The automatic selectors `isotropic_vinberg` and `vinberg` retain their source semantics.
- **FR-002**: Primitive simple-root and candidate extension-root construction, exact wall/corner/edge transitions, fundamental-chamber and root multisets, and Coxeter pairings follow the pinned `EdgewalkProcedure`/`LORENTZ_RunEdgewalkAlgorithm`, including the norm option (`all` and `K3`) and the source extension rules.
- **FR-003**: Isotropic cusps are handled exactly, including the quotient $k^\perp/k$, its norm shell and admissible roots, and the oriented binary rank-two anisotropic/isotropic cycle with its source period/input guards and stopping criterion (`two_dim_lorentzian.h:70-326`).
- **FR-004**: Reflective and nonreflective termination carries a mathematically valid source reason; nonreflectivity is never inferred from a bounded or truncated search. `early_termination`, `compute_all_simple_roots`, `apply_reduction`, `option_initial_vertex` and `option_norms` retain their source semantics, and no absent source leaf or false termination decision is accepted.
- **FR-005**: Prescribed starting vertices/roots (`FileVertex`, `FileVertexRoots`), coordinate-label frame handling and opposite-signature variants are supported; every returned generator/root/wall and claimed chamber is exact and source-faithful, and chamber/root-system comparisons use exact ambient integral isometry certificates, including the public `edgewalk_isometry` entry point.
- **FR-006**: The unchanged `polyhedral_common`, Allcock rank-three, OSCAR Vinberg and E10 expectations from `tests/acceptance/test_reflective.sage` are reproduced on their required mathematically distinct branches, and the current published port/provider pair and independent test provenance are recorded before completion is claimed.

## Acceptance criteria

- The unchanged polyhedral_common, Allcock rank-three, OSCAR Vinberg and E10 expectations from `tests/acceptance/test_reflective.sage` are reproduced on their required mathematically distinct branches (the #33 owner-approved branch-representative criterion applies without dropping any unexercised branch).
- Every returned generator/root/wall and claimed chamber is exact and source-faithful; nonreflectivity cannot be inferred from a bounded or truncated search; there are no absent source leaves or false termination decisions.
- The current published port/provider pair and independent test provenance are recorded before completion is claimed.
- No frozen test or fixture is changed. The existing acceptance modules, fixtures and manifest remain the authority; diagnostic `witnesses/` scripts are supporting evidence, not acceptance authority.

## Recorded state

Issue #31 is CLOSED/COMPLETED (`state_reason: completed`, closed 2026-12-18T19:58:50Z). Confirmation commit `0300513fcf20d774d7a4eccd232e5a8430bb87f1` (`edgewalk: confirm #31 acceptance on current main`) is on `origin/main` and contains implementation commit `7e98578e2d4e0db1a8b2014e9d307bb2deae2e7d` (`edgewalk: restore prescribed-vertex witness for #31 acceptance`, `Closes #31`). Recorded run provenance: port commit `0300513fcf20d774d7a4eccd232e5a8430bb87f1`, provider `sage-extensions` commit `8f03521060c587760763ac79f71a04405ca78211`, Sage 11.0.rc0. This feature records that completed obligation and its evidence; it neither reopens nor authorizes new implementation.
