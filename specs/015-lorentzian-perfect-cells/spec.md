# Feature specification: Source-complete Lorentzian perfect cells and orbit traversal

Authority: [#15](https://github.com/dzackgarza/sage-indefinite-port/issues/15), source revision `25aed9c13a0b643afc30032608ad14087a739385`, issue updated 2026-12-06T11:28:58Z. The original issue retains its complete acceptance.

#15 is the existing T8 Lorentzian perfect-domain/cell-search owner. Complete the pinned source algorithms on every supported rank and input branch, including total and isotropic modes, first-success shell/sphere multipliers, exact positive-vector enumeration, flips, facet/ridge completeness, exact cell equivalences, quotient traversal, integral stabilizers, certificates, public orbit classes and transporters.

- FR-001: Exact initialization and positive-vector enumeration in both modes.
- FR-002: Exact flipping, complete facets/ridges, cell stabilizers and integral transporters.
- FR-003: Complete quotient traversal and actual ambient orthogonal groups and orbit/stabilizer/transporter information.
- FR-004: Complete supported marked-vector and isotropic-orbit operations and certified public dispatch.

Allcock's separate edgewalk belongs to #31; #18 retains the required boundary consumers. Preserve the full unchanged frozen acceptance, including 40 forms in both modes, 145 equivalences, the three stabilizer sets and U+E8 isotropic orbit. The historically passing 80 mode cases and PR #90 rank-13/17 null-orbit results are exact evidence, not proof of all branches. No bounded search, existence answer or internal consistency substitutes for complete source classification. The existing functional queue and owner pause remain authoritative; this plan does not resume paused work.
