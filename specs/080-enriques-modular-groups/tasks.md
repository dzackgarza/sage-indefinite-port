# Tasks: Enriques modular groups — exact infinite Gamma_h generators ([#80](https://github.com/dzackgarza/sage-indefinite-port/issues/80))

Authority: [#80](https://github.com/dzackgarza/sage-indefinite-port/issues/80), including comment 6941441735. The published repair contract is `specs/080-enriques-modular-groups/repair.md`; the implementer's report is `.specify/workflows/runs/a27f19b1/too-large-T001,T002,T003.md`. This task list records the actual ordered T001-T003 unit and its paths, preserving the full acceptance of the repair contract and the too-large report unchanged.

<!-- itree-task-document:v1:start -->
### Unit 1: T001,T002,T003
Paths: src/sage_indefinite_port/indefinite/**, references/**
- [ ] T001 id = "T001"
    order = 0
    prerequisites = []
    requirements = []
    evidence = {"pending": "Open T001; implementer run a27f19b1 reported too-large-T001,T002,T003.md; reviewed decomposition pending."}
    goals = []
    description = "Establish a complete integral generating family for ker(O(N) -> O(q_N)) cap O^+(N) without enumerating O(q_N) or its cosets. The existing stable_positive_orthogonal_generators is only an explicit-Schreier wrapper and does not satisfy this requirement. Construct the family at the port's indefinite-arithmetic owner, using source-backed Eichler/isotropic constructions or a complete independently proved alternative. Preserve every required sign and integrality condition. Record the generation proof, source hypotheses and any N-specific descent or exceptional argument in maintained research source. A candidate family whose elements merely preserve the form and discriminant is incomplete until generation is proved."
    acceptance = "exact integral forward and inverse actions and a complete generation certificate for the stable positive kernel; no `q_N` element or coset enumeration. Independently established small-kernel/conflicting-hypothesis specimens check the construction before it is composed with image lifts."
- [ ] T002 id = "T002"
    order = 1
    prerequisites = ["T001"]
    requirements = []
    evidence = {"pending": "Open T002; depends on T001; implementer run a27f19b1 reported too-large-T001,T002,T003.md; reviewed decomposition pending."}
    goals = []
    description = "Use T001's stable-positive kernel and the provider's maintained discriminant_generator_lifts() to supply the exact infinite integral Gamma_h generating family through the existing subgroup boundary, replacing the full-coset Schreier route for this consumer. Do not reimplement the provider's finite-image quotient or checked lifts in the port. Retain a witness/factorization argument distinguishing the kernel family from the image lifts."
    acceptance = "the consumer obtains exact integral generators without building the full finite quotient; the image of the returned generators equals the retained finite image, every lift is admitted by `Gamma_h`, and the residual-kernel argument proves generation of the whole subgroup. The public operation preserves exact integral stabilizers and required transporter/Schreier behavior integral to the consumer, without requiring per-facet optimization. case_87 exercises trivial-image composition independently of image-lift enumeration."
- [ ] T003 id = "T003"
    order = 2
    prerequisites = ["T002"]
    requirements = []
    evidence = {"pending": "Open T003; depends on T002; implementer run a27f19b1 reported too-large-T001,T002,T003.md; reviewed decomposition pending."}
    goals = []
    description = "Run the smallest actual public specimens for trivial and nontrivial allowed images and verify exact image orders and orbit results against the unchanged fixtures. Retain a fast known case as a control, alongside case_87's stable-positive extreme. Compare actual public group actions and exact facet orbit/stabilizer records against independently known nontrivial and fast controls, preserving exact integral stabilizers and required transporter/Schreier behavior rather than accepting finite-image substitutes. Then complete all 87 unchanged test_enriques_modular_groups_match_dutour_sikiric_hulek cases at one published port/provider pair. Record actual finished per-case runtimes and outcomes, with unrun, timed-out, incomplete and mathematically failed cases reported separately and never converted into finished runtime results. Keep #64's aggregate six-hour condition at its existing owner."
    acceptance = "all 87 published group orders and line/plane/flag orbit tuples match through the same public route at one common delivered revision. Exact integral stabilizers, required transporter/Schreier behavior, actual public group actions and exact facet orbit/stabilizer records agree with independently known nontrivial and fast controls. Every completed per-case execution records its actual finished runtime. No skip, expected failure, altered fixture, finite-image substitute, reduced parameter domain, required per-facet optimization or timeout lower bound presented as a finished runtime is allowed."
<!-- itree-task-document:v1:end -->
