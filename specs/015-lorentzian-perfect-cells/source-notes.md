# Source notes: `lorentzian_cells.py`

These notes record, by function, why `src/sage_indefinite_port/indefinite/lorentzian_cells.py`
follows the pinned sources (polyhedral_common `lorentzian_perfect.h`, `Positivity.h`;
IndefiniteForms `Lorentzian.g`, `IndefiniteFormsFundamental.g`) as it does, and the resource
reasons behind its bounds. `module` collects notes on module-level constants.

## `_sparse_facet_complement_limit`

- On 64-bit CPython, a tuple slot plus a non-cached Python int costs about 36 bytes, while the bitset costs one bit per ray. The conservative 28-byte offset accounts for the tuple and integer object headers.

## `_facet_incidence`

- Avoid constructing a full frozenset(range(ray_count)) and then a second full frozenset for the difference. The sparse exclusion set and final incidence set are the only retained containers.

## `_permuted_bitset`

- The image may use any target position, but the source only needs bytes through its highest set bit. This matters when the compact incident-side bitset is concentrated near the start of a large ray universe.

## `module`

- The admissible squares in the normalized signature-(1,n) form are actual subsets of R, not a source-level string selector.
- The full weighted pairing graph has quadratic size even though an integral isometry is determined by the images of a rank-sized basis. Large frozen configurations use only intrinsic vertex colours here and retain exact pairwise constraints in the basis-image search below.
- Sage's exact canonical-label search on the labelled pairing graph exhausts the hosted runner already for the frozen 503-vector rank-seven A2+A2 covariance case.  The graph's edge-label encoding adds substantial refinement state beyond its row count, so the former 512-row cutoff was too high. Above this conservative bound, cell_transporter uses its complete exact basis-image search and avoids constructing the graph.

## `_binary_split_isometries`

- A null-line permutation may have determinant different from one only when the source and target null-line sublattices have different index. Integral unimodular isometries preserve that index.
- The pinned generator routine enumerates the eight signed null-line permutations, retaining exactly the integral Gram-preserving ones.

## `binary_split_primitive_vector_classes`

- As in TwoDimIsotropic_OrbitRepresentative, traverse the full orbit under the null-line isometry generators, not just the initial list. The initial list is nevertheless exhaustive: leaving it is an error. The pinned algorithm acts by integral matrices on coordinate rows. Compute these matrices once, rather than repeatedly constructing lattice elements and evaluating morphisms at every orbit edge.

## `lorentzian_orthogonal_group_generators`

- The orthogonal-group consumer needs quotient cells, cell stabilizers and one side pairing per facet orbit. It does not need the per-facet Schreier records retained by the richer public perfect-domain adapter. Use a separate cached traversal mode so the public complex keeps its complete domain data if another consumer requests it later.

## `lorentzian_isometry`

- polyhedral_common@a55fcb7b, lorentzian_perfect.h:1897-1910: LORENTZ_TestEquivalenceMatrices_Reduced first compares INDEF_FORM_Invariant_NonDeg (rank, determinant, inertia). Use the actual invariant tuple rather than its hashed representation.
- The rank-one integral isometry exists only for equal Gram entries; the invariant check above supplies precisely that condition.
- LORENTZ_TestEquivalenceMatrices_Reduced (lorentzian_perfect.h:1887-1975) traverses the complex of one form and tests each new cell against one perfect cell of the other. Isom(L, M) is empty exactly when Isom(M, L) is, so traverse whichever complex this session has already explored further and invert its witness.

## `LorentzianPerfectCell.affine_nullspace_row`

- Pivot-column projection is injective on the row space. It keeps every ordered row relation, including the coefficients produced by GAP's SemiEchelonMatTransformation, while sending only a basis of the configuration constraints to NullspaceMat. Sage defaults to FLINT's multimodular elimination. Classical exact elimination avoids its cost on this short, wide constraint matrix; the rational reduced echelon form has the same pivot columns.

## `LorentzianPerfectCell.__post_init__`

- Lorentzian.g:303-312 (LORENTZ_CheckCorrectnessVectorFamily): the augmented vectors (1,v) span an affine hyperplane of rank n. Both GetOnePerfect and DoFlipping certify this before returning.

## `_CertifiedPerfectDomainOrbitAdjacency.__init__`

- `face_rows` comes from the exact incidence key of this minimized H-facet, so its codimension and vanishing on these rays are certified when the incidence is built. Batch the remaining opposite-side check instead of constructing a Sage vector and dot product per ray.
- The usual perfect-cell cones are full-dimensional. Preserve the exact equation test for a lower-dimensional target too.

## `_ConfigurationPairings.__init__`

- lorentzian_perfect.h:1212-1256 uses exact scalar products without a coefficient bound. Sage's integer matrices retain that contract for both configuration equivalence and perfect-form invariants. Configuration-invariant consumers already own a dense coordinate matrix; share it instead of copying the full n-by-r array again.
- Backtracking repeatedly asks for the same anchor columns while comparing partial configurations. Enable a small bounded cache only for that workload: streaming consumers such as perfect-form hashing visit each column once and must not retain full-length Python tuples.

## `_ConfigurationPairings.diagonal_blocks`

- Compute the diagonal of the Gram matrix with FLINT-backed elementwise products, rather than one matrix-row extraction and dot product per configuration vector. Bound the temporary product by entry count: large configurations must not allocate another full copy of their coordinate matrix merely to obtain the diagonal.

## `_ConfigurationPairings.column`

- The form is symmetric, so column j holds b(v_l, v_j) for every l. A one-column integer matrix selects Sage's FLINT multiplication; Matrix._matrix_times_vector_ instead builds and sums every column.

## `_ConfigurationPairings.blocks`

- ComputeInvariantPerfectForm streams pairings (lorentzian_perfect.h: 1223-1244). Multiply bounded row blocks using FLINT rather than issuing one matrix-vector multiplication per row. A 16-by-n block remains small for the 49,861-ray A7 configuration, while reducing Python/FLINT dispatches by a factor of sixteen. Bound the temporary exact matrix by entry count as well as row count: configurations larger than the A7 case must not turn a fixed row block into an unbounded memory allocation.
- Export exact Python integers for the object-array arithmetic. Both representations are unbounded; lowering here avoids Sage scalar dispatch for every colour-code product and sum.

## `_configuration_signature_multisets_match`

- Do not retain a second list of every row signature just to restore the reusable source counter. Recompute the already visited target prefix; mismatches typically terminate early.
- Successful comparisons scan the target rows a second time to restore counts, trading O(n * rank) tuple construction for no O(n) side list.

## `_row_multiset`

- NumPy's unique/sort on object arrays is not an integral-arithmetic primitive.  Counter retains arbitrary-precision codes without casting them back to a fixed-width dtype; subtract exactly one self-pairing.

## `_refined_signatures`

- Keep both pairings and colour encodings in arbitrary-precision arithmetic.

## `LorentzianPerfectLocalBackend._normaliz_cell_cone`

- PyNormaliz accepts immutable tuple rows directly. Passing the canonical configuration avoids duplicating all 49,861 ray rows as Python lists while Normaliz constructs its own exact cone input.

## `LorentzianPerfectLocalBackend.cell_cone`

- PPL's generic V-to-H conversion is the current A7 bottleneck: its initial perfect configuration has 49,861 rays. Normaliz computes the exact dual description. Build the owned cone directly from its raw support covectors rather than first materializing Sage's full Polyhedron_normaliz inequality/equation objects and then converting those objects back into owned covectors. Request H- and equation-data from the same native cone. This avoids a second complete support-hyperplane query and a dense QQ copy of all ray rows solely to recover the linear span's annihilator. The raw coordinate rows are converted directly to the owned covectors below.

## `LorentzianPerfectLocalBackend._normaliz_cell_h_presentation`

- Owned-cone construction needs both facets and linear equations, so reuse its native Normaliz cone instead of building a second one from the full ray configuration. Polyhedron_normaliz homogenizes the cone with the origin vertex, appending a constant coordinate to each H-row and the tautological inequality 1 >= 0; strip that coordinate and discard the zero-normal tautology in-place below. Group-only traversal needs no equations and keeps the lean direct-cone input.

## `LorentzianPerfectLocalBackend._iter_cell_halfspace_pairing_rows`

- Orthogonal-group generation consumes exact facet incidences and flips them from the original ray configuration. It does not need the owned cone object, so read the raw Normaliz H-result directly and avoid constructing a PPL-side representation of the complete support-hyperplane family.
- The traversal's first nonboundary facet requires cell_cone for flipping. Re-querying Normaliz here creates a second complete support-hyperplane result while that owned cone is then built. Reuse its exact minimized H-family instead: it is already cached and is the same facet family, with covectors normalized only by a nonzero integral scale that does not change incidence zeros.
- Small owned cones are reused directly rather than querying Normaliz for a second H-presentation.

## `LorentzianPerfectLocalBackend.cell_primitive_rays`

- Every generator of a certified perfect cell has nonnegative Lorentzian square. Verify that they also lie on a *single* future/past component, rather than assuming it of arbitrary user-constructed cells. A timelike sum S whose signed pairings with every generator are positive certifies that component. The future causal cone is strictly convex at each null ray: if null v = x+y with causal future x,y, the reverse Cauchy-Schwarz inequality gives q(x),q(y),b(x,y)>=0; from q(v)=0 all three vanish and x,y lie on the same null ray. Consequently EVERY null generator of this finitely generated cone is extreme, and every null extreme ray occurs among its generators. This proves exact completeness by one linear scan, without any polyhedral V/H conversion or facet enumeration.
- A high-rank cell with very few rays can nevertheless have an exponential number of facets: the 33-vector rank-17 source crosspolytope has 65,536. Building a PPL cone forces that dual description merely to extract its 32 primitive extreme rays. Use Normaliz's direct primal ExtremeRays query in high rank, just as for large configurations; its output is still exact.
- Query the exact cone generators directly. Polyhedron_normaliz would first allocate V/H-representation objects for every ray and facet, although this caller only needs the integer extreme-ray rows.

## `LorentzianPerfectLocalBackend.initial_cell`

- The search runs on coordinate rows; L and its normalized twist share them.
- Lorentzian.g uses NullspaceMat(TransposedMat(EXT)); retain GAP's source-ordered row basis because each row feeds a separately normalized candidate direction in GetOneOutsideRay.
- Lorentzian.g:1179-1188 applies RemoveFraction to each covector-derived direction separately before GetOneOutsideRay. Normalizing only the span basis globally changes the source's candidate rows and therefore its negative-vector search order.
- Lorentzian.g:1194: normalize the returned supporting normal before the next wall-crossing step.

## `LorentzianPerfectLocalBackend._diagonal_moment_stabilizer`

- Both source signature conventions occur in the public pipeline: AttackProfile twists (n,1) to (1,n) before perfect-cell induction. The moment certificate itself is independent of this twist.
- The position certificate is a set only for distinct rows.
- PARI's shortest-vector enumeration is exact but potentially expensive on a generic high-rank moment. Reserve the frame search for configurations with enough rows to amortize it; smaller cells retain the complete general transporter route. This is a dispatch choice, never a rejection of any symmetry.
- All minimum vectors of a diagonal (a,cI) with a>c have norm c and consist of r-1 independent signed pairs. Check their number and orthogonality before an integral completion.

## `LorentzianPerfectLocalBackend._diagonal_moment_stabilizer.admit`

- If a proposed O(M) generator fails either the indefinite Gram test or full configuration membership, only the general algorithm can determine the stabilizer.

## `LorentzianPerfectLocalBackend.point_permutations_from_rows`

- The unique action on the empty set is the empty permutation. Sage represents matrix(ZZ, ()) as 0-by-0, which cannot be multiplied by the nonempty ambient action matrix.
- The rows of the action are g(e_i), retained by the stabilizer search that built g. Linearity therefore gives g(x) = x * action for every row of point_matrix.

## `LorentzianPerfectLocalBackend.facet_orbit_permutations`

- Work from the compact incidence keys rather than first expanding and caching a second complete collection of large frozenset incidences. This public result necessarily materializes each incidence and full ray permutation, but the intermediate word-orbit view is not needed. Do not cache the materialized result: it can contain one full ray permutation per facet, and retaining it after the caller has consumed it would defeat the bounded-memory traversal used to construct it.

## `LorentzianPerfectLocalBackend.facet_orbit_permutations.materialize_orbit.materialize_element`

- Compose the Schreier word in packed storage. The public return type requires a full tuple per facet, but keeping all intermediate compositions as Python tuples multiplies the peak allocation by the word length.

## `LorentzianPerfectLocalBackend.facet_orbit_permutations.materialize_orbit.consume_orbit`

- The BFS orbit is private and has no further consumer. Drop its key/Schreier-word references as each public result is committed to the output tuple.

## `LorentzianPerfectLocalBackend._facet_mask_data`

- Keep stabilizer permutation construction blockwise. Materializing both R^T and A^T R^T duplicates the entire 49,861-ray configuration as dense Sage matrices before any facet processing starts.
- The stabilizer computation has finished using its dense row/covector matrices. They are useful again when comparing the flipped neighbor, but retaining both while building the packed ray permutations and Normaliz H-result needlessly raises the peak. Drop this one identity-LRU entry; the first subsequent transporter rebuilds it and then reuses it normally.
- The canonical configuration rows are already immutable tuples, so use them directly as dictionary keys rather than allocating a second 49,861-tuple copy of the full A7 ray configuration.
- Store ray-position permutations in packed unsigned words. A Python tuple uses an eight-byte pointer per ray, and these full permutations remain live throughout facet-orbit traversal. Choose a word wide enough for the largest possible position (ray_count - 1).
- Keep the packed buffer: converting it back to a tuple here defeats the memory reduction while retaining both buffers briefly during conversion.
- Facet-key generation can dominate the live memory for a large configuration. Release the row-position index and the final loop temporaries before asking Normaliz for its H-result. The stabilizer tuple itself is cached by cell_stabilizer and deliberately remains available for the traversal's later categorical stabilizer query.
- Normaliz's Python API returns its complete support-hyperplane family as a list. If that list remains inside the facet-key generator while the quotient traversal runs, all not-yet-read H-rows overlap with the growing visited-facet set and Schreier orbit queue. Drain it now into exact incidence keys, then let the consumer mark values in this same dictionary as it visits them. This keeps the full H-result out of the long traversal phase without materializing the dense pairing graph. Canonical key objects are shared with the traversal state: dense integer bitsets can be several kilobytes each, so retaining a second equal object for every permuted facet is prohibitive.

## `LorentzianPerfectLocalBackend._facet_mask_data.facet_keys`

- NmzResult("SupportHyperplanes") materializes Normaliz's complete exact H-result before its first row can be consumed. Delay the dense transposed ray matrix until that result exists, so it does not add another rank-by-ray allocation to Normaliz's peak while computing the full support-hyperplane list.
- Store the smaller side as the bitset. Applying a ray permutation visits each set bit, so this choice reduces the orbit cost for facets incident to only a small fraction of the 49,861 input rays.
- Detach the block's compact keys before yielding any of them. Orbit traversal may do substantial work before asking for the next key; retaining the dense pairing matrix across that work overlaps its memory with the current Schreier orbit.
- The primitive coordinate tuples have served their purpose once the keys are built; do not retain them while the consumer traverses an orbit for each yielded key.

## `LorentzianPerfectLocalBackend._facet_mask_data.consume_keys`

- Dict insertion order is Normaliz H-presentation order, so the canonical key table itself is the ordered key stream. Do not retain a parallel deque of one pointer per facet.

## `LorentzianPerfectLocalBackend._iter_facet_mask_orbits`

- The raw-H path already owns a canonical-key dictionary. Use its values as visitation marks instead of allocating a second full set of references to every (potentially multi-kilobyte) facet key.
- Group-generator assembly only needs one facet from each orbit. Yield it before exploring the rest of the orbit, so the caller can flip the representative immediately. Then finish the exact orbit using a queue of keys alone: retaining a Schreier word per facet is needed by the full-domain API, but redundant for O(L) generators.
- Transfer the mutable BFS buffer to the caller rather than copying every orbit into a tuple while the list is still live.

## `LorentzianPerfectLocalBackend._facet_orbit_transversal_masks`

- The iterator transfers ownership of each completed BFS list. Turning each list into a tuple here duplicates its pointer array at the peak where the full facet collection is retained, with no consumer needing tuple-specific operations on these private orbit buffers. The raw-H path's canonical map doubles as visited state, avoiding another full set of dense facet keys and keeping the owned cone lazy.

## `LorentzianPerfectLocalBackend.facet_orbits.materialize_orbit.materialize_element`

- Apply the Schreier word only to the rank-sized basis rows. Materializing a full ray permutation for every facet costs O(number_of_facets * number_of_rays) integers; this public view needs only the basis images to recover each isometry.

## `LorentzianPerfectLocalBackend.flip_across`

- In a Lorentzian plane, either null ray is an actual boundary of the chosen positive cone, not a side shared with a second perfect cell. With null basis (u,v), the cone is {a u + b v : a,b >= 0}; crossing the face b=0 yields ab < 0 and leaves the admissible cone. Do not try the source's interior-facet flip across a boundary face.
- LORENTZ_DoFlipping uses GAP NullspaceMat(TransposedMat(ListIso{eInc})). A facet spans a codimension-one hyperplane. The nullspace is therefore one-dimensional and unchanged by replacing its many incident rays with any independent spanning subfamily. Select those rows exactly before the GAP call: the frozen large cells otherwise submit tens of thousands of dependent columns to NullspaceMat merely to obtain one normal direction.
- Preserve the source affine-nullspace row and its normalization.
- Lorentzian.g:1227 applies GAP Set to the incident configuration. The kernel receives a duplicate-free, lexicographically ordered set, not the original facet incidence ordering.

## `LorentzianPerfectLocalBackend._integral_configuration_invariants`

- The moment matrix transforms by M_target = A^T M_source A. Hence each row vector r*G*M transforms by the same unimodular row action, and its content and norm are exact row colours. Compute them in bounded blocks to avoid a second full n-by-r matrix. These extra invariants are unnecessary for small inputs, whose complete pairing spectra are already computed below.
- Every configuration isometry carries the total row sum to the target total row sum. Pairing each row with that sum is another exact linear-cost invariant for the coarse large-configuration colours.
- The complete pairing-spectrum colour requires n(n-1)/2 pairings. Coordinate content, Gram-covector divisibility, row-sum pairings, and moment-covector content/norm are exact linear-cost isometry invariants. Refine them by pairings with sums of their invariant colour classes when that adds at most sixteen extra coordinates; this preserves exactness while avoiding the quadratic pairing graph.
- The nonzero Smith factors are invariant under right multiplication by an integral unimodular action. Taking the transpose keeps the invariant list bounded by the ambient rank rather than the number of configuration rows (which is 49,861 in the A7 consumer).

## `LorentzianPerfectLocalBackend.cell_transporter`

- An integral transporter is unimodular.  Its congruence of the ambient Gram matrices preserves determinant and inertia, even when the configurations have identical pairing spectra.  Reject nonisometric ambient forms before constructing the potentially expensive coloured-configuration search.
- Equal configurations may arrive in different vertex orders or as distinct cell objects. Identity then transports the entire multiset, regardless of its size; do not enter the expensive exact basis-image search merely to rediscover that witness.
- Large-cell transporters must not construct the two complete Counter objects merely to try identity. Cancel row multiplicities in one exact dictionary; distinct rows and repeated rays are both supported.
- Coordinate identity transports the complete multiset between different parents with the same Gram form.
- Try certified ambient basis symmetries before constructing the quadratic pairing data. This is a sufficient witness search, never a rejection criterion: a miss falls through to the full exact transporter. Component flips and integral reflections preserve the Gram form by construction.
- The stabilizer seed search below already certifies these Gram-compatible coordinate swaps. Reuse that exact family for transporters between distinct cells as well.
- Reject at the first missing/exhausted target row, rather than allocating and counting an entire transformed n-by-r matrix for every failed seed.
- Equal source/target cardinality plus successful cancellation certifies the full multiset exactly.
- Retained full integral cell groups supply target orbits for the exact basis-image search at every configuration size. Large cells also use this search to avoid a complete pairing graph. Stop at the first fully certified integral witness.
- Lorentzian.g:660-696 uses the target automorphism group. A processed representative already has its full group; search toward it and invert the resulting exact witness.
- Stabilizer generation is the hot path for perfect-cell automorphisms: source and target are literally the same configuration. Rebuilding its row matrix, Gram-covector matrix, invariant colours and Smith data twice only duplicates O(n * rank) exact storage and work.
- For large configurations, certify equality of the row multisets by exact target-set membership when both inputs have distinct rows. An integral unimodular action is injective, so n distinct source rows landing in the n-element target set prove equality. This avoids building a second large Counter for every neighbor transporter. Preserve the multiset fallback for repeated-row configurations.
- The second moment transforms by M_target = A^T M_source A for an integral unimodular transporter A, so its determinant is an exact basis-independent invariant. It is only rank-by-rank and rejects some incompatible configurations before the large image search.
- Congruence by an integral unimodular transporter also preserves the Smith invariant factors of the second-moment matrix. Equal determinants alone miss distinct integral congruence classes; these rank-sized factors reject such pairs before constructing auxiliary pairing columns or searching basis images.
- The auxiliary configuration form used by GetQmatrix (see fund_domain_vertices.h:146) is the inverse second moment.  If target_rows = source_rows*A, then M_t = A^T*M_s*A. Thus A*adj(M_t)*A^T = adj(M_s) for a unimodular A. Its diagonal and anchor pairings constrain every partial basis assignment, rather than waiting for the full moment certificate at a leaf. Keep the determinant-scaled form integral and its pairings lazy.
- The row sum itself transforms by the same unimodular action. Its coordinate content and its norm in the ambient Gram form are exact invariants too, and cost only O(rank) arithmetic before backtracking.
- For moderate configurations, refine the two coloured, integral-weighted configuration graphs (the vertex-coloured Gram graph of LinPolytopeIntegral_Isomorphism_GramMat) by complete neighbour-colour distributions. Each refinement signature is an integral-isometry invariant; the partition only splits and reaches a fixed point. For larger configurations, the intrinsic colours above are retained without constructing the quadratic pairing graph.
- Refinement signatures contain the old colour, so no two old classes can merge. Once the number of classes stops growing, the partition is equitable and further refinement cannot split it. Comparing numerical colour IDs instead is wrong: canonical renumbering can permute IDs even when the partition has stabilized, potentially causing a renumbering cycle.
- Build each large colour fibre's hash table once. Re-hashing the 22k-member A7 isotropic fibre for every unassigned basis row and every recursion node is avoidable; copy the prebuilt set and remove already-used images instead.
- A partial isometry i -> j constrains every further basis image k -> l by the exact Gram pairing. Only images of the selected basis occur as anchors. Index their possible target neighbours by the exact pairing signature, and materialize a compatibility fibre only when backtracking needs it. Eagerly storing all (i,j,k) fibres costs cubic space in the configuration size even when the search rejects its first branch.
- Each target anchor has the same exact pairing signature partition regardless of the source vertex assigned to it. Build its immutable fibres once; backtracking only intersects them. Each cached fibre/partition can contain O(n) indices. Bound both caches by total entry budget rather than a fixed number of anchors, otherwise the 49,861-vector A7 search can retain quadratic data.
- A rare spectrum minimizes the initial image search. Select the lexicographically first independent rows in that rarity ordering from one exact elimination, rather than recomputing the rank of every candidate prefix at every basis position.
- Any transporter carries the ordered source basis to an ordered target basis with the same lattice index. This determinant obstruction applies before constructing the candidate rational action, and is stronger than testing the Smith invariants of proper subsets alone.
- Exact aggregate invariants of the complete row multiset. Every configuration transporter permutes rows, so it must carry their vector sum and second-moment matrix to the corresponding target aggregates. These rank-sized certificates cheaply reject a basis assignment before the O(n * rank) row-membership pass.
- Source subsets come from a fixed rank-sized basis, but target subsets range over the entire 49,861-row configuration. Bound both caches: the target search can visit arbitrarily many distinct subsets before finding a witness, and an unbounded dictionary would retain every failed branch's tuple keys and Smith factors.
- Smith data depend on the selected row subset, not its order. Cache proper partial spans; full-rank leaves instead receive the complete integral transporter certificate.
- Each stabilizer generator's integral row action, x -> x * action, retained beside it so its permutation of the rays is one product.
- Lorentzian.g:660-696 supplies the target automorphism group to integral transporter search. A certified target subgroup suffices here: composing a witness with a target automorphism preserves its existence. Its pointwise stabilizer fixes all assigned images, so one next-image representative per orbit is sufficient.
- Reuse the row-position maps built with the invariant data. This avoids a separate set for distinctness followed by another full row-key dictionary here. Stabilizers use source positions; ordinary large-cell transporters use target positions.
- Seed the exact stabilizer subgroup with integral reflections in the ambient basis vectors whenever they preserve this complete configuration. Each candidate is certified against the Gram form and every ray; since the action is injective and the row universe is finite of the same size, successful membership for every row proves exact set preservation. These seeds are valid subgroup elements, so the later pointwise-stabilizer quotient search remains complete while often starting with a substantial part of the visible root-system symmetry already generated.
- Basis transpositions are another cheap family of exact integral isometries. The row/column equality test avoids constructing a matrix unless the transposition preserves every Gram entry.
- Retain the full integral subgroup of the source's GRP2, certified on the complete configuration. This group contains every cheap seed.
- Construct the initial generated subgroup once, after all exact seed candidates have been certified. Rebuilding a degree-n permutation subgroup for each of the rank basis reflections repeats the same expensive Schreier setup on the 49,861-ray A7 configuration without changing its generated subgroup. The empty generating family acts trivially. In that case constructing a degree-n GAP group (and its point stabilizers) has no mathematical effect on the image search. Delay that construction until there is a nonidentity certified action.
- Pointwise stabilizers depend only on the generated subgroup version and the set of already assigned target positions. Reusing them across sibling search nodes avoids rebuilding the same GAP stabilizer chain.
- AutomorphismPolytope.g:240-256 supplies both Qinv and LorMat to configuration isomorphism. Retain both forms in each joint prefix signature; their common determinant scaling was fixed above.
- A direct all-image query after the cell stabilizer was cached must not replace the row actions associated with its retained (possibly Schreier-reduced) generating family.

## `LorentzianPerfectLocalBackend.cell_transporter.backtrack`

- det(action) = det(target_basis)/det(source_basis), so the preceding equality of absolute determinants already proves unimodularity once the rational action is integral.
- The exact row-position map certifies equality of the full row multiset without allocating another Counter or a second full n-by-r matrix at every completed basis assignment. Keep transformed rows bounded.
- The identity action contributes no stabilizer generator. In particular, a cell with trivial stabilizer need not instantiate a degree-n permutation parent merely to certify identity.
- The row-sum equation has already proved this is the only possible image for forced_source. Choose it immediately; constructing the other large colour fibres first would discard the exact information just computed.
- The target neighbour partition depends on the image v alone, not on which source anchor k maps to v. Reuse it across distinct partial assignments. Packed unsigned arrays replace one Python set of boxed row indices per pairing fibre; on the frozen A7 configuration there are 49,861 indices per anchor, so frozenset-of-int storage dominates the actual exact pairing values by a large factor.
- A pairing fibre is often far smaller than the raw colour class. Start from that packed fibre rather than allocating a set for all 22k A7 isotropic rays.
- Let H be the subgroup already generated by exact integral witnesses. For a partial assignment a, its pointwise stabilizer H_a acts on the admissible next images. Composing a complete transporter with an element of H_a does not alter any previously assigned basis image. Therefore just one representative of each H_a-orbit of next images is needed to generate the full stabilizer together with H. H grows when a new witness is found. Recompute the orbit representatives when its generator count changes, so the search can reduce previously pending sibling branches too.
- A witness found in an earlier sibling can enlarge H. The current sibling list was fixed before that discovery, so recompute the H_a-orbit partition.
- Fixing an ordered tuple is precisely the intersection of its point stabilizers. One GAP OnTuples call replaces a chain of degree-n Schreier stabilizer computations.
- This is a necessary condition for any ambient isometry, including at intermediate nodes of the basis search.
- The Smith invariants of every partial span are preserved by a unimodular ambient transformation. This is an exact integral obstruction, not a cutoff on the finite search.
- At full rank the absolute determinant is the lattice index of the selected image basis. Reject a different index before constructing its Smith normal form or the rational transporter. This is precisely the determinant obstruction checked again at the completed leaf.
- The leaf performs the stronger complete certificate: integrality, unimodularity, Gram preservation and equality of the entire vector multiset. Smith forms at full rank are redundant after the determinant check, and can dominate the cost of each leaf.
- Extend signatures in basis-assignment order. Source and target use the same sequence of assigned pairs, so no sorting by source index is needed for this exact multiset comparison.
- The parent frame otherwise retains its 49,861-entry source signature counter throughout the recursive search. Rebuild it only if another sibling survives the exact filters.
- The chosen source rows are linearly independent. Every rational isometry preserves their rank, so dependent target rows cannot extend to a transporter. Check this exact obstruction before computing Smith invariants.
- Extend exact per-row signatures only after the cheaper rank and Smith obstructions have passed. The shared assignment order keeps source/target coordinates aligned.

## `LorentzianPerfectComplex._expand_traversal_once`

- LatticeDelaunays.g:125-145 selects the *smallest unprocessed* Delaunay cell by its number of vertices, breaking ties by insertion order. It does not expand the representatives in FIFO order.
- lorentzian_perfect.h:1433-1452 sends every cell to DualDescriptionRecordFullDim. POLY_Heuristics.h:320-328 chooses direct enumeration or adjacency decomposition from rank, incidence, group order and recursion depth inside orbit_representatives.
- Side-pairing witnesses are only queried for actual adjacencies, so retain the Schreier words for those facet orbits alone. Yielding one orbit at a time avoids keeping a second full decomposition alive while neighbors are constructed; boundary-face orbits are discarded.
- A boundary face has no adjacent perfect cell or side pairing.
- LatticeDelaunays.g:145-176 records one adjacency for each stabilizer orbit of facets, not an adjacency for every facet. The other facets are carried to the selected one by the cell stabilizer, whose generators are already retained separately. Recording every orbit member would replicate the same quotient edge and its side pairing, with an expensive polyhedral witness check for each copy.

## `LorentzianPerfectComplex.isometry_to`

- An integral isometry preserves the rank, inertia and determinant. Check these before either complex starts its potentially expensive perfect-domain enumeration; they are necessary even when the configuration hash happens to coincide.

## `_perfect_form_hash_key`

- The large-cell transporter needs exactly the same norm-only colour and Smith invariants as this traversal bucket. Reuse that backend's identity cache instead of constructing the dense row/covector matrices and computing both invariants a second time. The cache then also serves the subsequent stabilizer/transporter operation.
- The pinned loop counts each unordered pair once, without sorting or retaining an array of Python scalar objects. Bounded row blocks reduce the FLINT dispatch count while keeping the exact n-by-n Gram matrix unmaterialized.
- Row content and Gram-covector divisibility are linear-cost exact invariants. Their gcd reductions are cheap for fixed ambient rank; unlike the omitted off-diagonal histogram, they do not scale quadratically with the number of configuration vectors.

## `perfect_domain_traversal`

- Decode the frozen #33 historical selector at its sole entry point; the actual algorithm receives a mathematical norm locus.
- Construct each owned cone only when its facet incidences are processed. Eager construction runs Normaliz's complete support-hyperplane algorithm for every quotient cell before releasing any per-cell native temporaries. Keep the resulting owned cones for the later adjacency consumers.
- A supporting facet is the zero section of its defining covector. Reuse the source cell's H-presentation for every member of its stabilizer orbit instead of recomputing a V-to-H representation. Only quotient-adjacency representatives need stored normals. The traversal already carries exact Schreier words for every facet in each adjacency orbit, so retaining a covector for every orbit member is redundant O(number-of-facets * rank) owned data.
- Every quotient cell is represented in this same ambient lattice; reuse its canonical coordinate labels instead of rebuilding the identical generator tuple once per cell.
- The upstream Lorentzian perfect algorithm computes one facet per stabilizer orbit (lorentzian_perfect.h::f_adj); the Python traversal has already retained those exact orbit representatives and words. Keep compact incidence keys for duplicate validation, but retain covectors solely for representatives used by quotient adjacencies.
- The owned cone is already required and retained above. Re-querying Normaliz for raw facets would materialize a second complete H-list; reuse its exact minimized covectors while keeping incidence pairing blockwise, so no full facet-by-ray matrix is constructed.
- IndexedSymbolicFunctionSet.__getitem__ rebuilds this inverse on every call. Retain its owned unranking map once for the whole cell; Python slicing is not part of that indexed-family interface. The cone's stored H-presentation already is the minimized facet family. `facet_covectors()` constructs every facet cone merely to recover these same normals, which is prohibitively expensive on high-facet cells. Evaluate bounded blocks of exact covectors against the entire ray matrix. Constructing the full facet-by-rank H matrix before pairing retains another dense allocation proportional to the facet count. Build each coordinate block directly from its owned covectors.
- Delay the rank-by-ray transpose until a nonempty facet block is available; an empty H-presentation needs no ray matrix.
- Bind only the current covector block. Materialize only this bounded block through the owned unranking map, reusing its inverse instead of rebuilding it per covector. Every owned halfspace covector is primitive integral data in the lattice dual, so exact incidence needs no QQ coercion.
- Enumerate the row directly rather than allocating a list of all nonincident positions; dense facet complements can make that list large. The temporary row view is consumed inline.
- Boundary facets have no side-pairing orbit retained by the quotient traversal. Keep only their compact keys; all nonboundary keys are already owned by Schreier orbits.
- Release the completed dense pairing block before the next one. Drop the tuple as well: assignment to the next block would otherwise build its replacement while this previous block is still referenced, briefly doubling peak slice memory.
- Release the transposed configuration and covector iterator after the final incidence block, before adjacency construction begins. The loop deletes ``covector_block`` on every nonempty iteration; deleting it again here raises UnboundLocalError on every nonempty H-presentation. ``pairing_block`` is likewise already unbound.
- Do not retain a second full set of every facet key: the quotient traversal already owns every nonboundary orbit key. Only boundary facets need a separate retained set for the later completeness test.
- Containment checks need a target's H-coordinate matrix only while one adjacency is certified. Keeping one dense matrix per quotient cell duplicates every owned cone's H-presentation across the whole traversal. Retain only the most recently requested target matrix.
- The GAP quotient (LatticeDelaunays.g:147-171) retains only one edge per facet orbit.  The preamble's complete domain object also requires a witness for each actual facet.  Recover those witnesses using the Schreier transversal already computed for this orbit.
- Pivot columns of the transpose select independent original rows in one exact elimination, instead of recomputing rank for every candidate prefix of the extreme-ray family.
- In row coordinates g(v)=vM. A covector column a cutting out a>=0 on the target becomes M^{-1}a on its image. Since g is integral unimodular, the transformed H-data remain integral. This exact transformation avoids a new V-to-H conversion for every member of a facet-stabilizer orbit.
- In row coordinates, symmetry * transporter acts by the product M_transporter M_symmetry. The compact Schreier word determines the exact integral action on the selected basis; check a nontrivial Schreier element in each orbit against the owned map.
- The Schreier word determines the exact action matrix. Defer the owned categorical isometry until a caller requests the side pairing, rather than constructing one for every orbit facet.
- The Schreier orbit records the exact source facet incidence; its cached supporting covector cuts out that face.
- The stored normal belongs to the orbit representative. Transport it to this Schreier facet using the same exact row action that transports its ray basis: for x -> xM, covectors transform by M^{-1}. This is why only representative normals need be retained.
- Membership in this dictionary is itself the exact incidence certificate: its keys were computed by evaluating every stored H-covector on every extreme ray and checked to have codimension one above. Repeating that full ray scan for each Schreier member is quadratic in the number of facets and adds no information. Retain the exact extreme-ray incidence as the face certificate. The shared face cone is built below from the source's existing H-presentation and this facet's supporting covector.
- The target H-coordinate matrix is needed only while constructing and certifying adjacencies. Do not keep the final dense cache alive during stabilizer assembly and traversal-object construction.
- The index set is the actual cone objects, but their source cells are already known by identity. Searching the cone family with ``index`` invokes polyhedral equality repeatedly and can turn stabilizer assembly quadratic in the number of quotient cells.
- The generic traversal constructor checks completeness by materializing every facet as a categorical cone. That repeats expensive subobject construction even though the minimized H-presentation above already identifies every facet exactly by its extreme-ray incidence. Perform the same completeness test on those incidences, retaining the precise Lorentzian exception for totally isotropic exterior-boundary faces. Reuse the same exact all-position mask for every candidate in a cell.
- Boundary facets have no quotient adjacency and therefore no retained normal, but their exact incidence keys must still participate in the completeness check. Keep this independent of the reduced normal map.
- Iterate incident positions directly from the compact key. The full incidence set is only needed on the error path.
- Only unmatched boundary candidates require a Gram certificate. Constructing the entire ray matrix duplicates the full A7 configuration when a much smaller selected-row matrix suffices. Total isotropy is a property of the span, so it suffices to check a basis of the incident rays, not every pair of the full facet. Exact minor checks find at most two independent rays, avoiding a quadratic number of Gram products for large facets.
- A non-null ray already disproves total isotropy of the facet span; no further incidence scan is required.
- With a nonzero first row, rank two is equivalent to some 2-by-2 minor being nonzero. Avoid a Sage rank computation for every incident ray of a potentially enormous facet.
- All constructor invariants have been checked above using exact incidence and Gram-matrix certificates, without constructing every face cone.

## `perfect_domain_traversal.neighbor_factory`

- Transport the target's minimized H-presentation by M^{-1} on covector columns (the row action is x -> xM). This expensive H-to-V conversion is deferred until a consumer actually asks for the concrete neighbor cone; the traversal certificate below needs only exact rays.

## `perfect_domain_traversal.common_face_factory`

- The facet is already given by this exact supporting covector. Intersect the existing H-presentation rather than converting its known rays through a fresh V/H polyhedron; every Schreier representative of this face shares the resulting owned cone.

## `MarkedCellOrbitAlgorithm.local_marks`

- Null vectors of a pointed cone in one closed Lorentzian sheet lie on its null extreme rays. The configuration need not consist of primitive generators; filter the actual cone's primitive rays by exact Gram square before constructing owned elements.

## `MarkedCellOrbitAlgorithm.transport_marks`

- The facet is the face of the source cone cut out by the normal of its rays' span, so a mark of the source cell lies on the facet exactly when it is orthogonal (in coordinates) to that normal.
- In row coordinates the transporter acts by x -> x * action.

## `MarkedCellOrbitAlgorithm._catalogue_certified_null_representatives`

- The two explicit representatives have different complete genus symbols. Check that they exhaust Sage's exact rank-11/determinant-3 positive-definite genus enumeration.

## `MarkedCellOrbitAlgorithm._timelike_global_orbits`

- The transporter carries the target representative onto the neighbour across the facet; in row coordinates g(x) = x * action.

## `_CellFaces.__init__`

- The cell already owns the exact primitive integer ray rows. Keep their order directly instead of materializing 49,861 lattice elements and immediately extracting the same coordinates again.
- Consume the exact H-family without forcing construction of an owned cone for large configurations. The iterator uses Normaliz's native support covectors in that case; smaller cells reuse the owned cone. The interior is needed only to certify the orientation of each support covector. Sum the original integer tuples by coordinate, avoiding a second pass through 49,861 Sage vector additions.
- Compute exact facet-to-ray incidences in bounded matrix blocks. The scalar Python loop performs one exact dot product per ray and facet; A7 has 49,861 rays, so batching Sage's exact matrix product avoids millions of Python-level pairing calls without retaining the full facet-by-ray pairing matrix. Both the primitive rays and primitive integral dual covectors have integer coordinates. Keep this incidence product over ZZ so Sage's exact integer matrix backend can use its optimized integer kernels instead of doing rational arithmetic for a zero/nonzero test.
- The cell group is built with the maintained owned constructor: a subgroup of the symmetric group on the extreme rays, generated by the row permutations of the configuration. The GAP handle is *derived* from it rather than built beside it, and it is retained only for the two consumers that still need an engine object -- the frozen facet guard, and `classify` below, whose tuple-set orbit decision needs an orbit relation the owned layer does not offer yet.

## `_CellFaces.mark`

- Begin with the smallest tight facet incidence. Intersecting large facet sets first needlessly copies many more ray indices at every step of the mark-chain descent.

## `_simplicial_vectors_of_square`

- Search the timelike rays first: a null ray's coefficient raises the square only once a positively paired coefficient is nonzero.
- A simplicial face contained in a null ray has identically zero quadratic form. It contributes no positive-norm marks, regardless of the ambient lattice's signature. In particular, choosing the sign from the zero pairing matrix would be mathematically invalid.
- A positive-norm vector involving this null ray must have a nonzero coefficient on at least one positively paired ray. Zero pairings with other rays impose no constraint; they must not be used as the minimum positive pairing.
- Residues of L modulo the ray span: with S = U R V, the rows of V^{-1} form a basis W of L with sum Z r_i = sum s_i Z W_i.
- D c = representative * adj(R) (up to the sign of det R); its residues mod D are the scaled coefficients of the class.

## `_simplicial_vectors_of_square.search`

- The square is a polynomial of degree at most two in the last step t: D^2 q = square + 2 D t p + D^2 t^2 b, with p = (bC)_last and b = b_last,last. Solve it for t >= 0.
- D^2 q(C + D e_i) = D^2 q(C) + 2 D (bC)_i + D^2 b_ii.

## `_coordinate_row`

- A preamble scalar belongs to its own coefficient ring, not Sage's ZZ/QQ parents.  Cross the private engine boundary by exact rational components; Sage's coercion discovery cannot convert those categorical scalars.

## `_fixed_distance_coordinate_solutions.enumerate_coordinate`

- At the innermost coordinate the remaining equation is exactly D_0 (z-center)^2 = remaining. Solve it directly instead of traversing every integer in the enclosing interval; this is the distinction between a fixed-distance sphere and an at-most-distance ellipsoid enumeration.

## `_ambient_element`

- Each nonzero engine coordinate is raised once into the owned integers.

## `_pinned_diagonalize_symmetric_matrix`

- PositivitySymmetricMatrices.g:27-35 uses GAP NullspaceMat via NullspaceReduction; preserve that row order for the positive-vector diagonalization just as in GetSomeNegativeVector.

## `_source_integral_vector_allmeth_v2`

- Positivity.h:171-187 and :335-342. These floating eigen-directions are an optimization only; the exact diagonal iterators above are still the guaranteed terminating search. Test the exact integral quadratic value before accepting any eigen-direction approximation.
- The optional floating branch must not admit NaN or infinite steps into ApproxIterator.
- This branch only accelerates the exact search. Overflow or failure in the floating eigensolver must not disable its exact directions.

## `_source_remove_fraction_vector`

- Fractions.g:46-48 returns the zero vector unchanged with multiplier 1.

## `_source_integral_vector_allmeth`

- ComputeReductionIndefinite already returned the exact reduced pair used by the source fallback; do not run IndefiniteReduction again.

## `_source_positive_search_best`

- The source increments this counter and returns immediately at 500, so 500 is a terminal state, never an input to another transition.

## `_source_indefinite_short_positive_vector`

- Positivity.h:614-624 takes the *integral* positive witness of the perturbed Gram matrix from GetIntegralPositiveVector_allmeth.  Its V2 approximation iterators are implemented above.  Calling the preamble's positive_vector instead silently substituted its different exact diagonalization algorithm for this source step.
- Positivity.h:660 resets at a strict factor of 1000.

## `_pinned_positive_gcd_dot`

- The pinned PositivityNormalizeGcdDot returns -V when gcd is zero as well as when it is negative; this matters for a singleton zero.

## `_dual_lll_ordered_solutions`

- Every recursive key is empty, so the stable sort is the identity.

## `_pinned_integer_covector_kernel`

- ComputeGCD_information deliberately leaves a singleton unchanged, including its sign; for two or more entries ComputePairGcd makes the gcd nonnegative. A rank-one covector therefore has this source-specific signed singleton contract even though its kernel is empty.

## `_PositiveVectorEnumerator.__init__`

- div(t) is gcd(b(t,e_i)) over the integral basis.  The exact Gram covector was just computed above, so use its coordinates directly instead of re-entering the generic categorical pairing iterator for the same finite gcd.
- Match the pinned ComputeGcdDot/PositivityNormalizeGcdDot coefficient recurrence exactly: a different valid Bezout partner changes the affine CVP center and therefore the first candidate used by flipping.
- lorentzian_perfect.h calls NullspaceIntVect, not GAP's NullspaceIntMat. Reproduce the pinned C++ Euclidean-gcd transform: the resulting saturated basis has a source-defined row order that determines subsequent LLL and recursive CVP enumeration order.
- A rank-correct integral kernel can still span a proper finite-index sublattice. The pinned NullspaceIntMat/NullspaceIntVect contract is a saturated Z-kernel; check its Smith factors before any basis reduction.
- The pinned C++ consumer immediately applies SublatticeBasisReduction to NullspaceIntVect's ordered kernel basis. Its alternating direct/ dual LLL and strict ambient-L1 stopping rule control the subsequent CVP.
- Lorentzian.g:337-343 defines GramMat = -Ubasis*LorMat*Ubasis^T, the positive-definite form used by ClosestAtDistanceVallentinProgram.
- Both pinned consumers have the same semantic CVP center. C++ forms eTrans = alpha*eVect-eBasSol = w and passes its coordinates directly; the older GAP wrapper forms -w and negates eSol at its call boundary. Here target_coordinates solves Ubasis^T*w = alpha*t-h, so retain +w.
- The rational field's selected engine is Sage QQ for this integral lattice leaf. Retain these private arithmetic coordinates locally; only the resulting coefficients are raised back into the owned ring.

## `_PositiveVectorEnumerator.vectors`

- The source tests TotalListSol after every multiplier.  Earlier shells are empty whenever this is the first successful test.

## `_PositiveVectorEnumerator.vectors_at_multiplier`

- The coordinate CVP engine reads exact rational carriers directly (its private lowering contract), so the scaled target and bound stay engine rationals instead of being raised and lowered again.
- Keep the same exact coordinate Gram, target, and squared-distance bound as close_vectors. Both modes use the exact rational dual-LLL recursions. In particular, total mode must not depend on PARI qfcvp's documented floating-point input-size limitation: an overflow-free return is not an exact-completeness certificate over the source's unbounded integral input domain. The recursion stays at coordinate level without allocating owned lattice vectors or indexed families.
- The pinned solver.fixed_dist_vectors branch enumerates the exact sphere, not the full ellipsoid followed by a norm filter. Keep its recursive coordinate order by applying the same dual- LLL ordering key used for the at-most-distance branch.
- CVPSolver's dual-LLL map gives recursive coordinates y=P*x; the shared key follows computeIt_Gen_Kernel's outer-to-inner order.

## `_PositiveVectorEnumerator._ambient_vectors`

- Lorentzian.g:375-385 reconstructs eBasSol + eSolA*Ubasis and checks its exact norm and pairing. Homogeneous coordinate rows (1, eSolA) apply that same affine map in native matrix blocks; candidate order and every individual certificate are retained.
- Exact row sums of Sage's Hadamard product give diag(R*G*R^t).
- The independent Gram computation certifies the returned CVP distance as well as nonnegativity of the norm.
- Keep the exact CVP backend's enumeration order. The pinned LATT_near/FindAtMostDistVectors path orders through its LLL-reduced basis and recursive coordinate bounds, not by norm; the first row is consumed by LORENTZ_Kernel_Flipping, so norm sorting is not a source-faithful substitute for that ordering.

## `_search_initial_vectors`

- The source initializes MaxScal to q(t) for its integral direction t. Compute that norm directly on the exact primitive integral row instead of recovering it from q(direction) and the fraction-clearing multiplier.
- Each failed bound has already exhausted every multiplier up to its maximum.  Increasing the bound cannot change those exact shells; resume at the first previously unexamined multiplier instead of repeatedly scanning the same empty prefix. Termination (Lorentzian.g:400-421, LORENTZ_SearchInitialVectorOpt). The enumerator accepts only t with q(t) > 0, and scaled_max starts at q(t) for the primitive t, so scaled_max > 0; the loop only increases it. Thus the scaled_max <= 0 guards here are unreachable invariants. With NONNEGATIVE_SQUARES, t itself lies in the fibre of multiplier q(t)/d <= scaled_max/d, so the first pass returns. With ZERO_SQUARES the lattice is isotropic (checked above): a primitive isotropic v has b(v, t) != 0, since t^perp is definite, so -v or v pairs positively with t, and the loop returns once scaled_max >= b(v, t).
- Lorentzian.g:411–423 increases the integral MaxScal by one, rather than exponentially expanding the search interval. The enumerator's scaled bound is the sole state used to compute the next multiplier; do not maintain a second, now-unused unscaled bound here.

## `_upper_bound`

- Lorentzian.g:778-790. Termination: f(s) = A + 2Bs + Cs^2 with A = base_square > 0 and C = direction_square < 0, both checked above. The roots of f are real, and f(s) < 0 for every s > s+, the larger root. The doubling of s from 1 passes s+ after finitely many steps.
- Lorentzian.g:721-728 (GetRationalIsotropyVectors): a negative discriminant contradicts signature (1,1); an irrational root gives none.
- Lorentzian.g:823-831: a returned upper bound must lie on or outside the positive cone. A smaller affine-constant bound is not silently accepted as an admissible cone exit.

## `_pinned_nullspace_matrix`

- NullspaceMat returns left-kernel vectors of length nrows, so the left kernel of a 0-by-n matrix has the empty 0-by-0 row basis.

## `_source_some_negative_vector`

- Preserve the pinned GAP NullspaceMat basis order: its row normalization controls the source diagonalizer and the subsequent negative-vector scan.
- Fractions.g:138-148, NearestInteger rounds ties toward +infinity.

## `_negative_direction_in_span`

- Lorentzian.g:1099-1139 and lorentzian_perfect.h:840-923 use exactly this deterministic negative vector. Do not also try its negation: the source treats a rejection of the produced orientation as the forbidden isotropic boundary and perturbs the span instead of flipping the ray.
- Lorentzian.g:1136-1139 and lorentzian_perfect.h:866-923: retry with a random integral perturbation of the span until GetUpperBound succeeds.

## `_kernel_flipping`

- Lorentzian.g:853-860. Both affine normals annihilate the critical configuration and are independent. Those are hypotheses of the one-parameter wall crossing, not optional diagnostics.
- Lorentzian.g:918 evaluates the shortest shell at the trial normal.
- GAP IsSubset(A, B) means B is contained in A (GAP Reference 30.5-1). Lorentzian.g:922-924 rejects a proper subset of the critical shell.
- Lorentzian.g:924-930, EXIT 1: the shell contains CritSet.
- Lorentzian.g:922-930 enters the second scheme when the shell does not contain CritSet. Do not add a transversality prefilter here: the pinned algorithm selects ListTotal[1] verbatim in scheme two.
- Lorentzian.g:952 selects ListTotal[1] verbatim. Preserve the enumerator's first result; do not substitute a norm-based ordering.
- Lorentzian.g:959-966, EXIT 2: ListTotal contains CritSet together with the single vector selected above.
