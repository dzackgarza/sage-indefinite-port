# Data Sources and Provenance

This document records the exact provenance, source files, authors, publications, and extraction methods for every dataset in [`tests/fixtures/`](./).

* * *

## Datasets

### 87 Numerical Enriques Polarizations

- **File**: `tests/fixtures/enriques_87_polarizations.json`

- **Primary Source**: Mathieu Dutour Sikirić and Klaus Hulek, *Moduli of polarised Enriques surfaces — computational aspects*, J. London Math. Soc. 2024, [arXiv:2302.01679](https://arxiv.org/abs/2302.01679), Tables `table_subgroups1` and `table_subgroups2`; vendored at `references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex`.

- **Extraction**: `uv run references/extract/dh23_polarizations.py` parses both tables from the vendored TeX. Each record carries the TeX line it came from.

- **Content**: for each of the 87 conjugacy classes of groups $\Gamma_h$: the set $S$ of chamber walls containing $h$ (as printed, and as root labels in `walls`; a bar means the complement, lines 686-688), $\#S$ (`subsets_in_class`: how many subsets define the same class), $|\bar\Gamma_h|$, the isotropic line, plane and flag counts $\#I_1, \#I_2, \#I_{12}$, the degree of the smallest realization $h_{\min}$, and $\phi(h_{\min})$.

- **Derived polarization**: $\Gamma_h^+$ depends only on $S$ (proof of Theorem `teo:87groups`). Each record carries $h_S$ (`face_polarization`, coordinates of `e10_fundamental_domain.json`): the sum of the extreme rays $g_i$ whose one non-containing wall is outside $S$. The script asserts the chamber is simplicial, that $h_S$ is orthogonal to exactly the roots in $S$, that $h_S^2 \ge h_{\min}^2$, and that $h_\emptyset$ is the Weyl vector of norm 1240.

- **Check**: the script asserts cases 1–87 in order and that case 87 has 528 lines and 24242 planes, which the paper also states independently in its text (lines 1168–1170).

### Orbits of Primitive Vectors of Norm 2..72 in U + E8(-1)

- **File**: `tests/fixtures/enriques_polarization_orbits.json`

- **Source**: Dutour Sikirić–Hulek, arXiv:2302.01679, Table `ListNumberPolarizationsModuli`, vendored TeX. For each $2d = 2, \dots, 72$ the table gives $\#h$, the number of orbits of primitive vectors $h$ with $h^2 = 2d$ in $\mathrm{Num}(S) \cong U \oplus E_8(-1)$. The paper notes these agree with the CDGK appendix. It also gives the number of conjugacy classes of the groups $\bar\Gamma_h$, and cumulative counts for both.

- **Extraction**: `uv run references/extract/dh23_norm_orbits.py`. It checks that $2d = 2g-2$, that the cumulative row is the running sum of $\#h$ (ending at 312), and that $\#\bar\Gamma_h \le \#h$.

### O(E10)-Orbits of Primitive Vectors with Stabilizer Indices (Brandhorst–González-Alonso)

- **File**: `tests/fixtures/e10_vector_orbits.json`

- **Source**: Brandhorst–González-Alonso, arXiv:2408.00306, Appendix Table `table1` (vendored TeX; computed by the authors with OSCAR). $E_{10}$ is the even unimodular lattice of signature (1,9), $U \oplus E_8(-1)$. For $h^2 \in \{0, 2, \dots, 10\}$ the table gives the orbits by $\phi(h)$ and the index of the image of $O(E_{10}, h)$ in $O(E_{10}\otimes\mathbb F_2)$.

- **Cross-checks** (asserted by the extraction):
  - the orbit counts 1, 2, 2, 2, 3 for $h^2 = 2..10$ match Dutour Sikirić–Hulek's $\#h$;
  - the $h^2 = 0$ index $17\cdot31 = 527$ matches the length-527 isotropic orbit in Dutour Sikirić–Hulek.

- **Extraction**: `uv run references/extract/bga_e10_orbits.py`.

### U + E8(-1): Weyl Chamber, Extreme Rays and Orbit Representatives

- **File**: `tests/fixtures/e10_fundamental_domain.json`

- **Source**: Dutour Sikirić–Hulek, arXiv:2302.01679, section 3 (vendored TeX). It gives:
  - the Gram matrix $G$ of $U \oplus E_8(-1)$ (equation `equ:G`) and the ten simple roots $r_{-1}, \dots, r_8$ of a Weyl chamber;
  - the chamber's extreme rays $g_1, \dots, g_{10}$, a $\mathbb Z$-basis, with their Gram matrix $W$ (equation `equ:W`);
  - $O(U\oplus E_8(-1)) = W(U\oplus E_8(-1))$, and Weyl vector norm 1240;
  - Table `ListVectorsNormAtMost30`: representatives of every orbit of primitive vectors of norm $\le 30$, grouped by the conjugacy class of $\bar\Gamma_h$.

- **Checks** (asserted by the extraction):
  - $W = g\,G\,g^T$;
  - every simple root has norm $-2$, and distinct roots pair non-negatively;
  - every one of the 61 representatives has the norm of its degree;
  - the number of representatives per degree equals $\#h$ from `ListNumberPolarizationsModuli`.

- **Extraction**: `uv run references/extract/dh23_e10_domain.py`.

### Unpolarized Enriques Boundary Strata and Stabilizers

- **File**: `tests/fixtures/unpolarized_enriques.json`

- **Primary Source**: Dutour Sikirić & Hulek, arXiv:2302.01679, subsection "The Tits building" (vendored TeX `references/vendor/arxiv/2302.01679/Enriques_compu_rev.tex`, lines 1159–1170), and Table `table_subgroups2` case 87 (line 814) for the flag count.

- **Extraction**: `uv run references/extract/dh23_unpolarized.py` builds $N = U \oplus U(2) \oplus E_8(-2)$, takes the representatives from the text, and asserts $\det N = 1024$ and that every line and plane representative is totally isotropic.

- **Content**:

  - Gram matrix of $N$, with $(e_1, e_2)$ and $(e_3, e_4)$ the standard bases of $U$ and $U(2)$.

  - Isotropic line representatives $\mathbb{Z}e_1$, $\mathbb{Z}e_3$, with discriminant-image stabilizer indices 1 and 527.

  - Isotropic plane representatives $\mathbb{Z}e_1 + \mathbb{Z}e_3$ and $\mathbb{Z}(2e_1 + 2e_2 + w) + \mathbb{Z}e_3$, with indices 527 and 23715. Here $w = \alpha_0 + \alpha_2$ has norm 4 in $E_8$, i.e. $w^2 = -8$ in $E_8(-2)$, as the paper requires.

  - The stable group $\widetilde O^+(N)$ has 528 lines and 24242 planes (text) and 72199 flags (table).

  - `discriminant_image`: $D(N) \cong \mathbb F_2^{10}$, $O(D(N)) \cong O^+(\mathbb F_2^{10})$ of order $2^{21}\cdot3^5\cdot5^2\cdot7\cdot17\cdot31$ (lines 332-336), and $O(N)\to O(D(N))$ is surjective (line 481). The script asserts both statements on their lines.

### 8,821 Reflective Lorentzian Forms and Their Isotropy

- **Files**: `tests/fixtures/reflective_forms_8821.json`, `tests/fixtures/isotropic_cases_8821.json`

- **Upstream**: `references/vendor/polyhedral_common@1592b246/CI_tests/20_Reflective/ListReflect` (Gram matrix and number of simple roots) and `references/vendor/polyhedral_common@1592b246/CI_tests/DATA/IsotropicCases` (whether an isotropic vector exists), the same 8,821 lattices in the same order; the script asserts the pairing row by row.

- **Note**: the rank-3 part is Allcock's classification of reflective Lorentzian lattices of rank 3 (vendored separately with its explicit simple roots under `references/vendor/GeometryDatabase_Rank3_Lorentzian_lattices@63a9067a/`).

- These are the reference implementation's own recorded outputs (polyhedral_common, Mathieu Dutour Sikirić); agreement with them is acceptance for this port. Extracted by `references/extract/polyhedral_common_ci.py` (run under Sage's Python; GAP literals are evaluated with libgap). Each record cites its vendored file and index.

### Allcock's Reflective Lorentzian Lattices of Rank 3

- **File**: `tests/fixtures/allcock_rank3_reflective.json`

- **Source**: Allcock's classification of the reflective Lorentzian lattices of rank 3 (arXiv:1010.0486, 1111.1264, both vendored), as published in `references/vendor/GeometryDatabase_Rank3_Lorentzian_lattices@63a9067a/RK3_all`. It has 8,595 lattices, each with its elementary divisors, explicit simple roots and Weyl-group id. The convention is signature (2,1) with roots of positive norm, the same as `ListReflect`.

- **Extraction**: `uv run references/extract/allcock_rank3.py`. It asserts that every simple root has positive norm and gives an integral reflection. It also checks that every Gram matrix appears in `reflective_forms_8821.json` with the same number of simple roots, which confirms that `ListReflect`'s rank-3 part is exactly this classification.

### Generators of the Negative-Cone Sheet Stabilizer for a det -155 Lattice (Mertens)

- **File**: `tests/fixtures/mertens_generators.json`

- **Source**: Mertens, arXiv:1303.3478, Example `exComplete` (vendored TeX). For
  $A = \begin{pmatrix}-1&-3&-1\\-3&14&8\\-1&8&11\end{pmatrix}$ (det $-155$, signature (2,1)) the paper lists the stabilizers of its 9 $D$-perfect points (4 nontrivial) and 16 connecting elements. By its theorem (line 176), they generate $\Omega$, the stabilizer of a component of the **negative-norm** cone $\{v:vAv^T<0\}$ (source lines 259–269). Consequently $O(L)=\langle\Omega,-I\rangle$, but **$\Omega\ne L.O_\mathrm{plus}$** under the preamble's definition $O_\mathrm{plus}(L)=\ker\operatorname{sn}_{-b/2,\mathbb R}$: the published connecting element $c_{1,1}$ is reflection in $v=(30,-5,10)$ with $b(v,v)=50>0$, hence real-spinor sign $-1$, whereas $e_1$ and $e_1c_{1,1}$ have square $-1$ and mutual pairing $-26<0$, so $c_{1,1}$ preserves the negative-cone sheet. Conflating those distinct index-two groups would invalidate integral group-generation tests.

- **Note**: the $D$-perfect points and neighbour counts are Mertens's construction. They are recorded as published, not as this port's perfect-domain counts.

- **Extraction**: `uv run references/extract/mertens_example.py`. It asserts that all 20 matrices are in $GL_3(\mathbb Z)$ and satisfy $gAg^T = A$, and checks the signature from the leading minors.

### 145 Lorentzian Equivalence Instances

- **File**: `tests/fixtures/lorentzian_equivalence_145.json`

- **Upstream**: `references/vendor/polyhedral_common@1592b246/CI_tests/28B_LorentzianPerfStabEqui/TestCasesEqui.tar.gz` (extracted copy under `x/TestCasesEqui/`, checked against the archive). 145 pairs (`mat1`, `mat2`) of rank 10, signature (1,9), each with a recorded transporter; the script asserts `witness * mat1 * witness^T == mat2` for all 145.

- These are the reference implementation's own recorded outputs (polyhedral_common, Mathieu Dutour Sikirić); agreement with them is acceptance for this port. Extracted by `references/extract/polyhedral_common_ci.py` (run under Sage's Python; GAP literals are evaluated with libgap). Each record cites its vendored file and index.

### Lorentzian Stabilizer Generators

- **File**: `tests/fixtures/lorentzian_stabilizers_cases.json`

- **Upstream**: `references/vendor/polyhedral_common@1592b246/CI_tests/28B_LorentzianPerfStabEqui/TestCasesStab.tar.gz` (extracted under `x/TestCasesStab/`): 3 rank-10 lattices with generator sets of 15, 30 and 14 matrices; the script asserts every generator preserves its form.

- These are the reference implementation's own recorded outputs (polyhedral_common, Mathieu Dutour Sikirić); agreement with them is acceptance for this port. Extracted by `references/extract/polyhedral_common_ci.py` (run under Sage's Python; GAP literals are evaluated with libgap). Each record cites its vendored file and index.

### 103 Root Systems of Reflective Forms

- **File**: `tests/fixtures/root_systems_103.json`

- **Upstream**: `references/vendor/polyhedral_common@1592b246/CI_tests/01_RatIntAutomorphy/ListSimpleRootSystem_4_56_X_5_47`, the simple roots of the rank-4 (56) and rank-5 (47) entries of `ListReflect`, in the same order. Each record now carries its Gram matrix from `ListReflect`; the script asserts the root count matches `n_simple` and that every root defines an integral reflection.

- These are the reference implementation's own recorded outputs (polyhedral_common, Mathieu Dutour Sikirić); agreement with them is acceptance for this port. Extracted by `references/extract/polyhedral_common_ci.py` (run under Sage's Python; GAP literals are evaluated with libgap). Each record cites its vendored file and index.

### Classified Simplices (Dimensions 5, 6, 7)

- **File**: `tests/fixtures/classification_simplices.json`

- **Upstream**: `references/vendor/polyhedral_common@1592b246/CI_tests/DATA/ClassificationSimplices{5,6,7}`: 16 simplices (2 in dimension 5, 3 in 6, 11 in 7), the inputs of `01_RatIntAutomorphy/ProcessExamples.g`. Upstream records no outputs for them; its check is exact and mathematical (the double cosets partition the rational group: disjoint, sizes summing to its order).

- Extracted by `references/extract/polyhedral_common_ci.py`; each record cites its vendored file.

### 18 Finite Double-Coset Instances

- **File**: `tests/fixtures/double_coset_cases.json`

- **Upstream**: `references/vendor/polyhedral_common@1592b246/CI_tests/DoubleCosets/DBL/`: 18 inputs (degrees 55–96). Each file holds two permutation groups (0-based points) and a set of 0/1 vectors; the two group orders and the vector count are encoded only in the filename. The script parses each file exactly and assigns `group_g` (the big group) and `group_h` (the subgroup) by computing both orders with libgap and matching the filename. The previous fixture had the two groups swapped in all 18 cases.

- **Recorded outputs**: none. Acceptance uses the mathematical identities of a double-coset decomposition (disjoint union, sizes summing to the group order).

- Extracted by `references/extract/polyhedral_common_ci.py`; each record cites its vendored file.

### 40 Lorentzian Perfect Domain Forms

- **File**: `tests/fixtures/lorentzian_perfect_domains.json`

- **Upstream**: `references/vendor/polyhedral_common@1592b246/CI_tests/28B_LorentzianPerfStabEqui/Result_Enumeration`: for 40 lattices of ranks 3–6, the exact number of perfect-domain orbits in the "isotropic" and "total" modes.

- These are the reference implementation's own recorded outputs (polyhedral_common, Mathieu Dutour Sikirić); agreement with them is acceptance for this port. Extracted by `references/extract/polyhedral_common_ci.py` (run under Sage's Python; GAP literals are evaluated with libgap). Each record cites its vendored file and index.

### K3 Lattice and Degree-2 / Degree-4 K3 Baily–Borel Boundaries

- **File**: `tests/fixtures/k3_modular_strata.json`

- **Sources** (vendored TeX; the extraction asserts that every transcribed label appears on the cited lines):

  - K3 lattice $3U \oplus 2E_8(-1)$: one orbit of primitive vectors per represented norm, by Eichler's criterion, Gritsenko–Hulek–Sankaran arXiv:1012.4155, Lemma `lem:eichler` (`references/vendor/arxiv/1012.4155/main.tex`).

  - Degree 2: four Type II curves meeting in one Type III point, with Type II root types $E_8+E_8+A_1$, $D_{16}+A_1$, $E_7+D_{10}$, $A_{17}$ (Scattone, *On the compactification of moduli spaces for algebraic K3 surfaces*, Mem. AMS 374, 1987: the opening of §6, which states the point and $h(k)$ curves for $D_k/O_-(L_k)$ with $h(1)=4$, $h(2)=9$; and (6.2.1)).

  - Degree 4: nine Type II curves with generalised types $A_{11}+E_6$, $A_1+A_1+A_{15}$, $D_8+D_8+\langle-4\rangle$, $D_{12}+D_5$, $D_{16}+\langle-4\rangle$, $E_7+E_7+A_3$, $E_8+E_8+\langle-4\rangle$, $E_8+D_9$, $D_{17}$ (Scattone §6.3).

  - The group: Scattone Proposition 5.4.7 and Corollary 5.4.8(2). For squarefree $k$, $E \mapsto E^\perp/E$ is a bijection from the $O(\Lambda_{2k})$-orbits of primitive isotropic planes onto $G(k)$, so there are $h(k)$ of them (`type_ii_correspondence`). The Type III point is stated for $O_-(L_k)$, not $O(\Lambda_{2k})$.

  - The Scattone classifications are independently reproduced in two committed scholarly sources: Alexeev–Engel–Thompson arXiv:1205.3144 (`ksba.tex`:256,263) gives the unique degree-2 cusp and four Type II labels; arXiv:2502.04301 (`main.tex`:274–296) states the isotropic-plane correspondence and gives the nine degree-4 generalized types. The extractor parses their actual TeX classifications and checks the class counts. It does not require the copyrighted local Scattone memoir. The memoir remains the cited original publication, not a distributed source file.

- **Extraction**: `uv run references/extract/k3_strata.py`. Degree-two summands use the provider order $E>D>A$, with decreasing rank within a letter. The established outer fixture order is retained by sorting on the pre-normalization lexicographic labels, rather than re-sorting the canonical labels.

- **Removed**: the "$2^{\omega(d)-1}$ zero-dimensional cusps" family attributed to Attwell-Duval. No source for it is vendored or known, and for squarefree $d$ the Eichler-criterion count is one cusp, which contradicts it. The previous degree-4 labels included $A_{17}$ and $D_{10}+E_7$ (degree-2 labels) and used $A_1$ where the classification has $\langle-4\rangle$.

### Conway–Sloane Same-Genus Ternary Pair (51a)/(51b)

- **File**: `tests/fixtures/conway_sloane_cases.json`

- **Primary Source**: J. H. Conway and N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, 3rd ed., Springer, 1999, Chapter 15, §11, equations (51a) and (51b): two inequivalent indefinite ternary forms of determinant $-128$ in the genus $\mathrm{I}_{2,1}(2 \times 64)$ of $\mathrm{diag}\{-1, 64, 2\}$, which has two spinor genera and hence two classes.

- **Extraction**: `uv run references/extract/conway_sloane_ternary.py` parses both displayed ternary matrices from the committed short mathematical-data transcription `references/source-data/conway_sloane_ch15_sec11_51ab.tex`. The transcription was checked against the local primary reading copy at Chapter 15, §11, equations (51a)/(51b) (local lines 12933–12942). It contains only the displayed matrices and factual genus/class annotations, not the copyrighted reading copy. The script asserts symmetry, determinant `-128`, signature `(2,1)` via the binary indefinite block, and the cited two-class statement; regeneration no longer depends on local unpublished files.

### Baily–Borel Boundaries of the D-Tower (Laza–O'Grady)

- **File**: `tests/fixtures/dtower_boundaries.json`

- **Source**: Laza–O'Grady, arXiv:1801.04845 (vendored TeX). $\Lambda_N = U^2 \oplus D_{N-2}$ with $D$ negative definite (line 625).

- **Group** (`gamma`): $\Gamma(N) = \Gamma_\xi = \{\phi \in O^+(\Lambda_N) : \phi(\xi) = \xi\}$ for a decoration $\xi \in A_{\Lambda_N}$ of square $1 \bmod 2\mathbb Z$, from Laza–O'Grady arXiv:1607.01324 (vendored; lines 619, 626, 698, 758), which LOG3 line 642 cites. The decoration is unique and $\Gamma(N) = O^+(\Lambda_N)$ unless $N \equiv 6 \bmod 8$, where $\Gamma(N)$ has index 3. The diagram `bbpicture` (lines 4629–4631) gives the Baily–Borel boundaries of $\mathcal F(9)$, $\mathcal F(10)$ and $\mathcal F(11)$:
  - $N=9$: 1 Type III point and 1 Type II curve ($D_7$), 1 incidence;
  - $N=10$: 2 points and 2 curves ($E_8$, $D_8$), 3 incidences;
  - $N=11$: 1 point and 2 curves ($E_8\oplus D_1$, $D_9$), 2 incidences.

- **Per-$N$ counts for $3 \le N \le 20$**, derived from stated results. Theorem `classifydn` lists the genus of $D_n$ for $n \le 18$. Theorem `bbtype2comp` says Type II components correspond to that genus for $n = N-2$, with three components for $D_{12}$ when $N = 14$; when $N \equiv 2 \pmod 8$ the even unimodular lattices of rank $N-2$ are added ($E_8$; $E_8^2$ and $D_{16}^+$, line 4460). Type III components number 1, or 2 when $N \equiv 2 \pmod 8$ (line 4391). The derivation is in the script.

- **Table `tabletype2`**: the eight Type II components of $\mathcal F(18)^*$, with their type (a/b), the dimensions of their pre-images in $\widehat{\mathcal F}$, and the matching quartic cases.

- **Cross-checks** (asserted):
  - the derived counts reproduce the $N = 9, 10, 11$ pictures;
  - $N = 18$ gives 8, the number of rows in `tabletype2`, and its six type-a labels are the genus of $D_{16}$;
  - $N = 19$ gives 9, the quartic K3 count in `k3_modular_strata.json`.

- **Extraction**: `uv run references/extract/laza_ogrady_dtower.py`. It asserts every label on its cited line.

### Orbits in I_{2,10} (Allcock)

- **File**: `tests/fixtures/allcock_i_2_10_orbits.json`

- **Source**: Allcock, math/9905166 (vendored TeX). The Enriques period lattice $\hat K \cong I_{2,10}$ (lines 177–179) and $\Gamma = \operatorname{Aut}\hat K$. Corollary 3: one orbit of norm $-1$ vectors. Corollary 4: two orbits of primitive isotropic vectors ($v^\perp/v \cong I_{1,9}$ or $II_{1,9}$) and two orbits of isotropic planes ($V^\perp/V \cong E_8(-1)$ or $I_{0,8}$).

- **Extraction**: `uv run references/extract/allcock_enriques_period.py`. It asserts every statement on its cited lines.

### Classical Enriques Polarization Indices

- **File**: `tests/fixtures/enriques_classical_indices.json`

- **Source**: Barth--Peters, *Automorphisms of Enriques Surfaces*, Invent. Math. **73** (1983), Theorem 3.9, p. 398 (author-hosted primary PDF `https://www-fourier.univ-grenoble-alpes.fr/~peters/Articles/pub11.pdf`), and Dutour Sikirić--Hulek, *Moduli of polarised Enriques surfaces — Computational aspects*, J. London Math. Soc. **109** (2024), §3.7.1 (`https://doi.org/10.1112/jlms.12828`). The vendored arXiv:2302.01679 prepublication TeX is independently checked for its mismatch. The final publication derives $[O^+(N):\Gamma_h]$ from counts of projective models for degrees 2 (Case 1), 6 (Case 4), and 10 (Case 7), and then $[\Gamma_h:\tilde O^+(N)] = |O^+(\mathbb F_2^{10})|/[O^+(N):\Gamma_h]$.

- **Resolved prepublication misprint**: the old arXiv TeX incorrectly gives degree-two index $2^7\cdot7\cdot31$ and also miscomputes its quotient. Barth--Peters's original Theorem 3.9 and Dutour Sikirić--Hulek's **final published version** both give the correct index $2^7\cdot17\cdot31$, with quotient $2^{14}\cdot3^5\cdot5^2\cdot7$ agreeing with Table 1. All three degree 2/6/10 records are now `consistent_with_table`; the degree-two record retains an explicit `prepublication_erratum` locator so that the old source discrepancy is not hidden or reused as an oracle.

- **Extraction**: `uv run references/extract/dh23_classical.py`.

### Dawes Tits Buildings and Index Chain

- **File**: `tests/fixtures/dawes_buildings.json`

- **Sources** (vendored TeX; the extraction asserts each fact on its cited lines). Dawes assumes root lattices negative definite (arXiv:2205.10601, line 158):

  - arXiv:2205.10601, section "Examples":
    - the stable orthogonal group of $2U \oplus A_2$ has a building with 1 point, 1 curve and 1 edge;
    - $O^+$ and the stable group of $2U \oplus \langle-2\rangle \oplus \langle-6\rangle$ share a building with 2 points, 2 curves and 3 edges;
    - the stable groups of $2U(2)\oplus A_2 \subset U\oplus U(2)\oplus A_2 \subset 2U\oplus A_2$ and $O^+(2U\oplus A_2)$ form a chain with indices 20, 27 and 2 (total 1080).

  - arXiv:2108.06236, Theorem `L2boundarythm`: for $L_2 = 2U\oplus\langle-2\rangle\oplus\langle-6\rangle$ and $\Gamma_2$, the boundary has 3 points, 2 curves and 4 incidences.

- **Figure `2u2a2building`** (arXiv:2205.10601, building of the stable orthogonal group of $2U(2)\oplus A_2$): transcribed from the TikZ source as a point-curve incidence graph (`incidence_graphs`). Black nodes are curves and white nodes are points. The outer circle joins consecutive nodes. Each `bend right=30` chord joins two points through one inner curve: the script evaluates the chord's Bezier midpoint and asserts it lies on exactly one inner node. Result: 6 points, 9 curves, 18 incidences, with every point on 3 curves and every curve through 2 points. Labels are the figure's.

- **Extraction**: `uv run references/extract/dawes_buildings.py`.

- **Replaced**: the previous fixture recorded no outputs, and its third lattice $U\oplus U(2)\oplus A_2$ was not a published example.

### Vinberg Roots, Discriminant Images and Isometry Groups (OSCAR)

- **File**: `tests/fixtures/oscar_lattice_oracles.json`

- **Sources**: OSCAR's own tests (an independent implementation), vendored at `references/vendor/Oscar.jl@d135b70b/test/`:

  - `NumberTheory/vinberg.jl`: four reflective lattices with their numbers of simple roots, plus 2 cusps for one case, 6 Coxeter-diagram edges for another, and the explicit roots of the test's chamber for a third.

  - `Groups/spinor_norms.jl`: 28 rank-3 lattices from the `from_sage` table (10 run in OSCAR's CI, 18 commented out there but still recorded). Each gives $|O(q_L)|$ and the orders of the images in $O(q_L)$ of $O(L)$ and of its real-spinor-norm subgroup. Two further cases have a recorded bijective image map.

  - `Groups/isometry_group.jl`: $|O(U)| = 4$, and a vector stabilizer of order 2.

  - Definite lattices from `Groups/isometry_group.jl`, in their own keys, since definite isometry groups are the research preamble's concern:
    - `definite_orthogonal_group_orders`: $|O(L)|$ for every lattice whose order the file records (34), including all 24 entries of the list `LL`/`orders` (OSCAR's CI runs entries 5-10; `run_in_oscar_ci` records which). The script asserts that L2 of line 59, whose order is written $696729600^2\cdot 2\cdot 2$, is `LL[1]` with the same order;
    - `definite_isometry_tests`: one recorded non-isometric pair (ranks 16 and 17) and one recorded isometric pair (rank 19);
    - `root_lattice_groups`: for $A_i$, $i=2,\dots,5$, the stable orthogonal group is $S_{i+1}$, the special orthogonal group is $S_{i+1}$ ($i$ odd) or $A_{i+1}\times C_2$ ($i$ even), and the special stable group is $A_{i+1}$;
    - `hecke_reduced_automorphism_group_orders`: Hecke's `reduced_automorphism_group_order` for $A_2$ (2) and $E_8$ (1), recorded under Hecke's name.

- **Extraction**: `references/extract/oscar_lattice_tests.py`, run under Sage's Python. It asserts each value on its source line, that every lattice in the indefinite keys is indefinite and every lattice in the definite keys is definite, and that explicit roots give integral reflections.

### Centralizers of Finite-Order Isometries (OSCAR)

- **File**: `tests/fixtures/isometry_centralizers.json`

- **Source**: OSCAR's own tests, an independent implementation, vendored at `references/vendor/Oscar.jl@d135b70b/test/NumberTheory/QuadFormAndIsom/` (`lattices_with_isometry.jl` and `enumeration.jl`, line ranges per record).

- **Content**:

  - Five indefinite lattices with an isometry of order 4, 5 or 6. For each, OSCAR records the order of the centralizer's image in $O(q_L)$ (72, 2, 96, 24192), or that the image is all of $O(q_L)$.

  - `definite_centralizer_cases`: the negative definite rank-8 lattice of `lattices_with_isometry.jl` lines 80-87, with an isometry of order 5 whose centralizer has image of order 600 in $O(q_L)$. Definite isometry groups are the research preamble's concern.

  - `definite_centralizer_cases` also holds $A_3$ with the identity (`lattices_with_isometry.jl` lines 28-36): the image of $O(A_3)$ in $O(q)$ has order 2.

  - Class counts from `enumeration.jl`: how many isomorphism classes of lattices with isometry $(L,f)$ OSCAR's enumeration returns, with the OSCAR call kept verbatim (its filter arguments are OSCAR's parameters) and every further `@test` on the result:
    - `lattice_class_counts`: $U\oplus E_8$ (order 30, 1 class), $5U$ (order 4, 5 classes, 3 with $\det$ of the 2-kernel lattice equal to 4), $4U$ (hermitian order 5: 3 classes, 2 with the extra argument 5), $2U$ (hermitian order 4: 1 class), and the rank-6 lattice of "Fix type condition" (order 14: 3 classes);
    - `hermitian_genus_class_counts`: classes specified by signature pairs and determinant (1, 3 and 8 classes);
    - `definite_class_counts`: $E_6$ and $E_8$ cases, including OSCAR's `admissible_triples` counts.
    - Not transcribed: the $A_4$ loop (lines 15-18) compares OSCAR's enumeration with OSCAR's own conjugacy classes and records no count.

  - For a signature-(1,9) genus, OSCAR records 11 classes of pairs $(L, f)$ with characteristic polynomial $(x-1)^4(x+1)^6$ (9 locally).

- **Extraction**: `references/extract/oscar_centralizers.py`, run under Sage's Python. It parses the Julia matrix literals mechanically and reads each recorded value from its `@test` line. It computes $B G B^T$ and the isometry in the lattice basis, and asserts integrality and form preservation. It splits the cases by computed signature and asserts that exactly the order-600 case is definite.

- **Replaced**: the previous `centralizer_involutions.json` held derived identities, not data.

### Indefinite Isometry Pairs (Hecke)

- **File**: `tests/fixtures/indefinite_isometry_pairs.json`

- **Source**: `references/vendor/Hecke.jl@e2ab5716/test/QuadForm/Quad/ZLatticeAutIso.jl`, testset "isometry testing" (lines 712–744):
  - $U(2)\oplus A_2$ with the recorded witness $u$;
  - $U$ against $U(2)$ (non-isometric);
  - a recorded isometric $3\times3$ pair.

- **Certificates** (checked by extraction independently of the port):
  - an explicitly recorded unimodular witness $W\,G_1\,W^T = G_2$;
  - or, for the non-isometric pair, different determinants.

- **Excluded unsourced expectations**: `Indefinite.jl@374a5ebb/test_gap.jl` (lines 34–52) contains matrix pairs `U_I3`, `U_E8`, and `U_2U_2I3` with all three equivalence switches set to `false`. They are inputs, **not upstream assertions of isometry**. The former extraction invented `isometric: true` by performing a separate Sage genus computation and incorrectly represented those three derived conclusions as upstream test oracles. They are not accepted here; a new independent mathematical source and review would be required.

- **Extraction**: `references/extract/isometry_pairs.py`, run under Sage's Python.

### Automorphisms of Indefinite Binary Forms (Hecke)

- **File**: `tests/fixtures/binary_form_automorphisms.json`

- **Source**: `references/vendor/Hecke.jl@e2ab5716/test/QuadForm/QuadBin.jl`, testset "Automormorphism group". Every form $ax^2+bxy+cy^2$ there is indefinite (lattice Gram $[[2a,b],[b,2c]]$). Three lists:
  - `explicit_generators`: four forms with Hecke's exact automorphism-group generators;
  - `generator_counts`: six forms where the test records only how many generators Hecke returns (`hecke_generator_count`). This is Hecke's output, not an invariant of the group;
  - `improper_automorphisms`: $3x^2+xy-3y^2$, which the test asserts is ambiguous (it has an automorphism of determinant $-1$).

- **Extraction**: `uv run references/extract/hecke_binary_forms.py`. It asserts each form is indefinite, that the testset holds exactly 4 + 6 + 1 cases, and finds the convention the explicit generators satisfy, $T^T G T = G$ for every generator.

### 6 Metamorphic Indefinite Forms

- **File**: `tests/fixtures/ci_indefinite_comp.json`

- **Upstream**: `references/vendor/polyhedral_common@1592b246/CI_tests/19_IndefiniteComp/AllTests.g` (`FullTest`), whose six families are built by upstream's `GetGramMatrixFromList` in `references/vendor/polyhedral_common@1592b246/CI_tests/common.g`. The script loads `common.g` into libgap and calls that function, so each Gram matrix is upstream's own (root lattices positive definite); signatures are computed from it. The previous fixture recorded invented signatures such as (2,4) for U+2U+A2, whose upstream Gram has signature (4,2).

- **Recorded outputs**: none; the upstream suite is metamorphic (stabilizer generators preserve the form, a random conjugate is found isometric, and vector, plane and flag orbit counts agree between a form and its conjugate).

- Extracted by `references/extract/polyhedral_common_ci.py`; each record cites its vendored file.
