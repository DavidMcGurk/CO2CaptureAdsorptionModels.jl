# audet2006: Mesh adaptive direct search (MADS): mesh and poll size parameters, their update, the frame and the extreme barrier

Status: draft

## 1. Source
The citation and DOI are authoritative: every reference in this spec resolves against the version of record they identify.

- Citation: C. Audet and J. E. Dennis, Jr., "Mesh adaptive direct search algorithms for constrained optimization", SIAM J. Optim. 17(1) (2006) 188–217.
- DOI: 10.1137/040603371 (printed on p. 188)
- Erratum: C. Audet, A. L. Custódio and J. E. Dennis, Jr., "Erratum: Mesh adaptive direct search algorithms for constrained optimization", SIAM J. Optim. 18(4) (2008) 1501–1503. DOI: 10.1137/060671267 (printed on p. 1501). Cited below as [erratum, p. n]. What it corrects is recorded in Sec. 12.1 (E1–E5) and is applied nowhere else in this spec.
- Supporting information: none.
- Local copies (not in git; `docs/papers/` is ignored): `docs/papers/Audet and Dennis, 2006 (paper).pdf` (33 PDF pages: the paper on PDF pages 1–30, then the erratum on PDF pages 31–33) and `docs/papers/Audet and Dennis, 2006 (correction).pdf` (the erratum alone, 3 PDF pages).

Page references use the journal's page numbers, with the PDF page of the paper file in brackets where useful: journal p. n of the paper is PDF page n − 187 (p. 188 [1] to p. 217 [30]); erratum pp. 1501–1503 are PDF pages 1–3 of the correction file and 31–33 of the paper file.

## 2. Scope
Short form. The MPC controller (`docs/plans/mpc-closed-loop-harness.md`, Sec. 2.3 "Search", work item W30, tests CL10 and CL24) calls NOMAD 4 through its C interface and sets its starting point, bounds, evaluation budget, initial and minimum mesh and frame sizes, poll direction type, block size, seed and output types. This paper is the source of the MADS framework NOMAD implements. Kept: the mesh and its size parameter (Definition 2.1, Eq. (2.1); Secs. 5.1–5.2), the poll size parameter (Eq. (2.2); Sec. 5.3), the frame (Definition 2.2; Sec. 5.4), the iteration in outline (Sec. 5.5), the extreme barrier $`f_\Omega`$, which an "EB" output would use (Sec. 5.6), the mesh and poll size rules of the paper's instance LTMADS (Sec. 5.7), opportunism and randomness (Secs. 9.1–9.2), the termination criteria the paper used (Sec. 9.3), the incumbent that the algorithm returns (Sec. 10.1), and every correction of the erratum (Sec. 12.1).

Not found in this paper (the scope asked for them):
- The progressive barrier: no constraint violation function $`h(x)`$, no barrier threshold $`h_{\max}`$, no infeasible incumbent. This paper treats constraints only by the extreme barrier (Sec. 5.6) and is a feasible-point algorithm (p. 190); the filter approach is mentioned as other or future work (pp. 189, 194, 213–215) and not defined.
- NOMAD 4 parameters (the evaluation budget MAX_BB_EVAL, initial and minimum mesh/frame sizes, poll direction type, block size BB_MAX_BLOCK_SIZE, seed, output types), blocks, parallel evaluation and the cache: none is in the paper; they belong to the NOMAD 4 spec (audet2022), which gives their exact names.
- A stopping criterion of the general algorithm (U3), a seed or random number generator (U4), and the meaning of a failed evaluation (U1).

Not transcribed (short form):
- The Clarke derivatives, Eqs. (1.1)–(1.4) of Sec. 1 (pp. 189–190).
- The convergence analysis of Sec. 3 (pp. 194–202): refining subsequences and directions (Definition 3.2), the tangent cones (Definitions 3.3, 3.5–3.7), stationary and KKT stationary points (Definition 3.11), Lemma 3.8, Propositions 3.1, 3.9, 3.15, Theorems 3.4, 3.12, 3.13, 3.17, Corollaries 3.14, 3.16, Example 3.10, and Eqs. (3.1)–(3.5).
- The closing sentence of Definition 2.2 (p. 193), which defines an asymptotically dense set of poll directions $`\mathcal{D}`$; asymptotic density is used only in the convergence analysis.
- The LTMADS construction of the poll directions (pp. 203–206): the direction $`b(\ell)`$, the counter $`\ell_c`$, the index $`\hat\iota`$, the matrices $`L`$, $`B`$, $`B'`$, Example 4.1 and Proposition 4.2 with its proof, except as far as the erratum corrects them (Sec. 12.1).
- The dynamic search of LTMADS (pp. 206–207) and dynamic ordering of GPS.
- The probabilistic analysis of Sec. 4.2 (Theorems 4.3, 4.4; pp. 207–208).
- Figures 2.1 and 2.2 of Sec. 2 (pp. 194–195), example frames, except as cited in A1.
- The numerical results and test problems of Sec. 5 (pp. 208–215; Figures 5.1–5.8), except the termination criteria in Sec. 9.3; the discussion of Sec. 6 (pp. 215–216).
- NOMAD mentions and acknowledgements (pp. 209, 216, 217).
- Symbols outside the kept items: $`B_\delta(x)`$, $`\hat x`$, $`\hat D`$, $`\mathcal{D}`$, the cones $`T_\Omega^{H}`$, $`T_\Omega^{Cl}`$, $`T_\Omega^{Co}`$. They are not in the nomenclature.

## 3. Nomenclature
The paper has no Nomenclature section, so every meaning below carries a citation. Each meaning is sourced by the first of these that applies: (1) the paper's Nomenclature section: its wording, verbatim, with no citation; (2) an equation, table or figure number where the symbol is defined or printed, e.g. (Eq. n), (Definition n), (Table n), (Figure n); (3) a page number, (p. n), only when no equation, table or figure applies. The "Notation" paragraph on p. 190 is cited by page. Wording taken from outside the Nomenclature is quoted exactly. Wording from two places is never merged into one uncited meaning, and explanatory words added by the spec are labelled "spec wording:". "SI unit" is the unit the code uses. The paper states no units; "unit of $`x`$" means the unit of the optimization variables, which the project scales (U2).

| Symbol | Meaning | SI unit | Code name | Verified |
|---|---|---|---|---|
| $`n`$ | "a nonsmooth function $`f : \mathbb{R}^n \to \mathbb{R}\cup\{+\infty\}`$" (p. 188); spec wording: the number of optimization variables | — | `n` | |
| $`f`$ | "a nonsmooth function $`f : \mathbb{R}^n \to \mathbb{R}\cup\{+\infty\}`$ under general constraints $`x \in \Omega \neq \emptyset \subseteq \mathbb{R}^n`$" (p. 188) | unit of the objective | — | |
| $`\Omega`$ | "the feasible region $`\Omega`$ may be defined through blackbox constraints given by an oracle" (p. 188) | — | — | |
| $`f_\Omega`$ | "the barrier function $`f_\Omega`$, defined to be equal to $`f`$ on $`\Omega`$ and $`+\infty`$ outside $`\Omega`$" (p. 189) | unit of the objective | — | |
| $`x`$ | "a trial point $`x`$" (p. 191) | unit of $`x`$ (U2) | — | |
| $`k`$ | "The iteration numbers are denoted by the index $`k`$." (p. 190) | — | `k` | |
| $`x_0`$ | "Given an initial iterate $`x_0 \in \Omega`$" (p. 190) | unit of $`x`$ (U2) | `x0` | |
| $`x_k`$ | "the current incumbent solution $`x_k`$" (p. 192); "a current incumbent solution $`x_k`$ (called the *frame center*)" (p. 192) | unit of $`x`$ (U2) | `x_k` | |
| $`D`$, $`n_D`$ | "a finite set of $`n_D`$ directions $`D \subset \mathbb{R}^n`$" (p. 191); "the set $`D`$ is also viewed as a real $`n \times n_D`$ matrix" (p. 191) | — | — | |
| $`d_j`$, $`G`$, $`z_j`$ | "each direction $`d_j \in D`$ (for $`j = 1, 2, \ldots, n_D`$) must be the product $`Gz_j`$ of some fixed nonsingular generating matrix $`G \in \mathbb{R}^{n\times n}`$ by an integer vector $`z_j \in \mathbb{Z}^n`$" (p. 191) | — | — | |
| $`d \in D`$ | "For a matrix $`D`$, the notation $`d \in D`$ indicates that $`d`$ is a column of $`D`$." (p. 190) | — | — | |
| $`S_k`$ | "the set of points where the objective function $`f`$ had been evaluated by the start of iteration $`k`$" (Definition 2.1) | — | — | |
| $`M_k`$ | "the current mesh" (Definition 2.1) | — | — | |
| $`z`$ | printed in Definition 2.1 as $`z \in \mathbb{N}^{n_D}`$ | — | — | |
| $`\mathbb{R}`$, $`\mathbb{Z}`$, $`\mathbb{N}`$ | "$`\mathbb{R}, \mathbb{Z}`$, and $`\mathbb{N}`$, respectively, denote the sets of real numbers, integers, and nonnegative integers." (p. 190) | — | — | |
| $`\mathbb{R}_+`$ | printed in "$`\delta \in \mathbb{R}_+`$" (p. 190) and "$`\Delta_k^m \in \mathbb{R}_+`$" (p. 191); the Notation paragraph (p. 190) does not define it | — | — | |
| $`\Delta_k^m`$ | "a *mesh size parameter* $`\Delta_k^m \in \mathbb{R}_+`$" (p. 191) | unit of $`x`$ (U2) | `mesh_size` | |
| $`\Delta_k^p`$ | "the *poll size parameter* $`\Delta_k^p \in \mathbb{R}_+`$ for iteration $`k`$. This new parameter dictates the magnitude of the distance from the trial points generated by the poll step to the current incumbent solution $`x_k`$." (p. 192) | unit of $`x`$ (U2) | `poll_size` | |
| $`\Delta_k`$ | "In GPS, there is a single parameter to represent these quantities: $`\Delta_k = \Delta_k^p = \Delta_k^m`$." (p. 192); see A2 | unit of $`x`$ (U2) | — | |
| $`\tau`$, $`w^-`$, $`w^+`$ | "a fixed rational number $`\tau > 1`$, and two integers $`w^- \le -1`$ and $`w^+ \ge 0`$" (Eq. 2.1) | — | `tau`, `w_minus`, `w_plus` | |
| $`w_k`$ | printed in Eq. (2.1); spec wording: the integer exponent chosen at iteration $`k`$ | — | — | |
| $`K`$ | "any infinite subset of indices $`K`$" (Eq. 2.2) | — | — | |
| $`P_k`$ | "the MADS frame" (Definition 2.2); "The set of trial points considered during the poll step is called a *frame*." (p. 192) | — | — | |
| $`D_k`$ | "a positive spanning set of directions $`D_k`$" (p. 192); "a positive spanning set such that $`0 \notin D_k`$" (Definition 2.2) | — | — | |
| $`u`$ | "$`d = Du`$ for some vector $`u \in \mathbb{N}^{n_{D_k}}`$ that may depend on the iteration number $`k`$" (Definition 2.2); see A4 on the exponent | — | — | |
| $`\mathcal{D}_k`$ | "the normalized sets $`\mathcal{D}_k = \{\frac{d}{\lVert d\rVert} : d \in D_k\}`$" (Definition 2.2); see A3 | — | — | |
| $`\ell`$ | "an integer related to the mesh size parameter" (p. 203); "we assign an integer $`\ell = -\log_4(\Delta_k^m) \in \mathbb{N}`$ so that $`\Delta_k^m = 4^{-\ell}`$" (p. 203) | — | `ell` | |

## 4. Assumptions

| # | Assumption | Page | Verified |
|---|---|---|---|
| 1 | "We present and analyze a new *mesh adaptive direct search* (MADS) class of algorithms for minimizing a nonsmooth function $`f : \mathbb{R}^n \to \mathbb{R}\cup\{+\infty\}`$ under general constraints $`x \in \Omega \neq \emptyset \subseteq \mathbb{R}^n`$. For the form of the algorithm given here, the feasible region $`\Omega`$ may be defined through blackbox constraints given by an oracle, such as a computer code that returns a yes or no indicating whether or not a specified trial point is feasible." Spec wording: $`f`$ may take the value $`+\infty`$; see U1. | 188 | |
| 2 | "MADS is an iterative feasible-point algorithm. Given an initial iterate $`x_0 \in \Omega`$, a MADS algorithm attempts to locate a minimizer of the function $`f`$ over $`\Omega`$ by evaluating $`f_\Omega`$ at some trial points. The algorithm does not require any derivative information for $`f`$." | 190–191 | |
| 3 | "There are no sufficient decrease requirements on the objective function value." | 191 | |

## 5. Governing equations
One numbered subsection per equation or definition, using the paper's own numbers; unnumbered statements carry their page.

### 5.1 Definition 2.1: the mesh, and the directions $`D`$
- Page: 191 [4]
- Verified:

```math
M_k = \bigcup_{x \in S_k} \{x + \Delta_k^m D z : z \in \mathbb{N}^{n_D}\}
```

Notes: "At iteration $`k`$, the current mesh is defined to be the following union:" (Definition 2.1). Requirements on $`D`$ (p. 191): "There are two restrictions on the set $`D`$. First, $`D`$ must be a positive spanning set [14], i.e., nonnegative linear combinations of its elements must span $`\mathbb{R}^n`$. Second, each direction $`d_j \in D`$ (for $`j = 1, 2, \ldots, n_D`$) must be the product $`Gz_j`$ of some fixed nonsingular generating matrix $`G \in \mathbb{R}^{n\times n}`$ by an integer vector $`z_j \in \mathbb{Z}^n`$." "Just as in GPS, this mesh is not actually constructed, it just underlies the algorithm." (p. 191). "Defining the mesh this way ensures that all previously visited points lie on the mesh, and that new trial points can be selected around any of them using the directions in $`D`$." (p. 191). Definitions on p. 191: "The objective of the iteration is to find a feasible trial mesh point with a lower objective function value than the current incumbent value $`f_\Omega(x_k)`$. Such a trial point is called an *improved mesh point*, and the iteration is called a *successful iteration*."

### 5.2 Eq. (2.1): update of the mesh size parameter
- Page: 192 [5]
- Verified:

```math
\Delta_{k+1}^m = \tau^{w_k}\Delta_k^m \quad \text{for some } w_k \in
\begin{cases}
\{0, 1, \ldots, w^+\} & \text{if an improved mesh point is found} \cr
\{w^-, w^- + 1, \ldots, -1\} & \text{otherwise.}
\end{cases}
```

Notes: "given a fixed rational number $`\tau > 1`$, and two integers $`w^- \le -1`$ and $`w^+ \ge 0`$, the mesh size parameter is updated as follows:" (p. 192). On success: "the next iteration will be initiated with a new incumbent solution $`x_{k+1} \in \Omega`$ with $`f_\Omega(x_{k+1}) < f_\Omega(x_k)`$ and with a mesh size parameter $`\Delta_{k+1}^m`$ equal to or larger than $`\Delta_k^m`$ ... Coarsening the mesh when improvements in $`f_\Omega`$ are obtained can speed convergence." (p. 192). On failure: "When the iteration fails in generating an improved mesh point, then the next iteration is initiated from any point $`x_{k+1} \in S_{k+1}`$ with $`f_\Omega(x_{k+1}) = f_\Omega(x_k)`$. There is usually a single such incumbent solution, and $`x_{k+1}`$ is set to $`x_k`$. The mesh size parameter $`\Delta_{k+1}^m`$ is reduced to increase the mesh resolution in order to allow the evaluation of $`f`$ at trial points closer to the incumbent solution." (p. 192). The instance LTMADS: Sec. 5.7.

### 5.3 Eq. (2.2): the poll size parameter
- Page: 192 [5]
- Verified:

```math
\lim_{k \in K}\Delta_k^m = 0 \quad \text{if and only if} \quad \lim_{k \in K}\Delta_k^p = 0 \quad \text{for any infinite subset of indices } K.
```

Notes: "In MADS, the strategy for updating $`\Delta_k^p`$ must be such that $`\Delta_k^m \le \Delta_k^p`$ for all $`k`$, and moreover, it must satisfy" Eq. (2.2) (p. 192). "In GPS, there is a single parameter to represent these quantities: $`\Delta_k = \Delta_k^p = \Delta_k^m`$." (p. 192). "The crucial distinction and advantage of MADS over GPS is that the MADS mesh size parameter $`\Delta_k^m`$ may go to zero more rapidly than $`\Delta_k^p`$." (p. 193). "An implementable updating strategy satisfying these requirements is presented in section 4." (p. 192): Sec. 5.7.

### 5.4 Definition 2.2: the MADS frame
- Page: 192–193 [5–6]
- Verified:

```math
P_k = \{x_k + \Delta_k^m d : d \in D_k\} \subset M_k
```

"where $`D_k`$ is a positive spanning set such that $`0 \notin D_k`$ and for each $`d \in D_k`$,
- $`d`$ can be written as a nonnegative integer combination of the directions in $`D`$: $`d = Du`$ for some vector $`u \in \mathbb{N}^{n_{D_k}}`$ that may depend on the iteration number $`k`$
- the distance from the frame center $`x_k`$ to a frame point $`x_k + \Delta_k^m d \in P_k`$ is bounded above by a constant times the poll size parameter: $`\Delta_k^m\lVert d\rVert \le \Delta_k^p \max\{\lVert d'\rVert : d' \in D\}`$
- limits (as defined in Coope and Price [11]) of the normalized sets $`\mathcal{D}_k = \{\frac{d}{\lVert d\rVert} : d \in D_k\}`$ are positive spanning sets." (Definition 2.2; its closing sentence on asymptotic density is not transcribed, Sec. 2)

Notes: "The MADS frame is constructed using a current incumbent solution $`x_k`$ (called the *frame center*) and the poll and mesh size parameters $`\Delta_k^p`$ and $`\Delta_k^m`$ to obtain a positive spanning set of directions $`D_k`$. Unlike GPS, generally the MADS set of directions $`D_k`$ is not a subset of $`D`$." (p. 192). "If the poll step fails to generate an improved mesh point, then the frame is said to be a *minimal frame*, and the frame center $`x_k`$ is said to be a *minimal frame center*. This leads to mesh refinement: $`\Delta_{k+1} < \Delta_k`$ (see (2.1))." (p. 193; A2). The norm is not specified (A3). The exponent of $`\mathbb{N}`$ printed here is $`n_{D_k}`$, elsewhere $`n_D`$ (A4). The erratum restates the matching bullets of Proposition 4.2 with the $`\ell_\infty`$ norm (E2, E3).

### 5.5 A general MADS algorithm (unnumbered box)
- Page: 191–193 [4–6]
- Verified:

"A general MADS algorithm
- Initialization: Let $`x_0 \in \Omega`$, $`\Delta_0^m \le \Delta_0^p`$, $`D`$, $`G`$, $`\tau`$, $`w^-`$ and $`w^+`$ satisfy the requirements given above. Set the iteration counter $`k \leftarrow 0`$.
- Search and poll step: Perform the search and possibly the poll steps (or only part of them) until an improved mesh point $`x_{k+1}`$ is found on the mesh $`M_k`$ (see Definition 2.1).
  - Optional search: Evaluate $`f_\Omega`$ on a finite subset of trial points on the mesh $`M_k`$.
  - Local poll: Evaluate $`f_\Omega`$ on the frame $`P_k`$ (see Definition 2.2).
- Parameter update: Update $`\Delta_{k+1}^m`$ according to (2.1), and $`\Delta_{k+1}^p`$ so that (2.2) is satisfied. Set $`k \leftarrow k + 1`$ and go back to the search and poll step." (p. 193)

Notes:
- Search (p. 191): "Each iteration is divided into two steps. The first, called the search step, has the same flexibility as in GPS. It allows evaluation of $`f_\Omega`$ at any finite number of mesh points. Any strategy can be used in the search step to generate a finite number of trial mesh points. ... The search is said to be empty when no trial points are considered. The drawback to the search flexibility is that it cannot be used in the convergence analysis—except to provide counterexamples as in [2]."
- Poll (p. 192): "Whenever the search step fails to generate an improved mesh point, then the second step, called the poll, is invoked before terminating the iteration. The poll step consists of a local exploration of the space of optimization variables near the current incumbent solution $`x_k`$. The difference between the MADS and the GPS algorithms lies exactly in this poll step."
- Stopping within an iteration (p. 192): "When an improved mesh point is generated, then the iteration may stop, or it may continue if the user hopes to find a more improved mesh point." Opportunism: Sec. 9.1. The box has no stopping criterion for the algorithm (U3).
- At iteration $`k`$ the poll directions may be chosen deterministically or with randomness: Sec. 9.2.

### 5.6 The extreme barrier $`f_\Omega`$ (unnumbered)
- Page: 188, 189, 191 [1, 2, 4]
- Verified:

```math
f_\Omega(x) = \begin{cases} f(x) & \text{if } x \in \Omega \cr +\infty & \text{otherwise} \end{cases}
```

Notes: spec wording: the display is this spec's layout of the sentence "the algorithm is not applied directly to $`f`$ but to the barrier function $`f_\Omega`$, defined to be equal to $`f`$ on $`\Omega`$ and $`+\infty`$ outside $`\Omega`$" (p. 189); the paper prints no display. Abstract (p. 188): "MADS can treat constraints by the extreme *barrier* approach of setting the objective to infinity for infeasible points and treating the problem as unconstrained." Evaluation (p. 191): "The evaluation of $`f_\Omega`$ at a trial point $`x`$ is done as follows. First, the constraints defining $`\Omega`$ are tested to determine if $`x`$ is feasible or not. Indeed, since some of the constraints defining $`\Omega`$ might be expensive or inconvenient to test, one would order the constraints to test the easiest ones first. If $`x \notin \Omega`$, then $`f_\Omega(x)`$ is set to $`+\infty`$ without evaluating $`f(x)`$, and perhaps without evaluating all the constraints defining $`\Omega`$. In effect, this means we discard the infeasible trial points. On the other hand, if $`x \in \Omega`$, then $`f(x)`$ is evaluated." (The text layer of the PDF reads "If x ∈ Ω" in the first sentence; the rendered page prints $`x \notin \Omega`$.) "At each iteration, a finite number of trial points are generated and the infeasible trial points are discarded." (p. 191). Failed evaluations: U1.

### 5.7 LTMADS: mesh and poll size rules (unnumbered)
- Page: 202–204 [15–17]
- Verified:

```math
\Delta_{k+1}^m = \begin{cases}
\frac{\Delta_k^m}{4} & \text{if } x_k \text{ is a minimal frame center} \cr
4\Delta_k^m & \text{if an improved mesh point is found, and if } \Delta_k^m \le \frac{1}{4} \cr
\Delta_k^m & \text{otherwise.}
\end{cases}
```

```math
\text{Minimal positive basis: } \Delta_k^p = n\sqrt{\Delta_k^m} \ge \Delta_k^m; \qquad \text{Maximal positive basis: } \Delta_k^p = \sqrt{\Delta_k^m} \ge \Delta_k^m.
```

Notes: Sec. 4.1, "Let $`G = I`$, the identity matrix, and let $`D = [I\ -I]`$, $`\tau = 4`$, $`w^- = -1`$ and $`w^+ = 1`$ be the fixed algorithmic parameters. Choose $`\Delta_0^m = 1`$, $`\Delta_0^p = 1`$ to be the initial mesh and poll size parameters, and define the update rules as follows:" (pp. 202–203; these fixed values are context only, not parameters the project reads). "A consequence of these rules is that the mesh size parameter is always a power of 4 and never exceeds 1. Thus, $`\frac{1}{\sqrt{\Delta_k^m}} \ge 1`$ is always a nonnegative power of 2 and hence integral." (p. 203). "To each mesh size parameter $`\Delta_k^m`$, we assign an integer $`\ell = -\log_4(\Delta_k^m) \in \mathbb{N}`$ so that $`\Delta_k^m = 4^{-\ell}`$. Note that the mesh size parameter in LTMADS takes the values $`1, \frac14, \frac1{16}, \ldots`$, and therefore $`\ell`$ is necessarily a nonnegative integer." (p. 203). The second line is from the box "Generation of the positive basis $`D_k`$ and update of $`\Delta_k^p`$", step "Completion to a positive basis": "Minimal positive basis: ... Set the poll size parameter to $`\Delta_k^p = n\sqrt{\Delta_k^m} \ge \Delta_k^m`$." and "Maximal positive basis: ... Set the poll size parameter to $`\Delta_k^p = \sqrt{\Delta_k^m} \ge \Delta_k^m`$." (p. 204). The minimal basis has $`n+1`$ directions and the maximal $`2n`$: "a positive spanning set of either $`2n`$ or $`n+1`$ poll directions" (p. 203). The poll size at $`k = 0`$: A1. Dimensions: U2.

## 6. Constitutive relations and correlations
None in scope.

## 7. Boundary and initial conditions
None in scope. The initialization of the algorithm is in Sec. 5.5.

## 8. Parameters

### 8.1 Parameters
None in scope: the project's configs and code read no parameter value from this paper. The fixed LTMADS values of Sec. 4.1 (p. 202) are quoted as context in the notes of Sec. 5.7, and $`\Delta_0^p = 1`$ as evidence in A1.

### 8.2 Derived values
None.

### 8.3 Not given in the paper
Each row cites its open item in section 12.

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| — | stopping criterion of the general MADS algorithm (U3) | not given | — | — | — | p. 193 | |
| — | random number generator and seed of LTMADS (U4) | not given | — | — | — | pp. 203, 209 | |

## 9. Numerical method used in the source
For information only: this project's own choices, where different, are logged in `docs/deviations.md`.

### 9.1 Opportunistic poll
- Page: 192, 205, 206, 209
- Verified:

- "Since MADS is allowed to be *opportunistic* and end a poll step as soon as a better point is found, we want to randomize the poll directions." (p. 205)
- "In addition to an opportunistic strategy, i.e., terminating a poll step as soon as an improved mesh point is detected, ..." (p. 206)
- "All poll steps were opportunistic" (p. 209, Sec. 5.1)
- The general algorithm allows it: "Perform the search and possibly the poll steps (or only part of them) until an improved mesh point $`x_{k+1}`$ is found" (p. 193; Sec. 5.5).

### 9.2 Randomness and determinism
- Page: 202, 203, 209, 216
- Verified:

- "There are different strategies that could be used to generate a dense set of poll directions. The selection of the set $`D_k`$ could be done in a deterministic way or may use some randomness. In the remainder of the paper, we present, analyze, and test one MADS strategy that uses some randomness. We do this because we have not found a deterministic strategy that achieves a satisfying distribution of poll directions when the process is terminated after a reasonable number of iterations." (p. 202)
- "In what follows, every random generation is done uniformly with equal probabilities." (p. 203)
- "Since there is some randomness involved in the MADS instance described in section 4.1, we ran it a total of 5 times" (p. 209)
- "We could have used a deterministic strategy to define our first instance of MADS, but the deterministic ways that we tried were such that when the algorithm was halted after finitely many iterations, the set of poll directions was often far from being uniformly distributed in $`\mathbb{R}^n`$." (p. 216)
- Generator and seed: not stated (U4).

### 9.3 Termination criteria used in the numerical tests
- Page: 209, 211, 212, 214
- Verified:

- Sec. 5.1: "the runs were stopped when a minimal frame with poll size parameter less than $`10^{-10}`$ was detected. ... the termination criteria are the same, i.e., when $`\Delta_k`$ drops below $`10^{-10}`$." (p. 209)
- Sec. 5.2: "The algorithms terminate whenever a minimal frame center with $`\Delta_k^p \le 2^{-6}`$ (for MADS) or $`\Delta_k \le 2^{-6}`$ (for GPS) is detected, or whenever 500 functions evaluations are performed, whichever comes first." (p. 211)
- Sec. 5.3: "the algorithm terminates when $`\Delta_k^p \le 10^{-12}`$ (for MADS) or $`\Delta_k \le 10^{-12}`$ (for GPS), or when the number of function evaluations exceeds $`600n`$, whichever comes first." (p. 212)
- Sec. 5.4: "the algorithm terminates when $`\Delta_k^m < 10^{-323}`$ (for MADS) or $`\Delta_k < 10^{-323}`$ (for GPS) i.e., when the mesh size parameter drops below the smallest positive representable number in double precision arithmetic. We admit that this is excessive, but we wanted to run the algorithms to their limits." (p. 214)
- Spec wording: the criteria are on $`\Delta_k^p`$ at a minimal frame (Secs. 5.1, 5.2), on $`\Delta_k^p`$ alone (Sec. 5.3), or on $`\Delta_k^m`$ (Sec. 5.4), combined with an evaluation budget (Secs. 5.2, 5.3). "MADS stops making progress when the mesh size gets smaller than the precision of the arithmetic." (p. 209)

## 10. Reported quantities and their definitions

### 10.1 Incumbent

| Quantity | Definition | Eq. | Page | Verified |
|---|---|---|---|---|
| incumbent value $`f_\Omega(x_k)`$ | "the current incumbent value $`f_\Omega(x_k)`$, i.e., the best feasible objective function value found so far" | — | 191 | |
| incumbent solution $`x_k`$ | "the current incumbent solution $`x_k`$" (p. 192); after a success, "a new incumbent solution $`x_{k+1} \in \Omega`$ with $`f_\Omega(x_{k+1}) < f_\Omega(x_k)`$"; after a failure, "any point $`x_{k+1} \in S_{k+1}`$ with $`f_\Omega(x_{k+1}) = f_\Omega(x_k)`$ ... and $`x_{k+1}`$ is set to $`x_k`$" | (2.1) context | 192 | |

Notes: spec wording: with the extreme barrier the incumbent is always feasible; the paper defines no infeasible incumbent (Sec. 2, "Not found").

## 11. Validation targets
None in scope: the numerical results of Sec. 5 are not transcribed (Sec. 2).

## 12. Ambiguities and errata
IDs by type. E, erratum: a printed item that cannot be right as printed. A, ambiguity: two places in the paper disagree, so more than one reading is possible. U, unstated: a detail the model needs is not stated. M, missing: a value, definition or reference is not given.

Dimensional consistency: see U2 (the LTMADS rule $`\Delta_k^p = n\sqrt{\Delta_k^m}`$ and the bound $`\Delta_k^m \le 1`$ hold only for dimensionless variables).

### 12.1 Errata (E)
All from the erratum [erratum] (C. Audet, A. L. Custódio and J. E. Dennis, Jr., SIAM J. Optim. 18(4) (2008) 1501–1503, DOI 10.1137/060671267). Its abstract: "The notation used in the paper evolved since the preliminary versions, and, unfortunately, even though the statement of Proposition 4.2 is correct, it is not compatible with the final notation. The purpose of this note is to show that the proposition is valid." (p. 1501). "The proof that LTMADS is indeed an instance of MADS is not compatible with the notation used in the rest of the paper. We restate the proposition and propose a consistent proof." (p. 1501). None of these corrections is applied elsewhere in this spec.

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| E1 | Proposition 4.2, preamble and first bullet, p. 205 | Paper: "where $`M_k`$ is given by Definition 2.1 and $`D_k`$ is a positive spanning set". Erratum, Proposition 0.1 ("Proposition 4.2 of [1]"): "where $`\Delta_k^m > 0`$ is the mesh size parameter, $`M_k`$ is given by Definition 2.1 of [1], and $`D_k`$ is a positive spanning set" (p. 1501). The first bullet is restated unchanged, with $`u \in \mathbb{N}^{n_D}`$ (p. 1501; paper p. 205); for the exponent printed in Definition 2.2 see A4. | (a) as printed; (b) with $`\Delta_k^m > 0`$ stated (erratum) | open; the erratum gives (b). Spec wording: the paper already has $`\Delta_k^m \in \mathbb{R}_+`$ (p. 191) | |
| E2 | Proposition 4.2, second bullet, p. 205 | Paper: "$`\Delta_k^m\lVert d\rVert \le \Delta_k^p \max\{\lVert d'\rVert : d' \in D\}`$". Erratum: "the distance from the frame center $`x_k`$ to a frame point $`x_k + \Delta_k^m d \in P_k`$ is bounded above by a constant times the poll size parameter: $`\Delta_k^m\lVert d\rVert_\infty \le \Delta_k^p \max\{\lVert d'\rVert_\infty : d' \in D\}`$" (p. 1501). | (a) as printed in the paper, norm unspecified; (b) the $`\ell_\infty`$ norm (erratum) | open; the erratum gives (b). Whether it also applies to Definition 2.2: A3 | |
| E3 | Proposition 4.2, third bullet, p. 206 | Paper: "limits (as defined in Coope and Price [11]) of the normalized sets $`\mathcal{D}_k`$ are positive spanning sets", with $`\mathcal{D}_k = \{\frac{d}{\lVert d\rVert} : d \in D_k\}`$ (Definition 2.2). Erratum: "limits (as defined in Coope and Price [2]) of convergent subsequences of the normalized sets $`\overline{D_k} := \{\frac{d}{\lVert d\rVert_\infty} : d \in D_k\}`$ are positive spanning sets." (p. 1501) | (a) as printed; (b) limits of convergent subsequences, normalised in the $`\ell_\infty`$ norm (erratum) | open; the erratum gives (b) | |
| E4 | Proof of Proposition 4.2, entries of $`D_k`$, p. 206 | Paper: "Again by construction, $`D_k`$ has all integral entries in the interval $`[-2^\ell, 2^\ell]`$ (with $`2^\ell = \frac{1}{\sqrt{\Delta_k^m}}`$)". Erratum: "if $`D_k = [B'\ -b']`$ or if $`D_k = [B'\ -B']`$, then all entries of $`D_k`$ are integers in the interval $`[-n2^\ell, n2^\ell]`$ or in the interval $`[-2^\ell, 2^\ell]`$, respectively" (p. 1502), with "$`b'_i = \sum_{j\in N}B'_{ij}`$" (p. 1502). Spec wording: for the minimal basis the added column is minus the sum of $`n`$ columns, so its entries can exceed $`2^\ell`$ in magnitude. | (a) as printed, $`[-2^\ell, 2^\ell]`$ for both bases; (b) $`[-n2^\ell, n2^\ell]`$ for the minimal and $`[-2^\ell, 2^\ell]`$ for the maximal basis (erratum) | open; the erratum gives (b) | |
| E5 | Proof of Proposition 4.2, second and third bullets, p. 206 | Paper proves the third bullet through the set $`\mathcal{V}`$, "a set whose columns are the same as those of $`B`$ after permutation and multiplication by $`\sqrt{\Delta_k^m}`$", with "each entry of $`\mathcal{V}`$ lies between −1 and 1 and every term on the diagonal is ±1 ... and therefore $`\lvert\det(\mathcal{V})\rvert = 1`$". The erratum replaces the proof: the matrices "should be called $`L_k`$, $`B_k`$, and $`B'_k`$" (p. 1502); the second bullet is shown with "$`\lVert\Delta_k^m d\rVert_\infty = \Delta_k^m\lVert d\rVert_\infty = \sqrt{\Delta_k^m} = \Delta_k^p`$" (maximal) and "$`\lVert\Delta_k^m d\rVert_\infty = \Delta_k^m\lVert d\rVert_\infty \le n\sqrt{\Delta_k^m} = \Delta_k^p`$" (minimal) (p. 1502); the third through the normalized bases $`\overline{B'_k} := \{\frac{d}{\lVert d\rVert_\infty} : d \in B'_k\}`$ with $`\lvert\det(\overline{B'_k})\rvert = 1`$ and conditions (1a), (1b), (C1) or (C2) of Coope and Price, the structure constants satisfying "$`-1 \le \xi \le -\frac{1}{n}`$" for the minimal bases (p. 1502). It also states "$`\ell`$ an integer that satisfies $`2^\ell = 1/\sqrt{\Delta_k^m}`$" (p. 1502). | (a) the paper's proof; (b) the erratum's proof | open; the erratum gives (b). Proof only: no kept equation changes | |

### 12.2 Ambiguities (A)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| A1 | LTMADS initial poll size, pp. 202–204 | Sec. 4.1 sets "$`\Delta_0^m = 1, \Delta_0^p = 1`$" (pp. 202–203); the box on p. 204 sets, at each iteration, "$`\Delta_k^p = n\sqrt{\Delta_k^m}`$" for the minimal basis, which gives $`n`$ at $`\Delta_0^m = 1`$. Figure 2.2 (p. 195), frames "generated by an instance of MADS with $`\Delta_k^p = n\sqrt{\Delta_k^m}`$" (p. 193) in $`\mathbb{R}^2`$, shows "$`\Delta_k^m = 1, \Delta_k^p = 2`$". | (a) $`\Delta_0^p = 1`$ as printed in Sec. 4.1, for both bases; (b) the box's rule from $`k = 0`$: $`\Delta_0^p = n`$ for the minimal and 1 for the maximal basis | open | |
| A2 | Mesh refinement after a minimal frame, p. 193 | "This leads to mesh refinement: $`\Delta_{k+1} < \Delta_k`$ (see (2.1))." $`\Delta_k`$ without superscript is the GPS parameter, "$`\Delta_k = \Delta_k^p = \Delta_k^m`$" (p. 192); Eq. (2.1) updates $`\Delta_k^m`$. Evidence: Eq. (2.1) with $`w_k \le -1`$ (no improved mesh point) gives $`\Delta_{k+1}^m < \Delta_k^m`$ (spec wording); Eq. (2.2) relates only the limits of $`\Delta^m`$ and $`\Delta^p`$ and does not state that $`\Delta^p`$ decreases at every minimal frame (spec wording). | (a) $`\Delta_{k+1}^m < \Delta_k^m`$; (b) both $`\Delta^m`$ and $`\Delta^p`$ decrease | open | |
| A3 | Norm in Definition 2.2, p. 193 | Definition 2.2 writes $`\lVert d\rVert`$ and $`\lVert d'\rVert`$ without naming the norm. The paper's proof of Proposition 4.2 uses "the $`\ell_\infty`$ distance" (p. 206), and the erratum restates Proposition 4.2 with $`\lVert\cdot\rVert_\infty`$ (E2, E3) but does not restate Definition 2.2. | (a) any norm, as printed; (b) the $`\ell_\infty`$ norm | open | |
| A4 | Exponent of $`\mathbb{N}`$ in Definition 2.2, p. 193 | Definition 2.2 prints "$`u \in \mathbb{N}^{n_{D_k}}`$"; Definition 2.1 uses $`z \in \mathbb{N}^{n_D}`$ (p. 191), Proposition 4.2 "$`u \in \mathbb{N}^{n_D}`$" (p. 205) and the erratum the same (p. 1501). $`n_{D_k}`$ is defined nowhere. Spec wording: $`d = Du`$ with $`D`$ an $`n \times n_D`$ matrix needs $`u`$ with $`n_D`$ entries. | (a) $`n_D`$, a misprint in Definition 2.2; (b) $`n_{D_k}`$, the number of columns of $`D_k`$ | open | |

### 12.3 Unstated (U)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| U1 | Failed evaluations | The paper does not say what happens when an evaluation of $`f`$ or of the constraints fails. It states $`f : \mathbb{R}^n \to \mathbb{R}\cup\{+\infty\}`$ (p. 188) and that infeasible trial points get $`f_\Omega = +\infty`$ and are discarded (p. 191). | (a) a failed evaluation counts as $`f(x) = +\infty`$, so the point is discarded like an infeasible one; (b) not covered by this paper; take it from the NOMAD 4 spec (audet2022) | open | |
| U2 | Scale and unit of $`\Delta_k^m`$, $`\Delta_k^p`$ | The mesh $`x + \Delta_k^m Dz`$ (Definition 2.1) gives $`\Delta_k^m`$ the unit of $`x`$ when $`D`$ is dimensionless ($`G = I`$, $`D = [I\ -I]`$ in LTMADS, p. 202). LTMADS sets $`\Delta_k^p = n\sqrt{\Delta_k^m}`$ or $`\sqrt{\Delta_k^m}`$ (p. 204) and states that $`\Delta_k^m`$ "never exceeds 1" (p. 203), which are homogeneous only if $`\Delta_k^m`$ is dimensionless. The paper does not discuss scaling the variables. Evidence: Definition 2.1; Sec. 5.7; Sec. 4.1, p. 202. Spec wording: the project's decisions are scaled (Sec. 2). | (a) the variables are dimensionless (scaled), so $`\Delta_k^m`$, $`\Delta_k^p`$ are dimensionless and the LTMADS rules apply as printed; (b) $`\Delta_k^m`$ and $`\Delta_k^p`$ carry the unit of $`x`$, and the LTMADS rules of Sec. 5.7 apply only to unit-scaled variables | open | |
| U3 | Stopping criterion of the general algorithm, p. 193 | The general MADS algorithm loops without a stopping rule ("go back to the search and poll step"). Only the tests of Sec. 5 state termination criteria (Sec. 9.3), on $`\Delta_k^p`$ (at a minimal frame in Secs. 5.1, 5.2), on $`\Delta_k^m`$, or on the number of evaluations. | (a) the criteria of Sec. 9.3 as examples only; (b) not covered by this paper; take them from the NOMAD 4 spec (audet2022) | open | |
| U4 | Random generator and seed, pp. 203, 209 | "every random generation is done uniformly with equal probabilities" (p. 203); LTMADS was run 5 times (p. 209). No generator, seed or reproducibility of a run is stated. | not given | open | |

### 12.4 Missing (M)

None.
