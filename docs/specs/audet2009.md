# audet2009: Progressive barrier for constrained MADS (MADS-PB)

Status: draft

## 1. Source
The citation and DOI are authoritative: every reference in this spec resolves against the version of record they identify.

- Citation: C. Audet and J. E. Dennis, Jr., "A progressive barrier for derivative-free nonlinear programming", SIAM J. Optim. 20(1) (2009) 445–472.
- DOI: 10.1137/070692662
- Supporting information: none. The paper has one appendix, "Appendix A. Example motivating the need for the constraint qualification A3" (pp. 469–471).
- Local copies (not in git; `docs/papers/` is ignored): `docs/papers/Audet and Dennis, 2009 (paper).pdf` (28 PDF pages).

Page references use the journal's page numbers, not PDF page numbers, so they hold for any copy of the version of record. The pages are numbered 445–472; in the local copy, p. n is PDF page n − 444, written [PDF n − 444] where given. Citation, volume, pages and DOI confirmed from p. 445 [PDF 1]. The paper has no Nomenclature section.

## 2. Scope
Short form: limited to the items the MPC controller's search (plan `docs/plans/mpc-closed-loop-harness.md`, Sec. 2.3 "Search", work item W30, tests CL10 and CL24) relies on when it calls NOMAD 4 with one black-box inequality constraint passed as a progressive-barrier output ("PB"). The NOMAD 4 software parameters themselves (MAX_BB_EVAL, BB_MAX_BLOCK_SIZE, seed, output types, default search steps, cache, blocks) are in the companion spec `docs/specs/audet2022.md`; this spec gives the algorithm they configure.

Kept:
- The problem form, relaxable and unrelaxable constraints, and what a failed evaluation means (Sec. 5.1, Sec. 4).
- The constraint violation function $`h`$ and the barrier threshold $`h^{\max}_k`$ with its initial value and update rule (Secs. 5.2, 5.8).
- The feasible and infeasible incumbents and the dominance relation (Secs. 5.3–5.5).
- The MADS iteration in outline as far as it defines the mesh size and poll size parameters, the frame and poll set, the classification of an iteration, and the mesh update (Secs. 5.6, 5.7, 9.1).
- The cache of evaluated points (Sec. 9.2), and the stopping rule and randomness of the paper's runs (Sec. 9.3).

Not transcribed (short form):
- Sec. 2.5 beyond the statement that LTMADS directions are used: the frame center selection rule, Definition 2.7, and the frame center trigger $`\rho`$ (pp. 454–455), with the dashed line $`f = f^F_k - \rho`$ of Figure 2.1. The project does not set $`\rho`$. Also the default of the paper's implementation: a maximal positive basis for the primary poll center and one or two directions for the secondary (p. 455).
- The Remark on soft constraints with a threshold $`h^{\min}`$ (p. 454).
- Convergence analysis, Sec. 3 (pp. 455–461): Assumptions A2 and A3, refining subsequences, refined points and refining directions (Definition 3.1), the Clarke generalized derivative (3.1), hypertangent cones, Lemmas 3.2 and 3.9, Theorems 3.3, 3.5, 3.7, 3.8, 3.10, Corollaries 3.4, 3.6, 3.11, Eqs. (3.2)–(3.4), and the hierarchy of results i–x of Sec. 3.5. The statement that A2 with the mesh structure gives $`\liminf_k \Delta^m_k = 0`$ (p. 455) is quoted in Sec. 9.3 only as context for the absence of a stopping rule.
- Numerical results, Sec. 4 (pp. 461–468): the four test problems, starting points, optimal solutions, Figures 4.1–4.9 and Table 4.1; the unlisted default parameters of the runs and the secondary poll directions $`-b(\ell)`$, $`b(\ell)`$ of LTMADS-PB (p. 461); the two-phase EB protocol from an infeasible start (p. 462); the remarks on $`h^{\max}_0`$ drawn from the results (pp. 462, 464). Only the coordinate directions, the opportunistic poll, the five-seed averaging (p. 461) and the evaluation budgets (pp. 462, 464, 466) are kept (Sec. 9.3).
- Discussion, Sec. 5 (pp. 468–469), including the advice on $`h^{\max}_0`$ (pp. 468–469) and the Remark on OrthoMADS and ref. [8] (p. 469).
- Appendix A (pp. 469–471): the example for Assumption A3, Figure A.1 and Proposition A.1.
- The GPS variants (GPS-EB, GPS-PB 2, GPS-filter) and the dynamic speculative search of the paper's runs (p. 461).

## 3. Nomenclature
Each meaning is sourced by the first of these that applies: (1) the paper's Nomenclature section: its wording, verbatim, with no citation; (2) an equation, table or figure number where the symbol is defined or printed, e.g. (Eq. n), (Table n), (Figure n), (SI Table n); (3) a page number, (p. n) or (SI p. n), only when no equation, table or figure applies. Wording taken from outside the Nomenclature is quoted exactly. A per-component form the equations use is noted, e.g. used per component as $`k_i`$ in Eqs. (n), (m). Wording from two places is never merged into one uncited meaning, and explanatory words added by the spec are labelled "spec wording:". "SI unit" is the unit the code uses. Where the paper's unit differs, both are noted.

The paper has no Nomenclature section, so every meaning below is cited; Definitions are cited as (Def. n). The paper states no units. "as $`x`$", "as $`f`$" and "as $`c_j`$" mean the unit of that quantity; in this project the decisions are scaled (dimensionless) and the objective and constraint are dimensionless (spec wording). Units of $`h`$, $`\Delta^m_k`$ and $`\Delta^p_k`$: U3.

| Symbol | Meaning | SI unit | Code name | Verified |
|---|---|---|---|---|
| $`x`$ | in $`\min_{x \in \Omega} f(x)`$ (Eq. 1.1); spec wording: the vector of variables | as $`x`$ (here —) | `x` | |
| $`n`$ | "$`\Omega = \{x \in X : c_j(x) \le 0, j \in J\} \subset \mathbb{R}^n`$" (Eq. 1.1); spec wording: the number of variables | — | `n` | |
| $`f`$ | "$`f, c_j : X \to \mathbb{R} \cup \{\infty\}`$" (Eq. 1.1); spec wording: the objective function | as $`f`$ (here —) | `f` | |
| $`c_j`$ | "$`f, c_j : X \to \mathbb{R} \cup \{\infty\}`$ for all $`j \in J = \{1, 2, \ldots, m\}`$" (Eq. 1.1); "constraints that need only be satisfied at the solution, such as the $`c_j(x) \le 0`$. We will call ... the latter relaxable constraints" (p. 446) | as $`c_j`$ (here —) | `c` | |
| $`J`$, $`m`$ | "$`j \in J = \{1, 2, \ldots, m\}`$" (Eq. 1.1); spec wording: the index set and number of relaxable constraints | — | `m` | |
| $`X`$ | "$`X`$ is a subset of $`\mathbb{R}^n`$" (Eq. 1.1); "constraints that must always be satisfied, such as those that define $`X`$ ... We will call the former unrelaxable constraints" (p. 446) | as $`x`$ | — | |
| $`\Omega`$ | "$`\Omega = \{x \in X : c_j(x) \le 0, j \in J\} \subset \mathbb{R}^n`$" (Eq. 1.1); spec wording: the feasible region | as $`x`$ | — | |
| $`h`$ | "the constraint violation function" (p. 448) | as $`c_j^2`$ (U3) | `h` | |
| $`k`$ | "the iteration counter is denoted by the index $`k \in \mathbb{N}`$" (p. 448) | — | `k` | |
| $`V_k`$ | "the set of points where $`f`$ and all the $`c_j`$ function values have been evaluated by the start of iteration $`k`$" (p. 448) | — | — | |
| $`V_0`$ | "The set of initial points is $`V_0`$" (p. 448) | — | `V0` | |
| $`x_0`$ | "some point $`x_0`$ in the user-provided set $`V_0`$" (p. 448) | as $`x`$ | `x0` | |
| $`h^{\max}_k`$ | "the nonnegative barrier threshold $`h^{\max}_k`$, which is set at each iteration" (p. 448) | as $`h`$ | `h_max` | |
| $`h^{\max}_0`$ | "The initial barrier threshold $`h^{\max}_0 \ge 0`$" (p. 448) | as $`h`$ | `h_max_0` | |
| $`F_k`$ | "the set of feasible incumbent solutions" (Def. 2.1) | — | — | |
| $`U_k`$ | "the set of infeasible undominated points" (Def. 2.2) | — | — | |
| $`I_k`$ | "the set of infeasible incumbent solutions" (Def. 2.3) | — | — | |
| $`\prec`$ | "$`y \prec x`$ signifies that $`h(y) < h(x)`$ and $`f(y) \le f(x)`$ or that $`h(y) \le h(x)`$ and $`f(y) < f(x)`$" (Def. 2.2) | — | `dominates` | |
| $`y`$ | in "$`\nexists\thinspace y \in V_k \setminus \Omega`$ such that $`y \prec x`$" (Def. 2.2); "a trial point $`y \in V_{k+1}`$ that dominates an incumbent" (p. 452) | as $`x`$ | — | |
| $`f^F_k`$ | "The incumbent feasible $`f`$-value" (Eq. 2.1) | as $`f`$ | `f_F` | |
| $`h^I_k`$, $`f^I_k`$ | "the incumbent infeasible $`h`$ and $`f`$-value" (Eq. 2.2) | as $`h`$; as $`f`$ | `h_I`, `f_I` | |
| $`x^F_k`$, $`x^I_k`$ | "for some $`x^F_k \in F_k`$", "for some $`x^I_k \in I_k`$" (Def. 2.6); "a feasible $`x^F_k`$ and an infeasible incumbent $`x^I_k`$" (Figure 2.2, p. 451) | as $`x`$ | `x_F`, `x_I` | |
| $`\Delta^m_k`$ | "the mesh size parameter $`\Delta^m_k`$" (p. 450) | as $`x`$ (U3) | `mesh_size` | |
| $`M_k`$ | "the current mesh" (Def. 2.4) | — | — | |
| $`D`$ | "$`D = GZ \in \mathbb{R}^{n \times n_D}`$ is a positive spanning matrix" (Def. 2.4); footnote 1: "Nonnegative linear combinations of the columns of $`D`$ span $`\mathbb{R}^n`$" | — | — | |
| $`G`$ | "some nonsingular matrix $`G \in \mathbb{R}^{n \times n}`$" (Def. 2.4) | — | — | |
| $`Z`$ | "integer matrix $`Z \in \mathbb{Z}^{n \times n_D}`$" (Def. 2.4) | — | — | |
| $`n_D`$ | in $`D \in \mathbb{R}^{n \times n_D}`$, $`z \in \mathbb{N}^{n_D}`$ (Def. 2.4); spec wording: the number of columns of $`D`$ | — | — | |
| $`z`$ | in "$`M_k = \{x + \Delta^m_k D z : x \in V_k, z \in \mathbb{N}^{n_D}\}`$" (Def. 2.4); spec wording: a vector of nonnegative integers | — | — | |
| $`I_n`$ | "$`G = I_n`$, the $`n \times n`$ identity matrix" (p. 450) | — | — | |
| $`S_k`$ | "the finite set of mesh points used in the search step at iteration $`k`$" (p. 451) | — | — | |
| $`\Delta^p_k`$ | "another nonnegative scalar called the poll size parameter $`\Delta^p_k`$" (p. 451) | as $`x`$ (U3) | `frame_size` | |
| $`K`$ | "for every infinite subset of indices $`K`$" (Eq. 2.3) | — | — | |
| $`D_k(x)`$ | "a set of frame directions around a frame center $`x \in V_k`$" (Def. 2.5) | — | — | |
| $`d`$ | "for each $`d \in D_k(x)`$" (Def. 2.5); also "$`d \in D`$ signifies that $`d`$ is a column of $`D`$" (p. 450) | — | — | |
| $`d'`$ | in "$`\max\{\lVert d' \rVert : d' \in D\}`$" (Def. 2.5) | — | — | |
| $`u`$ | "$`d = Du`$ for some vector $`u \in \mathbb{N}^{n_D}`$ that may depend on the iteration number $`k`$ and on $`x`$" (Def. 2.5) | — | — | |
| $`P_k`$ | "the poll set" (Def. 2.6) | — | — | |
| $`P_k(x)`$ | "$`P_k(x) = \{x + \Delta^m_k d : d \in D_k(x)\} \cap X \subset M_k`$ is called a frame around $`x`$" (Def. 2.6) | — | — | |
| $`b_k`$ | "The set $`D_k`$ is constructed by first generating a direction $`b_k`$" (p. 454) | — | — | |
| $`B_k`$ | "and then completing it to a positive basis $`B_k`$" (p. 454) | — | — | |
| $`x^1`$ | "only one frame center, called $`x^1`$. That frame center is then called the primary frame center" (p. 454) | as $`x`$ | — | |
| $`x^2`$ | "a secondary frame center $`x^2`$" (p. 455) | as $`x`$ | — | |
| $`\tau`$ | "a fixed rational number $`\tau > 1`$" (Eq. 2.4, p. 453) | — | `tau` | |
| $`w^-`$, $`w^+`$ | "two integers $`w^- \le -1`$ and $`w^+ \ge 0`$" (Eq. 2.4, p. 453) | — | `w_minus`, `w_plus` | |
| $`w_k`$ | in $`\Delta^m_{k+1} = \tau^{w_k}\Delta^m_k`$ (Eq. 2.4) | — | `w_k` | |
| $`\rho`$ | "the frame trigger $`\rho > 0`$" (Figure 2.4) | as $`f`$ | — | |
| EB | "the extreme barrier (EB)" (p. 445); "an extreme barrier is used, i.e., $`h^{\max}_k = 0`$ for all $`k`$, and every infeasible trial point is rejected from consideration" (p. 448) | — | — | |
| PB | "progressive barrier (PB)" (p. 445) | — | — | |

## 4. Assumptions

| # | Assumption | Page | Verified |
|---|---|---|---|
| 1 | Assumption A1: "There exists some point $`x_0`$ in the user-provided set $`V_0`$ such that $`x_0 \in X`$, $`f(x_0)`$, and $`h(x_0)`$ are both finite, and $`h(x_0) \le h^{\max}_0`$." | 448 | |
| 2 | Initial points need not be feasible: "The algorithm proposed here does not require that the initial points are feasible with respect to the relaxable constraints $`c_j, j \in J`$. The algorithm can be applied to a problem that satisfies only the following assumptions." (followed by A1) | 448 | |
| 3 | No smoothness required to run the method: "No differentiability assumptions on the objective and constraints are required to apply this new algorithm." | 446 | |
| 4 | Unrelaxable constraints, including Boolean ones, are handled by the extreme barrier: "These Boolean constraints are incorporated in the set $`X`$, and $`X`$ is handled by the proposed algorithm through the EB approach. Other constraints quantify the amount by which they are violated." | 447 | |
| 5 | "Any infeasible ones that do not satisfy the unrelaxable constraints $`x \in X`$ are rejected out of hand." | 448 | |

## 5. Governing equations
The problem, the constraint violation function, the barrier, the incumbents and the MADS iteration of Sec. 2. Unnumbered items are cited by Definition or page.

### 5.1 Eq. (1.1): the problem
- Page: 446 [PDF 2]
- Verified:

```math
\min_{x \in \Omega} f(x),
```

where "$`\Omega = \{x \in X : c_j(x) \le 0, j \in J\} \subset \mathbb{R}^n`$ and $`f, c_j : X \to \mathbb{R} \cup \{\infty\}`$ for all $`j \in J = \{1, 2, \ldots, m\}`$ and where $`X`$ is a subset of $`\mathbb{R}^n`$." (p. 446)

Notes:
- Relaxable and unrelaxable: "Some useful terminology differentiates between constraints that must always be satisfied, such as those that define $`X`$, and constraints that need only be satisfied at the solution, such as the $`c_j(x) \le 0`$. We will call the former unrelaxable constraints and the latter relaxable constraints." (p. 446)
- "The user has the discretion within MADS-PB to specify certain constraints to be unrelaxable and always treated by the EB approach. This is an important feature for problems where some physical considerations mean that the objective or some constraints may not be defined if the unrelaxable constraints are not satisfied." (p. 447)
- "In the MADS-PB method, a user can decide to treat a constraint as relaxable until it becomes feasible and then move it into the unrelaxable constraints, which are treated by the EB approach and whose feasible region defines $`X`$." (p. 447)
- Failed evaluations: Sec. 10.2.

### 5.2 Constraint violation function $`h`$ (unnumbered, Sec. 2.1)
- Page: 448 [PDF 4]
- Verified:

```math
h(x) := \begin{cases} \displaystyle\sum_{j \in J} \left(\max(c_j(x), 0)\right)^2 & \text{if } x \in X, \cr \infty & \text{otherwise.} \end{cases}
```

Notes:
- "Adapting the filter terminology [19] to a mixture of relaxable and unrelaxable constraints, we define the constraint violation function" (p. 448).
- "With this definition, $`h : \mathbb{R}^n \to \mathbb{R} \cup \{\infty\}`$ is a nonnegative function, and $`x \in \Omega`$ if and only if $`h(x) = 0`$. Moreover, if $`0 < h(x) < \infty`$, then $`x`$ satisfies the unrelaxable constraints but not the relaxable ones: $`x \in X \setminus \Omega`$." (p. 448)
- "The constraint violation function could have been defined in other ways—the $`\ell_1`$ norm is commonly used. We favor the squared violations, since it was shown in [6] that this performs better in the present context. We suspect that this is because it passes on first-order smoothness of the constraints to $`h`$." (p. 448)
- The same form is restated in the proof of Theorem 3.8 as "$`h(x) = \sum_{j=1}^m (\max(c_j(x), 0))^2`$" (p. 459).
- The case $`x \in X`$ with some $`c_j(x) = \infty`$ gives $`h(x) = \infty`$ by the sum (spec wording); the case of $`f(x) = \infty`$ with finite $`h`$: U1.

### 5.3 Definition 2.1: feasible incumbent solutions
- Page: 449 [PDF 5]
- Verified:

```math
F_k = \{\arg\min_{x \in V_k} \{f(x) : h(x) = 0\}\}.
```

Notes: "At the start of iteration $`k`$, two sets of incumbent solutions are constructed from the set $`V_k`$. The first is the set of feasible incumbents. It consists of the feasible points found by the start of iteration $`k`$ that have the current best objective function value." (p. 449) "An immediate result is that if $`F_k \ne \emptyset`$ at some iteration $`k`$, then $`F_\ell \ne \emptyset`$ at every iteration $`\ell \ge k`$." (p. 450)

### 5.4 Definition 2.2: infeasible undominated points
- Page: 449 [PDF 5]
- Verified:

```math
U_k = \{x \in V_k \setminus \Omega : \nexists\thinspace y \in V_k \setminus \Omega \text{ such that } y \prec x\},
```

"where $`y \prec x`$ signifies that $`h(y) < h(x)`$ and $`f(y) \le f(x)`$ or that $`h(y) \le h(x)`$ and $`f(y) < f(x)`$." (Def. 2.2)

Notes: "The set of infeasible incumbent solutions is constructed with the notion of dominance used by filter algorithms [19, 6]." (p. 449) $`U_k`$ is taken over all of $`V_k \setminus \Omega`$, without the barrier; the barrier enters in Def. 2.3 (spec wording).

### 5.5 Definition 2.3 and Eqs. (2.1), (2.2): infeasible incumbents and incumbent values
- Page: 449 [PDF 5]
- Verified:

```math
I_k = \{\arg\min_{x \in U_k} \{f(x) : 0 < h(x) \le h^{\max}_k\}\}.
```

```math
f^F_k = \begin{cases} \infty & \text{if } F_k = \emptyset, \cr f(x) & \text{for any } x \in F_k, \text{ otherwise,} \end{cases} \qquad (2.1)
```

```math
(h^I_k, f^I_k) = \begin{cases} (\infty, \infty) & \text{if } I_k = \emptyset, \cr (h(x), f(x)) & \text{for any } x \in I_k, \text{ otherwise.} \end{cases} \qquad (2.2)
```

Notes:
- "The set of infeasible incumbent solutions is constructed using the set of undominated infeasible points $`U_k`$ and the barrier threshold $`h^{\max}_k`$." (p. 449)
- Figure 2.1 (p. 450): "The circles represent the images of all 13 trial points generated by the algorithm by the start of iteration $`k`$, i.e., the set $`V_k`$. The barrier on the constraints rejects all three trial points that map outside of the shaded area. The set of undominated infeasible trial points $`U_k`$ is indicated by arrows. It contains four elements, three of them with a constraint violation function value less than $`h^{\max}_k`$. The one with the best objective function value is $`(h^I_k, f^I_k)`$. Notice that this new incumbent was not necessarily generated during iteration $`k - 1`$. It belongs to $`V_k`$ but could have been generated at any iteration prior to iteration $`k`$." (p. 449)
- "We propose in section 2.4 an update rule for $`h^{\max}_k`$ that ensures the analogous result for $`I_k`$." (p. 450); "if $`I_k \ne \emptyset`$, then $`I_\ell \ne \emptyset`$ at every iteration $`\ell \ge k`$." (p. 453)
- Eq. (2.2) assigns $`h^I_k`$ from "any" $`x \in I_k`$; whether all points of $`I_k`$ share one $`h`$ value is not stated: U2.
- "Once the incumbents sets $`F_k`$ and $`I_k`$ and incumbent values $`(0, f^F_k)`$ and $`(h^I_k, f^I_k)`$ are updated by the above definitions at the start of an iteration, the goal during the iteration is to change one of the incumbents. This occurs by construction when a trial point that dominates one of the incumbents is generated. When no such points are generated during an iteration, other measures must be taken. If the set $`V_{k+1}`$ contains at least one infeasible point with a smaller constraint violation function value than $`h^I_k`$, then the barrier threshold is reduced to the largest value less than $`h^I_k`$. Otherwise, the algorithm will refine the exploration in the space of variables." (p. 450)
- What the algorithm returns: M1.

### 5.6 Definitions 2.4 and 2.5, Eq. (2.3): mesh, poll size and frame
- Page: 450–451 [PDF 6–7]
- Verified:

Definition 2.4, "At iteration $`k`$, the current mesh is"

```math
M_k = \{x + \Delta^m_k D z : x \in V_k, z \in \mathbb{N}^{n_D}\},
```

"where $`D = GZ \in \mathbb{R}^{n \times n_D}`$ is a positive spanning matrix for some nonsingular matrix $`G \in \mathbb{R}^{n \times n}`$ and integer matrix $`Z \in \mathbb{Z}^{n \times n_D}`$."

Eq. (2.3), the poll size parameter "must, however, be tied to the mesh size parameter in a way that satisfies"

```math
\lim_{k \in K} \Delta^m_k = 0 \text{ if and only if } \lim_{k \in K} \Delta^p_k = 0 \text{ for every infinite subset of indices } K. \qquad (2.3)
```

Definition 2.5: "At iteration $`k`$, $`D_k(x)`$ is said to be a set of frame directions around a frame center $`x \in V_k`$ if $`D_k(x)`$ is a finite set of directions in $`\mathbb{N}^n`$ such that for each $`d \in D_k(x)`$,
- $`d \ne 0`$ can be written as a nonnegative integer combination of the directions in $`D`$, and $`d = Du`$ for some vector $`u \in \mathbb{N}^{n_D}`$ that may depend on the iteration number $`k`$ and on $`x`$;
- the distance from the frame center $`x`$ to $`x + \Delta^m_k d`$ is bounded above by a multiple of the poll size parameter: $`\Delta^m_k \lVert d \rVert \le \Delta^p_k \max\{\lVert d' \rVert : d' \in D\}`$."

Notes:
- "every trial point must be chosen on an underlying mesh defined on the space of variables whose fineness or coarseness is dictated by a nonnegative scalar called the mesh size parameter $`\Delta^m_k`$." (p. 450)
- "Note that $`D`$, $`G`$, and $`Z`$ are fixed matrices, independent of the iteration number $`k`$. Frequent choices for these matrices are $`G = I_n`$, the $`n \times n`$ identity matrix, and $`D = Z = [I_n\thinspace {-I_n}]`$. For convenience, the matrix $`D`$ will often be treated as a set: $`d \in D`$ signifies that $`d`$ is a column of $`D`$. The mesh structure allows a convergence analysis without requiring sufficient decrease conditions to accept new incumbent solutions." (p. 450)
- "For example, one may set $`\Delta^p_k = \sqrt{\Delta^m_k}`$ (as in [7]) so that the poll size parameter goes to zero slower than the mesh size parameter." (p. 451) Units: U3.
- "This last definition is the fundamental difference between GPS and MADS. In GPS, $`\Delta^p_k = \Delta^m_k`$, and the directions in the set $`D_k`$ are restricted to be chosen from the fixed set $`D`$. In MADS, the number of candidate directions in $`D_k(\cdot)`$ grows without bound as $`\Delta^m_k`$ goes to zero." (p. 451)
- "$`\mathbb{N}^n`$" in Def. 2.5: E1.
- In the paper, $`\Delta^p_k`$ is called the poll size parameter; "frame size" is spec wording for the code name only.

### 5.7 Definition 2.6: poll set under the progressive barrier
- Page: 451 [PDF 7]
- Verified:

```math
P_k = \begin{cases} P_k(x^F_k) & \text{for some some } x^F_k \in F_k \text{ if } I_k = \emptyset, \cr P_k(x^I_k) & \text{for some some } x^I_k \in I_k \text{ if } F_k = \emptyset, \cr P_k(x^F_k) \cup P_k(x^I_k) & \text{for some } x^F_k \in F_k \text{ and } x^I_k \in I_k, \text{ otherwise,} \end{cases}
```

"where $`P_k(x) = \{x + \Delta^m_k d : d \in D_k(x)\} \cap X \subset M_k`$ is called a frame around $`x`$." (Def. 2.6)

Notes:
- "for some some" is printed so [sic] in the first two cases.
- "In MADS-EB, the poll set was always constructed around a feasible point, since any infeasible point was rejected by the barrier. In the present MADS-PB approach, we need to adapt the definition of the poll set." (p. 451)
- "Unlike the freedom of the search step, the poll step is more rigidly defined. It consists of a local exploration around incumbent solutions in $`F_k`$ and $`I_k`$." (p. 451)
- The case $`F_k = I_k = \emptyset`$ is not listed; under A1 and Sec. 5.5 one of the two is nonempty for $`k \ge 0`$ (spec wording, from A1: $`x_0 \in V_0`$ with $`h(x_0) \le h^{\max}_0`$ and finite $`f(x_0)`$).
- The paper's own choice of $`D_k`$ (LTMADS) and of primary and secondary poll centers: Sec. 9.1.

### 5.8 Iteration classification, Eqs. (2.4), (2.5): mesh and barrier update
- Page: 451–453 [PDF 7–9]
- Verified:

"After the poll and search steps are completed, the algorithm has evaluated $`f`$ and $`h`$ at one or more trial points. At the end of iteration $`k`$, $`V_{k+1}`$ contains all the trial points since the algorithm was initiated. The function values of the points in $`V_{k+1}`$ govern the way that the mesh size parameter $`\Delta^m_{k+1}`$ and the barrier thresholds $`h^{\max}_{k+1}`$ are updated." (pp. 451–452)

Classification (p. 452), quoted:
- "Iteration $`k`$ is said to be dominating whenever a trial point $`y \in V_{k+1}`$ that dominates an incumbent is generated, i.e., when

```math
h(y) = 0 \text{ and } f(y) < f^F_k, \quad \text{or} \quad h(y) > 0 \text{ and } y \prec x \text{ for all } x \in I_k.\text{"}
```

- "Iteration $`k`$ is said to be improving if it is not dominating, but if there is an infeasible solution $`y \in V_{k+1}`$ with a strictly smaller value of $`h`$, i.e., when

```math
0 < h(y) < h^I_k \text{ and } f(y) > f^I_k.\text{"}
```

- "Iterations that are neither dominating nor improving are called unsuccessful iterations. This happens when every trial point $`y \in V_{k+1}`$ is such that

```math
h(y) = 0 \text{ and } f(y) \ge f^F_k, \quad \text{or} \quad h(y) = h^I_k \text{ and } f(y) \ge f^I_k, \quad \text{or} \quad h(y) > h^I_k.\text{"}
```

Mesh update, "given a fixed rational number $`\tau > 1`$ and two integers $`w^- \le -1`$ and $`w^+ \ge 0`$, the mesh size parameter is updated as follows" (p. 453):

```math
\Delta^m_{k+1} = \tau^{w_k}\Delta^m_k \quad \text{for some } w_k \in \begin{cases} \{0, 1, \ldots, w^+\} & \text{if iteration } k \text{ is dominating,} \cr \{0\} & \text{if iteration } k \text{ is improving,} \cr \{w^-, w^- + 1, \ldots, -1\} & \text{if iteration } k \text{ is unsuccessful.} \end{cases} \qquad (2.4)
```

"Typical choices [7] are $`\tau = 4`$, and $`w^+ = -w^- = 1`$." (p. 453)

Barrier update, "The update rules for the barrier threshold are" (p. 453):

```math
h^{\max}_{k+1} = \begin{cases} \displaystyle\max_{y \in V_{k+1}} \{h(y) : h(y) < h^I_k\} & \text{if iteration } k \text{ is improving,} \cr h^I_k & \text{otherwise.} \end{cases} \qquad (2.5)
```

Notes:
- "A dominating iteration generates a trial point that dominates an incumbent. An improving iteration is not dominating, but it improves the feasibility of the infeasible incumbents, and so it replaces the infeasible incumbent set. Unsuccessful iterations are neither dominating nor improving." (p. 452)
- Figure 2.3, "Mesh size and barrier threshold update rules" (p. 453), boxes under the three panels: dominating "$`\Delta_{k+1} \ge \Delta_k`$, $`h^{\max}_{k+1} = h^I_k`$"; improving "$`\Delta_{k+1} = \Delta_k`$, $`h^{\max}_{k+1} < h^I_k`$"; unsuccessful "$`\Delta_{k+1} < \Delta_k`$, $`h^{\max}_{k+1} = h^I_k`$". $`\Delta`$ without superscript is as printed.
- Three subcases of a dominating iteration: "First, it is possible that a trial point that improves the feasible incumbent is generated and that no trial point dominates the infeasible one. In that case, the consequence of the update rules is that $`(h^I_{k+1}, f^I_{k+1}) = (h^I_k, f^I_k)`$, but $`f^F_{k+1} < f^F_k`$. Second, it is possible that a dominant trial point $`t`$, with $`h(t) = h^I_k > 0`$ is generated. In that case, the consequence of the incumbent update rules (Definitions 2.1 and 2.3) is that $`h^I_{k+1} = h^I_k`$, but $`f^I_{k+1} < f^I_k`$. The last possibility is that $`h^I_{k+1} < h^I_k`$ and $`f^I_{k+1} \le f^I_k`$." (p. 453)
- "Consequences of the barrier threshold update rule (2.5) are that $`h^{\max}_k`$ is nonincreasing with respect to $`k`$, and if $`I_k \ne \emptyset`$, then $`I_\ell \ne \emptyset`$ at every iteration $`\ell \ge k`$." (p. 453); also "The barrier threshold $`h^{\max}_k`$ is nonincreasing with the iteration number $`k`$" (p. 448). The case $`I_k = \emptyset`$ in the "otherwise" branch: A1.
- The poll size parameter is updated "according to (2.3)" (Figure 2.4, p. 454), which constrains it only in the limit; no rule for $`\Delta^p_{k+1}`$ is printed beyond the example $`\Delta^p_k = \sqrt{\Delta^m_k}`$ (Sec. 5.6) and the Appendix A instance (not transcribed): U4.
- Worked example of the classification on Figure 2.2 (pp. 452–453): "In the case where $`0 < h(p^1) < h(p^4) < h(x^I_k)`$ and $`f(p^1) > f(p^4) > f(x^I_k)`$, the next infeasible incumbent set would be $`I_{k+1} = \{p^4\}`$, and iteration $`k`$ would be improving because $`h(p^4) < (h(x^I_k)`$, but $`p^4 \nprec x^I_k`$. The iteration would have been dominating if instead $`f(p^4) \le f(x^I_k)`$ or, of course, if either $`f(p^2)`$ or $`f(p^3)`$ were strictly less than $`f(x^F_k)`$." The unmatched parenthesis in "$`(h(x^I_k)`$" is as printed. Spec wording: here Eq. (2.5) gives $`h^{\max}_{k+1} = h(p^4)`$, both $`p^1`$ and $`p^4`$ are undominated and within the barrier, and Def. 2.3 at iteration $`k + 1`$ takes $`p^4`$ for its smaller $`f`$; the incumbent sets of iteration $`k + 1`$ use $`h^{\max}_{k+1}`$, in the order of Figure 2.4 (Parameter update, then Incumbent definition).

### 5.9 Figure 2.4: the MADS-PB algorithm
- Page: 454 [PDF 10]
- Verified:

Transcribed from the box "A MADS-PB algorithm for constrained optimization" (Figure 2.4):

- "Initialization (given a set of initial points $`V_0`$ that satisfies Assumption A1):
  - Define the mesh matrices $`G`$ and $`Z`$ as in Definition 2.4, and mesh parameters $`\tau`$, $`w^-`$, and $`w^+`$ as in (2.4), and $`0 < \Delta^m_0 \le \Delta^p_0`$.
  - (Optional) Define the frame trigger $`\rho > 0`$ as in Definition 2.7.
  - Set the iteration counter $`k \leftarrow 0`$."
- "Incumbent definition: Define the incumbent sets $`F_k`$ and $`I_k`$ as in Definitions 2.1 and 2.3, and incumbent values $`f^F_k`$ and $`(h^I_k, f^I_k)`$ as in (2.1) and (2.2)."
- "Search: Evaluate $`h`$ and $`f`$ on a finite set $`S_k`$ of trial points in $`X`$ on the current mesh $`M_k`$ as in Definition 2.4. This step is optional, i.e., $`S_k = \emptyset`$ is allowed. If an improving or dominating point is found in $`S_k`$, then the search may terminate, skip the next Poll step, and go directly to the parameter update step. Otherwise, the algorithm must go to the poll step."
- "Poll: Evaluate $`h`$ and $`f`$ on the poll set $`P_k`$ of trial points in $`X`$ on the current mesh $`M_k`$ as in Definition 2.6 (optional: use Definition 2.7). This step may terminate opportunistically, i.e., if a better point is found before every point in the poll set has been evaluated as a trial point."
- "Parameter update:
  - Define $`V_{k+1}`$ to be the union of $`V_k`$ with the sets of points in $`X`$ visited in the search and poll steps.
  - Classify the iteration as being dominating, improving, or unsuccessful and update $`\Delta^m_{k+1}`$ according to (2.4), and $`\Delta^p_{k+1}`$ according to (2.3).
  - Update the barrier threshold $`h^{\max}_{k+1}`$ as in (2.5).
  - Increase $`k \leftarrow k + 1`$ and go back to the Incumbent definition step."

Notes:
- Search step: "In the search step, any number of trial points may be generated as long as they belong to the mesh $`M_k`$, and the strategy to identify them terminates in finite time. The search strategy may, for example, be based on a heuristic exploration of the domain, or it may employ surrogate functions based on response surfaces, interpolatory models, or simplified physics models." (pp. 450–451)
- "Notice that if the initial set $`V_0`$ contains a feasible point and if $`h^{\max}_0 = 0`$, then the algorithm reduces to MADS-EB [7]." (p. 454) See A1.
- The box has no stopping step: Sec. 9.3 and M2.
- Whether points outside $`X`$ count as evaluations: "the sets of points in $`X`$ visited" (Parameter update) and "Of course this might be mitigated in some problems for which checking the constraints may be less expensive than computing the objective function, and neither MADS version asks for function values at points outside $`X`$ [25]." (p. 447)

## 6. Constitutive relations and correlations
Not applicable: an optimisation-method paper.

## 7. Boundary and initial conditions
Not applicable: there are no process steps. The algorithm's initialisation is in Sec. 5.9.

## 8. Parameters
The algorithm's parameters are defined in Secs. 5.6, 5.8 and 5.9; their values as used or suggested in the paper are listed here.

### 8.1 Algorithm parameters stated in the text

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| $`h^{\max}_0`$ | initial barrier threshold | "can be fixed by the user. Alternatively, the default value implemented in our code is $`h^{\max}_0 = \infty`$" | — | $`\infty`$ | as $`h`$ | p. 448 | |
| $`h^{\max}_k`$ | barrier threshold of the extreme barrier | "$`h^{\max}_k = 0`$ for all $`k`$" | — | 0 | as $`h`$ | p. 448 | |
| $`\tau`$ | mesh update basis, Eq. (2.4) | "Typical choices [7] are $`\tau = 4`$" | — | 4 | — | p. 453 | |
| $`w^+`$, $`w^-`$ | mesh update exponents, Eq. (2.4) | "$`w^+ = -w^- = 1`$" | — | 1, −1 | — | p. 453 | |
| $`\Delta^p_k`$ | poll size parameter | "one may set $`\Delta^p_k = \sqrt{\Delta^m_k}`$ (as in [7])" | — | see U3, U4 | as $`x`$ | p. 451 | |
| $`G`$, $`D`$, $`Z`$ | mesh matrices | "Frequent choices ... $`G = I_n`$ ... and $`D = Z = [I_n\thinspace {-I_n}]`$"; runs: "$`D = [I_k\thinspace {-I_k}]`$ is the standard $`2n`$ set of coordinate directions" (E2) | — | — | — | pp. 450, 461 | |

### 8.2 Derived values
None.

### 8.3 Not given in the paper
Each row cites its open item in section 12.

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| $`\Delta^m_0`$, $`\Delta^p_0`$ | values of the initial mesh and poll size parameters for a general problem | not given (M3) | — | — | as $`x`$ | Figure 2.4, p. 454 | |
| — | stopping criterion of the algorithm | not given (M2) | — | — | — | Figure 2.4, p. 454 | |

## 9. Numerical method used in the source
For information only: this project's own choices, where different, are logged in `docs/deviations.md`.

### 9.1 Poll directions and poll centers (LTMADS)
- Page: 454–455 [PDF 10–11]
- Verified:

- "We refer the reader to section 4.1 of [7] for an explicit way to construct the positive basis $`D_k`$ used to construct a frame. This construction satisfies the requirements of Definition 2.6 and depends only on the mesh and poll size parameters $`\Delta^m_k`$ and $`\Delta^p_k`$. The set $`D_k`$ is constructed by first generating a direction $`b_k`$ and then completing it to a positive basis $`B_k`$. This is done in such a way that $`\cup_{k=1}^\infty \{\frac{b_k}{\lVert b_k \rVert}\}`$ is dense in the unit sphere with probability 1 (see Theorem 4.3 in [7] and [4]). MADS with this choice of $`D_k`$ is called LTMADS." (p. 454)
- "At each iteration, there are either one or two frame centers. When $`F_k = \emptyset`$ or $`I_k = \emptyset`$, then there is only one frame center, called $`x^1`$. That frame center is then called the primary frame center and is arbitrarily chosen in whichever of $`F_k`$ or $`I_k`$ is nonempty (by A1). The poll set will simply be $`P_k = P_k(x^1) = \{x^1 + \Delta^m_k d : d \in D_k(x^1)\}`$, where $`D_k(x^1)`$ is the positive basis constructed in [7] (it is denoted by $`D_k`$ in that reference). In the event that both $`F_k`$ and $`I_k`$ are nonempty, a secondary frame center $`x^2`$ will be chosen as well as a primary poll center." (pp. 454–455)
- How the primary and secondary centers are chosen (Def. 2.7, trigger $`\rho`$): not transcribed (Sec. 2).

### 9.2 Cache of evaluated points
- Page: 448 [PDF 4]
- Verified:

- "In practice, when the functions are expensive to evaluate, the set $`V_k`$ is stored in a cache and is consulted every time a trial point is generated. This saves computational time, since our target optimization problems typically require a significant amount of work to evaluate the functions. In the problems for which a cache is not desired, the set $`V_k`$ is not entirely stored: Only the feasible incumbents and infeasible undominated points presented in Definitions 2.1 and 2.2 are kept in memory." (p. 448)
- "We will use $`V_k \subset X \subseteq \mathbb{R}^n`$ to represent the set of points where $`f`$ and all the $`c_j`$ function values have been evaluated by the start of iteration $`k`$. This means that all points of $`V_k`$ satisfy the unrelaxable constraints. Each set $`V_k`$ contains a finite number of points. The set of initial points is $`V_0`$ and may contain feasible and infeasible points with respect to the relaxable constraints." (p. 448)

### 9.3 Settings and stopping rule of the paper's runs
- Page: 455, 461, 462, 464, 466 [PDF 11, 17, 18, 20, 22]
- Verified:

- "The set of directions $`D = [I_k\thinspace {-I_k}]`$ is the standard $`2n`$ set of coordinate directions. The poll step is prematurely terminated as soon as an incumbent is dominated." (p. 461) $`I_k`$ in $`D`$: E2.
- Randomness: "Due to the randomness present in the LTMADS algorithm, the reported results are the average of five distinct calls with different random seeds." (p. 461) No seed values are given.
- Stopping: the algorithm of Figure 2.4 has no termination step (M2). The runs stop on an evaluation budget: "The algorithms are terminated at the 2000th function evaluation." (p. 462); "The algorithm terminates at the 600$`n`$th function evaluation, as in [7]." (p. 464); "The algorithm terminates at the 600$`n`$th function evaluation." (p. 466).
- Context only, not a stopping rule: "Combining Assumption A2 with the mesh structure was shown in [7] to be enough to ensure that $`\liminf_k \Delta^m_k = 0`$." (p. 455)

## 10. Reported quantities and their definitions

### 10.1 Algorithm output

| Quantity | Definition | Eq. | Page | Verified |
|---|---|---|---|---|
| best feasible and best infeasible point | not defined as an output; the incumbents $`F_k`$, $`I_k`$ and values $`f^F_k`$, $`(h^I_k, f^I_k)`$ are defined per iteration (Sec. 5.5). What is returned at termination is not stated (M1). The runs report "the incumbent feasible objective function value versus the number of evaluations" (p. 462). | Def. 2.1, 2.3; (2.1), (2.2) | 449, 462 | |

### 10.2 Failed evaluations

| Quantity | Definition | Eq. | Page | Verified |
|---|---|---|---|---|
| failed evaluation | "the functions defining the problem often are provided as black-box computer codes. The codes read input variables and output some values, or else they may fail to return a value for various reasons. In this case, the function value is set to infinity." | (1.1): $`f, c_j : X \to \mathbb{R} \cup \{\infty\}`$ | 447 | |
| undefined outside $`X`$ | "There might also be some constraints that must be satisfied in order for the simulation to work because the objective function $`f`$ or some constraints $`c_j`$ might not be defined outside $`X`$. These Boolean constraints are incorporated in the set $`X`$, and $`X`$ is handled by the proposed algorithm through the EB approach." | — | 447 | |
| failure in the paper's application | styrene problem: "Each call to the black-box requires between 1 and 3 seconds and still may fail to return a value for some input parameters." | — | 468 | |

Notes: by Sec. 5.2, $`h(x) = \infty`$ for $`x \notin X`$, so such a point fails the barrier for any finite $`h^{\max}_k`$ and is never an incumbent (spec wording). Whether a point with $`f(x) = \infty`$ and finite $`h(x)`$ can enter $`F_k`$, $`U_k`$ or $`I_k`$: U1.

## 11. Validation targets
None in scope: the test problems and results of Sec. 4 are not transcribed (Sec. 2).

## 12. Ambiguities and errata
IDs by type. E, erratum: a printed item that cannot be right as printed. A, ambiguity: two places in the paper disagree, so more than one reading is possible. U, unstated: a detail the model needs is not stated. M, missing: a value, definition or reference is not given.

### 12.1 Errata (E)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| E1 | Def. 2.5, "a finite set of directions in $`\mathbb{N}^n`$", p. 451 | Each $`d \in D_k(x)`$ is $`d = Du`$ with $`u \in \mathbb{N}^{n_D}`$, and $`D`$ may have negative entries ($`D = [I_n\thinspace {-I_n}]`$, p. 450), so $`d`$ can have negative components; Figure 2.2 uses $`D_k(x^F_k) = \{(-3, 4)^T, (4, 0)^T, (-1, -4)^T\}`$ and $`D_k(x^I_k) = \{(3, -4)^T\}`$ (p. 451). | (a) UNCLEAR, p. 451: $`\mathbb{N}^n`$ is a misprint for $`\mathbb{Z}^n`$; (b) $`\mathbb{N}^n`$ as printed, contradicted by Figure 2.2 | | |
| E2 | Coordinate directions in the runs, "$`D = [I_k\thinspace {-I_k}]`$ is the standard $`2n`$ set", p. 461 | The subscript $`k`$ is the iteration counter elsewhere (p. 448); p. 450 writes $`D = Z = [I_n\thinspace {-I_n}]`$ with $`I_n`$ "the $`n \times n`$ identity matrix". | (a) UNCLEAR, p. 461: $`I_k`$ is a misprint for $`I_n`$; (b) other | | |

### 12.2 Ambiguities (A)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| A1 | Eq. (2.5) "otherwise" branch with $`I_k = \emptyset`$, p. 453 | By Eq. (2.2), $`I_k = \emptyset`$ gives $`h^I_k = \infty`$, so Eq. (2.5) sets $`h^{\max}_{k+1} = \infty`$ after any non-improving iteration. This contradicts "$`h^{\max}_k`$ is nonincreasing with respect to $`k`$" (pp. 448, 453) whenever $`h^{\max}_k < \infty`$, and "if the initial set $`V_0`$ contains a feasible point and if $`h^{\max}_0 = 0`$, then the algorithm reduces to MADS-EB" (p. 454), since with $`h^{\max}_0 = 0`$ the set $`I_0`$ is empty (Def. 2.3 requires $`0 < h(x) \le h^{\max}_k`$). Also: an improving iteration needs $`0 < h(y) < h^I_k`$, which with $`h^I_k = \infty`$ any infeasible $`y \in X`$ satisfies, if also $`f(y) > f^I_k = \infty`$, which no finite $`f(y)`$ does. | (a) as printed: $`h^{\max}_{k+1} = h^I_k`$, also when $`h^I_k = \infty`$; (b) $`h^{\max}_{k+1}`$ keeps $`h^{\max}_k`$ when $`I_k = \emptyset`$; (c) other | | |

### 12.3 Unstated (U)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| U1 | Point with $`f(x) = \infty`$ and finite $`h(x)`$, pp. 447, 448–449 | A failed evaluation sets "the function value" to infinity (p. 447); not stated whether this means $`f`$ only, every $`c_j`$, or both. With finite $`h`$ and $`f = \infty`$, Defs. 2.1–2.3 could admit the point to $`U_k`$ (it can be undominated if its $`h`$ is the least) and to $`F_k`$ or $`I_k`$ only if no finite-$`f`$ point qualifies. Assumption A1 requires $`f(x_0)`$ and $`h(x_0)`$ finite. | (a) a failed evaluation sets $`f`$ and all $`c_j`$ to $`\infty`$, so $`h = \infty`$ and the point is rejected by the barrier; (b) only the failed outputs are $`\infty`$, and Defs. 2.1–2.3 apply as written; (c) other | | |
| U2 | Ties in $`I_k`$, Eq. (2.2), p. 449 | $`(h^I_k, f^I_k) = (h(x), f(x))`$ "for any $`x \in I_k`$". Points of $`I_k`$ share the least $`f`$ (Def. 2.3) and are undominated (Def. 2.2), so they share $`h`$ too (spec wording: two points with equal $`f`$ and different $`h`$ cannot both be undominated). Which $`x \in I_k`$ (and $`x \in F_k`$) is polled is "some" (Def. 2.6), "arbitrarily chosen" (p. 454). | (a) any point, values equal; (b) other | | |
| U3 | Units of $`h`$, $`\Delta^m_k`$, $`\Delta^p_k`$, Sec. 5.2, Def. 2.5, p. 451 | The paper states no units. $`h`$ sums squares of all $`c_j`$, which is consistent only if all $`c_j`$ share one unit (or are dimensionless); $`h^{\max}_k`$ then has that unit squared. $`\Delta^m_k D z`$ is added to $`x`$, so $`\Delta^m_k`$ has the unit of $`x`$ if $`D`$ is dimensionless; Def. 2.5 gives $`\Delta^p_k`$ the same unit; the example $`\Delta^p_k = \sqrt{\Delta^m_k}`$ (p. 451) is then consistent only for dimensionless $`x`$. One scalar $`\Delta^m_k`$ for all components assumes commensurate variables. Evidence: Def. 2.4, Def. 2.5, p. 451, Sec. 5.2. | (a) variables and constraints are dimensionless (scaled), as in this project; (b) other | | |
| U4 | Update of $`\Delta^p_{k+1}`$, Figure 2.4, p. 454 | "update ... $`\Delta^p_{k+1}`$ according to (2.3)": Eq. (2.3) is a condition on limits, not an update rule. Only the example $`\Delta^p_k = \sqrt{\Delta^m_k}`$ (p. 451) and, in Appendix A, "$`\Delta^p_k = \sqrt{\Delta^m_k}`$ is doubled at dominating iterations and halved at unsuccessful ones (i.e., $`\tau = 4`$, $`w_k = w^+ = 1`$, or $`w_k = w^- = -1`$ in (2.4))" (p. 469) are given; the LTMADS construction is deferred to ref. [7], Sec. 4.1. | (a) $`\Delta^p_k = \sqrt{\Delta^m_k}`$ as in [7]; (b) other rule satisfying (2.3) | | |
| U5 | Choice of $`w_k`$ within the sets of Eq. (2.4), p. 453 | "for some $`w_k \in`$"; which element is taken is not stated except "Typical choices [7] are $`\tau = 4`$, and $`w^+ = -w^- = 1`$", which leaves $`w_k \in \{0, 1\}`$ for a dominating iteration. Appendix A uses $`w_k = w^+ = 1`$ at dominating iterations (p. 469). | (a) $`w_k = w^+`$ when dominating, $`w_k = w^-`$ when unsuccessful; (b) other | | |

### 12.4 Missing (M)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| M1 | Output of the algorithm, Figure 2.4, p. 454 | The algorithm loops without end and does not state what is returned: the best feasible point, the best infeasible point when no feasible point is found, or both. The convergence results concern both the feasible and the infeasible frame centers (Sec. 3.5, pp. 460–461, not transcribed). | open in this paper; see `docs/specs/audet2022.md` for NOMAD 4 | | |
| M2 | Stopping criterion, Figure 2.4, p. 454 | No termination step; the runs stop at an evaluation budget (Sec. 9.3). No criterion on $`\Delta^m_k`$ or $`\Delta^p_k`$ is stated. | open in this paper; see `docs/specs/audet2022.md` for NOMAD 4 | | |
| M3 | Initial $`\Delta^m_0`$, $`\Delta^p_0`$, Figure 2.4, p. 454 | Only "$`0 < \Delta^m_0 \le \Delta^p_0`$"; no value or rule for choosing them, and none for the runs of Sec. 4 ("the default parameters are used", p. 461, not given). Appendix A instance: "$`\Delta^m_0 = \Delta^p_0 = 1`$" (p. 470), for that example only. | open in this paper; see `docs/specs/audet2022.md` | | |
