# audet2022: NOMAD 4, MADS with the progressive barrier, as used by the MPC search

Status: draft

<!-- Status is draft, partly verified or verified, and is set by the user. "Verified" cells hold the user's initials and date; Claude leaves them empty. -->

## 1. Source
The citation and DOI are authoritative: every reference in this spec resolves against the version of record they identify.

- Citation: C. Audet, S. Le Digabel, V. Rochon Montplaisir and C. Tribes, "Algorithm 1027: NOMAD Version 4: Nonlinear Optimization with the MADS Algorithm", ACM Trans. Math. Softw. 48(3) (2022) Article 35, 22 pages (confirmed from the PDF, p. 35:1 [1]).
- DOI: 10.1145/3544489 (p. 35:1 [1]).
- Supporting information: none. The paper refers to the code at github.com/bbopt/nomad and www.gerad.ca/nomad (p. 35:1 [1]).
- Local copies (not in git; `docs/papers/` is ignored): `docs/papers/Audet et al., 2022 (paper).pdf` (22 PDF pages).

Page references use the journal's page numbers, not PDF page numbers, so they hold for any copy of the version of record. The pages are numbered 35:1 to 35:22; in the local copy, p. 35:n is PDF page n, given in brackets as [n]. The paper has no Nomenclature section.

Version: the paper describes "NOMAD 4" in general and compares "NOMAD version 3.9 and NOMAD version 4.2" in Table 2, "(as of June 2022)" (p. 35:19 [19]). It names no default value of any parameter. The project uses NOMAD 4.5.1 (`NOMAD_jll` in NOMAD.jl 3.0.0); nothing in the paper is stated for 4.5.1 specifically.

## 2. Scope
Short form. Used in this project by the MPC search (plan `docs/plans/mpc-closed-loop-harness.md`, Sec. 2.3 "Search", W30; tests CL10, CL24): two scaled decisions in a box, minimise $`-Re_\omega`$ subject to one black-box constraint $`Pu_{\min} - Pu(x) \le 0`$ passed as a progressive-barrier output, evaluated in blocks through NOMAD's C interface; the best feasible point is read, or the best infeasible point if none is feasible; failed evaluations are reported as failures.

Kept: the problem statement with the extreme barrier and the progressive barrier, Eq. (1) and the constraint violation function $`h`$ (Sec. 5); MADS with the progressive barrier, Algorithm 2.1, as far as it defines the mesh and frame size parameters, their update, the threshold $`h_{\max}^k`$, the incumbents, dominance, termination and what is returned (Secs. 9.1–9.3, 10); what the paper says about the search steps and poll directions of NOMAD 4 (Secs. 9.4–9.5); the cache, evaluation queue, opportunism, grouping into blocks, threads and MegaSearchPoll (Secs. 9.6–9.8); the evaluation budget (Sec. 9.3); the meaning of a failed evaluation (Sec. 9.9); the paper's statements on random seeds and determinism (Sec. 9.10).

Not transcribed (short form):
- Convergence theory: density of the normalized poll directions and the "hierarchical convergence analysis" (pp. 35:2, 35:4 [2, 4]), beyond the sentences quoted in Sec. 9.5.
- The literature review and applications of Sec. 1 (pp. 35:1–35:3 [1–3]).
- The component architecture and terminology of Secs. 3.1–3.3 (tasks Start/Run/End, Figures 1–3, QuadraticModelSearch, SpeculativeSearch, NelderMead and VariableNeighborhoodSearch as components; pp. 35:6–35:9 [6–9]), apart from the sentences on the initialization, the cache, opportunism, success, the evaluation budget and the search step quoted in Sec. 9.
- The development assumption that a blackbox evaluation costs much more time than the other algorithmic tasks (p. 35:9 [9]).
- Figure 4, the evaluation queue workflow with parallel threads (p. 35:10 [10]), and Figure 5, the MegaSearchPoll version of Mads (p. 35:11 [11]).
- The recommendation of sequential Mads for problems of dimension $`n \le 50`$ (p. 35:11 [11]).
- PsdMads and its threads (Sec. 4.5, Figures 6–7; pp. 35:11–35:13 [11–13]), apart from the determinism sentence of p. 35:16 [16] in Sec. 9.10.
- Software architecture, libraries, hot and warm restart, build and unit tests (Sec. 5, Figure 8; pp. 35:12–35:14 [12–14]).
- Computational results: data profiles, test problems, Table 1, Figures 9–12 (Sec. 6; pp. 35:14–35:18 [14–18]), apart from the seed sentences of pp. 35:15, 35:18 [15, 18] in Sec. 9.10.
- Table 2 (NOMAD 3.9 against 4.2 functionality; p. 35:19 [19]), apart from the version statement in Sec. 1, the "Full groups for evaluations [45]" row in Sec. 9.7 and the MegaSearchPoll row in Sec. 9.8; future developments (Sec. 7; pp. 35:18–35:19 [18–19]).
- The reference list (pp. 35:19–35:22 [19–22]), apart from the identification of Refs. [12], [13] and [17] in Secs. 5 and 9.1.

## 3. Nomenclature
Each meaning is sourced by the first of these that applies: (1) the paper's Nomenclature section: its wording, verbatim, with no citation; (2) an equation, table or figure number where the symbol is defined or printed, e.g. (Eq. n), (Table n), (Figure n), (SI Table n); (3) a page number, (p. n) or (SI p. n), only when no equation, table or figure applies. Wording taken from outside the Nomenclature is quoted exactly. A per-component form the equations use is noted, e.g. used per component as $`k_i`$ in Eqs. (n), (m). Wording from two places is never merged into one uncited meaning, and explanatory words added by the spec are labelled "spec wording:". "SI unit" is the unit the code uses. Where the paper's unit differs, both are noted.

The paper has no Nomenclature section, so every meaning is cited. "Alg. 2.1" is Algorithm 2.1 (p. 35:5 [5]); it counts as a numbered display. The paper states no units. The project passes scaled, dimensionless decisions (spec wording), so "—" below means dimensionless in this project; "as $`f`$" and "as $`c`$" mean the unit of the project's objective and constraint outputs.

| Symbol | Meaning | SI unit | Code name | Verified |
|---|---|---|---|---|
| $`x`$ | spec wording: the vector of variables; "$`f : \mathbb{R}^n \to \mathbb{R} \cup \{\infty\}`$ is the objective function" (p. 35:3 [3]) | — | `x` | |
| $`n`$ | spec wording: number of variables, from "$`\mathbb{R}^n`$" (p. 35:3 [3]) | — | `n` | |
| $`f`$ | "the objective function" (p. 35:3 [3]); "$`f : \mathcal{X} \subseteq \mathbb{R}^n \to \mathbb{R}\cup\{\infty\}`$" (Eq. 1) | as $`f`$ | `f` | |
| $`\Omega`$ | "the feasible region" (p. 35:3 [3]); "the entire feasible region is denoted by $`\Omega = \{x \in \mathcal{X} : c(x) \le 0\}`$" (Eq. 1) | — | `Omega` | |
| $`f_\Omega`$ | "the unconstrained extreme barrier function" (p. 35:3 [3]) | as $`f`$ | `f_Omega` | |
| $`\mathcal{X}`$ | "$`\mathcal{X}`$ is some subset of $`\mathbb{R}^n`$" (Eq. 1); "frequently taken as being $`\mathbb{R}^n`$, the space of continuous variables, or as the set of nonnegative variables $`\mathbb{R}^n_+`$" (pp. 35:3–35:4 [3–4]) | — | `X` | |
| $`c`$ | "$`c : \mathcal{X} \subseteq \mathbb{R}^n \to (\mathbb{R}\cup\{\infty\})^m`$ are functions with $`c = (c_1, c_2, \ldots, c_m)`$" (Eq. 1); used per constraint as $`c_j`$ in the definition of $`h`$ | as $`c`$ | `c` | |
| $`m`$ | spec wording: number of constraints, from "$`(\mathbb{R}\cup\{\infty\})^m`$" (Eq. 1) | — | `m` | |
| $`h`$ | "the constraint violation function $`h : \mathbb{R}^n \mapsto \mathbb{R}_+ \cup \{\infty\}`$" (p. 35:4 [4]) | (as $`c`$)² | `h` | |
| $`k`$ | "the iteration number" (p. 35:4 [4]); "iteration counter" (Alg. 2.1) | — | `k` | |
| $`h_{\max}^k`$ | "some threshold $`h_{\max}^k`$ that progressively decreases toward zero as the iteration number $`k`$ increases" (p. 35:4 [4]); "barrier threshold parameter" (Alg. 2.1) | (as $`c`$)² | `h_max` | |
| $`x^{\mathrm{feas}}`$ | "the feasible solution with the lowest value of $`f`$" (p. 35:4 [4]) | — | `x_feas` | |
| $`x^{\mathrm{inf}}`$ | "the infeasible solution with the lowest value of $`f`$ among those whose values of $`h`$ are below the threshold $`h_{\max}^k`$" (p. 35:4 [4]) | — | `x_inf` | |
| $`M^k`$ | "the mesh" at iteration $`k`$ (p. 35:4 [4]) | — | `mesh` | |
| $`\delta^k`$ | "the mesh size parameter" (p. 35:4 [4]) | — | `mesh_size` | |
| $`D`$ | "a positive spanning set of $`p`$ directions that satisfies specific requirements" (p. 35:4 [4]) | — | `D` | |
| $`p`$ | spec wording: number of directions in $`D`$, from "$`D \in \mathbb{R}^{n \times p}`$" (p. 35:4 [4]) | — | `p` | |
| $`y`$ | spec wording: integer coefficients of the mesh, "$`y \in \mathbb{N}^p`$", then "$`y \in \mathbb{Z}^n`$" (p. 35:4 [4]) | — | `y` | |
| $`S^k`$ | "any finite number of mesh points in the set named $`S^k`$" (p. 35:4 [4]); "a finite subset $`S^k`$ of the mesh $`M^k`$" (Alg. 2.1) | — | `search_set` | |
| $`\Delta^k`$ | "a frame size parameter $`\Delta^k`$, which is always greater than or equal to the mesh size parameter $`\delta^k`$" (p. 35:4 [4]) | — | `frame_size` | |
| $`\Delta^0`$ | "initial frame size parameter" (Alg. 2.1) | — | `initial_frame_size` | |
| $`P^k`$ | "the poll set" (p. 35:4 [4]); "a poll set constructed around $`x^{\mathrm{feas}}`$ and $`x^{\mathrm{inf}}`$ using positive spanning sets" (Alg. 2.1) | — | `poll_set` | |
| $`\prec_f`$ | "The feasible point $`x \in \Omega`$ is said to dominate $`y \in \Omega`$, denoted $`x \prec_f y`$, when $`f(x) < f(y)`$." (p. 35:4 [4]) | — | `dominates_f` | |
| $`\prec_h`$ | "The infeasible point $`x \in \mathcal{X} \setminus \Omega`$ is said to dominate $`y \in \mathcal{X} \setminus \Omega`$, denoted $`x \prec_h y`$, when $`f(x) \le f(y)`$ and $`h(x) \le h(y)`$ with at least one strict inequality." (p. 35:4 [4]) | — | `dominates_h` | |
| $`V`$ | "the cache, i.e., the set of all points visited since the algorithm was started" (p. 35:4 [4]) | — | `cache` | |
| $`t`$ | spec wording: a trial point, as in "for some $`t`$ in a finite subset $`S^k`$" and "for some $`t \in P^k`$" (Alg. 2.1) | — | `t` | |
| $`v`$ | spec wording: a point of the cache, as in "$`v \in V`$" (Alg. 2.1) | — | `v` | |
| $`\tau`$ | "mesh-size adjustment parameter", "$`\tau \in (0, 1)`$, with $`\tau`$ rational" (Alg. 2.1) | — | `tau` | |
| $`\varepsilon_{\mathrm{stop}}`$ | "stopping tolerance", "$`\varepsilon_{\mathrm{stop}} \in [0, \infty)`$" (Alg. 2.1) | — | `eps_stop` | |
| $`x^0`$ | "starting point $`x^0 \in \Omega`$" (Alg. 2.1); "an initial point $`x^0`$ that is not required to be within the feasible region" (p. 35:6 [6]) (A1) | — | `x0` | |
| $`x^*`$ | "the best incumbent solution $`x^*`$ found for this problem" (p. 35:6 [6]) | — | `x_star` | |

## 4. Assumptions

| # | Assumption | Page | Verified |
|---|---|---|---|
| 1 | "There is no analytic description of the objective and/or constraint functions; there are no available derivatives, possibly because the functions are not differentiable; and the functions may occasionally fail to return valid output and may require significant computational time to evaluate." (failed evaluations: Sec. 9.9) | p. 35:2 [2] | |

## 5. Governing equations

### 5.1 Unnumbered: problem with the extreme barrier
- Page: 35:3 [3]
- Verified:

```math
\min_x \left\{ f(x) \;:\; x \in \Omega \right\}
```

```math
f_\Omega(x) \;:=\; \begin{cases} f(x) & \text{if } x \in \Omega, \cr \infty & \text{if } x \notin \Omega. \end{cases}
```

Notes: "The original Mads article [12] handled the constraint set by minimizing the unconstrained extreme barrier function $`f_\Omega : \mathbb{R}^n \to \mathbb{R} \cup \{\infty\}`$" (p. 35:3 [3]). Ref. [12] is Audet and Dennis 2006 (p. 35:20 [20]). The paper does not name the output type "EB" (M1).

### 5.2 Eq. (1): problem for the progressive barrier
- Page: 35:3 [3]
- Verified:

```math
\min_{x \in \mathcal{X} \subseteq \mathbb{R}^n} \left\{ f(x) \;:\; c(x) \le 0 \right\}, \qquad (1)
```

Notes: "Later, the progressive barrier [13] approach was proposed to exploit the amount by which constraints are violated. The optimization problem is redefined as" Eq. (1) (p. 35:3 [3]). Ref. [13] is Audet and Dennis 2009 (p. 35:20 [20]). $`\Omega = \{x \in \mathcal{X} : c(x) \le 0\}`$. In this project $`m = 1`$ and $`c_1(x) = Pu_{\min} - Pu(x)`$ (plan Sec. 2.3; spec wording). How bounds on the variables enter, as $`\mathcal{X}`$ or as constraints in $`c`$, is not stated (U1). The paper does not name the output type "PB" (M1).

### 5.3 Unnumbered: constraint violation function
- Page: 35:4 [4]
- Verified:

```math
h(x) \;:=\; \begin{cases} \displaystyle\sum_{j=1}^{m} \left( \max\{c_j(x), 0\} \right)^2 & \text{if } x \in \mathcal{X}, \cr \infty & \text{otherwise.} \end{cases}
```

Notes: squared positive parts, summed over the $`m`$ constraints. "The fundamental properties of the constraint violation function are that it is nonnegative, and it equals zero if and only if $`x`$ belongs to $`\Omega`$. The approach allows infeasible points whose value of $`h`$ is below some threshold $`h_{\max}^k`$ that progressively decreases toward zero as the iteration number $`k`$ increases." (p. 35:4 [4]). The domain is printed as $`h : \mathbb{R}^n \mapsto \mathbb{R}_+ \cup \{\infty\}`$ here and in Alg. 2.1, while $`c`$ is defined on $`\mathcal{X}`$; the second case covers $`x \notin \mathcal{X}`$.

## 6. Constitutive relations and correlations
None in scope.

## 7. Boundary and initial conditions
None in scope. The initial point is in Sec. 9.1 (step 0) and A1.

## 8. Parameters

### 8.1 Algorithm 2.1, step 0: initialization
The paper gives the admissible range of each parameter, not a value.

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| $`\Delta^0`$ | "initial frame size parameter" | $`\Delta^0 \in (0, \infty)`$ | — | set by the project's config | — | Alg. 2.1, p. 35:5 [5] | |
| $`\tau`$ | "mesh-size adjustment parameter" | $`\tau \in (0, 1)`$, "with $`\tau`$ rational" | — | not set by the project; the value in NOMAD 4 is not given (M3) | — | Alg. 2.1, p. 35:5 [5] | |
| $`h_{\max}^0`$ | "barrier threshold parameter" | $`h_{\max}^0 = \infty`$ | — | $`\infty`$ | (as $`c`$)² | Alg. 2.1, p. 35:5 [5] | |
| $`\varepsilon_{\mathrm{stop}}`$ | "stopping tolerance" | $`\varepsilon_{\mathrm{stop}} \in [0, \infty)`$ | — | set by the project's config (M2) | — | Alg. 2.1, p. 35:5 [5] | |
| $`k`$ | "iteration counter" | $`k \leftarrow 0`$ | — | 0 | — | Alg. 2.1, p. 35:5 [5] | |

### 8.2 Not given in the paper
Each row cites its open item in section 12. The project sets these by NOMAD's parameter names, which the paper does not give; the plan takes the names from NOMAD's own documentation (plan Sec. 2.3).

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| — | evaluation budget (`MAX_BB_EVAL`): name and default | not given; the budget is mentioned on pp. 35:8, 35:10 [8, 10] | — | — | — | M2 | |
| — | minimum mesh size and minimum frame size: names, defaults, relation to $`\varepsilon_{\mathrm{stop}}`$ | not given | — | — | — | M2 | |
| — | initial mesh size: name and relation to $`\Delta^0`$ | not given | — | — | — | M2 | |
| — | block size (`BB_MAX_BLOCK_SIZE`): name and default | not given; "a given maximum group size" (p. 35:9 [9]) | — | — | — | M4 | |
| — | poll direction type: name and default | not given | — | — | — | U3 | |
| — | seed: name, default and what it seeds | not given | — | — | — | M5 | |
| — | output types `OBJ`, `PB`, `EB` | not given | — | — | — | M1 | |

## 9. Numerical method used in the source
For information only: this project's own choices, where different, are logged in `docs/deviations.md`.

### 9.1 Algorithm 2.1: MADS with the progressive barrier
- Page: 35:5 [5]
- Verified:

Transcribed line by line (layout of the printed algorithm):

> ALGORITHM 2.1: Mesh adaptive direct search with the progressive barrier (Mads)
>
> Given $`f : \mathbb{R}^n \mapsto \mathbb{R} \cup \{\infty\}`$, $`h : \mathbb{R}^n \mapsto \mathbb{R}_+ \cup \{\infty\}`$ and starting point $`x^0 \in \Omega`$
>
> 0. Initialization: $`\Delta^0 \in (0, \infty)`$ initial frame size parameter; $`\tau \in (0, 1)`$, with $`\tau`$ rational, mesh-size adjustment parameter; $`h_{\max}^0 = \infty`$ barrier threshold parameter; $`\varepsilon_{\mathrm{stop}} \in [0, \infty)`$ stopping tolerance; $`k \leftarrow 0`$ iteration counter
> 1. Parameter Update: set the mesh size parameter to $`\delta^k = \min\{\Delta^k, (\Delta^k)^2\}`$; let $`x^{\mathrm{feas}}`$ and $`x^{\mathrm{inf}}`$ be the two incumbent solutions
> 2. Search: if $`t \prec_f x^{\mathrm{feas}}`$ or $`t \prec_h x^{\mathrm{inf}}`$ for some $`t`$ in a finite subset $`S^k`$ of the mesh $`M^k`$, set $`\Delta^{k+1} \leftarrow \tau^{-1} \Delta^k`$, $`h_{\max}^{k+1} \leftarrow h(x^{\mathrm{inf}})`$ and go to 4; otherwise go to 3
> 3. Poll: let $`P^k`$ be a poll set constructed around $`x^{\mathrm{feas}}`$ and $`x^{\mathrm{inf}}`$ using positive spanning sets;
>    if $`t \prec_f x^{\mathrm{feas}}`$ or $`t \prec_h x^{\mathrm{inf}}`$ for some $`t \in P^k`$, set $`\Delta^{k+1} \leftarrow \tau^{-1} \Delta^k`$ and $`h_{\max}^{k+1} \leftarrow h(x^{\mathrm{inf}})`$;
>    else, if $`0 < h(t) < h(x^{\mathrm{inf}})`$ for some previously evaluated point $`t`$, set $`\Delta^{k+1} = \Delta^k`$ and $`h_{\max}^{k+1} \leftarrow \max\{h(v) : h(v) < h(x^{\mathrm{inf}}), v \in V\}`$;
>    otherwise set $`\Delta^{k+1} \leftarrow \tau \Delta^k`$ and $`h_{\max}^{k+1} \leftarrow h(x^{\mathrm{inf}})`$
> 4. Termination: if $`\Delta^k \ge \varepsilon_{\mathrm{stop}}`$, increment $`k \leftarrow k + 1`$ and go to 1; otherwise stop and return the incumbents $`x^{\mathrm{feas}}`$ and $`x^{\mathrm{inf}}`$

Notes:
- Initialization in NOMAD 4: "The Start task of the Mads component executes the Initialization component referring to Step 0 in Algorithm 2.1. As illustrated in the left part of Figure 2, the Run task of the Initialization component first performs the mesh initialization and then conducts the provided initial point evaluation. The task Evaluate $`x^0`$ in Figure 2 is identical to the previously described tasks Insert trials point in evaluation queue and Evaluate trial points in queue, with the trial point set to the initial point $`x^0`$. The Run task of the Initialization component concludes with the initialization of the progressive barrier parameters to handle the constraints." (pp. 35:7–35:8 [7–8]). The starting point is evaluated (A1).
- The three outcomes of an iteration: a dominating point found (search or poll) enlarges the frame by $`\tau^{-1}`$; an improvement in $`h`$ only (step 3, middle branch) keeps the frame size and lowers $`h_{\max}`$; otherwise the frame shrinks by $`\tau`$.
- The search step, when successful, skips the poll ("go to 4").
- "A high-level description of the progressive barrier is found in Chapter 12 of [17] and the detailed presentation appears in [13]." (p. 35:5 [5]). Ref. [17] is Audet and Hare 2017; [13] is Audet and Dennis 2009 (p. 35:20 [20]).
- The paper presents Alg. 2.1 with a scalar $`\Delta^k`$ and $`\delta^k`$; whether NOMAD 4 keeps one size per variable is not stated (U2).

### 9.2 Mesh and frame
- Page: 35:4 [4]
- Verified:

```math
M^k \;:=\; \left\{ x + \delta^k D y \;:\; x \in \{x^{\mathrm{feas}}, x^{\mathrm{inf}}\},\; y \in \mathbb{N}^p \right\} \subset \mathbb{R}^n
```

"where $`\delta^k \in \mathbb{R}`$ is the mesh size parameter and $`D \in \mathbb{R}^{n \times p}`$ is a positive spanning set of $`p`$ directions that satisfies specific requirements. The simplest possible set $`D`$ is the union of all positive and negative coordinate directions and is the one implemented in NOMAD, hence the following redefinition of the mesh at iteration $`k`$:"

```math
M^k \;:=\; \left\{ x + \delta^k y \;:\; x \in \{x^{\mathrm{feas}}, x^{\mathrm{inf}}\},\; y \in \mathbb{Z}^n \right\} \subset \mathbb{R}^n .
```

- "Both these steps generate trial points, which are candidates for evaluation, on a discretization of $`\mathcal{X}`$ called the mesh." (p. 35:4 [4])
- "Poll points are confined to so-called frames around the incumbents $`x^{\mathrm{feas}}`$ and $`x^{\mathrm{inf}}`$. The dimension of a frame is set by a frame size parameter $`\Delta^k`$, which is always greater than or equal to the mesh size parameter $`\delta^k`$." (p. 35:4 [4])
- Mesh size from frame size: $`\delta^k = \min\{\Delta^k, (\Delta^k)^2\}`$ (Alg. 2.1, step 1; Sec. 9.1).

### 9.3 Stopping criteria and evaluation budget
- Page: 35:5, 35:8 [5, 8]
- Verified:

- Alg. 2.1, step 4: continue "if $`\Delta^k \ge \varepsilon_{\mathrm{stop}}`$", "otherwise stop and return the incumbents $`x^{\mathrm{feas}}`$ and $`x^{\mathrm{inf}}`$" (p. 35:5 [5]). The test is on the frame size $`\Delta^k`$, not on the mesh size $`\delta^k`$ (spec wording). Note: plan CL10 states "MADS stops when the mesh falls below" the minimum mesh size; that is not this paper's test, and NOMAD's minimum mesh and frame size parameters are not in this paper (M2). A conflict with the plan, not an ambiguity in the paper.
- "The Run task of the Mads component then repeatedly executes Iteration components until a termination criterion is met." (p. 35:8 [8])
- "The Mads algorithm offers the flexibility to use any type of algorithm during the search step, as long as a finite number of points is generated, they are projected on the current mesh, and the evaluation budget from the set of algorithmic parameters $`P`$ is not exceeded." (p. 35:8 [8])
- The end of the evaluation loop in an iteration when the "budget of evaluations is filled" (p. 35:10 [10]): quoted in Sec. 9.7.
- The paper does not name the budget parameter, a minimum mesh or frame size, nor state whether evaluations found in the cache count against the budget (M2).

### 9.4 Search step
- Page: 35:4, 35:8, 35:9 [4, 8, 9]
- Verified:

- "Each iteration of the Mads algorithm explores the space of variables through a global exploration called search step and a local exploration called poll step." (p. 35:4 [4])
- "The search step is flexible and allows the user to explore any finite number of mesh points in the set named $`S^k`$. NOMAD 4 proposes a one-point rudimentary line search in the direction of the previous success [12], a Nelder-Mead-inspired search step [27], and a search based on the minimization of a quadratic model [6, 31]. Additional search strategies include basic Latin hypercube sampling [50], Variable Neighborhood Search [9, 55] to escape locally optimal solutions, and others based on advanced statistical surrogates [20, 62, 63]. The Latin hypercube sampling can be also used as an initial search strategy (iteration 0, with its own evaluation budget). The user may also integrate their own search strategy." (p. 35:4 [4])
- "Each Iteration component involves respectively an Update, multiple Search, and a Poll component." (p. 35:8 [8])
- "this optimization is performed by a new instance of Mads, with the quadratic model search step disabled to avoid infinite recursion" (p. 35:9 [9]): evidence that a search step can be disabled inside NOMAD; the paper does not say which search steps run by default nor how the user switches them off (U4).
- Trial points of a search are "projected on the current mesh" (p. 35:8 [8]).

### 9.5 Poll step and directions
- Page: 35:4 [4]
- Verified:

- "The poll step follows more rigid rules than the search step. [...] The key element of the poll step is that the poll set $`P^k`$ must lie within the frames around the incumbents, and for each incumbent solution and corresponding frame, the set of directions from the incumbent to the poll points must form a positive spanning set for $`\mathbb{R}^n`$. For Mads, as $`k`$ goes to infinity, the union of these normalized directions becomes dense in the unit sphere."
- "NOMAD 3 includes many examples of poll steps, including coordinate search [33], generalized pattern search [66], and OrthoMads with $`2n`$ [3] and $`n + 1`$ [18] directions. Of these, NOMAD 4 currently implements coordinate search and OrthoMads with $`2n`$ and $`n + 1`$ directions; other simple direction strategies are also included."
- The default direction type and its parameter name are not given (U3). Section 6.3 states its runs use "the OrthoMads algorithm with $`2n`$ directions" (p. 35:18 [18]); this is a test setting, not a stated default.

### 9.6 Cache, evaluation queue and opportunism
- Page: 35:4, 35:7, 35:9 [4, 7, 9]
- Verified:

- "The set $`V`$ used in the poll step is the cache, i.e., the set of all points visited since the algorithm was started." (p. 35:4 [4])
- "When enabled, the cache contains the set of previously evaluated points, and the incumbent point is the best solution found yet. Each trial point is looked up in the cache. If it is found, it does not need to be re-evaluated. Otherwise, it is added to the evaluation queue of points to be evaluated by the blackbox. Evaluations are run, possibly in parallel when multiple cores are available. If a trial point evaluation is better than the incumbent point evaluation, it is possible to skip the points remaining in the queue and to save the cost of evaluating them: this strategy is called opportunism." (p. 35:7 [7])
- "There is a direct correspondence between some statements of Algorithm 2.1 and the tasks/subtasks. The comparison between $`f_\Omega(t)`$ and $`f_\Omega(x^k)`$ seen in the search and poll steps corresponds to the tasks Call blackbox on trial point, Retrieve evaluation, and Check for success." (p. 35:7 [7]). Success is stated here as an extreme-barrier comparison; Alg. 2.1 uses the dominance relations $`\prec_f`$ and $`\prec_h`$ (A6).
- "Regardless of the strategy used to manage the parallel evaluations, an evaluation queue is maintained to manage evaluations, in which the elements are trial points to be evaluated. It behaves as a priority queue and is implemented as a sorted vector. When a trial point is generated, it is inserted in the queue, provided that it was not previously evaluated. The trial points may be ordered so that the most promising ones are evaluated first. Sorting the points is important when opportunism is used, because when the evaluation of a point leads to a new success, the remaining points in the queue are not evaluated. Different ordering strategies are available to sort the trial points in the queue: based on the evaluations of a quadratic model, on the direction of the last success, on the order in which trial points were generated, on the lexicographic order of their coordinates, or simply mixed randomly." (p. 35:9 [9])
- Whether the cache and opportunism are on by default, the default ordering, and how opportunism applies within a block are not stated (U5).

### 9.7 Blocks and threads
- Page: 35:9, 35:10 [9, 10]
- Verified:

- Sec. 4.2 "Grouping Evaluations": "NOMAD provides the option to group trial points, with a given maximum group size, for evaluation. With this strategy, users are in charge of managing the dispatching of the groups of points, depending on the specifics of their blackbox and computers, in order to maximize core usage. It is preferable that groups be filled at maximal capacity so that all available cores are exploited. Exploratory work on filling the groups when there is an insufficient number of trial points in the queue appears in [45]." (pp. 35:9–35:10 [9–10])
- Sec. 4.3: "NOMAD manages one or more main threads and, if additional cores are available, optional secondary threads. [...] The main thread performs all algorithmic tasks, including some of the evaluations of trial points. The secondary threads only execute evaluation tasks. [...] Each thread performs one evaluation task at a time." (p. 35:10 [10])
- "In the main thread, the iterative process of dequeuing and evaluating points terminates when there are no more points in the queue or when some criterion is met (budget of evaluations is filled, opportunism condition is met, etc.). At this stage, the evaluation queue is cleared from any remaining unevaluated trial points, the progressive barrier parameters are updated, new trial points are generated, and the algorithm continues. In the meantime, the secondary threads keep on working and the iterative process of dequeuing and evaluating points goes on until the algorithm terminates in the main thread. All information relative to a trial point (success, objective, and constraint values) that is evaluated in a secondary thread is made available to the other tasks of the algorithm, and this information is taken into account in the main thread for the continuation of the algorithm." (p. 35:10 [10])
- "The management of threads is currently done using the OpenMP API [32]. The user may provide the number of threads $`n_t`$ to efficiently access the computer cores; otherwise, an OpenMP routine computes the number of available threads." (p. 35:10 [10])
- "Using OpenMP, NOMAD can handle parallel evaluations of trial points. Nevertheless, to allow distribution of evaluations using another strategy, we have the option to group the points contained in the evaluation queue into blocks of points of selected size. These points can be evaluated by any means the user finds appropriate." (p. 35:10 [10])
- Table 2 lists "Full groups for evaluations [45]" as not present in NOMAD 3.9 or 4.2, marked "Future" for 4.2 (p. 35:19 [19]).
- The block parameter name, its default, and how a partly filled block or a block with an opportunistic success is handled are not given (M4, U5).

### 9.8 MegaSearchPoll
- Page: 35:11, 35:19 [11, 19]
- Verified:

- "In every Search and Poll component of the generic Mads algorithm described in Section 2, evaluations are performed immediately after the trial points are generated. This approach generates few points, sometimes a single point, to be evaluated, which makes it difficult to exploit multiple cores for evaluations and to use parallelism at its full capacity. We developed a new combination of Search and Poll components, called MegaSearchPoll (see Figure 5). It generates all the trial points for the Search and Poll components, and only then the points are inserted in the queue and evaluated in parallel. This way, more points are evaluated at a given time. Additionally, search strategies were reworked to provide more promising points to evaluate." (p. 35:11 [11])
- "The Search components of the MegaSearchPoll cannot consist of iterative algorithms that alternate generation and evaluation of trial points." (p. 35:11 [11])
- Table 2: MegaSearchPoll present in NOMAD 4.2, not in 3.9 (p. 35:19 [19]). Whether it is on by default, and its parameter name, are not given (U6).

### 9.9 Failed evaluations
- Page: 35:2, 35:3 [2, 3]
- Verified:

- The functions "may occasionally fail to return valid output": Assumption 1 (Sec. 4; p. 35:2 [2]).
- "Allowing the objective function to take the value $`\infty`$ is useful to exclude trial points for which the evaluation failed to return valid output, for example, when the blackbox crashes or returns an error message." (p. 35:3 [3])
- $`c`$ maps into $`(\mathbb{R}\cup\{\infty\})^m`$ (Eq. 1), and $`h(x) = \infty`$ for $`x \notin \mathcal{X}`$ (Sec. 5.3).
- How a failure is signalled through the interface, whether a failed point is stored in the cache and counted in the budget, and what value of $`h`$ it receives are not stated (U7).

### 9.10 Random seeds and determinism
- Page: 35:15, 35:16, 35:18 [15, 16, 18]
- Verified:

- "Each version is launched 10 times with different random seeds, resulting in a total of 530 run instances per algorithm." (p. 35:15 [15])
- "Again, each version is launched with 10 random seeds." (p. 35:15 [15])
- "PsdMads is not a deterministic algorithm, because some of its decisions may be affected by the chronological order in which the subproblems produce solutions, which might vary from one run to another." (p. 35:16 [16])
- "Each case is launched 10 times with different random seeds, which explains why the plots in Figure 12(b) are not monotone." (p. 35:18 [18]), for runs with $`n_t = 1`$, $`n_t = 8`$ and $`n_t = 8`$ with MegaSearchPoll.
- "or simply mixed randomly" (queue ordering, p. 35:9 [9]).
- The paper does not state what the seed controls, nor that Mads with a fixed seed is deterministic, with or without parallel evaluation or blocks (M5).

## 10. Reported quantities and their definitions

### 10.1 Returned points

| Quantity | Definition | Eq. | Page | Verified |
|---|---|---|---|---|
| best feasible point $`x^{\mathrm{feas}}`$ | "the feasible solution with the lowest value of $`f`$" | — | 35:4 [4] | |
| best infeasible point $`x^{\mathrm{inf}}`$ | "the infeasible solution with the lowest value of $`f`$ among those whose values of $`h`$ are below the threshold $`h_{\max}^k`$" (U9) | — | 35:4 [4] | |
| returned at termination | "otherwise stop and return the incumbents $`x^{\mathrm{feas}}`$ and $`x^{\mathrm{inf}}`$" | Alg. 2.1, step 4 | 35:5 [5] | |
| $`x^*`$ | "Mads provides the best incumbent solution $`x^*`$ found for this problem." | — | 35:6 [6] | |

Notes: "At iteration $`k`$, there is always at least one current best-known incumbent solution" (p. 35:4 [4]); the paper does not say what is returned when no feasible point has been found, nor which point is $`x^*`$ when both incumbents exist (U8). Note: the plan's reading of the best infeasible point as "the one with the smallest constraint violation" (plan Sec. 2.3) differs from the paper's definition, which picks the lowest $`f`$ among points with $`h`$ below $`h_{\max}^k`$. A conflict with the plan, not an ambiguity in the paper; what NOMAD 4.5.1 returns as its best infeasible point is not in this paper.

## 11. Validation targets
None in scope. The paper's data profiles and test problems are not reproduced (Sec. 2).

## 12. Ambiguities and errata
IDs by type. E, erratum: a printed item that cannot be right as printed. A, ambiguity: two places in the paper disagree, so more than one reading is possible. U, unstated: a detail the model needs is not stated. M, missing: a value, definition or reference is not given.

### 12.1 Errata (E)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|

### 12.2 Ambiguities (A)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| A1 | Starting point, Alg. 2.1 (p. 35:5 [5]) and p. 35:6 [6] | Alg. 2.1 is "Given [...] starting point $`x^0 \in \Omega`$"; p. 35:6 says "an initial point $`x^0`$ that is not required to be within the feasible region". Evidence: the Initialization component "conducts the provided initial point evaluation" before "the initialization of the progressive barrier parameters" (p. 35:8 [8]; Sec. 9.1), so $`x^0`$ is evaluated whether or not it is feasible. | (a) $`x^0`$ may be infeasible (p. 35:6); (b) $`x^0 \in \Omega`$ is required (Alg. 2.1) | open | |
| A2 | $`h_{\max}^{k+1} \leftarrow h(x^{\mathrm{inf}})`$, Alg. 2.1 steps 2–3 (p. 35:5 [5]) | It is not stated whether $`x^{\mathrm{inf}}`$ is the incumbent before or after the successful trial point is accepted. | (a) $`h(x^{\mathrm{inf}})`$ of the new incumbent; (b) of the old incumbent (iteration $`k`$) | open | |
| A3 | "for some previously evaluated point $`t`$", Alg. 2.1 step 3 (p. 35:5 [5]) | Not stated whether $`t`$ ranges over $`P^k`$ (and $`S^k`$) of this iteration or over all of $`V`$; the $`h_{\max}`$ update of the same branch ranges over $`V`$. | (a) $`t \in V`$; (b) $`t`$ among this iteration's trial points | open | |
| A4 | Dimensions of $`\delta^k = \min\{\Delta^k, (\Delta^k)^2\}`$, Alg. 2.1 step 1, and of $`M^k = \{x + \delta^k y\}`$ (p. 35:4 [4]) | Comparing $`\Delta^k`$ with $`(\Delta^k)^2`$ is dimensionally consistent only if $`\Delta^k`$ is dimensionless, while $`x + \delta^k y`$ with integer $`y`$ gives $`\delta^k`$ the unit of $`x`$. With a scalar $`\delta^k`$, all variables share one scale. Evidence: Alg. 2.1 step 1; mesh definitions on p. 35:4. | (a) variables are dimensionless (as in the project's scaled decisions); (b) NOMAD scales per variable internally (not stated; U2) | open | |
| A5 | Domain of $`f`$ and $`h`$, p. 35:3 [3], Eq. (1), p. 35:4 [4], Alg. 2.1 | $`f`$ is printed as $`f : \mathbb{R}^n \to \mathbb{R}\cup\{\infty\}`$ (p. 35:3), as $`f : \mathbb{R}^n \mapsto \mathbb{R}\cup\{\infty\}`$ (Alg. 2.1) and as $`f : \mathcal{X} \subseteq \mathbb{R}^n \to \mathbb{R}\cup\{\infty\}`$ (Eq. 1); $`h`$ on $`\mathbb{R}^n`$ with $`c`$ on $`\mathcal{X}`$. Notation only; $`\Delta^{k+1} = \Delta^k`$ in step 3 is printed with "=" where the other updates use "←". | notation; no change of meaning | open | |
| A6 | Success test in the search and poll steps, p. 35:7 [7] and Alg. 2.1 steps 2–3 (p. 35:5 [5]) | p. 35:7 states that "The comparison between $`f_\Omega(t)`$ and $`f_\Omega(x^k)`$ seen in the search and poll steps" corresponds to Check for success, an extreme-barrier comparison with a single incumbent $`x^k`$; Alg. 2.1 tests $`t \prec_f x^{\mathrm{feas}}`$ or $`t \prec_h x^{\mathrm{inf}}`$ (progressive-barrier dominance, two incumbents). | (a) success by dominance (Alg. 2.1); (b) success by $`f_\Omega(t) < f_\Omega(x^k)`$ (p. 35:7) | open | |

### 12.3 Unstated (U)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| U1 | Bounds on the variables, Eq. (1) (p. 35:3 [3]) | The paper does not say how bounds are handled: as $`\mathcal{X}`$ (then $`h = \infty`$ outside), as constraints in $`c`$, or by keeping trial points inside them; nor whether a point outside the bounds is ever passed to the blackbox. Plan CL10 requires "no candidate evaluated outside" the box. | (a) part of $`\mathcal{X}`$; (b) trial points projected or rejected before evaluation; (c) other | open; not in this paper | |
| U2 | Scalar or per-variable mesh and frame sizes (pp. 35:4–35:5 [4–5]) | The paper writes $`\delta^k`$, $`\Delta^k`$ and $`\Delta^0`$ as scalars; whether NOMAD 4 sets them per variable, and how the initial and minimum sizes are given, is not stated. | (a) scalar; (b) one per variable | open | |
| U3 | Poll direction type (p. 35:4 [4]) | NOMAD 4 implements coordinate search and OrthoMads with $`2n`$ and $`n + 1`$ directions; the default and the parameter selecting it are not stated. | — | open | |
| U4 | Default search steps (pp. 35:4, 35:8–35:9 [4, 8–9]) | Which search steps run by default besides the poll, and whether the user can switch each off, are not stated; the paper shows only that the quadratic model search is disabled in its nested Mads instance. | — | open | |
| U5 | Cache, opportunism and queue order defaults (pp. 35:7, 35:9–35:10 [7, 9–10]) | "When enabled" implies the cache can be disabled; defaults for the cache, opportunism and the queue ordering, and how opportunism interacts with a block of points evaluated together, are not stated. | — | open | |
| U6 | MegaSearchPoll default (pp. 35:11, 35:19 [11, 19]) | Whether MegaSearchPoll is used by default, which changes how many trial points are queued at once and so how blocks fill, is not stated. | — | open | |
| U7 | Failed evaluations (pp. 35:2–35:3 [2–3]) | The paper says only that $`f = \infty`$ excludes points whose evaluation failed. Not stated: how a failure is reported through NOMAD's interfaces; what $`h`$ such a point gets; whether it enters the cache $`V`$; whether it counts against the evaluation budget; whether it can ever be returned as $`x^{\mathrm{feas}}`$ or $`x^{\mathrm{inf}}`$. | spec wording: with $`f = \infty`$, $`f(t) < f(x^{\mathrm{feas}})`$ cannot hold for finite $`f(x^{\mathrm{feas}})`$, so such a point cannot dominate a finite incumbent under $`\prec_f`$ | open | |
| U8 | Returned point when no feasible point exists (pp. 35:4–35:6 [4–6]) | The paper says the incumbents $`x^{\mathrm{feas}}`$ and $`x^{\mathrm{inf}}`$ are returned and that Mads provides "the best incumbent solution $`x^*`$", but not what is returned when $`x^{\mathrm{feas}}`$ does not exist, nor how the dominance tests of steps 2–3 apply while an incumbent is missing. | — | open | |
| U9 | "below the threshold $`h_{\max}^k`$" in the definition of $`x^{\mathrm{inf}}`$ (p. 35:4 [4]) | Not stated whether "below" is strict. | (a) lowest $`f`$ subject to $`h(x) < h_{\max}^k`$; (b) lowest $`f`$ subject to $`h(x) \le h_{\max}^k`$ | open | |

### 12.4 Missing (M)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| M1 | Output types `OBJ`, `PB`, `EB` | The paper defines the extreme barrier $`f_\Omega`$ (p. 35:3 [3]) and the progressive barrier, Eq. (1) and $`h`$ (pp. 35:3–35:4 [3–4]), but names no output types and does not say how an output is declared as either barrier. | NOMAD's own documentation (plan Sec. 2.3) | open | |
| M2 | Evaluation budget, initial and minimum mesh and frame sizes | Not named or defaulted in the paper. `MAX_BB_EVAL` is not printed. The only stopping parameter printed is $`\varepsilon_{\mathrm{stop}}`$ on $`\Delta^k`$ (Alg. 2.1). Whether cache hits count against the budget is not stated. | NOMAD's own documentation | open | |
| M3 | Value of $`\tau`$ | Only "$`\tau \in (0, 1)`$, with $`\tau`$ rational" (Alg. 2.1, p. 35:5 [5]). | [13] (Audet and Dennis 2009) or NOMAD's documentation | open | |
| M4 | Block size | "a given maximum group size" (p. 35:9 [9]) and "blocks of points of selected size" (p. 35:10 [10]); `BB_MAX_BLOCK_SIZE`, its default and the C interface's block callback are not named. | NOMAD's own documentation and `NomadStdCInterface.h` | open | |
| M5 | Seed and determinism | Runs use "different random seeds" (pp. 35:15, 35:18 [15, 18]); the seed parameter, what it controls, and whether a run with a fixed seed is reproducible (for any block size or thread count) are not given. Only PsdMads is stated to be non-deterministic (p. 35:16 [16]). | NOMAD's own documentation; checked by CL24 | open | |
