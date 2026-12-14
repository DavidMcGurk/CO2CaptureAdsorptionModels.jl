# celik2008: Procedure for estimation and reporting of discretization uncertainty (Richardson extrapolation, apparent order, GCI, iteration error)

Status: verified

## 1. Source
The citation and DOI are authoritative: every reference in this spec resolves against the version of record they identify.

- Citation: I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman and P. E. Raad, "Procedure for Estimation and Reporting of Uncertainty Due to Discretization in CFD Applications", J. Fluids Eng. 2008, 130(7), 078001.
- DOI: 10.1115/1.2960953
- Supporting information: none. The paper is a four-page editorial note with no supporting information.
- Local copies (not in git; `docs/papers/` is ignored): `docs/papers/Celik et ak. - 2008 (Paper).pdf` (4 PDF pages).

Page references use the journal's page numbers (078001-1 to 078001-4). In the local copy, p. 078001-n is PDF page n. The paper has no Nomenclature section and no section numbers; its parts are headed "Preliminaries", "Recommended Procedure for Estimation of Discretization Error" (Steps 1–5), "Discretization Error Bars" and "Appendix: A Possible Method for Estimating Iteration Error".

## 2. Scope
Short form (2026-12-07): limited to the items the X1 plan (`docs/plans/haghpanah2013-reproduction-x1-error-budget.md`) uses, with a nomenclature of every symbol in the kept equations and the kept items that refer to them; kept items are unchanged from the full draft (commit 20c8802) except where a later commit says so. Sections and items were renumbered without gaps on 2026-12-09; the IDs in the "Not transcribed" list are the full draft's.

Used in this project: the apparent order, Eqs. (3a)–(3c), with the indication of oscillatory convergence (Sec. 5.4–5.6); the extrapolated value, Eq. (4) (Sec. 5.7); the error estimates and the fine-grid convergence index, Eqs. (5)–(7) (Sec. 5.8–5.10); the iterative-convergence criterion (Sec. 4, rows 1–2; U4); the iteration-error estimate, Eqs. (A1)–(A3) (Sec. 5.11–5.13), applied only to plain-cycle runs, with the iteration number $`n`$ read as the cycle number and $`\phi_i^n`$ as the per-cycle values, for the distance to the cyclic steady state (X1 plan, Sec. 2.6 item 7; decided 2026-12-10); and the size the iteration error should have relative to the discretization error (Sec. 8.1; U3). What this project takes from Eça, Vaz, Toxopeus and Hoekstra (2019) is recorded in the companion spec `docs/specs/eca2019.md`, Sec. 2.

Not transcribed (short form):
- Figures 1 and 2 (pp. 078001-2, 078001-3): the summary values printed in the text, the per-point data and the conditions of Figure 2 (full draft Secs. 9.3, 11.4–11.5, V16–V23, M2, A5). Also A4, the different values under the same heading in Table 1, columns 2 and 3, which no reading changes for the Table 1 targets. Sec. 9.2 keeps the Figure 1 sentences as the provenance of Table 1.
- The discretization error bars with $`p_{\mathrm{ave}}`$ (pp. 078001-2, 078001-3; full draft Sec. 10.3, U4, U5, M3).
- The editorial policy of the Preliminaries other than Sec. 4 (referencing of the code and its verification studies, sensitivity to inlet boundary conditions, how the method is treated in review), and the requirements of the 1986 and 1993 policy statements to which the abstract defers (full draft M4).
- The CFD calculations behind Table 1, beyond what Sec. 9.2 records; the least-squares version of the GCI, which is not in the paper (M1, Sec. 4 row 11).
- $`\phi_{\mathrm{ext}}^{32}`$ of Step 4, which Step 5 does not use (U3), and the local cell size for field variables, since X1's grids are uniform (U6).
- Symbols outside the kept equations and the kept items that refer to them: $`p_{\mathrm{ave}}`$, the acronym RE, and $`x/H`$ and $`y`$ of the Table 1 headers. They are not in the nomenclature.
- Pointers left in kept text to dropped items: Sec. 5.10 → Sec. 10.3.

## 3. Nomenclature
The paper has no Nomenclature section, so every meaning below carries a citation. Each meaning is sourced by the first of these that applies: (1) the paper's Nomenclature section: its wording, verbatim, with no citation; (2) an equation, table or figure number where the symbol is defined or printed, e.g. (Eq. n), (Table n), (Figure n); (3) a page number, (p. n), only when no equation, table or figure applies. Wording taken from outside the Nomenclature is quoted exactly. A per-component form the equations use is noted, e.g. used per component as $`k_i`$ in Eqs. (n), (m). Wording from two places is never merged into one uncited meaning, and explanatory words added by the spec are labelled "spec wording:". "SI unit" is the unit the code uses. Where the paper's unit differs, both are noted. "Unit of $`\phi`$" means the unit of the variable under study, whatever it is.

| Symbol | Meaning | SI unit | Code name | Verified |
|---|---|---|---|---|
| $`h`$ | "Define a representative cell, mesh, or grid size h." (Eqs. 1, 2) | m | `h` | DM 09/12/26|
| $`\Delta V_i`$ | "ΔVi is the volume, ΔAi is the area of the ith cell" (Eq. 1) | m³ | `ΔV` | DM 09/12/26|
| $`\Delta A_i`$ | "ΔVi is the volume, ΔAi is the area of the ith cell" (Eq. 2) | m² | `ΔA` | DM 09/12/26|
| $`N`$ | "N is the total number of cells used for the computations" (Eqs. 1, 2) | — | `N` | DM 09/12/26|
| $`i`$ (Eqs. 1, 2) | "the ith cell" (Eqs. 1, 2); spec wording: cell index | — | `i` | DM 09/12/26|
| $`r`$ | "the grid refinement factor r=h_coarse/h_fine" (p. 078001-1) | — | `r` | DM 09/12/26|
| $`h_{\mathrm{coarse}}`$, $`h_{\mathrm{fine}}`$ | appear in $`r = h_{\mathrm{coarse}}/h_{\mathrm{fine}}`$ (p. 078001-1) without definition; spec wording: $`h`$ of the coarser and of the finer of two grids | m | `h_coarse`, `h_fine` | DM 09/12/26|
| $`h_1`$, $`h_2`$, $`h_3`$ | "Let h1<h2<h3" (Eq. 3a); spec wording: $'h'$ of the grids, where grid 1 is the finest | m | `h1`, `h2`, `h3` | DM 09/12/26|
| $`r_{21}`$, $`r_{32}`$ | "r21=h2/h1, r32=h3/h2" (Eq. 3a); printed in Table 1 | — | `r21`, `r32` | DM 09/12/26|
| $`\phi`$ | "a variable ϕ critical to the conclusions being reported" (p. 078001-1) | respective unit of $`\phi`$ | `φ` | DM 09/12/26|
| $`\phi_k`$ | "ϕk denotes the solution on the kth grid" (Eq. 3c); used as $`\phi_1`$, $`\phi_2`$, $`\phi_3`$ in the definitions after Eq. (3c), Eqs. (4)–(6) and Table 1 | unit of $`\phi`$ | `φ1`, `φ2`, `φ3` | DM 09/12/26|
| $`\varepsilon_{32}`$, $`\varepsilon_{21}`$ | "ε32=ϕ3−ϕ2, ε21=ϕ2−ϕ1" (Eq. 3c) | unit of $`\phi`$ | `ε32`, `ε21` | DM 09/12/26|
| $`p`$ | "the apparent order $p$ of the method" (Eq. 3a) | — | `p` | DM 09/12/26|
| $`q(p)`$ | defined by Eq. (3b), $`q(p) = \ln\left(\frac{r_{21}^{p} - s}{r_{32}^{p} - s}\right)`$, and added to $`\ln\lvert\varepsilon_{32}/\varepsilon_{21}\rvert`$ in Eq. (3a); "Note that q(p)=0 for r=const." (p. 078001-2) | — | `q` | DM 09/12/26|
| $`s`$ | defined by Eq. (3c), $`s = 1\cdot\mathrm{sgn}(\varepsilon_{32}/\varepsilon_{21})`$; used in Eq. (3b) | — | `s` | DM 09/12/26|
| $`\phi_{\mathrm{ext}}^{21}`$ | "the extrapolated values" (Eq. 4) | unit of $`\phi`$ | `φ_ext21` | DM 09/12/26|
| $`\phi_{\mathrm{ext}}^{12}`$ | printed in Eq. (6) without definition (A1) | unit of $`\phi`$ | — | DM 09/12/26|
| $`e_a^{21}`$ | "approximate relative error" (Eq. 5) | — (printed in % in Table 1) | `e_a21` | DM 09/12/26|
| $`e_{\mathrm{ext}}^{21}`$ | "extrapolated relative error" (Eq. 6) | — (printed in % in Table 1) | `e_ext21` | DM 09/12/26|
| $`\mathrm{GCI}_{\mathrm{fine}}^{21}`$ | "fine-grid convergence index" (Eq. 7) | — (printed in % in Table 1) | `GCI_fine21` | DM 09/12/26|
| GCI | "The Grid Convergence Method (GCI) method (and is based on RE)" (p. 078001-1); spec wording: the expansion printed there does not match the acronym, and Eq. (7) names $`\mathrm{GCI}_{\mathrm{fine}}^{21}`$ the "fine-grid convergence index" | — | — | DM 09/12/26|
| $`N_1`$, $`N_2`$, $`N_3`$ | printed in Table 1; "total number of cells N1, N2, and N3" (p. 078001-2) | — | `N1`, `N2`, `N3` | DM 09/12/26|
| $`n`$ | "n is the iteration number" (Eq. A1) | — | `n` |  DM 10/12/26|
| $`\varepsilon_{\mathrm{iter},i}^{n}`$ | "the iteration error" (Eq. A1) | unit of $`\phi`$ | `ε_iter` |  DM 10/12/26|
| $`\phi_i^{n}`$ | printed in Eqs. (A1), (A2) without definition; spec wording: the solution at iteration $`n`$ | unit of $`\phi`$ | `φ_iter` |  DM 10/12/26|
| $`i`$ (Eqs. A1–A3) | not defined in the Appendix (A5) | — | — |  DM 10/12/26|
| $`\lambda_i`$ | printed in Eqs. (A1), (A2); the text below Eq. (A1) says "λ1 is the principal eigenvalue of the solution matrix of the linear system, which can be approximated from" Eq. (A2) (p. 078001-3); see A4 | — | `λ` |  DM 10/12/26|
| $`\lambda_{\mathrm{ave}}`$ | "λave is the average value of λi over a reasonable number of iterations" (Eq. A3) | — | `λ_ave` |  DM 10/12/26|
| $`\lambda`$ | "a limiter of \|λ\|<2 be applied in calculating λave" (p. 078001-4); spec wording: printed without subscript (U5) | — | — |  DM 10/12/26|
| $`\delta_{\mathrm{iter}}`$ | "The uncertainty δiter in iteration convergence" (Eq. A3) | unit of $`\phi`$ | `δ_iter` | DM 09/12/26|
| $`\lVert\cdot\rVert`$ | "any appropriate norm, e.g., L∞ norm" (Eq. A3) | — | — |  DM 10/12/26|

## 4. Assumptions
Requirements and conditions the paper attaches to the procedure, quoted.

| # | Assumption | Page | Verified |
|---|---|---|---|
| 1 | "Before any discretization error estimation is calculated, it must be shown that iterative convergence is achieved with at least three (preferably four) orders of magnitude decrease in the normalized residuals for each equation solved. (This commonly used criterion does not always ensure adequate convergence; see Appendix)". How the residuals are normalized, and what the decrease is measured from: U4. | 078001-1 | DM 09/12/26|
| 2 | "For time-dependent problems, iterative convergence at every time step should be checked, and sample convergence trends should be documented for selected, critically important, variables." Which variables: U8. | 078001-1 | DM 09/12/26|
| 3 | "The formal order of accuracy in time and space for each equation solved should be also stated clearly, with proper references where this information is accessible to the readers." | 078001-1 | DM 09/12/26|
| 4 | "The local RE values of the predicted variables may not exhibit a smooth monotonic dependence on grid resolution, and in a time-dependent calculation, this nonsmooth response will also be a function of time and space." | 078001-1 | DM 09/12/26|
| 5 | "Equations (1) and (2) are to be used when integral quantities, e.g., drag coefficient, are considered. For field variables, the local cell size can be used. Clearly, if an observed global variable is used, it is then appropriate to use also an average “global” cell size. The area should be interpreted strictly according to the mesh being used, i.e., the mesh is either 2D (consisting of areas) or 3D (consisting of volumes) irrespective of the problem being solved." | 078001-1 | DM 09/12/26|
| 6 | "Select three significantly different sets of grids and run simulations to determine the values of key variables important to the objective of the simulation study" (Step 2). The refinement factor recommended is in Sec. 8.1. | 078001-1 | DM 09/12/26|
| 7 | "The grid refinement should, however, be done systematically, that is, the refinement itself should be structured even if the grid is unstructured. Use of geometrically similar cells is preferable." | 078001-1, 078001-2 | DM 09/12/26|
| 8 | "The agreement of the observed apparent order with the formal order of the scheme used can be taken as a good indication of the grids being in the asymptotic range; the converse should not necessarily be taken as a sign of unsatisfactory calculations." | 078001-2 | DM 09/12/26|
| 9 | "It should be noted that if either ε32=ϕ3−ϕ2 or ε21=ϕ2−ϕ1 is “very close” to zero, the above procedure does not work. This might be an indication of oscillatory convergence or, in rare situations, it may indicate that the “exact” solution has been attained. In such cases, if possible, calculations with additional grid refinement should be performed; if not, the results may be reported as such." (U1) | 078001-2 | DM 09/12/26|
| 10 | "Note that this does not account for modeling errors." (of the GCI reported from Table 1) | 078001-2 | DM 09/12/26|

## 5. Governing equations
One numbered subsection per equation, using the paper's own equation number. Unnumbered definitions printed in the text are given their own subsection with the page.

### 5.1 Eq. (1): representative cell size, three dimensions
- Page: 078001-1
- Verified: DM 09/12/26

$$
h = \left[\frac{1}{N}\sum_{i=1}^{N}(\Delta V_i)\right]^{1/3}
$$

Notes: "for three-dimensional calculations" (p. 078001-1). When Eqs. (1)–(2) apply and when a local cell size is used instead: Sec. 4, row 5.

### 5.2 Eq. (2): representative cell size, two dimensions
- Page: 078001-1
- Verified: DM 09/12/26

$$
h = \left[\frac{1}{N}\sum_{i=1}^{N}(\Delta A_i)\right]^{1/2}
$$

Notes: "For two dimensions," (p. 078001-1).

### 5.3 Refinement factors and differences (unnumbered)
- Page: 078001-1 (Step 2: $`r`$); 078001-2 (Step 3: $`r_{21}`$, $`r_{32}`$, $`\varepsilon_{32}`$, $`\varepsilon_{21}`$)
- Verified: DM 09/12/26

$$
r = h_{\mathrm{coarse}}/h_{\mathrm{fine}}
$$

$$
h_1 < h_2 < h_3, \qquad r_{21} = h_2/h_1, \qquad r_{32} = h_3/h_2
$$

$$
\varepsilon_{32} = \phi_3 - \phi_2, \qquad \varepsilon_{21} = \phi_2 - \phi_1
$$

Notes: the first line is from Step 2, "It is desirable that the grid refinement factor r=hcoarse/hfine be greater than 1.3. This value of 1.3 is based on experience and not on formal derivation." (p. 078001-1; the value is in Sec. 8.1). The second line is the opening of Step 3, "Let h1<h2<h3 and r21=h2/h1, r32=h3/h2, and calculate the apparent order p of the method using the expression" (p. 078001-2). The third is the "where" clause after Eq. (3c), with "ϕk denotes the solution on the kth grid" (p. 078001-2). Spec wording: index 1 is the finest grid, so $`\varepsilon_{21}`$ is the change from the finest to the medium grid.

### 5.4 Eq. (3a): apparent order
- Page: 078001-2
- Verified: DM 09/12/26

$$
p = \frac{1}{\ln(r_{21})}\left|\ln\left|\varepsilon_{32}/\varepsilon_{21}\right| + q(p)\right|
$$

Notes: "The absolute value in Eq. (3a) is necessary to ensure extrapolation toward h=0 (Celik and Karatekin [4])." (p. 078001-2). Spec wording: the outer absolute value encloses the sum $`\ln\lvert\varepsilon_{32}/\varepsilon_{21}\rvert + q(p)`$. $`p`$ appears on both sides through $`q(p)`$; the paper's solution method is in Sec. 9.1. Text that refers to "Eq. (3)" (pp. 078001-2, 078001-3) means Eqs. (3a)–(3c) together.

### 5.5 Eq. (3b)
- Page: 078001-2
- Verified: DM 09/12/26

$$
q(p) = \ln\left(\frac{r_{21}^{p} - s}{r_{32}^{p} - s}\right)
$$

Notes: "Note that q(p)=0 for r=const." (p. 078001-2).

### 5.6 Eq. (3c)
- Page: 078001-2
- Verified: DM 09/12/26

$$
s = 1\cdot\mathrm{sgn}(\varepsilon_{32}/\varepsilon_{21})
$$

Notes: "Negative values of ε32/ε21<0 are an indication of oscillatory convergence. If possible, the percentage occurrence of oscillatory convergence should also be reported." (p. 078001-2). Spec wording: so $`s = -1`$ under oscillatory convergence; Table 1, column 3 is such a case (Sec. 11.3).

### 5.7 Eq. (4): extrapolated value
- Page: 078001-2
- Verified: DM 09/12/26

$$
\phi_{\mathrm{ext}}^{21} = (r_{21}^{p}\phi_1 - \phi_2)/(r_{21}^{p} - 1)
$$

Notes: Step 4, "Calculate the extrapolated values from" Eq. (4), "similarly, calculate ϕ32ext." (p. 078001-2). Spec wording: Step 5 does not use $`\phi_{\mathrm{ext}}^{32}`$, and its formula is not printed; it is not transcribed.

### 5.8 Eq. (5): approximate relative error
- Page: 078001-2
- Verified: DM 09/12/26

$$
e_a^{21} = \left|\frac{\phi_1 - \phi_2}{\phi_1}\right|
$$

Notes: Step 5, "Calculate and report the following error estimates, along with the apparent order p. In approximate relative error," (p. 078001-2). Spec wording: normalised by the fine-grid value $`\phi_1`$.

### 5.9 Eq. (6): extrapolated relative error
- Page: 078001-2
- Verified: DM 09/12/26

$$
e_{\mathrm{ext}}^{21} = \left|\frac{\phi_{\mathrm{ext}}^{12} - \phi_1}{\phi_{\mathrm{ext}}^{12}}\right|
$$

Notes: "In extrapolated relative error," (p. 078001-2). The superscript printed on $`\phi_{\mathrm{ext}}`$ is 12, while Eq. (4) and Table 1 define and print $`\phi_{\mathrm{ext}}^{21}`$ (A1). Spec wording: normalised by the extrapolated value.

### 5.10 Eq. (7): fine-grid convergence index
- Page: 078001-2
- Verified: DM 09/12/26

$$
\mathrm{GCI}_{\mathrm{fine}}^{21} = \frac{1.25\thinspace e_a^{21}}{r_{21}^{p} - 1}
$$

Notes: "In the fine-grid convergence index," (p. 078001-2). The coefficient 1.25 is printed in the equation and is not named or discussed in the paper. Spec wording: the GCI is a relative quantity, since $`e_a^{21}`$ is (Eq. 5). Its use with $`p_{\mathrm{ave}}`$ for error bars: Sec. 10.3.

### 5.11 Eq. (A1): iteration error
- Page: 078001-3
- Verified: DM 10/12/26

$$
\varepsilon_{\mathrm{iter},i}^{n} \cong \frac{(\phi_i^{n+1} - \phi_i^{n})}{\lambda_i - 1}
$$

Notes: "Following Ferziger [18,19], the iteration error can be estimated by" Eq. (A1), "where n is the iteration number and λ1 is the principal eigenvalue of the solution matrix of the linear system, which can be approximated from" Eq. (A2) (p. 078001-3). The text writes $`\lambda_1`$, the equation $`\lambda_i`$ (A4). The index $`i`$ is not defined (A5). The sign of the estimate: U6.

### 5.12 Eq. (A2): estimate of the eigenvalue
- Page: 078001-4
- Verified: DM 10/12/26

$$
\lambda_i \cong \frac{\lVert\phi_i^{n+1} - \phi_i^{n}\rVert}{\lVert\phi_i^{n} - \phi_i^{n-1}\rVert}
$$

Notes: spec wording: the ratio of the norms of two successive changes between iterations; the norm is defined under Eq. (A3).

### 5.13 Eq. (A3): uncertainty in iteration convergence
- Page: 078001-4
- Verified: DM 10/12/26

$$
\delta_{\mathrm{iter}} \cong \frac{\lVert\varepsilon_{\mathrm{iter},i}^{n}\rVert}{\lambda_{\mathrm{ave}} - 1}
$$

Notes: "The uncertainty δiter in iteration convergence can then be estimated as" Eq. (A3), "where ‖ ‖ is any appropriate norm, e.g., L∞ norm. Here, λave is the average value of λi over a reasonable number of iterations. If λave≈1.0, the difference between two consecutive iterations would not be a good indicator of iteration error. In order to build conservatism into these estimates, it is recommended that a limiter of |λ|<2 be applied in calculating λave." (p. 078001-4). Spec wording: as printed, the numerator is the norm of $`\varepsilon_{\mathrm{iter},i}^{n}`$ of Eq. (A1), which already contains the factor $`1/(\lambda_i - 1)`$; this project reads it as the norm of the change $`\phi_i^{n+1} - \phi_i^{n}`$ (U7 (b), since 2026-12-14). The limiter and the recommended size of $`\delta_{\mathrm{iter}}`$ relative to the discretization error: Sec. 8.1. "for alternative methods see, e.g., Refs. [20,21]" (p. 078001-4).

## 6. Constitutive relations and correlations
Not applicable: the paper is a numerical procedure and contains no isotherms, kinetics, transport correlations or equations of state.

## 7. Boundary and initial conditions
Not applicable: the paper prescribes no process steps and has no boundary or initial conditions of its own. (Its recommendation to study the sensitivity of a solution to inlet conditions, p. 078001-1, is outside the scope, Sec. 2.)

## 8. Parameters
Not applicable as process parameters: the paper has no parameter table. Sec. 8.1 lists the numerical constants printed in the procedure outside its equations.

### 8.1 Constants printed in the procedure

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| $`r`$ | lower bound on the refinement factor: "It is desirable that the grid refinement factor r=hcoarse/hfine be greater than 1.3. This value of 1.3 is based on experience and not on formal derivation." | 1.3 | — | 1.3 | — | Step 2, p. 078001-1 |  DM 09/12/26|
| — | decrease of the normalized residuals before error estimation: "at least three (preferably four) orders of magnitude" | three (preferably four) orders of magnitude | — | factor 10³ (preferably 10⁴) (U4) | — | Preliminaries, p. 078001-1 |  DM 09/12/26|
| $`\lambda`$ | limiter in calculating $`\lambda_{\mathrm{ave}}`$: "it is recommended that a limiter of \|λ\|<2 be applied in calculating λave" | \|λ\|<2 | — | 2 | — | Appendix, p. 078001-4 | DM 10/12/26|
| $`\delta_{\mathrm{iter}}`$ | "It is recommended that the iteration convergence error calculated as suggested above (or in some other rational way) should be at least one order of magnitude smaller than the discretization error estimates for each calculation" | at least one order of magnitude smaller | — | factor 10 | — | Appendix, p. 078001-4 |  DM 09/12/26|

Notes: SI values: a number of orders of magnitude $`m`$ is written as the factor $`10^m`$ (spec wording). How the limiter is applied: U5. Which discretization error estimate the last row compares with: U3.

### 8.2 Derived values
None.

### 8.3 Not given in the paper
Each row cites its open item in section 12.

| Symbol | Description | Value as printed | Unit as printed | SI value | SI unit | Source (table, page) | Verified |
|---|---|---|---|---|---|---|---|
| $`\varepsilon_{32}`$, $`\varepsilon_{21}`$ | threshold below which a difference is "very close" to zero (U1) | not given | — | — | unit of $`\phi`$ | p. 078001-2 |  DM 09/12/26|
| — | convergence tolerance of the fixed-point iteration for Eq. (3) (U2) | not given | — | — | — | p. 078001-2 |  DM 09/12/26|
| — | number of iterations over which $`\lambda_{\mathrm{ave}}`$ is averaged, "a reasonable number of iterations" (U5) | not given | — | — | — | p. 078001-4 | DM 10/12/26|
| — | normalization of the residuals, and the level from which their decrease is measured (U4) | not given | — | — | — | p. 078001-1 |  DM 09/12/26|

## 9. Numerical method used in the source
For information only: this project's own choices, where different, are logged in `docs/deviations.md`.

### 9.1 Solution of Eq. (3)
- Verified: DM 09/12/26

"Equation (3) can be solved using fixed-point iteration, with the initial guess equal to the first term." (p. 078001-2). Spec wording: Eq. (3a) is iterated with $`q(p)`$ from Eq. (3b) at the current $`p`$. Which expression "the first term" is, and the stopping criterion: U2.

### 9.2 Calculations behind Table 1 and Figure 1
- Verified: DM 09/12/26

"The data used are taken from Ref. [4], where the turbulent two-dimensional flow over a backward facing step was simulated on nonuniform structured grids with total number of cells N1, N2, and N3." (p. 078001-2). Figure 1: "The three sets of grids had 980, 4500, and 18000 cells, respectively." (p. 078001-3). Ref. [4]: I. Celik and O. Karatekin, "Numerical Experiments on Application of Richardson Extrapolation With Nonuniform Grids", ASME J. Fluids Eng., 1997, 119, pp. 584–590.

## 10. Reported quantities and their definitions

### 10.1 Discretization error estimates (Step 5)
- Verified: DM 09/12/26

Step 5: "Calculate and report the following error estimates, along with the apparent order p." (p. 078001-2). These are $`p`$, $`\phi_{\mathrm{ext}}^{21}`$, $`e_a^{21}`$, $`e_{\mathrm{ext}}^{21}`$ and $`\mathrm{GCI}_{\mathrm{fine}}^{21}`$ (Eqs. 3–7, Sec. 5.4–5.10).

### 10.2 Oscillatory convergence

| Quantity | Definition | Eq. | Page | Verified |
|---|---|---|---|---|
| percentage occurrence of oscillatory convergence | "If possible, the percentage occurrence of oscillatory convergence should also be reported." Reported as "Oscillatory convergence occurs at 20% of the 22 points." (Figure 1) and "80% out of 22 points exhibited oscillatory convergence" (Figure 2), p. 078001-3. Spec wording: the fraction of the points of a profile at which $`\varepsilon_{32}/\varepsilon_{21} \lt 0`$. | (3c) | 078001-2, 078001-3 | DM 09/12/26|

## 11. Validation targets
Results in the source that this project can reproduce. Once a row is verified, the user copies it into `test/reference/celik2008.toml` with a tolerance. Table 1 is "Sample calculations of discretization error" (p. 078001-2); its inputs and results are both printed, so it tests the implementation of Eqs. (3)–(7) without any CFD.

Notes for all of Table 1 (spec wording):
- Relative errors and GCI are printed in %; the SI value is the printed value divided by 100.
- The printed $`r_{21}`$ and $`r_{32}`$ agree, to the printed digits, with $`(N_{\mathrm{coarse}}/N_{\mathrm{fine}})^{1/2}`$, which is Eq. (2) for grids covering the same area; the paper does not say how $`r`$ was obtained. In column 1, the printed $`p`$ and $`\phi_{\mathrm{ext}}^{21}`$ follow from the unrounded $`(8000/4500)^{1/2}`$, not from the printed $`r_{32}`$ = 1.333 (A3).
- $`\phi_{\mathrm{ext}}^{21}`$ is printed to more digits than $`p`$. Recomputing it from the rounded $`p`$ of the table instead of the unrounded solution of Eq. (3) changes its last printed digit in all three columns.
- Columns 2 and 3 carry the same location and grids but different values.
- In column 2, the printed $`e_{\mathrm{ext}}^{21}`$ does not follow from Eq. (6) and the printed $`\phi_1`$, $`\phi_{\mathrm{ext}}^{21}`$ by ordinary rounding (A2).

### 11.1 Table 1, column 1: "ϕ=dimensionless reattachment length (with monotonic convergence)"
Inputs as printed: $`N_1, N_2, N_3`$ = 18,000, 8000, 4500; $`r_{21}`$ = 1.5; $`r_{32}`$ = 1.333; $`\phi_1`$ = 6.063; $`\phi_2`$ = 5.972; $`\phi_3`$ = 5.863.

| ID | Figure or Table | Operating conditions | Quantity | Value | Printed or digitised | Page | Verified |
|---|---|---|---|---|---|---|---|
| V1 | Table 1, col. 1 | inputs of Sec. 11.1; $`r_{32}`$: A3 | $`p`$ | 1.53 | printed | 078001-2 | DM 09/12/26|
| V2 | Table 1, col. 1 | inputs of Sec. 11.1; $`r_{32}`$: A3 | $`\phi_{\mathrm{ext}}^{21}`$ | 6.1685 | printed | 078001-2 | DM 09/12/26|
| V3 | Table 1, col. 1 | inputs of Sec. 11.1 | $`e_a^{21}`$ | 1.5% | printed | 078001-2 | DM 09/12/26|
| V4 | Table 1, col. 1 | inputs of Sec. 11.1 | $`e_{\mathrm{ext}}^{21}`$ | 1.7% | printed | 078001-2 | DM 09/12/26|
| V5 | Table 1, col. 1 | inputs of Sec. 11.1 | $`\mathrm{GCI}_{\mathrm{fine}}^{21}`$ | 2.2% | printed | 078001-2 | DM 09/12/26|

### 11.2 Table 1, column 2: "ϕ=axial velocity at x/H=8, y=0.0526 (p<1)"
Inputs as printed: $`N_1, N_2, N_3`$ = 18,000, 4500, 980; $`r_{21}`$ = 2.0; $`r_{32}`$ = 2.143; $`\phi_1`$ = 10.7880; $`\phi_2`$ = 10.7250; $`\phi_3`$ = 10.6050. No unit is printed for $`\phi`$ or $`y`$ in Table 1; Figure 1 plots the axial velocity as "uvel (m/s)" against "y (m)".

| ID | Figure or Table | Operating conditions | Quantity | Value | Printed or digitised | Page | Verified |
|---|---|---|---|---|---|---|---|
| V6 | Table 1, col. 2 | inputs of Sec. 11.2 | $`p`$ | 0.75 | printed | 078001-2 | DM 09/12/26|
| V7 | Table 1, col. 2 | inputs of Sec. 11.2 | $`\phi_{\mathrm{ext}}^{21}`$ | 10.8801 | printed | 078001-2 | DM 09/12/26|
| V8 | Table 1, col. 2 | inputs of Sec. 11.2 | $`e_a^{21}`$ | 0.6% | printed | 078001-2 | DM 09/12/26|
| V9 | Table 1, col. 2 | inputs of Sec. 11.2 | $`e_{\mathrm{ext}}^{21}`$ (A2) | 0.9% | printed | 078001-2 | DM 09/12/26|
| V10 | Table 1, col. 2 | inputs of Sec. 11.2 | $`\mathrm{GCI}_{\mathrm{fine}}^{21}`$ | 1.1% | printed | 078001-2 | DM 09/12/26|

### 11.3 Table 1, column 3: "ϕ=axial velocity at x/H=8, y=0.0526 (with oscillatory convergence)"
Inputs as printed: $`N_1, N_2, N_3`$ = 18,000, 4500, 980; $`r_{21}`$ = 2.0; $`r_{32}`$ = 2.143; $`\phi_1`$ = 6.0042; $`\phi_2`$ = 5.9624; $`\phi_3`$ = 6.0909. Spec wording: $`\varepsilon_{32}/\varepsilon_{21} \lt 0`$ here, so $`s = -1`$ in Eqs. (3b)–(3c).

| ID | Figure or Table | Operating conditions | Quantity | Value | Printed or digitised | Page | Verified |
|---|---|---|---|---|---|---|---|
| V11 | Table 1, col. 3 | inputs of Sec. 11.3 | $`p`$ | 1.51 | printed | 078001-2 | DM 09/12/26|
| V12 | Table 1, col. 3 | inputs of Sec. 11.3 | $`\phi_{\mathrm{ext}}^{21}`$ | 6.0269 | printed | 078001-2 | DM 09/12/26|
| V13 | Table 1, col. 3 | inputs of Sec. 11.3 | $`e_a^{21}`$ | 0.7% | printed | 078001-2 | DM 09/12/26|
| V14 | Table 1, col. 3 | inputs of Sec. 11.3 | $`e_{\mathrm{ext}}^{21}`$ | 0.4% | printed | 078001-2 | DM 09/12/26|
| V15 | Table 1, col. 3 | inputs of Sec. 11.3 | $`\mathrm{GCI}_{\mathrm{fine}}^{21}`$ | 0.5% | printed | 078001-2 | DM 09/12/26|

## 12. Ambiguities and errata
IDs by type. E, erratum: a printed item that cannot be right as printed. A, ambiguity: two places in the paper disagree, so more than one reading is possible. U, unstated: a detail the model needs is not stated. M, missing: a value, definition or reference is not given.

No dimensional inconsistency was found: Eqs. (1)–(2) give a length, Eqs. (3a)–(3c), (5)–(7) and (A2) are dimensionless, and Eqs. (4), (A1) and (A3) have the unit of $`\phi`$.

### 12.1 Errata (E)

None.

### 12.2 Ambiguities (A)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| A1 | Eq. (6), superscript of $`\phi_{\mathrm{ext}}`$, p. 078001-2 | Eq. (6) prints $`\phi_{\mathrm{ext}}^{12}`$; Eq. (4) defines $`\phi_{\mathrm{ext}}^{21}`$ and "similarly" $`\phi_{\mathrm{ext}}^{32}`$; $`\phi_{\mathrm{ext}}^{12}`$ is defined nowhere. Table 1 prints $`\phi_{\mathrm{ext}}^{21}`$ and $`e_{\mathrm{ext}}^{21}`$ only. Spec wording: in columns 1 and 3 of Table 1, the printed $`e_{\mathrm{ext}}^{21}`$ follows from Eq. (6) with the printed $`\phi_{\mathrm{ext}}^{21}`$ in place of $`\phi_{\mathrm{ext}}^{12}`$, to the printed digits; for column 2 see A2. | (a) $`\phi_{\mathrm{ext}}^{12}`$ is $`\phi_{\mathrm{ext}}^{21}`$ of Eq. (4), the superscript order reversed; (b) another extrapolated value, not defined in the paper | Decided 2026-12-09: (a), $`\phi_{\mathrm{ext}}^{12}`$ is $`\phi_{\mathrm{ext}}^{21}`$ of Eq. (4). Evidence: columns 1 and 3 of Table 1 reproduce with it, and no other extrapolated value is defined. | DM 09/12/26|
| A2 | Table 1, column 2, $`e_{\mathrm{ext}}^{21}`$, p. 078001-2 | Table 1 prints 0.9%. Spec wording: Eq. (6) with the printed $`\phi_1`$ = 10.7880 and $`\phi_{\mathrm{ext}}^{21}`$ = 10.8801 of that column gives a value that rounds to 0.8%, not 0.9%; dividing by $`\phi_1`$ instead of $`\phi_{\mathrm{ext}}^{21}`$ gives one that rounds to 0.9%. In columns 1 and 3 both denominators give the printed value. | (a) the value was rounded twice (to two decimals, then to one), Eq. (6) as printed; (b) the table was computed with $`\phi_1`$ in the denominator, not as in Eq. (6); (c) a misprint for 0.8% | Decided 2026-12-09: Eq. (6) is implemented as printed; no reading can be shown from the paper, since (a) and (b) both give 0.9%. V9 keeps its entry in `test/reference/celik2008.toml`, marked `excluded` with this item as the reason (test/reference/README.md: a published value that proves unreproducible keeps its entry); the tests do not assert it. | DM 09/12/26|
| A3 | Table 1, column 1, $`r_{32}`$ against $`p`$ and $`\phi_{\mathrm{ext}}^{21}`$, p. 078001-2 | Table 1 prints $`r_{32}`$ = 1.333, $`p`$ = 1.53 and $`\phi_{\mathrm{ext}}^{21}`$ = 6.1685. Spec wording: Eqs. (3a)–(3c) with the printed $`r_{21}`$, $`r_{32}`$ and $`\phi_1`$–$`\phi_3`$ of that column give a $`p`$ that rounds to 1.54, not 1.53, and Eq. (4) with that $`p`$ gives a $`\phi_{\mathrm{ext}}^{21}`$ that rounds to 6.1682, not 6.1685; with $`r_{32} = (8000/4500)^{1/2}`$, from the printed $`N_2`$, $`N_3`$, they give the printed 1.53 and 6.1685. The printed $`e_a^{21}`$, $`e_{\mathrm{ext}}^{21}`$ and $`\mathrm{GCI}_{\mathrm{fine}}^{21}`$ of column 1 follow with either $`r_{32}`$, and columns 2 and 3 match with either the printed 2.143 or $`(4500/980)^{1/2}`$. | (a) the table was computed with the unrounded $`r_{32} = (8000/4500)^{1/2}`$, and $`r_{32}`$ is printed rounded; (b) the table was computed with another $`r_{32}`$, not stated | Decided 2026-12-09: (a), $`r_{32} = (8000/4500)^{1/2}`$ unrounded. Evidence: it reproduces the printed 1.53 and 6.1685, and EB34 computes $`r`$ from $`N_1`$–$`N_3`$ through Eq. (2). | DM 09/12/26|
| A4 | Eq. (A1), subscript of $`\lambda`$, p. 078001-3 | The equation has $`\lambda_i`$; the text below it says "λ1 is the principal eigenvalue of the solution matrix of the linear system, which can be approximated from" Eq. (A2), whose left side is $`\lambda_i`$. | (a) $`\lambda_1`$ in the text is $`\lambda_i`$; (b) $`\lambda_1`$ is the principal eigenvalue, of which $`\lambda_i`$ of Eq. (A2) is the estimate | Decided 2026-12-10: (b), $`\lambda_1`$ in the text is the principal eigenvalue, and $`\lambda_i`$ of Eq. (A2) is its estimate. In the plain-cycle use (Sec. 2), it estimates the contraction per cycle. | DM 10/12/26|
| A5 | Index $`i`$ in Eqs. (A1)–(A3), pp. 078001-3, 078001-4 | $`i`$ is the cell index in Eqs. (1)–(2) and is not defined in the Appendix. In Eq. (A2) the norm is taken of $`\phi_i^{n+1} - \phi_i^{n}`$, which makes $`\phi_i`$ a field of values; in Eq. (A3) the norm is taken of $`\varepsilon_{\mathrm{iter},i}^{n}`$, and $`\lambda_{\mathrm{ave}}`$ is "the average value of λi over a reasonable number of iterations". | (a) $`i`$ indexes the variable or equation solved, $`\phi_i`$ being its field and the norms taken over cells; (b) $`i`$ is the cell index, as in Eqs. (1)–(2), with Eq. (A1) a per-cell estimate and the norm in Eq. (A3) taken over cells; in this reading the norm in Eq. (A2) is unexplained | Decided 2026-12-10: (a), $`i`$ indexes the quantity tracked. In the plain-cycle use (Sec. 2), $`\phi_i^n`$ is one per-cycle observable at cycle $`n`$, so each norm in Eqs. (A2) and (A3) is its absolute value. | DM 10/12/26|

### 12.3 Unstated (U)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| U1 | "very close" to zero, p. 078001-2 | "if either ε32=ϕ3−ϕ2 or ε21=ϕ2−ϕ1 is “very close” to zero, the above procedure does not work" (Sec. 4, row 9). No threshold is given, absolute or relative. | not given | Decided 2026-12-09: when $`\lvert\varepsilon_{21}\rvert`$ or $`\lvert\varepsilon_{32}\rvert`$ is within the solver part of the X1 noise floor of that observable (X1 plan, Sec. 2.7, noise floor (i): the difference between T* and $`10^{-8}`$, M22), Eqs. (3)–(7) are not evaluated and the order is reported as not determined, within noise. | DM 09/12/26|
| U2 | Fixed-point iteration for Eq. (3), p. 078001-2 | "with the initial guess equal to the first term" (Sec. 9.1). Not stated: which expression the first term is, and when the iteration stops. | Initial guess: (a) $`\frac{1}{\ln(r_{21})}\left\lvert\ln\lvert\varepsilon_{32}/\varepsilon_{21}\rvert\right\rvert`$; (b) $`\frac{1}{\ln(r_{21})}\ln\lvert\varepsilon_{32}/\varepsilon_{21}\rvert`$. Stopping criterion: not given | Decided 2026-12-09: initial guess (a), Eq. (3a) with $`q = 0`$; the iteration stops when $`\lvert p_{k+1} - p_k\rvert \le 10^{-12}\lvert p_k\rvert`$, and if that is not reached within 100 iterations an error is raised that names the inputs. The tolerance is numerical, not physical; EB34 checks the result against Table 1 to the printed digits. | DM 09/12/26|
| U3 | Recommendation on the iteration error, p. 078001-4 | "should be at least one order of magnitude smaller than the discretization error estimates for each calculation" (Sec. 8.1). Not stated: which estimate ($`e_a^{21}`$, $`e_{\mathrm{ext}}^{21}`$ or $`\mathrm{GCI}_{\mathrm{fine}}^{21}`$, which are relative) is compared with $`\delta_{\mathrm{iter}}`$ (in the unit of $`\phi`$, Appendix Eq. (A3), not transcribed), on which grid, and whether $`\delta_{\mathrm{iter}}`$ is first made relative. | not given | Decided 2026-12-09, extended 2026-12-10: the rule applies to both iteration errors of X1. (1) The Newton solves within a time step: $`\delta_{\mathrm{iter}}`$ is the solution difference between T* and $`10^{-8}`$ (X1 plan, M22). (2) The plain-cycle iteration to the cyclic steady state: $`\delta_{\mathrm{iter}}`$ of Eq. (A3) (Sec. 2). In each case $`\lvert\delta_{\mathrm{iter}}\rvert/\lvert\phi_1\rvert`$ is compared with $`e_{\mathrm{ext}}^{21}`$ on the finest grid. | DM 09/12/26|
| U4 | Normalized residuals, p. 078001-1 | "it must be shown that iterative convergence is achieved with at least three (preferably four) orders of magnitude decrease in the normalized residuals for each equation solved" (Sec. 4, row 1; Sec. 8.1). Not stated: how the residuals are normalized, and what the decrease is measured from (the initial residual, the residual of the first iteration, or another level). | not given | Decided 2026-12-09: (a) of the options put, per ministep from the first Newton iteration. The normalized residuals are Mocca's convergence criteria for each equation and component, the maximum over cells: \|R\|·Δt divided by the cell holdup for the gas and loading balances, \|R\|·Δt divided by the cell heat capacity (K) for the gas and wall energy balances, and relative to the port pressure and temperature for the port-copy equations (Mocca 27b7e6d, `src/balances/convergence.jl`; `src/devices/device.jl`:414–428), and for each device law its residual scaled by the device's flow scale (`src/devices/device.jl`:216–220) checked with Jutul's default absolute criterion `AbsMax` (Jutul 0.5.2, `src/equations.jl`:632–645) against 10⁻³ × the nonlinear tolerance (citation of the device law corrected 2026-12-11). The decrease is the ratio of the residual at the first Newton iteration of a ministep, checked before any linear solve (Jutul 0.5.2 `check_before_solve` = true, `src/simulator/config.jl`:25; `src/simulator/simulator.jl`:446–451), to the residual at the check that passed. Its distribution over the ministeps of sample runs is reported, with the number of ministeps reaching $`10^3`$ and $`10^4`$; ministeps that fall short are reported, not excluded. Options not taken: (b) a fixed reference level per stage or run, the largest first-iteration residual; (c) row 1 not applied, with a logged departure and the solution comparison between tolerances as the only evidence. | DM 09/12/26|
| U5 | $`\lambda_{\mathrm{ave}}`$ and its limiter, p. 078001-4 | "the average value of λi over a reasonable number of iterations"; "a limiter of \|λ\|<2 be applied in calculating λave". UNCLEAR: how many iterations; how the limiter acts; which $`\lambda`$ it bounds (printed without subscript). Spec wording: by Eq. (A2), $`\lambda_i`$ is a ratio of norms, so $`\lambda_i \ge 0`$; a bound of 2 acts only when $`\lambda_i \ge 2`$, that is, when successive changes grow, and the text gives its purpose as "In order to build conservatism into these estimates". | Limiter: (a) values $`\lambda_i`$ with $`\lvert\lambda_i\rvert \ge 2`$ are left out of the average; (b) each $`\lambda_i`$ is capped at 2 before averaging; (c) $`\lambda_{\mathrm{ave}}`$ is capped at 2. Number of iterations: not given | Decided 2026-12-10: (b), each $`\lambda_i`$ is capped at 2 before averaging. For a converging run, $`\lambda_i \lt 1`$ and the cap does not act. | DM 10/12/26|
| U6 | Sign of Eqs. (A1), (A3), pp. 078001-3, 078001-4 | For a converging iteration $`\lambda_i \lt 1`$ by Eq. (A2), so the denominators $`\lambda_i - 1`$ and $`\lambda_{\mathrm{ave}} - 1`$ are negative and $`\delta_{\mathrm{iter}}`$ of Eq. (A3) is negative as printed. Not stated whether its magnitude is meant. | (a) $`\lvert\delta_{\mathrm{iter}}\rvert`$ is the uncertainty; (b) as printed, signed | Decided 2026-12-10: (a), $`\lvert\delta_{\mathrm{iter}}\rvert`$ is the uncertainty. | DM 10/12/26|
| U7 | Eqs. (A1) and (A3) together, pp. 078001-3, 078001-4 | Eq. (A1) divides the change between iterations by $`\lambda_i - 1`$; Eq. (A3) divides the norm of that result by $`\lambda_{\mathrm{ave}} - 1`$ again, introduced by "The uncertainty δiter in iteration convergence can then be estimated as". The text gives no reason for dividing twice, and does not say whether the second division is intended. | (a) as printed: $`\delta_{\mathrm{iter}} = \lVert(\phi_i^{n+1} - \phi_i^{n})/(\lambda_i - 1)\rVert/(\lambda_{\mathrm{ave}} - 1)`$; (b) the numerator of Eq. (A3) is the norm of the change, $`\lVert\phi_i^{n+1} - \phi_i^{n}\rVert`$, so that Eq. (A3) is Eq. (A1) in norm with $`\lambda_{\mathrm{ave}}`$ in place of $`\lambda_i`$ | Decided 2026-12-10: (a), as printed, dividing by $`\lambda_i - 1`$ in Eq. (A1) and again by $`\lambda_{\mathrm{ave}} - 1`$ in Eq. (A3); the paper gives no reason to read it otherwise. Amended 2026-12-14: (b), the norm of the change over $`\lambda_{\mathrm{ave}} - 1`$. Where a plain run has a Newton twin, (a) exceeds the measured distance to the cyclic steady state by about $`1/(1 - \lambda)`$ in every case and (b) is close to it (`css_distance.csv` of `x1_report_20261213T183138.627Z_ca9f3ed`); for a geometric approach to the steady state, Eq. (A1) alone already estimates the remaining error. Logged in `docs/deviations.md` (D019). | DM 10/12/26|
| U8 | "selected, critically important, variables", p. 078001-1 | Sec. 4, row 2 asks that "sample convergence trends should be documented for selected, critically important, variables". Not stated: which variables, and whether their trends are residuals or values of the solution. | (a) the residual of each equation and component, each variable's own balance, from the record of row 1; (b) also the values of selected outputs at each Newton iteration | Decided 2026-12-10 (X1 addendum plan, question 5): (a). Row 2's "selected, critically important, variables" are read as the residual of each equation and component, each variable's own balance, from the same record as row 1. The settling of the reported outputs is shown by the solution comparison between T* and 10⁻⁸ (X1 plan, M22). | |

### 12.4 Missing (M)

None.
