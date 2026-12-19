# titsias2009: Variational lower bound for sparse GP regression with inducing variables

Status: verified

## 1. Source
The citation and DOI are authoritative: every reference in this spec resolves against the version of record they identify.

- Citation: M. K. Titsias, "Variational Learning of Inducing Variables in Sparse Gaussian Processes", in Proceedings of the 12th International Conference on Artificial Intelligence and Statistics (AISTATS) 2009, Clearwater Beach, Florida, USA, JMLR: W&CP (PMLR) 5, pp. 567–574.
- DOI: none. Official URL: https://proceedings.mlr.press/v5/titsias09a.html. Neither a DOI nor a URL is printed in the PDF; the footnote on p. 567 reads "Appearing in Proceedings of the 12th International Conference on Artificial Intelligence and Statistics (AISTATS) 2009, Clearwater Beach, Florida, USA. Volume 5 of JMLR: W&CP 5. Copyright 2009 by the authors."
- Supporting information: none. The paper has no appendix. Derivation details are deferred to a technical report: "Details of the derivation of this bound are given in a technical report (Titsias, 2009)." (p. 569); reference list: "Titsias, M. K. (2009). Variational Model Selection for Sparse Gaussian Process Regression. Technical report, School of Computer Science, University of Manchester." (p. 574). Not available locally; nothing in this spec is taken from it (M2).
- Local copies (not in git; `docs/papers/` is ignored): `docs/papers/Titsias (2009) paper.pdf` (8 PDF pages).

Page references use the proceedings page numbers printed on the pages (567–574). In the local copy, p. 567 is PDF page 1 and p. 574 is PDF page 8.

## 2. Scope
Short form. Used in this project for sparse GP regression with a Gaussian likelihood, fitted on CPU, for four models (black box, physics as kernel input, physics in the mean, both). Kept items:
- The exact GP regression model: data model and likelihood (5.1), exact log marginal likelihood, Eq. (2) (5.2), exact posterior mean and covariance, Eq. (1) (5.3), and the exact predictive distribution of a noisy output (5.4). Used for analytical-limit tests.
- The collapsed variational lower bound, Eq. (9), with $`Q_{nn}`$ and $`\widetilde{K}`$ (5.5): the objective that is maximised.
- The optimal variational distribution over the inducing variables, Eq. (10) (5.6), and the approximate posterior GP mean and covariance, Eq. (6) (5.7): the predictions.
- The statements the tests check: the bound is a lower bound on the exact log marginal likelihood, and what the paper says happens when $`Tr(\widetilde{K}) = 0`$ (5.8).
- Joint maximisation of the bound over inducing inputs, kernel hyperparameters and noise variance, as numerical method for information (9.1–9.2).

Not transcribed (short form):
- Eq. (3), the PP and SPGP approximate log marginal likelihoods and the SPGP form of $`Q_{nn}`$ (p. 568); only the PP form $`Q_{nn} = K_{nm}K_{mm}^{-1}K_{mn}`$ is kept, because Eq. (9) uses it (p. 569).
- The derivation route: Eqs. (4), (5), (7), (8), the sufficient-statistic argument and footnote 1 (p. 569); the KL objective $`\mathrm{KL}(q(\mathbf{f},\mathbf{f}_m)\Vert p(\mathbf{f},\mathbf{f}_m\mid\mathbf{y}))`$ (p. 569) except as quoted in 5.8.
- The statement that the predictive distribution equals that of PP (p. 570), and the comparison of the trace term with other selection criteria (p. 570).
- Eq. (11), the noise variance at a local maximum of the bound, and its interpretation (p. 570); the regularisation discussion (pp. 570–572).
- Sec. 3.1, greedy selection of inducing inputs from the training inputs, with $`\widetilde{K} = \mathrm{Cov}(\mathbf{f}_{n-m}\mid\mathbf{f}_m)`$, Proposition 1 and its proof (pp. 570–571).
- Sec. 4, the comparison on the 1-D Snelson dataset, including the squared-exponential kernel $`\sigma_f^2\exp(-\frac{1}{2\ell^2}\Vert x_i - x_j\Vert^2)`$, 15 inducing inputs and the printed values −55.5708 (bound) and −55.5647 (true log marginal likelihood) (p. 571, Figure 1 p. 572).
- Sec. 5, experiments: Boston housing, kin40k, sarcos, abalone, the SMSE and SNLP measures, the moments-matching KL comparison, input normalisation and output centring, Figures 2–3 (pp. 572–574). Only the optimiser and the initialisation stated there are kept (9.2).
- Sec. 6, conclusion and outlook, including classification (p. 574).

## 3. Nomenclature
Each meaning is sourced by the first of these that applies: (1) the paper's Nomenclature section: its wording, verbatim, with no citation; (2) an equation, table or figure number where the symbol is defined or printed, e.g. (Eq. n), (Table n), (Figure n), (SI Table n); (3) a page number, (p. n) or (SI p. n), only when no equation, table or figure applies. Wording taken from outside the Nomenclature is quoted exactly. A per-component form the equations use is noted, e.g. used per component as $`k_i`$ in Eqs. (n), (m). Wording from two places is never merged into one uncited meaning, and explanatory words added by the spec are labelled "spec wording:". "SI unit" is the unit the code uses. Where the paper's unit differs, both are noted.

The paper has no Nomenclature section and states no units. Spec wording: $`[x]`$ and $`[y]`$ denote the units of the inputs and of the outputs, which the paper leaves to the application.

| Symbol | Meaning | SI unit | Code name | Verified |
|---|---|---|---|---|
| $`\mathbf{x}`$, $`\mathbf{x}'`$ | input; "the covariance function $`k(\mathbf{x},\mathbf{x}')`$" (p. 568) | $`[x]`$ | `x`, `xp` | DM 19/12/26|
| $`X`$ | "Let $`X`$ denote all training inputs" (p. 568) | $`[x]`$ | `X` | DM 19/12/26|
| $`n`$ | "the number of training examples" (p. 567) | — | `n` | DM 19/12/26|
| $`y_i`$, $`\mathbf{y}`$ | "each scalar $`y_i`$ is obtained by adding Gaussian noise to $`f(\mathbf{x})`$ at input $`\mathbf{x}_i`$" (p. 568); "$`\mathbf{y}`$ all outputs" (p. 568) | $`[y]`$ | `y` | DM 19/12/26|
| $`f(\mathbf{x})`$, $`f_i`$, $`\mathbf{f}`$ | "a real-valued function $`f(\mathbf{x})`$" (p. 568); "$`f_i = f(\mathbf{x}_i)`$" (p. 568); "$`\mathbf{f}`$ the corresponding training latent function values" (p. 568) | $`[y]`$ | `f` | DM 19/12/26|
| $`\epsilon_i`$ | noise in "$`y_i = f_i + \epsilon_i`$, where $`\epsilon_i \sim N(0,\sigma^2)`$" (p. 568) | $`[y]`$ | `epsilon` | DM 19/12/26|
| $`\sigma^2`$ | noise variance: "$`\epsilon_i \sim N(0,\sigma^2)`$" (p. 568); "the noise variance $`\sigma^2`$" (p. 570). Spec wording: not the kernel signal variance $`\sigma_f^2`$ of p. 571 (not transcribed) | $`[y]^2`$ | `sigma2` | DM 19/12/26|
| $`m(\mathbf{x})`$ | "the mean function $`m(\mathbf{x})`$" (p. 568); see U1 | $`[y]`$ | `mean_function` | DM 19/12/26|
| $`k(\mathbf{x},\mathbf{x}')`$ | "a covariance function $`k(\mathbf{x},\mathbf{x}')`$" (p. 568) | $`[y]^2`$ | `k` | DM 19/12/26|
| $`\boldsymbol{\theta}`$ | "The covariance function typically depends on a set of hyperparameters $`\boldsymbol{\theta}`$." (p. 568) | per hyperparameter | `theta` | DM 19/12/26|
| $`K_{nn}`$ | "the $`n \times n`$ covariance matrix on the training inputs" (p. 568) | $`[y]^2`$ | `K_nn` | DM 19/12/26|
| $`K_{\mathbf{x}n}`$, $`K_{n\mathbf{x}}`$ | "$`K_{\mathbf{x}n}`$ is $`n`$-dimensional row vector of kernel function values between $`\mathbf{x}`$ and the training inputs and $`K_{n\mathbf{x}} = K_{\mathbf{x}n}^T`$" (p. 568) | $`[y]^2`$ | `K_xn`, `K_nx` | DM 19/12/26|
| $`I`$ | identity matrix (Eqs. (1), (2), (9)); not defined in the paper | — | `I` | DM 19/12/26|
| $`\mathcal{N}(\mathbf{a}\mid\mathbf{b},C)`$ | Gaussian density of $`\mathbf{a}`$ with mean $`\mathbf{b}`$ and covariance $`C`$ (spec wording); used in Eqs. (2), (3) (9), (10) and p. 568, not defined in the paper (M1) | — | — | DM 19/12/26|
| $`m_{\mathbf{y}}(\mathbf{x})`$ | "a posterior mean function" (Eq. (1)) | $`[y]`$ | `m_y` | DM 19/12/26|
| $`k_{\mathbf{y}}(\mathbf{x},\mathbf{x}')`$ | "a posterior covariance function" (Eq. (1)) | $`[y]^2`$ | `k_y` | DM 19/12/26|
| $`\mathbf{x}_*`$, $`y_*`$, $`f_*`$, $`\epsilon_*`$ | "the prediction of the output $`y_* = f_* + \epsilon_*`$ at some unseen input $`\mathbf{x}_*`$" (p. 568) | $`[x]`$; $`[y]`$ | `x_star`, `y_star`, `f_star`, `epsilon_star` | DM 19/12/26|
| $`m`$ | number of inducing variables: "we wish to use $`m`$ inducing variables" (p. 568). Spec wording: also used for the mean function $`m(\mathbf{x})`$ and as a subscript; see Section 12 note | — | `m` | DM 19/12/26|
| $`X_m`$ | "The inducing variables are latent function values evaluated at some inputs $`X_m`$." (p. 568) | $`[x]`$ | `X_m` | DM 19/12/26|
| $`\mathbf{f}_m`$ | "auxiliary inducing variables $`\mathbf{f}_m`$ evaluated at the pseudo-inputs $`X_m`$" (p. 569) | $`[y]`$ | `f_m` | DM 19/12/26|
| $`K_{mm}`$ | "the $`m \times m`$ covariance matrix on the inducing inputs" (p. 568) | $`[y]^2`$ | `K_mm` | DM 19/12/26|
| $`K_{nm}`$, $`K_{mn}`$ | "$`K_{nm}`$ is the $`n \times m`$ cross-covariance matrix between training and inducing points and $`K_{mn} = K_{nm}^T`$" (p. 568) | $`[y]^2`$ | `K_nm`, `K_mn` | DM 19/12/26|
| $`K_{\mathbf{x}m}`$, $`K_{m\mathbf{x}}`$, $`K_{m\mathbf{x}'}`$ | used in Eq. (6), not defined in the paper (U3) | $`[y]^2`$ | `K_xm`, `K_mx` | DM 19/12/26|
| $`Q_{nn}`$ | "$`Q_{nn} = K_{nm}K_{mm}^{-1}K_{mn}`$" (Eq. (9)) | $`[y]^2`$ | `Q_nn` | DM 19/12/26|
| $`\widetilde{K}`$ | "$`\widetilde{K} = \mathrm{Cov}(\mathbf{f}\mid\mathbf{f}_m) = K_{nn} - K_{nm}K_{mm}^{-1}K_{mn}`$" (Eq. (9)) | $`[y]^2`$ | `K_tilde` | DM 19/12/26|
| $`Tr(\cdot)`$ | matrix trace (spec wording); not defined in the paper  but used in Eq. (9) | — | `tr` | DM 19/12/26|
| $`F_V`$ | "the following variational lower bound of the true log marginal likelihood" (Eq. (8)); after optimising $`\phi`$, $`F_V(X_m)`$ (Eq. (9)) | — | `F_V` | DM 19/12/26|
| $`\phi(\mathbf{f}_m)`$ | "a “free” variational Gaussian distribution, where in general $`\phi(\mathbf{f}_m) \neq p(\mathbf{f}_m\mid\mathbf{y})`$, that depends on a mean vector $`\boldsymbol{\mu}`$ and a covariance matrix $`A`$" (p. 569); optimum $`\phi^*`$ (Eq. (10)) | — | `phi` | DM 19/12/26|
| $`\boldsymbol{\mu}`$ | "a mean vector" of $`\phi`$ (p. 569); optimum (Eq. (10)) | $`[y]`$ | `mu` | DM 19/12/26|
| $`A`$ | "a covariance matrix" of $`\phi`$ (p. 569); optimum (Eq. (10)) | $`[y]^2`$ | `A` | DM 19/12/26|
| $`\Sigma`$ | "$`\Sigma = (K_{mm} + \sigma^{-2}K_{mn}K_{nm})^{-1}`$" (Eq. (10)) | $`[y]^{-2}`$ | `Sigma` | DM 19/12/26|
| $`B`$ | "$`B = K_{mm}^{-1}AK_{mm}^{-1}`$" (Eq. (6)) | $`[y]^{-2}`$ | `B` | DM 19/12/26|
| $`m^q_{\mathbf{y}}(\mathbf{x})`$, $`k^q_{\mathbf{y}}(\mathbf{x},\mathbf{x}')`$ | "the approximate posterior GP mean and covariance functions" (Eq. (6)) | $`[y]`$; $`[y]^2`$ | `m_q`, `k_q` | DM 19/12/26|

## 4. Assumptions

| # | Assumption | Page | Verified |
|---|---|---|---|
| 1 | Additive Gaussian noise with one variance for all outputs: "each scalar $`y_i`$ is obtained by adding Gaussian noise to $`f(\mathbf{x})`$ at input $`\mathbf{x}_i`$, i.e. $`y_i = f_i + \epsilon_i`$, where $`\epsilon_i \sim N(0,\sigma^2)`$" (p. 568). Independence of the $`\epsilon_i`$ is not stated in words; it is implied by the covariance $`\sigma^2 I`$ in Eq. (2). | 568 | DM 19/12/26|
| 2 | Scalar outputs: "each scalar $`y_i`$" (p. 568). | 568 | DM 19/12/26|
| 3 | The inducing variables are draws from the same GP prior: "$`\mathbf{f}_m`$ are just function points drawn from the same GP prior as the training function values $`\mathbf{f}`$" (p. 569). | 569 | DM 19/12/26|
| 4 | Form of the variational distribution: "the augmented variational posterior $`q(\mathbf{f},\mathbf{f}_m)`$ where clearly from eq. (5) $`q(\mathbf{f},\mathbf{f}_m) = p(\mathbf{f}\mid\mathbf{f}_m)\phi(\mathbf{f}_m)`$" (p. 569), with $`\phi`$ Gaussian (p. 569). | 569 | DM 19/12/26|

## 5. Governing equations

### 5.1 Data model and joint model (unnumbered)
- Page: 568
- Verified: DM 19/12/26

$$
y_i = f_i + \epsilon_i, \qquad \epsilon_i \sim N(0,\sigma^2), \qquad f_i = f(\mathbf{x}_i)
$$

$$
p(\mathbf{y},\mathbf{f}) = p(\mathbf{y}\mid\mathbf{f})\thinspace p(\mathbf{f})
$$

Notes: "where $`p(\mathbf{y}\mid\mathbf{f})`$ is the likelihood and $`p(\mathbf{f})`$ the GP prior" (p. 568). The GP prior is described by "the mean function $`m(\mathbf{x})`$ and a covariance function $`k(\mathbf{x},\mathbf{x}')`$" (p. 568); the explicit form of $`p(\mathbf{f})`$ and $`p(\mathbf{y}\mid\mathbf{f})`$ is not printed (M1), and Eqs. (1), (2), (6), (9), (10) are written for a zero mean (U1).

### 5.2 Eq. (2): exact log marginal likelihood
- Page: 568
- Verified: DM 19/12/26

$$
\log p(\mathbf{y}) = \log\left[\mathcal{N}(\mathbf{y}\mid\mathbf{0},\sigma^2 I + K_{nn})\right]
$$

Notes: "The posterior GP depends on the values of the hyperparameters $`(\boldsymbol{\theta},\sigma^2)`$ which can be estimated by maximizing the log marginal likelihood given by" Eq. (2) (p. 568). The expanded log density is not printed (M1).

### 5.3 Eq. (1): exact posterior mean and covariance functions
- Page: 568
- Verified: DM 19/12/26

$$
m_{\mathbf{y}}(\mathbf{x}) = K_{\mathbf{x}n}(\sigma^2 I + K_{nn})^{-1}\mathbf{y}
$$

$$
k_{\mathbf{y}}(\mathbf{x},\mathbf{x}') = k(\mathbf{x},\mathbf{x}') - K_{\mathbf{x}n}(\sigma^2 I + K_{nn})^{-1}K_{n\mathbf{x}'}
$$

Notes: these are for the latent function $`f`$. "the Gaussian posterior distribution $`p(\mathbf{f}\mid\mathbf{y})`$ on the training latent variables $`\mathbf{f}`$ is computed by evaluating eq. (1) at the inputs $`X`$" (p. 568). $`K_{\mathbf{x}n}`$ is a row vector; $`K_{n\mathbf{x}'}`$ is the transpose of $`K_{\mathbf{x}'n}`$ (p. 568).

### 5.4 Exact predictive distribution of a noisy output (unnumbered)
- Page: 568
- Verified: DM 19/12/26

$$
p(y_*\mid\mathbf{y}) = \mathcal{N}(y_*\mid m_{\mathbf{y}}(\mathbf{x}_*),\thinspace k_{\mathbf{y}}(\mathbf{x}_*,\mathbf{x}_*) + \sigma^2)
$$

Notes: "the prediction of the output $`y_* = f_* + \epsilon_*`$ at some unseen input $`\mathbf{x}_*`$ is described by" this expression (p. 568). The noise variance is added for $`y_*`$, not for $`f_*`$. The joint predictive covariance over several test inputs is not printed.

### 5.5 Eq. (9): collapsed variational lower bound
- Page: 569
- Verified: DM 19/12/26

$$
F_V(X_m) = \log\left[\mathcal{N}(\mathbf{y}\mid\mathbf{0},\sigma^2 I + Q_{nn})\right] - \frac{1}{2\sigma^2}Tr(\widetilde{K})
$$

$$
Q_{nn} = K_{nm}K_{mm}^{-1}K_{mn}, \qquad \widetilde{K} = \mathrm{Cov}(\mathbf{f}\mid\mathbf{f}_m) = K_{nn} - K_{nm}K_{mm}^{-1}K_{mn}
$$

Notes: "The bound after this maximization is" Eq. (9) (p. 569), the maximisation being over $`\phi`$ in Eq. (8): "We can firstly maximize the bound by analytically solving for the optimal choice of the variational distribution $`\phi`$." (p. 569). The trace term is written $`-\frac{1}{2}\sigma^{-2}Tr(\widetilde{K})`$ on p. 570. $`F_V`$ also depends on $`(\boldsymbol{\theta},\sigma^2)`$ through the kernel matrices and the noise term; the argument list shows only $`X_m`$. Only the diagonal of $`\widetilde{K}`$ enters the trace.

### 5.6 Eq. (10): optimal variational distribution over the inducing variables
- Page: 570
- Verified: DM 19/12/26

$$
\phi^*(\mathbf{f}_m) = \mathcal{N}(\mathbf{f}_m\mid\boldsymbol{\mu},A)
$$

$$
\boldsymbol{\mu} = \sigma^{-2}K_{mm}\Sigma K_{mn}\mathbf{y}, \qquad A = K_{mm}\Sigma K_{mm}, \qquad \Sigma = (K_{mm} + \sigma^{-2}K_{mn}K_{nm})^{-1}
$$

Notes: "To compute this optimal $`\phi^*`$, we differentiate eq. (8) with respect to $`\phi(\mathbf{f}_m)`$ without imposing any constraints." (p. 570). "This now fully specifies our variational GP and we can use eq. (6) to make predictions in unseen input points." (p. 570). $`\Sigma`$ is a matrix, not a sum.

### 5.7 Eq. (6): approximate posterior GP mean and covariance functions
- Page: 569
- Verified: DM 19/12/26

$$
m^q_{\mathbf{y}}(\mathbf{x}) = K_{\mathbf{x}m}K_{mm}^{-1}\boldsymbol{\mu}
$$

$$
k^q_{\mathbf{y}}(\mathbf{x},\mathbf{x}') = k(\mathbf{x},\mathbf{x}') - K_{\mathbf{x}m}K_{mm}^{-1}K_{m\mathbf{x}'} + K_{\mathbf{x}m}BK_{m\mathbf{x}'}, \qquad B = K_{mm}^{-1}AK_{mm}^{-1}
$$

Notes: "The above defines the general form of the sparse posterior GP" (p. 569), for any $`(\boldsymbol{\mu},A)`$; the predictions use $`(\boldsymbol{\mu},A)`$ of Eq. (10) (5.6). These are for the latent function; the paper prints no sparse counterpart of 5.4 for a noisy output (U2). $`K_{\mathbf{x}m}`$ and $`K_{m\mathbf{x}'}`$ are not defined (U3).

### 5.8 Statements about Eq. (9) that the tests check
- Page: 567, 569, 570, 571
- Verified: DM 19/12/26

Lower bound:
- "maximization of the following variational lower bound of the true log marginal likelihood" (p. 569, introducing Eq. (8)).
- "The quantity in eq. (9) is computed in $`O(nm^2)`$ time and is a lower bound of the true log marginal likelihood for any value of the inducing inputs $`X_m`$." (p. 570)
- "jointly infers the inducing inputs and the kernel hyperparameters by maximizing a lower bound of the true log marginal likelihood" (p. 567, abstract).

Exactness:
- "When $`Tr(\widetilde{K}) = 0`$, the Nyström approximation is exact, i.e. $`K_{nn} = K_{nm}K_{mm}^{-1}K_{mn}`$, which means that the inducing variables become sufficient statistics and we can reproduce exactly the full GP prediction." (p. 570)
- "$`Tr(\widetilde{K})`$ represents the total variance of the conditional prior $`p(\mathbf{f}\mid\mathbf{f}_m)`$ which also corresponds to the squared error of predicting the training latent values $`\mathbf{f}`$ from the inducing variables $`\mathbf{f}_m`$" (p. 570).
- "A way to ensure that the full GP model will be recovered as we increase the number of inducing inputs is to select them from the training inputs." (p. 571, in the discussion of PP and SPGP; see U4).

Notes: the paper does not state in words that $`F_V`$ equals $`\log p(\mathbf{y})`$ when $`Tr(\widetilde{K}) = 0`$, nor that $`X_m = X`$ gives $`Tr(\widetilde{K}) = 0`$ (U4).

## 6. Constitutive relations and correlations
None in scope. The method leaves $`k(\mathbf{x},\mathbf{x}')`$ general; the paper's squared-exponential kernel belongs to its examples (Section 2, Not transcribed).

## 7. Boundary and initial conditions
None in scope.

## 8. Parameters
None in scope. The method has no fixed parameter values; $`\boldsymbol{\theta}`$, $`\sigma^2`$ and $`X_m`$ are fitted (9.1).

## 9. Numerical method used in the source

### 9.1 Joint maximisation of the bound
- Page: 567, 570, 571
- Verified: DM 19/12/26

- "We introduce a variational formulation for sparse approximations that jointly infers the inducing inputs and the kernel hyperparameters by maximizing a lower bound of the true log marginal likelihood." (p. 567)
- "Further maximization of the bound can be achieved by optimizing over $`X_m`$ and optionally over the number of these variables." (p. 570)
- "So far we assumed that the inducing inputs are selected by applying gradient-based optimization." (p. 570)
- "All these functions are continuous with respect to $`(X_m,\sigma^2,\boldsymbol{\theta})`$ and can be maximized using gradient-based optimization." (p. 571; "these functions" are $`F_V`$ and the PP and SPGP log likelihoods)
- Cost: Eq. (9) "is computed in $`O(nm^2)`$ time" (p. 570).
- The gradients of Eq. (9) are not printed (M2).

### 9.2 Optimiser and initialisation in the paper's experiments
- Page: 572, 573
- Verified: DM 19/12/26

- "For all sparse GP methods we jointly maximize the alternative objective functions w.r.t. hyperparameters $`(\boldsymbol{\theta},\sigma^2)`$ and the inducing inputs $`X_m`$ using the conjugate gradients algorithm. $`X_m`$ is initialized to a randomly chosen subset of training inputs. In each run all methods are initialized to the same inducing inputs and hyperparameters." (p. 572)
- "All the objective functions were jointly maximized over inducing inputs and hyperparameters." (p. 573, large datasets)
- No initial values of $`(\boldsymbol{\theta},\sigma^2)`$, stopping criterion or iteration count are stated.

## 10. Reported quantities and their definitions
None in scope.

## 11. Validation targets
None in scope. The properties the tests check are the statements in 5.8; the paper's numerical results are not transcribed (Section 2).

## 12. Ambiguities and errata
IDs by type. E, erratum: a printed item that cannot be right as printed. A, ambiguity: two places in the paper disagree, so more than one reading is possible. U, unstated: a detail the model needs is not stated. M, missing: a value, definition or reference is not given.

Spec wording, notation note: the symbol $`m`$ is used for the number of inducing variables, for the prior mean function $`m(\mathbf{x})`$, as the subscript of $`X_m`$, $`\mathbf{f}_m`$, $`K_{mm}`$, and in Sec. 3.1 (not transcribed) for an index set $`m \subset \{1,\dots,n\}`$; the posterior means are $`m_{\mathbf{y}}`$ and $`m^q_{\mathbf{y}}`$.

### 12.1 Errata (E)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|

### 12.2 Ambiguities (A)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|

### 12.3 Unstated (U)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| U1 | Prior mean, p. 568; Eqs. (1), (2), (6), (9), (10) | A GP is introduced with "the mean function $`m(\mathbf{x})`$" (p. 568), but every kept equation is written for a zero mean ($`\mathbf{0}`$ in Eqs. (2), (9); no mean term in Eqs. (1), (6), (10)). The paper does not say that the prior mean is zero, nor how a non-zero mean enters. Matters for the "physics in the mean" models. | (a) the method as printed covers a zero prior mean only; (b) a non-zero mean is handled some other way, which this paper does not give | (b), by centring: in its experiments the paper fits the zero-mean equations after "the outputs were centered so as to have zero mean on the training set" (p. 573). A known mean function is handled the same way (spec wording): if $`f \sim GP(m, k)`$ then $`f - m \sim GP(0, k)`$, so Eqs. (1), (2), (6), (9), (10) apply to $`\mathbf{y} - m(X)`$, and $`m(\mathbf{x})`$ is added back to the predictive mean. The model is unchanged, so this is not a deviation. Project use: for the physics-in-the-mean models, $`m(\mathbf{x}) = \rho\thinspace\eta(\mathbf{x}, \theta) + \beta_2`$ (kennedy2001, U4), with $`\rho`$ and $`\beta_2`$ optimised jointly with $`(\boldsymbol{\theta}, \sigma^2, X_m)`$. | DM 19/12/26|
| U2 | Sparse predictive distribution of a noisy output, Eq. (6) | Eq. (6) gives the approximate posterior of the latent function. For the exact model the paper adds $`\sigma^2`$ for a noisy output (5.4, p. 568); for the sparse model it prints no such expression. | (a) not given in this paper; (b) by analogy with 5.4, variance $`k^q_{\mathbf{y}}(\mathbf{x}_*,\mathbf{x}_*) + \sigma^2`$, not printed | (b): this follows from the paper's data model, not only by analogy. The output is "$`y_* = f_* + \epsilon_*`$" (p. 568), with $`\epsilon_* \sim N(0,\sigma^2)`$ independent of the data (5.1, Assumption 1), and the exact case adds $`\sigma^2`$ to the latent variance in the same way (5.4, p. 568). The sparse predictive distribution of $`y_*`$ is Gaussian with mean $`m^q_{\mathbf{y}}(\mathbf{x}_*)`$ and variance $`k^q_{\mathbf{y}}(\mathbf{x}_*,\mathbf{x}_*) + \sigma^2`$ (spec wording). | DM 19/12/26|
| U3 | $`K_{\mathbf{x}m}`$, $`K_{m\mathbf{x}'}`$ in Eq. (6), p. 569 | Not defined. The analogous $`K_{\mathbf{x}n}`$ is defined as an "$`n`$-dimensional row vector of kernel function values between $`\mathbf{x}`$ and the training inputs and $`K_{n\mathbf{x}} = K_{\mathbf{x}n}^T`$" (p. 568). | (a) $`K_{\mathbf{x}m}`$ is the $`m`$-dimensional row vector of kernel values between $`\mathbf{x}`$ and $`X_m`$, and $`K_{m\mathbf{x}'} = K_{\mathbf{x}'m}^T`$, by analogy | (a): it parallels $`K_{\mathbf{x}n}`$, "$`n`$-dimensional row vector of kernel function values between $`\mathbf{x}`$ and the training inputs" (p. 568), and $`K_{nm}`$, "the $`n \times m`$ cross-covariance matrix between training and inducing points" (p. 568). | DM 19/12/26|
| U4 | Equality of $`F_V`$ and $`\log p(\mathbf{y})`$, 5.8 | The paper states that when $`Tr(\widetilde{K}) = 0`$ the Nyström approximation is exact and "we can reproduce exactly the full GP prediction" (p. 570). It does not state that the bound then equals the exact log marginal likelihood, nor that $`X_m = X`$ (all training inputs as inducing inputs) gives $`Tr(\widetilde{K}) = 0`$. Substituting $`K_{nn} = K_{nm}K_{mm}^{-1}K_{mn}`$ into Eq. (9) gives $`Q_{nn} = K_{nn}`$ and a zero trace term, so Eq. (9) becomes Eq. (2); this is a reading of the equations, not a printed statement. With $`X_m = X`$, $`K_{nm} = K_{mm} = K_{nn}`$ needs $`K_{nn}`$ invertible. | (a) tests check only the printed statements: $`F_V \le \log p(\mathbf{y})`$ and, when $`Tr(\widetilde{K}) = 0`$, Eq. (6) with Eq. (10) equal to Eq. (1); (b) also check $`F_V = \log p(\mathbf{y})`$ when $`Tr(\widetilde{K}) = 0`$, by substitution in Eqs. (9) and (2); (c) also check (a) and (b) at $`X_m = X`$ | (c). Tests check $`F_V \le \log p(\mathbf{y})`$ for any $`X_m`$ (p. 570), and, at $`X_m = X`$, $`F_V = \log p(\mathbf{y})`$ and Eq. (6) with Eq. (10) equal to Eq. (1). These are analytical limits from the printed equations (spec wording): with $`K_{mm} = K_{nm} = K_{nn}`$, $`\widetilde{K} = 0`$ and $`Q_{nn} = K_{nn}`$, so Eq. (9) becomes Eq. (2); and $`m^q_{\mathbf{y}}(\mathbf{x}) = \sigma^{-2}K_{\mathbf{x}n}(K_{nn} + \sigma^{-2}K_{nn}K_{nn})^{-1}K_{nn}\mathbf{y} = K_{\mathbf{x}n}(\sigma^2 I + K_{nn})^{-1}\mathbf{y}`$, Eq. (1). Supporting text: selecting inducing inputs from the training inputs ensures "that the full GP model will be recovered" (p. 571); with $`X_m = X`$ and fixed hyperparameters, only the variational method matches the full GP (p. 572, Figure 2(a)). Invertibility of $`K_{nn}`$: the tests use a small problem with well-separated inputs, and the equality tolerance is justified from the condition number of $`K_{nn}`$. | DM 19/12/26|

### 12.4 Missing (M)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| M1 | $`\mathcal{N}(\cdot\mid\cdot,\cdot)`$ and $`p(\mathbf{f})`$, Eqs. (2), (9), (10), p. 568 | The Gaussian density notation is not defined and the expanded log density of Eqs. (2) and (9) is not printed; the GP prior $`p(\mathbf{f})`$ and likelihood $`p(\mathbf{y}\mid\mathbf{f})`$ are described in words only. The base of $`\log`$ is not stated. | open in this paper | Standard notation (spec wording): $`\mathcal{N}(\mathbf{a}\mid\mathbf{b},C)`$ is the multivariate normal density of $`\mathbf{a}`$ with mean $`\mathbf{b}`$ and covariance $`C`$; $`\log`$ is the natural logarithm; $`p(\mathbf{f}) = \mathcal{N}(\mathbf{f}\mid\mathbf{0},K_{nn})`$ and $`p(\mathbf{y}\mid\mathbf{f}) = \mathcal{N}(\mathbf{y}\mid\mathbf{f},\sigma^2 I)`$, which follow from 5.1. No item depends on the base of $`\log`$: the tests compare $`F_V`$ with $`\log p(\mathbf{y})`$ in the same base, and NLPD is a project definition. The plan's fallback spec of Rasmussen and Williams (2006) is not needed, since Eqs. (1) and (2) are printed here. | DM 19/12/26|
| M2 | Derivation and gradients of Eqs. (9), (10) | "Details of the derivation of this bound are given in a technical report (Titsias, 2009)." (p. 569). Gradients for the gradient-based optimisation (9.1) are not printed. The technical report is not available locally and is not used. | open; the technical report "Variational Model Selection for Sparse Gaussian Process Regression" (p. 574) | Not needed. Gradients come from automatic differentiation of Eq. (9); the paper prescribes gradient-based optimisation (p. 571) but not how the gradients are computed, so this is not a deviation. The lower-bound property is checked by tests (U4), not taken from the derivation. Project optimiser (decided 19 Dec 2026): L-BFGS with seeded random restarts for every model, as perdikaris2017 uses (p. 6), in place of the paper's conjugate gradients (p. 572); a deviation logged in `docs/deviations.md` with the fit code. Restart count, starting points and stopping criteria are set in the fit config. | DM 19/12/26|
