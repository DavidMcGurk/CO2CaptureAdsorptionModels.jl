# perdikaris2017: nonlinear autoregressive multi-fidelity GP (NARGP)

Status: verified

## 1. Source
The citation and DOI are authoritative: every reference in this spec resolves against the version of record they identify.

- Citation: P. Perdikaris, M. Raissi, A. Damianou, N. D. Lawrence and G. E. Karniadakis, "Nonlinear information fusion algorithms for data-efficient multi-fidelity modelling", Proc. R. Soc. A 473 (2017) 20160751.
- DOI: 10.1098/rspa.2016.0751
- Supporting information: none. The paper has no appendices and refers to no electronic supplementary material. Its Data accessibility statement (p. 14) points to code and datasets at https://github.com/paraklas/NARGP; that repository is not a source for this spec.
- Local copies (not in git; `docs/papers/` is ignored): `docs/papers/Perdikaris (2017) paper.pdf` (16 PDF pages).

The article is numbered 20160751 and its pages are numbered 1–16; page references below are these article pages, which equal the PDF pages of the local copy.

## 2. Scope
Short form. Used by model M2 (physics as a kernel input) and model M4 (M2 combined with a physics mean): a GP on an end-of-cycle process output whose inputs are the operating inputs augmented with the prediction of a deterministic low-fidelity simulator (a coarse-grid PDE model evaluated exactly at every point). Transcribed:

- the NARGP recursion relating level $`t`$ to level $`t-1`$, Eq. (2.11), for the structure of the M2 GP (5.1);
- the linear autoregressive form of Kennedy and O'Hagan as this paper writes it, Eq. (2.6), only because the paper defines its kernel (2.12) as reflecting it (5.2);
- how the training inputs at level $`t`$ are formed, and the noise model (5.3);
- the kernel of $`g_t`$, Eq. (2.12), and the squared exponential ARD base kernel, Eq. (2.13), for the M2 kernel (6.1, 6.2);
- for information only, the paper's training and prediction procedure, including Eq. (2.14), so that this project's departure (no GP at the low-fidelity level; its output known exactly at test points) can be stated against it (Section 9).

Not transcribed:
- standard GP regression, Eqs. (2.1)–(2.5), pp. 2–3 (referred to by number only in Section 9);
- the Markov property (2.7) and the recursive Kennedy–O'Hagan predictive mean and variance (2.8), (2.9), pp. 3–4;
- the general deep-GP formulation, Eq. (2.10), and its discussion, p. 4;
- the separable variant $`g_t = \rho(\mathbf{x}) f_{*_{t-1}}(\mathbf{x})`$ with a linear kernel, and its relation to Le Gratiet's scheme, p. 5;
- the Gaussian approximation for $`t > 2`$ with Girard et al.'s uncertain-input expressions, and multi-level ($`t > 2`$) generalities, p. 6;
- computational cost and scaling, p. 6;
- all results: the pedagogical example (3.1), (3.2), Figs 1–4, pp. 6–9; the Branin benchmark (3.3)–(3.5), Figs 5–8, pp. 9–12; the mixed-convection CFD case, Figs 9–10, pp. 12–14;
- the conclusion's remarks on noisy data and other GP variants, p. 14.

## 3. Nomenclature
The paper has no Nomenclature section. Each meaning is sourced by the first of these that applies: (1) an equation, table or figure number where the symbol is defined or printed, e.g. (Eq. n), (Table n), (Figure n), (SI Table n); (2) a page number, (p. n) or (SI p. n), only when no equation, table or figure applies. Wording taken from outside the Nomenclature is quoted exactly. A per-component form the equations use is noted, e.g. used per component as $k_i$ in Eqs. (n), (m). Wording from two places is never merged into one uncited meaning, and explanatory words added by the spec are labelled "spec wording:". "SI unit" is the unit the code uses. Where the paper's unit differs, both are noted. The paper is dimensionless throughout; units below are spec wording, written in terms of the quantities' own units: $`[x_i]`$ for input $`i`$, $`[y_t]`$ for the level-$`t`$ output.

| Symbol | Meaning | SI unit | Code name | Verified |
|---|---|---|---|---|
| $`\mathbf{x}`$ | "with $`\mathbf{x} \in \mathbb{R}^d`$" (Eq. (2.1)); components $`x_i`$, $`i = 1, \ldots, d`$ in Eq. (2.13) | $`[x_i]`$ per component | `x` | DM 19/12/26|
| $`d`$ | input dimension: "$`\mathbf{x} \in \mathbb{R}^d`$" (Eq. (2.1)) | — | `d` | DM 19/12/26|
| $`t`$, $`s`$ | "suppose that we have $`s`$ levels of information sources" (p. 3); $`t = 1, \ldots, s`$ "by increasing fidelity" (p. 3); "$`\boldsymbol{y}_s`$ denotes the output of the most accurate and expensive to evaluate model, whereas $`\boldsymbol{y}_1`$ is the output of the cheapest and least accurate model available" (p. 3) | — | `t`, `s` | DM 19/12/26|
| $`\mathbf{x}_t`$, $`\boldsymbol{y}_t`$ | "information sources producing outputs $`y_t(\mathbf{x}_t)`$, at locations $`\mathbf{x}_t \in D_t \subseteq \mathbb{R}^d`$" (p. 3) | $`[x_i]`$; $`[y_t]`$ | `x_t`, `y_t` | DM 19/12/26|
| $`\mathcal{D}_t`$ | "the observed data pairs" $`\mathcal{D}_t = \{\mathbf{x}_t, \boldsymbol{y}_t\}`$ (p. 3) | — | — | DM 19/12/26|
| $`n_t`$ | "the number of training point locations where we have observed data from the $`t`$-th information source" (Eq. (2.9)) | — | `n_t` | DM 19/12/26|
| $`f_t`$ | "$`f_{t-1}`$ and $`f_t`$ are GPs modelling the data at fidelity level $`(t-1)`$ and $`t`$, respectively" (Eq. (2.6)) | $`[y_t]`$ | `f_t` | DM 19/12/26|
| $`f_{*_{t-1}}`$ | "the GP posterior from the previous inference level $`f_{*_{t-1}}(\mathbf{x})`$" (p. 4); also printed $`f^*_{t-1}`$ (p. 5) | $`[y_{t-1}]`$ | `f_prev` | DM 19/12/26|
| $`g_t`$ | Eq. (2.11); "a $`(d+1)`$-dimensional map that jointly relates the input space and the outputs of the lower fidelity level to the output of the higher fidelity model" (p. 4) | $`[y_t]`$ | `g` | DM 19/12/26|
| $`k_{t_g}`$ | kernel of $`g_t`$ (Eq. (2.12)); also printed $`k_{g_t}`$ (p. 5) | $`[y_t]^2`$ | `k_g` | DM 19/12/26|
| $`k_{t_\rho}`$, $`k_{t_f}`$, $`k_{t_\delta}`$ | "valid covariance functions" (Eq. (2.12)) | spec wording: $`k_{t_\rho} k_{t_f}`$ and $`k_{t_\delta}`$ each in $`[y_t]^2`$ | `k_rho`, `k_f`, `k_delta` | DM 19/12/26|
| $`\theta_{t_\rho}`$, $`\theta_{t_f}`$, $`\theta_{t_\delta}`$ | "denote their hyper-parameters" (Eq. (2.12)) | — | `theta_rho`, `theta_f`, `theta_delta` | DM 19/12/26|
| $`k_t`$ | generic kernel of level $`t`$ in Eq. (2.13); the same symbol is the covariance of $`\delta_t`$ in Eq. (2.6) and of $`g_t`$ in Eq. (2.11) | $`[y_t]^2`$ | — | DM 19/12/26|
| $`\sigma_t^2`$ | "a variance parameter" (Eq. (2.13)) | spec wording: $`[y_t]^2`$ for $`k_{t_\delta}`$; the product $`\sigma^2`$ of $`k_{t_\rho}`$ times $`\sigma^2`$ of $`k_{t_f}`$ is in $`[y_t]^2`$ (U1) | `sigma2` | DM 19/12/26|
| $`(w_{i,t})_{i=1}^d`$ | "the ARD weights corresponding to fidelity level $`t`$" (Eq. (2.13)); spec wording: it multiplies the squared difference, so it is not a lengthscale | $`[x_i]^{-2}`$ in $`k_{t_\rho}`$, $`k_{t_\delta}`$; $`[y_{t-1}]^{-2}`$ in $`k_{t_f}`$ | `w` | DM 19/12/26|
| $`\rho`$ | "a scaling constant that quantifies the correlation between the model outputs $`\{\boldsymbol{y}_t, \boldsymbol{y}_{t-1}\}`$" (Eq. (2.6)) | $`[y_t]/[y_{t-1}]`$ | `rho` | DM 19/12/26|
| $`\delta_t`$, $`\mu_{\delta_t}`$ | "$`\delta_t(\mathbf{x}_t)`$ is a GP distributed with mean $`\mu_{\delta_t}`$ and covariance function $`k_t`$" (Eq. (2.6)) | $`[y_t]`$ | `delta`, `mu_delta` | DM 19/12/26|
| $`\mathbf{x}_*`$ | "a new input" (Eq. (2.3)) | $`[x_i]`$ | `x_star` | DM 19/12/26|

## 4. Assumptions

| # | Assumption | Page | Verified |
|---|---|---|---|
| 1 | $`g_t`$ has a zero-mean GP prior: "$`g_t \sim \mathcal{GP}(\boldsymbol{f}_t \mid \mathbf{0}, \ldots)`$" (Eq. (2.11)) | 4 | DM 19/12/26|
| 2 | "the independence assumption between the GPs $`z_{t-1}`$ and $`\delta_t`$", under which "the $`\delta_t`$ process gets implicitly 'absorbed' into $`g_t`$" | 4 | DM 19/12/26|
| 3 | Nested training sets: "the training inputs of the higher fidelity levels need to be a subset of the training inputs of the lower fidelity levels" (p. 3); "nested training sets (i.e. $`\mathbf{x}_t \subseteq \mathbf{x}_{t-1}`$)" (p. 4); see E1 | 3, 4 | DM 19/12/26|
| 4 | Noiseless observations: "noiseless observations $`\{\boldsymbol{y}_t, \boldsymbol{y}_{t-1}\}`$" (p. 4); "Given a set of nested and noiseless multi-fidelity input–output pairs" (p. 6); "we limited ourselves to cases with noiseless data" (p. 14) | 4, 6, 14 | DM 19/12/26|
| 5 | "under the assumption of noiseless data and stationary kernels, this leads to an equivalent Markov property as in equation (2.7)" | 4 | DM 19/12/26|
| 6 | "Throughout this work, all aforementioned kernel functions are chosen to have the squared exponential form [5] with ARD weights" | 5 | DM 19/12/26|

## 5. Governing equations

### 5.1 Eq. (2.11): NARGP recursion
- Page: 4
- Verified: DM 19/12/26

$$
f_t(\mathbf{x}) = g_t(\mathbf{x}, f_{*_{t-1}}(\mathbf{x})), \qquad g_t \sim \mathcal{GP}\big(\boldsymbol{f}_t \mid \mathbf{0}, k_t((\mathbf{x}, f_{*_{t-1}}(\mathbf{x})), (\mathbf{x}', f_{*_{t-1}}(\mathbf{x}')); \theta_t)\big)
$$

Notes: the second relation is printed in the text after the equation ("where $`g_t \sim \ldots`$"). $`f_{*_{t-1}}`$ is the posterior of the previous level, which replaces the GP prior $`f_{t-1}`$ of Eq. (2.10) (p. 4). The covariance $`k_t`$ here is specialised to $`k_{t_g}`$ of Eq. (2.12) (6.1). $`f_{*_{t-1}}(\mathbf{x})`$ is a scalar: $`g_t`$ is "$`(d+1)`$-dimensional" (p. 4; U4).

### 5.2 Eq. (2.6): linear autoregressive scheme of Kennedy and O'Hagan, as written in this paper
- Page: 3
- Verified: DM 19/12/26

$$
f_t(\mathbf{x}) = \rho f_{t-1}(\mathbf{x}) + \delta_t(\mathbf{x})
$$

Notes: with "$`\delta_t \sim \mathcal{GP}(\delta_t \mid \mu_{\delta_t}, k_t(\mathbf{x}_t, \mathbf{x}'_t; \theta_t))`$" (p. 3). Transcribed only because Eq. (2.12) is introduced as "a more structured prior for $`g_t`$ that better reflects the autoregressive nature of equation (2.6)" (p. 5). This is the paper's statement of [6] (Kennedy and O'Hagan 2000, Biometrika 87); it is not a transcription of that source.

### 5.3 Training data and noise model at level $`t`$
- Page: 4, 6
- Verified: DM 19/12/26

- Training data at level $`t \geq 2`$: "we train the $`(d+1)`$-dimensional GP model of equation (2.11) on the data $`\{(\mathbf{x}_t, f_{*_{t-1}}(\mathbf{x}_t)), \boldsymbol{y}_t\}`$" (p. 6, Step 2).
- The lower-level value at the training points: "under the assumption of nested training sets (i.e. $`\mathbf{x}_t \subseteq \mathbf{x}_{t-1}`$) and noiseless observations $`\{\boldsymbol{y}_t, \boldsymbol{y}_{t-1}\}`$, the training of $`g_t`$ given the available data $`\{\mathbf{x}_t, \boldsymbol{y}_t\}`$ reduces to a straightforward maximum-likelihood estimation problem since the posterior of the lower fidelity level evaluated at $`\mathbf{x}_t`$ (i.e. $`f_{*_{t-1}}(\mathbf{x}_t)`$) is by construction a known deterministic quantity." (p. 4). Whether this is the posterior mean or the observed $`\boldsymbol{y}_{t-1}`$ is not stated (U2).
- Noise model: "Assuming a Gaussian likelihood, the posterior distribution $`p(f \mid \boldsymbol{y}, \boldsymbol{X})`$ is tractable" (p. 3); data are noiseless at every level (Assumption 4). No noise variance appears in Eq. (2.2), where $`K_{ij} = k(\mathbf{x}_i, \mathbf{x}_j; \theta)`$ (p. 3); see U3.

## 6. Constitutive relations and correlations

### 6.1 Eq. (2.12): kernel of $`g_t`$
- Page: 5
- Verified: DM 19/12/26

$$
k_{t_g} = k_{t_\rho}(\mathbf{x}, \mathbf{x}'; \theta_{t_\rho}) \cdot k_{t_f}(f_{*_{t-1}}(\mathbf{x}), f_{*_{t-1}}(\mathbf{x}'); \theta_{t_f}) + k_{t_\delta}(\mathbf{x}, \mathbf{x}'; \theta_{t_\delta})
$$

Notes: $`k_{t_\rho}`$ and $`k_{t_\delta}`$ act on $`\mathbf{x}`$ only; $`k_{t_f}`$ acts on the lower-level output only. The hyperparameters "can be readily learnt from the data $`\{\mathbf{x}_t, \boldsymbol{y}_t\}`$ via the maximum-likelihood estimation procedure described in §2a (see equation (2.2)) using the kernel $`k_{t_g}`$" (p. 5). The paper states the count as "$`(2d+3)`$ instead of $`(d+3)`$ model hyper-parameters, assuming that all kernels account for directional anisotropy in each input dimension using automatic relevance determination (ARD) weights" (p. 5); see U1.

### 6.2 Eq. (2.13): squared exponential kernel with ARD weights
- Page: 5
- Verified: DM 19/12/26

$$
k_t(x, x'; \theta_t) = \sigma_t^2 \exp\left(-\frac{1}{2} \sum_{i=1}^{d} w_{i,t}(x_i - x'_i)^2\right)
$$

Notes: applies to each of $`k_{t_\rho}`$, $`k_{t_f}`$, $`k_{t_\delta}`$ (Assumption 6). For $`k_{t_f}`$ the input is the scalar $`f_{*_{t-1}}`$, so the sum has one term; the paper does not write this case out, but states that the weights cover "each individual dimension in $`\mathbf{x}_t`$ as well as the posterior predictions of the previous fidelity level $`f^*_{t-1}`$" (p. 5). $`w_{i,t}`$ are weights on the squared difference, not lengthscales. $`x`$ is printed non-bold here, bold in Eq. (2.12).

## 7. Boundary and initial conditions
None in scope.

## 8. Parameters
None in scope. All hyperparameters are estimated from data (9.2); the paper prints no values for them.

## 9. Numerical method used in the source
For information only: this project's own choices, where different, are logged in `docs/deviations.md`. Recorded here so that the departure of M2 and M4 (no GP at the low-fidelity level; its output known exactly at every training and test point) can be stated against the paper's procedure.

### 9.1 Level 1
- Page: 5
- Verified: DM 19/12/26

- "The first level of the proposed recursive scheme corresponds to a standard GP regression problem trained on the lowest fidelity data $`\{\mathbf{x}_1, \boldsymbol{y}_1\}`$, and, therefore, the predictive posterior distribution is Gaussian with a mean and covariance given by equations (2.4) and (2.5) using the kernel function $`k_1(\mathbf{x}_1, \mathbf{x}'_1; \theta_1)`$." (p. 5)

### 9.2 Hyperparameter estimation
- Page: 6, 7
- Verified: DM 19/12/26

- Maximum marginal log-likelihood, Eq. (2.2), at each level (p. 6, Steps 1 and 2).
- "Here, we have used the gradient descend optimizer L-BFGS [17] using randomized restarts to ensure convergence to a global optimum." (p. 6). The number of restarts is not given (M1).
- "All methods presented here were implemented using the open source library GPy" (p. 7).

### 9.3 Prediction at level $`t \geq 2`$
- Page: 5, 6
- Verified: DM 19/12/26

$$
\begin{aligned}
p(f_{*_t}(\mathbf{x}_*)) &:= p(f_t(\mathbf{x}_*, f_{*_{t-1}}(\mathbf{x}_*)) \mid f_{*_{t-1}}, \mathbf{x}_*, \boldsymbol{y}_t, \mathbf{x}_t) \cr
&= \int p(f_t(\mathbf{x}_*, f_{*_{t-1}}(\mathbf{x}_*)) \mid \boldsymbol{y}_t, \mathbf{x}_t, \mathbf{x}_*) \thinspace p(f_{*_{t-1}}(\mathbf{x}_*)) \thinspace \mathrm{d}\mathbf{x}_*
\end{aligned}
$$


- Eq. (2.14), p. 6; integration variable as printed, see E2.
- "predictions need to be made given a test point $`(\mathbf{x}_*, f_{*_{t-1}}(\mathbf{x}_*))`$. To this end, note that $`f_{*_{t-1}}(\mathbf{x}_*)`$ will generally follow a non-Gaussian distribution, except for the case $`t = 2`$ where it remains Gaussian. Therefore, for all cases with $`t \geq 2`$, we have to perform predictions given uncertain inputs" (pp. 5–6).
- "we compute the predictive mean and variance of all posteriors $`p(f_{*_t}(\mathbf{x}_*))`$, $`t \geq 2`$, using Monte Carlo integration of equation (2.14)." (p. 6). "This requires sampling the posteriors at each level $`p(f_{*_t}(\mathbf{x}_*))`$, $`t = 1, \ldots, s`$, and propagating each output as an input to the next recursive level." (p. 6, Step 3). The number of samples is not given (M1).

## 10. Reported quantities and their definitions
None in scope.

## 11. Validation targets
None in scope. The paper's benchmarks are out of scope (Section 2).

## 12. Ambiguities and errata
IDs by type. E, erratum: a printed item that cannot be right as printed. A, ambiguity: two places in the paper disagree, so more than one reading is possible. U, unstated: a detail the model needs is not stated. M, missing: a value, definition or reference is not given.

### 12.1 Errata (E)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| E1 | Nesting of designs, p. 3 | Printed "$`\mathcal{D}_1 \subseteq \mathcal{D}_2 \subseteq \mathcal{D}_s`$" (p. 3), and "$`\mathcal{D}_1 \subseteq \mathcal{D}_2`$" with $`n_1 = 50`$, $`n_2 = 14`$ (p. 7), which cannot hold. The same page says "the training inputs of the higher fidelity levels need to be a subset of the training inputs of the lower fidelity levels" (p. 3), and p. 4 has "$`\mathbf{x}_t \subseteq \mathbf{x}_{t-1}`$". | (a) $`\mathcal{D}_s \subseteq \ldots \subseteq \mathcal{D}_1`$ on inputs, as the text on pp. 3, 4; (b) as printed | (a): the sentence after the printed chain says "the training inputs of the higher fidelity levels need to be a subset of the training inputs of the lower fidelity levels" (p. 3); p. 4 has "$`\mathbf{x}_t \subseteq \mathbf{x}_{t-1}`$"; and with $`n_1 = 50`$, $`n_2 = 14`$ (p. 7) the printed $`\mathcal{D}_1 \subseteq \mathcal{D}_2`$ cannot hold. Project: the low-fidelity output is evaluated at every point, so nesting holds trivially. | DM 19/12/26|
| E2 | Eq. (2.14), p. 6 | The integral is printed with $`\mathrm{d}\mathbf{x}_*`$, although $`\mathbf{x}_*`$ is the fixed test point on the left-hand side and the integrand is weighted by $`p(f_{*_{t-1}}(\mathbf{x}_*))`$. | (a) integration over $`f_{*_{t-1}}(\mathbf{x}_*)`$; (b) as printed | (a): the integrand is weighted by "$`p(f_{*_{t-1}}(\mathbf{x}_*))`$ … the posterior distribution of the previous level" (p. 6); the uncertain input is $`f_{*_{t-1}}(\mathbf{x}_*)`$, "we have to perform predictions given uncertain inputs" (p. 6); and Step 3 samples the lower-level posteriors at the test point (p. 6). Project: no integral, since the low-fidelity output is known exactly (U4). | DM 19/12/26|

### 12.2 Ambiguities (A)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|

### 12.3 Unstated (U)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| U1 | Variances of the product term, Eq. (2.12), p. 5 | Whether $`k_{t_\rho}`$ and $`k_{t_f}`$ each carry a free $`\sigma_t^2`$ is not stated. Spec wording: with Eq. (2.13) for all three kernels, counting $`d+1`$ for $`k_{t_\rho}`$, $`2`$ for $`k_{t_f}`$ and $`d+1`$ for $`k_{t_\delta}`$ gives $`2d+4`$; the printed count is $`2d+3`$ (p. 5). | (a) one variance for the product (the other fixed), giving $`2d+3`$; (b) both free (not identifiable separately) | (a): the variances of $`k_{t_\rho}`$ and $`k_{t_f}`$ enter Eq. (2.12) only as a product, so only the product is identifiable; one variance for the product gives the printed count $`2d+3`$ (p. 5) (spec wording). The model is the same under (a) and (b), so (a) is not a deviation. | DM 19/12/26|
| U2 | Value of $`f_{*_{t-1}}(\mathbf{x}_t)`$ at training points, pp. 4, 6 | Called "by construction a known deterministic quantity" (p. 4), but not stated whether it is the lower-level posterior mean or the observed $`\boldsymbol{y}_{t-1}`$ at $`\mathbf{x}_t`$. | (a) posterior mean of level $`t-1`$ at $`\mathbf{x}_t`$; (b) observed $`\boldsymbol{y}_{t-1}(\mathbf{x}_t)`$ | (a) and (b) coincide under the paper's assumptions (spec wording): with noiseless data (Assumption 4) and nested inputs, $`\mathbf{x}_t`$ is a training input of level $`t-1`$, where the noise-free posterior of Eqs. (2.4), (2.5) interpolates, with mean $`\boldsymbol{y}_{t-1}(\mathbf{x}_t)`$ and variance zero; hence "by construction a known deterministic quantity" (p. 4). Project: both are the exactly evaluated low-fidelity output at $`\mathbf{x}_t`$ (U4). | DM 19/12/26|
| U3 | Noise or nugget term, pp. 3, 6 | Data are noiseless and Eq. (2.2) has no noise variance, but whether the fitted GPs (GPy, p. 7) included a noise or jitter variance, and its value or whether it was estimated, is not stated. | (a) none; (b) fixed small value; (c) estimated | Not resolved from this paper, which assumes noiseless data at every level (pp. 4, 6, 14). Project: the likelihood is titsias2009 5.1 with $`\sigma^2`$ estimated, because the high-fidelity targets carry variation the GP must model. This departs from Assumption 4 and is logged in `docs/deviations.md` with the code of the physics-as-kernel-input models. | DM 19/12/26|
| U4 | Exactly known low-fidelity output, pp. 4–6 | The paper's lower level is always a GP posterior trained on data $`\{\mathbf{x}_{t-1}, \boldsymbol{y}_{t-1}\}`$, uncertain at test points and propagated by Monte Carlo through Eq. (2.14) (9.3). It does not treat a lower level evaluated exactly at every training and test point, nor a vector-valued lower-level output ($`g_t`$ is "$`(d+1)`$-dimensional", p. 4). | none given in this paper | Project, two parts. (i) Exact low-fidelity output at training and test points: the limit of a level-$`(t-1)`$ posterior with zero variance everywhere, which p. 4 already assumes at training points; Eq. (2.14) then reduces to GP prediction at $`(\mathbf{x}_*, f_{*_{t-1}}(\mathbf{x}_*))`$ with no Monte Carlo (spec wording). Extending it to test points departs from the paper's procedure (Section 9) and is logged in `docs/deviations.md` with the code. (ii) Scalar lower-level input: each output's GP takes the low-fidelity prediction of the same output only, so $`g_t`$ is $`(d+1)`$-dimensional as printed (p. 4). Several low-fidelity outputs as inputs would go beyond the paper and would be a deviation. | DM 19/12/26|
| U5 | Scaling of inputs and outputs | Whether $`\mathbf{x}`$, $`f_{*_{t-1}}`$ or $`\boldsymbol{y}_t`$ are normalised before fitting is not stated; this affects the meaning of $`w_{i,t}`$ and $`\sigma_t^2`$. | (a) none; (b) some normalisation | Not stated, and it does not change the model (spec wording): with ARD weights (Eq. 2.13), rescaling input $`i`$, including the lower-level output as the input of $`k_{t_f}`$, by $`s_i`$ only reparametrises $`w_{i,t} \to s_i^2 w_{i,t}`$, and rescaling $`\boldsymbol{y}_t`$ only rescales $`\sigma_t^2`$. The project's standardisation of inputs and outputs (plan, Sec. 4) is therefore not a deviation. | DM 19/12/26|

### 12.4 Missing (M)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| M1 | Solver and sampling settings, p. 6 | Not given: the number of L-BFGS restarts and how starting points are drawn, hyperparameter bounds or priors, and the number of Monte Carlo samples for Eq. (2.14). | open in this paper | Monte Carlo samples: not needed, since no integral is evaluated (U4). Number of restarts, how starting points are drawn (seeded `StableRNG`) and bounds: project settings in the fit config. Optimiser: L-BFGS with randomized restarts, as here (p. 6), for every model (titsias2009 M2). | DM 19/12/26|
