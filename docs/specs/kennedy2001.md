# kennedy2001: Model inadequacy (discrepancy) model of Kennedy and O'Hagan

Status: verified

## 1. Source
The citation and DOI are authoritative: every reference in this spec resolves against the version of record they identify.

- Citation: M. C. Kennedy and A. O'Hagan, "Bayesian calibration of computer models", J. R. Stat. Soc. B 63(3) (2001) 425–464.
- DOI: 10.1111/1467-9868.00294
- Supporting information: none. The paper defers "fuller mathematical details" to Kennedy and O'Hagan (2000b), "Supplementary details on Bayesian calibration of computer codes", University of Sheffield technical report (p. 437; reference list p. 449). It is not in `docs/papers/` (M2).
- Local copies (not in git; `docs/papers/` is ignored): `docs/papers/Kennedy and O'Hagan (2001) paper.pdf` (40 PDF pages: paper pp. 425–448, references pp. 448–450, discussion pp. 450–460, authors' reply pp. 460–463, references in the discussion pp. 463–464).

Page references use the journal's page numbers, not PDF page numbers, so they hold for any copy of the version of record. Journal page = PDF page + 424.

## 2. Scope
Short form. Used for the project's GP discrepancy models "M3, physics in the mean" and "M4": a GP model of the discrepancy between observed output and a computer model (a coarse-grid PDE model) that is evaluated exactly at every point (not emulated), with the calibration parameters $`\theta`$ fixed at nominal values (no calibration). Note: the project's names M3 and M4 are not the paper's Models M3 and M4 (Section 6.4, A2).

Transcribed, each with its use:
1. The observation equation relating the observations $`z_i`$, the true process $`\zeta`$, the computer model $`\eta(\mathbf{x}, \theta)`$, the scale $`\rho`$, the model inadequacy function $`\delta(\mathbf{x})`$ and the observation error $`e_i`$: Eqs. (5), (6), for the structure of the discrepancy model (Section 5).
2. The stated assumptions on $`\delta`$ and $`e_i`$: GP prior and its mean form $`\mathbf{h}_2(\mathbf{x})^{\mathrm{T}}\beta_2`$, independence statements, $`e_i \sim N(0, \lambda)`$ (Sections 4, 5.3).
3. What $`\rho`$ is and how the paper treats it, for the decision whether to fit $`\rho`$ or fix it at 1 (Section 9.1, U4), with the authors' rewriting of the model in their reply, Eq. (13), as evidence (Section 5.4).
4. The covariance forms the paper uses for $`\delta`$, with hyperparameter names: Eqs. (3), (4), (12), the isotropic Gaussian forms, and the Matérn form by reference only (Section 6).
5. How the paper's own example treats a computer model that is evaluated, not emulated (Section 9.2), as evidence for the reading of items 1–4 in the project's setting.

Not transcribed:
- Overview, classification of uncertainties, examples and literature review, Sections 1–2 (pp. 425–431); the definition of model inadequacy on p. 427 is quoted only as a note to Eq. (5).
- Section 3 beyond Eqs. (1)–(4): powered-exponential, per-dimension $`\alpha_j`$ and full-matrix $`\exp(-\mathbf{d}^{\mathrm{T}}\Omega\mathbf{d})`$ generalisations, semivariogram, other nonparametric models (pp. 433–434).
- The GP emulator of $`\eta`$: its prior $`N\{m_1, c_1\}`$, $`\mathbf{h}_1`$, $`\beta_1`$, Eq. (11), separability (pp. 436, 441–442).
- Calibration: meaning of true parameter values (Section 4.3, pp. 436–437), joint prior Eq. (8), data vector $`\mathbf{d}`$, $`\mathbf{H}(\theta)`$, $`\mathbf{V}_d(\theta)`$, posterior Eq. (9) (pp. 436–438).
- Two-stage hyperparameter estimation (Section 4.5, pp. 438–439), except the statements on $`\rho`$ in Section 9.1; hyperparameter priors including $`p(\omega) \propto \omega^{-1}`$ and the prior for $`\theta`$ (p. 442).
- Calibrated prediction: Eq. (10) and the posterior covariance (pp. 439–440); uncertainty analysis $`K`$, $`L`$, $`F(g)`$ (p. 440).
- Design (Section 5.1, pp. 440–441) and computation, Gauss–Hermite quadrature (Section 5.3, pp. 442–443).
- The Tomsk application: data, results, Table 1, Fig. 2, Model M2 (pp. 443–447), except the statements in Sections 6.4 and 9.2.
- Conclusions (pp. 447–448).
- The discussion contributions (pp. 450–460), among them Cooke on what to believe about Eq. (6) (p. 457) and Tjelmeland on treating a coarse-grid simulator as a known function (p. 460); the authors' reply (pp. 460–463) except Eq. (13) and its sentence on identification.

## 3. Nomenclature
Each meaning is sourced by the first of these that applies: (1) the paper's Nomenclature section: its wording, verbatim, with no citation; (2) an equation, table or figure number where the symbol is defined or printed, e.g. (Eq. n), (Table n), (Figure n), (SI Table n); (3) a page number, (p. n) or (SI p. n), only when no equation, table or figure applies. Wording taken from outside the Nomenclature is quoted exactly. A per-component form the equations use is noted, e.g. used per component as $k_i$ in Eqs. (n), (m). Wording from two places is never merged into one uncited meaning, and explanatory words added by the spec are labelled "spec wording:". "SI unit" is the unit the code uses. Where the paper's unit differs, both are noted.

The paper has no Nomenclature section and gives no units: it is a statistical method for a scalar output in any units. "[z]" below means spec wording: the unit of the observed output, which is also the unit of $`\eta`$ when $`\rho`$ is dimensionless.

| Symbol | Meaning | SI unit | Code name | Verified |
|---|---|---|---|---|
| $`\mathbf{x}`$ | "variable inputs" (p. 435); $`\mathbf{x} = (x_1, \ldots, x_{q_1})`$ (p. 435) | per input | `x` | DM 19/12/26|
| $`\theta`$ | "(vector of) calibration parameters" (p. 435) | per parameter | `theta` | DM 19/12/26|
| $`\eta(\mathbf{x}, \mathbf{t})`$ | "the output of the computer model when the variable inputs are given values $`\mathbf{x}`$ … and when the calibration inputs are given values $`\mathbf{t}`$" (p. 435) | [z] | `eta` | DM 19/12/26|
| $`\zeta(\mathbf{x})`$ | "the true value of the real process when the variable inputs take values $`\mathbf{x}`$" (p. 435) | [z] | `zeta` | DM 19/12/26|
| $`z_i`$ | "an observation of $`\zeta(\mathbf{x}_i)`$ for known variable inputs $`\mathbf{x}_i`$, but subject to error" (p. 435); $`\mathbf{z} = (z_1, \ldots, z_n)^{\mathrm{T}}`$ | [z] | `z` | DM 19/12/26|
| $`n`$ | number of observations: "the $`n`$ observations $`\mathbf{z}`$" (p. 435) | — | `n` | DM 19/12/26|
| $`e_i`$ | "the observation error for the $`i`$th observation" (Eq. 5) | [z] | `e` | DM 19/12/26|
| $`\rho`$ | "an unknown regression parameter" (Eq. 5) | — (spec wording: if $`\eta`$ and $`z`$ share a unit) | `rho` | DM 19/12/26|
| $`\delta(\mathbf{x})`$ | "a model inadequacy function that is *independent* of the code output $`\eta(\cdot, \cdot)`$" (Eq. 5) | [z] | `delta` | DM 19/12/26|
| $`\lambda`$ | variance of $`e_i`$: "the $`e_i`$s are independently distributed as $`N(0, \lambda)`$" (p. 435); a different meaning in Eq. (13), see A1 | [z]$`^2`$ | `lambda` | DM 19/12/26|
| $`m_2(\cdot)`$, $`c_2(\cdot, \cdot)`$ | mean and covariance function of the GP prior for $`\delta`$: "$`\delta(\cdot) \sim N\{m_2(\cdot), c_2(\cdot, \cdot)\}`$" (p. 436) | [z], [z]$`^2`$ | `m_2`, `c_2` | DM 19/12/26|
| $`\mathbf{h}_2(\mathbf{x})`$ | regressor vector of $`m_2`$: "$`m_2(\mathbf{x}) = \mathbf{h}_2(\mathbf{x})^{\mathrm{T}}\beta_2`$" (p. 436); general form "a vector of $`p`$ known functions over $`\mathcal{X}`$" (Eq. 1) | — | `h_2` | DM 19/12/26|
| $`\beta_2`$ | coefficients of $`m_2`$ (p. 436); general form "a vector of $`p`$ unknown coefficients" (Eq. 1); with $`\mathbf{h}_2(\mathbf{x}) = (1)`$, "scalars and represent unknown constant means" (p. 441) | [z] when $`\mathbf{h}_2 = (1)`$ | `beta_2` | DM 19/12/26|
| $`\psi`$, $`\psi_2`$ | "further hyperparameters" of the covariance functions (p. 436); $`\psi_2`$: "the hyperparameters $`\psi_2`$ of $`c_2(\cdot, \cdot)`$" (p. 438); members not listed (U3) | — | `psi_2` | DM 19/12/26|
| $`\phi`$ | "We also denote $`(\rho, \lambda, \psi)`$ collectively by $`\phi`$" (p. 436) | — | `phi` | DM 19/12/26|
| $`\sigma^2`$ | "a common (unknown) variance" (Eq. 3); for $`\delta`$ written $`\sigma_2^2`$ (Eq. 12): subscript 2 indexes $`\delta`$ | [z]$`^2`$ | `sigma_2_sq` | DM 19/12/26|
| $`r(\cdot)`$ | "a correlation function having the property $`r(0) = 1`$" (Eq. 3) | — | `r` | DM 19/12/26|
| $`\omega_j`$ | "roughness parameters $`\omega_1, \ldots, \omega_q`$" (Eq. 4) | [x_j]$`^{-2}`$ (spec wording) | `omega` | DM 19/12/26|
| $`\Omega^*_{\mathbf{x}}`$ | matrix of $`c_2`$ (Eq. 12), one of "the roughness matrices" (p. 442), with "diagonal forms for $`\Omega_{\mathbf{t}}`$, $`\Omega_{\mathbf{x}}`$ and $`\Omega^*_{\mathbf{x}}`$" (p. 441); the general $`\Omega`$ "in equation (4) has the form $`\Omega = \mathrm{diag}(\omega_1, \ldots, \omega_q)`$" (p. 434) | diagonal entries [x_j]$`^{-2}`$ (spec wording) | `Omega_star_x` | DM 19/12/26      |
| $`\omega`$ (isotropic) | single roughness parameter of "the isotropic form $`r(\mathbf{d}) = \exp(-\omega\mathbf{d}^{\mathrm{T}}\mathbf{d})`$" (p. 442) | [x]$`^{-2}`$ (spec wording) | `omega` | DM 19/12/26|
| $`b`$ | parameter of "the isotropic Gaussian correlation function $`c(\mathbf{x}, \mathbf{x}') = \exp(-b\lvert\mathbf{x} - \mathbf{x}'\rvert^2)`$" (p. 446) | [x]$`^{-2}`$ (spec wording) | `b` | DM 19/12/26|

## 4. Assumptions

| # | Assumption | Page | Verified |
|---|---|---|---|
| 1 | $`e_i`$ "also includes any residual variation as well as observation error"; the two cannot be separated without replication. | 435 | DM 19/12/26|
| 2 | "We shall suppose that the $`e_i`$s are independently distributed as $`N(0, \lambda)`$." | 435 | DM 19/12/26|
| 3 | "The assumption of normality may require a transformation of the raw data, as in our use of log-deposition in Section 6." | 435 | DM 19/12/26|
| 4 | $`\delta(\cdot)`$ "is *independent* of the code output $`\eta(\cdot, \cdot)`$" (p. 435); "with $`\eta(\cdot, \cdot)`$ and $`\delta(\cdot)`$ independent" (p. 436). Independence of $`e_i`$ from $`\delta`$ and $`\eta`$: U1. | 435, 436 | DM 19/12/26|
| 5 | $`\rho`$ constant: Eq. (6) follows from a Markov assumption "except that $`\rho`$ may formally depend on $`\mathbf{x}`$. The further assumption that $`\rho`$ is constant seems natural and follows if we have *stationary* processes $`\eta(\cdot, \cdot)`$, $`\delta(\cdot)`$ and $`\zeta(\cdot)`$." | 436 | DM 19/12/26|
| 6 | GP prior for $`\delta`$, mean and covariance modelled hierarchically, linear-model mean with weak prior: Section 5.3. | 436 | DM 19/12/26|
| 7 | Default regressors: "unless there is prior information to suggest more complex modelling, we take $`\mathbf{h}_1(\mathbf{x}, \mathbf{t}) = (1)`$ and $`\mathbf{h}_2(\mathbf{x}) = (1)`$ as defaults." | 441 | DM 19/12/26|
| 8 | Stationarity of $`\delta`$'s covariance: formula (3) "expresses stationarity in prior information" (p. 433); used for $`c_2`$ through Eq. (12) (p. 441). | 433, 441 | DM 19/12/26|
| 9 | Gaussian covariance forms "imply a belief in differentiability of both $`\eta(\cdot, \cdot)`$ and $`\delta(\cdot)`$, and indeed imply a belief that these functions are analytic", which for $`\zeta(\cdot)`$ "will often be inappropriate". | 441–442 | DM 19/12/26|
| 10 | Diagonal roughness matrices: "any elliptical anisotropy in the covariances is oriented along the individual parameter axes. A transformation may be relevant to make this assumption more realistic". | 442 | DM 19/12/26|

## 5. Governing equations

### 5.1 Eq. (5): observation equation
- Page: 435
- Verified: DM 19/12/26

$$
z_i = \zeta(\mathbf{x}_i) + e_i = \rho\thinspace\eta(\mathbf{x}_i, \theta) + \delta(\mathbf{x}_i) + e_i
$$

Notes: $`\theta`$ in $`\eta`$ is the unknown true value of the calibration inputs, as distinct from a run input $`\mathbf{t}`$ (p. 435); in this project it is fixed at nominal values. $`\rho`$ multiplies $`\eta`$ only, not $`\delta`$. Model inadequacy is defined on p. 427 as "the difference between the true mean value of the real world process and the code output at the true values of the inputs"; with $`\rho \ne 1`$ that difference is $`(\rho - 1)\eta + \delta`$, not $`\delta`$ (spec wording).

### 5.2 Eq. (6): true process
- Page: 436
- Verified: DM 19/12/26

$$
\zeta(\mathbf{x}) = \rho\thinspace\eta(\mathbf{x}, \theta) + \delta(\mathbf{x})
$$

Notes: "with $`\eta(\cdot, \cdot)`$ and $`\delta(\cdot)`$ independent. This is, of course, merely one way of modelling the relationship between the code output and reality." (p. 436); "equation (6) is just one possible formulation; equally cogent arguments could probably be evinced in favour of other models." (p. 436).

### 5.3 GP prior for delta: p. 436 (unnumbered), with Eqs. (1), (2), (7)
- Page: 433, 436
- Verified: DM 19/12/26

$$
\delta(\cdot) \sim N\{m_2(\cdot),\ c_2(\cdot, \cdot)\}, \qquad m_2(\mathbf{x}) = \mathbf{h}_2(\mathbf{x})^{\mathrm{T}}\beta_2
$$

$$
p(\beta_1, \beta_2) \propto 1 \qquad (7)
$$

Notes: $`N\{m(\cdot), c(\cdot, \cdot)\}`$ denotes a Gaussian process with mean function $`m`$ and covariance function $`c`$ (p. 432). The general hierarchical forms are Eq. (1), $`m(\cdot) = \mathbf{h}(\cdot)^{\mathrm{T}}\beta`$, and Eq. (2), $`f(\mathbf{x}) = m(\mathbf{x}) + e(\mathbf{x}) = \mathbf{h}(\mathbf{x})^{\mathrm{T}}\beta + e(\mathbf{x})`$, "where $`e(\mathbf{x})`$ is a zero-mean Gaussian process, with covariance function $`c(\cdot, \cdot)`$" (p. 433); this $`e(\mathbf{x})`$ is not the observation error $`e_i`$ (A3). $`\beta_1`$ belongs to the emulator of $`\eta`$ (out of scope). With the default $`\mathbf{h}_2(\mathbf{x}) = (1)`$, $`\beta_2`$ is a scalar constant mean of $`\delta`$ (p. 441). Covariance $`c_2`$: Section 6.

### 5.4 Eq. (13): authors' rewriting of Eq. (5) in their reply
- Page: 460
- Verified: DM 19/12/26

$$
z_i = g(\mathbf{x}_i, \lambda) + \epsilon(\mathbf{x}_i)
$$

"where $`g(\mathbf{x}_i, \lambda) = \mathbf{h}(\mathbf{x}_i)^{\mathrm{T}}\beta + \rho\thinspace\eta(\mathbf{x}_i, \theta)`$, so that $`\lambda`$ includes $`\theta`$, $`\beta`$ and $`\rho`$, and $`\epsilon(\mathbf{x}_i) = e(\mathbf{x}_i) + e_i`$ is an error term which is correlated in the space of the variable parameters $`\mathbf{x}`$ but includes a 'nugget term' for the variance of $`e_i`$." (p. 460)

Notes: written "for the moment we shall assume that the code $`\eta(\cdot, \cdot)`$ is known" (p. 460), which is the project's case. Here $`\lambda`$ is a parameter vector, not the variance of $`e_i`$, and $`e(\mathbf{x})`$ is the zero-mean part of $`\delta`$ from Eq. (2) (A1, A3). "It seems to us that these two components are intrinsically well defined as in any regression problem." (p. 460); "We do not believe that there is any fundamental unidentifiability in our formulation." (p. 461).

## 6. Constitutive relations and correlations

### 6.1 Eq. (3): stationary covariance, first stage
- Page: 433
- Verified: DM 19/12/26

$$
c(\cdot, \cdot) = \sigma^2 r(\mathbf{x} - \mathbf{x}')
$$

Notes: "$`r(\cdot)`$ is a correlation function having the property $`r(0) = 1`$. This formulation expresses stationarity in prior information about $`e(\cdot)`$; we have a common (unknown) variance $`\sigma^2`$ and correlation that only depends on $`\mathbf{x} - \mathbf{x}'`$." (p. 433)

### 6.2 Eq. (4): product Gaussian correlation
- Page: 433
- Verified: DM 19/12/26

$$
r(\mathbf{x} - \mathbf{x}') = \exp\left\lbrace -\sum_{j=1}^{q} \omega_j (x_j - x_j')^2 \right\rbrace
$$

Notes: $`\omega_j`$ multiplies the squared distance directly; there is no factor $`1/2`$ and it is not a length scale. "Then at the next stage we would express prior distributions for the variance $`\sigma^2`$ and the roughness parameters $`\omega_1, \ldots, \omega_q`$." (p. 433)

### 6.3 Eq. (12): covariance of delta
- Page: 441
- Verified: DM 19/12/26

$$
c_2(\mathbf{x}, \mathbf{x}') = \sigma_2^2 \exp\lbrace -(\mathbf{x} - \mathbf{x}')^{\mathrm{T}} \Omega^*_{\mathbf{x}} (\mathbf{x} - \mathbf{x}') \rbrace
$$

Notes: "We generally adopt the form (3)–(4)" (p. 441), "with diagonal forms for $`\Omega_{\mathbf{t}}`$, $`\Omega_{\mathbf{x}}`$ and $`\Omega^*_{\mathbf{x}}`$" (p. 441), so with $`\Omega^*_{\mathbf{x}} = \mathrm{diag}(\omega_1, \ldots, \omega_q)`$ this is Eq. (3) with Eq. (4) (spec wording; the diagonal form is stated on p. 434 for Eq. (4)). The star on $`\Omega^*_{\mathbf{x}}`$ distinguishes it from the emulator's $`\Omega_{\mathbf{x}}`$ in Eq. (11); it is unrelated to the code design points $`\mathbf{x}^*_j`$. In the Tomsk example, with the code known, "the only correlation function to specify is $`c_2(\cdot, \cdot)`$. We first assume the simple product form (4) with two roughness parameters $`(\omega_1, \omega_2)`$, corresponding to the directions parallel and perpendicular to the plume axis" (p. 444).

### 6.4 Isotropic Gaussian correlation (p. 442) and the paper's Model M4 (p. 446)
- Page: 442, 446
- Verified: DM 19/12/26

$$
r(\mathbf{d}) = \exp(-\omega\thinspace\mathbf{d}^{\mathrm{T}}\mathbf{d}) \qquad \text{(p. 442)}
$$

$$
c(\mathbf{x}, \mathbf{x}') = \exp(-b\lvert\mathbf{x} - \mathbf{x}'\rvert^2) \qquad \text{(p. 446)}
$$

Notes: "we adopt the isotropic form $`r(\mathbf{d}) = \exp(-\omega\mathbf{d}^{\mathrm{T}}\mathbf{d})`$ wherever it seems acceptable." (p. 442). Model M4 (Section 6.3.3): "uses the isotropic Gaussian correlation function $`c(\mathbf{x}, \mathbf{x}') = \exp(-b\lvert\mathbf{x} - \mathbf{x}'\rvert^2)`$. This is equivalent to assuming that $`\omega_1 = \omega_2`$ in model M1." (p. 446). Whether a variance factor multiplies the p. 446 form: A2. The paper's Model M3 (Section 6.3.2) is the isotropic Matérn correlation (Section 6.5); the paper's M1 is the strategy-2 analysis with Eq. (4) (p. 446). These are not the project's M3 and M4.

### 6.5 Isotropic Matérn correlation (the paper's Model M3)
- Page: 446
- Verified: DM 19/12/26

Not printed. "We carried out an analysis which was identical with that described above but using the isotropic Matérn correlation function suggested by Handcock and Wallis (1994)." (p. 446). Reference: Handcock, M. S. and Wallis, J. R. (1994), J. Am. Statist. Ass., 89, 368–390 (p. 449). Open: M1.

## 7. Boundary and initial conditions
None in scope.

## 8. Parameters
None in scope. All quantities of the discrepancy model ($`\rho`$, $`\lambda`$, $`\beta_2`$, $`\sigma_2^2`$, roughness parameters) are unknown and estimated (Section 9.1). No estimated values are printed for the Tomsk example; p. 446 says only that the two roughness parameters estimated under M1 "differ by a factor of 20".

## 9. Numerical method used in the source

### 9.1 Treatment of rho
- Page: 435–436, 438–439
- Verified:  DM 19/12/26

- Definition: "$`\rho`$ is an unknown regression parameter" (p. 435).
- Constant, not a function of $`\mathbf{x}`$: Section 4, row 5 (p. 436).
- Classed with the hyperparameters: "We also denote $`(\rho, \lambda, \psi)`$ collectively by $`\phi`$." (p. 436)
- Role: "The computer code itself defines the regression function through the term $`\rho\thinspace\eta(\mathbf{x}_i, \theta)`$, with parameters $`\rho`$ and $`\theta`$. The other two terms can be viewed as together representing (non-independent) residuals." (p. 436)
- Estimated, then fixed: "We propose instead to derive plausible estimates of the components of $`\phi`$ and then to act as if these were fixed." (p. 438); "In the second stage we use $`\mathbf{z}`$ to estimate $`\rho`$, $`\lambda`$ and the hyperparameters $`\psi_2`$ of $`c_2(\cdot, \cdot)`$, having now fixed $`\psi_1`$." (p. 438); "(b) By fixing $`\rho`$ and the hyperparameters $`\psi_2`$ of $`c_2(\cdot, \cdot)`$ at estimated values, we do not account *fully* for model inadequacy." (p. 439)
- In the authors' reply, $`\rho`$ is one of the parameters of the systematic term $`g`$ in Eq. (13), with $`\theta`$ and $`\beta`$ (p. 460).
- The paper gives no case with $`\rho`$ fixed and no estimated value of $`\rho`$ (spec wording; U4).

### 9.2 Computer model evaluated, not emulated (Tomsk example)
- Page: 444
- Verified: DM 19/12/26

- "In this example we have treated the plume code as a known function, for given values of the parameters, since it is practical to run the code for any input configuration of interest. … Much of the theory of Section 4 simplifies as a result. For example, the only correlation function to specify is $`c_2(\cdot, \cdot)`$." (p. 444). The simplified form is not written out (U2).
- Observations and code output on a log scale: "$`\zeta(\mathbf{x})`$ represents the true log-deposition for variable inputs $`\mathbf{x}`$. … The $`z_i`$s are logarithms of observed depositions." (p. 444)
- Inputs transformed before the product correlation is applied: "two orthogonal linear functions of the northing and easting co-ordinates such that … $`\mathbf{x} = (x_1, x_2)`$ is distance $`x_1`$ downwind from the source and distance $`x_2`$ from the plume centre line" (p. 444).

## 10. Reported quantities and their definitions
None in scope.

## 11. Validation targets
None in scope. The Tomsk results (Table 1, p. 445; Fig. 2, p. 445) are not reproduced.

## 12. Ambiguities and errata
IDs by type. E, erratum: a printed item that cannot be right as printed. A, ambiguity: two places in the paper disagree, so more than one reading is possible. U, unstated: a detail the model needs is not stated. M, missing: a value, definition or reference is not given.

### 12.1 Errata (E)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|

### 12.2 Ambiguities (A)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| A1 | $`\lambda`$, p. 435 and Eq. (13), p. 460 | $`\lambda`$ is the variance of $`e_i`$ in the paper (p. 435, p. 436, p. 438), but in the authors' reply Eq. (13) "$`\lambda`$ includes $`\theta`$, $`\beta`$ and $`\rho`$". | (a) variance of $`e_i`$ throughout the paper, parameter vector of $`g`$ in Eq. (13) only; (b) none other | (a): the authors redefine $`\lambda`$ in place at Eq. (13), "so that $`\lambda`$ includes $`\theta`$, $`\beta`$ and $`\rho`$" (p. 460); everywhere else it is the variance of $`e_i`$ (pp. 435, 436, 438). Eq. (13) is evidence only and is not implemented; code name `lambda` means the variance of $`e_i`$. | DM 19/12/26|
| A2 | Paper's Model M4, p. 446; isotropic form, p. 442 | p. 446 prints $`c(\mathbf{x}, \mathbf{x}') = \exp(-b\lvert\mathbf{x} - \mathbf{x}'\rvert^2)`$, calls it a "correlation function" but writes it with $`c`$, the symbol for a covariance (Eq. 3), with no variance factor and parameter $`b`$; p. 442 gives the isotropic form as a correlation $`r(\mathbf{d}) = \exp(-\omega\mathbf{d}^{\mathrm{T}}\mathbf{d})`$. | (a) correlation function replacing Eq. (4) in $`c_2 = \sigma_2^2 r`$, with $`b \equiv \omega`$; (b) covariance with variance fixed at 1 | (a): "This is equivalent to assuming that $`\omega_1 = \omega_2`$ in model M1" (p. 446), and the paper's Model M1 is strategy 2 (p. 446), with $`c_2`$ in "the simple product form (4) with two roughness parameters $`(\omega_1, \omega_2)`$" (p. 444), so the factor $`\sigma_2^2`$ is kept and $`b \equiv \omega`$. The text also calls the p. 446 form a "correlation function". Used by the project only if an isotropic form is chosen (U5). | DM 19/12/26|
| A3 | $`e`$, Eqs. (2), (5), (13) | $`e_i`$ is the observation error (Eq. 5); $`e(\mathbf{x})`$ is the zero-mean GP part of a function (Eq. 2), and in Eq. (13) both appear: $`\epsilon(\mathbf{x}_i) = e(\mathbf{x}_i) + e_i`$. | (a) subscripted $`e_i`$ = observation error, $`e(\mathbf{x})`$ = zero-mean part of $`\delta`$; (b) none other | (a): "The way that we model the inadequacy function $`\delta(\cdot)`$ is as in equation (2), where there is a mean function with unknown hyperparameters $`\beta`$ and a zero-mean process" (p. 460); in $`\epsilon(\mathbf{x}_i) = e(\mathbf{x}_i) + e_i`$ the error "includes a 'nugget term' for the variance of $`e_i`$" (p. 460). | DM 19/12/26|

### 12.3 Unstated (U)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| U1 | Independence of $`e_i`$, p. 435 | The $`e_i`$ are stated to be independent of each other, but their independence of $`\delta`$ and $`\eta`$ is not stated in words. | (a) independent of $`\delta`$ and $`\eta`$: $`\mathrm{var}(\mathbf{d})`$ adds $`\lambda\mathbf{I}_n`$ to the $`\mathbf{z}`$ block with no cross terms (p. 438); (b) none other | (a): in $`\mathbf{V}_d(\theta)`$ (p. 438), $`\lambda`$ enters only as $`\lambda\mathbf{I}_n`$, added to the variances of $`\eta`$ and $`\delta`$ in the $`\mathbf{z}`$ block, $`\lambda\mathbf{I}_n + \rho^2\mathbf{V}_1\{D_2(\theta)\} + \mathbf{V}_2(D_2)`$, and not at all in the cross block $`\rho\thinspace\mathbf{C}_1\{D_1, D_2(\theta)\}`$. In Eq. (13) the variance of $`e_i`$ is a "'nugget term'" added to the correlated error (p. 460). | DM 19/12/26|
| U2 | Model with the code known, p. 444 | "Much of the theory of Section 4 simplifies as a result", but the resulting likelihood of $`\mathbf{z}`$ is not written out; fuller details are deferred to Kennedy and O'Hagan (2000b) (p. 437). The full-model mean and variance of $`\mathbf{z}`$ are in $`\mathbf{H}(\theta)`$ and $`\mathbf{V}_d(\theta)`$ (p. 438, not transcribed). | open; a reduction of p. 438 to known $`\eta`$ would be the project's derivation | Resolved from the paper, with no project derivation: Eq. (13) is the authors' own form of Eq. (5) written "for the moment we shall assume that the code $`\eta(\cdot, \cdot)`$ is known" (p. 460), $`z_i = \mathbf{h}(\mathbf{x}_i)^{\mathrm{T}}\beta + \rho\thinspace\eta(\mathbf{x}_i, \theta) + e(\mathbf{x}_i) + e_i`$ (Section 5.4). It agrees with the $`\mathbf{z}`$ rows of $`\mathbf{m}_d(\theta)`$ and $`\mathbf{V}_d(\theta)`$ (p. 438) with $`\rho\thinspace\mathbf{H}_1\{D_2(\theta)\}\beta_1`$ replaced by the known $`\rho\thinspace\boldsymbol{\eta}`$ and $`c_1 \equiv 0`$ (spec wording): $`E(\mathbf{z}) = \rho\thinspace\boldsymbol{\eta} + \mathbf{H}_2(D_2)\beta_2`$, $`\mathrm{var}(\mathbf{z}) = \lambda\mathbf{I}_n + \mathbf{V}_2(D_2)`$, with $`\boldsymbol{\eta} = (\eta(\mathbf{x}_1, \theta), \ldots, \eta(\mathbf{x}_n, \theta))^{\mathrm{T}}`$ (spec wording). Kennedy and O'Hagan (2000b) is not needed (M2). | DM 19/12/26|
| U3 | Members of $`\psi_2`$, p. 438 | $`\psi_2`$ is "the hyperparameters $`\psi_2`$ of $`c_2(\cdot, \cdot)`$", not listed. | (a) $`\sigma_2^2`$ and the diagonal of $`\Omega^*_{\mathbf{x}}`$ (Eq. 12); (b) the roughness parameters only, with $`\sigma_2^2`$ separate | (a): for the covariance functions "we shall suppose that they are expressed in terms of some further hyperparameters that we denote by $`\psi`$" (p. 436), and $`\sigma_2^2`$ and the diagonal of $`\Omega^*_{\mathbf{x}}`$ are the unknowns of $`c_2`$ in Eq. (12). No effect on the code: $`\rho`$, $`\lambda`$ and $`\psi_2`$ are estimated in the same stage (p. 438). | DM 19/12/26|
| U4 | Fixing $`\rho`$ | The paper treats $`\rho`$ as unknown and estimates it (Section 9.1); it gives no case with $`\rho`$ fixed, at 1 or otherwise, and does not discuss when that would be acceptable. | (a) estimate $`\rho`$ with $`\lambda`$ and $`\psi_2`$, as the paper does; (b) fix $`\rho = 1`$, a departure to log in `docs/deviations.md` | (a): $`\rho`$ is "an unknown regression parameter" (p. 435), estimated in the second stage with $`\lambda`$ and $`\psi_2`$ and then fixed (p. 438); with the default $`\mathbf{h}_2(\mathbf{x}) = (1)`$ (p. 441), $`\beta_2`$ is estimated with it. Project use: the fitted $`\rho`$ of each output is recorded with the fit. If $`\rho`$ is poorly determined by a criterion written before fitting, $`\rho = 1`$ is used instead, as a deviation logged in `docs/deviations.md` at that time (spec wording). | DM 19/12/26|
| U5 | Input scaling for isotropic forms, pp. 442, 444, 446 | The isotropic forms (Section 6.4) use one roughness for all inputs, which needs the inputs in a common unit or scaled; the paper's only isotropic case has two inputs that are both distances (p. 444), and it mentions "a transformation" for diagonal forms (p. 442) without a general rule. | open | Not applicable while the project uses the diagonal form of Eq. (12), one $`\omega_j`$ per input (Eq. 4), rather than an isotropic form. Standardising the inputs with training-set statistics (plan, Sec. 4) is a transformation in the sense of p. 442; with a diagonal $`\Omega^*_{\mathbf{x}}`$, rescaling input $`j`$ by $`s_j`$ only reparametrises $`\omega_j \to s_j^2\thinspace\omega_j`$ (spec wording), so the model is unchanged and no deviation is needed. | DM 19/12/26|

### 12.4 Missing (M)

| # | Item | Issue | Candidate readings | Resolution and evidence | Resolved by |
|---|---|---|---|---|---|
| M1 | Matérn correlation, paper's Model M3, p. 446 | Form, parameters and smoothness not printed; deferred to Handcock and Wallis (1994). | open in this paper | Not used: the project does not use the paper's Model M3. If model selection chooses a Matérn kernel, its form comes from its own source and spec (for example Handcock and Wallis 1994, or Rasmussen and Williams 2006, Ch. 4), not from this paper. | DM 19/12/26|
| M2 | Kennedy and O'Hagan (2000b), p. 437 | Supplementary technical report with "fuller mathematical details", including further Tomsk details and a second example (p. 446); not in `docs/papers/`. | open | Not needed: U2 is resolved from pp. 438 and 460, and no other item in scope depends on Kennedy and O'Hagan (2000b). | DM 19/12/26|
