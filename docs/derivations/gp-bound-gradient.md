# Sparse GP: the gradient of the collapsed bound

Status: draft, 2026-12-21, for the user to verify. Asked for by the user's choice of option (A) on 2026-12-21: titsias2009 prints no gradients of its bound (spec item M2, as resolved: gradient-based optimisation, gradients not prescribed), and forward-mode automatic differentiation took about 97 % of a fit's time at the launch's size. The code (`collapsed_bound_gradient`, `weighted_parameter_derivatives` in `src/gp/sparse.jl`; `gp_objective_gradient` in `src/gp/models.jl`) follows the equations below; test GS16 checks the result against ForwardDiff's derivative of the bound itself for all four models, with and without jitter, to a relative 1e-8. No numerical result is given here.

## 1. Items used

| Item | Use |
|---|---|
| [titsias2009, Eq. (9)]: $`F_V = \log \mathcal N(\mathbf y \mid \mathbf 0, \sigma^2 I + Q_{nn}) - \frac{1}{2\sigma^2}\mathrm{Tr}(K_{nn} - Q_{nn})`$, $`Q_{nn} = K_{nm}K_{mm}^{-1}K_{mn}`$ | The function differentiated |
| titsias2009 M1 (as resolved): $`\mathcal N`$ the multivariate normal density, natural log | Expanding the log density |
| [kennedy2001, Eq. (12)]; [perdikaris2017, Eqs. (2.12), (2.13)] | The kernels, whose parameter derivatives enter through $`\partial K/\partial q`$ |
| D025 | $`K_{mm}`$ carries $`\epsilon v I`$, $`v`$ the kernel variance |
| PSE GP plan Sec. 2 (titsias2009 U1, kennedy2001 U4) | The residual $`\mathbf r = \mathbf y - (\rho \mathbf f + \beta_2)`$ of M3, M4 |

Standard matrix calculus (not from a spec): for symmetric invertible $`C`$, $`\mathrm d(C^{-1}) = -C^{-1}\,\mathrm dC\,C^{-1}`$ and $`\mathrm d \log\det C = \mathrm{Tr}(C^{-1}\mathrm dC)`$.

## 2. The derivative

With $`C = \sigma^2 I + Q`$ ($`Q = Q_{nn}`$), $`\boldsymbol\alpha = C^{-1}\mathbf y`$ and $`P = K_{mm}^{-1}K_{mn}`$ ($`m \times n`$),

```math
F_V = -\tfrac12 \mathbf y^T C^{-1}\mathbf y - \tfrac12 \log\det C - \tfrac n2 \log 2\pi - \frac{1}{2\sigma^2}\left(\mathrm{Tr}K_{nn} - \mathrm{Tr}\,Q\right) \qquad (1)
```

```math
\mathrm dQ = \mathrm dK_{nm}\,P + P^T\,\mathrm dK_{mn} - P^T\,\mathrm dK_{mm}\,P \qquad (2)
```

from $`\mathrm d(K_{mm}^{-1}) = -K_{mm}^{-1}\,\mathrm dK_{mm}\,K_{mm}^{-1}`$. Differentiating (1) term by term:

```math
\mathrm d F_V = \tfrac12 \boldsymbol\alpha^T \mathrm dC\, \boldsymbol\alpha - \tfrac12 \mathrm{Tr}(C^{-1}\mathrm dC) - \frac{1}{2\sigma^2}\left(\mathrm{Tr}\,\mathrm dK_{nn} - \mathrm{Tr}\,\mathrm dQ\right) + \frac{\mathrm d\sigma^2}{2\sigma^4}\left(\mathrm{Tr}K_{nn} - \mathrm{Tr}\,Q\right) \qquad (3)
```

with $`\mathrm dC = \mathrm d\sigma^2\, I + \mathrm dQ`$. $`\mathrm{Tr}\,Q`$ does not depend on $`\sigma^2`$.

**A kernel parameter $`q`$** ($`\mathrm d\sigma^2 = 0`$). Inserting (2), using $`\mathrm dK_{nm} = \mathrm dK_{mn}^T`$ and cyclic traces:

```math
\tfrac12 \boldsymbol\alpha^T \mathrm dQ\, \boldsymbol\alpha = \boldsymbol\alpha^T \mathrm dK_{nm}(P\boldsymbol\alpha) - \tfrac12 (P\boldsymbol\alpha)^T \mathrm dK_{mm}(P\boldsymbol\alpha) \qquad (4)
```

```math
-\tfrac12 \mathrm{Tr}(C^{-1}\mathrm dQ) = -\mathrm{Tr}\!\left(\mathrm dK_{mn}\,C^{-1}P^T\right) + \tfrac12 \mathrm{Tr}\!\left(P C^{-1} P^T \mathrm dK_{mm}\right) \qquad (5)
```

```math
\mathrm{Tr}\,\mathrm dQ = 2\,\mathrm{Tr}(\mathrm dK_{mn} P^T) - \mathrm{Tr}(P P^T \mathrm dK_{mm}), \qquad \mathrm{Tr}\,\mathrm dK_{nn} = n\,\frac{\partial v}{\partial q} \qquad (6)
```

($`k(\mathbf x,\mathbf x) = v`$ for both kernels). Every term is a contraction $`\sum_{ij}(\mathrm dK)_{ij}W_{ij}`$, so

```math
\frac{\partial F_V}{\partial q} = \sum_{ij} \left(\frac{\partial K_{mn}}{\partial q}\right)_{ij} (W_{mn})_{ij} + \sum_{ij}\left(\frac{\partial K_{mm}}{\partial q}\right)_{ij} (W_{mm})_{ij} - \frac{n}{2\sigma^2}\frac{\partial v}{\partial q} \qquad (7)
```

```math
W_{mn} = (P\boldsymbol\alpha)\boldsymbol\alpha^T - (C^{-1}P^T)^T + \frac{P}{\sigma^2}, \qquad W_{mm} = \tfrac12\left(P C^{-1} P^T - (P\boldsymbol\alpha)(P\boldsymbol\alpha)^T - \frac{P P^T}{\sigma^2}\right) \qquad (8)
```

With the jitter of D025, $`\partial K_{mm}/\partial q`$ includes $`\epsilon\,(\partial v/\partial q)\,I`$, which adds $`\epsilon\,(\partial v/\partial q)\,\mathrm{Tr}\,W_{mm}`$ to (7).

**The noise variance**, through $`\log\sigma^2`$ ($`\mathrm dQ = 0`$):

```math
\frac{\partial F_V}{\partial \log\sigma^2} = \sigma^2\left(\tfrac12 \boldsymbol\alpha^T\boldsymbol\alpha - \tfrac12 \mathrm{Tr}\,C^{-1} + \frac{\mathrm{Tr}K_{nn} - \mathrm{Tr}\,Q}{2\sigma^4}\right) \qquad (9)
```

**rho and beta_2** (M3, M4): only the first term of (1) depends on the target, $`\partial F_V/\partial\mathbf r = -C^{-1}\mathbf r = -\boldsymbol\alpha`$ with $`\boldsymbol\alpha = C^{-1}\mathbf r`$, so

```math
\frac{\partial F_V}{\partial \rho} = \boldsymbol\alpha^T \mathbf f, \qquad \frac{\partial F_V}{\partial \beta_2} = \sum_i \alpha_i \qquad (10)
```

## 3. The kernel derivatives

On the unconstrained parameters (logarithms of the positive ones). Kennedy and O'Hagan, Eq. (12): $`\partial K/\partial \log\sigma_2^2 = K`$, $`\partial K_{ij}/\partial\log\omega_l = -\omega_l (x_{il}-x'_{jl})^2 K_{ij}`$, $`\partial v/\partial\log\sigma_2^2 = \sigma_2^2`$. Perdikaris et al., Eqs. (2.12), (2.13), with $`T_1`$ the product term and $`T_2`$ the delta term: $`\partial K/\partial\log\sigma^2_{prod} = T_1`$, $`\partial K/\partial\log w = -\tfrac12 w\,\Delta^2\,T_1`$ for each weight of $`T_1`$ (on $`x_l`$ and on $`f`$), $`\partial K/\partial\log\sigma^2_\delta = T_2`$, $`\partial K/\partial\log w_{\delta,l} = -\tfrac12 w_{\delta,l}(\Delta x_l)^2 T_2`$; $`\partial v/\partial\log\sigma^2_{prod} = \sigma^2_{prod}`$, $`\partial v/\partial\log\sigma^2_\delta = \sigma^2_\delta`$, 0 for the weights.

## 4. Evaluation

The code evaluates $`\boldsymbol\alpha`$, $`C^{-1}P^T`$ and $`\mathrm{Tr}\,C^{-1}`$ by the Woodbury identity with the factors of `sparse_factors` ($`L L^T = K_{mm}`$, $`V = L^{-1}K_{mn}/\sigma`$, $`L_B L_B^T = I + VV^T`$): $`C^{-1} = \sigma^{-2}(I - V^T (I+VV^T)^{-1} V)`$, $`P = L^{-T}V\sigma`$, $`\mathrm{Tr}\,C^{-1} = (n - \lVert L_B^{-1}V\rVert_F^2)/\sigma^2`$, all in $`O(nm^2)`$, and forms the contractions of (7) in one pass over the matrix entries without forming $`\partial K/\partial q`$.

## 5. Open questions

None.
