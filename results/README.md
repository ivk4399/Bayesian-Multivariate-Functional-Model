# Reproducibility and Numerical Variability

The proposed Bayesian multivariate functional model is estimated using mean-field automatic differentiation variational inference (ADVI), implemented through the rstan::vb() function.

Although a fixed random seed (seed = 125) is specified to support reproducibility, some numerical differences may arise when analyses are repeated across different computational environments. These differences may result from stochastic gradient optimization, floating-point calculations, software and compiler versions, and Monte Carlo variability associated with posterior draws from the fitted variational approximation.

Results are provided for a fit with D=8 latent dimentions.
