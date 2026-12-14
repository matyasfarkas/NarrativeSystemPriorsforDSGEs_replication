# Credit: YADA (A. Warne, European Central Bank)

`predlik_condlik.m` and `predlik_wcc.m` translate to Dynare's state-space objects the predictive-likelihood routines
of YADA (Yet Another Dsge Application), version of October 6, 2020, written by Anders Warne
(Copyright 2006–2020 European Central Bank), released under the GNU General Public License, version 3:

| this package | YADA 2020-10-06 | YADA manual (Aug 26, 2020) |
|---|---|---|
| `predlik_condlik.m` (filter at origin, h-step density of a subset of observables) | `posterior/logMargCondLikeDSGE.m` | §12.6, eq. (12.63) |
| `predlik_wcc.m` `mc_logmean` (log of the posterior-average density) | `montecarlo/PredLikeMCI.m` | eq. (12.62) |
| `predlik_wcc.m` `mc_logmean` (numerical standard error) | `tools/NeweyWestCovMat.m` | eq. (8.2) |

Method: Warne, A., G. Coenen and K. Christoffel (2017), "Marginalized Predictive Likelihood Comparisons of Linear
Gaussian State-Space Models with Applications to DSGE, DSGE-VAR, and VAR Models", Journal of Applied Econometrics
32(1), 103–119; ECB Working Paper 1536 (2013).

Differences from YADA: parameter draws whose model has no unique stable solution are dropped and counted
(YADA substitutes the value at the posterior mode); the Laplace variant (manual eq. 12.68) is not translated.
As derived work of GPL-3 code, these two files are distributed under the GNU General Public License, version 3
(https://www.gnu.org/licenses/gpl-3.0.html). Checks against Dynare and against YADA's own code: `predlik_check.m`.
