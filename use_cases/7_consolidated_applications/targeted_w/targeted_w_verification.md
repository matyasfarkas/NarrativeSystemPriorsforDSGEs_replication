# Targeted sampling for the normalizing weight W: verification across the NSP applications

2026-11-22. Every number below is read from a CSV or log in the package: the files listed under "Files", plus `use_cases/7_consolidated_applications/fit_eval/s66final/vix66_is.log` and `mdd_dynare_hf_m.csv`, and `use_cases/6_extended_elb/table2_mdd_assembled.csv` and `history_check.csv`. Nothing in the paper was changed.

## The idea

A shock-dependent kernel K is scored at something the model produces from the shocks: a share of contributions
(S/D, AI-G), the signs of shocks (ELB, AI-V), or a smoothed path (VIX, r\*). In a linear Gaussian model that object
depends on the 7 x 240 shock history only through a few linear combinations, and those combinations are normal under
the prior with a covariance that the solution (and, for smoothed objects, one pass of the Kalman smoother) delivers.
"Targeted sampling" draws only those combinations, from their exact law, instead of simulating whole shock histories
and data sets. The whole history is still integrated out: it enters through the covariance.

## Summary

| Column | Kernel scored at | W in Table 2 | Targeted W | Verified against | Verdict |
|---|---|---|---|---|---|
| IRF | parameters only | none needed | none needed | code | nothing to sample |
| HF | instrument enters as an observable with measurement error | none needed | none needed | code | nothing to sample |
| VIX | standardized smoothed policy shocks, 1988-2023 (141 quarters) | plain MC, 1,000 simulated data sets | importance sampling from the exact law of the smoothed shocks | exact replica of the production W; closed-form special case; five proposals | **production W too small by 26.3 log points at every draw; posterior unaffected; log MDD -1535.9 becomes -1562.2** |
| r\* | smoothed r\* path, 1966-2025 (238 quarters) | not applied | closed form | same shocks through simult_ + DsgeSmoother (1.2e-14); 2,000 simulated data sets; MC on subsets | exact; W varies with theta (sd 1.1), so normalizing would move the posterior |
| ELB, E+I | smoothed policy shocks, 2009-15 (28 quarters) | 2^-28 | orthant probability of the exact law (GHK) | GHK on the identity; linearity of the map | 2^-28 is 0.28 (ELB) and 0.19 (E+I) log points too large; nearly constant in theta, so the posterior moves by at most 0.06 sd and the log MDD by +0.28 and +0.19 |
| S/D | share of contributions, 2021-23 | MC over 1,000 fixed full paths | exact two-block reduction, pair average | brute force at 200 theta; reweighting of the production chains; short chains | reliable wherever the posterior has mass; fails only where W is negligible |
| AI-V | signs of the shock path | 2^-2 (exact) | exact | code; plug-in variant by GHK | exact |
| AI-G | share of contributions, 2007-09 | MC over 1,000 fixed full paths | exact two-block reduction, pair average | as S/D | reliable at all 200 theta |

## Case by case

### IRF

The kernel compares the model's impulse responses with the VAR responses
(`Smets_Wouters_2007_45_irf_s66t_prior_restrictions.m`). It depends on theta only, so there is no shock integral and
no W at each theta; the log MDD divides by the kernel's average under the prior once (log Z). Nothing to verify.

### HF

There is no system-prior file for `Smets_Wouters_2007_45_me_ext66t_f66.mod`. The high-frequency surprise is an
observable equal to the policy shock plus measurement error, and the Kalman filter integrates it exactly
(Proposition me_equiv). Nothing to sample.

### VIX

Kernel (`Smets_Wouters_2007_45_vix_ext66_prior_restrictions.m`): a normal density of the standardized smoothed policy
shocks around the standardized surprise, with variance proportional to the VIX, over the 141 valid quarters of
1988-2023. Production W: average of the kernel over 1,000 data sets simulated from the model (100-quarter burn-in,
the data's missing pattern), each smoothed by `DsgeSmoother` (64,650 seconds for the 3,000 draws in `vix66_is.log`, 21.6 per theta).

1. **Exact replica.** `vec_smoother_h1.m` runs Dynare's smoother (`missing_DiffuseKalmanSmootherH1_Z`, lik_init = 2)
   on many data sets at once, with the state space taken from a copy of `DsgeSmoother.m`. On the actual data it
   matches DsgeSmoother to 1.6e-15; on a simulated data set (simult_ + DsgeSmoother, as the kernel's `sim_func`) to
   1.4e-15. Fed the production random numbers (mrg32k3a, seed 12345, substreams 1-1,000), it reproduces the
   production log W at all 30 checked draws to 9e-14, in 0.8 seconds instead of 21.6 (`targeted_w_vix_check.csv`).
2. **The smoothed shocks are normal under the prior.** Their covariance C(theta) comes from one smoother pass over the
   2,380 unit-shock responses. Drawing from N(0, C) gives the same distribution of the log kernel as the production
   simulations: mean -272.97 against -273.18, sd 12.18 against 12.53 (1,000 production simulations).
3. **Plain Monte Carlo cannot estimate this W.** The log kernel has a standard deviation of about 12 across draws, so
   the average is dominated by draws far in the tail that 1,000 (or 1,000,000) draws rarely contain. In a special
   case with a closed form (identity covariance, constant variance: the von Mises-Fisher constant,
   `vix_w_analytic_check.m`), the exact log W is -216.65; plain MC gives -238 to -242 with 1,000 draws, -228 to -232
   with 100,000 and -218 to -229 with 1,000,000. Importance sampling from a tilted normal (the prior law combined with
   the kernel read as a normal in x, with a 5 percent prior component) gives -216.656 (se 0.03) with 100,000 draws when the proposal covariance is inflated by 1.5. The factor 1.2 used at the
   VIX draws was not run in this check; at the VIX draws the two agree (item 4).
4. **At the VIX draws.** Targeted importance sampling gives log W = -215.65 (sd across the 30 draws 0.010, standard
   error at most 0.03, effective sample at least 1,102 of 100,000); a second proposal with independent draws gives
   -215.69. Five proposals with 10 batches of 100,000 draws at three draws agree at -215.61 to -215.64 when the
   effective sample per batch is in the hundreds or more; the two proposals whose effective sample falls to 42 and 7
   drift down to -216.1 and -219.3, the same failure as plain MC (`targeted_w_vix_robust.csv`). Adding the
   instrument's measurement error to the simulated data, which the production simulations omit, changes log W by at
   most 0.003. The production value is -241.97.
5. **Consequences** (all 3,000 draws, `targeted_w_vix_summary.csv`). The targeted log W exceeds the production value
   by 26.32 on average, with sd 0.027 across draws (range 26.23 to 26.41; importance-sampling standard error at most
   0.037, effective sample at least 724). Because the gap is nearly constant in theta, the VIX posterior does not
   move: the effective sample of the 3,000 VIX weights goes from 45.3 to 46.2 and no posterior mean changes by more
   than 0.021 posterior sd. The log MDD does move: VIX = HF + log mean(S / W) becomes -1544.73 - 17.52 = -1562.2,
   against -1535.9 in Table 2. VIX then fits 17.5 log points worse than HF instead of 8.8 better.

### r\*

Kernel (`sw07_tvprstar_prior_restrictions.m`): unnormalized normal penalty of the smoothed r\* wedge around the
external path, 238 quarters, quarterly standard deviations 0.059 to 0.139. Table 2 applies no W ("not applied" in
Table 1). The smoothed path is N(0, C) under the prior, so W = E[K] = |I + S^-1 C|^-1/2 exp(-m'(S + C)^-1 m / 2).

- My smoother reproduces DsgeSmoother's smoothed r\* to 5.1e-14 or better, and the kernel value equals the production file's to
  1.1e-13 at all 200 draws (`targeted_w_rstar.csv`).
- Closed form against MC from N(0, C) on 1, 2 and 4 quarters: differences -0.0005, -0.0022 and 0.0002.
- Same shocks through the linear map and through simult_ + DsgeSmoother: the smoothed paths agree to 1.2e-14
  (`targeted_w_rstar_check.csv`), so the map is exact. C against 2,000 data sets simulated and smoothed by Dynare:
  relative Frobenius error 0.091 and 0.096 at two draws, largest z-score of the 238 variances 3.74 and 3.76; since the map is exact,
  these differences are sampling error of the 2,000 simulations.
- Burn-in (as the VIX simulations) against the stationary distribution: log W differs by 0.03 on average.
- Over 200 posterior draws log W has mean -91.0 and sd 1.13 (range -96.3 to -89.7), so W is far from constant in
  theta. Reweighting the r\* posterior by 1/W would leave an effective sample of 4.5 percent and move the posterior
  mean of the r\* innovation sd by -1.6 posterior sd (theta_p by +0.5); the log MDD would gain log E[1/W] = 92.2
  (`targeted_w_rstar_summary.csv`). Whether to normalize r\* is a modelling choice for the authors; the targeted W
  makes it a calculation of about two seconds per draw (median 1.8).

### ELB and E+I

Kernel (`src/elb_prior.jl`, `:onesided`): sum of log Phi(em_hat_t / 0.05) over 2009Q1-2015Q4 at the smoothed policy
shocks of the data. Table 2 divides by 2^-28, which is exact only for a kernel scored at the shocks themselves. For
the smoothed shocks, em_hat on the 28 quarters is N(0, C_hat) under the prior (one smoother pass per unit input, x_1 ~
N(0, P0)); since Phi(x / s) = P(x + s u > 0), W = P(N(0, C_hat + s^2 I) > 0), an orthant probability that GHK
computes with 100,000 draws (`targeted_w_elb.jl`).

- GHK on N(0, I_28) returns -19.40812, the exact log 2^-28. The unit-input map reproduces the smoother on a
  simulated data set to 2.3e-13. The GHK effective sample is at least 99,112 of 100,000 at every draw.
- The smoothed shock is almost the true shock under the prior (diagonal of C_hat about 0.999); the small
  correlations across quarters lower the orthant probability.
- log W over 100 ELB posterior draws: mean -19.689, sd 0.088 (range -19.98 to -19.54); over 100 E+I draws: -19.601,
  sd 0.068; over 40 Updated draws: -19.538. So 2^-28 overstates W by 0.28 and 0.19 log points on average.
- Dividing by the exact W instead: effective sample 99.2 and 99.5 percent, largest change of a posterior mean 0.06
  and 0.04 posterior sd, log MDD +0.28 (ELB) and +0.19 (E+I) (`targeted_w_elb_summary.csv`). This agrees with the
  history check of 2026-11-20 (-19.46 to -19.74 at four draws, from 4,000 simulated data sets).

### S/D

Kernel N(share; 0.5, 0.02^2) on the supply share of the change in four-quarter inflation, 2021Q1-2023Q4. The share
depends on the shock history only through 12 + 12 linear combinations, and the supply and demand blocks are
independent under the prior, so W = E[K(G1 / (G1 + G2))] over two independent normal blocks; the pair average over
N x N combinations of fixed draws is unbiased (`src/w_reduced.jl`).

- **Exactness.** The share from the block maps equals the forward simulation to 1.2e-14 at every theta.
- **Brute force at 200 theta** (`targeted_w_sweep_sd.csv`): 100 draws of the S/D posterior, 40 Updated draws, 40
  prior draws and 20 overdispersed Updated draws. Reference: the pair average with 20,000 new draws per block, against
  the mean kernel over 20,000 new full paths propagated through the model. Their z-scores have mean 0.08 and sd 1.02
  in the posterior (largest 2.4), and sd 0.95 and 0.82 for the Updated and overdispersed draws.
- **Accuracy of the fixed-draw estimator** in the posterior: error sd across theta 0.008 with N = 1,000 and 0.007 with
  N = 4,000 (largest 0.03 and 0.04), with the fixed draws of this check (seed 20261117); with the draws the short chains
  and the reweighting use (seeds 1 and 2) the N = 1,000 error sd at the same 100 theta is 0.009. The production estimator (1,000 fixed full paths) differs from the reduced one by
  sd 0.096 across the 16,000 production draws, so the reduction removes most of the theta-dependent simulation error.
- **Where it fails.** At one of the 40 prior draws log W is about -250: the prior puts the supply share far from 0.5,
  the kernel average is decided by extremely rare draws, and both the reduced and the full-path estimates break down
  (z = 19). The other 39 prior draws, down to log W = -4.8, pass. No posterior draw comes near this region.
- **Conditioning.** Condition numbers of the block covariances reach 4.7e5 at overdispersed draws (2.4e5 in the
  posterior); computing W with jitter 1e-10, or with no jitter, instead of 1e-12 leaves it unchanged to the five decimals stored.
- **Level of the production W.** The production estimator sits 0.011 below the reduced reference on average in the
  posterior (AI-G: 0.039); around that mean it varies across the 100 posterior theta with sd 0.098 (AI-G: 0.007), the part the reweighting
  below measures. The mean offset cancels in the posterior; it enters the log MDD of S/D and, through log E[S/W], of AI-G, by less than 0.05.
- **Effect on the posterior.** Reweighting the 16,000 production draws to the reduced W leaves an effective sample of
  99.1 percent; no posterior mean moves by more than 0.014 posterior sd and the share's 90 percent interval is
  0.451-0.584 either way (`targeted_w_reweight_sd_summary.csv`).
- **Short chains with the reduced W** (`SD_WMODE=reduced`, N = 1,000; four chains of 2,000 adaptive + 10,000 kept
  iterations from the production starting points; `targeted_w_chains_compare.csv`): acceptance 0.239 to 0.285, no
  failed evaluation. The in-chain check of the chain's W against 1,000 new full paths every 100 iterations (480
  checks) has mean 0.000 and sd 0.10, the noise of the check itself. Posterior share 0.513 against 0.515 in the
  production chains; largest difference of a parameter mean 0.19 posterior sd (largest split R-hat of the short chains
  1.07). In units of the Monte Carlo error from the four chain means, 1 of 37 parameters exceeds |z| = 2; with three to six
  degrees of freedom (the z adds the spread of two sets of four chain means), 9 to 14 percent are expected to.

### AI-V

The paper's kernel is scored at the shock path itself: every factor Phi(eps_t / 0.05) has mean 1/2 under the prior
and the two quarters are independent, so W = 1/4 exactly at every theta; nothing is simulated. If the kernel were
scored at the smoothed shocks instead, the exact log W by GHK would be -1.387 against log(1/4) = -1.386 (largest
deviation 0.0014 over 240 draws).

### AI-G

Kernel N(share; 0.625, 0.15^2) on the share of the risk-premium and investment-specific shocks in the change in
four-quarter output growth, 2007Q4-2009Q2 (7 + 7 combinations).

- Brute force at 200 theta: z-scores with sd 1.04 (posterior), 0.87 (Updated), 1.12 (prior), 0.97 (overdispersed);
  largest 2.6; no failures, including all prior draws (`targeted_w_sweep_aig.csv`).
- Error sd across posterior draws 0.004 (N = 1,000) and 0.004 (N = 4,000); 0.005 with the draws of the short chains and
  the reweighting.
- Reweighting the 16,000 production draws: effective sample 100 percent, largest mean change 0.002 posterior sd.
- Short chains (`AI_WMODE=reduced`, N = 1,000, same design): acceptance 0.21 to 0.28, in-chain check mean -0.005 and
  sd 0.02 (480 checks), share 0.759 against 0.759, largest parameter difference 0.21 posterior sd; 6 of 37 parameters
  exceed |z| = 2 (9 to 14 percent expected).

## Speed

Seconds per evaluation at a posterior draw (`targeted_w_timing.csv`):

| | S/D | AI-G |
|---|---|---|
| log posterior with S (50 smoother draws) | 0.043 | 0.043 |
| W, 1,000 fixed full paths (production) | 0.148 | 0.148 |
| W, reduced, N = 1,000 | 0.0065 | 0.0068 |
| W, reduced, N = 4,000 | 0.100 | 0.099 |
| one chain iteration, production -> reduced N = 1,000 | 0.192 -> 0.050 | 0.191 -> 0.050 |

N = 4,000 buys no accuracy in the posterior (error sd 0.007 against 0.008 for S/D), so N = 1,000 is the setting to use.
VIX: the production W takes 21.6 seconds per draw; its exact replica 0.8 seconds; the targeted importance sampler
with 100,000 draws 1.4 seconds. r*: the closed form takes a median of 1.8 seconds per draw (`sec` in `targeted_w_rstar.csv`). ELB: the exact plug-in
W took a median of 17 seconds per draw for the ELB draws and 1.4 and 1.2 seconds for the E+I and Updated draws (`sec` in
`targeted_w_elb.csv`; 1,700 smoother passes per draw, not vectorized).

## Recommendations for the authors

1. VIX: replace the plain Monte Carlo W by the targeted importance sampler. Table 2's VIX log MDD becomes about -1562.2
   (from -1535.9). What was measured for the posterior: the correction changes the relative weights of the 3,000 draws
   by at most 10 percent (the gap varies from 26.23 to 26.41), the effective sample goes from 45.3 to 46.2, and no
   posterior mean moves by more than 0.021 sd. The forecast rows and the sacrifice ratio were not recomputed; they
   reweight the same draws, so they should move by no more than these numbers suggest.
2. S/D and AI-G: the reduced estimator can replace the 1,000 fixed full paths; it is more accurate across theta and
   faster. Switching the production chains needs the authors' sign-off; the posterior would not change.
3. ELB, E+I: keep 2^-28 for the posterior (the exact W moves it by at most 0.06 sd); if the log MDD row is meant to be
   exact, add +0.28 (ELB) and +0.19 (E+I), or state that 2^-28 is the true-shock value.
4. r\*: decide whether to normalize; if so, the closed form is exact.
5. Any chain using a targeted W should log the effective sample of the kernel average, which flags the region where
   W is negligible (the one S/D prior draw).

## Files

Julia (`use_cases/6_extended_elb/`): `targeted_w_sweep.jl`, `targeted_w_sweep_summary.jl`, `targeted_w_reweight.jl`,
`targeted_w_chains_compare.jl`, `targeted_w_timing.jl`, `targeted_w_elb.jl`, `targeted_w_elb_summary.jl`, with their
CSVs and `logs_targeted_w/`; reduced mode in `run_sd_rwmh_pt.jl` (`SD_WMODE=reduced`) and `run_ai_rwmh_pt.jl`
(`AI_WMODE=reduced`, `AI_TAG`); `logW_pairs_stream` in `src/w_reduced.jl`.
MATLAB (`use_cases/7_consolidated_applications/targeted_w/`): see `README.md` there.
