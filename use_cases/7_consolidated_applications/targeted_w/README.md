# Targeted normalizing weight W(theta): VIX and r* (Dynare columns)

Written 2026-11-22. The Julia columns (S/D, AI-G, ELB, E+I, AI-V) are checked in `../../6_extended_elb/targeted_w_*.jl`.
The results of all columns are in `targeted_w_verification.md`.

The smoothed shocks and states of a linear Gaussian model are linear in the data, and the data are linear in the
shocks. So the smoothed quantity a kernel is evaluated at is normal under the prior, with a covariance that one pass
of the Kalman smoother over the unit-shock responses delivers. W(theta) is then an expectation over that normal law,
which needs neither simulated data sets nor repeated smoother runs.

| File | What it does |
|---|---|
| `DsgeSmoother_ss.m` | Copy of Dynare 6.3 `DsgeSmoother.m` (GPL-3, Dynare Team) up to the smoother call; returns the state space Dynare smooths with (restricted transition, Z, Q, H, Pstar, first prediction, demeaned data, missing pattern). |
| `vec_smoother_h1.m` | Dynare's `missing_DiffuseKalmanSmootherH1_Z` (non-diffuse case, lik_init 1 or 2) for many data sets at once; the gains depend only on the missing pattern. |
| `targeted_w_vix.m` | VIX kernel. Mode `check` (30 draws): smoother vs DsgeSmoother, production W rebuilt from the production random numbers, plain MC and importance sampling from the exact law. Mode `robust` (3 draws): five proposals, 10 batches of 1e5. Mode `all`: targeted W at the 3,000 importance-sampling draws. |
| `targeted_w_vix_summary.m` | VIX posterior and log MDD with the targeted W. |
| `vix_w_analytic_check.m` | A case with a closed form (identity covariance, constant kernel variance: von Mises-Fisher constant) to test plain MC and importance sampling. |
| `targeted_w_rstar.m` | r* kernel: closed-form W at 200 posterior draws; brute-force checks (2,000 simulated data sets through simult_ + DsgeSmoother; closed form vs MC on subsets of quarters). `targeted_w_rstar(1, '_check')` adds the same-shocks check. |
| `logs/` | Run logs. `vix_all.log` is the session that wrote `targeted_w_vix_check.csv`, `_robust.csv` and `_all.csv` (`targeted_w_vix('check', 30); targeted_w_vix('robust'); targeted_w_vix('all')`). `vix_check_first_proposals.log` is an earlier check run (first proposal settings): its importance-sampling columns (IS, IS2, with ME) differ from the CSV, the other columns are the same; superseded. `vix_robust.log` is an earlier robust run with the same output; `vix_smoke.log` is a 3-draw test. `rstar_full.log` and `rstar_check.log` back the two r* CSVs; `vix_analytic.log` backs `vix_w_analytic_check.m`. |

Needs the harvested draw files (`fit_eval/s66final/draws_vix66_is.csv`, `.../stageC/draws_rstar66_10k.csv`), which are
not shipped. Run from MATLAB with Dynare 6.3 on the path.
