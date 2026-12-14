# ELBNSPHMC

Self-contained Julia implementation of the effective-lower-bound (ELB) narrative system prior HMC replication for the NSP paper.

The narrative belief is that while the federal funds rate sat at its lower bound, the monetary-policy shock could not be a further easing. This is imposed as a soft, differentiable one-sided restriction `em >= 0` at the ELB quarters (2009Q1–2015Q4 and 2020Q2–2022Q1) on the SW07 monetary-policy shocks smoothed over the 1954Q3–2025Q4 sample:

```text
penalty_t(theta) = log Phi( em_smoothed_t(theta) / elb_scale )
```

This is the continuous HMC analogue of a sign-restriction rejection prior. The smoothed shocks come from a ForwardDiff-differentiable Kalman smoother, so the penalty enters the log posterior directly and the whole target is sampled with Turing/NUTS.

Kernel variants (`config.kernel`) also include `:zero_centered` (a tight two-sided penalty toward zero) and, for the forward-guidance extension, `:fg_zero_outside` / `:fg_expansionary_at_active`. Two related applications reuse the same machinery: the **shadow-rate** application softens the `robs` observable with a measurement-error variance (`me_sd`, `me_indices`) so the Wu-Xia shadow rate spliced in at the ELB is trusted only loosely, and the **r\*** application imports an external natural-rate series. Missing-data (NaN) periods are handled by `smoother_missing.jl`.

Run an estimation driver from this package directory:

```bash
julia --project=. scripts/run_full.jl     # full run, writes to output_verbose/
julia --project=. scripts/run_smoke.jl    # 1-step sampler smoke test
```

Each driver constructs an `ELBConfig`, calls the HMC driver in `src/hmc.jl`, and writes chains, posterior summaries, the smoothed `em` and its penalty at each ELB quarter, and a `.mat` export. Outputs go to per-run `output_*` directories inside this package (e.g. `output_baseline_extended_full`, `output_shadow_full`, `output_rstar_full`).
