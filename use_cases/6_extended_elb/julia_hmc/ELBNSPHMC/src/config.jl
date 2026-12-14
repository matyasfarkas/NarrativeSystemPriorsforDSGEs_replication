# All settings for one ELB estimation. Defaults reproduce the baseline: the
# 1954Q3- sample, the :onesided kernel (em >= 0 at the 36 ELB quarters), no
# shadow-rate softening, no IRF prior, and no forward-guidance extension. The FG,
# shadow-rate (me_*), and IRF (irf_*) blocks are opt-in and off by default.
Base.@kwdef struct ELBConfig
    # Sample window. The extended FRED dataset spans 1947Q3..2025Q4 (314 obs),
    # but FEDFUNDS only starts 1954Q3, so robs is NaN for indices 1..28. The
    # loader drops those 28 rows, so the effective sample is 1954Q3..2025Q4
    # (286 obs). Date arithmetic and elb_indices are anchored at 1954Q3.
    first_year::Int = 1954
    first_quarter::Int = 3

    # Standard 7-observable SW07 (no emobs in this run)
    observables::Vector{Symbol} = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
    presample_periods::Int = 6
    initial_covariance::Symbol = :diagonal

    # ELB constraint: em ≥ 0 at these period indices (1-indexed from 1954Q3).
    # 2009Q1..2015Q4 = indices 219:246 (28 quarters)
    # 2020Q2..2022Q1 = indices 264:271 (8 quarters)
    elb_indices::Vector{Int} = vcat(collect(219:246), collect(264:271))

    # Soft-penalty smoothness scale: penalty_t = log Φ(em_t / elb_scale).
    # 0.05 ≈ 0.2 σ_em → sharp, close to the hard indicator that csminwel could
    # not handle but which HMC can. As elb_scale → 0 the penalty approaches a
    # hard indicator; as elb_scale → ∞ it vanishes.
    elb_scale::Float64 = 0.05

    # Kernel variant:
    #   :onesided     => log Φ(em_t / elb_scale), the original sign-restriction
    #                    em ≥ 0 at ELB quarters.
    #   :zero_centered => -0.5 (em_t / elb_scale_zero)^2, a tight two-sided
    #                    penalty driving em toward zero at ELB quarters.
    #   :fg_zero_outside => -0.5 (em_l_k_t / fg_outside_scale)^2 summed over
    #                    k = 1..6 and t ∉ fg_active_indices. Drops the
    #                    contemporaneous em constraint entirely; restricts the
    #                    anticipated MP queue to be ≈ 0 outside FG-active
    #                    quarters. (V1.)
    #   :fg_expansionary_at_active => V1 + log Φ(-em_l_k_t / fg_inside_scale)
    #                    summed over k = 1..6 and t ∈ fg_active_indices. Adds
    #                    an expansionary sign restriction (em_l_k ≤ 0) inside
    #                    FG-active quarters. (V2.)
    kernel::Symbol = :onesided

    # Standard deviation of the zero-centered Gaussian penalty. Tight by
    # default (0.05 standardized ≈ 0.2 σ_em).
    elb_scale_zero::Float64 = 0.05

    # FG-active indices: quarters when forward guidance was in effect, used by
    # the :fg_zero_outside and :fg_expansionary_at_active kernels.
    # Default (loose) = the 36 ELB quarters: 2009Q1..2015Q4 + 2020Q2..2022Q1.
    # Tight alternative (FOMC explicit-FG window) =
    #   vcat(229:242, 265:270) = 2011Q3..2014Q4 + 2020Q3..2021Q4 (20 quarters).
    fg_active_indices::Vector{Int} = vcat(collect(219:246), collect(264:271))

    # Tightness of the "em_l_k ≈ 0 outside FG-active" Gaussian penalty.
    fg_outside_scale::Float64 = 0.05

    # Tightness of the "em_l_k ≤ 0 inside FG-active" one-sided penalty (V2).
    fg_inside_scale::Float64 = 0.05

    # Soft observable ("system prior on a measurement"). By default the smoother
    # treats every observable as noiseless (innovation covariance = C P C'). To
    # trust an observable only loosely -- e.g. the Wu-Xia shadow rate spliced
    # into robs at the ELB, which is a proxy, not the policy rate -- we add a
    # measurement-error variance me_sd^2 to the me_obs row of the innovation
    # covariance at the periods in me_indices. me_sd = 0 (default) reproduces the
    # noiseless smoother exactly; me_sd -> infinity approaches treating me_obs as
    # missing at those periods (the shadow rate is fully distrusted). This is the
    # measurement-equation form of a Gaussian belief with variance = distrust.
    me_obs::Symbol = :robs
    me_indices::Vector{Int} = Int[]
    me_sd::Float64 = 0.0

    seed::Int = 20260529

    # HMC tuning
    target_accept::Float64 = 0.8
    smoke_samples::Int = 1
    smoke_adapts::Int = 1
    smoke_chains::Int = 1
    full_samples::Int = 1000
    full_adapts::Int = 1000
    chains::Int = 2

    # FG (forward-guidance) extension. When use_fg = true the SW07 model is
    # replaced with Smets_Wouters_2007_linear_fg (six anticipated MP shocks +
    # six OIS-style forward-rate observables) and the dataset switches to
    # usmodel_data_extended_with_fg.mat (NaN at the OIS columns before 2008Q4).
    use_fg::Bool = false

    # COVID-missing extension. When true, the non-FG ELB path routes through the
    # missing-data Kalman smoother (differentiable_kalman_smoother_missing) so the
    # standard 7-observable SW07 data may carry NaN at 2020Q1-Q3 (the COVID
    # outlier quarters), matching the COVID-missing treatment of the Dynare
    # shadow/r*/HF specs. The run script supplies data with those NaN in place.
    # Default false => regular smoother, byte-identical to the baseline path.
    covid_missing::Bool = false

    # Optional system prior on the MP-shock IRF of ONE observable (default OFF =>
    # byte-identical posterior). Used to require a LARGER inflation response
    # (steeper Phillips curve): the model-implied irf_shock->irf_obs IRF, computed
    # differentiably from the smoother (A,B) and normalized to irf_robs_target on
    # robs impact, is penalized toward irf_target (Gaussian, sd irf_sd) over
    # horizons 1:length(irf_target). Ported from the IRF-matching application.
    irf_prior::Bool = false
    irf_shock::Symbol = :em
    irf_obs::Symbol = :pinfobs
    irf_target::Vector{Float64} = Float64[]
    irf_sd::Float64 = 0.08
    irf_robs_target::Float64 = 0.25
end
