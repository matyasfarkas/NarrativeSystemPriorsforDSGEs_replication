# ai_narrative.jl (2026-11-18)
# Narrative elicited from language models (8_ai_prior/elicitation; sec:ai_prior, app:ai_prompt). Two forms, as defined
# in the prompt:
#   share: the named shocks' share of the sum of absolute contributions of all seven shocks to the change in the
#          four-quarter growth rate of an observable (four-quarter inflation; four-quarter change for hours and the
#          federal funds rate) over the episode, relative to the quarter before the episode. Generalizes sd_share
#          (sd_narrative.jl): named = group 1, all other shocks = group 2. Kernel N(share; center, tau), normalized at
#          each theta by W(theta) = E_{eps ~ N(0, I)}[kernel] (Monte Carlo over fixed paths, as run_sd_rwmh_pt.jl).
#   sign:  every named shock is positive (s = +1) or negative (s = -1) in every episode quarter. Kernel prod Phi(s eps_t /
#          sigma), sigma = 0.05 as the lower-bound prior; under eps ~ N(0, 1) each factor has mean 1/2, so
#          W = 2^-(quarters x shocks) at every theta (no Monte Carlo).
# Dates: column t of the 1966Q1-2025Q4 data is quarter q of year y with t = 4 (y - 1966) + q.

const AI_SHOCK_MAP = Dict("productivity" => :ea, "risk_premium" => :eb, "government_spending" => :eg,
                          "investment_specific" => :eqs, "monetary_policy" => :em, "price_markup" => :epinf,
                          "wage_markup" => :ew)
const AI_OBS_MAP = Dict("output_growth" => :dy, "consumption_growth" => :dc, "investment_growth" => :dinve,
                        "hours" => :labobs, "inflation" => :pinfobs, "wage_growth" => :dwobs, "federal_funds_rate" => :robs)
const AI_LEVEL_OBS = (:labobs, :robs)

ai_qindex(s::AbstractString) = (m = match(r"^(\d{4})Q([1-4])$", s); 4 * (parse(Int, m[1]) - 1966) + parse(Int, m[2]))

"Four-quarter statistic of the contribution of shocks `g` to observable row `ip` (growth: 4-quarter sum; level: 4-quarter change)."
function _ai_group_stat(A::AbstractMatrix, Bg::AbstractMatrix, epsg::AbstractMatrix, ip::Integer, level::Bool)
    n = size(A, 1); T = size(epsg, 2)
    x = zeros(eltype(A), n); z = zeros(eltype(A), T)
    for t in 1:T
        x = A * x + Bg * view(epsg, :, t)
        z[t] = x[ip]
    end
    return level ? [z[t] - (t > 4 ? z[t - 4] : zero(eltype(z))) for t in 1:T] : [sum(z[max(1, t - 3):t]) for t in 1:T]
end

"Share of the named shocks `ni` (others `oi`) for one shock path `eps` (q x T, standard-normal units)."
function ai_share(A, B, eps, ip, ni, oi, win, level::Bool, soft = 1e-3)
    yn = _ai_group_stat(A, B[:, ni], eps[ni, :], ip, level)
    yo = _ai_group_stat(A, B[:, oi], eps[oi, :], ip, level)
    ref = first(win) - 1
    N = sum(sqrt((yn[t] - yn[ref])^2 + soft^2) for t in win)
    O = sum(sqrt((yo[t] - yo[ref])^2 + soft^2) for t in win)
    return N / (N + O)
end

"Log sign kernel for one shock path: sum over episode quarters and named shocks of log Phi(s eps / sigma)."
ai_sign_logk(eps, ni, win, s, sigma) = sum(logcdf(Normal(), s * eps[i, t] / sigma) for i in ni for t in win)
