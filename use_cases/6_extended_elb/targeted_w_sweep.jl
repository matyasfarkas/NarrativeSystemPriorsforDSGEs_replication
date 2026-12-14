# targeted_w_sweep.jl (2026-11-22)
# Verification of the targeted (exact reduced) estimator of W for the share narratives S/D and AI-G (src/w_reduced.jl)
# over many theta: the narrative's own posterior draws, Updated draws, prior draws and overdispersed Updated draws.
# At each theta:
#   exact : max |share from the two linear block maps - share from forward simulation of the full path| on 5 random paths;
#   cond  : smallest eigenvalue and condition number of each block covariance L_g L_g';
#   red   : pair average with fixed draws: N = 1,000 per block (seed 20261117, as w_reduced_check.jl) and N = 4,000 (seeds
#           1, 2), and N = 1,000 again with jitter 1e-10 and with no jitter (same draws);
#   ref_r : pair average with N = TW_NR new draws per block, with its standard error (Hoeffding projections);
#   ref_f : brute force, mean kernel over TW_NF new full q x 240 shock paths propagated through the model (sd_share /
#           ai_share), with its standard error;
#   z     : (ref_r - ref_f) / sqrt(se_r^2 + se_f^2); N(0, 1) across theta if the reduction is exact;
#   time  : seconds for the reduced estimator with N = 1,000 and 4,000 (including the block maps) and for 1,000 full paths;
#   prod  : for own-posterior draws, the log W_hat stored by the production chain (1,000 fixed full paths).
# ENV: TW_NAR (sd | aig), TW_NF (20000), TW_NR (20000), TW_NOWN (60), TW_NUPD (30), TW_NPRIOR (30), TW_NFAR (20);
# the shipped run used TW_NOWN=100 TW_NUPD=40 TW_NPRIOR=40 (200 theta).
# Output: targeted_w_sweep_<nar>.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
for f in ("sd_narrative.jl", "ai_narrative.jl", "w_reduced.jl"); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", f)); end
const U = normpath(joinpath(@__DIR__, ".."))
const NAR = get(ENV, "TW_NAR", "sd"); const NF = parse(Int, get(ENV, "TW_NF", "20000")); const NR = parse(Int, get(ENV, "TW_NR", "20000"))
const NOWN = parse(Int, get(ENV, "TW_NOWN", "60")); const NUPD = parse(Int, get(ENV, "TW_NUPD", "30"))
const NPRIOR = parse(Int, get(ENV, "TW_NPRIOR", "30")); const NFAR = parse(Int, get(ENV, "TW_NFAR", "20"))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
const D = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
Uraw = readdlm(joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC", "draws_upd66_10k.csv"), ',')
hdr = String.(Uraw[1, :]); Ud = Float64.(Uraw[2:end, [findfirst(==(replace(n, r"^z_" => "")), hdr) for n in jn]])

# narrative definitions
const OWN = NAR == "sd" ? "output_sd_pt" : "output_ai_gfc"
const WIN = NAR == "sd" ? (221:232) : (168:174)
const CEN, TAU = NAR == "sd" ? (0.5, 0.02) : (0.625, 0.15)
const OBSV = NAR == "sd" ? :pinfobs : :dy
logk(x) = E._normal_logpdf_sd(x, CEN, TAU); kern(x) = exp(logk(x))
groups(sh) = NAR == "sd" ? ([findfirst(==(s), sh) for s in E.SD_SUPPLY], [findfirst(==(s), sh) for s in E.SD_DEMAND]) :
             (n = [findfirst(==(s), sh) for s in (:eb, :eqs)]; (n, setdiff(1:length(sh), n)))
fullshare(A, B, e, ip, g1, g2) = NAR == "sd" ? E.sd_share(A, B, e, ip, g1, g2, WIN) : E.ai_share(A, B, e, ip, g1, g2, WIN, false)

# theta sets
thetas = Tuple{String, Int, Vector{Float64}, Float64}[]                     # (set, index, theta, production log W)
for s in 1:4
    P = readdlm(joinpath(E.PACKAGE_ROOT, OWN, "draws_seed$s.csv"), ',', skipstart = 1)
    for i in round.(Int, range(1, size(P, 1); length = div(NOWN, 4)))
        push!(thetas, ("own$s", i, Float64.(P[i, 1:36]), Float64(P[i, 39])))
    end
end
for i in round.(Int, range(1, size(Ud, 1); length = NUPD)); push!(thetas, ("upd", i, Ud[i, :], NaN)); end
ok(th) = try
    isfinite(E._select_logprior(cfg)(th)) && E.is_determinate(model, E._select_combine(cfg)(th))
catch
    false
end
rngp = MersenneTwister(20261122); pd = E.default_estimated_prior_distributions(); np = 0; tries = 0
while np < NPRIOR && tries < 2000
    global np, tries; tries += 1
    th = try; [rand(rngp, p) for p in pd]; catch; Float64[]; end
    isempty(th) && break
    ok(th) && (np += 1; push!(thetas, ("prior", tries, th, NaN)))
end
@printf("[tw] %s: %d prior draws accepted out of %d tried\n", NAR, np, tries); flush(stdout)
mu = vec(mean(Ud; dims = 1)); nfar = 0; tries = 0
while nfar < NFAR && tries < 2000
    global nfar, tries; tries += 1
    th = mu .+ 2.5 .* (Ud[rand(rngp, 1:size(Ud, 1)), :] .- mu)
    ok(th) && (nfar += 1; push!(thetas, ("far", tries, th, NaN)))
end
@printf("[tw] %s: %d overdispersed draws accepted out of %d tried; %d theta in all\n", NAR, nfar, tries, length(thetas)); flush(stdout)

"Pair average of the kernel and the standard error of its log (two-sample U-statistic, Hoeffding projections)."
function pair_stats(c1, c2, U1, U2; soft = 1e-3)
    G1 = E._gsum(c1 * U1, soft); G2 = E._gsum(c2 * U2, soft); n1 = length(G1); n2 = length(G2)
    a = zeros(n1); b = zeros(n2)
    @inbounds for j in 1:n2
        g2 = G2[j]
        for i in 1:n1
            v = kern(G1[i] / (G1[i] + g2)); a[i] += v; b[j] += v
        end
    end
    a ./= n2; b ./= n1; m = mean(a)
    return log(m), sqrt(var(a) / n1 + var(b) / n2) / m
end
chol_j(S, jit) = cholesky(Symmetric(S + jit * maximum(diag(S)) * I)).L

const UC = randn(MersenneTwister(20261117), 12, 2000)                      # as w_reduced_check.jl (first nb rows used)
const U41 = randn(MersenneTwister(1), 12, 4000); const U42 = randn(MersenneTwister(2), 12, 4000)
rng = MersenneTwister(4242 + (NAR == "sd" ? 0 : 1))
rows = ["narrative,set,index,logW_prod,logW_red1000,logW_red4000,logW_red1000_jit1e10,logW_red1000_nojit,logW_ref_red,se_ref_red,logW_ref_full,se_ref_full,z,exact_maxdiff,mineig1,cond1,mineig2,cond2,t_red1000,t_red4000,t_full1000,status"]
for (k, (set, idx, th, lwp)) in enumerate(thetas)
    status = "ok"
    try
        par = E._select_combine(cfg)(th); A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, D, cfg)
        A = Float64.(A); B = Float64.(B); T = size(dd, 2); q = length(sh)
        ip = findfirst(==(OBSV), sv); g1, g2 = groups(sh); nb = length(WIN)
        t0 = time()
        Phi = E.ir_row(A, B, ip, T); L1 = E.group_map(Phi, g1, WIN, T, false); L2 = E.group_map(Phi, g2, WIN, T, false)
        S1 = Symmetric(L1 * L1'); S2 = Symmetric(L2 * L2')
        c1 = chol_j(S1, 1e-12); c2 = chol_j(S2, 1e-12)
        r1000 = E.logW_pairs(c1, c2, UC[1:nb, 1:1000], UC[1:nb, 1001:2000], logk); t1 = time() - t0
        t0 = time()
        c1b, c2b = E.reduced_blocks(A, B, ip, g1, g2, WIN, T, false)
        r4000 = E.logW_pairs(c1b, c2b, U41[1:nb, :], U42[1:nb, :], logk); t4 = time() - t0
        rj = E.logW_pairs(chol_j(S1, 1e-10), chol_j(S2, 1e-10), UC[1:nb, 1:1000], UC[1:nb, 1001:2000], logk)
        rn = try; E.logW_pairs(cholesky(S1).L, cholesky(S2).L, UC[1:nb, 1:1000], UC[1:nb, 1001:2000], logk); catch; NaN; end
        md = 0.0
        for _ in 1:5
            e = randn(rng, q, T)
            d1 = L1 * vec(e[g1, :]); d2 = L2 * vec(e[g2, :])
            s2 = sum(sqrt.(d1 .^ 2 .+ 1e-6)); s2 = s2 / (s2 + sum(sqrt.(d2 .^ 2 .+ 1e-6)))
            md = max(md, abs(s2 - fullshare(A, B, e, ip, g1, g2)))
        end
        lr, ser = pair_stats(c1, c2, randn(rng, nb, NR), randn(rng, nb, NR))
        t0 = time(); kv = zeros(NF)
        for j in 1:NF
            kv[j] = kern(fullshare(A, B, randn(rng, q, T), ip, g1, g2))
            j == 1000 && (global tf = time() - t0)
        end
        lf = log(mean(kv)); sef = std(kv) / sqrt(NF) / mean(kv)
        z = (lr - lf) / sqrt(ser^2 + sef^2)
        e1 = eigvals(S1); e2 = eigvals(S2)
        push!(rows, @sprintf("%s,%s,%d,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.3f,%.2e,%.3e,%.3e,%.3e,%.3e,%.4f,%.4f,%.4f,%s",
              NAR, set, idx, lwp, r1000, r4000, rj, rn, lr, ser, lf, sef, z, md, minimum(e1), maximum(e1) / minimum(e1),
              minimum(e2), maximum(e2) / minimum(e2), t1, t4, tf, status))
        @printf("[tw] %s %3d %-6s %5d | red1000 %.4f red4000 %.4f ref_r %.4f (%.4f) ref_f %.4f (%.4f) z %+.2f | prod %.4f | exact %.1e | cond %.1e %.1e | %.3fs %.3fs %.3fs\n",
                NAR, k, set, idx, r1000, r4000, lr, ser, lf, sef, z, lwp, md, maximum(e1) / minimum(e1), maximum(e2) / minimum(e2), t1, t4, tf)
    catch err
        status = replace(sprint(showerror, err)[1:min(end, 60)], "," => ";", "\n" => " ")
        push!(rows, "$NAR,$set,$idx,$lwp" * repeat(",NaN", 17) * ",$status")
        @printf("[tw] %s %3d %-6s %5d FAILED: %s\n", NAR, k, set, idx, status)
    end
    flush(stdout)
    k % 10 == 0 && open(joinpath(@__DIR__, "targeted_w_sweep_$(NAR).csv"), "w") do io; foreach(r -> println(io, r), rows); end
end
open(joinpath(@__DIR__, "targeted_w_sweep_$(NAR).csv"), "w") do io; foreach(r -> println(io, r), rows); end
println("==TW SWEEP DONE==")
