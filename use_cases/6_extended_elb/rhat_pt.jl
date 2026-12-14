# rhat_pt.jl -- split R-hat of the per-draw-W S/D chains (output_sd_pt): max over the 36 parameters and for the share.
# Copied 2026-11-19 from the session scratchpad where it was written on 2026-11-17 (it gave the ledger values 1.018 cmaw /
# 1.0003 share). Code unchanged. It reads draws_seed1..4.csv from the CURRENT folder, so run it from the chain folder:
#   cd julia_hmc/ELBNSPHMC/output_sd_pt && julia --project=.. ../../../rhat_pt.jl
# The same script works in output_ai_gfc (the last column is the share there too).
using DelimitedFiles, Statistics
R = [readdlm("draws_seed$k.csv", ',') for k in 1:4]; h = String.(R[1][1,:]); X = [Float64.(r[2:end,:]) for r in R]
function rhat(c)
    s = vcat([[v[1:end÷2], v[end÷2+1:end]] for v in c]...); n = length(s[1])
    B = n * var(mean.(s)); W = mean(var.(s)); sqrt(((n-1)/n*W + B/n)/W)
end
r = [rhat([x[:,j] for x in X]) for j in 1:size(X[1],2)]
ix = sortperm(r[1:36], rev=true)[1:5]
println("max split R-hat (params): ", [(h[i], round(r[i], digits=3)) for i in ix])
println("share R-hat ", round(r[end], digits=4), "; per-chain share means ", [round(mean(x[:,end]), digits=3) for x in X])
