# w_reduced.jl (2026-11-20)
# Exact dimension reduction of the normalizing weight W(theta; s) = E_{eps ~ N(0, I)}[ K(share(theta, eps)) ] for the
# share narratives (sd_share in sd_narrative.jl, ai_share in ai_narrative.jl).
#
# The share depends on the 7 x T shock path only through the changes, relative to the reference quarter, of each group's
# four-quarter contribution over the window: d_g = L_g eps_g, a linear map with length(win) outputs. The groups use
# disjoint shocks, so under the prior d_1 ~ N(0, L_1 L_1') and d_2 ~ N(0, L_2 L_2') are independent, and the share is
# G_1 / (G_1 + G_2) with G_g = sum_t sqrt(d_g(t)^2 + soft^2). Hence W = E[K(G_1 / (G_1 + G_2))] over two independent
# scalars. With N draws of each block, the average of the kernel over all N x N pairs (a two-sample U-statistic) is
# unbiased for W. Drawing d_g = chol(L_g L_g') u_g with fixed u_g gives common random numbers, so W_hat is smooth in theta.
# The state starts at zero and the initial state does not enter, as in sd_share and ai_share.

"Impulse responses of observable row ip: Phi[:, h + 1] = (row ip of A^h B)', h = 0, ..., T - 1."
function ir_row(A::AbstractMatrix, B::AbstractMatrix, ip::Integer, T::Integer)
    r = zeros(eltype(A), 1, size(A, 1)); r[1, ip] = 1
    Phi = zeros(eltype(A), size(B, 2), T)
    for h in 1:T
        Phi[:, h] = vec(r * B); r = r * A
    end
    return Phi
end

"Linear map L (length(win) x (length(g) * T)) from the group's shocks (column order: shock j, date s) to the window statistics.
`level = false`: four-quarter sum (growth rates, inflation); `level = true`: four-quarter change (hours, funds rate)."
function group_map(Phi::AbstractMatrix, g, win, T::Integer, level::Bool)
    ng = length(g); ref = first(win) - 1
    # coefficient of eps_{j,s} on the group's contribution z(t): Phi[g[j], t - s + 1] for s <= t
    stat(t) = begin                                   # coefficients of the four-quarter statistic at t (ng x T)
        c = zeros(eltype(Phi), ng, T)
        lags = level ? ((0, 1.0), (4, -1.0)) : ((0, 1.0), (1, 1.0), (2, 1.0), (3, 1.0))
        for (k, w) in lags
            tk = t - k; tk >= 1 || continue
            for s in 1:tk, j in 1:ng
                c[j, s] += w * Phi[g[j], tk - s + 1]
            end
        end
        c
    end
    cref = stat(ref)
    L = zeros(eltype(Phi), length(win), ng * T)
    for (i, t) in enumerate(win)
        L[i, :] = vec(stat(t) .- cref)
    end
    return L
end

"Cholesky factors of the two blocks' covariances at the solution (A, B); groups g1, g2 (shock indices), observable row ip."
function reduced_blocks(A, B, ip, g1, g2, win, T, level::Bool)
    Phi = ir_row(A, B, ip, T)
    f(g) = (L = group_map(Phi, g, win, T, level); S = Symmetric(L * L'); cholesky(S + 1e-12 * maximum(diag(S)) * I).L)
    return f(g1), f(g2)
end

_gsum(d::AbstractMatrix, soft) = vec(sum(sqrt.(d .^ 2 .+ soft^2); dims = 1))

"log W_hat by the pair average: blocks drawn as chol * U (U1, U2: length(win) x N standard normals, fixed for CRN).
`logk(share)` is the log kernel. Returns log W_hat."
function logW_pairs(c1, c2, U1::AbstractMatrix, U2::AbstractMatrix, logk; soft = 1e-3)
    G1 = _gsum(c1 * U1, soft); G2 = _gsum(c2 * U2, soft)
    lk = [logk(G1[i] / (G1[i] + G2[j])) for i in eachindex(G1), j in eachindex(G2)]
    m = maximum(lk)
    return m + log(sum(exp.(lk .- m))) - log(length(lk))
end

"""As `logW_pairs`, without the N x N matrix (2026-11-22): the kernel is accumulated pair by pair after subtracting
`lkmax`, an upper bound of `logk` (the log kernel at its centre), so nothing overflows; a term underflows only if `logk`
lies more than about 700 below `lkmax`. Same value as `logW_pairs` up to rounding."""
function logW_pairs_stream(c1, c2, U1::AbstractMatrix, U2::AbstractMatrix, logk, lkmax::Real; soft = 1e-3)
    G1 = _gsum(c1 * U1, soft); G2 = _gsum(c2 * U2, soft); s = 0.0
    @inbounds for j in eachindex(G2)
        g2 = G2[j]
        for i in eachindex(G1)
            s += exp(logk(G1[i] / (G1[i] + g2)) - lkmax)
        end
    end
    return lkmax + log(s) - log(length(G1) * length(G2))
end
