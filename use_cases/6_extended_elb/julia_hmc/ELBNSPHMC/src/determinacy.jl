# Blanchard-Kahn check (2026-10-19). MacroModelling's :schur first-order solver keeps the roots with
# |beta/alpha| < 1 and uses the first nPast of them without checking how many there are, so an
# indeterminate parameter vector still gets a solution and a finite likelihood. is_determinate rebuilds
# the same companion pencil (algorithms/quadratic_matrix_equation.jl) and requires exactly nPast stable
# roots. Evaluated on primal values: the check is a 0/1 support restriction, not part of the gradient.

_primal(x::ForwardDiff.Dual) = _primal(ForwardDiff.value(x))
_primal(x::Real) = Float64(x)

function is_determinate(model, parameters::AbstractVector)
    p = _primal.(parameters)
    SS, (err, _) = MacroModelling.get_NSSS_and_parameters(model, p)
    (isfinite(err) && err < 1e-10) || return false
    ∇₁ = Matrix(MacroModelling.calculate_jacobian(p, SS, model.caches, model.functions.jacobian))
    T = model.constants.post_model_macro
    ic = MacroModelling.ensure_first_order_constants!(model.constants)
    Ir = LinearAlgebra.I(length(ic.comb))
    ∇₊ = ∇₁[:, 1:T.nFuture_not_past_and_mixed]; ∇₀ = ∇₁[:, ic.nabla_zero_cols]; ∇₋ = ∇₁[:, ic.nabla_minus_cols]
    Q = LinearAlgebra.qr!(∇₀[:, T.present_only_idx])
    A₊ = Q.Q' * ∇₊; A₀ = Q.Q' * ∇₀; A₋ = Q.Q' * ∇₋
    A = A₊[ic.dyn_index, :] * Ir[ic.future_not_past_and_mixed_in_comb, :]
    B = A₀[ic.dyn_index, ic.comb]
    C = A₋[ic.dyn_index, :] * Ir[ic.past_not_future_and_mixed_in_comb, :]
    f = indexin(T.future_not_past_and_mixed_idx, ic.comb); q = indexin(T.past_not_future_and_mixed_idx, ic.comb)
    ip = indexin(T.past_not_future_idx, ic.comb)
    nP = T.nPast_not_future_and_mixed; nF = T.nFuture_not_past_and_mixed
    D = vcat(hcat(B[:, ip] * LinearAlgebra.I(nP)[T.not_mixed_in_past_idx, :], A[:, f]),
             hcat(LinearAlgebra.I(nP)[T.mixed_in_past_idx, :], zeros(T.nMixed, nF)))
    E = vcat(hcat(-C[:, q], -B[:, f]),
             hcat(zeros(T.nMixed, nP), LinearAlgebra.I(nF)[T.mixed_in_future_idx, :]))
    s = LinearAlgebra.schur(D, E)
    return count(abs.(s.β ./ s.α) .< 1) == nP
end
