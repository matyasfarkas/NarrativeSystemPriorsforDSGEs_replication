# 2026-11-18: tabulate the elicited narratives (run_elicitation_cli.sh output). Each answer is parsed from the model's final
# message; narratives are grouped by (sorted shocks, observable, form); the imposed narrative is the most frequent
# rank-1 group across all runs, its window and value the medians across the runs that return it at rank 1; kernel
# sd = half the median 68 percent range, floored at 0.02 and capped at 0.15 (rule fixed before the runs).
# Output: narratives_all.csv, imposed.json.
using JSON3, Statistics, DelimitedFiles
const D = @__DIR__
txt(p, f) = p == "claude" ? String(JSON3.read(read(f, String)).result) : read(f, String)
grab(s) = (i = findfirst('{', s); j = findlast('}', s); JSON3.read(s[i:j]))
rows = []
for p in ("claude", "openai"), i in 1:10
    f = joinpath(D, "raw", p == "claude" ? "claude_$i.json" : "openai_$i.txt")
    isfile(f) || continue
    a = try grab(txt(p, f)) catch e; println("parse fail $p $i: $e"); continue end
    for n in a.narratives
        push!(rows, (prov = p, run = i, rank = n.rank, episode = String(n.episode), shocks = join(sort(String.(n.shocks)), "+"),
                     obs = String(n.observable), start = String(n.start), stop = String(n["end"]), form = String(n.form),
                     value = Float64(n.value), lo = n.range68 === nothing ? NaN : Float64(n.range68[1]),
                     hi = n.range68 === nothing ? NaN : Float64(n.range68[2])))
    end
end
open(joinpath(D, "narratives_all.csv"), "w") do io
    println(io, "provider,run,rank,episode,shocks,observable,start,end,form,value,lo68,hi68")
    for r in rows; println(io, join([r.prov, r.run, r.rank, "\"$(r.episode)\"", r.shocks, r.obs, r.start, r.stop, r.form, r.value, r.lo, r.hi], ",")); end
end
key(r) = (r.shocks, r.obs, r.form)
for (lab, sel) in (("all", r -> true), ("claude", r -> r.prov == "claude"), ("openai", r -> r.prov == "openai"))
    r1 = filter(r -> r.rank == 1 && sel(r), rows)
    c = Dict{Any, Int}(); for r in r1; c[key(r)] = get(c, key(r), 0) + 1; end
    println("== rank-1 groups, $lab ($(length(r1)) runs) =="); for (k, v) in sort(collect(c), by = x -> -last(x)); println("  $v  $k"); end
    ca = Dict{Any, Int}(); for r in filter(sel, rows); ca[key(r)] = get(ca, key(r), 0) + 1; end
    println("== any rank, $lab =="); for (k, v) in sort(collect(ca), by = x -> -last(x))[1:min(8, end)]; println("  $v  $k"); end
end
r1 = filter(r -> r.rank == 1, rows); c = Dict{Any, Int}(); for r in r1; c[key(r)] = get(c, key(r), 0) + 1; end
best = first(sort(collect(c), by = x -> -last(x)))[1]; sel = filter(r -> key(r) == best, r1)
println("== imposed: $best, $(length(sel)) of $(length(r1)) rank-1 answers ==")
for r in sel; println("  $(r.prov) $(r.run): $(r.episode) $(r.start)-$(r.stop) value $(r.value) range [$(r.lo), $(r.hi)]"); end
