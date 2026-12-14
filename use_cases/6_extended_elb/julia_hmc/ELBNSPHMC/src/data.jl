# Data loaders and quarter/date bookkeeping. Two datasets: the standard 7-observable
# SW07 set, and the FG set that appends 6 OIS forward rates (NaN before 2008Q4,
# handled by the missing-data smoother). Leading NaN rows (robs starts 1954Q3) are
# trimmed so the effective sample matches config.first_year/first_quarter.

function default_data_path()
    # Extended dataset: 1947Q3..2025Q4, 314 obs, 7 standard SW07 observables + emobs.
    # The loader reads only the 7 standard cols (source_names below); emobs is ignored.
    return normpath(joinpath(PACKAGE_ROOT, "..", "..", "usmodel_data_extended_with_emobs.mat"))
end

function default_fg_data_path()
    # FG-augmented dataset: 7 standard SW07 observables + 6 OIS-style forward
    # rates (obs_nominalrate1..6). Produced by scripts/build_fg_dataset.jl.
    return normpath(joinpath(PACKAGE_ROOT, "..", "..", "usmodel_data_extended_with_fg.mat"))
end

function date_index(year::Integer, quarter::Integer; first_year::Integer = 1947, first_quarter::Integer = 3)
    @assert 1 <= quarter <= 4 "Quarter must be in 1:4."
    @assert 1 <= first_quarter <= 4 "First quarter must be in 1:4."
    return 1 + 4 * (year - first_year) + (quarter - first_quarter)
end

date_index(year::Integer, quarter::Integer, config::ELBConfig) =
    date_index(year, quarter; first_year = config.first_year, first_quarter = config.first_quarter)

function quarter_labels(n::Integer; first_year::Integer = 1947, first_quarter::Integer = 3)
    labels = Vector{String}(undef, n)
    y = first_year
    q = first_quarter
    for i in 1:n
        labels[i] = string(y, "Q", q)
        q += 1
        if q == 5
            q = 1
            y += 1
        end
    end
    return labels
end

quarter_labels(n::Integer, config::ELBConfig) =
    quarter_labels(n; first_year = config.first_year, first_quarter = config.first_quarter)

function _mat_vector(mat::Dict, name::Symbol)
    key = string(name)
    if !haskey(mat, key)
        error("MAT file is missing variable $(key). Available variables: $(sort(collect(keys(mat))))")
    end
    return vec(Float64.(mat[key]))
end

function load_sw07_data(path::AbstractString = default_data_path(); config::ELBConfig = ELBConfig())
    raw = matread(path)
    source_names = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]
    model_names = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
    series = [_mat_vector(raw, name) for name in source_names]
    n = minimum(length.(series))
    mat = reduce(vcat, reshape.(getindex.(series, Ref(1:n)), 1, :))
    # Drop leading rows where any observable is NaN. In the extended FRED
    # dataset (1947Q3 start), robs is NaN for the first 28 quarters because
    # FEDFUNDS only starts 1954Q3. After this trim the effective sample is
    # 1954Q3..end and matches config.first_year=1954, first_quarter=3.
    start = 1
    while start <= n && any(isnan, view(mat, :, start))
        start += 1
    end
    if start > 1
        mat = mat[:, start:end]
    end
    n2 = size(mat, 2)
    @assert !any(isnan, mat) "Data contains NaNs after trimming leading missing rows."
    return KeyedArray(mat; Variable = model_names, Time = 1:n2)
end

function load_sw07_data(config::ELBConfig)
    return load_sw07_data(default_data_path(); config = config)
end

# FG dataset loader. The FG dataset has 13 observables: the 7 standard SW07
# observables plus 6 OIS forward rates. The OIS columns are NaN before 2008Q4.
# We keep the leading rows where robs is NaN (and trim them via missing-data
# smoother) so the missing-data smoother sees a uniform 314-quarter window.
function load_sw07_fg_data(path::AbstractString = default_fg_data_path(); config::ELBConfig = ELBConfig())
    raw = matread(path)
    sw_source = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]
    sw_model  = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
    ois_names = [:obs_nominalrate1, :obs_nominalrate2, :obs_nominalrate3,
                 :obs_nominalrate4, :obs_nominalrate5, :obs_nominalrate6]
    sw_series  = [_mat_vector(raw, name) for name in sw_source]
    ois_series = [_mat_vector(raw, name) for name in ois_names]
    n_sw  = minimum(length.(sw_series))
    n_ois = minimum(length.(ois_series))
    n     = min(n_sw, n_ois)

    rows = vcat(sw_model, ois_names)
    mat  = zeros(Float64, length(rows), n)
    for (i, s) in enumerate(sw_series)
        mat[i, :] .= s[1:n]
    end
    for (i, s) in enumerate(ois_series)
        mat[length(sw_model) + i, :] .= s[1:n]
    end

    # Trim leading rows where ANY of the SW07 base observables is NaN. The OIS
    # columns being NaN does not trigger trimming (those are handled by the
    # missing-data smoother).
    start = 1
    n_base = length(sw_model)
    while start <= n && any(isnan, view(mat, 1:n_base, start))
        start += 1
    end
    if start > 1
        mat = mat[:, start:end]
    end
    n2 = size(mat, 2)
    # Assert SW07 base columns have no NaN after trimming; OIS NaNs are allowed.
    @assert !any(isnan, view(mat, 1:n_base, :)) "SW07 base observables still contain NaN after trimming leading rows."
    return KeyedArray(mat; Variable = rows, Time = 1:n2)
end

function load_sw07_fg_data(config::ELBConfig)
    return load_sw07_fg_data(default_fg_data_path(); config = config)
end
