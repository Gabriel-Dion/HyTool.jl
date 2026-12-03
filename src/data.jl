"""
    clean_data(t, s)

Sort the data by time, replace `t = 0` by `1e-5` (so that it can be shown on a log axis), and keep
the points with `t > 0` and finite `s > 0`, dropping repeated times (first one kept).
"""
function clean_data(t, s)
    tz = [ti == 0 ? 1e-5 : float(ti) for ti in t]
    keep = findall(i -> tz[i] > 0 && isfinite(s[i]) && s[i] > 0, eachindex(tz))
    keep = keep[sortperm(tz[keep])]           # stable: the first of repeated times stays first
    tc, sc = tz[keep], float.(s[keep])
    first_of_each = unique(i -> tc[i], eachindex(tc))
    return tc[first_of_each], sc[first_of_each]
end

"""
    select_data(t, s, tstart, tend)

Keep the points with `tstart < t <= tend`.
"""
function select_data(t, s, tstart, tend)
    keep = tstart .< t .<= tend
    return float.(t[keep]), float.(s[keep])
end

"""
    resample_data(t, s, n)

Pick about `n` data points evenly spaced in log time (the nearest measured point to each of `n`
log-spaced times, without repeats). Useful to fit long records quickly and with equal weight per
log cycle.
"""
function resample_data(t, s, n::Int)
    tf, sf = float.(t), float.(s)
    tlog = exp.(range(log(tf[1]), log(tf[end]); length=n))
    idx = unique([argmin(abs.(tf .- ti)) for ti in tlog])
    return tf[idx], sf[idx]
end

function _linear_interp(x, y, xq)
    i = clamp(searchsortedlast(x, xq), 1, length(x) - 1)
    return y[i] + (y[i + 1] - y[i]) * (xq - x[i]) / (x[i + 1] - x[i])
end
