"""
    two_boundaries_dls(xd, yd, dd, td)

Dimensionless drawdown for a well in a strip between two parallel boundaries, a constant-head one
and a no-flow one, by an alternating series of image wells (stopped when a term changes the sum by
less than 0.01%). Lengths are scaled by the strip width.
# Arguments
    - `xd`, `yd`: Observation point (well at the origin) [-]
    - `dd`: Position of the constant-head boundary, `0 < dd < 1` (no-flow boundary at `dd - 1`) [-]
    - `td`: Dimensionless time, scalar or vector
# Output
    - `sd`: Dimensionless drawdown, same shape as `td`
# Reference
    - Ferris, J.G. et al. (1962). Theory of aquifer tests. USGS Water Supply Paper 1536-E.
"""
two_boundaries_dls(xd, yd, dd, td) = _two_boundaries_dls.(xd, yd, dd, td)

function _two_boundaries_dls(xd, yd, dd, td)
    tt = 0.25 / td
    rd2 = 1 / (xd^2 + yd^2)
    s = expint(tt) - expint(((xd - 2dd)^2 + yd^2) * rd2 * tt)
    for n in 1:100
        An = ((xd - 2n)^2 + yd^2) * rd2
        Bn = ((xd + 2n)^2 + yd^2) * rd2
        Cn = ((xd - 2 * (dd + n))^2 + yd^2) * rd2
        Dn = ((xd - 2 * (dd - n))^2 + yd^2) * rd2
        rn = (-1.0)^n * (expint(An * tt) + expint(Bn * tt) - expint(Cn * tt) - expint(Dn * tt))
        s += rn
        abs(rn) < abs(1e-4 * s) && break
    end
    return 0.5 * s
end
