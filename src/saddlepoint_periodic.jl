# ---------------------------------------------------------------------------
# Phase 2.0 (AnalyticComb): Saddle-Point / Large-Deviation Tail Inference,
# Fast Binary-Run Automata, and Cyclostationary (Periodic-Markov) Transfer
# Matrices (Flajolet & Sedgewick, Ch. V.6, Ch. VIII.9, Ch. IX.5–IX.10)
# ---------------------------------------------------------------------------

# Pure-Julia high-precision scaled complementary error function erfcx(x) = exp(x^2) * erfc(x)
# and normal tail helpers (no extra package dependencies).
function _erf_pos_series(x::Float64)
    # Positive-term series: erf(x) = (2/sqrt(pi)) * exp(-x^2) * sum_{k>=0} (2^k x^{2k+1}) / (2k+1)!!
    x2 = 2.0 * x * x
    term = x
    acc = term
    k = 1
    while k <= 200
        term *= x2 / (2 * k + 1)
        acc += term
        if term <= 1e-16 * acc
            break
        end
        k += 1
    end
    return (2.0 / sqrt(pi)) * exp(-x * x) * acc
end

function _erfcx_nonneg(x::Float64)
    if x < 2.0
        return exp(x * x) * (1.0 - _erf_pos_series(x))
    end
    # Laplace continued fraction:
    # erfcx(x) = (1/sqrt(pi)) * 1 / (x + (1/2) / (x + 1 / (x + (3/2) / (x + ...))))
    # Converges to < 1e-15 for all x >= 2.0 with 60 levels.
    cf = 0.0
    for k in 60:-1:1
        cf = (0.5 * k) / (x + cf)
    end
    return (1.0 / sqrt(pi)) / (x + cf)
end

# Mills ratio R(w) = (1 - Phi(w)) / phi(w) = sqrt(pi/2) * erfcx(w / sqrt(2)) for w >= 0
function _mills_ratio_nonneg(w::Float64)
    return sqrt(pi / 2.0) * _erfcx_nonneg(w / sqrt(2.0))
end

# Accurate standard normal upper tail ccdf(N(0,1), z) = 1 - Phi(z)
function _norm_ccdf(z::Float64)
    if z >= 0.0
        # 1 - Phi(z) = 0.5 * erfc(z / sqrt(2)) = 0.5 * exp(-z^2/2) * erfcx(z / sqrt(2))
        ex = _erfcx_nonneg(z / sqrt(2.0))
        return 0.5 * exp(-0.5 * z * z) * ex
    else
        return 1.0 - _norm_ccdf(-z)
    end
end

function _norm_log_ccdf(z::Float64)
    if z >= 0.0
        ex = _erfcx_nonneg(z / sqrt(2.0))
        return -0.5 * z * z + log(0.5 * ex)
    else
        c = _norm_ccdf(-z)
        return log1p(-c)
    end
end


# ---------------------------------------------------------------------------
# Log-scaled generic matrix multiplication & exponentiation for Taylor1{Float64}
# Prevents overflow/underflow for arbitrary n (e.g. n = 10^9) and |theta| <= 50.
# ---------------------------------------------------------------------------

function _t0_abs(x::TaylorSeries.Taylor1{Float64})
    return abs(Float64(TaylorSeries.getcoeff(x, 0)))
end

function _normalize_taylor_mat!(A::Matrix{TaylorSeries.Taylor1{Float64}})
    s = 0.0
    @inbounds for x in A
        a = _t0_abs(x)
        a > s && (s = a)
    end
    if s > 0.0
        inv_s = 1.0 / s
        @inbounds for i in eachindex(A)
            A[i] *= inv_s
        end
        return log(s)
    end
    return -Inf
end

function _normalize_taylor_vec!(v::Vector{TaylorSeries.Taylor1{Float64}})
    s = 0.0
    @inbounds for x in v
        a = _t0_abs(x)
        a > s && (s = a)
    end
    if s > 0.0
        inv_s = 1.0 / s
        @inbounds for i in eachindex(v)
            v[i] *= inv_s
        end
        return log(s)
    end
    return -Inf
end

function _scaled_matpow_taylor(A::Matrix{TaylorSeries.Taylor1{Float64}}, n::Integer, ord::Int)
    m = size(A, 1)
    T_el = TaylorSeries.Taylor1{Float64}
    res = Matrix{T_el}(undef, m, m)
    z0 = TaylorSeries.Taylor1(0.0, ord)
    o1 = TaylorSeries.Taylor1(1.0, ord)
    @inbounds for j in 1:m, i in 1:m
        res[i, j] = i == j ? o1 : z0
    end
    log_res = 0.0

    base = copy(A)
    log_base = _normalize_taylor_mat!(base)
    if !isfinite(log_base)
        return res, -Inf
    end

    k = Int(n)
    while k > 0
        if isodd(k)
            res = _matmul_generic(res, base)
            log_res += log_base
            ls = _normalize_taylor_mat!(res)
            if !isfinite(ls)
                return res, -Inf
            end
            log_res += ls
        end
        k >>= 1
        if k > 0
            base = _matmul_generic(base, base)
            log_base *= 2.0
            ls = _normalize_taylor_mat!(base)
            if !isfinite(ls)
                return res, -Inf
            end
            log_base += ls
        end
    end
    return res, log_res
end

function _build_tilted_matrix(
    T::AbstractMatrix{<:Real},
    mark_matrix::AbstractMatrix{<:Real},
    theta::Float64,
    ord::Int
)
    m = size(T, 1)
    dth = TaylorSeries.Taylor1(Float64, ord)
    z0 = TaylorSeries.Taylor1(0.0, ord)
    Tu = Matrix{TaylorSeries.Taylor1{Float64}}(undef, m, m)
    @inbounds for j in 1:m, i in 1:m
        tij = Float64(T[i, j])
        if tij == 0.0
            Tu[i, j] = z0
        else
            mij = Float64(mark_matrix[i, j])
            if mij == 0.0
                Tu[i, j] = TaylorSeries.Taylor1(tij, ord)
            else
                # tij * exp((theta + dth) * mij)
                base_w = tij * exp(theta * mij)
                md = mij * dth
                if ord == 2
                    Tu[i, j] = base_w * (1.0 + md + 0.5 * (md * md))
                elseif ord == 3
                    md2 = md * md
                    Tu[i, j] = base_w * (1.0 + md + 0.5 * md2 + (1.0 / 6.0) * (md2 * md))
                else
                    Tu[i, j] = base_w * exp(md)
                end
            end
        end
    end
    return Tu
end

function _extract_cgf_from_taylor(
    val::TaylorSeries.Taylor1{Float64},
    log_scale::Float64,
    log_zn::Float64
)
    c0 = Float64(TaylorSeries.getcoeff(val, 0))
    if !(isfinite(log_scale) && c0 > 0.0)
        return (K = -Inf, K1 = NaN, K2 = NaN, K3 = NaN, log_zn = log_zn)
    end
    c1 = Float64(TaylorSeries.getcoeff(val, 1))
    c2 = Float64(TaylorSeries.getcoeff(val, 2))
    c3 = val.order >= 3 ? Float64(TaylorSeries.getcoeff(val, 3)) : 0.0

    # Taylor expansion of log(c0 + c1*t + c2*t^2 + c3*t^3) around t = 0:
    # K(t) = log(c0) + (c1/c0) t + (c2/c0 - 0.5*(c1/c0)^2) t^2
    #        + (c3/c0 - (c1*c2)/c0^2 + (1/3)*(c1/c0)^3) t^3
    r1 = c1 / c0
    r2 = c2 / c0
    r3 = c3 / c0

    K0 = log_scale + log(c0) - log_zn
    K1 = r1
    K2 = max(0.0, 2.0 * r2 - r1 * r1)
    K3 = 6.0 * (r3 - r1 * r2 + (1.0 / 3.0) * r1 * r1 * r1)
    return (K = K0, K1 = K1, K2 = K2, K3 = K3, log_zn = log_zn)
end

function _eval_homogeneous_log_M(
    T::AbstractMatrix{<:Real},
    mark_matrix::AbstractMatrix{<:Real},
    p0::Vector{Float64},
    f::Vector{Float64},
    n::Int,
    theta::Float64,
    ord::Int
)
    m = size(T, 1)
    if n == 0
        c0 = dot(p0, f)
        return TaylorSeries.Taylor1(c0, ord), 0.0
    end
    Tu = _build_tilted_matrix(T, mark_matrix, theta, ord)
    w = TaylorSeries.Taylor1{Float64}[TaylorSeries.Taylor1(fi, ord) for fi in f]
    log_scale = 0.0
    if n <= 32 || n <= 2 * m
        for _ in 1:n
            w = _matvec_generic(Tu, w)
            ls = _normalize_taylor_vec!(w)
            !isfinite(ls) && return TaylorSeries.Taylor1(0.0, ord), -Inf
            log_scale += ls
        end
    else
        P_pow, log_pow = _scaled_matpow_taylor(Tu, n, ord)
        !isfinite(log_pow) && return TaylorSeries.Taylor1(0.0, ord), -Inf
        w = _matvec_generic(P_pow, w)
        log_scale = log_pow
    end
    val = TaylorSeries.Taylor1(0.0, ord)
    @inbounds for i in 1:m
        val += p0[i] * w[i]
    end
    return val, log_scale
end

"""
    transfer_matrix_cgf(T::AbstractMatrix{<:Real}, mark_matrix::AbstractMatrix{<:Real},
                        n::Integer, theta::Real; init_dist=nothing, final_vec=nothing)

Evaluate the exact finite-`n` cumulant generating function
``K_n(\\theta) = \\log \\mathbb{E}[e^{\\theta X_n}]`` and its first three derivatives
`(K, K1, K2, K3, log_zn)` for the marked transfer-matrix sum ``X_n = \\sum_{t=1}^n M_{s_{t-1}, s_t}``
in ``O(m^3 \\log n)`` time using log-scaled binary matrix exponentiation (overflow-safe for arbitrary `n`).
"""
function transfer_matrix_cgf(
    T::AbstractMatrix{<:Real},
    mark_matrix::AbstractMatrix{<:Real},
    n::Integer,
    theta::Real;
    init_dist=nothing,
    final_vec=nothing
)
    m, m2 = size(T)
    m == m2 || throw(ArgumentError("Transfer matrix T must be square, got $(size(T))"))
    size(mark_matrix) == (m, m) || throw(ArgumentError("mark_matrix size $(size(mark_matrix)) must match T ($m, $m)"))
    n >= 0 || throw(ArgumentError("Path length n must be >= 0, got $n"))

    p0 = if init_dist === nothing
        _is_row_stochastic(T) ? _stationary_dist(T) : ones(Float64, m)
    else
        length(init_dist) == m || throw(ArgumentError("init_dist length must be $m"))
        Float64.(init_dist)
    end
    f = if final_vec === nothing
        ones(Float64, m)
    else
        length(final_vec) == m || throw(ArgumentError("final_vec length must be $m"))
        Float64.(final_vec)
    end

    v0, ls0 = _eval_homogeneous_log_M(T, mark_matrix, p0, f, Int(n), 0.0, 2)
    c0_z = Float64(TaylorSeries.getcoeff(v0, 0))
    log_zn = (isfinite(ls0) && c0_z > 0.0) ? (ls0 + log(c0_z)) : -Inf

    th = Float64(theta)
    if th == 0.0
        vt, lst = _eval_homogeneous_log_M(T, mark_matrix, p0, f, Int(n), 0.0, 3)
        return _extract_cgf_from_taylor(vt, lst, log_zn)
    end
    vt, lst = _eval_homogeneous_log_M(T, mark_matrix, p0, f, Int(n), th, 3)
    return _extract_cgf_from_taylor(vt, lst, log_zn)
end


# ---------------------------------------------------------------------------
# Generic Saddle-Point / Lugannani–Rice Tail Solver from any CGF evaluator
# Flajolet & Sedgewick, Ch. VIII.9 & Ch. IX.5–IX.10 (Theorems IX.7, IX.8, IX.14, IX.15)
# ---------------------------------------------------------------------------

function _saddlepoint_from_cgf(
    cgf_fn::Function,
    x_obs::Real;
    tail::Symbol=:upper,
    discrete::Bool=true,
    theta_max::Float64=45.0
)
    tail in (:upper, :lower, :twosided) ||
        throw(ArgumentError("tail must be :upper, :lower, or :twosided, got $tail"))

    x = Float64(x_obs)
    c0 = cgf_fn(0.0)
    mu = c0.K1
    v0 = max(0.0, c0.K2)
    s0 = sqrt(v0)
    k3_0 = c0.K3

    if s0 <= 1e-13
        # Degenerate distribution concentrated at mu
        p_up = x <= mu + 1e-12 ? 1.0 : 0.0
        p_lo = x >= mu - 1e-12 ? 1.0 : 0.0
        p_out = tail == :upper ? p_up : (tail == :lower ? p_lo : min(1.0, 2.0 * min(p_up, p_lo)))
        return (
            p_value = p_out,
            log_p_value = p_out > 0.0 ? log(p_out) : -Inf,
            chernoff_bound = p_out,
            rate_function = p_out == 0.0 ? Inf : 0.0,
            local_prob = abs(x - mu) <= 1e-12 ? 1.0 : 0.0,
            theta_hat = 0.0,
            mean = mu,
            var = 0.0,
            std = 0.0,
            z_score = 0.0,
            p_gaussian = p_out,
            converged = true
        )
    end

    z_score = (x - mu) / s0
    p_gauss_up = _norm_ccdf(z_score)
    p_gauss_lo = _norm_ccdf(-z_score)
    p_gauss = tail == :upper ? p_gauss_up : (tail == :lower ? p_gauss_lo : 2.0 * _norm_ccdf(abs(z_score)))

    # Helper to compute Lugannani–Rice upper and lower tail from (theta_hat, K, K2)
    function _lr_tails(th::Float64, K_val::Float64, K2_val::Float64)
        rate = max(0.0, th * x - K_val)
        chernoff = exp(-rate)
        local_p = K2_val > 0.0 ? exp(-rate - 0.5 * log(2.0 * pi * K2_val)) : 0.0
        w_abs = sqrt(2.0 * rate)
        w = th >= 0.0 ? w_abs : -w_abs

        # Near-mean expansion around theta = 0 (Butler 2007, Eq. 1.26)
        if abs(th) < 1e-5 || w_abs < 1e-4
            gamma3 = k3_0 / (s0^3)
            corr_up = (discrete ? 0.5 / s0 : 0.0) - gamma3 / 6.0
            corr_lo = (discrete ? 0.5 / s0 : 0.0) + gamma3 / 6.0
            phi0 = 1.0 / sqrt(2.0 * pi)
            p_up = clamp(_norm_ccdf(w) + phi0 * corr_up, 0.0, 1.0)
            p_lo = clamp(_norm_ccdf(-w) + phi0 * corr_lo, 0.0, 1.0)
            return p_up, (p_up > 0 ? log(p_up) : -Inf), p_lo, (p_lo > 0 ? log(p_lo) : -Inf), chernoff, rate, local_p
        end

        sd_th = sqrt(max(K2_val, 1e-30))
        u_up = discrete ? (1.0 - exp(-th)) * sd_th : th * sd_th
        u_lo = discrete ? (exp(th) - 1.0) * sd_th : th * sd_th

        # Upper tail P(X >= x)
        log_p_up = -Inf
        p_up = 0.0
        if w > 0.0
            # Stable deep right-tail form: phi(w) * (1/u_up + (R(w) - 1/w))
            R_w = _mills_ratio_nonneg(w)
            bracket = (1.0 / u_up) + (R_w - 1.0 / w)
            if bracket > 0.0
                log_p_up = -rate - 0.5 * log(2.0 * pi) + log(bracket)
                p_up = log_p_up >= 0.0 ? 1.0 : exp(log_p_up)
            else
                # Fallback to local-limit geometric tail if bracket slightly undershoots
                log_p_up = -rate - 0.5 * log(2.0 * pi) - log(abs(u_up))
                p_up = min(1.0, exp(log_p_up))
            end
        else
            # w < 0 (x < mu): P(X >= x) = 1 - Phi(w) + phi(w)*(1/u_up - 1/w)
            # = 1 - [Phi(w) - phi(w)*(1/u_up - 1/w)]
            R_abs = _mills_ratio_nonneg(-w)
            phi_w = exp(-rate) / sqrt(2.0 * pi)
            p_up = clamp(1.0 - phi_w * (R_abs + 1.0 / (-w) - 1.0 / (-u_up)), 0.0, 1.0)
            log_p_up = p_up > 0.0 ? log(p_up) : -Inf
        end

        # Lower tail P(X <= x)
        log_p_lo = -Inf
        p_lo = 0.0
        if w < 0.0
            # Deep left-tail form: Phi(w) - phi(w)*(1/u_lo - 1/w)
            # With w = -|w| < 0, u_lo < 0: Phi(w) = phi(w) * R(|w|),
            # so result = phi(w) * (1/(-u_lo) + (R(|w|) - 1/|w|))
            R_abs = _mills_ratio_nonneg(-w)
            bracket = (1.0 / (-u_lo)) + (R_abs - 1.0 / (-w))
            if bracket > 0.0
                log_p_lo = -rate - 0.5 * log(2.0 * pi) + log(bracket)
                p_lo = log_p_lo >= 0.0 ? 1.0 : exp(log_p_lo)
            else
                log_p_lo = -rate - 0.5 * log(2.0 * pi) - log(abs(u_lo))
                p_lo = min(1.0, exp(log_p_lo))
            end
        else
            R_w = _mills_ratio_nonneg(w)
            phi_w = exp(-rate) / sqrt(2.0 * pi)
            p_lo = clamp(1.0 - phi_w * (R_w + 1.0 / w - 1.0 / u_lo), 0.0, 1.0)
            log_p_lo = p_lo > 0.0 ? log(p_lo) : -Inf
        end

        return p_up, log_p_up, p_lo, log_p_lo, chernoff, rate, local_p
    end

    # Special case: x right at the mean
    if abs(x - mu) <= 1e-11 * max(1.0, s0)
        p_up, lp_up, p_lo, lp_lo, chern, rate, loc_p = _lr_tails(0.0, 0.0, v0)
        p_out, lp_out = if tail == :upper
            p_up, lp_up
        elseif tail == :lower
            p_lo, lp_lo
        else
            pm = min(1.0, 2.0 * min(p_up, p_lo))
            pm, pm > 0 ? log(pm) : -Inf
        end
        return (
            p_value = p_out,
            log_p_value = lp_out,
            chernoff_bound = chern,
            rate_function = rate,
            local_prob = loc_p,
            theta_hat = 0.0,
            mean = mu,
            var = v0,
            std = s0,
            z_score = z_score,
            p_gaussian = p_gauss,
            converged = true
        )
    end

    # Bracket saddlepoint theta_hat solving K'(theta) = x
    dir = x > mu ? 1.0 : -1.0
    th_lo = 0.0
    k1_lo = mu
    th_hi = dir * min(1.0, max(0.05, abs(x - mu) / max(v0, 1e-12)))
    c_hi = cgf_fn(th_hi)
    k1_hi = c_hi.K1

    bracketed = false
    for _ in 1:40
        if (dir > 0.0 && k1_hi >= x) || (dir < 0.0 && k1_hi <= x)
            bracketed = true
            break
        end
        th_lo = th_hi
        k1_lo = k1_hi
        if abs(th_hi) >= theta_max
            break
        end
        th_hi = dir * min(theta_max, abs(th_hi) * 2.0)
        c_hi = cgf_fn(th_hi)
        if !isfinite(c_hi.K1)
            th_hi = 0.5 * (th_lo + th_hi)
            break
        end
        k1_hi = c_hi.K1
    end

    if !bracketed
        # Observation lies at or beyond the support boundary x_max (or x_min)
        c_ext = cgf_fn(dir * theta_max)
        boundary_x = c_ext.K1
        rate_ext = max(0.0, (dir * theta_max) * x - c_ext.K)
        if (dir > 0.0 && x > boundary_x + 1e-6) || (dir < 0.0 && x < boundary_x - 1e-6)
            # Strictly outside support
            p_up = dir > 0.0 ? 0.0 : 1.0
            p_lo = dir > 0.0 ? 1.0 : 0.0
            lp_up = p_up > 0.0 ? 0.0 : -Inf
            lp_lo = p_lo > 0.0 ? 0.0 : -Inf
            p_out, lp_out = if tail == :upper
                p_up, lp_up
            elseif tail == :lower
                p_lo, lp_lo
            else
                0.0, -Inf
            end
            return (
                p_value = p_out,
                log_p_value = lp_out,
                chernoff_bound = 0.0,
                rate_function = Inf,
                local_prob = 0.0,
                theta_hat = dir * Inf,
                mean = mu,
                var = v0,
                std = s0,
                z_score = z_score,
                p_gaussian = p_gauss,
                converged = true
            )
        else
            # Exactly on the support boundary: P(X = x_boundary) = exp(K(th) - th * x_boundary)
            log_mass = min(0.0, c_ext.K - (dir * theta_max) * boundary_x)
            mass = exp(log_mass)
            p_up = dir > 0.0 ? mass : 1.0
            p_lo = dir > 0.0 ? 1.0 : mass
            lp_up = dir > 0.0 ? log_mass : 0.0
            lp_lo = dir > 0.0 ? 0.0 : log_mass
            p_out, lp_out = if tail == :upper
                p_up, lp_up
            elseif tail == :lower
                p_lo, lp_lo
            else
                min(1.0, 2.0 * mass), min(0.0, log(2.0) + log_mass)
            end
            return (
                p_value = p_out,
                log_p_value = lp_out,
                chernoff_bound = mass,
                rate_function = -log_mass,
                local_prob = mass,
                theta_hat = dir * theta_max,
                mean = mu,
                var = v0,
                std = s0,
                z_score = z_score,
                p_gaussian = p_gauss,
                converged = true
            )
        end
    end

    # Ensure a < b ordering for safeguarded Newton–bisection
    a, b = th_lo < th_hi ? (th_lo, th_hi) : (th_hi, th_lo)
    th = 0.5 * (a + b)
    c_cur = cgf_fn(th)
    converged = false
    tol_x = 1e-10 * max(1.0, abs(x))

    for _ in 1:60
        diff = c_cur.K1 - x
        if abs(diff) <= tol_x || abs(b - a) <= 1e-12 * max(1.0, abs(th))
            converged = true
            break
        end
        if diff < 0.0
            a = th
        else
            b = th
        end
        if c_cur.K2 > 1e-18
            th_new = th - diff / c_cur.K2
            if a < th_new < b
                th = th_new
            else
                th = 0.5 * (a + b)
            end
        else
            th = 0.5 * (a + b)
        end
        c_cur = cgf_fn(th)
    end

    p_up, lp_up, p_lo, lp_lo, chern, rate, loc_p = _lr_tails(th, c_cur.K, c_cur.K2)

    p_out, lp_out = if tail == :upper
        p_up, lp_up
    elseif tail == :lower
        p_lo, lp_lo
    else
        # Two-sided: double the extreme side relative to mean
        if x >= mu
            min(1.0, 2.0 * p_up), min(0.0, log(2.0) + lp_up)
        else
            min(1.0, 2.0 * p_lo), min(0.0, log(2.0) + lp_lo)
        end
    end

    return (
        p_value = clamp(p_out, 0.0, 1.0),
        log_p_value = lp_out,
        chernoff_bound = clamp(chern, 0.0, 1.0),
        rate_function = rate,
        local_prob = clamp(loc_p, 0.0, 1.0),
        theta_hat = th,
        mean = mu,
        var = v0,
        std = s0,
        z_score = z_score,
        p_gaussian = p_gauss,
        converged = converged
    )
end


"""
    transfer_matrix_saddlepoint_pval(T::AbstractMatrix{<:Real}, mark_matrix::AbstractMatrix{<:Real},
                                     x_obs::Real, n::Integer;
                                     init_dist=nothing, final_vec=nothing,
                                     tail::Symbol=:upper, discrete::Bool=true)

Compute exponentially accurate saddle-point / Lugannani–Rice tail probabilities and
Cramér–Legendre large-deviation bounds (Flajolet & Sedgewick, Ch. VIII.9 & Theorem IX.15)
for the cumulative marked transfer-matrix statistic ``X_n = \\sum_{t=1}^n M_{s_{t-1}, s_t}``
in ``O(m^3 \\log n)`` time for arbitrary path length `n`.

# Arguments
- `tail::Symbol=:upper`: `:upper` (`P(X_n >= x_obs)`), `:lower` (`P(X_n <= x_obs)`), or `:twosided`.
- `discrete::Bool=true`: Applies Daniels' exact unit-lattice continuity correction when `mark_matrix` is integer-valued.

# Returns
A `NamedTuple`:
`(p_value, log_p_value, chernoff_bound, rate_function, local_prob, theta_hat, mean, var, std, z_score, p_gaussian, converged)`.
"""
function transfer_matrix_saddlepoint_pval(
    T::AbstractMatrix{<:Real},
    mark_matrix::AbstractMatrix{<:Real},
    x_obs::Real,
    n::Integer;
    init_dist=nothing,
    final_vec=nothing,
    tail::Symbol=:upper,
    discrete::Bool=true
)
    m, m2 = size(T)
    m == m2 || throw(ArgumentError("Transfer matrix T must be square, got $(size(T))"))
    size(mark_matrix) == (m, m) || throw(ArgumentError("mark_matrix size $(size(mark_matrix)) must match T ($m, $m)"))
    n >= 0 || throw(ArgumentError("Path length n must be >= 0, got $n"))

    p0 = if init_dist === nothing
        _is_row_stochastic(T) ? _stationary_dist(T) : ones(Float64, m)
    else
        length(init_dist) == m || throw(ArgumentError("init_dist length must be $m"))
        Float64.(init_dist)
    end
    f = if final_vec === nothing
        ones(Float64, m)
    else
        length(final_vec) == m || throw(ArgumentError("final_vec length must be $m"))
        Float64.(final_vec)
    end

    n_int = Int(n)
    v0, ls0 = _eval_homogeneous_log_M(T, mark_matrix, p0, f, n_int, 0.0, 2)
    c0_z = Float64(TaylorSeries.getcoeff(v0, 0))
    log_zn = (isfinite(ls0) && c0_z > 0.0) ? (ls0 + log(c0_z)) : -Inf

    cgf_fn = function (th::Float64)
        ord = th == 0.0 ? 3 : 2
        vt, lst = _eval_homogeneous_log_M(T, mark_matrix, p0, f, n_int, th, ord)
        return _extract_cgf_from_taylor(vt, lst, log_zn)
    end

    return _saddlepoint_from_cgf(cgf_fn, x_obs; tail=tail, discrete=discrete)
end


# ---------------------------------------------------------------------------
# Exact Binary Run Automaton Transfer Matrices (All 4 RQA Modes)
# Enables O(l^3 log n) exact moments and saddle-point tails for arbitrary n.
# ---------------------------------------------------------------------------

function _resolve_binary_init(p01::Float64, p10::Float64, init_probs)
    if init_probs === nothing
        denom = p01 + p10
        p1 = denom > 0.0 ? p01 / denom : 0.5
        return 1.0 - p1, p1
    else
        return Float64(init_probs[1]), Float64(init_probs[2])
    end
end

"""
    markov_bin_runs_automaton(p00, p01, p10, p11, l::Integer;
                              mode::String="length_ge", init_probs=nothing)

Construct the exact finite-state Markov transfer matrix `(T, mark_matrix, init_dist, final_vec)`
whose `n`-step cumulative marked sum ``X_n`` has the identical distribution to the binary run
statistic of threshold `l` under a 1st-order Markov chain `(p00, p01, p10, p11)`.

Supports all four modes: `"count_ge"`, `"length_ge"`, `"count_eq"`, and `"double_count_ge"`.
State 1 is a start sentinel; `n` transitions from `init_dist = e_1` emit words of exact length `n`.
"""
function markov_bin_runs_automaton(
    p00::Real, p01::Real, p10::Real, p11::Real, l::Integer;
    mode::String="length_ge", init_probs=nothing
)
    _validate_markov_probs(p00, p01, p10, p11)
    l >= 1 || throw(ArgumentError("Run threshold l must be >= 1, got $l"))
    p00f, p01f, p10f, p11f = Float64(p00), Float64(p01), Float64(p10), Float64(p11)
    q0, p1 = _resolve_binary_init(p01f, p10f, init_probs)

    if mode == "count_ge" || mode == "length_ge"
        # States: 1=Start, 2=last0, 3..(l+1)=run len 1..(l-1), l+2=run len >= l
        m = l + 2
        T = zeros(Float64, m, m)
        M = zeros(Float64, m, m)
        enter_mark = mode == "length_ge" ? Float64(l) : 1.0
        stay_mark = mode == "length_ge" ? 1.0 : 0.0

        # Step 1 from Start (state 1)
        T[1, 2] = q0
        if l == 1
            T[1, 3] = p1
            M[1, 3] = 1.0
        else
            T[1, 3] = p1
        end

        # From last0 (state 2)
        T[2, 2] = p00f
        if l == 1
            T[2, 3] = p01f
            M[2, 3] = 1.0
        else
            T[2, 3] = p01f
        end

        # From run length r = 1 .. (l-1) (state 2 + r)
        for r in 1:(l - 1)
            st = 2 + r
            T[st, 2] = p10f
            if r < l - 1
                T[st, st + 1] = p11f
            else
                T[st, l + 2] = p11f
                M[st, l + 2] = enter_mark
            end
        end

        # From run length >= l (state l + 2)
        T[l + 2, 2] = p10f
        T[l + 2, l + 2] = p11f
        M[l + 2, l + 2] = stay_mark

        e1 = zeros(Float64, m); e1[1] = 1.0
        return (T = T, mark_matrix = M, init_dist = e1, final_vec = ones(Float64, m))

    elseif mode == "count_eq"
        # States: 1=Start, 2=last0, 3..(l+1)=run len 1..(l-1), l+2=len == l, l+3=len > l
        m = l + 3
        T = zeros(Float64, m, m)
        M = zeros(Float64, m, m)

        # From Start
        T[1, 2] = q0
        if l == 1
            T[1, 3] = p1
            M[1, 3] = 1.0
        else
            T[1, 3] = p1
        end

        # From last0
        T[2, 2] = p00f
        if l == 1
            T[2, 3] = p01f
            M[2, 3] = 1.0
        else
            T[2, 3] = p01f
        end

        # From run length r = 1 .. (l-1)
        for r in 1:(l - 1)
            st = 2 + r
            T[st, 2] = p10f
            if r < l - 1
                T[st, st + 1] = p11f
            else
                T[st, l + 2] = p11f
                M[st, l + 2] = 1.0
            end
        end

        # From len == l (state l + 2): seeing 1 cancels the +1 mark via -1!
        T[l + 2, 2] = p10f
        T[l + 2, l + 3] = p11f
        M[l + 2, l + 3] = -1.0

        # From len > l (state l + 3)
        T[l + 3, 2] = p10f
        T[l + 3, l + 3] = p11f

        e1 = zeros(Float64, m); e1[1] = 1.0
        return (T = T, mark_matrix = M, init_dist = e1, final_vec = ones(Float64, m))

    elseif mode == "double_count_ge"
        # States:
        # 1 = Start
        # 2 .. l = 0-run len 1..(l-1)
        # l + 1 = 0-run len >= l
        # l + 2 .. 2l = 1-run len 1..(l-1)
        # 2l + 1 = 1-run len >= l
        m = 2 * l + 1
        T = zeros(Float64, m, m)
        M = zeros(Float64, m, m)
        z_ge = l + 1
        o_ge = 2 * l + 1

        # From Start
        if l == 1
            T[1, z_ge] = q0; M[1, z_ge] = 1.0
            T[1, o_ge] = p1; M[1, o_ge] = 1.0
        else
            T[1, 2] = q0
            T[1, l + 2] = p1
        end

        # From 0-run states
        for r in 1:(l - 1)
            st = 1 + r
            if r < l - 1
                T[st, st + 1] = p00f
            else
                T[st, z_ge] = p00f
                M[st, z_ge] = 1.0
            end
            T[st, l == 1 ? o_ge : (l + 2)] = p01f
        end
        T[z_ge, z_ge] = p00f
        if l == 1
            T[z_ge, o_ge] = p01f
            M[z_ge, o_ge] = 1.0
        else
            T[z_ge, l + 2] = p01f
        end

        # From 1-run states
        for r in 1:(l - 1)
            st = l + 1 + r
            if r < l - 1
                T[st, st + 1] = p11f
            else
                T[st, o_ge] = p11f
                M[st, o_ge] = 1.0
            end
            T[st, l == 1 ? z_ge : 2] = p10f
        end
        T[o_ge, o_ge] = p11f
        if l == 1
            T[o_ge, z_ge] = p10f
            M[o_ge, z_ge] = 1.0
        else
            T[o_ge, 2] = p10f
        end

        e1 = zeros(Float64, m); e1[1] = 1.0
        return (T = T, mark_matrix = M, init_dist = e1, final_vec = ones(Float64, m))
    else
        error("Unsupported mode '$mode'. Must be one of: \"count_ge\", \"length_ge\", \"count_eq\", \"double_count_ge\".")
    end
end


"""
    markov_bin_runs_saddlepoint_pval(p00, p01, p10, p11, l::Integer, x_obs::Real, n::Integer;
                                     mode::String="length_ge", init_probs=nothing, tail::Symbol=:upper)

Exact saddle-point / large-deviation tail probability and Cramér–Legendre bounds for binary run
statistics under a 1st-order Markov chain `(p00, p01, p10, p11)` in ``O(l^3 \\log n)`` time.
"""
function markov_bin_runs_saddlepoint_pval(
    p00::Real, p01::Real, p10::Real, p11::Real, l::Integer, x_obs::Real, n::Integer;
    mode::String="length_ge", init_probs=nothing, tail::Symbol=:upper
)
    _validate_markov_probs(p00, p01, p10, p11)
    l >= 1 || throw(ArgumentError("Run threshold l must be >= 1, got $l"))
    n >= 0 || throw(ArgumentError("Sequence length n must be >= 0, got $n"))
    if n == 0 || l > n
        x = Float64(x_obs)
        p_up = x <= 0.0 ? 1.0 : 0.0
        p_lo = x >= 0.0 ? 1.0 : 0.0
        p_out = tail == :upper ? p_up : (tail == :lower ? p_lo : min(1.0, 2.0 * min(p_up, p_lo)))
        return (
            p_value = p_out, log_p_value = p_out > 0 ? log(p_out) : -Inf,
            chernoff_bound = p_out, rate_function = p_out == 0 ? Inf : 0.0,
            local_prob = x == 0.0 ? 1.0 : 0.0, theta_hat = 0.0,
            mean = 0.0, var = 0.0, std = 0.0, z_score = 0.0,
            p_gaussian = p_out, converged = true
        )
    end
    aut = markov_bin_runs_automaton(p00, p01, p10, p11, l; mode=mode, init_probs=init_probs)
    return transfer_matrix_saddlepoint_pval(
        aut.T, aut.mark_matrix, x_obs, n;
        init_dist=aut.init_dist, final_vec=aut.final_vec, tail=tail, discrete=true
    )
end


"""
    weighted_bin_runs_saddlepoint_pval(p::Real, q::Real, l::Integer, x_obs::Real, n::Integer;
                                       mode::String="length_ge", tail::Symbol=:upper)

Exact saddle-point / large-deviation tail probability for i.i.d. Bernoulli `(p, q)` binary run
statistics in ``O(l^3 \\log n)`` time.
"""
function weighted_bin_runs_saddlepoint_pval(
    p::Real, q::Real, l::Integer, x_obs::Real, n::Integer;
    mode::String="length_ge", tail::Symbol=:upper
)
    abs(p + q - 1.0) <= 1e-4 || throw(ArgumentError("p + q must equal 1"))
    return markov_bin_runs_saddlepoint_pval(
        q, p, q, p, l, x_obs, n; mode=mode, init_probs=(q, p), tail=tail
    )
end


# ---------------------------------------------------------------------------
# Cyclostationary (Periodic-Markov) Transfer Matrices & Binary Runs
# Flajolet & Sedgewick, Ch. V.6 (Product Transfer Matrix Models)
# ---------------------------------------------------------------------------

"""
    estimate_periodic_markov_params(seq, period::Int; laplace::Real=0.0, phase_offset::Int=0)
    estimate_periodic_markov_params(seqs, period::Int; laplace::Real=0.0, phase_offset::Int=0)

Estimate phase-specific 1st-order Markov transition probabilities for a cyclostationary
binary sequence (or collection of aligned sequences) with period `period >= 1`
(e.g., `period = 12` for monthly climate series, `period = 365` for daily cycles,
or `period = 3` for DNA codon frames).

Phase ``r(t) = \\text{mod1}(t + \\text{phase\\_offset}, P)`` governs the transition ``X_t \\to X_{t+1}``.
Computes exact periodic stationary marginals `(q_stat[r], p_stat[r])` via the full-cycle
monodromy matrix ``\\mathbf{C} = \\mathbf{P}^{(1)} \\mathbf{P}^{(2)} \\cdots \\mathbf{P}^{(P)}``.

Returns a `NamedTuple`: `(period, p00, p01, p10, p11, p_stat, q_stat, monodromy)`.
"""
function estimate_periodic_markov_params(
    seq::AbstractVector{<:Integer}, period::Int;
    laplace::Real=0.0, phase_offset::Int=0
)
    return estimate_periodic_markov_params([seq], period; laplace=laplace, phase_offset=phase_offset)
end

function estimate_periodic_markov_params(
    seqs::AbstractVector{<:AbstractVector{<:Integer}}, period::Int;
    laplace::Real=0.0, phase_offset::Int=0
)
    period >= 1 || throw(ArgumentError("period must be >= 1, got $period"))
    n00 = fill(Float64(laplace), period)
    n01 = fill(Float64(laplace), period)
    n10 = fill(Float64(laplace), period)
    n11 = fill(Float64(laplace), period)
    ones_ph = zeros(Int, period)
    cnt_ph = zeros(Int, period)

    for s in seqs
        len_s = length(s)
        len_s == 0 && continue
        for t in 1:len_s
            x = s[t]
            (x == 0 || x == 1) || throw(ArgumentError("Sequence elements must be 0 or 1, got $x"))
            r = mod1(t + phase_offset, period)
            cnt_ph[r] += 1
            x == 1 && (ones_ph[r] += 1)
            if t < len_s
                b = s[t + 1]
                if x == 0 && b == 0
                    n00[r] += 1.0
                elseif x == 0 && b == 1
                    n01[r] += 1.0
                elseif x == 1 && b == 0
                    n10[r] += 1.0
                else
                    n11[r] += 1.0
                end
            end
        end
    end

    tot_len = sum(cnt_ph)
    emp_global = tot_len > 0 ? sum(ones_ph) / tot_len : 0.5

    p00 = Vector{Float64}(undef, period)
    p01 = Vector{Float64}(undef, period)
    p10 = Vector{Float64}(undef, period)
    p11 = Vector{Float64}(undef, period)

    for r in 1:period
        emp_r = cnt_ph[r] > 0 ? ones_ph[r] / cnt_ph[r] : emp_global
        row0 = n00[r] + n01[r]
        row1 = n10[r] + n11[r]
        p01[r] = row0 > 0 ? n01[r] / row0 : emp_r
        p00[r] = 1.0 - p01[r]
        p10[r] = row1 > 0 ? n10[r] / row1 : (1.0 - emp_r)
        p11[r] = 1.0 - p10[r]
    end

    # Compute full-cycle monodromy matrix C = P^(1) * P^(2) * ... * P^(period)
    C = [1.0 0.0; 0.0 1.0]
    for r in 1:period
        Pr = [p00[r] p01[r]; p10[r] p11[r]]
        C = C * Pr
    end
    pi1 = _stationary_dist(C)
    q_stat = Vector{Float64}(undef, period)
    p_stat = Vector{Float64}(undef, period)
    cur = copy(pi1)
    for r in 1:period
        q_stat[r] = cur[1]
        p_stat[r] = cur[2]
        Pr = [p00[r] p01[r]; p10[r] p11[r]]
        cur = vec(cur' * Pr)
        s_cur = sum(cur)
        s_cur > 0.0 && (cur ./= s_cur)
    end

    return (
        period = period,
        p00 = p00,
        p01 = p01,
        p10 = p10,
        p11 = p11,
        p_stat = p_stat,
        q_stat = q_stat,
        monodromy = C
    )
end


function _normalize_periodic_marks(
    Ts::AbstractVector{<:AbstractMatrix{<:Real}},
    mark_matrices
)
    P = length(Ts)
    P >= 1 || throw(ArgumentError("Ts must contain at least one transfer matrix"))
    m = size(Ts[1], 1)
    for r in 1:P
        size(Ts[r]) == (m, m) || throw(ArgumentError("All matrices in Ts must be $m × $m"))
    end
    if mark_matrices isa AbstractMatrix{<:Real}
        size(mark_matrices) == (m, m) || throw(ArgumentError("mark_matrix size must match Ts"))
        return [mark_matrices for _ in 1:P]
    else
        length(mark_matrices) == P || throw(ArgumentError("mark_matrices must have length $P matching Ts"))
        for r in 1:P
            size(mark_matrices[r]) == (m, m) || throw(ArgumentError("mark_matrices[$r] size must match Ts"))
        end
        return mark_matrices
    end
end

function _periodic_stationary_dist(
    Ts::AbstractVector{<:AbstractMatrix{<:Real}},
    phase_offset::Int
)
    P = length(Ts)
    m = size(Ts[1], 1)
    if !all(_is_row_stochastic, Ts)
        return ones(Float64, m)
    end
    C = Matrix{Float64}(I, m, m)
    for k in 1:P
        r = mod1(k + phase_offset, P)
        C = C * Float64.(Ts[r])
    end
    return _stationary_dist(C)
end

function _eval_periodic_log_M(
    Ts::AbstractVector{<:AbstractMatrix{<:Real}},
    Ms,
    p0::Vector{Float64},
    f::Vector{Float64},
    n::Int,
    theta::Float64,
    ord::Int,
    phase_offset::Int
)
    P = length(Ts)
    m = size(Ts[1], 1)
    if n == 0
        return TaylorSeries.Taylor1(dot(p0, f), ord), 0.0
    end

    # Prebuild tilted matrices in shifted phase order 1..P
    Tu_list = Vector{Matrix{TaylorSeries.Taylor1{Float64}}}(undef, P)
    for k in 1:P
        r = mod1(k + phase_offset, P)
        Tu_list[k] = _build_tilted_matrix(Ts[r], Ms[r], theta, ord)
    end

    q_cycles, rem = divrem(n, P)
    w = TaylorSeries.Taylor1{Float64}[TaylorSeries.Taylor1(fi, ord) for fi in f]
    log_scale = 0.0

    # Rightmost remainder transitions: steps (q*P + 1) .. n use phases 1 .. rem in reverse order on w
    for k in rem:-1:1
        w = _matvec_generic(Tu_list[k], w)
        ls = _normalize_taylor_vec!(w)
        !isfinite(ls) && return TaylorSeries.Taylor1(0.0, ord), -Inf
        log_scale += ls
    end

    if q_cycles > 0
        # Build single-period monodromy matrix C_u = Tu_1 * Tu_2 * ... * Tu_P
        Cu = copy(Tu_list[1])
        log_C = _normalize_taylor_mat!(Cu)
        !isfinite(log_C) && return TaylorSeries.Taylor1(0.0, ord), -Inf
        for k in 2:P
            Cu = _matmul_generic(Cu, Tu_list[k])
            ls = _normalize_taylor_mat!(Cu)
            !isfinite(ls) && return TaylorSeries.Taylor1(0.0, ord), -Inf
            log_C += ls
        end

        if q_cycles == 1
            w = _matvec_generic(Cu, w)
            log_scale += log_C
        else
            C_pow, log_pow = _scaled_matpow_taylor(Cu, q_cycles, ord)
            !isfinite(log_pow) && return TaylorSeries.Taylor1(0.0, ord), -Inf
            w = _matvec_generic(C_pow, w)
            log_scale += q_cycles * log_C + log_pow
        end
    end

    val = TaylorSeries.Taylor1(0.0, ord)
    @inbounds for i in 1:m
        val += p0[i] * w[i]
    end
    return val, log_scale
end

"""
    periodic_transfer_matrix_cgf(Ts, mark_matrices, n::Integer, theta::Real;
                                 init_dist=nothing, final_vec=nothing, phase_offset::Int=0)

Evaluate exact finite-`n` cumulant generating function `(K, K1, K2, K3, log_zn)` for a
period-`P` cyclostationary transfer-matrix chain ``\\mathbf{T}_1, \\dots, \\mathbf{T}_P``
in ``O(P m^3 + m^3 \\log(n/P))`` time.
"""
function periodic_transfer_matrix_cgf(
    Ts::AbstractVector{<:AbstractMatrix{<:Real}},
    mark_matrices,
    n::Integer,
    theta::Real;
    init_dist=nothing,
    final_vec=nothing,
    phase_offset::Int=0
)
    Ms = _normalize_periodic_marks(Ts, mark_matrices)
    m = size(Ts[1], 1)
    n >= 0 || throw(ArgumentError("Path length n must be >= 0, got $n"))
    p0 = init_dist === nothing ? _periodic_stationary_dist(Ts, phase_offset) : Float64.(init_dist)
    f = final_vec === nothing ? ones(Float64, m) : Float64.(final_vec)

    v0, ls0 = _eval_periodic_log_M(Ts, Ms, p0, f, Int(n), 0.0, 2, phase_offset)
    c0_z = Float64(TaylorSeries.getcoeff(v0, 0))
    log_zn = (isfinite(ls0) && c0_z > 0.0) ? (ls0 + log(c0_z)) : -Inf

    vt, lst = _eval_periodic_log_M(Ts, Ms, p0, f, Int(n), Float64(theta), 3, phase_offset)
    return _extract_cgf_from_taylor(vt, lst, log_zn)
end

"""
    periodic_transfer_matrix_moments(Ts, mark_matrices, n::Integer;
                                     init_dist=nothing, final_vec=nothing, phase_offset::Int=0)

Compute exact analytical moments `(mean, var, std, count)` for a period-`P` cyclostationary
transfer-matrix process of `n` transitions in ``O(P m^3 + m^3 \\log(n/P))`` time.
"""
function periodic_transfer_matrix_moments(
    Ts::AbstractVector{<:AbstractMatrix{<:Real}},
    mark_matrices,
    n::Integer;
    init_dist=nothing,
    final_vec=nothing,
    phase_offset::Int=0
)
    Ms = _normalize_periodic_marks(Ts, mark_matrices)
    m = size(Ts[1], 1)
    n >= 0 || throw(ArgumentError("Path length n must be >= 0, got $n"))
    p0 = init_dist === nothing ? _periodic_stationary_dist(Ts, phase_offset) : Float64.(init_dist)
    f = final_vec === nothing ? ones(Float64, m) : Float64.(final_vec)

    v0, ls0 = _eval_periodic_log_M(Ts, Ms, p0, f, Int(n), 0.0, 2, phase_offset)
    c0_z = Float64(TaylorSeries.getcoeff(v0, 0))
    log_zn = (isfinite(ls0) && c0_z > 0.0) ? (ls0 + log(c0_z)) : -Inf
    cgf0 = _extract_cgf_from_taylor(v0, ls0, log_zn)
    cnt = isfinite(log_zn) ? exp(log_zn) : 0.0
    return (mean = cgf0.K1, var = cgf0.K2, std = sqrt(max(0.0, cgf0.K2)), count = cnt)
end

"""
    periodic_transfer_matrix_saddlepoint_pval(Ts, mark_matrices, x_obs::Real, n::Integer;
                                              init_dist=nothing, final_vec=nothing,
                                              phase_offset::Int=0, tail::Symbol=:upper,
                                              discrete::Bool=true)

Compute exact saddle-point / large-deviation tail probability and Cramér–Legendre bounds for
a period-`P` cyclostationary transfer-matrix chain of length `n`.
"""
function periodic_transfer_matrix_saddlepoint_pval(
    Ts::AbstractVector{<:AbstractMatrix{<:Real}},
    mark_matrices,
    x_obs::Real,
    n::Integer;
    init_dist=nothing,
    final_vec=nothing,
    phase_offset::Int=0,
    tail::Symbol=:upper,
    discrete::Bool=true
)
    Ms = _normalize_periodic_marks(Ts, mark_matrices)
    m = size(Ts[1], 1)
    n >= 0 || throw(ArgumentError("Path length n must be >= 0, got $n"))
    p0 = init_dist === nothing ? _periodic_stationary_dist(Ts, phase_offset) : Float64.(init_dist)
    f = final_vec === nothing ? ones(Float64, m) : Float64.(final_vec)
    n_int = Int(n)

    v0, ls0 = _eval_periodic_log_M(Ts, Ms, p0, f, n_int, 0.0, 2, phase_offset)
    c0_z = Float64(TaylorSeries.getcoeff(v0, 0))
    log_zn = (isfinite(ls0) && c0_z > 0.0) ? (ls0 + log(c0_z)) : -Inf

    cgf_fn = function (th::Float64)
        ord = th == 0.0 ? 3 : 2
        vt, lst = _eval_periodic_log_M(Ts, Ms, p0, f, n_int, th, ord, phase_offset)
        return _extract_cgf_from_taylor(vt, lst, log_zn)
    end

    return _saddlepoint_from_cgf(cgf_fn, x_obs; tail=tail, discrete=discrete)
end


# Build phase-specific run automata and evaluate periodic binary runs of length n
function _periodic_bin_runs_eval_log_M(
    params,
    l::Int,
    n::Int,
    theta::Float64,
    ord::Int;
    mode::String="length_ge",
    phase_offset::Int=0,
    init_probs=nothing
)
    P = Int(params.period)
    r1 = mod1(1 + phase_offset, P)
    q0, p1 = init_probs === nothing ? (Float64(params.q_stat[r1]), Float64(params.p_stat[r1])) :
                                      (Float64(init_probs[1]), Float64(init_probs[2]))

    # Build step-1 vector (after emitting X_1 from Start sentinel) over non-start states 2..m
    aut1 = markov_bin_runs_automaton(
        params.p00[r1], params.p01[r1], params.p10[r1], params.p11[r1], l;
        mode=mode, init_probs=(q0, p1)
    )
    m_full = size(aut1.T, 1)
    m = m_full - 1

    # Step 1 tilted initial row vector p1_u = (e_1^T T_aut1(theta))[2:end]
    Tu1_full = _build_tilted_matrix(aut1.T, aut1.mark_matrix, theta, ord)
    p1_u = Vector{TaylorSeries.Taylor1{Float64}}(undef, m)
    @inbounds for j in 1:m
        p1_u[j] = Tu1_full[1, j + 1]
    end

    if n == 1
        val = TaylorSeries.Taylor1(0.0, ord)
        for j in 1:m
            val += p1_u[j]
        end
        return val, 0.0
    end

    # Remaining n - 1 transitions use non-start submatrices of phases r(1), r(2), ..., r(n-1)
    Ts_sub = Vector{Matrix{Float64}}(undef, P)
    Ms_sub = Vector{Matrix{Float64}}(undef, P)
    for r in 1:P
        ar = markov_bin_runs_automaton(
            params.p00[r], params.p01[r], params.p10[r], params.p11[r], l;
            mode=mode, init_probs=(Float64(params.q_stat[r]), Float64(params.p_stat[r]))
        )
        Ts_sub[r] = ar.T[2:end, 2:end]
        Ms_sub[r] = ar.mark_matrix[2:end, 2:end]
    end

    # Evaluate product Tu_{r(1)} * ... * Tu_{r(n-1)} * ones(m)
    n_tr = n - 1
    q_cycles, rem = divrem(n_tr, P)
    Tu_list = Vector{Matrix{TaylorSeries.Taylor1{Float64}}}(undef, P)
    for k in 1:P
        r = mod1(k + phase_offset, P)
        Tu_list[k] = _build_tilted_matrix(Ts_sub[r], Ms_sub[r], theta, ord)
    end

    w = TaylorSeries.Taylor1{Float64}[TaylorSeries.Taylor1(1.0, ord) for _ in 1:m]
    log_scale = 0.0
    for k in rem:-1:1
        w = _matvec_generic(Tu_list[k], w)
        ls = _normalize_taylor_vec!(w)
        !isfinite(ls) && return TaylorSeries.Taylor1(0.0, ord), -Inf
        log_scale += ls
    end

    if q_cycles > 0
        Cu = copy(Tu_list[1])
        log_C = _normalize_taylor_mat!(Cu)
        !isfinite(log_C) && return TaylorSeries.Taylor1(0.0, ord), -Inf
        for k in 2:P
            Cu = _matmul_generic(Cu, Tu_list[k])
            ls = _normalize_taylor_mat!(Cu)
            !isfinite(ls) && return TaylorSeries.Taylor1(0.0, ord), -Inf
            log_C += ls
        end
        if q_cycles == 1
            w = _matvec_generic(Cu, w)
            log_scale += log_C
        else
            C_pow, log_pow = _scaled_matpow_taylor(Cu, q_cycles, ord)
            !isfinite(log_pow) && return TaylorSeries.Taylor1(0.0, ord), -Inf
            w = _matvec_generic(C_pow, w)
            log_scale += q_cycles * log_C + log_pow
        end
    end

    val = TaylorSeries.Taylor1(0.0, ord)
    @inbounds for j in 1:m
        val += p1_u[j] * w[j]
    end
    return val, log_scale
end

"""
    periodic_markov_bin_runs_moments(params, l::Integer, n::Integer;
                                     mode::String="length_ge", phase_offset::Int=0,
                                     init_probs=nothing)

Exact analytical moments `(mean, var, std, count)` for binary run statistics of threshold `l`
in a cyclostationary (period-`P` Markov) sequence of length `n`, where `params` is returned by
[`estimate_periodic_markov_params`](@ref).
"""
function periodic_markov_bin_runs_moments(
    params, l::Integer, n::Integer;
    mode::String="length_ge", phase_offset::Int=0, init_probs=nothing
)
    l >= 1 || throw(ArgumentError("Run threshold l must be >= 1, got $l"))
    n >= 0 || throw(ArgumentError("Sequence length n must be >= 0, got $n"))
    if n == 0 || l > n
        return (mean = 0.0, var = 0.0, std = 0.0, count = 1.0)
    end
    v0, ls0 = _periodic_bin_runs_eval_log_M(
        params, Int(l), Int(n), 0.0, 2;
        mode=mode, phase_offset=phase_offset, init_probs=init_probs
    )
    c0_z = Float64(TaylorSeries.getcoeff(v0, 0))
    log_zn = (isfinite(ls0) && c0_z > 0.0) ? (ls0 + log(c0_z)) : -Inf
    cgf0 = _extract_cgf_from_taylor(v0, ls0, log_zn)
    return (mean = cgf0.K1, var = cgf0.K2, std = sqrt(max(0.0, cgf0.K2)), count = exp(log_zn))
end

"""
    periodic_markov_bin_runs_saddlepoint_pval(params, l::Integer, x_obs::Real, n::Integer;
                                              mode::String="length_ge", phase_offset::Int=0,
                                              init_probs=nothing, tail::Symbol=:upper)

Exact saddle-point / large-deviation tail probability and Cramér–Legendre bounds for binary run
statistics under a cyclostationary (period-`P` Markov) null in ``O(P l^3 + l^3 \\log(n/P))`` time.
"""
function periodic_markov_bin_runs_saddlepoint_pval(
    params, l::Integer, x_obs::Real, n::Integer;
    mode::String="length_ge", phase_offset::Int=0, init_probs=nothing, tail::Symbol=:upper
)
    l >= 1 || throw(ArgumentError("Run threshold l must be >= 1, got $l"))
    n >= 0 || throw(ArgumentError("Sequence length n must be >= 0, got $n"))
    if n == 0 || l > n
        x = Float64(x_obs)
        p_up = x <= 0.0 ? 1.0 : 0.0
        p_lo = x >= 0.0 ? 1.0 : 0.0
        p_out = tail == :upper ? p_up : (tail == :lower ? p_lo : min(1.0, 2.0 * min(p_up, p_lo)))
        return (
            p_value = p_out, log_p_value = p_out > 0 ? log(p_out) : -Inf,
            chernoff_bound = p_out, rate_function = p_out == 0 ? Inf : 0.0,
            local_prob = x == 0.0 ? 1.0 : 0.0, theta_hat = 0.0,
            mean = 0.0, var = 0.0, std = 0.0, z_score = 0.0,
            p_gaussian = p_out, converged = true
        )
    end
    l_int = Int(l); n_int = Int(n)
    v0, ls0 = _periodic_bin_runs_eval_log_M(
        params, l_int, n_int, 0.0, 2;
        mode=mode, phase_offset=phase_offset, init_probs=init_probs
    )
    c0_z = Float64(TaylorSeries.getcoeff(v0, 0))
    log_zn = (isfinite(ls0) && c0_z > 0.0) ? (ls0 + log(c0_z)) : -Inf

    cgf_fn = function (th::Float64)
        ord = th == 0.0 ? 3 : 2
        vt, lst = _periodic_bin_runs_eval_log_M(
            params, l_int, n_int, th, ord;
            mode=mode, phase_offset=phase_offset, init_probs=init_probs
        )
        return _extract_cgf_from_taylor(vt, lst, log_zn)
    end

    return _saddlepoint_from_cgf(cgf_fn, x_obs; tail=tail, discrete=true)
end


"""
    saddlepoint_pval_from_cgf(cgf_fn::Function, x_obs::Real;
                              tail::Symbol=:upper, discrete::Bool=true)

Compute saddle-point / Lugannani–Rice tail probabilities and Cramér–Legendre large-deviation
bounds from an arbitrary cumulant generating function evaluator `cgf_fn(theta)` returning
`(K, K1, K2, K3)` (or any NamedTuple with fields `K`, `K1`, `K2`, `K3`). Useful for exact
saddle-point inference on sums of independent segments (where ``K_{\\text{tot}}(\\theta) = \\sum_j K_j(\\theta)``).
"""
function saddlepoint_pval_from_cgf(
    cgf_fn::Function,
    x_obs::Real;
    tail::Symbol=:upper,
    discrete::Bool=true
)
    return _saddlepoint_from_cgf(cgf_fn, x_obs; tail=tail, discrete=discrete)
end


# Internal KMP helpers for arbitrary-pattern saddlepoint transfer matrix
function _ac_kmp_lps(pattern::AbstractVector{<:Integer})
    k = length(pattern)
    lps = zeros(Int, k)
    len = 0
    i = 2
    while i <= k
        if pattern[i] == pattern[len + 1]
            len += 1
            lps[i] = len
            i += 1
        elseif len != 0
            len = lps[len]
        else
            lps[i] = 0
            i += 1
        end
    end
    return lps
end

function _ac_kmp_next_len(pattern::AbstractVector{<:Integer}, lps::Vector{Int}, cur_len::Int, sym::Integer)
    len = cur_len
    k = length(pattern)
    while len > 0 && (len == k || sym != pattern[len + 1])
        len = lps[len]
    end
    if sym == pattern[len + 1]
        len += 1
    end
    return len
end

"""
    pattern_markov_automaton(P::AbstractMatrix{<:Real}, pattern::AbstractVector{<:Integer};
                             overlapping::Bool=true, init_dist=nothing)

Construct the exact KMP–Markov transfer matrix `(T, mark_matrix, init_dist, final_vec)`
counting occurrences of `pattern` (over integer alphabet `1:size(P, 1)`) in a 1st-order Markov
chain with transition matrix `P`.
"""
function pattern_markov_automaton(
    P::AbstractMatrix{<:Real},
    pattern::AbstractVector{<:Integer};
    overlapping::Bool=true,
    init_dist=nothing
)
    m = size(P, 1)
    size(P, 2) == m || throw(ArgumentError("Transition matrix P must be square"))
    k = length(pattern)
    k >= 1 || throw(ArgumentError("Pattern must be non-empty"))
    p0 = init_dist === nothing ? _stationary_dist(P) : Float64.(init_dist)

    if k == 1
        p_sym = Int(pattern[1])
        m_aug = m + 1
        T_aug = zeros(Float64, m_aug, m_aug)
        M_aug = zeros(Float64, m_aug, m_aug)
        T_aug[1, 2:end] .= p0
        M_aug[1, 1 + p_sym] = 1.0
        T_aug[2:end, 2:end] .= Float64.(P)
        M_aug[2:end, 1 + p_sym] .= 1.0
        e1 = zeros(Float64, m_aug); e1[1] = 1.0
        return (T = T_aug, mark_matrix = M_aug, init_dist = e1, final_vec = ones(Float64, m_aug))
    end

    lps = _ac_kmp_lps(pattern)
    n_states = 1 + m + (k - 1)
    T_aug = zeros(Float64, n_states, n_states)
    M_aug = zeros(Float64, n_states, n_states)

    for s in 1:m
        nl = (s == pattern[1]) ? 1 : 0
        nxt = nl == 0 ? (1 + s) : (1 + m + nl)
        T_aug[1, nxt] += p0[s]
    end

    for last_s in 1:m
        st = 1 + last_s
        for next_s in 1:m
            p_tr = Float64(P[last_s, next_s])
            p_tr == 0.0 && continue
            nl = _ac_kmp_next_len(pattern, lps, 0, next_s)
            nxt = nl == 0 ? (1 + next_s) : (1 + m + nl)
            T_aug[st, nxt] += p_tr
        end
    end

    for r in 1:(k - 1)
        st = 1 + m + r
        last_s = Int(pattern[r])
        for next_s in 1:m
            p_tr = Float64(P[last_s, next_s])
            p_tr == 0.0 && continue
            nl = _ac_kmp_next_len(pattern, lps, r, next_s)
            if nl == k
                nl_after = overlapping ? lps[k] : 0
                nxt = nl_after == 0 ? (1 + next_s) : (1 + m + nl_after)
                T_aug[st, nxt] += p_tr
                M_aug[st, nxt] = 1.0
            else
                nxt = nl == 0 ? (1 + next_s) : (1 + m + nl)
                T_aug[st, nxt] += p_tr
            end
        end
    end

    e1 = zeros(Float64, n_states); e1[1] = 1.0
    return (T = T_aug, mark_matrix = M_aug, init_dist = e1, final_vec = ones(Float64, n_states))
end

"""
    pattern_saddlepoint_pval(pattern::AbstractVector{<:Integer}, probs_or_P,
                             k_obs::Real, n::Integer;
                             overlapping::Bool=true, init_dist=nothing, tail::Symbol=:upper)

Compute exact saddle-point / large-deviation tail probability for occurrences of `pattern` in a
sequence of length `n` under either an i.i.d. letter-probability vector `probs::AbstractVector`
or a 1st-order Markov transition matrix `P::AbstractMatrix` in ``O((m+k)^3 \\log n)`` time.
"""
function pattern_saddlepoint_pval(
    pattern::AbstractVector{<:Integer},
    probs::AbstractVector{<:Real},
    k_obs::Real,
    n::Integer;
    overlapping::Bool=true,
    init_dist=nothing,
    tail::Symbol=:upper
)
    m = length(probs)
    pf = Float64.(probs)
    P = repeat(pf', m, 1)
    return pattern_saddlepoint_pval(
        pattern, P, k_obs, n;
        overlapping=overlapping, init_dist=(init_dist === nothing ? pf : init_dist), tail=tail
    )
end

function pattern_saddlepoint_pval(
    pattern::AbstractVector{<:Integer},
    P::AbstractMatrix{<:Real},
    k_obs::Real,
    n::Integer;
    overlapping::Bool=true,
    init_dist=nothing,
    tail::Symbol=:upper
)
    n >= 0 || throw(ArgumentError("Sequence length n must be >= 0, got $n"))
    if n < length(pattern)
        x = Float64(k_obs)
        p_up = x <= 0.0 ? 1.0 : 0.0
        p_lo = x >= 0.0 ? 1.0 : 0.0
        p_out = tail == :upper ? p_up : (tail == :lower ? p_lo : min(1.0, 2.0 * min(p_up, p_lo)))
        return (
            p_value = p_out, log_p_value = p_out > 0 ? log(p_out) : -Inf,
            chernoff_bound = p_out, rate_function = p_out == 0 ? Inf : 0.0,
            local_prob = x == 0.0 ? 1.0 : 0.0, theta_hat = 0.0,
            mean = 0.0, var = 0.0, std = 0.0, z_score = 0.0,
            p_gaussian = p_out, converged = true
        )
    end
    aut = pattern_markov_automaton(P, pattern; overlapping=overlapping, init_dist=init_dist)
    return transfer_matrix_saddlepoint_pval(
        aut.T, aut.mark_matrix, k_obs, n;
        init_dist=aut.init_dist, final_vec=aut.final_vec, tail=tail, discrete=true
    )
end

