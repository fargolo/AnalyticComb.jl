using AnalyticComb
using Test

@testset "AnalyticComb.jl" begin

    @testset "Words" begin
       
        # Binary words with distance constraints
        ## 4 occurences in a 10-letter word separated by maximum distance of 2 
        @test bin_words_with_k_occurences_constr(4,10,2) == 45

        @test words_without_k_run(3,10) == 504

        binary_double_results = map(i->bin_words_runs_prob(i,200),3:12)
             
        # Check if any of the results presents error > 0.01
        @test sum(binary_double_results - map(x-> round(x;digits=3),
            [6.5494e-8,0.00070,0.03397,0.16602,0.25741,0.22352,0.14594,0.08292,0.04402,0.02260]) .< 0.01) != 0
        
    end
    
    @testset "PartComps" begin

        
        @test restricted_sum_part(99,[1,5,10,25]) == 213 

        z = SymPy.symbols("z")

        integers = collect(SymPy.series(I_gf(),z,0,10),z) 
        @test integers.coeff(z,3) == 1

        A000041 = [1, 2, 3, 5, 7, 11, 15, 22, 30, 42]
        part_asym_diffs = (map(x -> partitions_asym(x),collect(1:10)) - A000041) ./ A000041 
        @test !(0 in (part_asym_diffs .< 1))

        @test fixed_size_comps(10,3) == 36
        @test fixed_size_comps_asym(10,3) == 50


    end

    @testset "BGF Moments and Marked Runs" begin
        # Example III.5 (Flajolet & Sedgewick, p. 167): Number of summands in integer compositions
        # C(z, u) = (1 - z) / (1 - z*(u + 1)); for n=10: count=2^9=512, mean=(n+1)/2=5.5, var=(n-1)/4=2.25, std=1.5
        comp_mom = bgf_moments((z, u) -> (1 - z) / (1 - z * (u + 1)), 10)
        @test isapprox(comp_mom.count, 512.0; atol=1e-9)
        @test isapprox(comp_mom.mean, 5.5; atol=1e-9)
        @test isapprox(comp_mom.var, 2.25; atol=1e-9)
        @test isapprox(comp_mom.std, 1.5; atol=1e-9)

        # SymPy overload of bgf_moments on marked SEQ(I_gf(), u)
        z, u = SymPy.symbols("z u")
        comp_sym_bgf = SEQ(z / (1 - z), u)
        comp_sym_mom = bgf_moments(comp_sym_bgf, 10; z=z, u=u)
        @test isapprox(comp_sym_mom.mean, 5.5; atol=1e-9)
        @test isapprox(comp_sym_mom.var, 2.25; atol=1e-9)

        # Verify weighted_bin_runs_bgf at u=0 recovers weighted_bin_runs_prob (probability of 0 runs >= l)
        p, q, l, n = 0.4, 0.6, 3, 8
        z_tay = AnalyticComb.TaylorSeries.Taylor1(Float64, n)
        prob_zero_runs = AnalyticComb.TaylorSeries.getcoeff(weighted_bin_runs_bgf(p, q, l, z_tay, 0.0; mode="count_ge"), n)
        @test isapprox(prob_zero_runs, weighted_bin_runs_prob(p, q, l, n); atol=1e-12)

        # Brute-force verification of all 4 modes of weighted_bin_runs_moments against exact enumeration over {0,1}^n
        exact_count_ge = 0.0
        exact_count_ge_sq = 0.0
        exact_len_ge = 0.0
        exact_len_ge_sq = 0.0
        exact_count_eq = 0.0
        exact_count_eq_sq = 0.0
        exact_double_ge = 0.0
        exact_double_ge_sq = 0.0

        for mask in 0:(2^n - 1)
            bits = [(mask >> k) & 1 for k in 0:(n - 1)]
            k1 = count(==(1), bits)
            w = (p^k1) * (q^(n - k1))

            # Extract maximal runs
            runs_1 = Int[]
            runs_all = Int[]
            cur_val = bits[1]
            cur_len = 1
            for idx in 2:n
                if bits[idx] == cur_val
                    cur_len += 1
                else
                    push!(runs_all, cur_len)
                    cur_val == 1 && push!(runs_1, cur_len)
                    cur_val = bits[idx]
                    cur_len = 1
                end
            end
            push!(runs_all, cur_len)
            cur_val == 1 && push!(runs_1, cur_len)

            c_ge = count(r -> r >= l, runs_1)
            l_ge = sum(r for r in runs_1 if r >= l; init=0)
            c_eq = count(r -> r == l, runs_1)
            d_ge = count(r -> r >= l, runs_all)

            exact_count_ge += w * c_ge
            exact_count_ge_sq += w * c_ge^2
            exact_len_ge += w * l_ge
            exact_len_ge_sq += w * l_ge^2
            exact_count_eq += w * c_eq
            exact_count_eq_sq += w * c_eq^2
            exact_double_ge += w * d_ge
            exact_double_ge_sq += w * d_ge^2
        end

        m_cge = weighted_bin_runs_moments(p, q, l, n; mode="count_ge")
        @test isapprox(m_cge.mean, exact_count_ge; atol=1e-10)
        @test isapprox(m_cge.var, exact_count_ge_sq - exact_count_ge^2; atol=1e-10)

        m_lge = weighted_bin_runs_moments(p, q, l, n; mode="length_ge")
        @test isapprox(m_lge.mean, exact_len_ge; atol=1e-10)
        @test isapprox(m_lge.var, exact_len_ge_sq - exact_len_ge^2; atol=1e-10)

        m_ceq = weighted_bin_runs_moments(p, q, l, n; mode="count_eq")
        @test isapprox(m_ceq.mean, exact_count_eq; atol=1e-10)
        @test isapprox(m_ceq.var, exact_count_eq_sq - exact_count_eq^2; atol=1e-10)

        m_dge = weighted_bin_runs_moments(p, q, l, n; mode="double_count_ge")
        @test isapprox(m_dge.mean, exact_double_ge; atol=1e-10)
        @test isapprox(m_dge.var, exact_double_ge_sq - exact_double_ge^2; atol=1e-10)
    end

    @testset "Markov Binary Runs (Phase 1.1)" begin
        p00, p01, p10, p11 = 0.7, 0.3, 0.2, 0.8
        p_stat = p01 / (p01 + p10)
        q_stat = 1.0 - p_stat
        l, n = 3, 7

        # Brute-force enumeration over all 2^n binary words with 1st-order Markov weights
        ex_cge = 0.0; ex_cge2 = 0.0
        ex_lge = 0.0; ex_lge2 = 0.0
        ex_ceq = 0.0; ex_ceq2 = 0.0
        ex_dge = 0.0; ex_dge2 = 0.0
        ex_no_run = 0.0

        for mask in 0:(2^n - 1)
            bits = [(mask >> k) & 1 for k in 0:(n - 1)]
            w = bits[1] == 1 ? p_stat : q_stat
            for idx in 1:(n - 1)
                a, b = bits[idx], bits[idx + 1]
                w *= (a == 0 ? (b == 0 ? p00 : p01) : (b == 0 ? p10 : p11))
            end

            runs_1 = Int[]
            runs_all = Int[]
            cur_val = bits[1]
            cur_len = 1
            for idx in 2:n
                if bits[idx] == cur_val
                    cur_len += 1
                else
                    push!(runs_all, cur_len)
                    cur_val == 1 && push!(runs_1, cur_len)
                    cur_val = bits[idx]
                    cur_len = 1
                end
            end
            push!(runs_all, cur_len)
            cur_val == 1 && push!(runs_1, cur_len)

            c_ge = count(r -> r >= l, runs_1)
            l_ge = sum(r for r in runs_1 if r >= l; init=0)
            c_eq = count(r -> r == l, runs_1)
            d_ge = count(r -> r >= l, runs_all)

            ex_cge += w * c_ge; ex_cge2 += w * c_ge^2
            ex_lge += w * l_ge; ex_lge2 += w * l_ge^2
            ex_ceq += w * c_eq; ex_ceq2 += w * c_eq^2
            ex_dge += w * d_ge; ex_dge2 += w * d_ge^2
            c_ge == 0 && (ex_no_run += w)
        end

        mc = markov_bin_runs_moments(p00, p01, p10, p11, l, n; mode="count_ge")
        @test isapprox(mc.mean, ex_cge; atol=1e-10)
        @test isapprox(mc.var, ex_cge2 - ex_cge^2; atol=1e-10)

        ml = markov_bin_runs_moments(p00, p01, p10, p11, l, n; mode="length_ge")
        @test isapprox(ml.mean, ex_lge; atol=1e-10)
        @test isapprox(ml.var, ex_lge2 - ex_lge^2; atol=1e-10)

        me = markov_bin_runs_moments(p00, p01, p10, p11, l, n; mode="count_eq")
        @test isapprox(me.mean, ex_ceq; atol=1e-10)
        @test isapprox(me.var, ex_ceq2 - ex_ceq^2; atol=1e-10)

        md = markov_bin_runs_moments(p00, p01, p10, p11, l, n; mode="double_count_ge")
        @test isapprox(md.mean, ex_dge; atol=1e-10)
        @test isapprox(md.var, ex_dge2 - ex_dge^2; atol=1e-10)

        @test isapprox(markov_bin_runs_prob(p00, p01, p10, p11, l, n), ex_no_run; atol=1e-10)
        @test isapprox(markov_bin_runs_pval(p00, p01, p10, p11, l, n), 1.0 - ex_no_run; atol=1e-10)

        # Reduction to i.i.d. Bernoulli when p01 = p11 = p
        p_iid, q_iid = 0.35, 0.65
        m_mkv_iid = markov_bin_runs_moments(q_iid, p_iid, q_iid, p_iid, 3, 12; mode="length_ge")
        m_ber_iid = weighted_bin_runs_moments(p_iid, q_iid, 3, 12; mode="length_ge")
        @test isapprox(m_mkv_iid.mean, m_ber_iid.mean; atol=1e-10)
        @test isapprox(m_mkv_iid.var, m_ber_iid.var; atol=1e-10)
        @test isapprox(markov_bin_runs_prob(q_iid, p_iid, q_iid, p_iid, 3, 12),
                       weighted_bin_runs_prob(p_iid, q_iid, 3, 12); atol=1e-10)

        est = estimate_markov_params([0, 0, 1, 1, 1, 0, 1, 0])
        @test isapprox(est.p00 + est.p01, 1.0; atol=1e-12)
        @test isapprox(est.p10 + est.p11, 1.0; atol=1e-12)
    end

    @testset "Autocorrelation & Pattern BGFs (Phase 1.2)" begin
        # Note III.39 example: pattern ababa, gamma(z) = 1 + pa*pb*z^2 + (pa*pb)^2*z^4
        probs_ab = Dict('a' => 0.3, 'b' => 0.7)
        z_sym = SymPy.symbols("z")
        g_ababa = autocorrelation_poly(['a', 'b', 'a', 'b', 'a'], probs_ab, z_sym)
        @test isapprox(Float64(SymPy.subs(g_ababa, z_sym => 0.5)),
                       1.0 + 0.21 * 0.25 + (0.21^2) * (0.5^4); atol=1e-12)

        # Brute-force over {1, 2, 3}^6 for self-overlapping pattern [1, 2, 1]
        probs3 = [0.2, 0.5, 0.3]
        pat = [1, 2, 1]
        n = 6
        ex_ov1 = 0.0; ex_ov2 = 0.0
        ex_nov1 = 0.0; ex_nov2 = 0.0
        p_ge = zeros(Float64, 4) # P(X >= 0, 1, 2, 3)

        function _enum_words(len, r)
            words = Vector{Vector{Int}}()
            cur = ones(Int, len)
            function rec(pos)
                if pos > len
                    push!(words, copy(cur))
                    return
                end
                for sym in 1:r
                    cur[pos] = sym
                    rec(pos + 1)
                end
            end
            rec(1)
            return words
        end

        for w_seq in _enum_words(n, 3)
            wt = prod(probs3[s] for s in w_seq)
            c_ov = 0
            for i in 1:(n - length(pat) + 1)
                w_seq[i:(i + length(pat) - 1)] == pat && (c_ov += 1)
            end
            c_nov = 0
            idx = 1
            while idx <= n - length(pat) + 1
                if w_seq[idx:(idx + length(pat) - 1)] == pat
                    c_nov += 1
                    idx += length(pat)
                else
                    idx += 1
                end
            end
            ex_ov1 += wt * c_ov; ex_ov2 += wt * c_ov^2
            ex_nov1 += wt * c_nov; ex_nov2 += wt * c_nov^2
            for k_th in 0:3
                c_ov >= k_th && (p_ge[k_th + 1] += wt)
            end
        end

        m_ov = pattern_occurrences_moments(pat, probs3, n; overlapping=true)
        @test isapprox(m_ov.mean, ex_ov1; atol=1e-10)
        @test isapprox(m_ov.var, ex_ov2 - ex_ov1^2; atol=1e-10)

        m_nov = pattern_occurrences_moments(pat, probs3, n; overlapping=false)
        @test isapprox(m_nov.mean, ex_nov1; atol=1e-10)
        @test isapprox(m_nov.var, ex_nov2 - ex_nov1^2; atol=1e-10)

        @test isapprox(pattern_waiting_prob(pat, probs3, n), 1.0 - p_ge[2]; atol=1e-10)
        @test isapprox(pattern_pval(pat, probs3, 1, n), p_ge[2]; atol=1e-10)
        @test isapprox(pattern_pval(pat, probs3, 2, n), p_ge[3]; atol=1e-10)
        @test isapprox(pattern_pval(pat, probs3, 3, n), p_ge[4]; atol=1e-10)
    end

    @testset "Transfer Matrices, Graphs & Random Mappings (Phase 1.3)" begin
        # 2-state Markov chain marking 1->1 transitions (both short n=8 and binary-exp n=100)
        T2 = [0.7 0.3; 0.25 0.75]
        M2 = [0.0 0.0; 0.0 1.0]
        m_tm8 = transfer_matrix_moments(T2, M2, 8)
        @test isapprox(m_tm8.count, 1.0; atol=1e-10)
        # Expected 1->1 transitions per step is pi_2 * T_{2,2}
        pi2 = 0.3 / (0.3 + 0.25)
        @test isapprox(m_tm8.mean, 8.0 * pi2 * 0.75; atol=1e-10)

        m_tm100 = transfer_matrix_moments(T2, M2, 100)
        @test isapprox(m_tm100.count, 1.0; atol=1e-10)
        @test isapprox(m_tm100.mean, 100.0 * pi2 * 0.75; atol=1e-9)
        @test m_tm100.var > 0.0

        # Symbolic & Taylor1 transfer_matrix_gf
        z_s, u_s = SymPy.symbols("z u")
        gf_sym = transfer_matrix_gf(T2, z_s; mark_matrix=M2, u=u_s)
        @test isapprox(Float64(SymPy.subs(SymPy.subs(gf_sym, z_s => 0.2), u_s => 1.0)), 1.0 / (1.0 - 0.2); atol=1e-10)
        z_t = AnalyticComb.TaylorSeries.Taylor1(Float64, 5)
        gf_tay = transfer_matrix_gf(T2, z_t; mark_matrix=M2, u=1.0)
        @test all(k -> isapprox(AnalyticComb.TaylorSeries.getcoeff(gf_tay, k), 1.0; atol=1e-10), 0:5)

        # Golden-mean shift adjacency matrix A = [1 1; 1 0]: det(I - z A) = 1 - z - z^2
        A_fib = [1 1; 1 0]
        @test graph_walks_count(A_fib, 4; source=1, target=1) == 5
        @test graph_walks_count(A_fib, 3) == 8
        @test graph_walks_count(A_fib, 4) == 13
        cw = graph_closed_walks_gf(A_fib, 5)
        @test cw.closed_walks == [1.0, 3.0, 4.0, 7.0, 11.0] # Lucas numbers
        @test isapprox(cw.zeta_inv_coeffs, [1.0, -1.0, -1.0]; atol=1e-10)
        @test isapprox(cw.spectral_radius, (1 + sqrt(5)) / 2; atol=1e-10)

        # Random mappings: brute force n=3 (27 mappings) and n=4 (256 mappings)
        rm3 = random_mapping_moments(3)
        @test isapprox(rm3.expected_cyclic_nodes, 17.0 / 9.0; atol=1e-12)
        rm2 = random_mapping_moments(2)
        @test isapprox(rm2.expected_cyclic_nodes, 1.5; atol=1e-12)
        @test isapprox(rm2.expected_components, 1.25; atol=1e-12)
        @test isapprox(rm2.prob_connected, 0.75; atol=1e-12)
        # Flajolet & Sedgewick p. 463 (n=100: ~2.97 components, ~12.20 cyclic nodes)
        rm100 = random_mapping_moments(100)
        @test isapprox(rm100.expected_components, 2.97; atol=0.05)
        @test isapprox(rm100.expected_cyclic_nodes, 12.20; atol=0.05)
    end

    @testset "Dominant Singularities (Phase 1.4)" begin
        z0_fib = dominant_pole(z -> 1.0 - z - z^2)
        @test isapprox(z0_fib, (sqrt(5) - 1.0) / 2.0; atol=1e-11)

        rp1 = runs_dominant_pole(0.5, 0.5, 4)
        rp2 = runs_dominant_pole(0.8, 0.2, 4)
        rp3 = runs_dominant_pole(0.95, 0.05, 4)
        # Higher run probability p => faster decay of run-avoidance (larger z0, smaller growth_rate)
        # and smaller coherent persistence pole gap (1/p - 1 -> 0)
        @test 1.0 < rp1.z0 < rp2.z0 < rp3.z0
        @test rp1.growth_rate > rp2.growth_rate > rp3.growth_rate > 0.0
        @test rp1.persistence_gap > rp2.persistence_gap > rp3.persistence_gap > 0.0

        # Markov pole matches Bernoulli pole when p01 = p11 = p
        mp_iid = markov_dominant_pole(0.2, 0.8, 0.2, 0.8, 4)
        @test isapprox(mp_iid.z0, rp2.z0; atol=1e-11)

        # Increasing Markov persistence p11 shrinks persistence_gap toward 0 and increases run-avoidance z0
        mp_low = markov_dominant_pole(0.7, 0.3, 0.6, 0.4, 4)
        mp_high = markov_dominant_pole(0.7, 0.3, 0.05, 0.95, 4)
        @test 1.0 < mp_low.z0 < mp_high.z0
        @test mp_low.persistence_gap > mp_high.persistence_gap > 0.0
    end

    @testset "Saddle-Point Large Deviations & Run Automata (Phase 2.0)" begin
        # 1. Binary run automaton matches BGF moments to machine precision across all 4 modes & l=1..4
        p00, p01, p10, p11 = 0.72, 0.28, 0.22, 0.78
        for l_test in (1, 2, 3, 4)
            for mode in ("count_ge", "length_ge", "count_eq", "double_count_ge")
                n_cmp = 14
                aut = markov_bin_runs_automaton(p00, p01, p10, p11, l_test; mode=mode)
                m_aut = transfer_matrix_moments(aut.T, aut.mark_matrix, n_cmp;
                                                init_dist=aut.init_dist, final_vec=aut.final_vec)
                m_bgf = markov_bin_runs_moments(p00, p01, p10, p11, l_test, n_cmp; mode=mode)
                @test isapprox(m_aut.mean, m_bgf.mean; atol=1e-10)
                @test isapprox(m_aut.var, m_bgf.var; atol=1e-10)
            end
        end

        # 2. Fast O(l^3 log n) scaling for huge n = 1_000_000
        m_huge = markov_bin_runs_moments(p00, p01, p10, p11, 3, 1_000_000; mode="length_ge")
        @test isfinite(m_huge.mean) && m_huge.mean > 100_000.0
        @test isfinite(m_huge.var) && m_huge.var > 0.0

        # 3. Exact Binomial tail accuracy: T = [q p; q p], M = [0 1; 0 1], n = 80, p = 0.15
        p_b, q_b, n_b = 0.15, 0.85, 80
        T_bin = [q_b p_b; q_b p_b]
        M_bin = [0.0 1.0; 0.0 1.0]
        # Exact binomial upper tail P(Bin(80, 0.15) >= k) for deep tail k = 28 (Z ~ 5.0)
        k_deep = 28
        exact_bin_tail = sum(binomial(BigInt(n_b), BigInt(j)) * (BigFloat(p_b)^j) * (BigFloat(q_b)^(n_b - j)) for j in k_deep:n_b)
        sp_bin = transfer_matrix_saddlepoint_pval(T_bin, M_bin, k_deep, n_b; init_dist=[q_b, p_b], tail=:upper)
        @test sp_bin.converged
        @test sp_bin.chernoff_bound >= Float64(exact_bin_tail) # Chernoff is a guaranteed upper bound!
        @test abs(sp_bin.p_value - Float64(exact_bin_tail)) / Float64(exact_bin_tail) < 0.05
        # Verify saddlepoint is vastly more accurate than Gaussian in deep skewed tail
        @test abs(log(sp_bin.p_value) - log(Float64(exact_bin_tail))) < 0.1 * abs(log(sp_bin.p_gaussian) - log(Float64(exact_bin_tail)))

        # Lower tail check P(Bin(80, 0.15) <= 4)
        k_low = 4
        exact_bin_low = sum(binomial(BigInt(n_b), BigInt(j)) * (BigFloat(p_b)^j) * (BigFloat(q_b)^(n_b - j)) for j in 0:k_low)
        sp_low = transfer_matrix_saddlepoint_pval(T_bin, M_bin, k_low, n_b; init_dist=[q_b, p_b], tail=:lower)
        @test abs(sp_low.p_value - Float64(exact_bin_low)) / Float64(exact_bin_low) < 0.06

        # 4. Compare pattern_saddlepoint_pval against exact pattern_pval for self-overlapping pattern [1, 2, 1]
        probs3 = [0.25, 0.45, 0.30]
        pat = [1, 2, 1]
        n_pat = 60
        for k_obs in (4, 6, 8)
            p_ex = pattern_pval(pat, probs3, k_obs, n_pat; overlapping=true)
            sp_pat = pattern_saddlepoint_pval(pat, probs3, k_obs, n_pat; overlapping=true, tail=:upper)
            @test sp_pat.converged
            @test sp_pat.chernoff_bound >= p_ex * 0.999
            @test abs(sp_pat.p_value - p_ex) / max(p_ex, 1e-12) < 0.15
        end

        # 5. Deep-tail log_p_value stability for huge n = 100_000 (where Float64 p-value underflows)
        sp_huge = markov_bin_runs_saddlepoint_pval(0.8, 0.2, 0.5, 0.5, 3, 30_000, 100_000; mode="length_ge")
        @test sp_huge.converged
        @test isfinite(sp_huge.log_p_value) && sp_huge.log_p_value < -700.0
        @test sp_huge.rate_function > 700.0

        # 6. Support boundary & near-mean continuity
        sp_mean = markov_bin_runs_saddlepoint_pval(0.7, 0.3, 0.3, 0.7, 3, m_huge.mean * 0.0 + 10.0, 50; mode="length_ge")
        @test 0.0 <= sp_mean.p_value <= 1.0
        sp_beyond = markov_bin_runs_saddlepoint_pval(0.7, 0.3, 0.3, 0.7, 3, 55, 50; mode="length_ge")
        @test sp_beyond.p_value == 0.0
    end

    @testset "Cyclostationary Periodic-Markov Chains (Phase 2.0)" begin
        # Brute-force verification of period P=3 Markov binary runs on n=7 across ALL 4 modes
        per_params = (
            period = 3,
            p00 = [0.80, 0.50, 0.65],
            p01 = [0.20, 0.50, 0.35],
            p10 = [0.40, 0.15, 0.30],
            p11 = [0.60, 0.85, 0.70],
            p_stat = Float64[],
            q_stat = Float64[]
        )
        # Compute exact periodic stationary distribution via monodromy C = P1 * P2 * P3
        C_mono = [0.80 0.20; 0.40 0.60] * [0.50 0.50; 0.15 0.85] * [0.65 0.35; 0.30 0.70]
        pi1 = AnalyticComb._stationary_dist(C_mono)
        pi2 = vec(pi1' * [0.80 0.20; 0.40 0.60])
        pi3 = vec(pi2' * [0.50 0.50; 0.15 0.85])
        params3 = (
            period = 3,
            p00 = per_params.p00, p01 = per_params.p01,
            p10 = per_params.p10, p11 = per_params.p11,
            q_stat = [pi1[1], pi2[1], pi3[1]],
            p_stat = [pi1[2], pi2[2], pi3[2]],
            monodromy = C_mono
        )

        l_p, n_p = 2, 7
        for ph_off in (0, 1, 2)
            r1 = mod1(1 + ph_off, 3)
            ex = Dict(m => [0.0, 0.0] for m in ("count_ge", "length_ge", "count_eq", "double_count_ge"))
            for mask in 0:(2^n_p - 1)
                bits = [(mask >> k) & 1 for k in 0:(n_p - 1)]
                w = bits[1] == 1 ? params3.p_stat[r1] : params3.q_stat[r1]
                for t in 1:(n_p - 1)
                    rt = mod1(t + ph_off, 3)
                    a, b = bits[t], bits[t + 1]
                    w *= (a == 0 ? (b == 0 ? params3.p00[rt] : params3.p01[rt]) :
                                   (b == 0 ? params3.p10[rt] : params3.p11[rt]))
                end
                runs_1 = Int[]; runs_all = Int[]
                cv = bits[1]; cl = 1
                for idx in 2:n_p
                    if bits[idx] == cv
                        cl += 1
                    else
                        push!(runs_all, cl); cv == 1 && push!(runs_1, cl)
                        cv = bits[idx]; cl = 1
                    end
                end
                push!(runs_all, cl); cv == 1 && push!(runs_1, cl)
                vals_m = Dict(
                    "count_ge" => count(r -> r >= l_p, runs_1),
                    "length_ge" => sum(r for r in runs_1 if r >= l_p; init=0),
                    "count_eq" => count(r -> r == l_p, runs_1),
                    "double_count_ge" => count(r -> r >= l_p, runs_all)
                )
                for (m, v) in vals_m
                    ex[m][1] += w * v
                    ex[m][2] += w * v * v
                end
            end

            for mode in ("count_ge", "length_ge", "count_eq", "double_count_ge")
                pm = periodic_markov_bin_runs_moments(params3, l_p, n_p; mode=mode, phase_offset=ph_off)
                @test isapprox(pm.mean, ex[mode][1]; atol=1e-10)
                @test isapprox(pm.var, ex[mode][2] - ex[mode][1]^2; atol=1e-10)
            end
        end

        # Reduction to homogeneous Markov when all phases are identical
        p_hom = (
            period = 4,
            p00 = fill(0.7, 4), p01 = fill(0.3, 4),
            p10 = fill(0.25, 4), p11 = fill(0.75, 4),
            p_stat = fill(0.3 / 0.55, 4), q_stat = fill(0.25 / 0.55, 4),
            monodromy = [0.7 0.3; 0.25 0.75]^4
        )
        mh1 = markov_bin_runs_moments(0.7, 0.3, 0.25, 0.75, 3, 120; mode="length_ge")
        mp1 = periodic_markov_bin_runs_moments(p_hom, 3, 120; mode="length_ge")
        @test isapprox(mh1.mean, mp1.mean; atol=1e-9)
        @test isapprox(mh1.var, mp1.var; atol=1e-9)

        sp_h = markov_bin_runs_saddlepoint_pval(0.7, 0.3, 0.25, 0.75, 3, 75, 120; mode="length_ge")
        sp_p = periodic_markov_bin_runs_saddlepoint_pval(p_hom, 3, 75, 120; mode="length_ge")
        @test isapprox(sp_h.p_value, sp_p.p_value; rtol=1e-7)

        # Estimation & periodic_transfer_matrix_moments check
        cyc_seq = repeat([1, 1, 1, 0, 0, 0], 50)
        est_p = estimate_periodic_markov_params(cyc_seq, 6; laplace=0.5)
        @test est_p.period == 6
        @test est_p.p11[1] > 0.9 && est_p.p00[4] > 0.9
        @test all(r -> isapprox(est_p.p00[r] + est_p.p01[r], 1.0; atol=1e-12), 1:6)
        @test all(r -> isapprox(est_p.p10[r] + est_p.p11[r], 1.0; atol=1e-12), 1:6)
    end
    




end
