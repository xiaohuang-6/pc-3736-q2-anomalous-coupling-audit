#!/usr/bin/env python3
"""Deterministic standalone verifier for PC-3736 Grade-A audit package."""

import copy
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction

ROOT = os.path.dirname(os.path.abspath(__file__))


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def moments(xs):
    n = len(xs)
    m = sum(xs) / n
    m2 = sum((x - m) ** 2 for x in xs) / n
    sd = math.sqrt(m2)
    m3 = sum((x - m) ** 3 for x in xs) / n
    return m, sd, m3 / (sd ** 3)


def verify_archive_audit(audit):
    assert audit["total_rows"] == 32768, "Expected 32768 total rows"
    assert len(audit["shards"]) == 4, "Expected 4 shards"
    expected_v = [20, 40, 80, 160]
    expected_nt = [6, 8, 10, 12]
    all_zc2 = []
    neg_counts = []
    for t, sh in enumerate(audit["shards"]):
        gz = os.path.join(ROOT, "archive", f"results_{t}.json.gz")
        assert sha256_file(gz) == sh["gzip_sha256"], f"gzip sha mismatch shard {t}"
        raw = gzip.open(gz, "rb").read()
        assert hashlib.sha256(raw).hexdigest() == sh["uncompressed_sha256"], f"raw sha mismatch shard {t}"
        d = json.loads(raw.decode("utf-8"))
        rows = d["rows"]
        assert d["pc"] == 3736 and d["task"] == t
        assert len(rows) == 8192
        assert all(len(r) == 10 and all(math.isfinite(x) for x in r) for r in rows)
        assert all(r[0] == expected_v[t] and r[1] == expected_nt[t] for r in rows)
        assert all(0.0 <= r[3] < 0.3 for r in rows), "Expected archive cap b < 0.3"
        assert all(r[6] > 0.0 and r[9] > 0.0 for r in rows)
        zc2 = [(r[8] - r[7]) / r[9] for r in rows]
        mz, sdz, skz = moments(zc2)
        neg = sum(1 for r in rows if r[8] < 0.0)
        assert abs(mz - sh["z_c2"]["mean"]) < 1e-12, f"z_c2 mean mismatch shard {t}"
        assert abs(sdz - sh["z_c2"]["sd"]) < 1e-12, f"z_c2 sd mismatch shard {t}"
        assert abs(skz - sh["z_c2"]["skew"]) < 1e-12, f"z_c2 skew mismatch shard {t}"
        assert neg == sh["neg_c2_count"], f"neg_c2 mismatch shard {t}"
        all_zc2.extend(zc2)
        neg_counts.append(neg)
    mz_all, sdz_all, skz_all = moments(all_zc2)
    assert abs(mz_all - audit["all_z_c2"]["mean"]) < 1e-12
    assert neg_counts == sorted(neg_counts), "Expected neg_c2 to increase monotonically with V"
    assert abs(mz_all / (sdz_all / math.sqrt(len(all_zc2)))) > 9.0, "Expected >9 sigma Studentized skewness bias"
    assert sha256_file(os.path.join(ROOT, "archive", "solve.cpp")) == audit["solve_cpp_sha256"]
    return True


def verify_theorem1(weights):
    # Check exact polynomials p1, p2, p3 on q = 1..8
    for q in range(1, 9):
        p1 = Fraction(q * q * (q * q - 1), 12)
        p2 = Fraction(10 * q ** 4 - q ** 6 - 9 * q * q, 60)
        p3 = Fraction(q ** 6 - 5 * q ** 4 + 4 * q * q, 360)
        assert p1 == weights["p1"][q - 1], f"p1({q}) mismatch"
        assert p2 == weights["p2"][q - 1], f"p2({q}) mismatch"
        assert p3 == weights["p3"][q - 1], f"p3({q}) mismatch"
        assert p1 >= 0
        if q >= 4:
            assert p2 < 0 and p3 > 0
    # Test on synthetic multi-charge vector (n1, n2, n3, n4, n5)
    ns = [Fraction(7, 10), Fraction(1, 5), Fraction(1, 20), Fraction(1, 50), Fraction(1, 100)]
    k2 = sum(ns[q - 1] * q ** 2 for q in range(1, 6))
    k4 = sum(ns[q - 1] * q ** 4 for q in range(1, 6))
    k6 = sum(ns[q - 1] * q ** 6 for q in range(1, 6))
    y = (k4 - k2) / 12
    n2_low = (10 * k4 - k6 - 9 * k2) / 60
    n3_eff = (k6 - 5 * k4 + 4 * k2) / 360
    assert n2_low <= ns[1] <= y
    assert n3_eff >= ns[2] >= 0
    assert Fraction(-k4, 12 * k2) <= Fraction(-1, 12)
    return True


def verify_theorem2(lit):
    dilute_bound = Fraction(-1, 12)
    assert abs(lit["two_flavor_LO_chiPT_degenerate"]["b2"] - (-1.0 / 48.0)) < 1e-15
    assert lit["two_flavor_LO_chiPT_degenerate"]["b2"] > float(dilute_bound)
    # Earlier lattice exclusion: Giusti, Petrarca, Taglienti (PRD 76, 094510 (2007), arXiv:0705.2352)
    gpt = lit["giusti_petrarca_taglienti_2007"]
    assert abs(gpt["b2_equiv"] - (-gpt["Q4con_over_Q2"] / 12.0)) < 1e-15
    assert abs(gpt["b2_equiv_err"] - (gpt["Q4con_over_Q2_err"] / 12.0)) < 1e-15
    assert gpt["Q4con_over_Q2"] + 3.0 * gpt["Q4con_over_Q2_err"] < gpt["dilute_instanton_Q4con_over_Q2"]
    assert gpt["b2_equiv"] - 3.0 * gpt["b2_equiv_err"] > float(dilute_bound)
    # Multi-charge dilute integer gas extension: any non-negative weights give b2 <= -1/12
    ws = [Fraction(3, 5), Fraction(1, 5), Fraction(3, 25), Fraction(2, 25)]
    k2_int = sum(ws[q - 1] * q ** 2 for q in range(1, 5))
    k4_int = sum(ws[q - 1] * q ** 4 for q in range(1, 5))
    assert Fraction(-k4_int, 12 * k2_int) <= dilute_bound
    bb = lit["bonanno_bonati_delia_2021"]
    assert abs(bb["large_N_fit_b2_bar"] - (-0.193)) < 1e-12
    for row in bb["continuum_table"]:
        Nc = row["Nc"]
        assert row["dilute_int_b2"] <= float(dilute_bound) + 1e-15
        assert abs(row["dilute_frac_1overNc_b2"] - (-1.0 / (12.0 * Nc * Nc))) < 1e-15
        assert row["b2"] - 3.0 * row["b2_err"] > float(dilute_bound), f"SU({Nc}) must violate dilute int bound"
    w2_expected = (12.0 * 0.0216 - 1.0 / 9.0) / (4.0 - 1.0 / 9.0)
    assert abs(lit["two_population_Nc3_bound"]["w2_max_central"] - w2_expected) < 1e-12
    assert abs(bb["continuum_table"][0]["max_w2_fraction_if_mixed_with_1overNc"] - w2_expected) < 1e-12
    assert abs(bb["ratio_measured_over_dilute_frac"] - (0.193 * 12.0)) < 1e-12
    return True


def verify_theorem3(thm, poly_coeffs):
    # Check exact polynomial A(l, b) against Bell-polynomial moment computation over Q!
    a1, a2_0, a2_1, a2_2, a3_0, a3_1, a4 = poly_coeffs
    for b in [Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(1)]:
        for l in [Fraction(1, 5), Fraction(1), Fraction(3)]:
            k = {2: l, 4: l * (1 + 3 * b), 6: l * (1 + 15 * b), 8: l * (1 + 63 * b)}
            mu = {0: Fraction(1)}
            for n in range(1, 9):
                mu[n] = sum(Fraction(math.comb(n - 1, j - 1)) * k.get(j, Fraction(0)) * mu[n - j]
                            for j in range(1, n + 1))
            v4 = mu[8] - mu[4] ** 2
            c42 = mu[6] - mu[4] * mu[2]
            v2 = mu[4] - mu[2] ** 2
            c = 6 * mu[2] + 1
            exact = v4 - 2 * c * c42 + c * c * v2
            poly = (a1 * b) * l + (a2_0 + a2_1 * b + a2_2 * b * b) * l ** 2 + (a3_0 + a3_1 * b) * l ** 3 + a4 * l ** 4
            assert exact == poly, f"A(l,b) mismatch at l={l}, b={b}: {exact} != {poly}"
    # Verify exact cubic roots lambda_*(b) and peak SNR/sqrt(Ntot)
    for row in thm["optimal_lambda_table"]:
        b = row["b"]
        ls = row["lambda_star"]
        cubic = (1.0 / 3.0) * ls ** 3 + (0.5 + 1.5 * b) * ls ** 2 - 0.25 * b
        assert abs(cubic) < 1e-12, f"Cubic residual too large at b={b}: {cubic}"
        A_val = (36 * b) * ls + (36 + 396 * b + 306 * b ** 2) * ls ** 2 + (72 + 216 * b) * ls ** 3 + 24 * ls ** 4
        snr_u = 3.0 * b * ls / math.sqrt(A_val)
        assert abs(snr_u - row["peak_snr_over_sqrt_Ntot"]) < 1e-12
    # Verify exact rational selftest vector
    samp = [Fraction(x) for x in [-2, -1, 0, 0, 0, 1, 2, 3, -3, 0, 2, -2]]
    N = Fraction(len(samp))
    m1 = sum(samp) / N
    m2 = sum((x - m1) ** 2 for x in samp) / N
    m3 = sum((x - m1) ** 3 for x in samp) / N
    m4 = sum((x - m1) ** 4 for x in samp) / N
    m6 = sum((x - m1) ** 6 for x in samp) / N
    k2 = N / (N - 1) * m2
    k4 = N ** 2 / ((N - 1) * (N - 2) * (N - 3)) * ((N + 1) * m4 - 3 * (N - 1) * m2 ** 2)
    denom6 = (N - 1) * (N - 2) * (N - 3) * (N - 4) * (N - 5)
    k6 = N ** 2 / denom6 * (
        (N ** 3 + 16 * N ** 2 + 11 * N - 4) * m6
        - 15 * (N - 1) ** 2 * (N + 4) * m4 * m2
        - 10 * (N - 1) * (N ** 2 - N + 4) * m3 ** 2
        + 30 * N * (N - 1) * (N - 2) * m2 ** 3
    )
    st = thm["selftest_exact"]
    assert str(k2) == st["k2_frac"] and str(k4) == st["k4_frac"] and str(k6) == st["k6_frac"]
    assert abs(st["se_2pass_exact"] - math.sqrt(5.0 / 12.0)) < 1e-15
    # Verify raw k4 bias formula on a shifted discrete distribution {0,1} shifted by +2
    mu1 = Fraction(2)
    # Q = 2 + X, X in {-1, +1} equiprobable => k2=1, k3=0, k4=-2
    qs = [Fraction(1), Fraction(3)]
    Eq2 = sum(q ** 2 for q in qs) / 2
    Eq4 = sum(q ** 4 for q in qs) / 2
    assert Eq4 - 3 * Eq2 ** 2 == Fraction(-2) - 2 * mu1 ** 4
    return True


def verify_theorem4(diga):
    t2 = diga["two_loop_Nc3_Nf2"]
    fp, me = 0.093, 0.820
    assert t2["chi_top_tree_massless"] == 0.0
    assert abs(t2["dominance_threshold_chi2_frozen_curv_and_meta"] - me ** 2 / (4 * fp ** 2)) < 1e-12
    assert abs(t2["dominance_threshold_chi2_Vanom0"] - 2 * me ** 2 / (5 * fp ** 2)) < 1e-12
    assert abs(t2["chi1_zero_limit_chi2"] - me ** 2 / (2 * fp ** 2)) < 1e-12
    assert abs(t2["archive_b_max_03_chi2_cap"] - 0.3 * me ** 2 / (2 * fp ** 2)) < 1e-12
    assert t2["archive_b_max_03_chi2_cap"] < t2["dominance_threshold_chi2_frozen_curv_and_meta"]
    # Verify 1910.14052 vacuum parameter consistency
    assert abs(2 * t2["chi1_GeV2"] + 2 * t2["chi2"] * fp ** 2 - me ** 2) < 1e-12
    assert abs(t2["b_frozen_anom"] - t2["Q2_share_frozen_curv"]) < 1e-12
    assert abs(t2["Q2_share_frozen_curv"] - t2["Q2_share_m_eta2"]) < 1e-12
    # Verify App. B finite-difference point AND exact U(1)_A theta-removal invariance in the massless model
    m2, l1, l2, c1, c2, l3 = diga["myriad_1910_appB_check"]["nontrivial_check_m2_l1_l2_c1_c2_l3"]
    s0_sq = -2.0 * (m2 - c1) / (l1 + 2 * l2 + 2 * l3 - c2)
    def V_theta(s, e, a, p, theta):
        p11 = complex(s + a, e + p) / 2.0
        p22 = complex(s - a, e - p) / 2.0
        e_it = complex(math.cos(theta), math.sin(theta))
        tr1 = abs(p11) ** 2 + abs(p22) ** 2
        tr2 = abs(p11) ** 4 + abs(p22) ** 4
        det = e_it * (p11 * p22)
        return m2 * tr1 + l1 * tr2 + l2 * tr1 ** 2 - 2 * c1 * det.real - 2 * c2 * (det * det).real + 2 * l3 * tr1 * det.real
    def V(s, e, a, p):
        return V_theta(s, e, a, p, 0.0)
    # Check V(exp(-i theta/2) Phi; theta) == V(Phi; 0) for nontrivial Phi and theta
    for th in [0.3, 1.1, 2.5]:
        rot = complex(math.cos(-th / 2.0), math.sin(-th / 2.0))
        p11 = rot * complex(0.41, -0.17)
        p22 = rot * complex(0.23, 0.29)
        s_r, e_r = (p11 + p22).real, (p11 + p22).imag
        a_r, p_r = (p11 - p22).real, (p11 - p22).imag
        assert abs(V_theta(s_r, e_r, a_r, p_r, th) - V(0.64, 0.12, 0.18, -0.46)) < 1e-13
    # Verify frozen-condensate curvature K_anom = V_anom''(0) = m_eta0^2 * f_pi^2 / 4 (at l3=0)
    c1_v, c2_v = t2["chi1_GeV2"], t2["chi2"]
    def V_anom(th):
        return -0.5 * c1_v * fp ** 2 * math.cos(th) - 0.125 * c2_v * fp ** 4 * math.cos(2.0 * th)
    h_th = 1e-4
    K_anom_fd = (V_anom(h_th) - 2.0 * V_anom(0.0) + V_anom(-h_th)) / h_th ** 2
    K_anom_exact = 0.25 * me ** 2 * fp ** 2
    assert abs(K_anom_fd - K_anom_exact) / K_anom_exact < 1e-7
    # With small degenerate quark mass (m_pi = 0.135 GeV), minimized tree-level chi_top matches series formula
    mpi = 0.135
    def V_mass_min(th):
        # Exact quadratic minimization of 0.5*mpi^2*fp^2*phi^2 + 0.5*K_anom*(th + 2*phi)^2 (matches small-theta limit)
        # Check by direct 1D golden-section minimization of full cosine potential
        a_lo, a_hi = -1.0, 1.0
        gr = (math.sqrt(5.0) - 1.0) / 2.0
        def f(phi):
            return -mpi ** 2 * fp ** 2 * math.cos(phi) + V_anom(th + 2.0 * phi)
        x1 = a_hi - gr * (a_hi - a_lo)
        x2 = a_lo + gr * (a_hi - a_lo)
        f1, f2 = f(x1), f(x2)
        for _ in range(80):
            if f1 > f2:
                a_lo, x1, f1 = x1, x2, f2
                x2 = a_lo + gr * (a_hi - a_lo)
                f2 = f(x2)
            else:
                a_hi, x2, f2 = x2, x1, f1
                x1 = a_hi - gr * (a_hi - a_lo)
                f1 = f(x1)
        return min(f1, f2)
    h_m = 1e-3
    chi_top_mq = (V_mass_min(h_m) - 2.0 * V_mass_min(0.0) + V_mass_min(-h_m)) / h_m ** 2
    chi_top_series = 0.25 * fp ** 2 * (mpi ** 2 * me ** 2) / (mpi ** 2 + me ** 2)
    assert abs(chi_top_mq - chi_top_series) / chi_top_series < 1e-3
    h = 1e-5
    s0 = math.sqrt(s0_sq)
    for idx, target in [(0, -2 * (m2 - c1)), (1, 2 * c1 + (2 * c2 - l3) * s0_sq), (2, 2 * c1 + (l1 + c2 - l3) * s0_sq), (3, 0.0)]:
        vp, vm, v0 = [s0, 0.0, 0.0, 0.0], [s0, 0.0, 0.0, 0.0], [s0, 0.0, 0.0, 0.0]
        vp[idx] += h
        vm[idx] -= h
        d2 = (V(*vp) - 2 * V(*v0) + V(*vm)) / h ** 2
        assert abs(d2 - target) < 1e-4
    return True


def verify_theorem5(diga):
    t2 = diga["two_loop_Nc3_Nf2"]
    assert abs(t2["kappa1_GeV_m2_at_Lam03"] - 3886.0) / 3886.0 < 1e-3
    assert abs(t2["kappa2_GeV_m8_at_Lam03"] - 1.819e8) / 1.819e8 < 1e-3
    assert abs(t2["M_GeV"] - 0.0953) < 1e-3
    assert abs(t2["chi1_GeV2"] - 0.320) < 1e-3
    assert abs(t2["chi2"] - 1.852) < 1e-3
    assert abs(t2["T_I_over_Lambda"] - 0.71) < 0.01
    assert abs(t2["mu_I_over_Lambda"] - 2.44) < 0.01
    assert t2["alpha_s_at_peak"] > 0.7
    low = diga["low_T_mu_quadratic_expansion"]
    exact_r = 41.0 * math.pi ** 2 / 36.0
    assert abs(low["exact_cT_over_cmu"] - exact_r) < 1e-12
    assert abs(low["ratio_chi1_fd"] - exact_r) < 1e-3
    assert abs(low["ratio_chi2_fd"] - exact_r) < 1e-3
    assert abs(low["cT_chi1_moment"] / low["cmu_chi1_moment"] - exact_r) < 1e-12
    assert abs(low["cT_chi2_moment"] / low["cmu_chi2_moment"] - exact_r) < 1e-12
    assert low["curvature_speedup_chi2_over_chi1"] > 2.0
    # Overlap integral audit: hitopthet 2003.13876 eq 542 vs myriad 1910.14052 eq 212
    expected_ratios = {2: 120.0, 3: 1120.0, 4: 4620.0}
    for row in diga["overlap_integral_audit"]:
        assert row["rel_err_myriad"] < 1e-6
        assert abs(row["ratio_hitopthet_over_exact"] - expected_ratios[row["Nf"]]) < 1e-9
    return True


def verify_sci_touchard(sci):
    def stirling2(n, k):
        return sum(((-1) ** i) * math.comb(k, i) * ((k - i) ** n) for i in range(k + 1)) // math.factorial(k)

    def T_tilde(n, z):
        return sum(math.comb(n, k) * sum(stirling2(k, j) * (z ** j) for j in range(k + 1)) for k in range(n + 1))

    for row in sci["rows"]:
        z = row["Z1_hat"]
        t2, t4, t6 = T_tilde(2, z), T_tilde(4, z), T_tilde(6, z)
        assert abs(row["b2_SCI"] - (-(1.0 / 12.0) * t4 / t2)) < 1e-12
        assert row["b2_SCI"] <= -1.0 / 12.0 + 1e-15
        if z > 0:
            up = math.exp(z) * (t4 - t2) / (12.0 * z)
            lo = math.exp(z) * (10.0 * t4 - t6 - 9.0 * t2) / (60.0 * z)
            assert abs(row["naive_n2_upper_over_true_n2"] - up) < 1e-12
            assert abs(row["bracket_n2_low_over_true_n2"] - lo) < 1e-12
            assert lo <= 1.0 + 1e-12 <= up + 1e-12
    return True


def verify_solve_fixed_outputs(parities, scan, controls):
    assert len(parities) == 4
    for t, p in enumerate(parities):
        assert p["mode"] == "parity" and p["shard"] == t and p["n_rows"] == 8192
        assert p["se_clamp_hits"] == 0
        assert p["max_rel_k4_dbl_vs_i128"] < 1e-9
        assert abs(p["z_c2_cent"]["mean"]) < 0.12
        assert abs(p["point_diff_c2_cent_mean"]) <= 4.0 * p["point_diff_c2_cent_se"]
        assert abs(p["n3_mean"]) <= 4.0 * p["n3_se"]
    # Scan checks
    assert scan["mode"] == "scan"
    assert any(r["b"] == 1.0 for r in scan["b_scan"])
    assert any(r["b"] == 0.6 for r in scan["b_scan"])
    for r in scan["b_scan"] + scan["lambda_scan"]:
        assert 0.85 <= r["var_emp_over_thy"] <= 1.32, f"var ratio out of range: {r}"
        assert abs(r["n2_mean"] - r["n2_true"]) <= 5.0 * r["n2_se"]
    # Exact PMF check at heavy-tailed point (lambda=0.05, b=0.25)
    lam, b = 0.05, 0.25
    l1, l2 = lam * (1 - b) / 2.0, lam * b / 8.0
    p1 = [math.exp(-l1) * l1 ** k / math.factorial(k) for k in range(10)]
    p2 = [math.exp(-l2) * l2 ** k / math.factorial(k) for k in range(10)]
    pmf = {}
    for n1p, a1 in enumerate(p1):
        for n1m, a2 in enumerate(p1):
            for n2p, a3 in enumerate(p2):
                for n2m, a4 in enumerate(p2):
                    q = (n1p - n1m) + 2 * (n2p - n2m)
                    pmf[q] = pmf.get(q, 0.0) + a1 * a2 * a3 * a4
    mu = {r: sum(p * (q ** r) for q, p in pmf.items()) for r in (2, 4, 6, 8)}
    c = 6 * mu[2] + 1
    A_pmf = (mu[8] - mu[4] ** 2) - 2 * c * (mu[6] - mu[4] * mu[2]) + c * c * (mu[4] - mu[2] ** 2)
    A_poly = 36 * b * lam + (36 + 396 * b + 306 * b ** 2) * lam ** 2 + (72 + 216 * b) * lam ** 3 + 24 * lam ** 4
    assert abs(A_pmf - A_poly) / A_poly < 1e-13
    # Controls checks
    q3 = controls["q3_contamination"]
    assert q3["n2_upper_mean"] > 0.25 and abs(q3["n2_upper_mean"] - 0.30) <= 5.0 * q3["n2_upper_se"]
    assert abs(q3["n2_low_mean"] - 0.0) <= 5.0 * q3["n2_low_se"]
    assert abs(q3["n3_mean"] - q3["n3_true"]) <= 5.0 * q3["n3_se"]
    fz = controls["fractional_z3"]
    assert fz["y_mean"] < -0.05 and abs(fz["b2_mean"] - (-1.0 / 108.0)) <= 5.0 * fz["b2_se"]
    nz = controls["nonzero_mean_shift"]
    assert abs(nz["raw_k4_mean"] - nz["raw_k4_expected_theory"]) <= 5.0 * nz["raw_k4_se"]
    assert abs(nz["cent_k4_mean"] - nz["k4_true"]) <= 5.0 * nz["cent_k4_se"]
    ac = controls["autocorr_freezing"]
    assert ac["se_underestimation_factor"] > 1.15 and ac["chain_mean"] < 0.0 and ac["naive_95ci_coverage"] < 0.10
    dc = controls["double_cancellation"]
    assert dc[-1]["rel_err_dbl_vs_i128"] > dc[0]["rel_err_dbl_vs_i128"]
    sc = controls["se_cancellation_demo"]
    assert sc["rel_err_one_pass"] > 1e-4 or sc["raw_var_one_pass"] < 0.0
    sk = controls["student_skew_scaling"]["rows"]
    assert sk[0]["z_mean_emp"] < sk[-1]["z_mean_emp"] < 0.0
    return True


def verify_cpp_selftest(thm):
    gpp = shutil.which("g++")
    if gpp is None:
        return "SKIPPED_NO_GPP"
    gz_path = os.path.join(ROOT, "solve_fixed.cpp.gz")
    src = gzip.open(gz_path, "rb").read()
    with tempfile.TemporaryDirectory() as td:
        cpp = os.path.join(td, "solve_fixed.cpp")
        exe = os.path.join(td, "solve_fixed")
        with open(cpp, "wb") as f:
            f.write(src)
        res = subprocess.run(
            [gpp, "-std=c++17", "-O2", "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-fopenmp", cpp, "-o", exe],
            capture_output=True, text=True, check=False,
        )
        assert res.returncode == 0, f"g++ compile failed: {res.stderr}"
        run = subprocess.run([exe, "--mode", "selftest"], capture_output=True, text=True, check=False)
        assert run.returncode == 0, f"selftest failed: {run.stderr}"
        got = json.loads(run.stdout.strip())
        exp = thm["selftest_exact"]
        for key in ["k1", "k2", "k4", "k6"]:
            assert abs(got[key] - exp[key]) < 1e-10, f"selftest {key}: {got[key]} vs {exp[key]}"
        assert abs(got["k4_raw_i128"] - exp["k4_raw"]) < 1e-10
        assert abs(got["se_2pass"] - exp["se_2pass_exact"]) < 1e-10
    return "PASS"


def verify_manifest(manifest_lines):
    seen = 0
    for line in manifest_lines:
        line = line.strip()
        if not line:
            continue
        digest, rel = line.split(None, 1)
        rel = rel.lstrip("*")
        path = os.path.join(ROOT, rel)
        assert os.path.isfile(path), f"Missing file in manifest: {rel}"
        assert sha256_file(path) == digest, f"SHA-256 mismatch for {rel}"
        seen += 1
    assert seen >= 15, f"Too few manifest entries: {seen}"
    return True


def expect_rejected(name, fn):
    try:
        fn()
    except (AssertionError, KeyError, ValueError, ZeroDivisionError):
        return name
    raise AssertionError(f"Tamper test {name} was NOT rejected!")


def main():
    data_dir = os.path.join(ROOT, "data")
    audit = json.load(open(os.path.join(data_dir, "archive_audit.json")))
    diga = json.load(open(os.path.join(data_dir, "diga_2020_check.json")))
    sci = json.load(open(os.path.join(data_dir, "sci_touchard_check.json")))
    lit = json.load(open(os.path.join(data_dir, "literature_b2.json")))
    thm = json.load(open(os.path.join(data_dir, "theorem_exact_checks.json")))
    parities = [json.load(open(os.path.join(data_dir, f"parity_{t}.json"))) for t in range(4)]
    scan = json.load(open(os.path.join(data_dir, "scan.json")))
    controls = json.load(open(os.path.join(data_dir, "controls.json")))
    summary = json.load(open(os.path.join(ROOT, "summary.json")))
    manifest_lines = open(os.path.join(ROOT, "manifest.sha256")).read().splitlines()

    weights = {
        "p1": [Fraction(q * q * (q * q - 1), 12) for q in range(1, 9)],
        "p2": [Fraction(10 * q ** 4 - q ** 6 - 9 * q * q, 60) for q in range(1, 9)],
        "p3": [Fraction(q ** 6 - 5 * q ** 4 + 4 * q * q, 360) for q in range(1, 9)],
    }
    poly_coeffs = (36, 36, 396, 306, 72, 216, 24)

    assert verify_archive_audit(audit)
    assert verify_theorem1(weights)
    assert verify_theorem2(lit)
    assert verify_theorem3(thm, poly_coeffs)
    assert verify_theorem4(diga)
    assert verify_theorem5(diga)
    assert verify_sci_touchard(sci)
    assert verify_solve_fixed_outputs(parities, scan, controls)
    cpp_status = verify_cpp_selftest(thm)
    assert verify_manifest(manifest_lines)
    assert summary["pc"] == "PC-3736" and summary["claim"] == "partial result"
    assert summary["archive"]["total_rows"] == 32768
    assert summary["tamper_tests_count"] == 16

    # 16 active tamper tests
    tampers = []

    def t1():
        bad = copy.deepcopy(audit)
        bad["shards"][0]["z_c2"]["mean"] += 1e-4
        verify_archive_audit(bad)
    tampers.append(expect_rejected("T01_archive_zc2_mean", t1))

    def t2():
        bad = list(manifest_lines)
        hex_d, rest = bad[0].split(None, 1)
        bad[0] = (("0" if hex_d[0] != "0" else "1") + hex_d[1:]) + "  " + rest
        verify_manifest(bad)
    tampers.append(expect_rejected("T02_manifest_sha256", t2))

    def t3():
        bad = copy.deepcopy(weights)
        bad["p1"][2] = Fraction(5)
        verify_theorem1(bad)
    tampers.append(expect_rejected("T03_theorem1_p1_q3", t3))

    def t4():
        bad = copy.deepcopy(weights)
        bad["p2"][3] = Fraction(28)
        verify_theorem1(bad)
    tampers.append(expect_rejected("T04_theorem1_p2_sign", t4))

    def t5():
        bad = copy.deepcopy(lit)
        bad["bonanno_bonati_delia_2021"]["continuum_table"][0]["b2"] = -0.083
        verify_theorem2(bad)
    tampers.append(expect_rejected("T05_theorem2_dilute_nogo", t5))

    def t6():
        bad = copy.deepcopy(lit)
        bad["two_population_Nc3_bound"]["w2_max_central"] += 0.01
        verify_theorem2(bad)
    tampers.append(expect_rejected("T06_theorem2_mixture_bound", t6))

    def t7():
        verify_theorem3(thm, (36, 36, 396, 300, 72, 216, 24))
    tampers.append(expect_rejected("T07_theorem3_A_poly", t7))

    def t8():
        bad = copy.deepcopy(thm)
        bad["optimal_lambda_table"][4]["lambda_star"] += 1e-3
        verify_theorem3(bad, poly_coeffs)
    tampers.append(expect_rejected("T08_theorem3_cubic_root", t8))

    def t9():
        bad = copy.deepcopy(diga)
        bad["two_loop_Nc3_Nf2"]["dominance_threshold_chi2_frozen_curv_and_meta"] = 10.0
        verify_theorem4(bad)
    tampers.append(expect_rejected("T09_theorem4_dominance_threshold", t9))

    def t10():
        bad = copy.deepcopy(diga)
        bad["low_T_mu_quadratic_expansion"]["ratio_chi1_fd"] = 4.0 * math.pi ** 2 / 3.0
        verify_theorem5(bad)
    tampers.append(expect_rejected("T10_theorem5_curvature_ratio", t10))

    def t11():
        bad = copy.deepcopy(sci)
        bad["rows"][2]["b2_SCI"] += 1e-3
        verify_sci_touchard(bad)
    tampers.append(expect_rejected("T11_sci_touchard_b2", t11))

    def t12():
        bad = copy.deepcopy(controls)
        bad["q3_contamination"]["n2_low_mean"], bad["q3_contamination"]["n2_upper_mean"] = (
            bad["q3_contamination"]["n2_upper_mean"],
            bad["q3_contamination"]["n2_low_mean"],
        )
        verify_solve_fixed_outputs(parities, scan, bad)
    tampers.append(expect_rejected("T12_controls_q3_swap", t12))

    def t13():
        bad = copy.deepcopy(controls)
        bad["nonzero_mean_shift"]["raw_k4_mean"] = bad["nonzero_mean_shift"]["k4_true"]
        verify_solve_fixed_outputs(parities, scan, bad)
    tampers.append(expect_rejected("T13_controls_raw_shift_bias", t13))

    def t14():
        bad = copy.deepcopy(thm)
        bad["selftest_exact"]["k4_frac"] = "-79/11"
        verify_theorem3(bad, poly_coeffs)
    tampers.append(expect_rejected("T14_selftest_k4_frac", t14))

    def t15():
        bad = copy.deepcopy(lit)
        bad["giusti_petrarca_taglienti_2007"]["b2_equiv"] = -0.08333333333333333
        verify_theorem2(bad)
    tampers.append(expect_rejected("T15_theorem2_giusti_2007_b2", t15))

    def t16():
        bad = copy.deepcopy(diga)
        bad["two_loop_Nc3_Nf2"]["chi_top_tree_massless"] = 0.00145
        verify_theorem4(bad)
    tampers.append(expect_rejected("T16_theorem4_massless_chi_top_nonzero", t16))

    verdict = {
        "problem": "PC-3736",
        "claim": "partial result",
        "verdict": "PASS",
        "archive_rows": 32768,
        "checks_passed": 10,
        "cpp_selftest": cpp_status,
        "tamper_tests_rejected": len(tampers),
        "manifest_entries": sum(1 for ln in manifest_lines if ln.strip()),
    }
    print("CHECK archive_audit: PASS (32768 rows, 4 shards, SHA-256 verified)")
    print("CHECK theorem1_cumulant_inversion_and_bracket: PASS")
    print("CHECK theorem2_fractional_nogo_and_mixture_bound: PASS")
    print("CHECK theorem3_kstats_variance_poly_optimal_lambda: PASS")
    print("CHECK theorem4_nf2_lsm_matching_and_dominance: PASS")
    print("CHECK theorem5_diga_2020_repro_and_low_T_mu_ratio: PASS")
    print("CHECK sci_touchard_2003_13876: PASS")
    print("CHECK solve_fixed_parity_scan_controls: PASS")
    print(f"CHECK solve_fixed_cpp_selftest: {cpp_status}")
    print(f"CHECK manifest_sha256: PASS ({verdict['manifest_entries']} files)")
    print(f"CHECK tamper_tests: PASS ({len(tampers)}/16 rejected)")
    print("VERDICT_JSON " + json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
