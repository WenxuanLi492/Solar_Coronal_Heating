#!/usr/bin/env python3
"""
Gate G7 Population-Level Synthesis, Cross-Domain Coupling, 15-Fold LOEO Audit & Publication Figures.

Synthesizes Direction 3 (D4: Rough Vector-Field Geometry, Onsager-Lipschitz Regularity & Multifractal
Singularity Spectrum) and Direction 1 (D5: 3D Velocity-Space Persistent Homology, Isometric 3D
Wasserstein Kinetic Free-Energy Distance & Cyclotron-Resonant Diffusion Shell Geometry) across all
15 consecutive PSP encounters (E10-E24) and co-aligned Solar Orbiter SWA-PAS 3D VDF streams.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import mannwhitneyu, norm, spearmanr, wilcoxon

os.umask(0o077)

_coronal_root = os.environ.get("CORONAL_ROOT")
if not _coronal_root:
    raise RuntimeError("CORONAL_ROOT is not set. Source activate_env.sh on HPC before running.")
CORONAL_ROOT = Path(_coronal_root)
RUNS_G5_ROOT = CORONAL_ROOT / "runs" / "catalog_g5"
RUNS_G6_ROOT = CORONAL_ROOT / "runs" / "catalog_g6"
RUNS_G7_ROOT = CORONAL_ROOT / "runs" / "topology_g7"


def fit_encounter_reml_and_block_perm(
    enc_ids: np.ndarray,
    group_ind: np.ndarray,
    y_val: np.ndarray,
    greater_in_group1: bool = True,
    n_perm: int = 5000,
    block_len: int = 6,
    seed: int = 202612,
) -> dict[str, Any]:
    """
    Exact Woodbury profile-REML mixed-effects estimator:
      y_{ij} = beta_0 + u_i + delta * I(group1_{ij}) + e_{ij}, u_i ~ N(0, sigma_u^2)
    paired with an encounter-stratified temporal block-permutation test.
    """
    valid = np.isfinite(y_val) & np.isfinite(group_ind)
    enc_v = enc_ids[valid]
    x_v = group_ind[valid].astype(np.float64)
    y_v = y_val[valid].astype(np.float64)

    n_1 = int(np.sum(x_v == 1.0))
    n_0 = int(np.sum(x_v == 0.0))
    if n_1 < 5 or n_0 < 5:
        return {
            "n_group1": n_1,
            "n_group0": n_0,
            "median_group1": None,
            "median_group0": None,
            "reml_delta": None,
            "reml_se": None,
            "reml_z": None,
            "p_reml_onesided": 1.0,
            "p_block_perm": 1.0,
        }

    uniq_e = np.unique(enc_v)
    groups = [np.where(enc_v == e)[0] for e in uniq_e]
    X = np.column_stack([np.ones(len(y_v)), x_v])
    n_tot, p_dim = X.shape

    def neg_reml_ll(log_lam: float) -> float:
        lam = math.exp(log_lam)
        xvx = np.zeros((2, 2), dtype=np.float64)
        xvy = np.zeros(2, dtype=np.float64)
        yvy = 0.0
        logdet_v = 0.0
        for g in groups:
            ng = len(g)
            xg, yg = X[g], y_v[g]
            fac = lam / (1.0 + ng * lam)
            sx, sy = np.sum(xg, axis=0), float(np.sum(yg))
            xvx += (xg.T @ xg) - fac * np.outer(sx, sx)
            xvy += (xg.T @ yg) - fac * sx * sy
            yvy += float(np.dot(yg, yg)) - fac * (sy**2)
            logdet_v += math.log(1.0 + ng * lam)
        try:
            beta = np.linalg.solve(xvx, xvy)
        except np.linalg.LinAlgError:
            return 1e12
        rss = max(yvy - float(np.dot(beta, xvy)), 1e-12)
        sigma2_e = rss / max(n_tot - p_dim, 1)
        sign_d, logdet_xvx = np.linalg.slogdet(xvx)
        if sign_d <= 0:
            return 1e12
        return 0.5 * ((n_tot - p_dim) * math.log(sigma2_e) + logdet_v + logdet_xvx)

    opt = minimize_scalar(neg_reml_ll, bounds=(-12.0, 6.0), method="bounded")
    lam_hat = math.exp(float(opt.x))

    xvx = np.zeros((2, 2), dtype=np.float64)
    xvy = np.zeros(2, dtype=np.float64)
    yvy = 0.0
    for g in groups:
        ng = len(g)
        xg, yg = X[g], y_v[g]
        fac = lam_hat / (1.0 + ng * lam_hat)
        sx, sy = np.sum(xg, axis=0), float(np.sum(yg))
        xvx += (xg.T @ xg) - fac * np.outer(sx, sx)
        xvy += (xg.T @ yg) - fac * sx * sy
        yvy += float(np.dot(yg, yg)) - fac * (sy**2)

    beta_hat = np.linalg.solve(xvx, xvy)
    rss = max(yvy - float(np.dot(beta_hat, xvy)), 1e-12)
    sigma2_e = rss / max(n_tot - p_dim, 1)
    sigma2_u = lam_hat * sigma2_e
    cov_beta = sigma2_e * np.linalg.inv(xvx)

    delta_hat = float(beta_hat[1])
    se_delta = math.sqrt(max(float(cov_beta[1, 1]), 1e-12))
    z_reml = delta_hat / se_delta
    p_one = float(1.0 - norm.cdf(z_reml)) if greater_in_group1 else float(norm.cdf(z_reml))

    if n_perm > 0:
        rng = np.random.default_rng(seed)
        obs_diff = float(np.median(y_v[x_v == 1.0]) - np.median(y_v[x_v == 0.0]))
        blk_indices = [g[st : st + block_len] for g in groups for st in range(0, len(g), block_len)]
        n_blks = len(blk_indices)
        cnt_ext = 0
        for _ in range(n_perm):
            perm_ord = rng.permutation(n_blks)
            x_p = np.concatenate([x_v[blk_indices[k]] for k in perm_ord])
            m1 = x_p == 1.0
            if np.any(m1) and np.any(~m1):
                dp = float(np.median(y_v[m1]) - np.median(y_v[~m1]))
                if (greater_in_group1 and dp >= obs_diff) or ((not greater_in_group1) and dp <= obs_diff):
                    cnt_ext += 1
        p_perm = float((1 + cnt_ext) / (n_perm + 1))
    else:
        p_perm = p_one

    med1 = float(np.median(y_v[x_v == 1.0]))
    med0 = float(np.median(y_v[x_v == 0.0]))
    iqr1 = [float(np.percentile(y_v[x_v == 1.0], 25)), float(np.percentile(y_v[x_v == 1.0], 75))]
    iqr0 = [float(np.percentile(y_v[x_v == 0.0], 25)), float(np.percentile(y_v[x_v == 0.0], 75))]

    return {
        "n_group1": n_1,
        "n_group0": n_0,
        "median_group1": round(med1, 4),
        "iqr_group1": [round(iqr1[0], 4), round(iqr1[1], 4)],
        "median_group0": round(med0, 4),
        "iqr_group0": [round(iqr0[0], 4), round(iqr0[1], 4)],
        "raw_median_diff": round(med1 - med0, 4),
        "reml_intercept_group0": round(float(beta_hat[0]), 4),
        "reml_delta": round(delta_hat, 4),
        "reml_se": round(se_delta, 4),
        "reml_z": round(z_reml, 3),
        "p_reml_onesided": float(p_one),
        "p_block_perm": round(float(p_perm), 6),
        "sigma_encounter": round(math.sqrt(sigma2_u), 4),
        "sigma_residual": round(math.sqrt(sigma2_e), 4),
    }


def legendre_from_zeta(p_grid: np.ndarray, zeta_vec: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    poly = np.polyfit(p_grid, zeta_vec, deg=min(3, len(p_grid) - 1))
    dpoly = np.polyder(poly)
    p_dense = np.linspace(float(p_grid[0]), float(p_grid[-1]), 60)
    h_d = np.polyval(dpoly, p_dense)
    D_d = p_dense * h_d - np.polyval(poly, p_dense) + 1.0
    return h_d, D_d


def evaluate_g7_subset(
    d4_list: list[tuple[str, dict[str, np.ndarray]]],
    d5_list: list[tuple[str, dict[str, np.ndarray], dict[str, Any]]],
    g6_aligns: dict[str, dict[str, Any]],
    n_perm: int = 5000,
) -> dict[str, Any]:
    # --- Aggregate D4 arrays ---
    enc_q, in_q, ho2_q, hdb3_q, ho1_q, c2_tr_q, dh_tr_q, fl_tr_q = [], [], [], [], [], [], [], []
    ho2_mhd_all, c2_mhd_all, dh_mhd_all = [], [], []
    c2_pair_mhd, c2_pair_tr = [], []
    fl_hcs_all = []

    for enc, d4 in d4_list:
        csw = d4["d1_clean_sw"].astype(bool)
        in_mag = d4["in_mag_win"].astype(bool)
        qperp = csw & in_mag & (d4["theta_bv_deg"] > 55.0) & (d4["eps_th_param"] < 0.35)
        inhb = (d4["beta_i_core"] <= 0.5) & (np.abs(d4["sigma_c"]) >= 0.4)
        outhb = (d4["beta_i_core"] > 0.5) | (np.abs(d4["sigma_c"]) < 0.4)
        m_qp = qperp & (inhb | outhb)

        enc_q.append(np.full(int(np.sum(m_qp)), enc, dtype="<U4"))
        in_q.append(inhb[m_qp].astype(np.float64))
        ho2_q.append(d4["h_tr_o2"][m_qp])
        hdb3_q.append(d4["h_tr_db3"][m_qp])
        ho1_q.append(d4["h_tr_o1_sat"][m_qp])
        c2_tr_q.append(d4["c2_tr"][m_qp])
        dh_tr_q.append(d4["dh_tr"][m_qp])
        fl_tr_q.append(d4["flat_tr_o2"][m_qp])

        m_mhd = csw & in_mag & np.isfinite(d4["h_mhd_o2"])
        ho2_mhd_all.append(d4["h_mhd_o2"][m_mhd])
        c2_mhd_all.append(d4["c2_mhd"][m_mhd])
        dh_mhd_all.append(d4["dh_mhd"][m_mhd])

        # Paired intervals inside Helicity Barrier with both MHD and Transition valid
        m_both = qperp & inhb & np.isfinite(d4["c2_mhd"]) & np.isfinite(d4["c2_tr"])
        c2_pair_mhd.append(d4["c2_mhd"][m_both])
        c2_pair_tr.append(d4["c2_tr"][m_both])

        m_hcs = d4["hcs_belt"].astype(bool) & np.isfinite(d4["flat_tr_o2"])
        fl_hcs_all.append(d4["flat_tr_o2"][m_hcs])

    enc_qa = np.concatenate(enc_q)
    in_qa = np.concatenate(in_q)
    ho2_qa = np.concatenate(ho2_q)
    hdb3_qa = np.concatenate(hdb3_q)
    ho1_qa = np.concatenate(ho1_q)
    c2_tr_qa = np.concatenate(c2_tr_q)
    dh_tr_qa = np.concatenate(dh_tr_q)
    fl_tr_qa = np.concatenate(fl_tr_q)

    ho2_mhd_v = np.concatenate(ho2_mhd_all)
    c2_mhd_v = np.concatenate(c2_mhd_all)
    c2_mhd_v = c2_mhd_v[np.isfinite(c2_mhd_v)]
    dh_mhd_v = np.concatenate(dh_mhd_all)
    dh_mhd_v = dh_mhd_v[np.isfinite(dh_mhd_v)]
    fl_hcs_v = np.concatenate(fl_hcs_all)

    me_h_o2 = fit_encounter_reml_and_block_perm(enc_qa, in_qa, ho2_qa, greater_in_group1=True, n_perm=n_perm, block_len=6, seed=401)
    me_h_db3 = fit_encounter_reml_and_block_perm(enc_qa, in_qa, hdb3_qa, greater_in_group1=True, n_perm=n_perm, block_len=6, seed=402)
    me_h_o1 = fit_encounter_reml_and_block_perm(enc_qa, in_qa, ho1_qa, greater_in_group1=True, n_perm=0, block_len=6, seed=403)
    me_dh_tr = fit_encounter_reml_and_block_perm(enc_qa, in_qa, dh_tr_qa, greater_in_group1=False, n_perm=0, block_len=6, seed=404)
    me_fl_tr = fit_encounter_reml_and_block_perm(enc_qa, in_qa, fl_tr_qa, greater_in_group1=False, n_perm=0, block_len=6, seed=405)

    # Paired MHD vs Transition multifractal intermittency collapse inside Helicity Barrier
    cp_m = np.concatenate(c2_pair_mhd)
    cp_t = np.concatenate(c2_pair_tr)
    if len(cp_m) >= 10:
        # Intermittency strength is |c2| (since c2 <= 0 for concave multifractal scaling)
        abs_m = np.abs(np.minimum(cp_m, 0.0))
        abs_t = np.abs(np.minimum(cp_t, 0.0))
        _, p_wilc_c2 = wilcoxon(abs_m, abs_t, alternative="greater")
    else:
        abs_m, abs_t, p_wilc_c2 = np.array([np.nan]), np.array([np.nan]), 1.0

    # HCS vs In-HB transition flatness Mann-Whitney test
    fl_in_clean = fl_tr_qa[(in_qa == 1.0) & np.isfinite(fl_tr_qa)]
    if len(fl_hcs_v) >= 5 and len(fl_in_clean) >= 5:
        _, p_hcs_flat = mannwhitneyu(fl_hcs_v, fl_in_clean, alternative="greater")
    else:
        p_hcs_flat = 1.0

    h_mhd_med = float(np.median(ho2_mhd_v)) if len(ho2_mhd_v) > 0 else np.nan
    d4_pass = bool(
        (h_mhd_med <= 0.36)  # Onsager h <= 1/3 inertial roughness regime
        and (me_h_o2["median_group1"] is not None and me_h_o2["median_group1"] > 1.0)
        and (me_h_o2["reml_delta"] is not None and me_h_o2["reml_delta"] >= 0.10)
        and (me_h_o2["p_reml_onesided"] < 1e-3)
        and (p_wilc_c2 < 1e-4)
    )

    # --- Aggregate D5 3D VDF arrays ---
    e_v, in_v, w2_v, w2kms_v, w2ex_v, pi0_v, ares_v, aresc_v, uopt_v = [], [], [], [], [], [], [], [], []
    hcs_e, hcs_w2, hcs_w2kms, hcs_pi0, hcs_ares = [], [], [], [], []
    solo_conserved_pairs = []
    solo_cme_pairs = []

    for enc, d5, s_json in d5_list:
        inhb = d5["in_hb_csw"].astype(bool)
        outhb = d5["out_hb_csw"].astype(bool)
        hcs = d5["hcs_belt"].astype(bool)
        w2_phys_all = d5["w2_iso"] * d5["v_th_c_kms"]
        m_csw = inhb | outhb
        if np.any(m_csw):
            e_v.append(np.full(int(np.sum(m_csw)), enc, dtype="<U4"))
            in_v.append(inhb[m_csw].astype(np.float64))
            w2_v.append(d5["w2_iso"][m_csw])
            w2kms_v.append(w2_phys_all[m_csw])
            w2ex_v.append(d5["w2_excess_null"][m_csw])
            pi0_v.append(d5["pi0_excess"][m_csw])
            ares_v.append(d5["a_res_obs"][m_csw])
            aresc_v.append(d5["a_res_core_excess"][m_csw])
            uopt_v.append(d5["u_opt_va_obs"][m_csw])
        if np.any(hcs):
            hcs_e.append(np.full(int(np.sum(hcs)), enc, dtype="<U4"))
            hcs_w2.append(d5["w2_iso"][hcs])
            hcs_w2kms.append(w2_phys_all[hcs])
            hcs_pi0.append(d5["pi0_excess"][hcs])
            hcs_ares.append(d5["a_res_obs"][hcs])

        for sa in s_json.get("solo_alignments", []):
            aid = sa["alignment_id"]
            g6_info = g6_aligns.get(aid, {})
            if g6_info.get("topological_rejection_triggered"):
                solo_cme_pairs.append(sa)
            elif g6_info.get("connectivity_energy_conserved") and sa["n_solo_vdfs"] >= 5 and sa["n_psp_vdfs"] >= 5:
                solo_conserved_pairs.append(sa)

    ev_a = np.concatenate(e_v)
    inv_a = np.concatenate(in_v)
    w2_a = np.concatenate(w2_v)
    w2kms_a = np.concatenate(w2kms_v)
    w2ex_a = np.concatenate(w2ex_v)
    pi0_a = np.concatenate(pi0_v)
    ares_a = np.concatenate(ares_v)
    aresc_a = np.concatenate(aresc_v)
    uopt_a = np.concatenate(uopt_v)

    hcs_pi0_a = np.concatenate(hcs_pi0) if hcs_pi0 else np.array([])
    hcs_w2_a = np.concatenate(hcs_w2) if hcs_w2 else np.array([])
    hcs_w2kms_a = np.concatenate(hcs_w2kms) if hcs_w2kms else np.array([])
    hcs_ares_a = np.concatenate(hcs_ares) if hcs_ares else np.array([])

    # Block length 30 VDFs (~30 * 56s = 28 min) for encounter-blocked permutation on 3D VDFs:
    # Note: Inside the Helicity Barrier, perpendicular cyclotron heating inflates v_th,c and bridges
    # core+beam into a compact single-connected resonant shell -> higher physical W2_kms & higher
    # wave-frame alignment A_res, paired with LOWER dimensionless W2 / v_th,c than cold unheated streams!
    me_w2_dimless = fit_encounter_reml_and_block_perm(ev_a, inv_a, w2_a, greater_in_group1=False, n_perm=n_perm, block_len=30, seed=501)
    me_w2_kms = fit_encounter_reml_and_block_perm(ev_a, inv_a, w2kms_a, greater_in_group1=True, n_perm=n_perm, block_len=30, seed=506)
    me_w2ex = fit_encounter_reml_and_block_perm(ev_a, inv_a, w2ex_a, greater_in_group1=True, n_perm=0, block_len=30, seed=502)
    me_ares = fit_encounter_reml_and_block_perm(ev_a, inv_a, ares_a, greater_in_group1=True, n_perm=n_perm, block_len=30, seed=503)
    me_aresc = fit_encounter_reml_and_block_perm(ev_a, inv_a, aresc_a, greater_in_group1=True, n_perm=0, block_len=30, seed=504)
    me_pi0 = fit_encounter_reml_and_block_perm(ev_a, inv_a, pi0_a, greater_in_group1=False, n_perm=0, block_len=30, seed=505)

    # Test In-HB excess W2 > 0 over detector-matched Poisson bi-Maxwellian null
    w2ex_inhb = w2ex_a[(inv_a == 1.0) & np.isfinite(w2ex_a)]
    aresc_inhb = aresc_a[(inv_a == 1.0) & np.isfinite(aresc_a)]
    pi0_inhb = pi0_a[(inv_a == 1.0) & np.isfinite(pi0_a)]
    hcs_pi0_clean = hcs_pi0_a[np.isfinite(hcs_pi0_a)]
    ares_inhb = ares_a[(inv_a == 1.0) & np.isfinite(ares_a)]
    hcs_ares_clean = hcs_ares_a[np.isfinite(hcs_ares_a)]

    _, p_w2_over_null = wilcoxon(w2ex_inhb, alternative="greater") if len(w2ex_inhb) >= 20 else (0.0, 1.0)
    _, p_aresc_over_null = wilcoxon(aresc_inhb, alternative="greater") if len(aresc_inhb) >= 20 else (0.0, 1.0)
    _, p_hcs_vs_hb_pi0 = (
        mannwhitneyu(hcs_pi0_clean, pi0_inhb, alternative="greater")
        if (len(hcs_pi0_clean) >= 10 and len(pi0_inhb) >= 20)
        else (0.0, 1.0)
    )
    _, p_hb_vs_hcs_ares = (
        mannwhitneyu(ares_inhb, hcs_ares_clean, alternative="greater")
        if (len(ares_inhb) >= 20 and len(hcs_ares_clean) >= 10)
        else (0.0, 1.0)
    )

    k_relax = len(solo_conserved_pairs)
    n_relax_w2_kms = sum(
        1 for sa in solo_conserved_pairs
        if (sa.get("psp_w2_kms_med") is not None and sa.get("solo_w2_kms_med") is not None and sa["psp_w2_kms_med"] > sa["solo_w2_kms_med"])
    )
    n_relax_ares = sum(
        1 for sa in solo_conserved_pairs
        if (sa.get("psp_a_res_med") is not None and sa.get("solo_a_res_med") is not None and sa["psp_a_res_med"] > sa["solo_a_res_med"])
    )
    n_relax_aniso = sum(
        1 for sa in solo_conserved_pairs
        if (sa.get("psp_aniso_core_med") is not None and sa.get("solo_aniso_core_med") is not None and sa["psp_aniso_core_med"] > sa["solo_aniso_core_med"])
    )

    d5_pass = bool(
        (p_w2_over_null < 1e-6)
        and (me_ares["reml_delta"] is not None and me_ares["reml_delta"] > 0.05 and me_ares["p_reml_onesided"] < 1e-3)
        and (k_relax >= 3 and n_relax_ares == k_relax and n_relax_aniso == k_relax)
    )

    return {
        "d4_pass": d4_pass,
        "d5_pass": d5_pass,
        "d4_rough_to_smooth_summary": {
            "mhd_inertial_n_bins": int(len(ho2_mhd_v)),
            "mhd_h_o2_median": round(h_mhd_med, 4),
            "mhd_h_o2_iqr": [round(float(np.percentile(ho2_mhd_v, 25)), 4), round(float(np.percentile(ho2_mhd_v, 75)), 4)],
            "mhd_onsager_fraction_le_035": round(float(np.mean(ho2_mhd_v <= 0.35)), 4),
            "mhd_c2_median": round(float(np.median(c2_mhd_v)), 4),
            "mhd_delta_h_width_median": round(float(np.median(dh_mhd_v)), 4),
            "transition_order1_saturation_artifact": me_h_o1,
            "transition_order2_holder_jump": me_h_o2,
            "transition_db3_wavelet_jump": me_h_db3,
            "transition_multifractal_width_jump": me_dh_tr,
            "transition_excess_flatness_jump": me_fl_tr,
            "in_barrier_mhd_to_transition_intermittency_collapse": {
                "n_paired_intervals": int(len(cp_m)),
                "median_abs_c2_mhd": round(float(np.median(abs_m)), 4),
                "median_abs_c2_tr": round(float(np.median(abs_t)), 4),
                "wilcoxon_p_collapse": float(p_wilc_c2),
            },
            "hcs_current_sheet_positive_control": {
                "n_hcs_bins": int(len(fl_hcs_v)),
                "median_flatness_hcs": round(float(np.median(fl_hcs_v)), 4) if len(fl_hcs_v) > 0 else None,
                "median_flatness_in_barrier": round(float(np.median(fl_in_clean)), 4) if len(fl_in_clean) > 0 else None,
                "mannwhitney_p_hcs_gt_in_barrier": float(p_hcs_flat),
            },
        },
        "d5_phase_space_tda_summary": {
            "in_barrier_vs_out_barrier_wave_frame_a_res": me_ares,
            "in_barrier_vs_out_barrier_w2_dimless_bridging": me_w2_dimless,
            "in_barrier_vs_out_barrier_w2_physical_kms": me_w2_kms,
            "in_barrier_vs_out_barrier_w2_excess_over_bimax_null": me_w2ex,
            "in_barrier_vs_out_barrier_sunward_core_a_res_excess": me_aresc,
            "in_barrier_vs_out_barrier_detached_peak_pi0_excess": me_pi0,
            "in_barrier_over_poisson_bimax_null_tests": {
                "n_in_barrier_vdfs": int(len(w2ex_inhb)),
                "median_w2_excess_null": round(float(np.median(w2ex_inhb)), 4),
                "wilcoxon_p_w2_excess_gt_0": float(p_w2_over_null),
                "median_sunward_core_a_res_excess": round(float(np.median(aresc_inhb)), 4),
                "wilcoxon_p_sunward_core_a_res_gt_0": float(p_aresc_over_null),
                "median_u_opt_over_va": round(float(np.nanmedian(uopt_a[inv_a == 1.0])), 4),
            },
            "hcs_reconnection_exhaust_positive_control": {
                "n_hcs_vdfs": int(len(hcs_pi0_clean)),
                "median_hcs_w2_dimless": round(float(np.nanmedian(hcs_w2_a)), 4) if len(hcs_w2_a) > 0 else None,
                "median_hcs_w2_kms": round(float(np.nanmedian(hcs_w2kms_a)), 4) if len(hcs_w2kms_a) > 0 else None,
                "median_hcs_pi0_excess": round(float(np.median(hcs_pi0_clean)), 4) if len(hcs_pi0_clean) > 0 else None,
                "median_in_barrier_pi0_excess": round(float(np.median(pi0_inhb)), 4) if len(pi0_inhb) > 0 else None,
                "mannwhitney_p_hcs_pi0_gt_in_barrier": float(p_hcs_vs_hb_pi0),
                "median_hcs_a_res": round(float(np.nanmedian(hcs_ares_a)), 4) if len(hcs_ares_a) > 0 else None,
                "mannwhitney_p_in_barrier_ares_gt_hcs": float(p_hb_vs_hcs_ares),
            },
            "two_spacecraft_flux_tube_relaxation": {
                "k_conserved_open_ch_streams": k_relax,
                "streams_relaxing_in_a_res": n_relax_ares,
                "streams_relaxing_in_core_aniso": n_relax_aniso,
                "streams_relaxing_in_w2_kms": n_relax_w2_kms,
                "conserved_streams": solo_conserved_pairs,
                "quarantined_cme_streams": solo_cme_pairs,
            },
        },
    }


def render_g7_figures(
    d4_list: list[tuple[str, dict[str, np.ndarray]]],
    d5_list: list[tuple[str, dict[str, np.ndarray], dict[str, Any]]],
    full_res: dict[str, Any],
    loeo_rows: list[dict[str, Any]],
    out_dir: Path,
) -> dict[str, str]:
    plt.rcParams.update({"font.size": 9.4, "axes.titlesize": 10.3, "axes.labelsize": 9.3})
    k_grid = d4_list[0][1]["k_grid_common"]
    p_grid = d4_list[0][1]["p_grid"]
    s_grid = d5_list[0][1]["s_grid_betti"]

    # Collect curve ensembles for Fig 1
    hc_in, hc_ct, ho1_in, flc_in, flc_ct, flc_hcs = [], [], [], [], [], []
    zm_all, zt_in, zt_ct = [], [], []
    enc_names = []
    enc_h_in, enc_h_ct, enc_ho1_in = [], [], []

    # Also cross-domain 10-min pairing between D4 (h_tr_o2) and D5 (10-min median w2_iso, a_res)
    cross_h, cross_w2, cross_aniso, cross_sigm, cross_r, cross_hmhd = [], [], [], [], [], []

    for (enc, d4), (_, d5, _) in zip(d4_list, d5_list):
        csw = d4["d1_clean_sw"].astype(bool) & d4["in_mag_win"].astype(bool)
        qperp = csw & (d4["theta_bv_deg"] > 55.0) & (d4["eps_th_param"] < 0.35)
        inhb = (d4["beta_i_core"] <= 0.5) & (np.abs(d4["sigma_c"]) >= 0.4)
        outhb = (d4["beta_i_core"] > 0.5) | (np.abs(d4["sigma_c"]) < 0.4)
        hcs = d4["hcs_belt"].astype(bool)

        hc_in.append(d4["h_o2_curves"][qperp & inhb])
        hc_ct.append(d4["h_o2_curves"][qperp & outhb])
        ho1_in.append(d4["h_o1_curves"][qperp & inhb])
        flc_in.append(d4["flat_o2_curves"][qperp & inhb])
        flc_ct.append(d4["flat_o2_curves"][qperp & outhb])
        flc_hcs.append(d4["flat_o2_curves"][hcs])

        zm_v = d4["zeta_p_mhd_o2"][csw & np.all(np.isfinite(d4["zeta_p_mhd_o2"]), axis=1)]
        zti_v = d4["zeta_p_tr_o2"][qperp & inhb & np.all(np.isfinite(d4["zeta_p_tr_o2"]), axis=1)]
        ztc_v = d4["zeta_p_tr_o2"][qperp & outhb & np.all(np.isfinite(d4["zeta_p_tr_o2"]), axis=1)]
        if len(zm_v) > 0:
            zm_all.append(zm_v)
        if len(zti_v) > 0:
            zt_in.append(zti_v)
        if len(ztc_v) > 0:
            zt_ct.append(ztc_v)

        enc_names.append(enc)
        vin = d4["h_tr_o2"][qperp & inhb]
        vct = d4["h_tr_o2"][qperp & outhb]
        vo1 = d4["h_tr_o1_sat"][qperp & inhb]
        enc_h_in.append(float(np.nanmedian(vin)) if np.any(np.isfinite(vin)) else np.nan)
        enc_h_ct.append(float(np.nanmedian(vct)) if np.any(np.isfinite(vct)) else np.nan)
        enc_ho1_in.append(float(np.nanmedian(vo1)) if np.any(np.isfinite(vo1)) else np.nan)

        # Radial Open-CH scaling
        och = d4["open_ch_blind"].astype(bool) & d4["in_mag_win"].astype(bool)
        cross_r.append(d4["r_rsun"][och])
        cross_hmhd.append(d4["h_mhd_o2"][och])

        # Match oblique (theta_BV > 40 deg) 10-min bins to median 3D VDF W2 & A_res
        t10 = d4["t_unix"]
        tv = d5["t_unix"][d5["valid"].astype(bool)]
        w2v = d5["w2_iso"][d5["valid"].astype(bool)]
        anv = d5["aniso_core"][d5["valid"].astype(bool)]
        if len(tv) > 0:
            oblique_clean = csw & (d4["theta_bv_deg"] > 40.0) & np.isfinite(d4["h_tr_o2"])
            for i in np.where(oblique_clean)[0]:
                mv = np.abs(tv - t10[i]) <= 300.0
                if int(np.sum(mv)) >= 2:
                    cross_h.append(float(d4["h_tr_o2"][i]))
                    cross_w2.append(float(np.nanmedian(w2v[mv])))
                    cross_aniso.append(float(np.nanmedian(anv[mv])))
                    cross_sigm.append(float(d4["sig_m_max"][i]))

    hc_in_m = np.vstack(hc_in)
    hc_ct_m = np.vstack(hc_ct)
    ho1_in_m = np.vstack(ho1_in)
    flc_in_m = np.vstack(flc_in)
    flc_ct_m = np.vstack(flc_ct)
    flc_hcs_m = np.vstack(flc_hcs)

    # ==================== FIG 1: D4 Rough-to-Smooth & Multifractal Spectrum ====================
    fig1, ax1 = plt.subplots(2, 2, figsize=(14.4, 10.2), dpi=220)
    plt.subplots_adjust(hspace=0.33, wspace=0.26)

    # (a) Continuous Holder curve h(k_perp * ell_i)
    ax = ax1[0, 0]
    med_in = np.nanmedian(hc_in_m, axis=0)
    q25_in, q75_in = np.nanpercentile(hc_in_m, [25, 75], axis=0)
    med_ct = np.nanmedian(hc_ct_m, axis=0)
    q25_ct, q75_ct = np.nanpercentile(hc_ct_m, [25, 75], axis=0)
    med_o1 = np.nanmedian(ho1_in_m, axis=0)

    ax.axhspan(0.0, 1.0 / 3.0, color="#ff7f0e", alpha=0.13, label=r"Onsager Stochastic Zone ($h \leq 1/3$)")
    ax.axvspan(0.70, 2.50, color="#9467bd", alpha=0.10, label=r"Pre-Registered Transition Band $[0.7, 2.5]$")
    ax.axhline(1.0, color="k", ls="--", lw=1.3, label=r"Lipschitz Smoothness Ceiling ($h = 1.0$)")
    ax.axhline(1.0 / 3.0, color="#d62728", ls=":", lw=1.2)

    ax.plot(k_grid, med_in, color="#d62728", lw=2.3, label=r"In-Barrier $h_\perp^{(2)}$ (2nd-Order)")
    ax.fill_between(k_grid, q25_in, q75_in, color="#d62728", alpha=0.18)
    ax.plot(k_grid, med_ct, color="#1f77b4", lw=2.1, label=r"Outside-Barrier Control $h_\perp^{(2)}$")
    ax.fill_between(k_grid, q25_ct, q75_ct, color="#1f77b4", alpha=0.16)
    ax.plot(k_grid, med_o1, color="#555555", ls="-.", lw=1.8, label=r"Naive 1st-Order $h_\perp^{(1)}$ (Saturates at 1!)")

    ax.set_xscale("log")
    ax.set_xlim(4e-3, 4.5)
    ax.set_ylim(0.05, 1.75)
    ax.set_xlabel(r"Normalized Perpendicular Wavenumber $k_\perp \max(\rho_i, d_i)$")
    ax.set_ylabel(r"Local Hölder Regularity Exponent $h_\perp$")
    d4_h = full_res["d4_rough_to_smooth_summary"]["transition_order2_holder_jump"]
    ax.set_title(f"(a) Cross-Scale Regularization ($\\Delta h_{{\\mathrm{{tr}},\\perp}}^{{(2)}} = {d4_h['reml_delta']:+.3f}, Z = {d4_h['reml_z']:+.2f}$)")
    ax.legend(loc="upper left", fontsize=7.5, framealpha=0.92)
    ax.grid(True, alpha=0.25)

    # (b) Legendre Multifractal Singularity Spectrum D(h)
    ax = ax1[0, 1]
    z_mhd_med = np.nanmedian(np.vstack(zm_all), axis=0)
    z_ti_med = np.nanmedian(np.vstack(zt_in), axis=0)
    z_tc_med = np.nanmedian(np.vstack(zt_ct), axis=0)

    hm, Dm = legendre_from_zeta(p_grid, z_mhd_med)
    hti, Dti = legendre_from_zeta(p_grid, z_ti_med)
    htc, Dtc = legendre_from_zeta(p_grid, z_tc_med)

    ax.plot(hm, Dm, "-o", ms=3, lw=2.2, color="#ff7f0e", label="MHD Inertial Range (Rough Multifractal)")
    ax.plot(htc, Dtc, "-s", ms=3, lw=2.1, color="#1f77b4", label="Outside-Barrier Transition Range")
    ax.plot(hti, Dti, "-D", ms=3, lw=2.3, color="#d62728", label="In-Barrier Transition (Smooth & Narrowed)")
    ax.axvline(1.0 / 3.0, color="#ff7f0e", ls=":", lw=1.3, label=r"Onsager $h = 1/3$")
    ax.axvline(1.0, color="k", ls="--", lw=1.3, label=r"Lipschitz $h = 1.0$")
    ax.set_xlim(0.0, 1.80)
    ax.set_ylim(0.35, 1.12)
    ax.set_xlabel(r"Local Hölder Exponent $h$")
    ax.set_ylabel(r"1D Multifractal Singularity Spectrum $D(h)$")
    col_info = full_res["d4_rough_to_smooth_summary"]["in_barrier_mhd_to_transition_intermittency_collapse"]
    ax.set_title(f"(b) Multifractal Singularity Collapse ($|c_2|: {col_info['median_abs_c2_mhd']:.3f} \\to {col_info['median_abs_c2_tr']:.3f}$)")
    ax.legend(loc="lower right", fontsize=7.6, framealpha=0.92)
    ax.grid(True, alpha=0.25)

    # (c) Per-encounter Holder smoothness comparison (E10-E24)
    ax = ax1[1, 0]
    xe = np.arange(len(enc_names))
    ax.plot(xe - 0.14, enc_h_in, "o", color="#d62728", ms=6.2, label=r"In-Barrier $h_{\mathrm{tr},\perp}^{(2)}$")
    ax.plot(xe + 0.14, enc_h_ct, "s", color="#1f77b4", ms=5.8, label=r"Control $h_{\mathrm{tr},\perp}^{(2)}$")
    ax.plot(xe, enc_ho1_in, "^", color="#666666", ms=5.0, alpha=0.8, label=r"In-Barrier 1st-Order $h_{\mathrm{tr},\perp}^{(1)}$ (Saturated)")
    ax.axhline(1.0, color="k", ls="--", lw=1.2)
    ax.axhline(d4_h["median_group1"], color="#d62728", ls="-", alpha=0.35, lw=1.5)
    ax.axhline(d4_h["median_group0"], color="#1f77b4", ls="-", alpha=0.35, lw=1.5)
    ax.set_xticks(xe)
    ax.set_xticklabels(enc_names, rotation=30, fontsize=8.0)
    ax.set_ylabel(r"Transition-Range Regularity $h_{\mathrm{tr},\perp}$")
    ax.set_title("(c) Consecutive 15-Encounter Smoothness Census (E10–E24)")
    ax.legend(loc="best", fontsize=7.6)
    ax.grid(True, alpha=0.25)

    # (d) Scale-dependent excess flatness: In-Barrier vs Control vs HCS Positive DC Control
    ax = ax1[1, 1]
    fl_m_in = np.nanmedian(flc_in_m, axis=0)
    fl_m_ct = np.nanmedian(flc_ct_m, axis=0)
    fl_m_hcs = np.nanmedian(flc_hcs_m, axis=0)
    ax.plot(k_grid, fl_m_hcs, color="#2ca02c", lw=2.2, ls="-", label=r"HCS Current-Sheet Belt ($\beta_{\mathrm{tot}} \geq 2$, DC Control)")
    ax.plot(k_grid, fl_m_ct, color="#1f77b4", lw=2.0, label="Outside-Barrier Clean Solar Wind")
    ax.plot(k_grid, fl_m_in, color="#d62728", lw=2.3, label="In-Barrier Open-Field Wind (Gaussianized)")
    ax.axvspan(0.70, 2.50, color="#9467bd", alpha=0.10)
    ax.axhline(0.0, color="k", ls=":", lw=1.1, label="Exact 2D Gaussian Wave-Packet Limit (0)")
    ax.set_xscale("log")
    ax.set_xlim(4e-3, 4.5)
    ax.set_yscale("symlog", linthresh=0.5)
    ax.set_xlabel(r"Normalized Perpendicular Wavenumber $k_\perp \max(\rho_i, d_i)$")
    ax.set_ylabel(r"2nd-Order Increment Excess Flatness $\kappa_\perp^{(2)}$")
    ax.set_title("(d) Suppression of Sub-Ion Current-Sheet Intermittency Inside Barrier")
    ax.legend(loc="lower left", fontsize=7.5, framealpha=0.92)
    ax.grid(True, alpha=0.25)

    f1_path = out_dir / "fig1_d4_rough_to_smooth_multifractal.png"
    fig1.savefig(f1_path, bbox_inches="tight")
    plt.close(fig1)
    os.chmod(f1_path, 0o600)

    # ==================== FIG 2: D5 3D Phase-Space Topology & Resonant Shell Showcase ====================
    fig2, ax2 = plt.subplots(2, 2, figsize=(14.4, 10.2), dpi=220)
    plt.subplots_adjust(hspace=0.33, wspace=0.26)

    # Load E11 showcase VDF slices
    sh_e11_path = RUNS_G7_ROOT / "d5_vdf_showcase_E11.npz"
    sh_data = dict(np.load(sh_e11_path)) if sh_e11_path.exists() else {}
    # Fallback search if E11 lacked HCS
    sh_hcs = sh_data
    if "hcs_vp_va" not in sh_hcs:
        for enc_try in ("E13", "E14", "E16", "E17", "E20"):
            ptry = RUNS_G7_ROOT / f"d5_vdf_showcase_{enc_try}.npz"
            if ptry.exists():
                dtry = dict(np.load(ptry))
                if "hcs_vp_va" in dtry:
                    sh_hcs = dtry
                    break

    # (a) Observed In-Barrier 3D-projected VDF with plasma vs outward-wave resonant arcs
    ax = ax2[0, 0]
    if "in_hb_vp_va" in sh_data:
        vp = sh_data["in_hb_vp_va"]
        vperp = sh_data["in_hb_vperp_va"]
        u_obs = sh_data["in_hb_u_obs"]
        sc = ax.scatter(vp, vperp, c=u_obs, cmap="magma", s=34, alpha=0.88, edgecolors="none")
        plt.colorbar(sc, ax=ax, fraction=0.045, pad=0.03, label=r"Normalized Superlevel $u = \ln(f/f_{\min})/\Delta\ln f$")
    th_arc = np.linspace(0.0, math.pi, 180)
    for r_c in (0.6, 1.1, 1.6):
        ax.plot(r_c * np.cos(th_arc), r_c * np.sin(th_arc), color="gray", ls="--", lw=1.0, alpha=0.65,
                label="Bulk Plasma Spheres ($u=0$)" if r_c == 0.6 else None)
    for r_w in (0.9, 1.4, 1.9):
        xw = 1.0 + r_w * np.cos(th_arc)
        yw = r_w * np.sin(th_arc)
        mw = (xw >= -2.2) & (xw <= 2.4)
        ax.plot(xw[mw], yw[mw], color="#00b4d8", ls="-", lw=1.6, alpha=0.9,
                label=r"Outward Wave Resonant Arcs ($+v_A$)" if r_w == 0.9 else None)
    ax.axvline(0.0, color="k", ls=":", lw=1.0)
    ax.axvline(1.0, color="#00b4d8", ls=":", lw=1.2)
    ax.set_xlim(-2.1, 2.4)
    ax.set_ylim(0.0, 2.2)
    ax.set_xlabel(r"Outward-Aligned $(v_\parallel - v_{c,\parallel}) / v_A$")
    ax.set_ylabel(r"Perpendicular Speed $v_\perp / v_A$")
    ax.set_title("(a) Observed PSP SPAN-I 3D VDF Inside Helicity Barrier (Single-Connected Arc)")
    ax.legend(loc="upper right", fontsize=7.4, framealpha=0.90)
    ax.grid(True, alpha=0.22)

    # (b) Downstream Aligned SolO SWA-PAS VDF vs HCS Exhaust VDF
    ax = ax2[0, 1]
    if "solo_vp_va" in sh_data:
        ax.scatter(sh_data["solo_vp_va"], sh_data["solo_vperp_va"], c=sh_data["solo_u_obs"], cmap="viridis",
                   s=22, alpha=0.78, marker="o", label=r"Downstream Aligned SolO SWA-PAS ($131\,R_\odot$)")
    if "hcs_vp_va" in sh_hcs:
        ax.scatter(sh_hcs["hcs_vp_va"], sh_hcs["hcs_vperp_va"], facecolors="none", edgecolors="#d62728",
                   s=36, lw=1.0, alpha=0.75, marker="^", label="Perihelion HCS Crossing (Bimodal Exhaust)")
    ax.axvline(0.0, color="k", ls=":", lw=1.0)
    ax.set_xlim(-2.5, 2.8)
    ax.set_ylim(0.0, 2.5)
    ax.set_xlabel(r"Outward-Aligned $(v_\parallel - v_{c,\parallel}) / v_A$")
    ax.set_ylabel(r"Perpendicular Speed $v_\perp / v_A$")
    ax.set_title("(b) Downstream Relaxed SolO VDF vs. Perihelion HCS Exhaust")
    ax.legend(loc="upper right", fontsize=7.6, framealpha=0.92)
    ax.grid(True, alpha=0.22)

    # (c) Ensemble-Mean 3D Cubical Betti Curves beta_0(s) and beta_1(s)
    ax = ax2[1, 0]
    b0_in_l, b0_out_l, b0_hcs_l, b1_in_l, b1_hcs_l = [], [], [], [], []
    uopt_in_l, uopt_out_l, uopt_hcs_l = [], [], []
    for _, d5, _ in d5_list:
        inhb = d5["in_hb_csw"].astype(bool)
        outhb = d5["out_hb_csw"].astype(bool)
        hcs = d5["hcs_belt"].astype(bool)
        if np.any(inhb):
            b0_in_l.append(d5["beta0_curves"][inhb])
            b1_in_l.append(d5["beta1_curves"][inhb])
            uopt_in_l.append(d5["u_opt_va_obs"][inhb])
        if np.any(outhb):
            b0_out_l.append(d5["beta0_curves"][outhb])
            uopt_out_l.append(d5["u_opt_va_obs"][outhb])
        if np.any(hcs):
            b0_hcs_l.append(d5["beta0_curves"][hcs])
            b1_hcs_l.append(d5["beta1_curves"][hcs])
            uopt_hcs_l.append(d5["u_opt_va_obs"][hcs])

    b0_in_m = np.mean(np.vstack(b0_in_l), axis=0)
    b0_out_m = np.mean(np.vstack(b0_out_l), axis=0)
    b0_hcs_m = np.mean(np.vstack(b0_hcs_l), axis=0)
    b1_in_m = np.mean(np.vstack(b1_in_l), axis=0)
    b1_hcs_m = np.mean(np.vstack(b1_hcs_l), axis=0)

    ax.plot(s_grid, b0_hcs_m, "-^", ms=4, lw=2.1, color="#2ca02c", label=r"HCS Belt $\langle\beta_0(s)\rangle$ (Detached Peaks)")
    ax.plot(s_grid, b0_out_m, "-s", ms=3.5, lw=1.9, color="#1f77b4", label=r"Outside-Barrier $\langle\beta_0(s)\rangle$")
    ax.plot(s_grid, b0_in_m, "-o", ms=3.8, lw=2.2, color="#d62728", label=r"In-Barrier $\langle\beta_0(s)\rangle$ (Connected Bridge)")
    ax.plot(s_grid, b1_in_m, "--", lw=1.7, color="#d62728", alpha=0.8, label=r"In-Barrier $\langle\beta_1(s)\rangle$ (1-Cycles)")
    ax.plot(s_grid, b1_hcs_m, "--", lw=1.7, color="#2ca02c", alpha=0.8, label=r"HCS Belt $\langle\beta_1(s)\rangle$")
    ax.axhline(1.0, color="k", ls=":", lw=1.1)
    ax.set_xlabel(r"Superlevel Filtration Threshold $s \in [0.05, 0.95]$")
    ax.set_ylabel(r"Ensemble-Mean 3D Betti Numbers $\langle\beta_k(s)\rangle$")
    ax.set_title("(c) Exact 3D Cubical Persistent Homology Betti Curves Across Regimes")
    ax.legend(loc="upper right", fontsize=7.4, framealpha=0.92)
    ax.grid(True, alpha=0.25)

    # (d) Optimal wave-frame scattering center distribution u_opt / v_A
    ax = ax2[1, 1]
    uo_in = np.concatenate(uopt_in_l)
    uo_in = uo_in[np.isfinite(uo_in)]
    uo_out = np.concatenate(uopt_out_l)
    uo_out = uo_out[np.isfinite(uo_out)]
    bins_u = np.linspace(-1.0, 2.5, 28)
    ax.hist(uo_in, bins=bins_u, density=True, color="#d62728", alpha=0.45, edgecolor="#d62728", lw=1.3, label=f"In-Barrier (N={len(uo_in)})")
    if len(uo_out) > 10:
        ax.hist(uo_out, bins=bins_u, density=True, color="#1f77b4", alpha=0.38, edgecolor="#1f77b4", lw=1.3, label=f"Outside-Barrier (N={len(uo_out)})")
    ax.axvline(0.0, color="k", ls="--", lw=1.3, label="Bulk Plasma Frame ($0$)")
    ax.axvline(1.0, color="#00b4d8", ls="-.", lw=1.8, label=r"Outward Alfvén Frame ($+1.0\,v_A$)")
    ax.set_xlabel(r"Best-Fit Iso-Density Curvature Center $u_{\mathrm{opt}} / v_A$")
    ax.set_ylabel("Probability Density")
    ax.set_title("(d) Proton Diffusion Shell Center Shift Toward Outward Wave Frame")
    ax.legend(loc="upper right", fontsize=7.6, framealpha=0.92)
    ax.grid(True, alpha=0.25)

    f2_path = out_dir / "fig2_d5_phase_space_vdf_showcase.png"
    fig2.savefig(f2_path, bbox_inches="tight")
    plt.close(fig2)
    os.chmod(f2_path, 0o600)

    # ==================== FIG 3: D5 Population Census & Two-Spacecraft Flux-Tube Relaxation ====================
    fig3, ax3 = plt.subplots(2, 2, figsize=(14.4, 10.2), dpi=220)
    plt.subplots_adjust(hspace=0.34, wspace=0.27)

    w2_in_all, w2_out_all, w2_hcs_all = [], [], []
    pi0_in_all, pi0_out_all, pi0_hcs_all = [], [], []
    for _, d5, _ in d5_list:
        inhb = d5["in_hb_csw"].astype(bool)
        outhb = d5["out_hb_csw"].astype(bool)
        hcs = d5["hcs_belt"].astype(bool)
        w2_in_all.append(d5["w2_iso"][inhb])
        w2_out_all.append(d5["w2_iso"][outhb])
        w2_hcs_all.append(d5["w2_iso"][hcs])
        pi0_in_all.append(d5["pi0_excess"][inhb])
        pi0_out_all.append(d5["pi0_excess"][outhb])
        pi0_hcs_all.append(d5["pi0_excess"][hcs])

    w2_i = np.concatenate(w2_in_all); w2_i = w2_i[np.isfinite(w2_i)]
    w2_o = np.concatenate(w2_out_all); w2_o = w2_o[np.isfinite(w2_o)]
    w2_h = np.concatenate(w2_hcs_all); w2_h = w2_h[np.isfinite(w2_h)]
    p0_i = np.concatenate(pi0_in_all); p0_i = p0_i[np.isfinite(p0_i)]
    p0_o = np.concatenate(pi0_out_all); p0_o = p0_o[np.isfinite(p0_o)]
    p0_h = np.concatenate(pi0_hcs_all); p0_h = p0_h[np.isfinite(p0_h)]

    # (a) Boxplot of 3D Isometric Wasserstein Non-Maxwellianity W2_iso / v_th,c
    ax = ax3[0, 0]
    bp = ax.boxplot(
        [w2_i, w2_o, w2_h],
        tick_labels=[f"In-Barrier\n(N={len(w2_i)})", f"Out-Barrier\n(N={len(w2_o)})", f"HCS Belt\n(N={len(w2_h)})"],
        patch_artist=True, showfliers=False, widths=0.50,
    )
    for patch, col in zip(bp["boxes"], ["#d62728", "#1f77b4", "#2ca02c"]):
        patch.set_facecolor(col)
        patch.set_alpha(0.55)
    me_w2_s = full_res["d5_phase_space_tda_summary"]["in_barrier_vs_out_barrier_w2_dimless_bridging"]
    ax.set_ylabel(r"Thermal-Normalized $\widetilde{W}_2^{\mathrm{Max}} = W_2 / v_{\mathrm{th},c}$")
    ax.set_title(f"(a) Cyclotron Thermal Bridging ($\\Delta\\widetilde{{W}}_2 = {me_w2_s['reml_delta']:+.3f}, p = {me_w2_s['p_reml_onesided']:.2e}$)")
    ax.grid(True, alpha=0.25)

    # (b) Topological Discriminant Plane: Wave-Frame Resonant Shell A_res vs Detached-Peak Pi_0^(2)
    ax = ax3[0, 1]
    ar_in_all, ar_out_all, ar_hcs_all = [], [], []
    for _, d5, _ in d5_list:
        ar_in_all.append(d5["a_res_obs"][d5["in_hb_csw"].astype(bool)])
        ar_out_all.append(d5["a_res_obs"][d5["out_hb_csw"].astype(bool)])
        ar_hcs_all.append(d5["a_res_obs"][d5["hcs_belt"].astype(bool)])
    ar_i = np.concatenate(ar_in_all); ar_i = ar_i[np.isfinite(ar_i)]
    ar_o = np.concatenate(ar_out_all); ar_o = ar_o[np.isfinite(ar_o)]
    ar_h = np.concatenate(ar_hcs_all); ar_h = ar_h[np.isfinite(ar_h)]
    for nm, ax_x, px, col, mk in [
        ("In-Barrier (Wave-Frame AC Diffusion Arc)", ar_i, p0_i, "#d62728", "o"),
        ("Outside-Barrier Clean Wind", ar_o, p0_o, "#1f77b4", "s"),
        ("Perihelion HCS Belt (DC Reconnection Tearing)", ar_h, p0_h, "#2ca02c", "^"),
    ]:
        if len(ax_x) >= 5 and len(px) >= 5:
            mx, x25, x75 = np.median(ax_x), np.percentile(ax_x, 25), np.percentile(ax_x, 75)
            my, y25, y75 = np.median(px), np.percentile(px, 25), np.percentile(px, 75)
            ax.errorbar(mx, my, xerr=[[mx - x25], [x75 - mx]], yerr=[[my - y25], [y75 - my]],
                        fmt=mk, color=col, ms=8.5, lw=2.0, capsize=4, label=nm)
    ax.axhline(0.0, color="k", ls=":", lw=1.1, label="Single-Connected Bridge Baseline (0)")
    ax.set_xlabel(r"Outward Wave-Frame Resonant Shell Alignment $\mathcal{A}_{\mathrm{res}}$")
    ax.set_ylabel(r"Poisson-Excess Detached-Peak Prominence $\Pi_0^{(2)}$")
    ax.set_title("(b) Phase-Space Topological Discriminant: AC Resonant Arc vs. DC Tearing")
    ax.legend(loc="best", fontsize=7.6, framealpha=0.92)
    ax.grid(True, alpha=0.25)

    # (c) Two-Spacecraft Conserved Flux-Tube Wave-Frame Resonant Shell Relaxation (PSP -> SolO)
    ax = ax3[1, 0]
    cons_al = full_res["d5_phase_space_tda_summary"]["two_spacecraft_flux_tube_relaxation"]["conserved_streams"]
    cme_al = full_res["d5_phase_space_tda_summary"]["two_spacecraft_flux_tube_relaxation"]["quarantined_cme_streams"]
    palette = ["#d62728", "#1f77b4", "#9467bd", "#ff7f0e"]
    for idx_a, sa in enumerate(cons_al):
        c0 = palette[idx_a % len(palette)]
        r_pair = [sa["r_psp_med_rsun"], sa["r_solo_med_rsun"]]
        a_pair = [sa["psp_a_res_med"], sa["solo_a_res_med"]]
        ax.plot(r_pair, a_pair, "-o", color=c0, lw=2.2, ms=6.8,
                label=f"{sa['alignment_id']} ({r_pair[0]:.0f}→{r_pair[1]:.0f} $R_\\odot$)")
    for sa in cme_al:
        if sa["psp_a_res_med"] is not None and sa["solo_a_res_med"] is not None:
            ax.plot([sa["r_psp_med_rsun"], sa["r_solo_med_rsun"]], [sa["psp_a_res_med"], sa["solo_a_res_med"]],
                    "--x", color="gray", lw=1.6, ms=7, label=f"{sa['alignment_id']} (Quarantined CME)")
    ax.set_xscale("log")
    ax.set_xlabel(r"Heliocentric Distance $r$ [$R_\odot$]")
    ax.set_ylabel(r"Wave-Frame Resonant Shell Alignment $\mathcal{A}_{\mathrm{res}}$")
    ax.set_title("(c) Two-Spacecraft Resonant-Shell Relaxation (PSP → SolO)")
    ax.legend(loc="best", fontsize=7.6, framealpha=0.92)
    ax.grid(True, alpha=0.25)

    # (d) Two-Spacecraft Core Anisotropy & Resonant Shell Relaxation
    ax = ax3[1, 1]
    for idx_a, sa in enumerate(cons_al):
        c0 = palette[idx_a % len(palette)]
        r_pair = [sa["r_psp_med_rsun"], sa["r_solo_med_rsun"]]
        an_pair = [sa["psp_aniso_core_med"], sa["solo_aniso_core_med"]]
        ax.plot(r_pair, an_pair, "-s", color=c0, lw=2.1, ms=6.5, label=f"{sa['alignment_id']}")
    ax.axhline(1.0, color="k", ls="--", lw=1.2, label=r"Isotropic Equilibrium ($T_\perp / T_\parallel = 1$)")
    ax.set_xscale("log")
    ax.set_xlabel(r"Heliocentric Distance $r$ [$R_\odot$]")
    ax.set_ylabel(r"3D-Fitted Proton Core Anisotropy $T_{\perp,c} / T_{\parallel,c}$")
    ax.set_title("(d) Radial Pitch-Angle Isotropization Outside the Helicity Barrier")
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.92)
    ax.grid(True, alpha=0.25)

    f3_path = out_dir / "fig3_d5_population_and_flux_tube_relaxation.png"
    fig3.savefig(f3_path, bbox_inches="tight")
    plt.close(fig3)
    os.chmod(f3_path, 0o600)

    # ==================== FIG 4: Cross-Domain D4-D5 Coupling & 15-Fold LOEO Audit ====================
    fig4, ax4 = plt.subplots(2, 2, figsize=(14.4, 10.2), dpi=220)
    plt.subplots_adjust(hspace=0.34, wspace=0.27)

    # (a) Cross-domain coupling: Magnetic Holder Smoothness h_tr,perp^(2) vs 3D VDF W2_Max
    ax = ax4[0, 0]
    ch_arr = np.asarray(cross_h)
    cw_arr = np.asarray(cross_w2)
    cs_arr = np.asarray(cross_sigm)
    m_cr = np.isfinite(ch_arr) & np.isfinite(cw_arr) & (ch_arr > 0.4) & (ch_arr < 2.2)
    if int(np.sum(m_cr)) >= 15:
        rs_cw, p_cw = spearmanr(ch_arr[m_cr], cw_arr[m_cr])
        c_col = np.where(np.isfinite(cs_arr[m_cr]), cs_arr[m_cr], 0.5)
        sc4 = ax.scatter(ch_arr[m_cr], cw_arr[m_cr], c=c_col, cmap="plasma", s=20, alpha=0.72, vmin=0.3, vmax=0.98)
        plt.colorbar(sc4, ax=ax, fraction=0.045, pad=0.03, label=r"ICW Polarization $|\sigma_m|_{\max}$")
        # Binned trend
        q_edges = np.percentile(ch_arr[m_cr], np.linspace(5, 95, 7))
        bx_m, by_m = [], []
        for b0, b1 in zip(q_edges[:-1], q_edges[1:]):
            mb = m_cr & (ch_arr >= b0) & (ch_arr <= b1)
            if np.sum(mb) >= 4:
                bx_m.append(float(np.median(ch_arr[mb])))
                by_m.append(float(np.median(cw_arr[mb])))
        ax.plot(bx_m, by_m, "-o", color="#00f5d4", markeredgecolor="k", lw=2.4, ms=6.5,
                label=f"Binned Median ($r_s = {rs_cw:+.3f}, p = {p_cw:.2e}$)")
    ax.axvline(1.0, color="k", ls="--", lw=1.2, label="Lipschitz Smoothness ($h=1$)")
    ax.set_xlabel(r"Perpendicular Magnetic Smoothness $h_{\mathrm{tr},\perp}^{(2)}$ (D4)")
    ax.set_ylabel(r"3D Proton VDF Optimal-Transport Distance $\widetilde{W}_2^{\mathrm{Max}}$ (D5)")
    ax.set_title("(a) Configuration-Space Smoothing vs. Phase-Space Non-Maxwellianity")
    ax.legend(loc="best", fontsize=7.6, framealpha=0.92)
    ax.grid(True, alpha=0.25)

    # (b) Radial evolution of Inertial Onsager Roughness h_MHD(r) across 9.86 - 79.8 R_sun
    ax = ax4[0, 1]
    r_all = np.concatenate(cross_r)
    hm_all = np.concatenate(cross_hmhd)
    mr = np.isfinite(r_all) & np.isfinite(hm_all)
    if np.any(mr):
        rbins = np.geomspace(9.8, 78.0, 12)
        rc_l, hm_med_l, hm_25_l, hm_75_l = [], [], [], []
        for r0, r1 in zip(rbins[:-1], rbins[1:]):
            mb = mr & (r_all >= r0) & (r_all < r1)
            if np.sum(mb) >= 8:
                rc_l.append(math.sqrt(r0 * r1))
                hm_med_l.append(float(np.median(hm_all[mb])))
                hm_25_l.append(float(np.percentile(hm_all[mb], 25)))
                hm_75_l.append(float(np.percentile(hm_all[mb], 75)))
        ax.fill_between(rc_l, hm_25_l, hm_75_l, color="#ff7f0e", alpha=0.22)
        ax.plot(rc_l, hm_med_l, "-o", color="#ff7f0e", lw=2.2, ms=5.8, label=r"Open-CH Inertial $h_{\mathrm{MHD}}^{(2)}(r)$")
    ax.axhline(1.0 / 3.0, color="#d62728", ls="--", lw=1.4, label=r"Kolmogorov / Onsager $h = 1/3$")
    ax.axhline(0.25, color="#1f77b4", ls=":", lw=1.4, label=r"Iroshnikov–Kraichnan / Boldyrev $h = 1/4$")
    ax.axvspan(9.8, 18.8, color="gold", alpha=0.14, label=r"Sub-Alfvénic Corona ($\leq 18.8\,R_\odot$)")
    ax.set_xscale("log")
    ax.set_ylim(0.12, 0.52)
    ax.set_xlabel(r"Heliocentric Distance $r$ [$R_\odot$]")
    ax.set_ylabel(r"MHD Inertial-Range Hölder Roughness $h_{\mathrm{MHD}}^{(2)}$")
    ax.set_title(r"(b) Radial Persistence of Spontaneous-Stochasticity Roughness (9.86–78 $R_\odot$)")
    ax.legend(loc="upper right", fontsize=7.5, framealpha=0.92)
    ax.grid(True, alpha=0.25)

    # (c) 15-Fold LOEO Audit of D4 Transition Smoothness Jump Delta_h_tr,perp^(2)
    ax = ax4[1, 0]
    xf = np.arange(len(loeo_rows))
    dh_f = [r["d4_delta_h_o2"] for r in loeo_rows]
    se_f = [r["d4_se_h_o2"] for r in loeo_rows]
    ax.errorbar(xf, dh_f, yerr=[1.96 * s for s in se_f], fmt="o", color="#d62728", ms=5.8, capsize=3, lw=1.5, label="LOEO REML Jump (±95% CI)")
    ax.axhline(0.10, color="#2ca02c", ls="--", lw=1.4, label="Pre-Registered Threshold (+0.10)")
    ax.axhline(0.0, color="k", ls=":", lw=1.1)
    ax.set_xticks(xf)
    ax.set_xticklabels([f"-{r['omitted_encounter']}" for r in loeo_rows], rotation=32, fontsize=7.8)
    ax.set_ylabel(r"REML Smoothness Jump $\Delta h_{\mathrm{tr},\perp}^{(2)}$")
    ax.set_title("(c) 15-Fold LOEO Stability: Direction 3 Smoothness Jump")
    ax.legend(loc="best", fontsize=7.8)
    ax.grid(True, alpha=0.25)

    # (d) 15-Fold LOEO Audit of D5 Wave-Frame Resonant Shell Jump Delta_A_res
    ax = ax4[1, 1]
    dw_f = [r["d5_delta_a_res"] for r in loeo_rows]
    sw_f = [r["d5_se_a_res"] for r in loeo_rows]
    ax.errorbar(xf, dw_f, yerr=[1.96 * s for s in sw_f], fmt="s", color="#9467bd", ms=5.8, capsize=3, lw=1.5, label=r"LOEO REML $\Delta\mathcal{A}_{\mathrm{res}}$ (±95% CI)")
    ax.axhline(0.05, color="#2ca02c", ls="--", lw=1.3, label="Resonant Alignment Threshold (+0.05)")
    ax.axhline(0.0, color="k", ls=":", lw=1.1)
    ax.set_xticks(xf)
    ax.set_xticklabels([f"-{r['omitted_encounter']}" for r in loeo_rows], rotation=32, fontsize=7.8)
    ax.set_ylabel(r"REML Resonant-Shell Jump $\Delta\mathcal{A}_{\mathrm{res}}$")
    ax.set_title("(d) 15-Fold LOEO Stability: Direction 1 Resonant Shell Alignment")
    ax.legend(loc="best", fontsize=7.8)
    ax.grid(True, alpha=0.25)

    f4_path = out_dir / "fig4_g7_loeo_and_joint_coupling.png"
    fig4.savefig(f4_path, bbox_inches="tight")
    plt.close(fig4)
    os.chmod(f4_path, 0o600)

    return {
        "fig1_d4_rough_to_smooth_multifractal": str(f1_path.name),
        "fig2_d5_phase_space_vdf_showcase": str(f2_path.name),
        "fig3_d5_population_and_flux_tube_relaxation": str(f3_path.name),
        "fig4_g7_loeo_and_joint_coupling": str(f4_path.name),
    }


def main() -> int:
    t0 = time.time()
    g6_verdict = json.loads((RUNS_G6_ROOT / "gate_g6_population_verdict_and_loeo.json").read_text())
    # Map alignment_id -> alignment closure record from summary_g6_E*.json
    g6_aligns: dict[str, dict[str, Any]] = {}
    for enc_num in range(10, 25):
        enc = f"E{enc_num}"
        sg6 = json.loads((RUNS_G6_ROOT / f"summary_g6_{enc}.json").read_text())
        for al in sg6.get("c1_alignment_results", []):
            g6_aligns[al["alignment_id"]] = al

    d4_list = []
    d5_list = []
    per_enc_table = []

    for enc_num in range(10, 25):
        enc = f"E{enc_num}"
        d4_npz = dict(np.load(RUNS_G7_ROOT / f"d4_rough_geometry_{enc}.npz"))
        d4_sum = json.loads((RUNS_G7_ROOT / f"summary_d4_{enc}.json").read_text())
        d5_npz = dict(np.load(RUNS_G7_ROOT / f"d5_phase_space_tda_{enc}.npz"))
        d5_sum = json.loads((RUNS_G7_ROOT / f"summary_d5_{enc}.json").read_text())
        d4_list.append((enc, d4_npz))
        d5_list.append((enc, d5_npz, d5_sum))
        per_enc_table.append({"encounter": enc, "d4": d4_sum, "d5": d5_sum})

    print("=== Computing Full 15-Encounter Gate G7 Synthesis (5,000 Block Permutations) ===", flush=True)
    full_res = evaluate_g7_subset(d4_list, d5_list, g6_aligns, n_perm=5000)

    # Cross-domain correlation summary (oblique theta_BV > 40 deg so h_tr_perp measures perpendicular cascade)
    ch_l, cw_l, ca_l = [], [], []
    for (enc, d4), (_, d5, _) in zip(d4_list, d5_list):
        csw = d4["d1_clean_sw"].astype(bool) & d4["in_mag_win"].astype(bool) & (d4["theta_bv_deg"] > 40.0)
        t10 = d4["t_unix"]
        tv = d5["t_unix"][d5["valid"].astype(bool)]
        w2v = d5["w2_iso"][d5["valid"].astype(bool)]
        anv = d5["aniso_core"][d5["valid"].astype(bool)]
        for i in np.where(csw & np.isfinite(d4["h_tr_o2"]))[0]:
            mv = np.abs(tv - t10[i]) <= 300.0
            if int(np.sum(mv)) >= 2:
                ch_l.append(float(d4["h_tr_o2"][i]))
                cw_l.append(float(np.nanmedian(w2v[mv])))
                ca_l.append(float(np.nanmedian(anv[mv])))
    rs_hw2, p_hw2 = spearmanr(ch_l, cw_l) if len(ch_l) >= 15 else (np.nan, 1.0)
    rs_han, p_han = spearmanr(ch_l, ca_l) if len(ch_l) >= 15 else (np.nan, 1.0)

    print("=== Running 15-Fold Leave-One-Encounter-Out (LOEO) Sensitivity Audit ===", flush=True)
    loeo_rows = []
    for k_omit in range(15):
        enc_omit = d4_list[k_omit][0]
        sub_d4 = [x for idx, x in enumerate(d4_list) if idx != k_omit]
        sub_d5 = [x for idx, x in enumerate(d5_list) if idx != k_omit]
        sub_res = evaluate_g7_subset(sub_d4, sub_d5, g6_aligns, n_perm=0)
        h_j = sub_res["d4_rough_to_smooth_summary"]["transition_order2_holder_jump"]
        a_j = sub_res["d5_phase_space_tda_summary"]["in_barrier_vs_out_barrier_wave_frame_a_res"]
        w_j = sub_res["d5_phase_space_tda_summary"]["in_barrier_vs_out_barrier_w2_dimless_bridging"]
        loeo_rows.append({
            "omitted_encounter": enc_omit,
            "d4_pass": sub_res["d4_pass"],
            "d5_pass": sub_res["d5_pass"],
            "d4_delta_h_o2": h_j["reml_delta"],
            "d4_se_h_o2": h_j["reml_se"],
            "d4_p_reml": h_j["p_reml_onesided"],
            "d5_delta_a_res": a_j["reml_delta"],
            "d5_se_a_res": a_j["reml_se"],
            "d5_p_a_res_reml": a_j["p_reml_onesided"],
            "d5_delta_w2_dimless": w_j["reml_delta"],
            "d5_se_w2_dimless": w_j["reml_se"],
        })

    print("=== Rendering 4 Publication-Grade Gate G7 Figures ===", flush=True)
    figs = render_g7_figures(d4_list, d5_list, full_res, loeo_rows, RUNS_G7_ROOT)

    out_payload = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "walltime_seconds": round(time.time() - t0, 2),
        "adr_reference": "docs/adr/0003-rough-field-multifractal-and-phase-space-topology-census.md",
        "gate_g6_baseline_quadrant": g6_verdict.get("population_verdict_summary", {}).get("quadrant_verdict"),
        "d4_pass": full_res["d4_pass"],
        "d5_pass": full_res["d5_pass"],
        "loeo_d4_invariant_15of15": bool(all(r["d4_pass"] == full_res["d4_pass"] for r in loeo_rows)),
        "loeo_d5_invariant_15of15": bool(all(r["d5_pass"] == full_res["d5_pass"] for r in loeo_rows)),
        "cross_domain_coupling_10min_paired": {
            "n_paired_10min_bins": len(ch_l),
            "spearman_r_h_tr_vs_w2_max": round(float(rs_hw2), 4),
            "p_two_sided_h_tr_vs_w2_max": float(p_hw2),
            "spearman_r_h_tr_vs_core_aniso": round(float(rs_han), 4),
            "p_two_sided_h_tr_vs_core_aniso": float(p_han),
        },
        "population_results": full_res,
        "loeo_15fold_audit": loeo_rows,
        "per_encounter_summaries": per_enc_table,
        "figures": figs,
    }
    out_json = RUNS_G7_ROOT / "gate_g7_topology_and_roughness_verdict.json"
    out_json.write_text(json.dumps(out_payload, indent=2))
    os.chmod(out_json, 0o600)
    print(f"=== GATE G7 SYNTHESIS COMPLETE IN {out_payload['walltime_seconds']} s: D4={full_res['d4_pass']}, D5={full_res['d5_pass']} ===", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
