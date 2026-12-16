#!/usr/bin/env python3
"""
Direction 1 (D5): 15-Encounter 3D Velocity-Space Topology & Optimal-Transport Census (SGE Array 1..15).

Evaluates:
1. All 36,691 co-added unclipped 3D SPAN-I VDFs across E10-E24 (8x32x8 orthogonal (phi, E, theta)
   lattice, integer DATA counts >= 4, TPS anode masked), paired 1-to-1 with a parametric detector-
   matched Poisson Monte-Carlo synthetic VDF drawn from each VDF's fitted 10-parameter 3D Core+Beam
   bi-Maxwellian:
   - Isometric 3D Sliced-2-Wasserstein & Debiased Sinkhorn kinetic free-energy distances
     (W2_Max / v_th,c, W2_biMax / v_th,c, and Poisson-excess Delta_W2_excess);
   - Exact 3D cubical superlevel-set Persistent Homology (H_0 Elder-Rule Union-Find detached-peak
     prominence Pi_0^(2), Persistent Entropy E_PH0, Alexander-dual H_2 cavities relative to outer +
     TPS boundary, and exact Euler-derived beta_0(s), beta_1(s), beta_2(s) Betti curves);
   - Switchback-fold-aware outward wave-frame Cyclotron-Resonant Diffusion Shell variance reduction
     (A_res, sunward-core A_res_core, and optimal scattering center u_opt / v_A).
2. Co-aligned downstream Solar Orbiter SWA-PAS 3D VDFs (11x9x96 unobstructed sunward lattice, 56 s
   co-added integration window matching PSP's 16x3.5s = 56 s) across the frozen Gate G5 PSP-SolO
   radial alignments on E10, E11, E13, and E15.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import cdflib
import numpy as np
from scipy.ndimage import median_filter
from scipy.optimize import least_squares

os.umask(0o077)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from phase_space_tda import (
    S_GRID_BETTI,
    compute_wave_frame_resonant_arc_score,
    cubical_superlevel_ph_3d,
    debiased_sinkhorn_w2_3d,
    sliced_wasserstein_3d,
)

_coronal_root = os.environ.get("CORONAL_ROOT")
if not _coronal_root:
    raise RuntimeError("CORONAL_ROOT is not set. Source activate_env.sh on HPC before running.")
CORONAL_ROOT = Path(_coronal_root)
CATALOG_DATA_ROOT = CORONAL_ROOT / "data" / "catalog"
RUNS_G5_ROOT = CORONAL_ROOT / "runs" / "catalog_g5"
RUNS_G6_ROOT = CORONAL_ROOT / "runs" / "catalog_g6"
RUNS_G7_ROOT = CORONAL_ROOT / "runs" / "topology_g7"

EV_TO_J = 1.602176634e-19
M_P = 1.67262192369e-27
MU_0 = 4.0e-7 * math.pi


def epoch_to_unix(ep: np.ndarray) -> np.ndarray:
    arr = np.asarray(ep)
    if arr.size == 0:
        return np.array([], dtype=np.float64)
    if arr.size > 2 and arr.dtype == np.int64:
        good = arr > 0
        if np.all(good):
            t0 = float(np.asarray(cdflib.cdfepoch.unixtime(arr[:1])).reshape(-1)[0])
            return t0 + (arr - arr[0]).astype(np.float64) * 1.0e-9
    return np.asarray(cdflib.cdfepoch.unixtime(arr), dtype=np.float64).reshape(-1)


def load_concat_cdf(files: list[Path], var_names: list[str], epoch_var: str = "Epoch") -> dict[str, np.ndarray]:
    out: dict[str, list[np.ndarray]] = {epoch_var: []}
    for v in var_names:
        out[v] = []
    for fp in sorted(files):
        try:
            cdf = cdflib.CDF(str(fp))
            info = cdf.cdf_info()
            avail = set(info.zVariables) | set(info.rVariables)
            if epoch_var not in avail:
                continue
            raw_ep = cdf.varget(epoch_var)
            if raw_ep is None or np.size(raw_ep) == 0:
                continue
            ep = epoch_to_unix(raw_ep)
            n_rec = len(ep)
            if n_rec == 0:
                continue
            out[epoch_var].append(ep)
            for v in var_names:
                if v in avail:
                    raw_v = cdf.varget(v)
                    if raw_v is None or np.size(raw_v) == 0:
                        out[v].append(np.full((n_rec,), np.nan, dtype=np.float64))
                        continue
                    arr = np.asarray(raw_v, dtype=np.float64)
                    if arr.ndim == 0:
                        arr = np.full((n_rec,), float(arr), dtype=np.float64)
                    elif arr.shape[0] != n_rec:
                        arr = np.repeat(arr if arr.shape[0] == 1 else arr[np.newaxis, ...], n_rec, axis=0)
                    out[v].append(arr)
                else:
                    out[v].append(np.full((n_rec,), np.nan, dtype=np.float64))
        except Exception:
            continue
    if not out[epoch_var]:
        return {}
    merged = {k: np.concatenate(v, axis=0) for k, v in out.items()}
    order = np.argsort(merged[epoch_var])
    return {k: val[order] for k, val in merged.items()}


def _evaluate_psp_3d_vdf_tda(args: tuple) -> dict[str, Any]:
    """
    Analyze one 16-sweep co-added PSP SPAN-I 3D VDF on its exact (8, 32, 8) = (phi, E, theta) lattice
    plus its detector-exact parametric Poisson bi-Maxwellian null counterpart.
    """
    (
        vdf_idx,
        t_u,
        ef_bar_flat,
        cnt_sum_flat,
        k_sweeps,
        en_flat,
        th_flat,
        ph_flat,
        phi_tps_anode,
        b_inst,
        n_qtn_cal,
        temp_l3,
        sign_convention,
        sgn_fold,
    ) = args

    invalid_out = {"vdf_idx": vdf_idx, "t_unix": t_u, "valid": False}
    b_mag_nt = float(np.linalg.norm(b_inst))
    if not np.isfinite(b_mag_nt) or b_mag_nt < 1.0:
        return invalid_out

    sh3 = (8, 32, 8)
    ef_3d = ef_bar_flat.reshape(sh3)
    cnt_3d = cnt_sum_flat.reshape(sh3)
    en_3d = en_flat.reshape(sh3)
    th_3d = th_flat.reshape(sh3)
    ph_3d = ph_flat.reshape(sh3)

    valid_domain_3d = (
        np.isfinite(en_3d) & (en_3d > 140.0)
        & np.isfinite(th_3d) & np.isfinite(ph_3d)
        & (np.abs(ph_3d - phi_tps_anode) > 2.0)
    )
    if int(np.sum(valid_domain_3d & (cnt_3d >= 4.0) & (ef_3d > 0.0))) < 14:
        return invalid_out

    # Spherical velocity coordinates & exact Jacobian volume element d^3v = v^2 dv cos(theta) dtheta dphi
    th_rad = np.deg2rad(th_3d)
    ph_rad = np.deg2rad(ph_3d)
    spd_3d = np.sqrt(2.0 * np.maximum(en_3d, 1.0) * EV_TO_J / M_P)  # m/s
    vx_3d = sign_convention * spd_3d * np.cos(th_rad) * np.cos(ph_rad)
    vy_3d = sign_convention * spd_3d * np.cos(th_rad) * np.sin(ph_rad)
    vz_3d = sign_convention * spd_3d * np.sin(th_rad)

    dv_1d = np.abs(np.gradient(spd_3d[0, :, 0]))
    dth_1d = np.abs(np.gradient(th_rad[0, 0, :]))
    dph_1d = np.abs(np.gradient(ph_rad[:, 0, 0]))
    d3v_3d = (
        (spd_3d**2)
        * dv_1d[None, :, None]
        * np.maximum(np.cos(th_rad), 0.05)
        * dth_1d[None, None, :]
        * dph_1d[:, None, None]
    )

    # Convert differential energy flux EFLUX [eV / (cm^2 s sr eV)] to phase-space density f [s^3 m^-6]:
    # J_E = (2 * E_J^2 / m_p^2) * 1e-4 * f  ->  f = J_E / prefac
    prefac_3d = (2.0 * (np.maximum(en_3d, 1.0) * EV_TO_J) ** 2) / (M_P**2 * 1e4)
    f_obs_3d = np.where(valid_domain_3d & (ef_3d > 0), ef_3d / prefac_3d, 0.0)

    # Calibrate smooth per-energy sensitivity G(E) = ef_bar / cnt_sum so expected counts lambda_bi
    # are defined everywhere on the 3D grid (including zero-count wings)
    cal_m = valid_domain_3d & (cnt_3d >= 2.0) & (ef_3d > 0.0)
    if int(np.sum(cal_m)) < 8:
        return invalid_out
    poly_g = np.polyfit(np.log(en_3d[cal_m]), np.log(ef_3d[cal_m] / cnt_3d[cal_m]), deg=1)
    g_cal_3d = np.exp(np.polyval(poly_g, np.log(np.maximum(en_3d, 10.0))))

    # Peak shell selection for robust 10-param 3D Core + Beam fit
    pk_flat = int(np.argmax(np.where(valid_domain_3d, ef_3d, -1.0)))
    pk_loc = np.unravel_index(pk_flat, sh3)
    e_pk = float(en_3d[pk_loc])
    th_pk = float(th_3d[pk_loc])
    ph_pk = float(ph_3d[pk_loc])

    p_shell = (
        valid_domain_3d
        & (en_3d >= 0.42 * e_pk) & (en_3d <= 2.10 * e_pk)
        & (np.abs(th_3d - th_pk) <= 45.0) & (np.abs(ph_3d - ph_pk) <= 45.0)
    )
    if int(np.sum(p_shell & (ef_3d > 0))) < 12:
        return invalid_out

    ef_fit = np.maximum(ef_3d[p_shell], 0.0)
    v_fit = np.column_stack([vx_3d[p_shell], vy_3d[p_shell], vz_3d[p_shell]])
    pf_fit = prefac_3d[p_shell]
    scale_ef = float(np.max(ef_fit))
    if scale_ef <= 0:
        return invalid_out

    core_top = ef_fit >= 0.25 * scale_ef
    if int(np.sum(core_top)) >= 3:
        w_c = ef_fit[core_top] ** 2
        vc0_ms = np.sum(v_fit[core_top] * w_c[:, None], axis=0) / np.sum(w_c)
    else:
        vc0_ms = v_fit[int(np.argmax(ef_fit))]

    # Outward Alfven wave propagation unit vector e_out in instrument frame (switchback-fold aware!)
    b_hat = b_inst / b_mag_nt
    if sgn_fold * float(np.dot(b_hat, vc0_ms)) < 0.0:
        b_hat = -b_hat

    va_kms = (b_mag_nt * 1e-9) / math.sqrt(MU_0 * max(n_qtn_cal, 5.0) * 1e6 * M_P) / 1e3
    t_init = float(np.clip(temp_l3 if np.isfinite(temp_l3) else 40.0, 5.0, 300.0))
    f_pk_est = scale_ef / max(float(pf_fit[int(np.argmax(ef_fit))]), 1e-30)

    p0 = np.array([
        math.log(max(f_pk_est, 1e-25)),
        0.0, 0.0, 0.0,
        1.25 * t_init, 0.80 * t_init,
        0.10, min(max(0.90 * va_kms, 35.0), 260.0),
        1.40 * t_init, 1.00 * t_init,
    ], dtype=np.float64)
    lb = np.array([p0[0] - 8.0, -85.0, -85.0, -85.0, 1.5, 1.5, 0.0, 5.0, 2.0, 2.0])
    ub = np.array([p0[0] + 8.0, +85.0, +85.0, +85.0, 650.0, 650.0, 0.85, 440.0, 850.0, 850.0])
    p0 = np.clip(p0, lb + 1e-4, ub - 1e-4)

    def eval_f_3d(params: np.ndarray, vx: np.ndarray, vy: np.ndarray, vz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        log_ac, dvx, dvy, dvz, t_perp_c, t_para_c, f_bm, vd_kms, t_perp_b, t_para_b = params
        ac = math.exp(log_ac)
        vc = vc0_ms + np.array([dvx, dvy, dvz]) * 1e3
        dv0 = vx - vc[0]
        dv1 = vy - vc[1]
        dv2 = vz - vc[2]
        vp = dv0 * b_hat[0] + dv1 * b_hat[1] + dv2 * b_hat[2]
        vperp_sq = np.maximum(dv0**2 + dv1**2 + dv2**2 - vp**2, 0.0)
        vd = vd_kms * 1e3
        f_c = ac * np.exp(-(vp**2) / (2.0 * t_para_c * EV_TO_J / M_P) - vperp_sq / (2.0 * t_perp_c * EV_TO_J / M_P))
        f_b = (ac * f_bm) * np.exp(
            -((vp - vd) ** 2) / (2.0 * t_para_b * EV_TO_J / M_P) - vperp_sq / (2.0 * t_perp_b * EV_TO_J / M_P)
        )
        return f_c, f_c + f_b

    try:
        res = least_squares(
            lambda p: (pf_fit * eval_f_3d(p, v_fit[:, 0], v_fit[:, 1], v_fit[:, 2])[1] - ef_fit) / scale_ef,
            p0, bounds=(lb, ub), method="trf", max_nfev=150,
        )
        if not res.success:
            return invalid_out
        p_opt = res.x
    except Exception:
        return invalid_out

    _, dvx, dvy, dvz, t_perp_c, t_para_c, f_bm, vd_kms, t_perp_b, t_para_b = p_opt
    vc_ms = vc0_ms + np.array([dvx, dvy, dvz]) * 1e3
    t_core_iso = (2.0 * t_perp_c + t_para_c) / 3.0
    v_th_c_kms = math.sqrt(2.0 * max(t_core_iso, 1.0) * EV_TO_J / M_P) / 1e3

    f_core_3d, f_bimax_3d = eval_f_3d(p_opt, vx_3d, vy_3d, vz_3d)
    f_core_3d = np.where(valid_domain_3d, f_core_3d, 0.0)
    f_bimax_3d = np.where(valid_domain_3d, f_bimax_3d, 0.0)

    # Also build isotropic Maxwellian reference at core center & core scalar temperature T_core
    dvx_c = vx_3d - vc_ms[0]
    dvy_c = vy_3d - vc_ms[1]
    dvz_c = vz_3d - vc_ms[2]
    dv_sq_3d = dvx_c**2 + dvy_c**2 + dvz_c**2
    f_iso_3d = np.where(
        valid_domain_3d,
        math.exp(p_opt[0]) * np.exp(-dv_sq_3d / (2.0 * max(t_core_iso, 1.0) * EV_TO_J / M_P)),
        0.0,
    )

    # Parametric detector-matched Poisson null draw from fitted 3D bi-Maxwellian
    rng = np.random.default_rng(20261203 + int(vdf_idx) * 17)
    lam_bi_3d = np.where(valid_domain_3d, np.clip((prefac_3d * f_bimax_3d) / np.maximum(g_cal_3d, 1e-30), 0.0, 1e8), 0.0)
    cnt_null_3d = rng.poisson(lam_bi_3d).astype(np.float64)
    f_null_3d = np.where(valid_domain_3d & (cnt_null_3d > 0), (cnt_null_3d * g_cal_3d) / prefac_3d, 0.0)

    # Active >= 4-count Poisson-guarded masks for Observed and Null VDFs
    act_obs = valid_domain_3d & (cnt_3d >= 4.0) & (f_obs_3d > 0.0)
    act_null = valid_domain_3d & (cnt_null_3d >= 4.0) & (f_null_3d > 0.0)
    act_ref = valid_domain_3d & (lam_bi_3d >= 0.5)
    if int(np.sum(act_obs)) < 12 or int(np.sum(act_ref)) < 12:
        return invalid_out

    # Core-centered velocity coordinates in km/s aligned with (e_perp1, e_perp2, e_out)
    ref_ax = np.array([0.0, 0.0, 1.0]) if abs(b_hat[2]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(ref_ax, b_hat)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(b_hat, e1)

    v_para_kms_3d = (dvx_c * b_hat[0] + dvy_c * b_hat[1] + dvz_c * b_hat[2]) / 1e3
    v_p1_kms_3d = (dvx_c * e1[0] + dvy_c * e1[1] + dvz_c * e1[2]) / 1e3
    v_p2_kms_3d = (dvx_c * e2[0] + dvy_c * e2[1] + dvz_c * e2[2]) / 1e3
    v_perp_kms_3d = np.sqrt(v_p1_kms_3d**2 + v_p2_kms_3d**2)

    pts_obs = np.column_stack([v_p1_kms_3d[act_obs], v_p2_kms_3d[act_obs], v_para_kms_3d[act_obs]])
    w_obs = f_obs_3d[act_obs] * d3v_3d[act_obs]

    pts_ref = np.column_stack([v_p1_kms_3d[act_ref], v_p2_kms_3d[act_ref], v_para_kms_3d[act_ref]])
    w_iso = f_iso_3d[act_ref] * d3v_3d[act_ref]
    w_core = f_core_3d[act_ref] * d3v_3d[act_ref]
    w_bi = f_bimax_3d[act_ref] * d3v_3d[act_ref]

    w2_iso = sliced_wasserstein_3d(pts_obs, w_obs, pts_ref, w_iso) / v_th_c_kms
    w2_core = sliced_wasserstein_3d(pts_obs, w_obs, pts_ref, w_core) / v_th_c_kms
    w2_bi_obs = sliced_wasserstein_3d(pts_obs, w_obs, pts_ref, w_bi) / v_th_c_kms
    sk_iso = debiased_sinkhorn_w2_3d(pts_obs, w_obs, pts_ref, w_iso) / v_th_c_kms

    if int(np.sum(act_null)) >= 10:
        pts_null = np.column_stack([v_p1_kms_3d[act_null], v_p2_kms_3d[act_null], v_para_kms_3d[act_null]])
        w_null = f_null_3d[act_null] * d3v_3d[act_null]
        w2_bi_null = sliced_wasserstein_3d(pts_null, w_null, pts_ref, w_bi) / v_th_c_kms
    else:
        w2_bi_null = w2_bi_obs

    # Normalized superlevel log-density field u in [0, 1] above 4-count Poisson floor
    def _build_norm_u(f3: np.ndarray, mask3: np.ndarray) -> np.ndarray:
        if int(np.sum(mask3)) < 4:
            return np.zeros_like(f3)
        lf = np.log(np.maximum(f3[mask3], 1e-35))
        lmin, lmax = float(np.min(lf)), float(np.max(lf))
        if lmax - lmin < 0.25:
            return np.zeros_like(f3)
        u = np.zeros_like(f3)
        u[mask3] = np.clip((np.log(np.maximum(f3[mask3], 1e-35)) - lmin) / (lmax - lmin), 0.0, 1.0)
        return u

    u_obs_3d = _build_norm_u(f_obs_3d, act_obs)
    u_null_3d = _build_norm_u(f_null_3d, act_null)

    ph_obs = cubical_superlevel_ph_3d(u_obs_3d, valid_domain_3d, S_GRID_BETTI)
    ph_null = cubical_superlevel_ph_3d(u_null_3d, valid_domain_3d, S_GRID_BETTI)

    res_obs = compute_wave_frame_resonant_arc_score(
        v_para_kms_3d[act_obs], v_perp_kms_3d[act_obs], np.log(f_obs_3d[act_obs]), va_kms
    )
    if int(np.sum(act_null)) >= 12:
        res_null = compute_wave_frame_resonant_arc_score(
            v_para_kms_3d[act_null], v_perp_kms_3d[act_null], np.log(f_null_3d[act_null]), va_kms
        )
    else:
        res_null = {"a_res_score": np.nan, "a_res_core_sunward": np.nan, "u_opt_over_va": np.nan}

    return {
        "vdf_idx": vdf_idx,
        "t_unix": t_u,
        "valid": True,
        "va_kms": va_kms,
        "v_th_c_kms": v_th_c_kms,
        "aniso_core": float(t_perp_c / max(t_para_c, 0.5)),
        "nb_over_nc": float(f_bm * (t_perp_b * math.sqrt(t_para_b)) / (t_perp_c * math.sqrt(t_para_c))),
        "vd_over_va": float(abs(vd_kms) / max(va_kms, 1.0)),
        "w2_iso": w2_iso,
        "w2_core_bimax": w2_core,
        "w2_bimax_obs": w2_bi_obs,
        "w2_bimax_null": w2_bi_null,
        "w2_excess_null": w2_bi_obs - w2_bi_null,
        "sinkhorn_iso": sk_iso,
        "p0_second_obs": ph_obs["p0_second"],
        "p0_second_null": ph_null["p0_second"],
        "pi0_excess": ph_obs["p0_second"] - ph_null["p0_second"],
        "ent_h0_obs": ph_obs["persistent_entropy_h0"],
        "ent_h0_null": ph_null["persistent_entropy_h0"],
        "beta1_max_obs": ph_obs["beta1_max"],
        "beta1_int_obs": ph_obs["beta1_integral"],
        "beta1_int_null": ph_null["beta1_integral"],
        "p2_cav_obs": ph_obs["p2_cavity_max"],
        "a_res_obs": res_obs["a_res_score"],
        "a_res_null": res_null["a_res_score"],
        "a_res_excess": res_obs["a_res_score"] - res_null["a_res_score"]
        if (np.isfinite(res_obs["a_res_score"]) and np.isfinite(res_null["a_res_score"])) else np.nan,
        "a_res_core_obs": res_obs["a_res_core_sunward"],
        "a_res_core_excess": res_obs["a_res_core_sunward"] - res_null["a_res_core_sunward"]
        if (np.isfinite(res_obs["a_res_core_sunward"]) and np.isfinite(res_null["a_res_core_sunward"])) else np.nan,
        "u_opt_va_obs": res_obs["u_opt_over_va"],
        "beta0_curve": ph_obs["beta0_curve"],
        "beta1_curve": ph_obs["beta1_curve"],
        "beta2_curve": ph_obs["beta2_curve"],
        # Compact 2D slice data if chosen for showcase
        "_vp_va": (v_para_kms_3d[act_obs] / max(va_kms, 1.0)).astype(np.float32),
        "_vperp_va": (v_perp_kms_3d[act_obs] / max(va_kms, 1.0)).astype(np.float32),
        "_u_obs": u_obs_3d[act_obs].astype(np.float32),
    }


def _evaluate_solo_pas_3d_vdf_tda(args: tuple) -> dict[str, Any]:
    """
    Analyze one 14-sweep (56 s) co-added Solar Orbiter SWA-PAS 3D VDF on its (11, 9, 96) = (az, el, E)
    unobstructed sunward lattice rotated to RTN via PAS_to_RTN.
    """
    vdf_idx, t_u, f_bar_3d, tot_cnt_sum, en_1d, az_1d, el_1d, rot_pas_to_rtn, b_rtn_nt, sgn_br_bg, np_cm3, tp_ev = args
    invalid_out = {"vdf_idx": vdf_idx, "t_unix": t_u, "valid": False}
    b_mag_nt = float(np.linalg.norm(b_rtn_nt))
    if not np.isfinite(b_mag_nt) or b_mag_nt < 0.2 or tot_cnt_sum < 200.0:
        return invalid_out

    sh3 = f_bar_3d.shape  # (11, 9, N_E)
    az_g, el_g, en_g = np.meshgrid(az_1d, el_1d, en_1d, indexing="ij")
    base_dom = np.isfinite(en_g) & (en_g > 150.0) & (en_g < 6500.0) & np.isfinite(f_bar_3d)
    if not np.any(base_dom & (f_bar_3d > 0)):
        return invalid_out
    # Locate proton E_pk first and excise E/q >= 1.72 * E_pk He2+ alpha-particle ghost peak
    # (since SolO SWA-PAS is an E/q analyzer without SPAN-I's time-of-flight mass separation)
    ef_init = np.where(base_dom, (en_g**2) * np.maximum(f_bar_3d, 0.0), -1.0)
    pk_init = np.unravel_index(int(np.argmax(ef_init)), sh3)
    e_pk = float(en_g[pk_init])
    valid_domain_3d = (
        np.isfinite(en_g)
        & (en_g >= max(150.0, 0.32 * e_pk))
        & (en_g <= 1.72 * e_pk)
        & np.isfinite(f_bar_3d)
    )

    az_r = np.deg2rad(az_g)
    el_r = np.deg2rad(el_g)
    spd = np.sqrt(2.0 * np.maximum(en_g, 1.0) * EV_TO_J / M_P)
    # In PAS look frame, solar wind ions travel along -u_look; PAS_to_RTN maps PAS -> RTN
    ux_pas = -spd * np.cos(el_r) * np.cos(az_r)
    uy_pas = -spd * np.cos(el_r) * np.sin(az_r)
    uz_pas = -spd * np.sin(el_r)
    v_pas = np.stack([ux_pas, uy_pas, uz_pas], axis=-1)  # (11, 9, 96, 3)
    v_rtn = np.einsum("ij,...j->...i", rot_pas_to_rtn, v_pas)
    vx_3d, vy_3d, vz_3d = v_rtn[..., 0], v_rtn[..., 1], v_rtn[..., 2]

    dv_1d = np.abs(np.gradient(spd[0, 0, :]))
    del_1d = np.abs(np.gradient(el_r[0, :, 0]))
    daz_1d = np.abs(np.gradient(az_r[:, 0, 0]))
    d3v_3d = (
        (spd**2)
        * dv_1d[None, None, :]
        * np.maximum(np.cos(el_r), 0.05)
        * del_1d[None, :, None]
        * daz_1d[:, None, None]
    )

    # Effective count weight per voxel: in an ESA, differential energy flux J_E ~ E^2 f and count ~ E^1 J_E / E = E^2 f * dOmega?
    # More precisely, ESA counts per bin are proportional to E^2 * f(v) (since dE/E = const and v^4 * f * dt * G).
    raw_c_weight = np.where(valid_domain_3d & (f_bar_3d > 0), (en_g**2) * f_bar_3d, 0.0)
    sum_cw = float(np.sum(raw_c_weight))
    if sum_cw <= 0:
        return invalid_out
    cnt_est_3d = tot_cnt_sum * (raw_c_weight / sum_cw)
    act_obs = valid_domain_3d & (cnt_est_3d >= 4.0) & (f_bar_3d > 0)
    if int(np.sum(act_obs)) < 16:
        return invalid_out

    # Fit 10-param Core + Beam in log-modulated flux space E^2 * f
    ef_proxy_3d = (en_g**2) * np.maximum(f_bar_3d, 0.0)
    p_shell = valid_domain_3d & (en_g >= 0.45 * e_pk) & (en_g <= 1.70 * e_pk)
    if int(np.sum(p_shell & (ef_proxy_3d > 0))) < 16:
        return invalid_out

    ef_fit = ef_proxy_3d[p_shell]
    e2_fit = (en_g[p_shell]) ** 2
    v_fit = np.column_stack([vx_3d[p_shell], vy_3d[p_shell], vz_3d[p_shell]])
    scale_ef = float(np.max(ef_fit))
    if scale_ef <= 0:
        return invalid_out

    core_top = ef_fit >= 0.25 * scale_ef
    if int(np.sum(core_top)) >= 3:
        w_c = ef_fit[core_top] ** 2
        vc0_ms = np.sum(v_fit[core_top] * w_c[:, None], axis=0) / np.sum(w_c)
    else:
        vc0_ms = v_fit[int(np.argmax(ef_fit))]

    # In RTN, outward Alfven propagation vector is strictly +sgn(B_R,bg) * b_hat_RTN!
    b_hat = sgn_br_bg * (b_rtn_nt / b_mag_nt)

    va_kms = (b_mag_nt * 1e-9) / math.sqrt(MU_0 * max(np_cm3, 0.5) * 1e6 * M_P) / 1e3
    t_init = float(np.clip(tp_ev if np.isfinite(tp_ev) else 18.0, 2.0, 150.0))
    f_pk_est = float(np.max(f_bar_3d[p_shell]))

    p0 = np.array([
        math.log(max(f_pk_est, 1e-25)),
        0.0, 0.0, 0.0,
        1.10 * t_init, 0.90 * t_init,
        0.08, min(max(0.85 * va_kms, 15.0), 180.0),
        1.20 * t_init, 1.00 * t_init,
    ], dtype=np.float64)
    lb = np.array([p0[0] - 8.0, -65.0, -65.0, -65.0, 0.8, 0.8, 0.0, 2.0, 1.0, 1.0])
    ub = np.array([p0[0] + 8.0, +65.0, +65.0, +65.0, 300.0, 300.0, 0.85, 280.0, 400.0, 400.0])
    p0 = np.clip(p0, lb + 1e-4, ub - 1e-4)

    def eval_f_3d(params: np.ndarray, vx: np.ndarray, vy: np.ndarray, vz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        log_ac, dvx, dvy, dvz, t_perp_c, t_para_c, f_bm, vd_kms, t_perp_b, t_para_b = params
        ac = math.exp(log_ac)
        vc = vc0_ms + np.array([dvx, dvy, dvz]) * 1e3
        dv0, dv1, dv2 = vx - vc[0], vy - vc[1], vz - vc[2]
        vp = dv0 * b_hat[0] + dv1 * b_hat[1] + dv2 * b_hat[2]
        vperp_sq = np.maximum(dv0**2 + dv1**2 + dv2**2 - vp**2, 0.0)
        vd = vd_kms * 1e3
        f_c = ac * np.exp(-(vp**2) / (2.0 * t_para_c * EV_TO_J / M_P) - vperp_sq / (2.0 * t_perp_c * EV_TO_J / M_P))
        f_b = (ac * f_bm) * np.exp(
            -((vp - vd) ** 2) / (2.0 * t_para_b * EV_TO_J / M_P) - vperp_sq / (2.0 * t_perp_b * EV_TO_J / M_P)
        )
        return f_c, f_c + f_b

    try:
        res = least_squares(
            lambda p: (e2_fit * eval_f_3d(p, v_fit[:, 0], v_fit[:, 1], v_fit[:, 2])[1] - ef_fit) / scale_ef,
            p0, bounds=(lb, ub), method="trf", max_nfev=150,
        )
        if not res.success:
            return invalid_out
        p_opt = res.x
    except Exception:
        return invalid_out

    _, dvx, dvy, dvz, t_perp_c, t_para_c, f_bm, vd_kms, t_perp_b, t_para_b = p_opt
    vc_ms = vc0_ms + np.array([dvx, dvy, dvz]) * 1e3
    t_core_iso = (2.0 * t_perp_c + t_para_c) / 3.0
    v_th_c_kms = math.sqrt(2.0 * max(t_core_iso, 0.5) * EV_TO_J / M_P) / 1e3

    f_core_3d, f_bimax_3d = eval_f_3d(p_opt, vx_3d, vy_3d, vz_3d)
    f_core_3d = np.where(valid_domain_3d, f_core_3d, 0.0)
    f_bimax_3d = np.where(valid_domain_3d, f_bimax_3d, 0.0)

    dvx_c, dvy_c, dvz_c = vx_3d - vc_ms[0], vy_3d - vc_ms[1], vz_3d - vc_ms[2]
    dv_sq_3d = dvx_c**2 + dvy_c**2 + dvz_c**2
    f_iso_3d = np.where(
        valid_domain_3d,
        math.exp(p_opt[0]) * np.exp(-dv_sq_3d / (2.0 * max(t_core_iso, 0.5) * EV_TO_J / M_P)),
        0.0,
    )

    rng = np.random.default_rng(20269901 + int(vdf_idx) * 23)
    bi_cw = np.where(valid_domain_3d, (en_g**2) * f_bimax_3d, 0.0)
    lam_bi_3d = tot_cnt_sum * (bi_cw / max(float(np.sum(bi_cw)), 1e-30))
    cnt_null_3d = rng.poisson(np.clip(lam_bi_3d, 0.0, 1e8)).astype(np.float64)
    scale_c_to_f = sum_cw / max(tot_cnt_sum, 1.0)
    f_null_3d = np.where(valid_domain_3d & (cnt_null_3d > 0), (cnt_null_3d * scale_c_to_f) / np.maximum(en_g**2, 1.0), 0.0)

    act_null = valid_domain_3d & (cnt_null_3d >= 4.0) & (f_null_3d > 0)
    act_ref = valid_domain_3d & (lam_bi_3d >= 0.5)
    if int(np.sum(act_ref)) < 16:
        return invalid_out

    ref_ax = np.array([0.0, 0.0, 1.0]) if abs(b_hat[2]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(ref_ax, b_hat)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(b_hat, e1)

    v_para_kms_3d = (dvx_c * b_hat[0] + dvy_c * b_hat[1] + dvz_c * b_hat[2]) / 1e3
    v_p1_kms_3d = (dvx_c * e1[0] + dvy_c * e1[1] + dvz_c * e1[2]) / 1e3
    v_p2_kms_3d = (dvx_c * e2[0] + dvy_c * e2[1] + dvz_c * e2[2]) / 1e3
    v_perp_kms_3d = np.sqrt(v_p1_kms_3d**2 + v_p2_kms_3d**2)

    pts_obs = np.column_stack([v_p1_kms_3d[act_obs], v_p2_kms_3d[act_obs], v_para_kms_3d[act_obs]])
    w_obs = f_bar_3d[act_obs] * d3v_3d[act_obs]
    pts_ref = np.column_stack([v_p1_kms_3d[act_ref], v_p2_kms_3d[act_ref], v_para_kms_3d[act_ref]])
    w_iso = f_iso_3d[act_ref] * d3v_3d[act_ref]
    w_bi = f_bimax_3d[act_ref] * d3v_3d[act_ref]

    w2_iso = sliced_wasserstein_3d(pts_obs, w_obs, pts_ref, w_iso) / v_th_c_kms
    w2_bi_obs = sliced_wasserstein_3d(pts_obs, w_obs, pts_ref, w_bi) / v_th_c_kms
    if int(np.sum(act_null)) >= 12:
        pts_null = np.column_stack([v_p1_kms_3d[act_null], v_p2_kms_3d[act_null], v_para_kms_3d[act_null]])
        w_null = f_null_3d[act_null] * d3v_3d[act_null]
        w2_bi_null = sliced_wasserstein_3d(pts_null, w_null, pts_ref, w_bi) / v_th_c_kms
    else:
        w2_bi_null = w2_bi_obs

    def _norm_u(f3: np.ndarray, m3: np.ndarray) -> np.ndarray:
        if int(np.sum(m3)) < 4:
            return np.zeros_like(f3)
        lf = np.log(np.maximum(f3[m3], 1e-35))
        lmin, lmax = float(np.min(lf)), float(np.max(lf))
        if lmax - lmin < 0.25:
            return np.zeros_like(f3)
        u = np.zeros_like(f3)
        u[m3] = np.clip((np.log(np.maximum(f3[m3], 1e-35)) - lmin) / (lmax - lmin), 0.0, 1.0)
        return u

    ph_obs = cubical_superlevel_ph_3d(_norm_u(f_bar_3d, act_obs), valid_domain_3d, S_GRID_BETTI)
    ph_null = cubical_superlevel_ph_3d(_norm_u(f_null_3d, act_null), valid_domain_3d, S_GRID_BETTI)
    res_obs = compute_wave_frame_resonant_arc_score(
        v_para_kms_3d[act_obs], v_perp_kms_3d[act_obs], np.log(f_bar_3d[act_obs]), va_kms
    )
    res_null = (
        compute_wave_frame_resonant_arc_score(
            v_para_kms_3d[act_null], v_perp_kms_3d[act_null], np.log(f_null_3d[act_null]), va_kms
        )
        if int(np.sum(act_null)) >= 12
        else {"a_res_score": np.nan, "a_res_core_sunward": np.nan, "u_opt_over_va": np.nan}
    )

    return {
        "vdf_idx": vdf_idx,
        "t_unix": t_u,
        "valid": True,
        "va_kms": va_kms,
        "v_th_c_kms": v_th_c_kms,
        "aniso_core": float(t_perp_c / max(t_para_c, 0.2)),
        "w2_iso": w2_iso,
        "w2_bimax_obs": w2_bi_obs,
        "w2_excess_null": w2_bi_obs - w2_bi_null,
        "p0_second_obs": ph_obs["p0_second"],
        "pi0_excess": ph_obs["p0_second"] - ph_null["p0_second"],
        "ent_h0_obs": ph_obs["persistent_entropy_h0"],
        "beta1_int_obs": ph_obs["beta1_integral"],
        "a_res_obs": res_obs["a_res_score"],
        "a_res_excess": res_obs["a_res_score"] - res_null["a_res_score"]
        if (np.isfinite(res_obs["a_res_score"]) and np.isfinite(res_null["a_res_score"])) else np.nan,
        "a_res_core_obs": res_obs["a_res_core_sunward"],
        "a_res_core_excess": res_obs["a_res_core_sunward"] - res_null["a_res_core_sunward"]
        if (np.isfinite(res_obs["a_res_core_sunward"]) and np.isfinite(res_null["a_res_core_sunward"])) else np.nan,
        "u_opt_va_obs": res_obs["u_opt_over_va"],
        "beta0_curve": ph_obs["beta0_curve"],
        "beta1_curve": ph_obs["beta1_curve"],
        "_vp_va": (v_para_kms_3d[act_obs] / max(va_kms, 1.0)).astype(np.float32),
        "_vperp_va": (v_perp_kms_3d[act_obs] / max(va_kms, 1.0)).astype(np.float32),
        "_u_obs": _norm_u(f_bar_3d, act_obs)[act_obs].astype(np.float32),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--task-id", type=int, default=int(os.environ.get("SGE_TASK_ID", "1")))
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    enc_num = 9 + args.task_id
    enc_id = f"E{enc_num}"
    t0_wall = time.time()

    RUNS_G7_ROOT.mkdir(parents=True, exist_ok=True)
    os.chmod(RUNS_G7_ROOT, 0o700)

    frozen = json.loads((RUNS_G5_ROOT / "gate_g5_frozen_blind_masks.json").read_text())
    enc_row = next(r for r in frozen["encounter_calibration_and_mask_table"] if r["encounter"] == enc_id)
    enc_dir = CATALOG_DATA_ROOT / enc_id
    scale_spi = float(enc_row["spi_to_qtn_scale"])

    fmask = dict(np.load(RUNS_G5_ROOT / f"frozen_mask_{enc_id}.npz"))
    bb_psp = dict(np.load(RUNS_G5_ROOT / f"backbone_PSP_{enc_id}.npz"))
    pfss_psp = dict(np.load(RUNS_G5_ROOT / f"pfss_PSP_{enc_id}.npz"))
    cov_psp = dict(np.load(RUNS_G5_ROOT / f"blind_covariates_PSP_{enc_id}.npz"))
    d1_g6 = dict(np.load(RUNS_G6_ROOT / f"d1_and_cascade_{enc_id}.npz"))

    # Compute 1-min switchback-fold sign sgn_fold = sgn(B_R_local * B_R_bg_45min)
    t_1m = bb_psp["t_unix"]
    br_1m = bb_psp["b_rtn_nt"][:, 0] if "b_rtn_nt" in bb_psp else np.ones_like(t_1m)
    # Check if b_rtn_nt is in bb_psp; if not, load from 4_SA_PER_CYC quickly
    if "b_rtn_nt" not in bb_psp:
        br_t, br_v = [], []
        for fp in sorted((enc_dir / "PSP_FLD_L2_MAG_RTN_4_SA_PER_CYC").glob("*.cdf")):
            try:
                cm = cdflib.CDF(str(fp))
                epm = epoch_to_unix(cm.varget("epoch_mag_RTN_4_Sa_per_Cyc"))
                bm = np.asarray(cm.varget("psp_fld_l2_mag_RTN_4_Sa_per_Cyc"), dtype=np.float64)[:, 0]
                okm = np.isfinite(bm) & (np.abs(bm) < 8e4)
                br_t.append(epm[okm])
                br_v.append(bm[okm])
            except Exception:
                continue
        if br_t:
            tc_m = np.concatenate(br_t)
            vc_m = np.concatenate(br_v)
            om = np.argsort(tc_m)
            br_1m = np.interp(t_1m, tc_m[om], vc_m[om])
    br_bg_45m = median_filter(np.where(np.isfinite(br_1m), br_1m, 0.0), size=45)

    # Total beta on 10-min grid for HCS belt mask
    np_u = bb_psp["np_unified"]
    tp_u = bb_psp["tp_ev"]
    te_u = np.where(np.isfinite(bb_psp["te_qtn"]), bb_psp["te_qtn"], tp_u)
    p_th = (np_u * 1e6) * (tp_u + te_u) * EV_TO_J
    p_mag = np.maximum((bb_psp["b_mag_nt"] * 1e-9) ** 2 / (2.0 * MU_0), 1e-30)
    beta_tot_1m = p_th / p_mag
    t_10m = pfss_psp["t_unix"]
    beta_tot_10m = np.array([
        float(np.nanmedian(beta_tot_1m[(np.abs(t_1m - tc) <= 300.0) & np.isfinite(beta_tot_1m)]))
        if np.any((np.abs(t_1m - tc) <= 300.0) & np.isfinite(beta_tot_1m)) else np.nan
        for tc in t_10m
    ])

    # --- PART A: PSP SPAN-I 3D VDFs (Exact Gate G5 Sweep Co-Addition) ---
    vdf_dir = enc_dir / "PSP_SWP_SPI_SF00_L2_8DX32EX8A"
    l3_dir = enc_dir / "PSP_SWP_SPI_SF00_L3_MOM"
    vdf_files = sorted(vdf_dir.glob("*.cdf")) if vdf_dir.exists() else []
    l3 = load_concat_cdf(sorted(l3_dir.glob("*.cdf")), ["DENS", "VEL_INST", "TEMP", "MAGF_INST", "EFLUX_VS_PHI", "PHI_VALS"])

    phi_med = np.nanmedian(l3["PHI_VALS"], axis=0)
    idx_tps = int(np.nanargmax(np.abs(phi_med - 90.0)))
    dphi = float(np.nanmedian(np.abs(np.diff(phi_med))))
    phi_wall = float(phi_med[idx_tps] + 0.5 * dphi * (1.0 if phi_med[idx_tps] > np.nanmean(phi_med) else -1.0))
    phi_tps_anode = float(phi_med[idx_tps])

    tasks_psp = []
    sign_convention = None
    stride = 16
    block_size = 16
    vdf_counter = 0

    for fp in vdf_files:
        try:
            cdf = cdflib.CDF(str(fp))
            raw_ep = cdf.varget("Epoch")
            if raw_ep is None or np.size(raw_ep) == 0:
                continue
            ep = epoch_to_unix(raw_ep)
            n_rec = len(ep)
            eflux = np.asarray(cdf.varget("EFLUX"), dtype=np.float64)
            data_cnt = np.asarray(cdf.varget("DATA"), dtype=np.float64)
            energy = np.asarray(cdf.varget("ENERGY"), dtype=np.float64)
            theta = np.asarray(cdf.varget("THETA"), dtype=np.float64)
            phi = np.asarray(cdf.varget("PHI"), dtype=np.float64)
            for name_a, arr_a in [("e", energy), ("t", theta), ("p", phi)]:
                if arr_a.ndim == 1:
                    arr_b = np.broadcast_to(arr_a[None, :], (n_rec, len(arr_a)))
                elif arr_a.shape[0] == 1 and n_rec > 1:
                    arr_b = np.broadcast_to(arr_a, (n_rec, arr_a.shape[1]))
                else:
                    arr_b = arr_a
                if name_a == "e":
                    energy = arr_b
                elif name_a == "t":
                    theta = arr_b
                else:
                    phi = arr_b

            idx_l3 = np.clip(np.searchsorted(l3["Epoch"], ep), 0, len(l3["Epoch"]) - 1)
            dt_s = np.abs(l3["Epoch"][idx_l3] - ep)

            if sign_convention is None:
                for k in range(0, len(ep), 10):
                    j = idx_l3[k]
                    if dt_s[k] < 2.5 and np.all(np.isfinite(l3["VEL_INST"][j])) and np.nanmax(eflux[k]) > 1e5:
                        pk = int(np.nanargmax(eflux[k]))
                        spd = math.sqrt(2.0 * energy[k, pk] * EV_TO_J / M_P) / 1e3
                        th_r, ph_r = math.radians(theta[k, pk]), math.radians(phi[k, pk])
                        u_p = np.array([spd * math.cos(th_r) * math.cos(ph_r), spd * math.cos(th_r) * math.sin(ph_r), spd * math.sin(th_r)])
                        sign_convention = 1.0 if np.linalg.norm(u_p - l3["VEL_INST"][j]) < np.linalg.norm(-u_p - l3["VEL_INST"][j]) else -1.0
                        break
                if sign_convention is None:
                    sign_convention = 1.0

            for k in range(0, len(ep), stride):
                k_end = min(k + block_size, len(ep))
                ef_list, cnt_list, b_list, d_vals, t_vals, t_list = [], [], [], [], [], []
                ref_b_hat = None
                ref_en, ref_th, ref_ph = None, None, None
                for m in range(k, k_end):
                    if dt_s[m] > 4.0:
                        continue
                    j = idx_l3[m]
                    b_vec = l3["MAGF_INST"][j]
                    b_n = float(np.linalg.norm(b_vec))
                    if not np.isfinite(b_n) or b_n < 1.0:
                        continue
                    bh = b_vec / b_n
                    if ref_b_hat is None:
                        ref_b_hat = bh
                        ref_en, ref_th, ref_ph = energy[m], theta[m], phi[m]
                    else:
                        if abs(float(np.dot(bh, ref_b_hat))) < math.cos(math.radians(18.0)):
                            continue
                        if np.nanmax(np.abs(energy[m] - ref_en)) > 2.0:
                            continue
                    ef_phi = np.where(np.isfinite(l3["EFLUX_VS_PHI"][j]) & (l3["EFLUX_VS_PHI"][j] > 0), l3["EFLUX_VS_PHI"][j], 0.0)
                    s_phi = float(np.sum(ef_phi))
                    if s_phi <= 0:
                        continue
                    pk_phi = float(l3["PHI_VALS"][j, int(np.argmax(ef_phi))])
                    if abs(phi_wall - pk_phi) < 15.0 or (ef_phi[idx_tps] / s_phi) >= 0.20:
                        continue
                    if not (np.isfinite(l3["DENS"][j]) and l3["DENS"][j] > 1.0):
                        continue
                    ef_list.append(np.where(np.isfinite(eflux[m]) & (eflux[m] > 0.0), eflux[m], 0.0))
                    cnt_list.append(np.where(np.isfinite(data_cnt[m]) & (data_cnt[m] > 0.0), data_cnt[m], 0.0))
                    b_list.append(b_vec)
                    d_vals.append(float(l3["DENS"][j]) * scale_spi)
                    t_vals.append(float(l3["TEMP"][j]))
                    t_list.append(float(ep[m]))
                if len(ef_list) >= 4:
                    t_mean = float(np.mean(t_list))
                    im = int(np.clip(np.searchsorted(t_1m, t_mean), 0, len(t_1m) - 1))
                    sgn_fold = -1.0 if (br_1m[im] * br_bg_45m[im] < 0.0) else 1.0
                    tasks_psp.append((
                        vdf_counter,
                        t_mean,
                        np.mean(np.stack(ef_list, axis=0), axis=0),
                        np.sum(np.stack(cnt_list, axis=0), axis=0),
                        len(ef_list),
                        ref_en.copy(),
                        ref_th.copy(),
                        ref_ph.copy(),
                        phi_tps_anode,
                        np.mean(np.stack(b_list, axis=0), axis=0),
                        float(np.median(d_vals)),
                        float(np.median(t_vals)),
                        sign_convention,
                        sgn_fold,
                    ))
                    vdf_counter += 1
        except Exception as exc:
            print(f"[WARN] {enc_id} PSP VDF {fp.name}: {exc}", flush=True)

    print(f"=== [{enc_id}] Evaluating 3D TDA + W2 across {len(tasks_psp)} PSP SPAN-I VDFs ({args.workers} workers) ===", flush=True)
    if args.workers <= 1:
        psp_rows = [_evaluate_psp_3d_vdf_tda(t) for t in tasks_psp]
    else:
        import multiprocessing as mp
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as pool:
            psp_rows = list(pool.map(_evaluate_psp_3d_vdf_tda, tasks_psp, chunksize=32))

    n_tot_vdf = len(psp_rows)
    valid_vdf = np.array([bool(r["valid"]) for r in psp_rows], dtype=bool)
    t_vdf = np.array([float(r["t_unix"]) for r in psp_rows], dtype=np.float64)

    # Match each VDF to nearest 10-min frozen regime bin
    idx_10 = np.clip(np.searchsorted(t_10m, t_vdf), 0, len(t_10m) - 1)
    idx_prev = np.maximum(idx_10 - 1, 0)
    idx_10 = np.where(np.abs(t_10m[idx_prev] - t_vdf) < np.abs(t_10m[idx_10] - t_vdf), idx_prev, idx_10)
    dt_10 = np.abs(t_10m[idx_10] - t_vdf) <= 360.0

    csw_vdf = fmask.get("d1_clean_sw", fmask["unipolar_clean"])[idx_10].astype(bool) & dt_10
    och_vdf = fmask["open_ch_blind"][idx_10].astype(bool) & dt_10
    beta_vdf = d1_g6["beta_i_core"][idx_10]
    sigc_vdf = d1_g6["sigma_c"][idx_10]
    sigm_vdf = d1_g6["sig_m_max"][idx_10]
    alph_vdf = d1_g6["alpha_tr_perp"][idx_10]
    btot_vdf = beta_tot_10m[idx_10]
    r_vdf = pfss_psp["r_rsun"][idx_10]
    lon_vdf = pfss_psp["lon_ss_mean"][idx_10]

    in_hb_vdf = valid_vdf & csw_vdf & np.isfinite(beta_vdf) & np.isfinite(sigc_vdf) & (beta_vdf <= 0.5) & (np.abs(sigc_vdf) >= 0.4)
    out_hb_vdf = valid_vdf & csw_vdf & np.isfinite(beta_vdf) & np.isfinite(sigc_vdf) & ((beta_vdf > 0.5) | (np.abs(sigc_vdf) < 0.4))
    hcs_vdf = valid_vdf & dt_10 & np.isfinite(btot_vdf) & (btot_vdf >= 2.0)

    metric_keys = (
        "va_kms", "v_th_c_kms", "aniso_core", "nb_over_nc", "vd_over_va",
        "w2_iso", "w2_core_bimax", "w2_bimax_obs", "w2_bimax_null", "w2_excess_null", "sinkhorn_iso",
        "p0_second_obs", "p0_second_null", "pi0_excess", "ent_h0_obs", "ent_h0_null",
        "beta1_max_obs", "beta1_int_obs", "beta1_int_null", "p2_cav_obs",
        "a_res_obs", "a_res_null", "a_res_excess", "a_res_core_obs", "a_res_core_excess", "u_opt_va_obs",
    )
    psp_arrays = {
        k: np.array([float(r.get(k, np.nan)) if r["valid"] else np.nan for r in psp_rows], dtype=np.float64)
        for k in metric_keys
    }
    b0_mat = np.array([r["beta0_curve"] if r["valid"] else [0] * len(S_GRID_BETTI) for r in psp_rows], dtype=np.int16)
    b1_mat = np.array([r["beta1_curve"] if r["valid"] else [0] * len(S_GRID_BETTI) for r in psp_rows], dtype=np.int16)
    b2_mat = np.array([r["beta2_curve"] if r["valid"] else [0] * len(S_GRID_BETTI) for r in psp_rows], dtype=np.int16)

    # Save showcase VDF slices (1 In-HB, 1 Out-HB, 1 HCS)
    showcase = {}
    for tag, msk in [("in_hb", in_hb_vdf), ("out_hb", out_hb_vdf), ("hcs", hcs_vdf)]:
        cand = np.where(msk)[0]
        if len(cand) > 0:
            pick = int(cand[len(cand) // 2])
            rw = psp_rows[pick]
            showcase[f"{tag}_vp_va"] = rw["_vp_va"]
            showcase[f"{tag}_vperp_va"] = rw["_vperp_va"]
            showcase[f"{tag}_u_obs"] = rw["_u_obs"]
            showcase[f"{tag}_meta"] = np.array([rw["t_unix"], rw["w2_iso"], rw["pi0_excess"], rw["a_res_obs"]], dtype=np.float64)

    # --- PART B: Solar Orbiter SWA-PAS 3D VDFs Across Frozen Radial Alignments (E10, E11, E13, E15) ---
    pas_dir = enc_dir / "SOLO_L2_SWA-PAS-VDF"
    enc_aligns = [a for a in frozen["qualifying_psp_solo_alignments"] if a["encounter"] == enc_id]
    solo_align_summaries = []

    if pas_dir.exists() and enc_aligns:
        bb_solo = dict(np.load(RUNS_G5_ROOT / f"backbone_SOLO_{enc_id}.npz"))
        pfss_solo = dict(np.load(RUNS_G5_ROOT / f"pfss_SOLO_{enc_id}.npz"))
        t1_s = bb_solo["t_unix"]
        t10_s = pfss_solo["t_unix"]
        pas_files = sorted(pas_dir.glob("*.cdf"))

        # Collect union of all aligned SolO 10-min timestamps in this encounter
        all_s_idx = sorted({int(i) for al in enc_aligns for i in al["solo_10m_indices"]})
        t_s_targets = t10_s[all_s_idx]

        tasks_solo = []
        s_counter = 0
        for fp in pas_files:
            try:
                cdf = cdflib.CDF(str(fp))
                ep = epoch_to_unix(cdf.varget("Epoch"))
                if len(ep) == 0 or ep[-1] < np.min(t_s_targets) - 360.0 or ep[0] > np.max(t_s_targets) + 360.0:
                    continue
                qf = np.asarray(cdf.varget("quality_factor"), dtype=np.float64)
                tcnt = np.asarray(cdf.varget("total_count"), dtype=np.float64)
                rot_raw = np.asarray(cdf.varget("PAS_to_RTN"), dtype=np.float64)
                en_1d = np.asarray(cdf.varget("Energy"), dtype=np.float64).reshape(-1)
                az_1d = np.asarray(cdf.varget("Azimuth"), dtype=np.float64).reshape(-1)
                el_1d = np.asarray(cdf.varget("Elevation"), dtype=np.float64).reshape(-1)

                # Co-add 14 consecutive 4-s sweeps (~56 s, matching PSP 16x3.5s = 56 s) with stride 28 (~112 s)
                for k in range(0, len(ep), 28):
                    k_end = min(k + 14, len(ep))
                    t_mid = float(np.mean(ep[k:k_end]))
                    # Keep only if inside one of the frozen aligned 10-min SolO bins!
                    if np.min(np.abs(t_s_targets - t_mid)) > 300.0:
                        continue
                    good_rel = [
                        m - k for m in range(k, k_end)
                        if (qf[m] == 0) and np.isfinite(tcnt[m]) and (tcnt[m] >= 50.0)
                    ]
                    if len(good_rel) < 4:
                        continue
                    good_sw = [k + r_i for r_i in good_rel]
                    tm = float(np.mean(ep[good_sw]))
                    ims = int(np.clip(np.searchsorted(t1_s, tm), 0, len(t1_s) - 1))
                    if abs(t1_s[ims] - tm) > 120.0 or not np.all(np.isfinite(bb_solo["b_rtn_nt"][ims])):
                        continue
                    vdf_chunk = np.asarray(cdf.varget("vdf", startrec=k, endrec=k_end - 1), dtype=np.float64)
                    if vdf_chunk.ndim == 3:
                        vdf_chunk = vdf_chunk[None, ...]
                    vdf_sel = vdf_chunk[good_rel]
                    # Crop energy axis to valid >140 eV range with positive counts to accelerate 3D TDA
                    e_keep = np.where(np.isfinite(en_1d) & (en_1d > 140.0))[0]
                    f_bar_full = np.nanmean(np.where(np.isfinite(vdf_sel) & (vdf_sel > 0), vdf_sel, 0.0), axis=0)
                    f_bar = f_bar_full[:, :, e_keep].copy()
                    en_sub = en_1d[e_keep].copy()
                    c_tot = float(np.sum(tcnt[good_sw]))
                    rot_m = np.nanmean(rot_raw[good_sw], axis=0)
                    pol_bg = 1.0 if bb_solo["b_rtn_nt"][ims, 0] >= 0 else -1.0
                    for al in enc_aligns:
                        ts_al = t10_s[np.array(al["solo_10m_indices"], dtype=int)]
                        if np.min(np.abs(ts_al - tm)) <= 300.0:
                            pol_bg = float(al["polarity"])
                            break
                    tasks_solo.append((
                        s_counter,
                        tm,
                        f_bar,
                        c_tot,
                        en_sub,
                        az_1d,
                        el_1d,
                        rot_m,
                        bb_solo["b_rtn_nt"][ims].copy(),
                        pol_bg,
                        float(bb_solo["np_cm3"][ims]) if np.isfinite(bb_solo["np_cm3"][ims]) else 5.0,
                        float(bb_solo["tp_ev"][ims]) if np.isfinite(bb_solo["tp_ev"][ims]) else 18.0,
                    ))
                    s_counter += 1
            except Exception as exc:
                print(f"[WARN] {enc_id} SolO PAS-VDF {fp.name}: {exc}", flush=True)

        print(f"=== [{enc_id}] Evaluating 3D TDA + W2 across {len(tasks_solo)} SolO SWA-PAS VDFs ===", flush=True)
        if args.workers <= 1:
            solo_rows = [_evaluate_solo_pas_3d_vdf_tda(t) for t in tasks_solo]
        else:
            import multiprocessing as mp
            with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as pool:
                solo_rows = list(pool.map(_evaluate_solo_pas_3d_vdf_tda, tasks_solo, chunksize=32))

        valid_s = [r for r in solo_rows if r["valid"]]
        if valid_s:
            rw_s = valid_s[len(valid_s) // 2]
            showcase["solo_vp_va"] = rw_s["_vp_va"]
            showcase["solo_vperp_va"] = rw_s["_vperp_va"]
            showcase["solo_u_obs"] = rw_s["_u_obs"]
            showcase["solo_meta"] = np.array([rw_s["t_unix"], rw_s["w2_iso"], rw_s["pi0_excess"], rw_s["a_res_obs"]], dtype=np.float64)

        # Pair PSP vs SolO 3D VDF distributions on each frozen alignment
        for al in enc_aligns:
            al_id = al["alignment_id"]
            p_idx = np.array(al["psp_10m_indices"], dtype=int)
            s_idx = np.array(al["solo_10m_indices"], dtype=int)
            tp_al = t_10m[p_idx]
            ts_al = t10_s[s_idx]

            # Match PSP VDFs directly in aligned 10m bins; if E10_POLNEG lies at 27 R_sun outside 48h window,
            # also match shared Carrington footpoint sector [lon_min, lon_max] of same Open-CH polarity!
            m_p_direct = valid_vdf & np.array([np.min(np.abs(tp_al - tv)) <= 300.0 for tv in t_vdf], dtype=bool)
            lon_al_p = np.mod(pfss_psp["lon_ss_mean"][p_idx], 360.0)
            lon_lo, lon_hi = float(np.nanmin(lon_al_p)), float(np.nanmax(lon_al_p))
            lon_v_mod = np.mod(lon_vdf, 360.0)
            m_p_sector = valid_vdf & och_vdf & (lon_v_mod >= lon_lo - 2.0) & (lon_v_mod <= lon_hi + 2.0)
            m_p_use = m_p_direct if int(np.sum(m_p_direct)) >= 10 else m_p_sector
            match_mode = "direct_aligned_10m" if int(np.sum(m_p_direct)) >= 10 else "shared_carrington_sector_48h"

            s_matched = [r for r in valid_s if np.min(np.abs(ts_al - r["t_unix"])) <= 300.0]

            def _smed(key: str) -> float | None:
                vals = [float(r[key]) for r in s_matched if np.isfinite(r.get(key, np.nan))]
                return round(float(np.median(vals)), 4) if vals else None

            def _siqr(key: str) -> float | None:
                vals = [float(r[key]) for r in s_matched if np.isfinite(r.get(key, np.nan))]
                return round(float(0.5 * (np.percentile(vals, 84) - np.percentile(vals, 16))), 4) if len(vals) >= 4 else None

            def _pmed(key: str) -> float | None:
                vals = psp_arrays[key][m_p_use]
                vals = vals[np.isfinite(vals)]
                return round(float(np.median(vals)), 4) if len(vals) > 0 else None

            def _piqr(key: str) -> float | None:
                vals = psp_arrays[key][m_p_use]
                vals = vals[np.isfinite(vals)]
                return round(float(0.5 * (np.percentile(vals, 84) - np.percentile(vals, 16))), 4) if len(vals) >= 4 else None

            solo_align_summaries.append({
                "alignment_id": al_id,
                "encounter": enc_id,
                "polarity": al["polarity"],
                "psp_match_mode": match_mode,
                "n_psp_vdfs": int(np.sum(m_p_use)),
                "n_solo_vdfs": len(s_matched),
                "r_psp_med_rsun": round(float(np.nanmedian(r_vdf[m_p_use])), 2) if np.any(m_p_use) else None,
                "r_solo_med_rsun": round(float(np.nanmedian(pfss_solo["r_rsun"][s_idx])), 2),
                "psp_w2_iso_med": _pmed("w2_iso"),
                "psp_w2_iso_sd": _piqr("w2_iso"),
                "solo_w2_iso_med": _smed("w2_iso"),
                "solo_w2_iso_sd": _siqr("w2_iso"),
                "psp_w2_kms_med": round(float(np.nanmedian(psp_arrays["w2_iso"][m_p_use] * psp_arrays["v_th_c_kms"][m_p_use])), 3) if np.any(m_p_use) else None,
                "solo_w2_kms_med": round(float(np.median([r["w2_iso"] * r["v_th_c_kms"] for r in s_matched if np.isfinite(r["w2_iso"])])), 3) if s_matched else None,
                "psp_v_th_c_kms_med": _pmed("v_th_c_kms"),
                "solo_v_th_c_kms_med": _smed("v_th_c_kms"),
                "psp_w2_excess_med": _pmed("w2_excess_null"),
                "solo_w2_excess_med": _smed("w2_excess_null"),
                "psp_a_res_med": _pmed("a_res_obs"),
                "solo_a_res_med": _smed("a_res_obs"),
                "psp_a_res_core_excess_med": _pmed("a_res_core_excess"),
                "solo_a_res_core_excess_med": _smed("a_res_core_excess"),
                "psp_pi0_excess_med": _pmed("pi0_excess"),
                "solo_pi0_excess_med": _smed("pi0_excess"),
                "psp_aniso_core_med": _pmed("aniso_core"),
                "solo_aniso_core_med": _smed("aniso_core"),
            })

    out_npz = RUNS_G7_ROOT / f"d5_phase_space_tda_{enc_id}.npz"
    np.savez_compressed(
        out_npz,
        t_unix=t_vdf,
        valid=valid_vdf,
        s_grid_betti=S_GRID_BETTI,
        r_rsun=r_vdf,
        lon_ss_deg=lon_vdf,
        in_hb_csw=in_hb_vdf,
        out_hb_csw=out_hb_vdf,
        hcs_belt=hcs_vdf,
        open_ch_blind=och_vdf,
        beta_i_core_10m=beta_vdf,
        beta_tot_10m=btot_vdf,
        sigma_c_10m=sigc_vdf,
        sig_m_max_10m=sigm_vdf,
        alpha_tr_perp_10m=alph_vdf,
        beta0_curves=b0_mat,
        beta1_curves=b1_mat,
        beta2_curves=b2_mat,
        **psp_arrays,
    )
    os.chmod(out_npz, 0o600)

    if showcase:
        sh_npz = RUNS_G7_ROOT / f"d5_vdf_showcase_{enc_id}.npz"
        np.savez_compressed(sh_npz, **showcase)
        os.chmod(sh_npz, 0o600)

    def _mstat(arr: np.ndarray, msk: np.ndarray) -> float | None:
        v = arr[msk]
        v = v[np.isfinite(v)]
        return round(float(np.median(v)), 4) if len(v) > 0 else None

    summary = {
        "encounter": enc_id,
        "orbital_epoch": enc_row["orbital_epoch"],
        "r_min_rsun": enc_row["r_min_rsun"],
        "walltime_seconds": round(time.time() - t0_wall, 2),
        "n_psp_vdf_total": n_tot_vdf,
        "n_psp_vdf_valid": int(np.sum(valid_vdf)),
        "n_in_hb_csw": int(np.sum(in_hb_vdf)),
        "n_out_hb_csw": int(np.sum(out_hb_vdf)),
        "n_hcs_belt": int(np.sum(hcs_vdf)),
        "in_hb_w2_iso_med": _mstat(psp_arrays["w2_iso"], in_hb_vdf),
        "out_hb_w2_iso_med": _mstat(psp_arrays["w2_iso"], out_hb_vdf),
        "hcs_w2_iso_med": _mstat(psp_arrays["w2_iso"], hcs_vdf),
        "in_hb_w2_excess_med": _mstat(psp_arrays["w2_excess_null"], in_hb_vdf),
        "out_hb_w2_excess_med": _mstat(psp_arrays["w2_excess_null"], out_hb_vdf),
        "in_hb_pi0_excess_med": _mstat(psp_arrays["pi0_excess"], in_hb_vdf),
        "out_hb_pi0_excess_med": _mstat(psp_arrays["pi0_excess"], out_hb_vdf),
        "hcs_pi0_excess_med": _mstat(psp_arrays["pi0_excess"], hcs_vdf),
        "in_hb_a_res_med": _mstat(psp_arrays["a_res_obs"], in_hb_vdf),
        "out_hb_a_res_med": _mstat(psp_arrays["a_res_obs"], out_hb_vdf),
        "hcs_a_res_med": _mstat(psp_arrays["a_res_obs"], hcs_vdf),
        "in_hb_a_res_core_excess_med": _mstat(psp_arrays["a_res_core_excess"], in_hb_vdf),
        "out_hb_a_res_core_excess_med": _mstat(psp_arrays["a_res_core_excess"], out_hb_vdf),
        "hcs_a_res_core_excess_med": _mstat(psp_arrays["a_res_core_excess"], hcs_vdf),
        "in_hb_u_opt_va_med": _mstat(psp_arrays["u_opt_va_obs"], in_hb_vdf),
        "solo_alignments": solo_align_summaries,
    }
    out_json = RUNS_G7_ROOT / f"summary_d5_{enc_id}.json"
    out_json.write_text(json.dumps(summary, indent=2))
    os.chmod(out_json, 0o600)
    print(f"=== [{enc_id}] D5 COMPLETED IN {summary['walltime_seconds']} s: {json.dumps(summary)} ===", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
