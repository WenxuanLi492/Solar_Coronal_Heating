#!/usr/bin/env python3
"""
Direction 3 (D4): 15-Encounter Rough Vector-Field Geometry & Multifractal Census (SGE Array 1..15).

Evaluates 1st-order vs 2nd-order perpendicular magnetic structure functions, orthogonal Daubechies-3
(3 vanishing moments) wavelet regularity & log-cumulants (c1, c2), Legendre singularity spectra D(h),
and continuous scale-by-scale Holder trajectories h_loc(k_perp * ell_i) strictly on the frozen
Gate G5/G6 selection masks ($CORONAL_ROOT/runs/catalog_g5/gate_g5_frozen_blind_masks.json).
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

os.umask(0o077)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from multifractal_roughness import (
    K_GRID_COMMON,
    P_GRID_DEFAULT,
    analyze_interval_rough_geometry,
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


def compute_vrel_perp_and_beta_tot_10m(
    enc_dir: Path,
    bb_psp: dict[str, np.ndarray],
    t_10m: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Reconstruct exact 10-min v_rel,perp (km/s) matching Gate G6 D1 wavenumbers and total plasma
    beta_tot_10m so HCS / current-sheet belt intervals (beta_tot >= 2.0) serve as positive DC controls.
    """
    tp_list, vp_list, vsc_list, tb_list, b_list = [], [], [], [], []
    for fp in sorted((enc_dir / "PSP_SWP_SPI_SF00_L3_MOM").glob("*.cdf")):
        try:
            c = cdflib.CDF(str(fp))
            ep = epoch_to_unix(c.varget("Epoch"))
            v = np.asarray(c.varget("VEL_RTN_SUN"), dtype=np.float64)
            vsc = np.asarray(c.varget("SC_VEL_RTN_SUN"), dtype=np.float64)
            m = np.all(np.isfinite(v), axis=1) & (np.abs(v[:, 0]) < 1600.0) & (v[:, 0] > 80.0)
            tp_list.append(ep[m])
            vp_list.append(v[m])
            vsc_list.append(vsc[m] if vsc.shape == v.shape else np.zeros_like(v[m]))
        except Exception:
            continue

    t_spi_all = np.sort(np.concatenate(tp_list)) if tp_list else np.array([])
    spc_dir = enc_dir / "PSP_SWP_SPC_L3I"
    for fp in sorted(spc_dir.glob("*.cdf")) if spc_dir.exists() else []:
        try:
            c = cdflib.CDF(str(fp))
            info = c.cdf_info()
            avail = set(info.zVariables) | set(info.rVariables)
            ep = epoch_to_unix(c.varget("Epoch"))
            vp_s = np.asarray(c.varget("vp_fit_RTN"), dtype=np.float64)
            gf = np.asarray(c.varget("general_flag"), dtype=np.float64) if "general_flag" in avail else np.zeros(len(ep))
            ok_s = (gf == 0) & np.all(np.isfinite(vp_s), axis=1) & (vp_s[:, 0] > 80.0) & (np.abs(vp_s[:, 0]) < 1600.0)
            if not np.any(ok_s):
                continue
            ep_s = ep[ok_s]
            if len(t_spi_all) > 0:
                idx_n = np.clip(np.searchsorted(t_spi_all, ep_s), 0, len(t_spi_all) - 1)
                gap_s = np.abs(t_spi_all[idx_n] - ep_s) > 45.0
            else:
                gap_s = np.ones(len(ep_s), dtype=bool)
            if np.any(gap_s):
                tp_list.append(ep_s[gap_s])
                vp_list.append(vp_s[ok_s][gap_s])
                vsc_s = np.asarray(c.varget("sc_vel_RTN"), dtype=np.float64)[ok_s][gap_s] if "sc_vel_RTN" in avail else np.zeros_like(vp_s[ok_s][gap_s])
                vsc_list.append(np.where(np.isfinite(vsc_s), vsc_s, 0.0))
        except Exception:
            continue

    for fp in sorted((enc_dir / "PSP_FLD_L2_MAG_RTN_4_SA_PER_CYC").glob("*.cdf")):
        try:
            c = cdflib.CDF(str(fp))
            ep = epoch_to_unix(c.varget("epoch_mag_RTN_4_Sa_per_Cyc"))
            b = np.asarray(c.varget("psp_fld_l2_mag_RTN_4_Sa_per_Cyc"), dtype=np.float64)
            m = np.all(np.isfinite(b), axis=1) & (np.linalg.norm(b, axis=1) < 8e4)
            tb_list.append(ep[m])
            b_list.append(b[m])
        except Exception:
            continue

    vrel_perp = np.full(len(t_10m), np.nan, dtype=np.float64)
    if tp_list and tb_list:
        t_v = np.concatenate(tp_list)
        v_rtn = np.concatenate(vp_list) * 1e3
        vsc_rtn = np.concatenate(vsc_list) * 1e3
        ov = np.argsort(t_v)
        t_v, v_rtn, vsc_rtn = t_v[ov], v_rtn[ov], vsc_rtn[ov]

        t_b = np.concatenate(tb_list)
        b_nt = np.concatenate(b_list)
        ob = np.argsort(t_b)
        t_b, b_nt = t_b[ob], b_nt[ob]

        for i, tc in enumerate(t_10m):
            i0 = np.searchsorted(t_v, tc - 900.0)
            i1 = np.searchsorted(t_v, tc + 900.0)
            jb0 = np.searchsorted(t_b, tc - 300.0)
            jb1 = np.searchsorted(t_b, tc + 300.0)
            if i1 - i0 < 15 or jb1 - jb0 < 20:
                continue
            vrel_vec = np.nanmean(v_rtn[i0:i1] - vsc_rtn[i0:i1], axis=0)
            b0_10 = np.nanmean(b_nt[jb0:jb1], axis=0)
            vn = float(np.linalg.norm(vrel_vec))
            bn = float(np.linalg.norm(b0_10))
            if vn > 0 and bn > 0:
                cos_bv = np.clip(abs(float(np.dot(vrel_vec, b0_10))) / (vn * bn), 0.0, 1.0)
                sin_bv = math.sqrt(max(1.0 - cos_bv**2, 0.0))
                vrel_perp[i] = (vn * sin_bv) / 1e3

    # Total plasma beta on 10-min grid from calibrated 1-min backbone
    t_1m = bb_psp["t_unix"]
    np_u = bb_psp["np_unified"]
    tp_u = bb_psp["tp_ev"]
    te_u = np.where(np.isfinite(bb_psp["te_qtn"]), bb_psp["te_qtn"], tp_u)
    bmag_u = bb_psp["b_mag_nt"]
    p_th = (np_u * 1e6) * (tp_u + te_u) * EV_TO_J
    p_mag = np.maximum((bmag_u * 1e-9) ** 2 / (2.0 * MU_0), 1e-30)
    beta_tot_1m = p_th / p_mag

    beta_tot_10m = np.full(len(t_10m), np.nan, dtype=np.float64)
    for i, tc in enumerate(t_10m):
        m = (np.abs(t_1m - tc) <= 300.0) & np.isfinite(beta_tot_1m)
        if np.any(m):
            beta_tot_10m[i] = float(np.nanmedian(beta_tot_1m[m]))

    return vrel_perp, beta_tot_10m


def _worker_d4(task_tuple: tuple[int, np.ndarray, np.ndarray, float, float]) -> tuple[int, dict[str, Any]]:
    idx, t_seg, b_seg, vp_kms, ell_km = task_tuple
    res = analyze_interval_rough_geometry(t_seg, b_seg, vp_kms, ell_km)
    return idx, res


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

    fmask = dict(np.load(RUNS_G5_ROOT / f"frozen_mask_{enc_id}.npz"))
    bb_psp = dict(np.load(RUNS_G5_ROOT / f"backbone_PSP_{enc_id}.npz"))
    pfss_psp = dict(np.load(RUNS_G5_ROOT / f"pfss_PSP_{enc_id}.npz"))
    cov_psp = dict(np.load(RUNS_G5_ROOT / f"blind_covariates_PSP_{enc_id}.npz"))
    d1_g6 = dict(np.load(RUNS_G6_ROOT / f"d1_and_cascade_{enc_id}.npz"))

    t_10m = pfss_psp["t_unix"]
    r_10m = pfss_psp["r_rsun"]
    n_bins = len(t_10m)

    print(f"=== [{enc_id}] Computing exact v_rel,perp & beta_tot on {n_bins} 10-min bins ===", flush=True)
    vrel_perp_10m, beta_tot_10m = compute_vrel_perp_and_beta_tot_10m(enc_dir, bb_psp, t_10m)

    # Exact ion scale ell_i = max(rho_i, d_i) identical to Gate G6
    t_1m = bb_psp["t_unix"]
    bmag_10m = np.array([np.nanmedian(bb_psp["b_mag_nt"][np.abs(t_1m - tc) <= 300.0]) for tc in t_10m])
    np_10m = cov_psp["np_10m"]
    tp_core_10m = cov_psp["tp_10m"] * 0.78
    vdf_path = RUNS_G5_ROOT / f"vdf_core_beam_PSP_{enc_id}.npz"
    if vdf_path.exists():
        vd = dict(np.load(vdf_path))
        ok_v = vd["converged"].astype(bool)
        if np.any(ok_v):
            tv = vd["t_unix"][ok_v]
            tcv = (2.0 * vd["t_perp_core_ev"][ok_v] + vd["t_para_core_ev"][ok_v]) / 3.0
            for i, tc in enumerate(t_10m):
                mv = np.abs(tv - tc) <= 300.0
                if np.sum(mv) >= 2:
                    tp_core_10m[i] = float(np.nanmedian(tcv[mv]))

    f_ci_hz = (1.602176634e-19 * (bmag_10m * 1e-9)) / (2.0 * math.pi * M_P)
    v_th_kms = np.sqrt(2.0 * np.maximum(tp_core_10m, 1.0) * EV_TO_J / M_P) / 1e3
    rho_i_km = v_th_kms / np.maximum(2.0 * math.pi * f_ci_hz, 1e-6)
    d_i_km = 228.0 / np.sqrt(np.maximum(np_10m, 0.5))
    ell_i_km = np.maximum(rho_i_km, d_i_km)

    # Pre-allocate output arrays
    scalar_keys = (
        "h_mhd_o2", "h_mhd_db3", "c1_mhd", "c2_mhd", "dh_mhd", "flat_mhd_o2",
        "h_tr_o1_sat", "h_tr_o2", "h_tr_db3", "c1_tr", "c2_tr", "dh_tr", "flat_tr_o2",
    )
    arr_out = {k: np.full(n_bins, np.nan, dtype=np.float64) for k in scalar_keys}
    zeta_mhd_all = np.full((n_bins, len(P_GRID_DEFAULT)), np.nan, dtype=np.float64)
    zeta_tr_all = np.full((n_bins, len(P_GRID_DEFAULT)), np.nan, dtype=np.float64)
    h_o2_curves = np.full((n_bins, len(K_GRID_COMMON)), np.nan, dtype=np.float64)
    h_o1_curves = np.full((n_bins, len(K_GRID_COMMON)), np.nan, dtype=np.float64)
    flat_o2_curves = np.full((n_bins, len(K_GRID_COMMON)), np.nan, dtype=np.float64)

    mag_dir = enc_dir / "PSP_FLD_L2_MAG_RTN"
    mag_files = sorted(mag_dir.glob("*.cdf")) if mag_dir.exists() else []
    print(f"=== [{enc_id}] Scanning {len(mag_files)} Full-Rate MAG_RTN files across {args.workers} workers ===", flush=True)

    import multiprocessing as mp
    n_processed = 0
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as pool:
        for fp in mag_files:
            try:
                cdf = cdflib.CDF(str(fp))
                raw_ep = cdf.varget("epoch_mag_RTN")
                if raw_ep is None or np.size(raw_ep) == 0:
                    continue
                ep = epoch_to_unix(raw_ep)
                b_full = np.asarray(cdf.varget("psp_fld_l2_mag_RTN"), dtype=np.float64)
                vb = np.all(np.isfinite(b_full), axis=1) & (np.abs(b_full[:, 0]) < 8e4)
                ep, b_full = ep[vb], b_full[vb]
                if len(ep) < 1200:
                    continue

                file_tasks = []
                for i, tc in enumerate(t_10m):
                    if tc < ep[0] - 60.0 or tc > ep[-1] + 60.0:
                        continue
                    if not np.isfinite(ell_i_km[i]):
                        continue
                    j0 = np.searchsorted(ep, tc - 300.0)
                    j1 = np.searchsorted(ep, tc + 300.0)
                    if j1 - j0 < 1200:
                        continue
                    vp_i = float(vrel_perp_10m[i]) if np.isfinite(vrel_perp_10m[i]) else 120.0
                    file_tasks.append((i, ep[j0:j1].copy(), b_full[j0:j1].copy(), vp_i, float(ell_i_km[i])))

                if not file_tasks:
                    continue
                for idx_i, res in pool.map(_worker_d4, file_tasks):
                    n_processed += 1
                    for k in scalar_keys:
                        arr_out[k][idx_i] = float(res.get(k, np.nan))
                    if "zeta_p_mhd_o2" in res:
                        zeta_mhd_all[idx_i] = np.asarray(res["zeta_p_mhd_o2"], dtype=np.float64)
                    if "zeta_p_tr_o2" in res:
                        zeta_tr_all[idx_i] = np.asarray(res["zeta_p_tr_o2"], dtype=np.float64)
                    h_o2_curves[idx_i] = res["h_o2_k_curve"]
                    h_o1_curves[idx_i] = res["h_o1_k_curve"]
                    flat_o2_curves[idx_i] = res["flat_o2_k_curve"]
            except Exception as exc:
                print(f"[WARN] {enc_id} MAG {fp.name}: {exc}", flush=True)

    csw = fmask.get("d1_clean_sw", fmask["unipolar_clean"]).astype(bool)
    in_mag = fmask["in_mag_win"].astype(bool)
    qperp = csw & in_mag & (d1_g6["theta_bv_deg"] > 55.0) & (d1_g6["eps_th_param"] < 0.35)
    in_hb = (d1_g6["beta_i_core"] <= 0.5) & (np.abs(d1_g6["sigma_c"]) >= 0.4)
    out_hb = (d1_g6["beta_i_core"] > 0.5) | (np.abs(d1_g6["sigma_c"]) < 0.4)
    hcs_belt = in_mag & (beta_tot_10m >= 2.0) & (cov_psp["vr_10m"] >= 180.0)

    out_npz = RUNS_G7_ROOT / f"d4_rough_geometry_{enc_id}.npz"
    np.savez_compressed(
        out_npz,
        t_unix=t_10m,
        r_rsun=r_10m,
        p_grid=P_GRID_DEFAULT,
        k_grid_common=K_GRID_COMMON,
        open_ch_blind=fmask["open_ch_blind"],
        unipolar_clean=fmask["unipolar_clean"],
        d1_clean_sw=csw,
        in_mag_win=in_mag,
        hcs_belt=hcs_belt,
        beta_i_core=d1_g6["beta_i_core"],
        beta_tot=beta_tot_10m,
        sigma_c=d1_g6["sigma_c"],
        theta_bv_deg=d1_g6["theta_bv_deg"],
        eps_th_param=d1_g6["eps_th_param"],
        alpha_tr_perp=d1_g6["alpha_tr_perp"],
        sig_m_max=d1_g6["sig_m_max"],
        aniso_core=d1_g6["aniso_core"],
        rho_eps=d1_g6["rho_eps"],
        zeta_p_mhd_o2=zeta_mhd_all,
        zeta_p_tr_o2=zeta_tr_all,
        h_o2_curves=h_o2_curves,
        h_o1_curves=h_o1_curves,
        flat_o2_curves=flat_o2_curves,
        **arr_out,
    )
    os.chmod(out_npz, 0o600)

    m_in = qperp & in_hb & np.isfinite(arr_out["h_tr_o2"])
    m_ct = qperp & out_hb & np.isfinite(arr_out["h_tr_o2"])
    m_mhd = csw & in_mag & np.isfinite(arr_out["h_mhd_o2"])
    m_hcs = hcs_belt & np.isfinite(arr_out["h_tr_o2"])

    def _med(a: np.ndarray, mask: np.ndarray) -> float | None:
        v = a[mask]
        v = v[np.isfinite(v)]
        return round(float(np.median(v)), 4) if len(v) > 0 else None

    summary = {
        "encounter": enc_id,
        "orbital_epoch": enc_row["orbital_epoch"],
        "r_min_rsun": enc_row["r_min_rsun"],
        "walltime_seconds": round(time.time() - t0_wall, 2),
        "n_windows_processed": n_processed,
        "n_in_qperp": int(np.sum(m_in)),
        "n_ctrl_qperp": int(np.sum(m_ct)),
        "n_hcs_belt": int(np.sum(m_hcs)),
        "median_h_mhd_o2": _med(arr_out["h_mhd_o2"], m_mhd),
        "median_c2_mhd": _med(arr_out["c2_mhd"], m_mhd),
        "median_h_tr_o1_in_saturated": _med(arr_out["h_tr_o1_sat"], m_in),
        "median_h_tr_o1_ctrl_saturated": _med(arr_out["h_tr_o1_sat"], m_ct),
        "median_h_tr_o2_in": _med(arr_out["h_tr_o2"], m_in),
        "median_h_tr_o2_ctrl": _med(arr_out["h_tr_o2"], m_ct),
        "median_h_tr_db3_in": _med(arr_out["h_tr_db3"], m_in),
        "median_h_tr_db3_ctrl": _med(arr_out["h_tr_db3"], m_ct),
        "median_c2_tr_in": _med(arr_out["c2_tr"], m_in),
        "median_c2_tr_ctrl": _med(arr_out["c2_tr"], m_ct),
        "median_flat_tr_in": _med(arr_out["flat_tr_o2"], m_in),
        "median_flat_tr_ctrl": _med(arr_out["flat_tr_o2"], m_ct),
        "median_flat_tr_hcs": _med(arr_out["flat_tr_o2"], m_hcs),
    }
    out_json = RUNS_G7_ROOT / f"summary_d4_{enc_id}.json"
    out_json.write_text(json.dumps(summary, indent=2))
    os.chmod(out_json, 0o600)
    print(f"=== [{enc_id}] D4 COMPLETED IN {summary['walltime_seconds']} s: {json.dumps(summary)} ===", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
