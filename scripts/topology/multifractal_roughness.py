#!/usr/bin/env python3
"""
Higher-Order Rough Vector-Field Geometry & Multifractal Singularity Estimators (Direction 3 / D4).

Implements noise-guarded 1st- and 2nd-order vector structure functions, orthogonal Daubechies-3
(3 vanishing moments) wavelet detail & Wavelet-Leader multifractal scaling, log-cumulants (c1, c2),
and Legendre singularity spectra D(h) across both the MHD inertial range (testing Onsager-Eyink
spontaneous stochasticity h <= 1/3) and the ion-kinetic transition range (resolving super-Lipschitz
smoothness h in (1, 2) where naive 1st-order increments saturate at h = 1).
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pywt


P_GRID_DEFAULT = np.array([0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0], dtype=np.float64)
K_GRID_COMMON = np.geomspace(3.0e-3, 6.0, 36)


def estimate_white_noise_var_per_component(b_perp: np.ndarray, dt: float) -> float:
    """
    Estimate single-component high-frequency white-noise variance sigma_w^2 in [0.72, 0.95] f_Nyq
    via Welch PSD median so structure functions and wavelet details exclude noise-dominated scales.
    """
    n = len(b_perp)
    if n < 512:
        return 0.0
    nperseg = min(n // 4, 1024)
    step = max(1, nperseg // 2)
    starts = np.arange(0, n - nperseg + 1, step)
    if len(starts) < 2:
        return 0.0
    idx = starts[:, None] + np.arange(nperseg)[None, :]
    win = np.hanning(nperseg)[None, :]
    win_norm = float(np.sum(win[0] ** 2))
    freqs = np.fft.rfftfreq(nperseg, d=dt)
    f_nyq = 0.5 / dt
    hi = (freqs >= 0.72 * f_nyq) & (freqs <= 0.95 * f_nyq)
    if int(np.sum(hi)) < 4:
        return 0.0

    var_sum = 0.0
    for c in range(b_perp.shape[1]):
        seg = b_perp[idx, c]
        ft = np.fft.rfft((seg - np.mean(seg, axis=1, keepdims=True)) * win, axis=1)
        # One-sided PSD S_1(f) in units^2 / Hz; white noise of variance sigma_w^2 has S_1(f) = 2 * dt * sigma_w^2
        psd_1 = (2.0 * dt / win_norm) * np.mean(np.abs(ft) ** 2, axis=0)
        nf_psd = float(np.median(psd_1[hi]))
        var_sum += nf_psd / (2.0 * dt)
    return var_sum / b_perp.shape[1]


def compute_increment_structure_functions(
    b_perp: np.ndarray,
    dt: float,
    lags_samples: np.ndarray,
    p_grid: np.ndarray = P_GRID_DEFAULT,
    sigma_w2: float | None = None,
) -> dict[str, np.ndarray]:
    """
    Compute 1st-order and 2nd-order vector increments of b_perp (shape (N, D)):
      Delta^(1)_tau B(t) = B(t + tau) - B(t)
      Delta^(2)_tau B(t) = B(t + tau) - 2 B(t) + B(t - tau)
    For D-dimensional isotropic white noise w ~ N(0, sigma_w^2 I_D):
      E[||Delta^(1) w||^2] = 2 * D * sigma_w^2
      E[||Delta^(2) w||^2] = 6 * D * sigma_w^2
    """
    n, d_comp = b_perp.shape
    if sigma_w2 is None:
        sigma_w2 = estimate_white_noise_var_per_component(b_perp, dt)

    lags = np.unique(np.asarray(lags_samples, dtype=np.int64))
    lags = lags[(lags >= 1) & (lags <= n // 5)]
    n_lags = len(lags)
    n_p = len(p_grid)

    s_p_1 = np.full((n_lags, n_p), np.nan, dtype=np.float64)
    s_p_2 = np.full((n_lags, n_p), np.nan, dtype=np.float64)
    kurt_1 = np.full(n_lags, np.nan, dtype=np.float64)
    kurt_2 = np.full(n_lags, np.nan, dtype=np.float64)
    snr_1 = np.full(n_lags, np.nan, dtype=np.float64)
    snr_2 = np.full(n_lags, np.nan, dtype=np.float64)

    nf1 = max(2.0 * d_comp * sigma_w2, 1e-30)
    nf2 = max(6.0 * d_comp * sigma_w2, 1e-30)
    # Gaussian vector of dimension D has E[||X||^4] / (E[||X||^2])^2 = (D + 2) / D (i.e. 2.0 for D=2, 3.0 for D=1)
    gauss_flatness = (d_comp + 2.0) / float(d_comp)

    for i, lag in enumerate(lags):
        diff1 = b_perp[lag:] - b_perp[:-lag]
        amp1 = np.linalg.norm(diff1, axis=1)
        m2_1 = float(np.mean(amp1**2))
        m4_1 = float(np.mean(amp1**4))
        snr_1[i] = m2_1 / nf1
        kurt_1[i] = (m4_1 / max(m2_1**2, 1e-30)) - gauss_flatness
        for j, p in enumerate(p_grid):
            s_p_1[i, j] = float(np.mean(amp1**p))

        if 2 * lag < n:
            diff2 = b_perp[2 * lag :] - 2.0 * b_perp[lag:-lag] + b_perp[: -2 * lag]
            amp2 = np.linalg.norm(diff2, axis=1)
            m2_2 = float(np.mean(amp2**2))
            m4_2 = float(np.mean(amp2**4))
            snr_2[i] = m2_2 / nf2
            kurt_2[i] = (m4_2 / max(m2_2**2, 1e-30)) - gauss_flatness
            for j, p in enumerate(p_grid):
                s_p_2[i, j] = float(np.mean(amp2**p))

    return {
        "lags_samples": lags,
        "tau_sec": lags.astype(np.float64) * dt,
        "p_grid": p_grid.copy(),
        "s_p_order1": s_p_1,
        "s_p_order2": s_p_2,
        "excess_flatness_order1": kurt_1,
        "excess_flatness_order2": kurt_2,
        "snr_order1": snr_1,
        "snr_order2": snr_2,
        "sigma_w2": float(sigma_w2),
    }


def compute_db3_wavelet_multifractal(
    b_perp: np.ndarray,
    dt: float,
    p_grid: np.ndarray = P_GRID_DEFAULT,
    wavelet_name: str = "db3",
    sigma_w2: float | None = None,
) -> dict[str, np.ndarray]:
    """
    Orthogonal Daubechies-3 (3 vanishing moments) multiresolution wavelet detail & Wavelet-Leader
    analysis for vector time series b_perp (N, D).

    In L^infinity normalization, detail norms ||d^(inf)(j, k)|| = 2^(-j/2) ||d^(L2)(j, k)|| scale as
    2^(j * h) across ALL Holder exponents h in (0, 3), cleanly bypassing the h = 1 saturation of
    first-order increments while preserving exact dyadic scale localization f_j = f_0 / (2^j * dt).
    """
    n, d_comp = b_perp.shape
    if sigma_w2 is None:
        sigma_w2 = estimate_white_noise_var_per_component(b_perp, dt)

    wav = pywt.Wavelet(wavelet_name)
    max_level = min(pywt.dwt_max_level(n, wav.dec_len), 13)
    if max_level < 3:
        raise ValueError(f"Signal too short (N={n}) for db3 wavelet decomposition.")

    # wavedec returns [cA_J, cD_J, cD_{J-1}, ..., cD_1]
    details_by_j: list[np.ndarray] = []
    coeffs_per_comp = [pywt.wavedec(b_perp[:, c], wav, mode="periodization", level=max_level) for c in range(d_comp)]

    # Center frequency of db3 wavelet (~0.667 cycles/sample at unit spacing)
    cf = pywt.central_frequency(wav)
    j_levels = np.arange(1, max_level + 1, dtype=np.int64)
    n_j = len(j_levels)
    n_p = len(p_grid)

    s_p_wav = np.full((n_j, n_p), np.nan, dtype=np.float64)
    s_p_lead = np.full((n_j, n_p), np.nan, dtype=np.float64)
    kap1_wav = np.full(n_j, np.nan, dtype=np.float64)
    kap2_wav = np.full(n_j, np.nan, dtype=np.float64)
    kap1_lead = np.full(n_j, np.nan, dtype=np.float64)
    kap2_lead = np.full(n_j, np.nan, dtype=np.float64)
    snr_wav = np.full(n_j, np.nan, dtype=np.float64)
    tau_j = (2.0**j_levels) * dt / max(cf, 0.5)
    freq_j = cf / ((2.0**j_levels) * dt)

    # First collect L^inf-normalized vector detail magnitudes at each scale j = 1..J
    # Note: for orthogonal wavelet, white noise has E[|d^(L2)|^2] = sigma_w^2, so E[||d^(inf)||^2] = D * sigma_w^2 * 2^(-j)
    for idx_j, j in enumerate(j_levels):
        # cD_j is at index -j in wavedec list
        arr_c = np.column_stack([coeffs_per_comp[c][-j] for c in range(d_comp)])
        # Trim 2 boundary coefficients on each side where possible to suppress periodization wraparound
        if len(arr_c) > 16:
            arr_c = arr_c[2:-2]
        amp_inf = (2.0 ** (-0.5 * j)) * np.linalg.norm(arr_c, axis=1)
        details_by_j.append(amp_inf)

        nf_j = max(d_comp * sigma_w2 * (2.0 ** (-j)), 1e-30)
        m2 = float(np.mean(amp_inf**2))
        snr_wav[idx_j] = m2 / nf_j

        pos = amp_inf[amp_inf > 1e-30]
        if len(pos) >= 8:
            ln_a = np.log(pos)
            kap1_wav[idx_j] = float(np.mean(ln_a))
            kap2_wav[idx_j] = float(np.var(ln_a, ddof=1))
            for k_p, p in enumerate(p_grid):
                s_p_wav[idx_j, k_p] = float(np.mean(pos**p))

    # Construct dyadic Wavelet Leaders starting from finest clean scale j_min (SNR >= 8)
    clean_js = np.where(snr_wav >= 8.0)[0]
    j_min_idx = int(clean_js[0]) if len(clean_js) > 0 else 0

    # Bottom-up dyadic tree supremum over 3-adjacent neighborhood (Wendt, Abry & Jaffard 2007)
    prev_fine_max: np.ndarray | None = None
    for idx_j in range(j_min_idx, n_j):
        cur = details_by_j[idx_j]
        m_len = len(cur)
        if m_len < 6:
            break
        # 3-adjacent spatial supremum at current scale
        cur_3 = np.maximum(cur[1:-1], np.maximum(cur[:-2], cur[2:]))
        if prev_fine_max is not None and len(prev_fine_max) >= 2 * len(cur_3):
            # Pair fine children [2k, 2k+1] matching interior indices 1..m_len-2
            fine_paired = np.maximum(prev_fine_max[2 : 2 + 2 * len(cur_3) : 2], prev_fine_max[3 : 3 + 2 * len(cur_3) : 2])
            if len(fine_paired) == len(cur_3):
                lead = np.maximum(cur_3, fine_paired)
            else:
                lead = cur_3
        else:
            lead = cur_3

        # Propagate unfiltered pair-wise max on raw cur for next coarser level alignment
        n_even = (m_len // 2) * 2
        if prev_fine_max is not None and len(prev_fine_max) >= 2 * m_len:
            merged = np.maximum(cur[:n_even], np.maximum(prev_fine_max[: 2 * n_even : 2], prev_fine_max[1 : 2 * n_even : 2]))
        else:
            merged = cur[:n_even]
        # 3-neighborhood at current level before pairing up
        m3 = np.maximum(merged, np.maximum(np.roll(merged, 1), np.roll(merged, -1)))
        prev_fine_max = m3

        pos_l = lead[lead > 1e-30]
        if len(pos_l) >= 8:
            ln_l = np.log(pos_l)
            kap1_lead[idx_j] = float(np.mean(ln_l))
            kap2_lead[idx_j] = float(np.var(ln_l, ddof=1))
            for k_p, p in enumerate(p_grid):
                s_p_lead[idx_j, k_p] = float(np.mean(pos_l**p))

    return {
        "j_levels": j_levels,
        "tau_sec": tau_j,
        "freq_hz": freq_j,
        "p_grid": p_grid.copy(),
        "s_p_wav": s_p_wav,
        "s_p_lead": s_p_lead,
        "kap1_wav": kap1_wav,
        "kap2_wav": kap2_wav,
        "kap1_lead": kap1_lead,
        "kap2_lead": kap2_lead,
        "snr_wav": snr_wav,
        "sigma_w2": float(sigma_w2),
    }


def fit_scaling_and_singularity_spectrum(
    scales_x: np.ndarray,
    s_p: np.ndarray,
    p_grid: np.ndarray,
    mask: np.ndarray,
    kap1: np.ndarray | None = None,
    kap2: np.ndarray | None = None,
) -> dict[str, Any]:
    """
    Fit zeta(p) where S_p(ell) ~ ell^{zeta(p)} across boolean `mask` (requiring >= 3 scale points),
    compute Legendre multifractal spectrum D(h) = inf_p (p*h - zeta(p) + 1) along 1D cut,
    and extract log-cumulants (c1, c2) and singularity width Delta_h = h_max - h_min.
    """
    idx = np.where(mask & np.isfinite(scales_x) & (scales_x > 0))[0]
    if len(idx) < 3:
        return {
            "valid": False,
            "n_scales": int(len(idx)),
            "h_q2": np.nan,
            "c1_mode_h": np.nan,
            "c2_intermittency": np.nan,
            "delta_h_width": np.nan,
            "zeta_p": [np.nan] * len(p_grid),
        }

    lx = np.log2(scales_x[idx])
    if np.ptp(lx) < 0.55:
        return {
            "valid": False,
            "n_scales": int(len(idx)),
            "h_q2": np.nan,
            "c1_mode_h": np.nan,
            "c2_intermittency": np.nan,
            "delta_h_width": np.nan,
            "zeta_p": [np.nan] * len(p_grid),
        }

    zeta_p = np.full(len(p_grid), np.nan, dtype=np.float64)
    for k_p in range(len(p_grid)):
        y = s_p[idx, k_p]
        if np.all(np.isfinite(y) & (y > 0)):
            zeta_p[k_p] = float(np.polyfit(lx, np.log2(y), 1)[0])

    if not np.all(np.isfinite(zeta_p)):
        return {
            "valid": False,
            "n_scales": int(len(idx)),
            "h_q2": np.nan,
            "c1_mode_h": np.nan,
            "c2_intermittency": np.nan,
            "delta_h_width": np.nan,
            "zeta_p": [np.nan] * len(p_grid),
        }

    # Find p=2 index
    idx_p2 = int(np.argmin(np.abs(p_grid - 2.0)))
    h_q2 = float(zeta_p[idx_p2] / p_grid[idx_p2])

    # Polynomial fit zeta(p) ~ c1 * p + 0.5 * c2 * p^2 + (c3/6) * p^3 to extract smooth Legendre D(h)
    poly_z = np.polyfit(p_grid, zeta_p, deg=min(3, len(p_grid) - 1))
    dpoly_z = np.polyder(poly_z)
    h_of_p = np.polyval(dpoly_z, p_grid)
    d_of_p = p_grid * h_of_p - np.polyval(poly_z, p_grid) + 1.0

    # Also check direct log-cumulant regression if kap1, kap2 provided (ln 2 conversion)
    ln2 = math.log(2.0)
    if kap1 is not None and np.all(np.isfinite(kap1[idx])):
        c1 = float(np.polyfit(lx, kap1[idx] / ln2, 1)[0])
    else:
        c1 = float(np.polyval(dpoly_z, 0.0))

    if kap2 is not None and np.all(np.isfinite(kap2[idx])):
        c2 = float(np.polyfit(lx, kap2[idx] / ln2, 1)[0])
    else:
        ddpoly_z = np.polyder(dpoly_z)
        c2 = float(np.polyval(ddpoly_z, 0.0))

    delta_h = float(np.max(h_of_p) - np.min(h_of_p))

    return {
        "valid": True,
        "n_scales": int(len(idx)),
        "h_q2": h_q2,
        "c1_mode_h": c1,
        "c2_intermittency": c2,
        "delta_h_width": delta_h,
        "zeta_p": [float(v) for v in zeta_p],
        "h_spectrum": [float(v) for v in h_of_p],
        "D_spectrum": [float(v) for v in d_of_p],
    }


def analyze_interval_rough_geometry(
    t_sec: np.ndarray,
    b_nt: np.ndarray,
    vrel_perp_kms: float,
    ell_i_km: float,
    target_fs_hz: float = 73.24,
) -> dict[str, Any]:
    """
    End-to-end frozen-window rough-geometry & multifractal estimator on a 10-minute magnetic
    interval, matching the exact uniform 73.24 Hz grid and pure perpendicular basis (e1, e2)
    of ADR-0002 / ADR-0003.
    """
    empty = {
        "valid_mhd": False,
        "valid_tr": False,
        "h_mhd_o2": np.nan,
        "h_mhd_db3": np.nan,
        "c1_mhd": np.nan,
        "c2_mhd": np.nan,
        "dh_mhd": np.nan,
        "flat_mhd_o2": np.nan,
        "h_tr_o1_sat": np.nan,
        "h_tr_o2": np.nan,
        "h_tr_db3": np.nan,
        "c1_tr": np.nan,
        "c2_tr": np.nan,
        "dh_tr": np.nan,
        "flat_tr_o2": np.nan,
    }
    if len(t_sec) < 1000 or not (np.isfinite(ell_i_km) and ell_i_km > 0):
        return empty
    dt_raw = float(np.median(np.diff(t_sec)))
    if dt_raw <= 0 or dt_raw > 0.30:
        return empty

    dec = max(1, int(round((1.0 / dt_raw) / target_fs_hz)))
    if dec > 1:
        n_trim = (len(t_sec) // dec) * dec
        t_d = t_sec[:n_trim].reshape(-1, dec).mean(axis=1)
        b_d = b_nt[:n_trim].reshape(-1, dec, 3).mean(axis=1)
    else:
        t_d, b_d = t_sec, b_nt

    dt = float(np.median(np.diff(t_d)))
    t_uni = np.arange(t_d[0], t_d[-1], dt)
    if len(t_uni) < 1024:
        return empty

    bx = np.interp(t_uni, t_d, b_d[:, 0])
    by = np.interp(t_uni, t_d, b_d[:, 1])
    bz = np.interp(t_uni, t_d, b_d[:, 2])

    b0 = np.array([np.mean(bx), np.mean(by), np.mean(bz)])
    b0_mag = float(np.linalg.norm(b0))
    if b0_mag < 0.5:
        return empty
    b_hat = b0 / b0_mag
    ref = np.array([0.0, 0.0, 1.0]) if abs(b_hat[2]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(ref, b_hat)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(b_hat, e1)

    b_mat = np.column_stack([bx - b0[0], by - b0[1], bz - b0[2]])
    b_perp = np.column_stack([b_mat @ e1, b_mat @ e2])

    sigma_w2 = estimate_white_noise_var_per_component(b_perp, dt)
    v_perp_safe = max(float(vrel_perp_kms), 40.0)

    # Dense logarithmic lag grid spanning 1 sample to N/8 (~0.014 s to ~75 s)
    lags = np.unique(np.round(np.geomspace(1.0, min(len(t_uni) // 6, 4096), 44)).astype(np.int64))
    inc = compute_increment_structure_functions(b_perp, dt, lags, P_GRID_DEFAULT, sigma_w2=sigma_w2)

    # Convert temporal lag tau to k_perp * ell_i = (2*pi / (v_perp * 2*tau)) * ell_i = pi * ell_i / (v_perp * tau)
    # Note: a half-wavelength difference lag tau corresponds to frequency f = 1 / (2 * tau) -> k_perp = pi / (v_perp * tau)
    k_inc = (math.pi / (v_perp_safe * inc["tau_sec"])) * ell_i_km
    f_inc = 0.5 / inc["tau_sec"]
    f_nyq = 0.5 / dt

    # 1. MHD Inertial Band: k_perp * ell_i in [0.006, 0.12]
    m_mhd_inc = (k_inc >= 0.006) & (k_inc <= 0.12) & (inc["snr_order2"] >= 10.0)
    fit_mhd_o2 = fit_scaling_and_singularity_spectrum(inc["tau_sec"], inc["s_p_order2"], P_GRID_DEFAULT, m_mhd_inc)

    # 2. Ion-Kinetic Transition Band: k_perp * ell_i in [0.70, 2.50] (strictly > 8x noise variance)
    m_tr_o1 = (k_inc >= 0.70) & (k_inc <= 2.50) & (f_inc <= min(18.0, 0.55 * f_nyq)) & (inc["snr_order1"] >= 8.0)
    m_tr_o2 = (k_inc >= 0.70) & (k_inc <= 2.50) & (f_inc <= min(18.0, 0.55 * f_nyq)) & (inc["snr_order2"] >= 8.0)
    fit_tr_o1 = fit_scaling_and_singularity_spectrum(inc["tau_sec"], inc["s_p_order1"], P_GRID_DEFAULT, m_tr_o1)
    fit_tr_o2 = fit_scaling_and_singularity_spectrum(inc["tau_sec"], inc["s_p_order2"], P_GRID_DEFAULT, m_tr_o2)

    # 3. Orthogonal Daubechies-3 Wavelet Multiresolution (13 dyadic levels) + Interpolated Dense Wavelet/CWT check
    wav_res = compute_db3_wavelet_multifractal(b_perp, dt, P_GRID_DEFAULT, "db3", sigma_w2=sigma_w2)
    k_wav = (2.0 * math.pi * wav_res["freq_hz"] / v_perp_safe) * ell_i_km
    m_mhd_wav = (k_wav >= 0.005) & (k_wav <= 0.15) & (wav_res["snr_wav"] >= 10.0)
    # Because [0.70, 2.50] spans 1.84 octaves (2 dyadic points), include [0.55, 2.80] (>= 3 dyadic octaves) for dyadic db3 regression
    m_tr_wav = (k_wav >= 0.55) & (k_wav <= 2.80) & (wav_res["freq_hz"] <= min(18.0, 0.55 * f_nyq)) & (wav_res["snr_wav"] >= 8.0)

    fit_mhd_wav = fit_scaling_and_singularity_spectrum(
        wav_res["tau_sec"], wav_res["s_p_wav"], P_GRID_DEFAULT, m_mhd_wav, wav_res["kap1_wav"], wav_res["kap2_wav"]
    )
    fit_tr_wav = fit_scaling_and_singularity_spectrum(
        wav_res["tau_sec"], wav_res["s_p_wav"], P_GRID_DEFAULT, m_tr_wav, wav_res["kap1_wav"], wav_res["kap2_wav"]
    )

    out = dict(empty)
    out["valid_mhd"] = bool(fit_mhd_o2["valid"])
    out["valid_tr"] = bool(fit_tr_o2["valid"])
    if fit_mhd_o2["valid"]:
        out["h_mhd_o2"] = fit_mhd_o2["h_q2"]
        out["c1_mhd"] = fit_mhd_wav["c1_mode_h"] if fit_mhd_wav["valid"] else fit_mhd_o2["c1_mode_h"]
        out["c2_mhd"] = fit_mhd_wav["c2_intermittency"] if fit_mhd_wav["valid"] else fit_mhd_o2["c2_intermittency"]
        out["dh_mhd"] = fit_mhd_o2["delta_h_width"]
        out["h_mhd_db3"] = fit_mhd_wav["h_q2"] if fit_mhd_wav["valid"] else np.nan
        out["flat_mhd_o2"] = float(np.nanmedian(inc["excess_flatness_order2"][m_mhd_inc]))
        out["zeta_p_mhd_o2"] = fit_mhd_o2["zeta_p"]

    if fit_tr_o2["valid"]:
        out["h_tr_o1_sat"] = fit_tr_o1["h_q2"] if fit_tr_o1["valid"] else np.nan
        out["h_tr_o2"] = fit_tr_o2["h_q2"]
        out["h_tr_db3"] = fit_tr_wav["h_q2"] if fit_tr_wav["valid"] else np.nan
        out["c1_tr"] = fit_tr_wav["c1_mode_h"] if fit_tr_wav["valid"] else fit_tr_o2["c1_mode_h"]
        out["c2_tr"] = fit_tr_wav["c2_intermittency"] if fit_tr_wav["valid"] else fit_tr_o2["c2_intermittency"]
        out["dh_tr"] = fit_tr_o2["delta_h_width"]
        out["flat_tr_o2"] = float(np.nanmedian(inc["excess_flatness_order2"][m_tr_o2]))
        out["zeta_p_tr_o2"] = fit_tr_o2["zeta_p"]

    # Continuous scale-by-scale local Holder curve h_loc(k_perp * ell_i) and excess flatness on K_GRID_COMMON
    h_curve = np.full(len(K_GRID_COMMON), np.nan, dtype=np.float64)
    h_o1_curve = np.full(len(K_GRID_COMMON), np.nan, dtype=np.float64)
    flat_curve = np.full(len(K_GRID_COMMON), np.nan, dtype=np.float64)

    idx_p2 = int(np.argmin(np.abs(P_GRID_DEFAULT - 2.0)))
    clean_o2 = (
        np.isfinite(inc["s_p_order2"][:, idx_p2])
        & (inc["s_p_order2"][:, idx_p2] > 0)
        & (inc["snr_order2"] >= 8.0)
        & (f_inc <= min(18.0, 0.55 * f_nyq))
    )
    if int(np.sum(clean_o2)) >= 5:
        tau_c = inc["tau_sec"][clean_o2]
        k_c = k_inc[clean_o2]
        s2_o2 = inc["s_p_order2"][clean_o2, idx_p2]
        s2_o1 = inc["s_p_order1"][clean_o2, idx_p2]
        fl_c = inc["excess_flatness_order2"][clean_o2]

        h_loc_o2 = 0.5 * np.gradient(np.log(s2_o2), np.log(tau_c))
        h_loc_o1 = 0.5 * np.gradient(np.log(np.maximum(s2_o1, 1e-30)), np.log(tau_c))

        # Sort ascending in k_c for interpolation
        ord_k = np.argsort(k_c)
        ks = k_c[ord_k]
        lk = np.log10(ks)
        lk_grid = np.log10(K_GRID_COMMON)
        in_rng = (K_GRID_COMMON >= ks[0]) & (K_GRID_COMMON <= ks[-1])
        h_curve[in_rng] = np.interp(lk_grid[in_rng], lk, h_loc_o2[ord_k])
        h_o1_curve[in_rng] = np.interp(lk_grid[in_rng], lk, h_loc_o1[ord_k])
        flat_curve[in_rng] = np.interp(lk_grid[in_rng], lk, fl_c[ord_k])

    out["h_o2_k_curve"] = h_curve
    out["h_o1_k_curve"] = h_o1_curve
    out["flat_o2_k_curve"] = flat_curve
    return out
