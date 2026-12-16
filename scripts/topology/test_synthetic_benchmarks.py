#!/usr/bin/env python3
"""
Synthetic Ground-Truth Validation Suite for Direction 3 (D4) and Direction 1 (D5) Estimators.

Verifies:
1. Exact recovery of Holder/Besov exponents across BOTH rough (H = 1/3) and super-Lipschitz
   smooth (H = 1.22, 1.41) vector fields by 2nd-order increments and db3 wavelets, while
   confirming the predicted h = 1 saturation failure of naive 1st-order increments.
2. Clean separation of monofractal Gaussian fBm (c2 ~ 0) from multiplicative log-normal
   multifractal cascades (c2 < 0, broad singularity width Delta_h).
3. Exact 3D cubical Persistent Homology (H_0, H_1, H_2) on analytic unimodal bridges,
   detached bimodal peaks, toroidal rings (beta_1 = 1), hollow cavities (beta_2 = 1),
   and TPS-masked boundary domains.
4. Isometric 3D Sliced-Wasserstein & Debiased Sinkhorn accuracy and Kennel-Engelmann
   wave-frame Cyclotron-Resonant Diffusion Shell recovery (u_opt / v_A ~ 1.0, A_res > 0.5).
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from multifractal_roughness import (
    P_GRID_DEFAULT,
    compute_db3_wavelet_multifractal,
    compute_increment_structure_functions,
    fit_scaling_and_singularity_spectrum,
)
from phase_space_tda import (
    compute_wave_frame_resonant_arc_score,
    cubical_superlevel_ph_3d,
    debiased_sinkhorn_w2_3d,
    sliced_wasserstein_3d,
)


def synthesize_powerlaw_vector_field(
    n: int,
    dt: float,
    alpha_psd: float,
    noise_amp: float = 0.0,
    seed: int = 42,
) -> np.ndarray:
    """Generate 2-component stationary Gaussian field with exact PSD P(f) ~ f^{alpha_psd}."""
    rng = np.random.default_rng(seed)
    freqs = np.fft.rfftfreq(n, d=dt)
    amp = np.zeros_like(freqs)
    pos = freqs > 0
    # E[|X(f)|^2] ~ f^{alpha_psd} -> |X(f)| ~ f^{alpha_psd / 2}
    amp[pos] = (freqs[pos] / freqs[1]) ** (0.5 * alpha_psd)
    out = np.zeros((n, 2), dtype=np.float64)
    for c in range(2):
        phases = rng.uniform(0.0, 2.0 * math.pi, size=len(freqs))
        spec = amp * (np.cos(phases) + 1j * np.sin(phases))
        sig = np.fft.irfft(spec, n=n)
        sig /= np.std(sig)
        if noise_amp > 0:
            sig = sig + rng.normal(0.0, noise_amp, size=n)
        out[:, c] = sig
    return out


def synthesize_multifractal_cascade(n_pow2: int = 32768, sigma_ln: float = 0.32, seed: int = 7) -> np.ndarray:
    """Generate multiplicative log-normal cascade modulating fBm increments (c2 < 0)."""
    rng = np.random.default_rng(seed)
    levels = int(round(math.log2(n_pow2)))
    weights = np.ones(1, dtype=np.float64)
    for _ in range(levels):
        w_left = weights * np.exp(rng.normal(-0.5 * sigma_ln**2, sigma_ln, size=len(weights)))
        w_right = weights * np.exp(rng.normal(-0.5 * sigma_ln**2, sigma_ln, size=len(weights)))
        weights = np.empty(2 * len(weights), dtype=np.float64)
        weights[0::2] = w_left
        weights[1::2] = w_right
    inc = np.column_stack([
        weights * rng.normal(0.0, 1.0, size=n_pow2),
        weights * rng.normal(0.0, 1.0, size=n_pow2),
    ])
    # Integrate and lightly high-pass to mimic H ~ 0.35 intermittent cascade
    b_raw = np.cumsum(inc, axis=0)
    freqs = np.fft.rfftfreq(n_pow2, d=1.0)
    out = np.zeros_like(b_raw)
    for c in range(2):
        sp = np.fft.rfft(b_raw[:, c])
        pos = freqs > 0
        # Convert H=0.5 random walk to H ~ 0.33 rough cascade while preserving multiplicative intermittency
        sp[pos] *= freqs[pos] ** (0.5 - 0.33)
        sp[0] = 0.0
        out[:, c] = np.fft.irfft(sp, n=n_pow2)
    return out


def run_all_tests() -> dict:
    results = {}
    n = 32768
    dt = 1.0 / 73.24
    lags = np.unique(np.round(np.geomspace(3, 512, 24)).astype(np.int64))

    # --- Test 1: D4 Roughness vs Super-Lipschitz Smoothness & O(1) Saturation ---
    cases = [
        ("mhd_rough_h033", -5.0 / 3.0, 1.0 / 3.0, 0.002),
        ("ctrl_smooth_h122", -3.44, 1.22, 0.0005),
        ("inhb_smooth_h141", -3.82, 1.41, 0.0005),
    ]
    t1 = {}
    for label, alpha, h_true, n_amp in cases:
        b = synthesize_powerlaw_vector_field(n, dt, alpha, noise_amp=n_amp, seed=101)
        inc = compute_increment_structure_functions(b, dt, lags, P_GRID_DEFAULT)
        wav = compute_db3_wavelet_multifractal(b, dt, P_GRID_DEFAULT, "db3")
        m_i = (inc["lags_samples"] >= 6) & (inc["lags_samples"] <= 180) & (inc["snr_order2"] >= 15.0)
        m_w = (wav["j_levels"] >= 3) & (wav["j_levels"] <= 8) & (wav["snr_wav"] >= 15.0)
        f_o1 = fit_scaling_and_singularity_spectrum(inc["tau_sec"], inc["s_p_order1"], P_GRID_DEFAULT, m_i)
        f_o2 = fit_scaling_and_singularity_spectrum(inc["tau_sec"], inc["s_p_order2"], P_GRID_DEFAULT, m_i)
        f_db3 = fit_scaling_and_singularity_spectrum(
            wav["tau_sec"], wav["s_p_wav"], P_GRID_DEFAULT, m_w, wav["kap1_wav"], wav["kap2_wav"]
        )
        t1[label] = {
            "h_true": round(h_true, 4),
            "h_o1": round(f_o1["h_q2"], 4),
            "h_o2": round(f_o2["h_q2"], 4),
            "h_db3": round(f_db3["h_q2"], 4),
            "c2_db3": round(f_db3["c2_intermittency"], 4),
        }
    results["test1_regularity_and_saturation"] = t1

    assert abs(t1["mhd_rough_h033"]["h_o2"] - 0.3333) < 0.06, f"MHD H_o2 failed: {t1['mhd_rough_h033']}"
    assert abs(t1["mhd_rough_h033"]["h_db3"] - 0.3333) < 0.06, f"MHD H_db3 failed: {t1['mhd_rough_h033']}"
    # Verify 1st-order increment saturates <= 1.00 when H_true = 1.41!
    assert t1["inhb_smooth_h141"]["h_o1"] < 1.02, f"Expected O1 saturation: {t1['inhb_smooth_h141']}"
    # Verify 2nd-order and db3 cleanly resolve H=1.22 and H=1.41 and their step!
    assert abs(t1["ctrl_smooth_h122"]["h_o2"] - 1.22) < 0.08, f"Ctrl H_o2 failed: {t1['ctrl_smooth_h122']}"
    assert abs(t1["inhb_smooth_h141"]["h_o2"] - 1.41) < 0.08, f"InHB H_o2 failed: {t1['inhb_smooth_h141']}"
    assert (t1["inhb_smooth_h141"]["h_o2"] - t1["ctrl_smooth_h122"]["h_o2"]) > 0.13

    # --- Test 2: Multifractal Cascade vs Monofractal Gaussian ---
    b_mf = synthesize_multifractal_cascade(n, sigma_ln=0.32, seed=19)
    wav_mf = compute_db3_wavelet_multifractal(b_mf, dt, P_GRID_DEFAULT, "db3", sigma_w2=0.0)
    inc_mf = compute_increment_structure_functions(b_mf, dt, lags, P_GRID_DEFAULT, sigma_w2=0.0)
    m_w_mf = (wav_mf["j_levels"] >= 2) & (wav_mf["j_levels"] <= 8)
    m_i_mf = (inc_mf["lags_samples"] >= 4) & (inc_mf["lags_samples"] <= 256)
    f_mf_w = fit_scaling_and_singularity_spectrum(
        wav_mf["tau_sec"], wav_mf["s_p_wav"], P_GRID_DEFAULT, m_w_mf, wav_mf["kap1_wav"], wav_mf["kap2_wav"]
    )
    f_mf_i = fit_scaling_and_singularity_spectrum(inc_mf["tau_sec"], inc_mf["s_p_order2"], P_GRID_DEFAULT, m_i_mf)
    results["test2_multifractal_vs_monofractal"] = {
        "mono_c2": t1["mhd_rough_h033"]["c2_db3"],
        "multi_c2": round(f_mf_w["c2_intermittency"], 4),
        "multi_dh": round(f_mf_i["delta_h_width"], 4),
    }
    assert f_mf_w["c2_intermittency"] < -0.04 and abs(t1["mhd_rough_h033"]["c2_db3"]) < 0.035
    assert f_mf_i["delta_h_width"] > 0.18

    # --- Test 3: Exact 3D Cubical Persistent Homology (H0, H1, H2 + TPS Boundary) ---
    gx, gy, gz = np.meshgrid(
        np.linspace(-2.0, 2.0, 15),
        np.linspace(-2.0, 2.0, 21),
        np.linspace(-2.0, 2.0, 15),
        indexing="ij",
    )
    dom_all = np.ones_like(gx, dtype=bool)

    # 3a. Single unimodal Gaussian
    u_uni = np.exp(-0.5 * (gx**2 + gy**2 + gz**2))
    u_uni = np.where(u_uni >= 0.08, (u_uni - 0.08) / 0.92, 0.0)
    ph_uni = cubical_superlevel_ph_3d(u_uni, dom_all)
    assert ph_uni["p0_second"] == 0.0 and ph_uni["beta1_max"] == 0 and ph_uni["p2_cavity_max"] == 0.0

    # 3b. Detached bimodal distribution
    u_bi_raw = np.exp(-2.2 * ((gx - 0.0) ** 2 + (gy + 1.0) ** 2 + gz**2)) + 0.80 * np.exp(
        -2.2 * ((gx - 0.0) ** 2 + (gy - 1.0) ** 2 + gz**2)
    )
    u_bi = np.clip((u_bi_raw - 0.05) / (np.max(u_bi_raw) - 0.05), 0.0, 1.0)
    ph_bi = cubical_superlevel_ph_3d(u_bi, dom_all)
    assert ph_bi["p0_second"] > 0.45

    # 3c. Toroidal ring in (gx, gz) plane -> exact beta_1 = 1!
    r_cyl = np.sqrt(gx**2 + gz**2)
    u_tor_raw = np.exp(-3.5 * ((r_cyl - 1.05) ** 2 + gy**2))
    u_tor = np.clip((u_tor_raw - 0.10) / (np.max(u_tor_raw) - 0.10), 0.0, 1.0)
    ph_tor = cubical_superlevel_ph_3d(u_tor, dom_all)
    assert ph_tor["beta1_max"] == 1 and ph_tor["p2_cavity_max"] == 0.0

    # 3d. Hollow 3D spherical shell -> exact beta_2 = 1 internally, AND if sliced open by TPS mask -> beta_2 = 0!
    r_sph = np.sqrt(gx**2 + gy**2 + gz**2)
    u_sh_raw = np.exp(-4.5 * ((r_sph - 1.10) ** 2))
    u_sh = np.clip((u_sh_raw - 0.10) / (np.max(u_sh_raw) - 0.10), 0.0, 1.0)
    ph_sh_closed = cubical_superlevel_ph_3d(u_sh, dom_all)
    dom_tps_cut = dom_all.copy()
    dom_tps_cut[:7, :, :] = False  # TPS cuts right into interior cavity -> cavity opens to boundary!
    ph_sh_cut = cubical_superlevel_ph_3d(u_sh, dom_tps_cut)
    assert ph_sh_closed["p2_cavity_max"] > 0.30 and ph_sh_cut["p2_cavity_max"] == 0.0

    results["test3_cubical_ph_3d"] = {
        "unimodal_p0_second": ph_uni["p0_second"],
        "bimodal_p0_second": round(ph_bi["p0_second"], 4),
        "torus_beta1_max": ph_tor["beta1_max"],
        "shell_closed_p2": round(ph_sh_closed["p2_cavity_max"], 4),
        "shell_tps_cut_p2": round(ph_sh_cut["p2_cavity_max"], 4),
    }

    # --- Test 4: Isometric 3D Optimal Transport & Wave-Frame Resonant Diffusion Shell ---
    rng = np.random.default_rng(77)
    pts0 = rng.normal(0.0, 50.0, size=(300, 3))
    w0 = np.ones(300) / 300.0
    shift = np.array([60.0, -30.0, 20.0])  # norm = 70.0 km/s
    pts1 = pts0 + shift[None, :]
    sw_self = sliced_wasserstein_3d(pts0, w0, pts0, w0)
    sw_shift = sliced_wasserstein_3d(pts0, w0, pts1, w0)
    sk_self = debiased_sinkhorn_w2_3d(pts0, w0, pts0, w0)
    sk_shift = debiased_sinkhorn_w2_3d(pts0, w0, pts1, w0)
    assert sw_self < 1e-10 and sk_self < 1e-6
    assert abs(sw_shift - 70.0) < 1.5 and abs(sk_shift - 70.0) < 2.5

    # Wave-frame resonant shell vs plasma-frame isotropic shell
    va = 120.0
    vp_g, vperp_g = np.meshgrid(np.linspace(-220.0, 260.0, 32), np.linspace(15.0, 260.0, 24))
    vp_f = vp_g.ravel()
    vperp_f = vperp_g.ravel()
    # Case A: Plasma-centered bi-Maxwellian
    lnf_plasma = -((vp_f / 65.0) ** 2 + (vperp_f / 70.0) ** 2)
    m_pl = lnf_plasma > -5.0
    res_pl = compute_wave_frame_resonant_arc_score(vp_f[m_pl], vperp_f[m_pl], lnf_plasma[m_pl], va)

    # Case B: Outward wave-frame pitch-angle resonant shell centered at +1.0 v_A
    r_wave = np.sqrt((vp_f - 1.0 * va) ** 2 + vperp_f**2)
    lnf_wave = -((r_wave / 95.0) ** 2)
    m_wv = (lnf_wave > -4.8) & (vp_f > -120.0) & (vp_f < 140.0)
    res_wv = compute_wave_frame_resonant_arc_score(vp_f[m_wv], vperp_f[m_wv], lnf_wave[m_wv], va)

    assert res_pl["a_res_score"] < 0.0 and abs(res_pl["u_opt_over_va"]) <= 0.25
    assert res_wv["a_res_score"] > 0.70 and abs(res_wv["u_opt_over_va"] - 1.0) <= 0.15

    results["test4_optimal_transport_and_resonant_shell"] = {
        "sw2_self": sw_self,
        "sw2_shift_true70": round(sw_shift, 3),
        "sinkhorn_shift_true70": round(sk_shift, 3),
        "plasma_frame_a_res": round(res_pl["a_res_score"], 4),
        "plasma_frame_u_opt": round(res_pl["u_opt_over_va"], 3),
        "wave_frame_a_res": round(res_wv["a_res_score"], 4),
        "wave_frame_u_opt": round(res_wv["u_opt_over_va"], 3),
    }
    return results


if __name__ == "__main__":
    out = run_all_tests()
    print("ALL SYNTHETIC BENCHMARKS PASSED:")
    print(json.dumps(out, indent=2))
