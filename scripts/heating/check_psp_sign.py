"""Cross-check private PSP products and summarize remaining observational limits."""
import json
import sys
from pathlib import Path

import numpy as np

import psp_sign_joint as joint
import psp_sign_support as particles
import psp_sign_waves as waves


def quantiles(a):
    a = a[np.isfinite(a)]
    return np.percentile(a, [10, 50, 90]).round(5).tolist() if len(a) else []


def check_sampling(sc, enc):
    src = json.loads(Path(f"sampling_{enc}.json").read_text())
    assert np.all(np.diff(sc["time"]) > 0)
    assert np.all(sc["count_sum_ok"]) and not np.any(sc["invalid_bins"])
    assert not np.any(sc["eligible"] & ~(sc["member"] & sc["prior"]))
    assert np.all(np.isfinite(sc["fit_time"][sc["member"]]))
    selected = sc["eligible"] & sc["open_ch_blind"] & sc["in_mag_win"]
    assert particles.summarize(sc, sc["open_ch_blind"] & sc["in_mag_win"]) == src["ch_mag"]
    for key in ("four", "narrow", "grid", "sys"):
        assert np.all(sc[key] <= sc["center"])
    assert np.all((sc["center"] == 0) | (sc["counts"] & sc["eligible"]))
    for name in ("vel", "rel", "bhat"):
        assert np.all(np.isfinite(sc[name][selected]))
    speeds = [np.linalg.norm(sc[k][selected], axis=1) for k in ("vel", "rel")]
    np.testing.assert_allclose(*speeds, rtol=0., atol=.001)
    return selected


def inspect_backbone(sc, select, bb):
    """Nearest G5 bin to each scan. The G5 centres can straddle UTC minutes."""
    if not select.any():
        return {"n": 0}
    t = sc["time"][select]
    idx = particles.closest(bb["t_unix"], t)
    lag = abs(bb["t_unix"][idx]-t)
    assert np.all(lag <= 30.001)
    k = np.unique(idx)
    qtn = np.isfinite(bb["np_qtn"])
    assert np.array_equal(qtn, bb["np_tier"] == 1)
    valid_pair = k[qtn[k] & np.isfinite(bb["np_spi_cal"][k])]
    diff = bb["np_spi_cal"][valid_pair]/bb["np_qtn"][valid_pair]-1
    alpha = np.isfinite(bb["a_he"][k])
    # Sensitivity to replacing the fitted core by the archived one-minute
    # partial tensor ratio. Hold all other coordinates fixed.
    with np.errstate(divide="ignore", invalid="ignore"):
        partial = bb["tperp_l3_ev"][idx]/bb["tpara_l3_ev"][idx]
    positive = (np.isfinite(partial) & (partial > 0)
                & (bb["tpara_l3_ev"][idx] > 0))
    lo, hi = particles.band(sc["ratio"][select], sc["va"][select])
    low_alt, high_alt = particles.band(partial, sc["va"][select])
    overlap = positive & (np.minimum(hi, high_alt) > np.maximum(lo, low_alt))
    r = bb["r_km"][k]
    groups = np.split(k, np.flatnonzero(np.diff(k) != 1)+1)
    spans = [np.ptp(bb["r_km"][g]) for g in groups if np.all(np.isfinite(bb["r_km"][g]))]
    return dict(n=len(t), bins=len(k), qtn=int(qtn[k].sum()),
                qtn_alpha=int(np.sum(qtn[k] & alpha)), paired=len(diff),
                cal_above_qtn=int(np.sum(diff > 0)), cal_minus_qtn_rel=quantiles(diff),
                delay_s=quantiles(lag), partial_n=int(positive.sum()),
                partial_overlap=int(overlap.sum()), partial_ratio=quantiles(partial[positive]),
                r_bins=int(np.isfinite(r).sum()), longest_bb_run=max(map(len, groups)),
                max_contiguous_range_km=round(float(max(spans)), 1) if spans else None)


def orbit(sc, root, enc):
    """Use the measured Sun-frame spacecraft radial speed, in km/s."""
    import cdflib
    speeds, radii = [], []
    for day in particles.DAYS[enc]:
        f = cdflib.CDF(root/"data"/"catalog"/enc/particles.L3/f"psp_swp_spi_sf00_l3_mom_{day}_v04.cdf")
        speeds.append(np.asarray(f.varget("SC_VEL_RTN_SUN"), float)[:, 0])
        radii.append(np.asarray(f.varget("SUN_DIST"), float))
    dr = np.concatenate(speeds)
    t, r = sc["time"], np.concatenate(radii)
    ii, jj = particles.closest(t, t-300), particles.closest(t, t+300)
    smooth = (abs(t[ii]-t+300) < 5) & (abs(t[jj]-t-300) < 5)
    s = smooth & sc["eligible"] & sc["in_mag_win"] & sc["open_ch_blind"]
    rate = (r[jj[s]]-r[ii[s]])/(t[jj[s]]-t[ii[s]])
    print(enc, "distance check", len(rate), quantiles(abs(rate-dr[s])), file=sys.stderr)
    assert np.nanmedian(abs(rate-dr[s])) < .5
    return dr


def leverage(sc, dr, mask):
    """Steady radial substitution, conditional on the partial bulk speed."""
    ok = mask & np.isfinite(dr) & (abs(dr) > 0) & (abs(dr) < 500)
    if not ok.any():
        return dict(n=int(mask.sum()), usable=0)
    lo, hi = particles.band(sc["ratio"][ok], sc["va"][ok])
    rel, speed = sc["rel"][ok, 0], abs(dr[ok])
    minimum = np.maximum(abs(rel)-hi, 0.)/speed
    midpoint = abs(rel-(lo+hi)/2)/speed
    return dict(n=int(mask.sum()), usable=int(ok.sum()), sc_kms=quantiles(speed),
                radial_mid=quantiles(midpoint), lower=quantiles(minimum),
                lower_over10=int(np.sum(minimum > 10)), lower_over20=int(np.sum(minimum > 20)),
                near_turn=int(np.sum(speed < 1)), inbound=int(np.sum(dr[ok] < 0)))


def check_comparison(sc, wv, j, enc, stage):
    flags = joint.load(stage, enc)
    src = json.loads(Path(f"{stage}_{enc}.json").read_text())
    assert set(flags) == set(src)
    for k, value in flags.items():
        assert value.dtype == bool
        assert not np.any(value & ~wv["valid"])
        assert src[k] == waves.tally(sc, wv, value)
    for name in ("center", "four", "narrow", "nearest", "sys", "grid", "both",
                 "opposite", "quarter", "half", "strong", "slower", "faster"):
        if stage == "sensitivity":
            np.testing.assert_array_equal(flags[name+"_18"], j[name])
        for suffix in ("", "_guard"):
            assert not np.any(flags[name+"_18"+suffix] & ~flags[name+"_30"+suffix])
        for limit in ("_18", "_30"):
            assert not np.any(flags[name+limit+"_guard"] & ~flags[name+limit])
    for name in ("center", "four", "narrow", "sys", "grid", "both", "quarter", "half"):
        assert not np.any(flags[name+"_18"] & ~flags[name+"_coverage"])
    for key, parent in (("partial_guard", "partial"), ("center_18_guard", "fundamental"),
                        ("fundamental", "stable_only"), ("stable_only", "center_18"),
                        ("margin_1hz", "center_18_guard"), ("no_flags", "center_18_guard")):
        assert not np.any(flags[key] & ~flags[parent])
    np.testing.assert_array_equal(flags["both_axes"], flags["center_18"] & j["center"])
    for suffix in ("_18", "_30", "_18_guard", "_30_guard"):
        assert not np.any(flags["both"+suffix] & ~(flags["grid"+suffix] & flags["sys"+suffix]))
    return flags


def inspect(enc, root):
    sc, wv, spec, j = (joint.load(key, enc) for key in ("sampling", "waves", "spectra", "joint"))
    primary = check_sampling(sc, enc)
    np.testing.assert_array_equal(wv["selected"], primary)
    assert waves.summarize(sc, wv) == json.loads(Path(f"waves_{enc}.json").read_text())
    assert joint.summarize(sc, wv, j) == json.loads(Path(f"joint_{enc}.json").read_text())
    np.testing.assert_array_equal(spec["minute"], np.unique(wv["minute"][wv["clean"]]))
    assert np.max(abs(spec["sigma"]), initial=0.) <= 1+1e-10
    assert np.all(wv["lh_unique"] <= wv["lh"])
    assert np.all(wv["rh_unique"] <= wv["rh"])
    assert not np.any(j["opposite"] & (wv["rh_unique"] < .7))
    assert not np.any(j["center"] & (wv["lh_unique"] < .7))
    assert not np.any((wv["lh_unique"] >= .7) & ~wv["unambiguous_grid"])
    assert not np.any(wv["valid"] & ~np.isin(wv["flags"], [0, 1024]))
    with np.load(root/"runs"/"catalog_g5"/f"backbone_PSP_{enc}.npz", allow_pickle=False) as x:
        bb = dict(x)
    valid = wv["valid"]
    within = (sc["vel"]*sc["bhat"]).sum(1)
    delta = abs(within[valid]-wv["proj_kms"][valid])
    result = dict(total=int(len(sc["time"])), eligible=int(sc["eligible"].sum()),
                  selected=inspect_backbone(sc, primary, bb),
                  joint=inspect_backbone(sc, j["center"], bb),
                  mach=quantiles(wv["flow_ratio"][valid]), delta_kms=quantiles(delta),
                  projected_ratio=quantiles(delta/sc["width"][valid]),
                  band_hz=quantiles((wv["high_hz"]-wv["low_hz"])[valid]),
                  flags0=waves.tally(sc, wv, valid & (wv["flags"] == 0)))
    for key in ("center", "four", "grid", "sys", "narrow"):
        result[key+"_tally"] = waves.tally(sc, wv, primary & (sc[key] == 3))
    dr = orbit(sc, root, enc)
    result["orbit_selected"] = leverage(sc, dr, primary)
    check_comparison(sc, wv, j, enc, "sensitivity")
    common = check_comparison(sc, wv, j, enc, "common")
    for label in ("center_18", "center_18_guard", "both_18_guard", "combined_screen"):
        sel = common[label]
        result[label] = dict(orbit=leverage(sc, dr, sel), density=inspect_backbone(sc, sel, bb))
    return result


if __name__ == "__main__":
    root = particles.private_root()
    report = {enc: inspect(enc, root) for enc in particles.DAYS}
    print(json.dumps(report, indent=2, allow_nan=False))
