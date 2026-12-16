"""Audit timing of the frozen PSP and Solar Orbiter alignments.

All counts refer to distinct PSP scans and bins. Existence of an admissible
downstream time never identifies the parcel or supplies a local derivative.
"""
import json

import cdflib
import numpy as np

from psp_sign_joint import load
from psp_sign_support import DAYS, private_root, unix


def pas_times(root, enc):
    times = []
    for path in sorted((root/"data"/"catalog"/enc/"SOLO_L2_SWA-PAS-VDF").glob("*.cdf")):
        f = cdflib.CDF(path)
        t = unix(f.varget("Epoch"))
        quality = f.varget("quality_factor")
        count = f.varget("total_count")
        if t.shape != quality.shape or t.shape != count.shape:
            raise ValueError("Check PAS metadata dimensions")
        # Use the existing G7 sweep convention only as an availability check.
        times.append(t[(quality == 0) & np.isfinite(count) & (count >= 50)])
    return np.unique(np.concatenate(times))


def alignment(root, enc):
    sc, wv, cm = (load(k, enc) for k in ("sampling", "waves", "common"))
    archive = root/"runs"/"catalog_g5"
    align = json.loads((archive/"gate_g5_frozen_blind_masks.json").read_text())
    rows = [r for r in align["qualifying_psp_solo_alignments"] if r["encounter"] == enc]
    if len(rows) != 1:
        raise ValueError("Expected the single frozen pilot alignment")
    ip, iq = (np.asarray(rows[0][k+"_10m_indices"], int) for k in ("psp", "solo"))

    def side_info(side, ix):
        with np.load(archive/f"pfss_{side}_{enc}.npz", allow_pickle=False) as f:
            return {k: f[k][ix] for k in ("t_unix", "lat_sc_deg", "lon_ss_mean",
                                          "vr_kms", "r_rsun", "in_situ_pol")}

    p, q = side_info("PSP", ip), side_info("SOLO", iq)
    diff = lambda key: q[key][None, :]-p[key][:, None]
    dr = diff("r_rsun")*695700.
    dt = diff("t_unix")
    paired = ((abs(diff("lat_sc_deg")) <= 2.5)
              & (abs((diff("lon_ss_mean")+180) % 360-180) <= 2)
              & (diff("in_situ_pol") == 0))
    assert paired.any(0).all() and paired.any(1).all() and np.all(dr > 0)
    lo = np.minimum(p["vr_kms"][:, None], q["vr_kms"][None, :])
    hi = np.maximum(p["vr_kms"][:, None], q["vr_kms"][None, :])
    assert np.all(np.isfinite(lo+hi)) and np.all(lo > 0)
    ordered = paired & (dt+600 > 0)
    pas = pas_times(root, enc)

    def compatible(fraction):
        slow, fast = lo*(1-fraction), hi*(1+fraction)
        # Allow either endpoint to move up to five minutes from its centre.
        possible = (ordered & (dr <= (dt+600)*fast) & (dr >= (dt-600)*slow))
        hit = np.zeros(len(sc["time"]), bool)
        matches = []
        for i in np.flatnonzero(possible.any(1)):
            loc = np.flatnonzero((sc["vidx"] == ip[i]) & wv["selected"])
            if not loc.size:
                continue
            t = sc["time"][loc]
            assert np.all(abs(t-p["t_unix"][i]) <= 300)
            for j in np.flatnonzero(possible[i]):
                t0 = np.maximum(t+dr[i, j]/fast[i, j], q["t_unix"][j]-300)
                t1 = np.minimum(t+dr[i, j]/slow[i, j], q["t_unix"][j]+300)
                found = np.searchsorted(pas, t1, side="right") > np.searchsorted(pas, t0)
                hit[loc[found]] = True
                if found.any():
                    matches.append((int(iq[j]), loc[found]))
        return possible, hit, matches

    bracket, direct, direct_pairs = compatible(0.)
    expanded, wide, wide_pairs = compatible(.2)
    assert not np.any(direct & ~wide)
    cases = (paired, ordered, bracket, expanded)
    report = dict(pas_sweeps=len(pas), psp_bins=len(ip), solo_bins=len(iq))
    for name, sel in (("selected", wv["selected"]), ("center", cm["center_18_guard"]),
                      ("both", cm["both_18_guard"]), ("alternate", cm["partial_guard"]),
                      ("four", cm["four_18_guard"]), ("combined", cm["combined_screen"])):
        x = np.isin(ip, sc["vidx"][sel])
        result = {}
        for key, mask in zip(("geometric", "ordered", "bracket", "expanded"), cases):
            ok = x & mask.any(1)
            result[key] = [int(ok.sum()), int((sel & np.isin(sc["vidx"], ip[ok])).sum())]
        for key, flag, pairs in (("direct", direct, direct_pairs), ("wide", wide, wide_pairs)):
            hit = sel & flag
            result[key] = [len(np.unique(sc["vidx"][hit])), int(hit.sum()),
                           len({j for j, loc in pairs if sel[loc].any()})]
        if name == "both" and x.any():
            later = x[:, None] & ordered
            result["max_endpoint_kms"] = round(float(hi[x][paired[x]].max()), 2)
            if later.any():
                result["min_required_kms"] = round(float(np.min(dr[later]/(dt[later]+600))), 2)
        report[name] = result
    return report


if __name__ == "__main__":
    root = private_root()
    print(json.dumps({e: alignment(root, e) for e in DAYS}, indent=2, allow_nan=False))
