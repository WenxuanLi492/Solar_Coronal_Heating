"""Check whether the same MAG triplet and SPAN-I velocity samples coincide.

Exploratory counts only. A positive match does not measure a particle flux.
"""
import argparse
import json

import cdflib
import numpy as np

from psp_sign_support import (DAYS, L2, band, edges, fits_box, motion,
                              private_root, unix)
from psp_sign_waves import cold_frequency, ambiguity, tally


def matched_bins(row, rings, model_hz, allowed, radius=1):
    """Combine three disjoint w ranges, requiring one common frequency window."""
    out = np.zeros(allowed.shape, np.uint8)
    # Bands are (0.2, 0.4, ..., 17.8) Hz. Include adjacent centres only for
    # the three-bin average. Ties use round-to-even on the .2 Hz grid.
    middle = np.rint(model_hz*5).astype(int)-1
    for offset in range(-radius, radius+1):
        k = middle+offset
        valid = (k >= 0) & (k < out.shape[1])
        np.bitwise_or.at(out, (row[valid], k[valid]), (1 << rings[valid]).astype(np.uint8))
    return (out == 7) & allowed


def wave_mask(freq, good, ratio, mach, fci):
    lo, hi = band(ratio, 1.)
    fmin = cold_frequency(hi, mach)*fci
    fmax = cold_frequency(lo, mach)*fci
    cap = ambiguity(mach)*fci
    return ((freq-.2 >= fmin[:, None]) & (freq+.2 <= fmax[:, None])
            & (freq-.2 > cap[:, None]) & (mach[:, None] > 0) & good)


def cells(sc, wv, spec, arrays, idx, out, hits=None, coverage=None):
    """Evaluate a compact matrix of scans with usable MAG."""
    en, ph, th, data, ef = arrays
    bhat, vel = sc["bhat"][idx], sc["vel"][idx]
    va, ratio = sc["va"][idx], sc["ratio"][idx]
    center = (bhat*vel).sum(1)
    row, col = np.where((data > 0) & (ef > 0) & np.isfinite(data+ef+en+ph+th)
                        & (en > 0) & (abs(th) <= 90) & (ph < 168.75) & (ph >= -180))
    v = np.column_stack(motion(en[row, col], ph[row, col], th[row, col]))
    dv = v-vel[row]
    speed = -(dv*bhat[row]).sum(1)
    w = np.sqrt(np.maximum((dv*dv).sum(1)-speed*speed, 0))
    ring = np.floor(w/sc["vperp"][idx[row]]).astype(int)
    i = np.searchsorted(spec["minute"], wv["minute"][idx])
    assert np.all(spec["minute"][i] == wv["minute"][idx])
    freq, good, sigma = spec["freq"], spec["valid"][i], spec["sigma"][i]
    np.testing.assert_allclose(freq, np.arange(1, len(freq)+1)/5)
    fci, flow = wv["fc_hz"][idx], wv["proj_kms"][idx]
    lo, hi = band(ratio, va)
    shift = .03*np.linalg.norm(vel, axis=1)

    def record(label, overlap):
        out[label][idx] = np.any(overlap, axis=1)
        if hits is not None and label in hits:
            hits[label][idx] = overlap

    def count_rings(label, scans, intervals):
        if coverage is not None:
            present = np.zeros((len(idx), 3), bool)
            present[scans, intervals] = True
            coverage[label][idx] = present.sum(1)

    for direction, key in ((0, "center"), (-1, "slower"), (1, "faster")):
        delta = direction*shift
        j = speed+delta[row]
        keep = (ring < 3) & (j > lo[row]) & (j < hi[row])
        a, c, rings = row[keep], col[keep], ring[keep]
        mach = (flow+delta)/va
        mask = wave_mask(freq, good, ratio, mach, fci)
        predicted = cold_frequency(j[keep]/va[a], mach[a])*fci[a]
        lh = mask & (sigma >= .7)
        overlap = matched_bins(a, rings, predicted, mask)
        record(key, overlap & lh)
        if direction:
            continue
        count_rings("center", a, rings)
        np.testing.assert_array_equal(mask.any(1), wv["unambiguous_grid"][idx])
        np.testing.assert_array_equal(lh.any(1), wv["lh_unique"][idx] >= .7)
        record("any_hand", overlap)
        record("opposite", overlap & (sigma <= -.7))
        record("loose", overlap & (sigma >= .5))
        record("strong", overlap & (sigma >= .85))
        record("nearest", matched_bins(a, rings, predicted, lh, radius=0))
        record("no_cap", matched_bins(a, rings, predicted, good & (sigma >= .7)
                                      & (freq-.2 >= wv["low_hz"][idx, None])
                                      & (freq+.2 <= wv["high_hz"][idx, None])))
        # Cells stable under separate sign-band stresses. The spectral match
        # still refers to the nominal centre, not the full shifted response.
        slo, shi = band(ratio, va, .10)
        narrow = (speed[keep] > slo[a]) & (speed[keep] < shi[a])
        e, p, t = en[a, c], ph[a, c], th[a, c]
        b, origin = bhat[a], center[a]
        grid = fits_box(edges(en, 2, a, c, True), edges(ph, 1, a, c),
                        edges(th, 3, a, c), b, origin, lo[a], hi[a])
        def systematic(scale):
            off = np.array([-1., 1.])[:, None]*scale
            return fits_box(e*(1+.03*off), p+10*off, t+6*off, b, origin, lo[a], hi[a])
        sys = systematic(1.)
        for key2, ok in (("four", data[a, c] >= 4), ("narrow", narrow),
                         ("grid", grid), ("sys", sys), ("both", grid & sys),
                         ("half", systematic(.5)), ("quarter", systematic(.25))):
            count_rings(key2, a[ok], rings[ok])
            record(key2, matched_bins(a[ok], rings[ok], predicted[ok], lh))
    out["stable"][idx] = out["center"][idx] & out["faster"][idx] & out["slower"][idx]


def evaluate(sc, wv, spec, root, enc, hits=None, coverage=None):
    n = len(sc["time"])
    out = {name: np.zeros(n, bool) for name in (
        "center", "any_hand", "opposite", "loose", "strong", "nearest", "no_cap",
        "four", "narrow", "grid", "sys", "both", "quarter", "half", "slower", "faster", "stable")}
    offset = 0
    for day in DAYS[enc]:
        f = root/"data"/"catalog"/enc/L2/f"psp_swp_spi_sf00_l2_8dx32ex8a_{day}_v04.cdf"
        cdf = cdflib.CDF(str(f))
        t = unix(cdf.varget("Epoch"))
        np.testing.assert_array_equal(t, sc["time"][offset:offset+len(t)])
        for start in range(0, len(t), 1024):
            end = min(start+1024, len(t))
            loc = np.flatnonzero(wv["valid"][offset+start:offset+end])
            if not loc.size:
                continue
            arrays = [np.asarray(cdf.varget(k, startrec=start, endrec=end-1), float)
                      .reshape(end-start, 2048)[loc]
                      for k in ("ENERGY", "PHI", "THETA", "DATA", "EFLUX")]
            cells(sc, wv, spec, arrays, offset+start+loc, out, hits, coverage)
        offset += len(t)
        print(day, "completed scans", offset, flush=True)
    assert offset == n
    assert not np.any(out["center"] & ~(out["any_hand"] & out["loose"] & out["no_cap"]))
    support = sc if coverage is None else coverage
    for k in ("center", "four", "grid", "sys", "narrow"):
        assert not np.any(out[k] & ((support[k] != 3) | (wv["lh_unique"] < .7)))
    for k in ("four", "grid", "sys", "narrow", "strong", "nearest", "stable", "half", "quarter"):
        assert not np.any(out[k] & ~out["center"])
    assert not np.any(out["both"] & ~(out["grid"] & out["sys"]))
    return out


def summarize(sc, wv, result):
    summary = {key: tally(sc, wv, mask) for key, mask in result.items()}
    for key, mask in (("flag0", wv["flags"] == 0), ("quasi", wv["quasi"]),
                      ("quasi0", wv["quasi"] & (wv["flags"] == 0)),
                      ("aligned_frames", abs((sc["vel"]*sc["bhat"]).sum(1)-wv["proj_kms"]) < 5)):
        for name in ("center", "opposite", "four", "stable"):
            summary[name+"_"+key] = tally(sc, wv, result[name] & mask)
    return summary


def load(name, enc):
    with np.load(f"{name}_{enc}.npz", allow_pickle=False) as f:
        return dict(f)


def main(enc):
    root = private_root()
    sc, wv, spec = (load(key, enc) for key in ("sampling", "waves", "spectra"))
    out = evaluate(sc, wv, spec, root, enc)
    with open(f"joint_{enc}.npz", "xb") as f:
        np.savez_compressed(f, **out)
    with open(f"joint_{enc}.json", "x") as f:
        json.dump(summarize(sc, wv, out), f, allow_nan=False, indent=2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("enc", choices=DAYS)
    main(parser.parse_args().enc)
