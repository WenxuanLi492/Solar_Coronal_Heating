"""Single-spacecraft signed MAG compatibility audit. No inference of J_a."""
import argparse
import json
from datetime import datetime, timezone

import cdflib
import numpy as np

from psp_sign_support import DAYS, private_root, unix

MAG = "psp_fld_l2_mag_RTN"
FLAG = "psp_fld_l2_quality_flags"
FCI_PER_NT = 1.602176634e-19 * 1e-9 / (2.0 * np.pi * 1.67262192369e-27)


def q_at(j):
    """Solve j=q^3/(1-q^2) on the outward cold cyclotron branch."""
    lo, hi = np.zeros_like(j, float), np.ones_like(j, float)
    for _ in range(50):
        q = (lo+hi)/2
        below = q**3 < j*(1-q**2)
        lo, hi = np.where(below, q, lo), np.where(below, hi, q)
    return (lo+hi)/2


def cold_frequency(j, mach):
    q = q_at(j)
    return (1-q*q) + (1/q-q)*mach


def ambiguity(mach):
    """Maximum f/fci of an opposite-going cold parallel wave with the same hand."""
    m = np.asarray(mach, float)
    lo, hi = np.zeros_like(m), 1+m
    for _ in range(50):
        r = (lo+hi)/2
        mask = 2*r**3 < m*(1+r*r)
        lo, hi = np.where(mask, r, lo), np.where(mask, hi, r)
    return (r*r-1)**2/(1+r*r)


def handedness(b, unit, upper=18.):
    """Twelve consecutive 5 s Hann spectra in a right-handed +B frame."""
    e1 = np.cross(unit, np.eye(3)[np.argmin(abs(unit))])
    e1 /= np.linalg.norm(e1)
    basis = np.column_stack([e1, np.cross(unit, e1), unit])
    d = (b @ basis).reshape(12, -1, 3)
    d -= d.mean(axis=1, keepdims=True)
    f = np.arange(d.shape[1]//2+1)/5
    ft = np.fft.rfft(d*np.hanning(d.shape[1])[None, :, None], axis=1)
    u, v, w = ft.transpose(2, 0, 1)
    perp = np.mean(abs(u)**2+abs(v)**2, axis=0)
    par = np.mean(abs(w)**2, axis=0)
    stokes = -2*np.imag(np.mean(u*np.conj(v), axis=0))
    floor = np.median(perp[(f >= .72*f[-1]) & (f <= .95*f[-1])])
    power, axial, signed = [np.convolve(x, np.ones(3)/3, "valid")
                            for x in (perp, par, stokes)]
    good = ((power > 5*floor) & (power > 4*axial) & (power > 0)
            & (f[:-2] >= .4) & (f[2:] <= min(upper, .7*f[-1])))
    sigma = np.divide(signed, power, out=np.zeros_like(power), where=power > 0)
    return f[1:-1], sigma, good


def minute_spectrum(t, field, t0, upper=18.):
    if len(t) < 3600:
        return None
    delta = np.diff(t)
    dt = np.median(delta)
    if (dt <= 0 or dt > 1/60 or t[0]-t0 > 2*dt or t0+60-t[-1] > 2*dt
            or np.min(delta) <= 0 or np.max(delta) > 1.8*dt
            or not np.all(np.isfinite(field)) or np.max(abs(field)) > 1e5):
        return None
    n = int(round(5/dt))*12
    grid = t0 + (np.arange(n)+.5)*60/n
    b = np.column_stack([np.interp(grid, t, a) for a in field.T])
    b0 = b.mean(0)
    norm = np.linalg.norm(b0)
    if norm < 1:
        return None
    unit = b0/norm
    return unit, norm, handedness(b, unit, upper)


def score(sc, selection, spec, out, flag):
    unit, norm, (freq, sigma, valid) = spec
    r = sc["ratio"][selection]
    signs = sc["pol"][selection]
    bulk = sc["rel"][selection]
    speed = np.linalg.norm(bulk, axis=1)
    parallel = signs*(bulk @ unit)
    ma = parallel/sc["va"][selection]
    ok = (ma > 0) & (speed > 0) & (speed < 2000)
    if not ok.any():
        return
    loc = selection[ok]
    ma, r = ma[ok], r[ok]
    fci = norm*FCI_PER_NT
    low = cold_frequency(1/(r-1), ma)*fci
    high = cold_frequency(1/(np.sqrt(r)*(r-1)), ma)*fci
    cap = ambiguity(ma)*fci
    assert np.all(high > low)
    out["valid"][loc] = True
    out["axis_rtn"][loc] = unit
    out["flow_ratio"][loc] = ma
    out["fc_hz"][loc] = fci
    out["proj_kms"][loc] = parallel[ok]
    out["flags"][loc] = flag
    out["quasi"][loc] = parallel[ok]/speed[ok] > np.cos(np.deg2rad(25))
    out["low_hz"][loc], out["high_hz"][loc] = low, high
    out["cap_hz"][loc] = cap
    # All three frequency centres in the moving average must lie in the band.
    near = ((freq[None, :]-.2 >= low[:, None]) & (freq[None, :]+.2 <= high[:, None])
            & valid[None, :])
    unique = near & (freq[None, :]-.2 > cap[:, None])
    out["available"][loc] = near.any(1)
    out["unambiguous_grid"][loc] = unique.any(1)
    for key, sign, where in (("lh", 1, near), ("rh", -1, near),
                             ("lh_unique", 1, unique), ("rh_unique", -1, unique)):
        vals = np.where(where, sigma*sign, -np.inf)
        out[key][loc] = np.max(vals, axis=1)
    out["peak_hz"][loc] = np.where(unique.any(1), freq[np.argmax(
        np.where(unique, sigma, -np.inf), axis=1)], np.nan)


def evaluate(sc, files, upper=18):
    # Compare scans with the same UTC-minute spectrum, never as independent trials.
    sel = sc["eligible"] & sc["open_ch_blind"] & sc["in_mag_win"]
    utc = (sc["time"]//60).astype(np.int64)*60
    out = dict(selected=sel, minute=utc, flags=np.full(len(sel), -1, int),
               axis_rtn=np.full((len(sel), 3), np.nan))
    for name in ("seen", "clean", "valid", "quasi", "available", "unambiguous_grid"):
        out[name] = np.zeros(len(sel), bool)
    for name in ("low_hz", "high_hz", "cap_hz", "peak_hz", "flow_ratio", "fc_hz",
                 "proj_kms"):
        out[name] = np.full(len(sel), np.nan)
    for name in ("lh", "rh", "lh_unique", "rh_unique"):
        out[name] = np.full(len(sel), -np.inf)
    minutes = []
    hz = np.arange(1, upper*5)/5
    for file in files:
        t_file = int(datetime.strptime(file.name.split("_")[-2], "%Y%m%d%H")
                     .replace(tzinfo=timezone.utc).timestamp())
        interested = np.unique(utc[sel & (utc >= t_file) & (utc < t_file+21600)])
        if not len(interested):
            continue
        cdf = cdflib.CDF(str(file))
        flags = cdf.varget(FLAG)
        flag_t = unix(cdf.varget("epoch_quality_flags"))
        if len(flags) != len(flag_t) or np.any(np.abs(flag_t-np.rint(flag_t/60)*60) > .01):
            raise ValueError("Check quality-minute epochs")
        by_time = dict(zip(np.rint(flag_t).astype(int), flags.astype(int)))
        if len(by_time) != len(flags):
            raise ValueError("Duplicate FIELDS quality minutes")
        t = unix(cdf.varget("epoch_mag_RTN"))
        b = cdf.varget(MAG)
        if len(b) != len(t) or np.any(np.diff(t) <= 0):
            raise ValueError("Check MAG time ordering")
        for start in interested:
            i, j = np.searchsorted(utc, [start, start+60])
            loc = np.flatnonzero(sel[i:j])+i
            if np.any(out["seen"][loc]):
                raise ValueError("Duplicate input for this minute")
            out["seen"][loc] = True
            flag = by_time.get(start, -1)
            out["flags"][loc] = flag
            if flag not in (0, 1024):
                continue
            l, h = np.searchsorted(t, [start, start+60])
            spec = minute_spectrum(t[l:h], b[l:h], start, upper)
            if spec is None:
                continue
            out["clean"][loc] = True
            score(sc, loc, spec, out, flag)
            # Keep just the common frequency range, for a later per-cell audit.
            freq, sigma, valid = spec[-1]
            keep = (freq < upper)
            if not np.array_equal(freq[keep], hz):
                raise ValueError("Unexpected high-rate spectrum grid")
            minutes.append((start, sigma[keep].copy(), valid[keep].copy()))
        print(file.name, "selected minutes", len(interested),
              "usable cumulative", len(minutes), flush=True)
        del t, b
    if minutes:
        mt, pol, ok = zip(*minutes)
        spec = dict(minute=np.asarray(mt), sigma=np.stack(pol), valid=np.stack(ok),
                    freq=hz)
        assert np.all(np.diff(spec["minute"]) > 0)
    else:
        spec = dict(minute=np.array([], int), sigma=np.zeros((0, len(hz))),
                    valid=np.zeros((0, len(hz)), bool), freq=hz)
    return out, spec


def tally(sc, out, select):
    mins = np.unique(out["minute"][select])
    groups = np.split(mins, np.flatnonzero(np.diff(mins) != 60)+1)
    return [int(select.sum()), len(mins), max(map(len, groups)),
            len(np.unique(sc["fitidx"][select]))]


def summarize(sc, out):
    report = {}
    def add(label, sel):
        report[label] = tally(sc, out, sel)
    for name in ("selected", "seen", "clean", "valid", "available", "unambiguous_grid"):
        add(name, out[name])
    for key in ("lh", "rh", "lh_unique", "rh_unique"):
        for threshold in (.5, .7, .85):
            add(key+"_"+str(threshold), out[key] >= threshold)
    strict = out["flags"] == 0
    primary = out["lh_unique"] >= .7
    add("lh_0flag", primary & strict)
    add("lh_quasi", primary & out["quasi"])
    for key in ("center", "four", "narrow", "grid", "sys"):
        cells = sc[key] == 3
        add(key+"_all", out["selected"] & cells)
        add(key+"_lh", cells & primary)
        add(key+"_rh", cells & (out["rh_unique"] >= .7))
        add(key+"_lh_0flag", cells & primary & strict)
        add(key+"_lh_quasi", cells & primary & out["quasi"])
    return report


def mag_files(root, enc):
    path = root/"data"/"catalog"/enc/"PSP_FLD_L2_MAG_RTN"
    files = sorted(f for day in DAYS[enc] for f in path.glob(f"psp_fld_l2_mag_rtn_{day}??_v02.cdf"))
    if not files:
        raise ValueError("Missing matching MAG inputs")
    return files


def main(enc):
    root = private_root()
    with np.load(f"sampling_{enc}.npz", allow_pickle=False) as f:
        sc = dict(f)
    out, spec = evaluate(sc, mag_files(root, enc))
    for name, obj in (("waves", out), ("spectra", spec)):
        with open(f"{name}_{enc}.npz", "xb") as f:
            np.savez_compressed(f, **obj)
    with open(f"waves_{enc}.json", "x") as f:
        json.dump(summarize(sc, out), f, allow_nan=False, indent=2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("enc", choices=DAYS)
    main(parser.parse_args().enc)
