"""Pilot-only SPAN-I sampling audit for the first flux-sign diagnostic.

Read the existing SCC archive. Do not estimate a kinetic residual or label a
heating mechanism. Use a fresh private directory under CORONAL_ROOT/runs as
the working directory. All per-scan products stay there.
"""
import argparse
import json
import os
from pathlib import Path

import cdflib
import numpy as np

L2 = "PSP_SWP_SPI_SF00_L2_8DX32EX8A"
L3 = "PSP_SWP_SPI_SF00_L3_MOM"
SPEED = np.sqrt(2 * 1.602176634e-19 / 1.67262192369e-27) / 1000
V04_BAD = sum(1 << i for i in [0, 3, 8, 10, 11])
DAYS = {"E10": ["20211120", "20211121"], "E11": ["20220225", "20220226"]}


def private_root():
    os.umask(0o077)
    root = Path(os.environ["CORONAL_ROOT"]).resolve(strict=True)
    out = Path.cwd().resolve()
    if not out.is_relative_to(root / "runs") or out == root / "runs":
        raise ValueError("Use a dedicated run directory on SCC")
    for path in (root, out):
        st = path.stat()
        if st.st_uid != os.getuid() or st.st_mode & 0o077:
            raise ValueError("Expected an owner-only directory")
    return root


def unix(epoch):
    if epoch.dtype != np.int64:
        raise ValueError("TT2000 expected")
    # No leap second in either pilot.
    start = np.asarray(cdflib.cdfepoch.unixtime(epoch[:1])).item()
    return start + (epoch - epoch[0]) * 1e-9


def closest(grid, t):
    if np.any(np.diff(grid) <= 0):
        raise ValueError("Time grid must increase strictly")
    i = np.clip(np.searchsorted(grid, t), 0, len(grid)-1)
    prev = np.maximum(i-1, 0)
    return np.where(abs(grid[prev]-t) <= abs(grid[i]-t), prev, i)


def read(path, keys):
    with np.load(path, allow_pickle=False) as a:
        return {k: a[k] for k in keys.split()}


def fixed_blocks(t, fit_t):
    """A G7 time is a mean over 4–16 scans in one file-local 16-row block."""
    start = np.arange(0, len(t), 16)
    end = np.minimum(start+15, len(t)-1)
    first = np.searchsorted(fit_t, t[start] - 0.001)
    limit = np.searchsorted(fit_t, t[end] + 0.001, side="right")
    if np.any(limit-first > 1):
        raise ValueError("Ambiguous D5 mapping")
    return np.repeat(np.where(limit == first+1, first, -1), 16)[:len(t)]


def band(ratio, va, fraction=0.):
    """Positive j speed in km/s, equal to minus the outward parallel speed."""
    ratio = np.asarray(ratio, float)
    rlo, rhi = ratio*(1-fraction), ratio*(1+fraction)
    with np.errstate(divide="ignore", invalid="ignore"):
        lo = va / (np.sqrt(rlo)*(rlo-1))
        hi = va / (rhi-1)
    good = (rlo > 1) & (hi > lo) & np.isfinite(hi) & (lo > 0)
    return np.where(good, lo, np.nan), np.where(good, hi, np.nan)


def motion(en, ph, th):
    v = np.sqrt(en)*SPEED
    a, b = np.deg2rad(ph), np.deg2rad(th)
    return (v*np.cos(a)*np.cos(b), v*np.sin(a)*np.cos(b), v*np.sin(b))


def projected(en, ph, th, bhat):
    return sum(x*bhat[:, i] for i, x in enumerate(motion(en, ph, th)))


def edges(a, axis, row, col, log=False):
    # Neighbour midpoints in log E and in linear instrument angles.
    a = a.reshape(-1, 8, 32, 8)
    idx = [row, *np.unravel_index(col, a.shape[1:])]
    k = idx[axis]
    n = a.shape[axis]
    center = a[tuple(idx)]
    result = []
    for sign in [-1, 1]:
        j = k + sign
        outside = (j < 0) | (j >= n)
        idx[axis] = np.where(outside, k-sign, j)
        neighbour = a[tuple(idx)]
        weight = np.where(outside, -0.5, 0.5)
        if log:
            result.append(center * (neighbour/center)**weight)
        else:
            result.append(center + weight*(neighbour-center))
    return result


def fits_box(en, ph, th, b, origin, lo, hi):
    inside = np.ones(len(lo), bool)
    for e in en:
        for p in ph:
            for h in th:
                j = origin - projected(e, p, h, b)
                inside &= (j > lo) & (j < hi)
    return inside


def fit_membership(energy, d):
    """Replay the archived G7 co-add on full blocks within the current chunk."""
    mag = d["bnorm"]
    valid = np.isfinite(mag) & (mag >= 1)
    for i in range(0, len(mag), 16):
        sl = slice(i, i+16)
        candidates = np.flatnonzero(valid[sl])
        if not candidates.size:
            continue
        ref = i+candidates[0]
        dot = np.abs(d["bfield"][sl] @ d["bfield"][ref])
        same_field = dot >= mag[sl]*mag[ref]*np.cos(np.deg2rad(18))
        same_table = np.nanmax(abs(energy[sl]-energy[ref]), axis=1) <= 2
        members = valid[sl] & same_field & same_table & d["aperture"][sl]
        if members.sum() >= 4:
            d["member"][sl] = members
            d["fit_time"][sl] = np.mean(d["time"][sl][members])


def aperture(moms, n):
    phi = np.asarray(moms.varget("PHI_VALS"), float).reshape(-1, 8)
    phi = np.broadcast_to(phi, (n, 8))
    med = np.nanmedian(phi, axis=0)
    idx = int(np.nanargmax(abs(med-90.)))
    width = np.nanmedian(abs(np.diff(med)))
    if abs(med[idx]-174.375) > .1 or abs(width-11.25) > .1:
        raise ValueError("Check shield anode and revised aperture")
    flux = np.asarray(moms.varget("EFLUX_VS_PHI"), float).reshape(n, 8)
    flux = np.where(np.isfinite(flux) & (flux > 0), flux, 0.)
    total = flux.sum(1)
    peak = phi[np.arange(n), np.argmax(flux, axis=1)]
    dens = np.asarray(moms.varget("DENS"), float)
    return ((total > 0) & (abs(med[idx]+width/2-peak) >= 15)
            & (flux[:, idx] < .20*total) & np.isfinite(dens) & (dens > 1.))


def geometry(cdf, start, stop, d):
    def array(name):
        x = np.asarray(cdf.varget(name, startrec=start, endrec=stop-1), float)
        return x.reshape(stop-start, 2048)

    en, ph, th, data, ef = map(array, ["ENERGY", "PHI", "THETA", "DATA", "EFLUX"])
    if start % 16:
        raise ValueError("Misaligned co-add blocks")
    fit_membership(en, d)
    d["eligible"][:] &= d["member"]
    # Verify array layout on every chunk. Do not infer direction from a nominal index.
    for a, dim in ((ph, 0), (en, 1), (th, 2)):
        q = a[0].reshape(8, 32, 8)
        step = np.array([np.nanmedian(abs(np.diff(q, axis=k))) for k in range(3)])
        if np.argmax(step) != dim or not (step[dim] > 0):
            raise ValueError("Unexpected phi/energy/theta layout")
    vec = d["vel"]
    b = d["bhat"]
    ctr = np.sum(vec*b, axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        v = motion(en, ph, th)
        vel_dot = sum(x*vec[:, i, None] for i, x in enumerate(v))
        j = ctr[:, None]-sum(x*b[:, i, None] for i, x in enumerate(v))
        speed2 = en*SPEED**2 + np.sum(vec*vec, axis=1)[:, None] - 2*vel_dot
        w = np.sqrt(np.maximum(speed2-j*j, 0.))
        dot = vel_dot / (np.sqrt(en)*SPEED*np.linalg.norm(vec, axis=1)[:, None])
    valid = (en > 0) & np.isfinite(en+ph+th) & (abs(th) <= 90) & (abs(ph) <= 180)
    measured = valid & np.isfinite(data) & (data >= 0)
    positive = measured & (data > 0) & np.isfinite(ef) & (ef > 0)
    peak = np.argmax(np.where(positive, ef, -np.inf), axis=1)
    d["cos_peak"][:] = np.where(positive.any(1), dot[np.arange(len(peak)), peak], np.nan)
    d["invalid_bins"][:] = (~measured).sum(1)
    d["zero_bins"][:] = (measured & (data == 0)).sum(1)
    d["count_sum_ok"][:] = np.isclose(np.sum(data, axis=1), d["cnt"], rtol=1e-5)
    # Exclude the anode nearest the shield on the high-phi side.
    active = positive & (ph < 168.75)
    lo, hi = band(d["ratio"], d["va"])
    slo, shi = band(d["ratio"], d["va"], .10)
    centered = (j > lo[:, None]) & (j < hi[:, None])
    d["geo"][:] = (centered & valid).any(1)
    d["counts"][:] = (centered & positive).any(1)
    row, col = np.where(active & centered & d["eligible"][:, None])
    if not row.size:
        return
    narrow = (j[row, col] > slo[row]) & (j[row, col] < shi[row])
    # Sampling-cell and systematic offsets are separate sensitivity cases.
    mid = fits_box(edges(en, 2, row, col, True), edges(ph, 1, row, col),
                   edges(th, 3, row, col), b[row], ctr[row], lo[row], hi[row])
    e, p, h = en[row, col], ph[row, col], th[row, col]
    sys = fits_box([e*.97, e*1.03], [p-10, p+10], [h-6, h+6],
                   b[row], ctr[row], lo[row], hi[row])
    wnorm = w[row, col] / d["vperp"][row]
    for name, keep in (("center", np.ones_like(mid)), ("narrow", narrow),
                       ("grid", mid), ("sys", sys), ("four", data[row, col] >= 4)):
        support = np.zeros((len(d["va"]), 3), bool)
        for k in range(3):
            support[row[keep & (wnorm >= k) & (wnorm < k+1)], k] = True
        d[name][:] = support.sum(1)


def audit_day(base, day, mask, pfss, fit):
    file2 = base/L2/f"psp_swp_spi_sf00_l2_8dx32ex8a_{day}_v04.cdf"
    file3 = base/L3/f"psp_swp_spi_sf00_l3_mom_{day}_v04.cdf"
    raw, moms = cdflib.CDF(str(file2)), cdflib.CDF(str(file3))
    epoch = raw.varget("Epoch")
    if not np.array_equal(epoch, moms.varget("Epoch")) or np.any(np.diff(epoch) <= 0):
        raise ValueError("L2/L3 midpoint mismatch or repeats")
    t = unix(epoch)
    idx = fixed_blocks(t, fit["t_unix"])
    good = (idx >= 0) & fit["valid"][idx].astype(bool)
    fitcol = lambda name: np.where(good, fit[name][idx], np.nan)
    ratio, va = fitcol("aniso_core"), fitcol("va_kms")
    vperp = fitcol("v_th_c_kms") * np.sqrt(3*ratio/(2*ratio+1))
    lo, hi = band(ratio, va)
    j = closest(mask["t_unix"], t)
    matched = abs(t-mask["t_unix"][j]) <= 300
    f = raw.varget("QUALITY_FLAG").astype(int) | moms.varget("QUALITY_FLAG").astype(int)
    quality = ((f & V04_BAD) == 0) & (raw.varget("GAP") == 0) & (moms.varget("GAP") == 0)
    quality &= (raw.varget("NUM_ACCUM") > 0) & (raw.varget("TIME_ACCUM") > 0)
    vel = np.asarray(moms.varget("VEL_INST"), float)
    rel = np.asarray(moms.varget("VEL_RTN_SUN"), float)-moms.varget("SC_VEL_RTN_SUN")
    b = np.asarray(moms.varget("MAGF_INST"), float)
    pol = pfss["in_situ_pol"][j]
    mag, speed = np.linalg.norm(b, axis=1), np.linalg.norm(vel, axis=1)
    bhat = b * pol[:, None]/np.where(mag > 0, mag, np.nan)[:, None]
    aligned = np.sum(bhat*vel, axis=1) > 0
    eligible = (matched & good & quality & aligned & (abs(pol) == 1)
                & (mag > 0) & (mag < 1e4) & (speed > 0) & (speed < 2000)
                & np.isfinite(lo+hi+vperp) & (vperp > 0))
    d = dict(time=t, fitidx=idx, good=good, quality=quality, vel=vel, bhat=bhat,
             eligible=eligible, ratio=ratio, va=va, vperp=vperp, pol=pol,
             bnorm=mag, vidx=j, cnt=raw.varget("CNTS"), rel=rel, aligned=aligned,
             width=hi-lo, period=raw.varget("TIME_TOTAL"), gap=raw.varget("GAP"),
             aperture=aperture(moms, len(t)), member=np.zeros(len(t), bool),
             fit_time=np.full(len(t), np.nan), bfield=b, prior=eligible.copy())
    for key in ("open_ch_blind", "d1_clean_sw", "in_mag_win"):
        d[key] = mask[key][j].astype(bool) & matched
    for key in ("center narrow grid sys four invalid_bins zero_bins").split():
        d[key] = np.zeros(len(t), np.int16)
    for key in ("geo", "counts", "count_sum_ok"):
        d[key] = np.zeros(len(t), bool)
    d["cos_peak"] = np.full(len(t), np.nan)
    for start in range(0, len(t), 1024):
        stop = min(len(t), start+1024)
        geometry(raw, start, stop, {k: v[start:stop] for k, v in d.items()})
    in_block = idx >= 0
    if (not np.array_equal(in_block, np.isfinite(d["fit_time"]))
            or not np.allclose(d["fit_time"][in_block], fit["t_unix"][idx[in_block]],
                               rtol=0., atol=.001)):
        raise ValueError("G7 co-add membership could not be reproduced")
    if eligible.any() and not np.nanmedian(d["cos_peak"][eligible]) >= 0.9:
        raise ValueError("Check instrument velocity orientation")
    print(day, "scans", len(t), "eligible", int(eligible.sum()), flush=True)
    return d


def summarize(d, selection):
    sel = selection & d["eligible"]
    n = lambda b: int(np.count_nonzero(sel & b))
    def qp(k):
        x = d[k][sel]
        return np.round(np.nanpercentile(x, [10, 50, 90]), 4).tolist() if x.size else []
    metrics = dict(raw=int(selection.sum()), eligible=int(sel.sum()),
                   before_membership=int(np.sum(selection & d["prior"])),
                   fit_blocks=len(np.unique(d["fitidx"][sel])),
                   ten_min_bins=len(np.unique(d["vidx"][sel])),
                   geo=n(d["geo"]), counts=n(d["counts"]),
                   cos_peak=qp("cos_peak"), width_kms=qp("width"), ratio=qp("ratio"))
    for key in ("center", "four", "narrow", "grid", "sys"):
        metrics[key] = [n(d[key] >= k) for k in (1, 2, 3)]
    return metrics


def save(d, enc, extra):
    with open(f"sampling_{enc}.npz", "xb") as savefile:
        np.savez_compressed(savefile, **d)
    mask = d["open_ch_blind"]
    result = dict(extra, all=summarize(d, np.ones(len(mask), bool)),
                  ch=summarize(d, mask), ch_mag=summarize(d, mask & d["in_mag_win"]))
    with open(f"sampling_{enc}.json", "x") as out:
        json.dump(result, out, allow_nan=False, indent=2)


def main(enc):
    root = private_root()
    archive = root/"runs"/"catalog_g5"
    mask = read(archive/f"frozen_mask_{enc}.npz", "t_unix open_ch_blind d1_clean_sw in_mag_win")
    pfss = read(archive/f"pfss_PSP_{enc}.npz", "t_unix in_situ_pol")
    fit = read(root/"runs"/"topology_g7"/f"d5_phase_space_tda_{enc}.npz",
               "t_unix valid va_kms aniso_core v_th_c_kms")
    if not np.array_equal(mask["t_unix"], pfss["t_unix"]) or np.any(np.diff(fit["t_unix"]) <= 0):
        raise ValueError("Check time ordering")
    runs = [audit_day(root/"data"/"catalog"/enc, day, mask, pfss, fit) for day in DAYS[enc]]
    d = {k: np.concatenate([r[k] for r in runs]) for k in runs[0]}
    if np.any(np.diff(d["time"]) <= 0):
        raise ValueError("Overlapping day files")
    if len(np.unique(d["fitidx"][d["good"]])) != np.count_nonzero(fit["valid"]):
        raise ValueError("Valid G7 blocks missing from file-local audit")
    valid = lambda b: int(np.count_nonzero(b))
    extra = dict(gaps=valid(d["gap"]), fast=valid(d["period"] < 2), quality=valid(d["quality"]),
                 in_fit=valid(d["good"]), finite_bin_errors=valid(d["invalid_bins"] > 0),
                 zeros=int(d["zero_bins"].astype(np.int64).sum()),
                 count_sum_ok=valid(d["count_sum_ok"]), nonaligned=valid(~d["aligned"]))
    save(d, enc, extra)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("enc", choices=DAYS)
    main(parser.parse_args().enc)
