"""Stress the nominal MAG and particle match against frequency and wheel choices."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import cdflib
import numpy as np

import psp_sign_joint as joint
import psp_sign_support as particles
import psp_sign_waves as waves

F2 = "PSP_FLD_L2_F2_100bps_SC_"
BASE = "https://spdf.gsfc.nasa.gov/pub/data/psp/fields/l2/f2_100bps"
F2_SHA256 = {
    "20211120": "075ff89b6a0dc2582214afd94bed0e353d39de956442ff1bc335eb03b44f64df",
    "20211121": "36a7f2c08dd7bc0646329fe26d0cb0b54418f408cff23c62a13581177c26c5d5",
    "20220225": "e93f5e571c885bb5a731c9f26510f69b478602a5fde11b535b9137f9411491be",
    "20220226": "96da0f740ff6fa43d0657cd1f9ccbeeeeabbb36e5f181c3fe5b6f1990fd513b7",
}


def f2_file(day, fetch=False):
    folder = Path("ancillary")
    folder.mkdir(mode=0o700, exist_ok=True)
    if folder.is_symlink() or folder.stat().st_mode & 0o077 or folder.owner() != Path.cwd().owner():
        raise ValueError("Use the private run's ancillary directory")
    name = f"psp_fld_l2_f2_100bps_{day}_v02.cdf"
    path = folder/name
    if path.is_symlink():
        raise ValueError("Unexpected link")
    if fetch and not path.exists():
        with urlopen(f"{BASE}/{day[:4]}/{name}", timeout=30) as request:
            payload = request.read(4_000_000)
        if hashlib.sha256(payload).hexdigest() != F2_SHA256[day]:
            raise ValueError("Check the F2 data release")
        with path.open("xb") as output:
            output.write(payload)
    if path.stat().st_mode & 0o077 or hashlib.sha256(path.read_bytes()).hexdigest() != F2_SHA256[day]:
        raise ValueError("Check the F2 input and its permissions")
    return path


def telemetry(enc):
    records = []
    for day in particles.DAYS[enc]:
        cdf = cdflib.CDF(f2_file(day))
        t = particles.unix(cdf.varget("epoch"))
        status = cdf.varget(F2+"Reaction_Wheel_Speeds_Valid_Flag")
        valid = (status == 1) & (cdf.varget(F2+"Thrusting_Flag") == 0)
        speeds = np.column_stack([cdf.varget(F2+f"Reaction_Wheel_Speed_RW{k}")
                                  for k in range(1, 5)]).astype(float)
        valid &= np.all(np.isfinite(speeds) & (abs(speeds) <= 1e4), axis=1)
        records.append((t, valid, speeds))
    return tuple(np.concatenate(x) for x in zip(*records))


def wheel_distance(minutes, freq, t, valid, speeds):
    """Hz to each reported range, retaining only stable, bracketed minutes."""
    if np.any(np.diff(t) <= 0):
        raise ValueError("Non-monotone F2 packet times")
    dist = np.full((len(minutes), len(freq), 3), -np.inf)
    for k, m in enumerate(minutes):
        i = np.searchsorted(t, m, side="right")-1
        j = np.searchsorted(t, m+60)+1
        if i < 0 or j > len(t) or not valid[i:j].all() or np.max(np.diff(t[i:j])) > 8:
            continue
        w = speeds[i:j]
        if np.ptp(w, axis=0).max() > .5:
            continue
        lo, hi = np.min(abs(w), axis=0), np.max(abs(w), axis=0)
        lo[(w.min(0) <= 0) & (w.max(0) >= 0)] = 0.
        for h in (1, 2, 3):
            dist[k, :, h-1] = np.maximum(lo*h-freq[:, None], freq[:, None]-hi*h).min(1)
    return dist


def common_axis(sc, wv, enc, root):
    """Rotate the physical MAG mean to instrument coordinates before folding."""
    from scipy.spatial.transform import Rotation

    offset = 0
    aligned = sc["bhat"].copy()
    for day in particles.DAYS[enc]:
        path = root/"data"/"catalog"/enc/particles.L3/f"psp_swp_spi_sf00_l3_mom_{day}_v04.cdf"
        cdf = cdflib.CDF(path)
        t = particles.unix(cdf.varget("Epoch"))
        np.testing.assert_array_equal(t, sc["time"][offset:offset+len(t)])
        take = np.flatnonzero(wv["valid"][offset:offset+len(t)])
        rows = take+offset
        offset += len(t)
        if not len(take):
            continue
        r = np.asarray(cdf.varget("ROTMAT_SC_INST"), float)
        np.testing.assert_allclose(r.T @ r, np.eye(3), rtol=0., atol=1e-6)
        assert np.linalg.det(r) > 0
        q = np.asarray(cdf.varget("QUAT_SC_TO_RTN")[take], float)
        rot = Rotation.from_quat(q[:, [1, 2, 3, 0]])
        vel = np.asarray(cdf.varget("VEL_SC")[take], float)
        mag = np.asarray(cdf.varget("MAGF_SC")[take], float)
        # Check both rotation directions against simultaneous recorded vectors.
        for v, target in ((vel @ r, sc["vel"][rows]), (mag @ r, sc["bfield"][rows]),
                          (rot.apply(vel), sc["rel"][rows])):
            np.testing.assert_allclose(v, target, atol=.001, rtol=0.)
        inst = rot.apply(wv["axis_rtn"][rows], inverse=True) @ r
        inst /= np.linalg.norm(inst, axis=1)[:, None]
        aligned[rows] = inst*sc["pol"][rows, None]
        pred = (sc["vel"][rows]*aligned[rows]).sum(1)
        np.testing.assert_allclose(pred, wv["proj_kms"][rows], atol=.001, rtol=0.)
    assert offset == len(aligned)
    return aligned


def stress(enc, root, common=False):
    sc, old_spec, old = (joint.load(k, enc) for k in ("sampling", "spectra", "joint"))
    wv, spec = waves.evaluate(sc, waves.mag_files(root, enc), upper=30)
    freq = spec["freq"]
    prior = freq < 18
    np.testing.assert_array_equal(spec["minute"], old_spec["minute"])
    np.testing.assert_array_equal(spec["valid"][:, prior], old_spec["valid"])
    # FFT roundoff can differ across CPU architectures. All discrete gates
    # must still reproduce the 18 Hz run exactly.
    same = spec["sigma"][:, prior]
    np.testing.assert_allclose(same, old_spec["sigma"], rtol=0., atol=1e-12)
    for threshold in (.5, .7, .85):
        for hand in (-1, 1):
            np.testing.assert_array_equal(hand*same >= threshold,
                                          hand*old_spec["sigma"] >= threshold)
    keys = ("center", "opposite", "four", "grid", "sys", "both", "quarter", "half",
            "nearest", "faster", "slower", "narrow", "strong")
    hits = {name: np.zeros((len(sc["time"]), len(freq)), bool) for name in keys}
    coverage = {k: np.zeros(len(sc["time"]), np.uint8)
                for k in ("center", "four", "narrow", "grid", "sys", "both", "quarter", "half")}
    original_axis = sc["bhat"]
    if common:
        sc["bhat"] = common_axis(sc, wv, enc, root)
    joint.evaluate(sc, wv, spec, root, enc, hits, coverage)
    if not common:
        for key, arr in hits.items():
            np.testing.assert_array_equal(arr[:, prior].any(1), old[key])
        for key in ("center", "four", "narrow", "grid", "sys"):
            np.testing.assert_array_equal(coverage[key][wv["valid"]], sc[key][wv["valid"]])
    rows = np.flatnonzero(wv["valid"])
    idx = np.searchsorted(spec["minute"], wv["minute"][rows])
    dist = wheel_distance(spec["minute"], freq, *telemetry(enc))
    usable = np.isfinite(dist[idx, 0, 0])
    fundamental = dist[idx, :, 0] > .5
    harmonics = dist[idx].min(2)
    guarded = harmonics > .5
    zero = wv["flags"][rows] == 0
    with np.load(root/"runs"/"catalog_g5"/f"backbone_PSP_{enc}.npz", allow_pickle=False) as b:
        n = particles.closest(b["t_unix"], sc["time"][rows])
        partial = b["tperp_l3_ev"][n]/b["tpara_l3_ev"][n]
        qtn = np.isfinite(b["np_qtn"][n])
    valid = np.isfinite(partial) & (partial > 1)
    other = joint.wave_mask(freq, valid[:, None], np.where(valid, partial, 2.),
                            wv["flow_ratio"][rows], wv["fc_hz"][rows])
    hits["same_bin_shift"] = hits["center"] & hits["faster"] & hits["slower"]
    summary, flags = {}, {}
    def add(name, include):
        sel = np.zeros(len(sc["time"]), bool)
        sel[rows] = include
        summary[name] = waves.tally(sc, wv, sel)
        flags[name] = sel
    add("stable_telemetry", usable)
    for key, rings in coverage.items():
        add(key+"_coverage", rings[rows] == 3)
    for key, arr in hits.items():
        x = arr[rows]
        add(key+"_18", (x & prior).any(1))
        add(key+"_30", x.any(1))
        add(key+"_18_guard", (x & prior & guarded).any(1))
        add(key+"_30_guard", (x & guarded).any(1))
    x = hits["center"][rows] & prior
    keep = (x & guarded).any(1)
    add("both_axes", x.any(1) & old["center"][rows])
    dot = (original_axis[rows]*sc["bhat"][rows]).sum(1)
    add("direction_10deg", keep & (dot >= np.cos(np.deg2rad(10.))))
    add("stable_only", x.any(1) & usable)
    add("fundamental", (x & fundamental).any(1))
    add("margin_1hz", (x & (harmonics > 1.)).any(1))
    add("no_flags", keep & zero)
    add("density", keep & qtn)
    add("angle", keep & wv["quasi"][rows])
    add("partial", (x & other).any(1))
    add("partial_guard", (x & other & guarded).any(1))
    add("partial_guard_30", (hits["center"][rows] & other & guarded).any(1))
    add("combined_screen", (hits["four"][rows] & hits["narrow"][rows] & prior
                          & guarded).any(1) & zero & qtn & wv["quasi"][rows])
    prefix = "common" if common else "sensitivity"
    with open(f"{prefix}_{enc}.json", "x") as f:
        json.dump(summary, f, indent=2, allow_nan=False)
    with open(f"{prefix}_{enc}.npz", "xb") as f:
        np.savez_compressed(f, **flags)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("enc", choices=[*particles.DAYS, "fetch"])
    parser.add_argument("--common-axis", action="store_true")
    args = parser.parse_args()
    enc = args.enc
    root = particles.private_root()
    if enc == "fetch":
        for day in F2_SHA256:
            print(f2_file(day, fetch=True))
    else:
        stress(enc, root, common=args.common_axis)
