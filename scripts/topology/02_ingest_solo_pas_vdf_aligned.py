#!/usr/bin/env python3
"""
Targeted Ingestion of Co-Aligned Solar Orbiter SWA-PAS 3D VDFs (SOLO_L2_SWA-PAS-VDF) for Gate G7 D5.

Downloads ONLY the 19 daily CDF files (~1.0005 GB decimal) spanning the frozen Gate G5 PSP-SolO
radial alignments across E10, E11, E13, and E15, strictly enforcing owner-only 0600/0700 permissions
and verifying total $CORONAL_ROOT/data/ storage <= 120.00 GB decimal.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
import re
import sys
import time
import urllib.request
from pathlib import Path

os.umask(0o077)

_coronal_root = os.environ.get("CORONAL_ROOT")
if not _coronal_root:
    raise RuntimeError("CORONAL_ROOT is not set. Source activate_env.sh on HPC before running.")
CORONAL_ROOT = Path(_coronal_root)
DATA_ROOT = CORONAL_ROOT / "data"
CATALOG_DATA_ROOT = DATA_ROOT / "catalog"
RUNS_G7_ROOT = CORONAL_ROOT / "runs" / "topology_g7"

TARGET_ENC_DATES = [
    ("E10", "2021", ["20211121", "20211122", "20211123"]),
    ("E11", "2022", ["20220223", "20220224", "20220225", "20220226", "20220227", "20220228", "20220301"]),
    ("E13", "2022", ["20220904", "20220905", "20220906", "20220907", "20220908", "20220909", "20220910"]),
    ("E15", "2023", ["20230318", "20230319"]),
]
HARD_CAP_BYTES = 120_000_000_000


def _download_one(enc: str, furl: str, dest: Path) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    os.chmod(dest.parent, 0o700)
    if dest.exists() and dest.stat().st_size > 100_000:
        os.chmod(dest, 0o600)
        return {"encounter": enc, "file": dest.name, "bytes": dest.stat().st_size, "status": "cached"}
    tmp = dest.with_suffix(".part")
    for attempt in range(3):
        try:
            urllib.request.urlretrieve(furl, str(tmp))
            os.chmod(tmp, 0o600)
            tmp.replace(dest)
            os.chmod(dest, 0o600)
            return {"encounter": enc, "file": dest.name, "bytes": dest.stat().st_size, "status": "downloaded"}
        except Exception as exc:
            if attempt == 2:
                raise RuntimeError(f"Failed {furl}: {exc}") from exc
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Unreachable {furl}")


def main() -> int:
    t0 = time.time()
    RUNS_G7_ROOT.mkdir(parents=True, exist_ok=True)
    os.chmod(RUNS_G7_ROOT, 0o700)

    jobs = []
    for enc, yr, dlist in TARGET_ENC_DATES:
        base_url = f"https://cdaweb.gsfc.nasa.gov/pub/data/solar-orbiter/swa/science/l2/pas-vdf/{yr}/"
        html = urllib.request.urlopen(base_url, timeout=20).read().decode("utf-8", errors="ignore")
        out_dir = CATALOG_DATA_ROOT / enc / "SOLO_L2_SWA-PAS-VDF"
        for d in dlist:
            m = re.findall(rf'href="(solo_l2_swa-pas-vdf_{d}[^"]*\.cdf)"', html, flags=re.IGNORECASE)
            if not m:
                raise RuntimeError(f"Missing expected SWA-PAS-VDF file for {enc} {d}")
            fn = sorted(m)[-1]
            jobs.append((enc, base_url + fn, out_dir / fn))

    records = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(_download_one, enc, furl, dest) for enc, furl, dest in jobs]
        for fut in as_completed(futs):
            rec = fut.result()
            records.append(rec)
            print(f"  [{rec['encounter']}] {rec['file']}: {rec['bytes'] / 1e6:.2f} MB ({rec['status']})", flush=True)

    records.sort(key=lambda r: (r["encounter"], r["file"]))
    pas_bytes = sum(r["bytes"] for r in records)
    total_data_bytes = sum(p.stat().st_size for p in DATA_ROOT.rglob("*") if p.is_file() and not p.is_symlink())
    within_cap = bool(total_data_bytes <= HARD_CAP_BYTES)

    manifest = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "walltime_seconds": round(time.time() - t0, 2),
        "pas_vdf_files_expected": len(jobs),
        "pas_vdf_files_ingested": len(records),
        "pas_vdf_completeness_ratio": round(len(records) / max(len(jobs), 1), 4),
        "pas_vdf_added_bytes": pas_bytes,
        "pas_vdf_added_gb_decimal": round(pas_bytes / 1e9, 4),
        "total_data_dir_bytes": total_data_bytes,
        "total_data_dir_gb_decimal": round(total_data_bytes / 1e9, 4),
        "hard_cap_gb_decimal": 120.0,
        "storage_gate_pass": within_cap,
        "files": records,
    }
    out_json = RUNS_G7_ROOT / "gate_g7_pas_vdf_ingest_manifest.json"
    out_json.write_text(json.dumps(manifest, indent=2))
    os.chmod(out_json, 0o600)

    print(f"=== SWA-PAS-VDF INGEST COMPLETE: +{manifest['pas_vdf_added_gb_decimal']} GB -> Total {manifest['total_data_dir_gb_decimal']} / 120.0 GB (PASS={within_cap}) ===")
    if not within_cap:
        raise RuntimeError(f"Storage cap exceeded: {total_data_bytes} > {HARD_CAP_BYTES}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
