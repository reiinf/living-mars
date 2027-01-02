#!/usr/bin/env python3
"""Coverage and provenance only. No pressure values, statistics or predictions are emitted."""
import argparse
import csv
import hashlib
import io
import json
import math
import re
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCES = json.loads((HERE / "SOURCES.json").read_text(encoding="utf-8"))["sources"]
FMI, PDS = SOURCES["fmi"], SOURCES["nasa_pds"]

def checked_bytes(path, url, expected_size, expected_sha, allow_network):
    if path:
        with Path(path).open("rb") as stream:
            payload = stream.read(expected_size + 1)
    elif allow_network:
        with urllib.request.urlopen(url, timeout=30) as reply:
            payload = reply.read(expected_size + 1)
    else:
        raise ValueError("Provide local file or opt into --fetch-missing. No implicit network.")
    if len(payload) != expected_size or hashlib.sha256(payload).hexdigest() != expected_sha:
        raise ValueError("Source size or SHA-256 mismatch; stop without evaluating changed bytes")
    return payload

def csv_rows(data):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""))
    return reader.fieldnames, list(reader)

def number_or_gap(text):
    if text is None or text.strip().lower() in {"", "na", "nan", "null"}:
        return None
    x = float(text)
    if not math.isfinite(x):
        raise ValueError("Unexpected infinite source value")
    return x

def fmi_summary(data):
    fields, rows = csv_rows(data)
    expected = ["Ls (MSL)", "Sol-averaged pressure (MSL)", "Sol-averaged MSL pressure at InSight elevation",
                "Ls (InSight)", "Sol-averaged pressure (InSight)", "Ls (MSL MCD)", "Sol-averaged pressure (MSL MCD)",
                "Ls (InSight MCD)", "Sol-averaged pressure (InSight MCD)"]
    if fields != expected:
        raise ValueError("FMI schema changed")
    phases, paired_missing = [], 0
    for row in rows:
        phi, value = number_or_gap(row[expected[3]]), number_or_gap(row[expected[4]])
        if (phi is None) != (value is None):
            raise ValueError("Half-missing Ls/pressure pair in InSight station series")
        if phi is None:
            paired_missing += 1
        else:
            if not (0 <= phi < 360) or (phases and not phi > phases[-1]):
                raise ValueError("Unexpected range or nonmonotone/duplicate MY35 station Ls")
            phases.append(phi)
    if len(phases) < 2:
        raise ValueError("No complete station series")
    covered = {math.floor(phi) for phi in phases}
    counts = [sum(i in covered for i in range(low, low + 10)) for low in range(0, 360, 10)]
    gap, left, right = max((b-a, a, b) for a,b in zip(phases, phases[1:]))
    return {"raw_rows": len(rows), "insight_rows_paired_missing": paired_missing, "insight_valid_pairs": len(phases),
            "first_Ls_deg": phases[0], "last_Ls_deg": phases[-1], "max_internal_gap_deg": gap,
            "max_internal_gap_endpoints_deg": [left, right], "occupied_one_degree_cells": len(covered),
            "counts_occupied_cells_per_10deg_bin_from_zero": counts, "n_bins_with_at_least_8_cells": sum(n >= 8 for n in counts),
            "undersampled_bins_start_deg": [10*j for j,n in enumerate(counts) if n < 8],
            "note": "The article identifies MY35. A sample is an author's sol average, not independently verified coverage of 24 local hours."}

def pds_summary(data):
    fields, rows = csv_rows(data)
    required = {'File Name','sol_number','Start Time','Stop Time','start_solar_longitude','stop_solar_longitude','Mars Year'}
    if not required.issubset(fields):
        raise ValueError("NASA index schema changed")
    nominal = sorted((r for r in rows if re.fullmatch(r'ps_calib_\d{4}', r['File Name'])), key=lambda r:r['Start Time'])
    events = [r for r in rows if re.fullmatch(r'ps_calibevent_\d{4}', r['File Name'])]
    if not nominal or len(nominal)+len(events) != len(rows):
        raise ValueError("Unrecognized product class")
    def record(r):
        return {"sol": int(r['sol_number']), "catalog_year": int(r['Mars Year']),
                "start_Ls_deg":float(r['start_solar_longitude']), "stop_Ls_deg":float(r['stop_solar_longitude']),
                "utc_start":r["Start Time"], "utc_stop":r["Stop Time"]}
    wraps = [record(r) for r in nominal if float(r['start_solar_longitude'])-float(r['stop_solar_longitude'])>180]
    switches = [record(b) for a,b in zip(nominal,nominal[1:]) if a['Mars Year'] != b['Mars Year']]
    return {"catalog_rows":len(rows), "nominal_continuous_products_not_guaranteed_gapfree":len(nominal),
            "event_products_do_not_double_count_overlaps":len(events),
            "within_product_Ls_zero_crossings":wraps, "nominal_catalog_Mars_Year_switches":switches,
            "note":"Do not assign astronomical Mars years from the catalog Mars Year column. A zero crossing can occur within a nominal single-sol file. Endpoints are not actual valid-hour counts."}

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fmi-csv",type=Path)
    parser.add_argument("--pds-index",type=Path)
    parser.add_argument("--fetch-missing",action="store_true",help="Fetch only pinned FMI Fig1L and NASA mapping index if local files are not specified; max 390,252 bytes of original inputs.")
    a=parser.parse_args(argv)
    fmi = checked_bytes(a.fmi_csv, FMI['url'],FMI['bytes'],FMI['sha256'],a.fetch_missing)
    pds = checked_bytes(a.pds_index, PDS['mapping_index'],PDS['index_bytes'],PDS['index_sha256'],a.fetch_missing)
    if hashlib.md5(fmi).hexdigest() != FMI['md5']:
        raise ValueError("Publisher checksum mismatch")
    output={"fmi_sha256":FMI['sha256'], "fmi_bytes":len(fmi), "fmi":fmi_summary(fmi),
            "pds_index_sha256":PDS['index_sha256'],"pds_index_bytes":len(pds),"pds_index":pds_summary(pds)}
    print(json.dumps(output,indent=2,ensure_ascii=False,allow_nan=False))

if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError) as exc:
        sys.exit(f"Source audit stopped: {exc}")
