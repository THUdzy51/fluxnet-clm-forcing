"""Command-line interface; preprocessing never submits a model job."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from . import CO2_forcing
from .pipeline import prepare, rh_cache, subset_grid, validate, write_json


def demo(directory):
    """Generate synthetic meteorology, never redistributed station measurements."""
    root = Path(directory).resolve()
    root.mkdir(parents=True, exist_ok=True)
    if (root / "config.json").exists() or (root / "synthetic_fullset.csv.gz").exists():
        raise ValueError("Demo already exists; choose a fresh directory")
    utc = pd.date_range("2023-01-01", "2025-01-01", freq="30min", inclusive="left")
    local = utc - pd.Timedelta(hours=7)
    h = utc.hour.to_numpy() + utc.minute.to_numpy()/60
    season = np.cos(2*np.pi*(utc.dayofyear.to_numpy()-15)/365)
    ta = 5-12*season+4*np.cos(2*np.pi*(h-20)/24)
    es = 611.2*np.exp(17.67*ta/(ta+243.5))
    sw = np.maximum(0, 550*np.cos(2*np.pi*(h-19)/24))
    frame = pd.DataFrame(dict(TIMESTAMP_START=local.strftime("%Y%m%d%H%M"),
        TIMESTAMP_END=(local+pd.Timedelta(minutes=30)).strftime("%Y%m%d%H%M"),
        TA_F=ta, VPD_F=es*.35/100, PA_F=85., SW_IN_F=sw,
        LW_IN_F=290., P_F=np.where(np.arange(len(utc))%137==0, 1.5, 0), WS_F=2.5))
    for v in ["TA", "VPD", "PA", "SW_IN", "LW_IN", "P", "WS"]:
        frame[v+"_F_QC"] = 0
    frame["TS_F_MDS_1"], frame["TS_F_MDS_1_QC"] = ta*.6, 0
    frame["SWC_F_MDS_1"], frame["SWC_F_MDS_1_QC"] = 25., 0
    frame.to_csv(root/"synthetic_fullset.csv.gz", index=False)
    cfg = dict(site_id="SYNTHETIC_NOT_A_REAL_SITE", input_csv="synthetic_fullset.csv.gz",
        output_dir="output", latitude=40., longitude=-110., utc_offset_hours=-7,
        utc_offset_source="Synthetic fixed local-standard-time offset; no DST",
        reference_height_m=3.66, reference_height_source="Synthetic example only",
        start_utc="2023-01-01 00:00:00", stop_utc="2025-01-01 00:00:00",
        observation_columns=["TS_F_MDS_1", "SWC_F_MDS_1"])
    write_json(root/"config.json", cfg)
    report = prepare(root/"config.json")
    check = validate(root/"output")
    return dict(status=check["status"], synthetic_only=True, config=str(root/"config.json"),
                noleap_hours=report["noleap_hours"], reference_cycle=report["reference_cycle"])


def main(argv=None):
    parser = argparse.ArgumentParser(description="FLUXNET/ONEFlux to hourly CLM5 DATM forcing")
    subs = parser.add_subparsers(dest="command", required=True)
    p = subs.add_parser("prepare", help="Prepare one station from a JSON config")
    p.add_argument("config")
    p = subs.add_parser("prepare-co2", help="Prepare a separate hourly CO2 file for each station")
    CO2_forcing.add_arguments(p)
    p = subs.add_parser("validate", help="Verify exported hashes and NetCDF structure")
    p.add_argument("output_dir")
    p = subs.add_parser("batch", help="Prepare configs listed in a campaign JSON")
    p.add_argument("manifest", help='JSON with {"configs":["site1.json",...]}')
    p = subs.add_parser("demo", help="Generate and process two synthetic Gregorian years")
    p.add_argument("directory")
    p = subs.add_parser("rh-cache", help="Convert already-extracted independent hourly point data to RH")
    p.add_argument("input_csv")
    p.add_argument("output_csv")
    p.add_argument("--kind", choices=["era5", "wfde5"], required=True)
    p.add_argument("--source", required=True, help="Dataset/version/DOI or other source attribution")
    p = subs.add_parser("subset-grid", help="Extract an unchanged original CLM surface or domain cell")
    p.add_argument("input_nc")
    p.add_argument("output_nc")
    p.add_argument("--dimensions", required=True, help='e.g. lsmlat=138,lsmlon=200 or nj=138,ni=200')
    args = parser.parse_args(argv)
    try:
        if args.command == "prepare":
            report = prepare(args.config)
            result = {key: report[key] for key in ["status", "site_id", "noleap_hours", "reference_cycle", "model_run_verified"]}
        elif args.command == "prepare-co2":
            result = CO2_forcing.run(args)
        elif args.command == "validate":
            result = validate(args.output_dir)
        elif args.command == "demo":
            result = demo(args.directory)
        elif args.command == "rh-cache":
            rh_cache(args.input_csv, args.output_csv, args.kind, args.source)
            result = dict(status="PASSED", output=args.output_csv)
        elif args.command == "subset-grid":
            selections = {key: int(value) for key, value in (entry.split("=") for entry in args.dimensions.split(","))}
            subset_grid(args.input_nc, args.output_nc, selections)
            result = dict(status="PASSED", output=args.output_nc)
        else:
            path = Path(args.manifest).resolve()
            manifest = json.loads(path.read_text(encoding="utf-8-sig"))
            rows = []
            for config in manifest["configs"]:
                config = path.parent/config
                try:
                    report = prepare(config)
                    rows.append(dict(config=str(config), site_id=report["site_id"], status="PASSED", error=""))
                except Exception as error:
                    rows.append(dict(config=str(config), status="FAILED", error=str(error)))
            pd.DataFrame(rows).to_csv(path.parent/"batch_status.csv", index=False)
            result = dict(stations=len(rows), passed=sum(r["status"] == "PASSED" for r in rows),
                          failed=sum(r["status"] == "FAILED" for r in rows))
        print(json.dumps(result, indent=2, ensure_ascii=False))
        return 1 if result.get("failed", 0) else 0
    except Exception as error:
        print(json.dumps(dict(status="FAILED", error=str(error)), ensure_ascii=False), file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
