"""Recover the station-forcing workflow without campaign or machine paths.

The default numerical policies reproduce the documented campaign choices.
They are explicit processing policies, not universal CTSM requirements.
"""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
from xml.sax.saxutils import escape

import netCDF4 as nc
import numpy as np
import pandas as pd

from . import __version__

MET = ("TA", "VPD", "PA", "SW_IN", "LW_IN", "P", "WS")
LIMITS = dict(TA=(-80, 60), VPD=(0, 150), PA=(60, 115),
              SW_IN=(0, 1800), LW_IN=(10, 800), P=(-.1, 200), WS=(-.1, 100))
UNITS = dict(TBOT="K", PSRF="Pa", QBOT="kg/kg", WIND="m/s",
             FSDS="W/m2", FLDS="W/m2", PRECTmms="mm/s", ZBOT="m")
ALIASES = dict(ZBOT="z", TBOT="tbot", QBOT="shum", WIND="wind",
               PRECTmms="precn", FSDS="swdn", PSRF="pbot", FLDS="lwdn")


def require(condition, message):
    if not bool(condition):
        raise ValueError(message)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False,
                                    allow_nan=False) + "\n", encoding="utf-8")


def load_config(path):
    path = Path(path).resolve()
    cfg = json.loads(path.read_text(encoding="utf-8-sig"))
    required = ["site_id", "input_csv", "output_dir", "latitude", "longitude",
                "utc_offset_hours", "utc_offset_source", "reference_height_m",
                "reference_height_source"]
    require(all(key in cfg for key in required), "Required keys: " + ", ".join(required))
    require(-90 <= float(cfg["latitude"]) <= 90, "Invalid latitude")
    require(-180 <= float(cfg["longitude"]) <= 360, "Invalid longitude")
    require(-14 <= float(cfg["utc_offset_hours"]) <= 14, "Invalid fixed UTC offset")
    require(float(cfg["reference_height_m"]) > 0, "Reference height must be documented and positive")
    require(bool(cfg["utc_offset_source"]) and bool(cfg["reference_height_source"]),
            "Record the sources of UTC offset and reference height")
    for key in ["input_csv", "output_dir", "independent_rh_csv"]:
        if cfg.get(key):
            cfg[key] = str((path.parent / cfg[key]).resolve())
    auxiliary = []
    for entry in cfg.get("auxiliary_csvs", []):
        if isinstance(entry, str):
            entry = {"path": entry}
        entry = dict(entry)
        entry["path"] = str((path.parent / entry["path"]).resolve())
        entry.setdefault("utc_offset_hours", cfg["utc_offset_hours"])
        auxiliary.append(entry)
    cfg["auxiliary_csvs"] = auxiliary
    cfg["config_file"] = str(path)
    return cfg


def saturation_pa(temperature_c):
    return 611.2 * np.exp(17.67 * temperature_c / (temperature_c + 243.5))


def valid_met(name, values):
    lo, hi = LIMITS[name]
    return values.notna() & np.isfinite(values) & values.between(lo, hi)


def utc_index(frame, offset):
    local = pd.to_datetime(frame["TIMESTAMP_START"].astype(str), format="%Y%m%d%H%M")
    return pd.DatetimeIndex(local - pd.Timedelta(hours=float(offset))).as_unit("ns")


def interpolate_hourly(source, centers):
    """Interpolate only when BOTH adjacent UTC-hour endpoints exist."""
    require(source.index.is_unique, "Duplicate independent RH times")
    left = source.reindex(centers.floor("h")).to_numpy(dtype=float)
    right = source.reindex(centers.ceil("h")).to_numpy(dtype=float)
    fraction = (centers - centers.floor("h")).total_seconds().to_numpy() / 3600
    return left * (1 - fraction) + right * fraction


def read_auxiliary(entry, target, step, max_hours):
    columns = ["TIMESTAMP_START"] + [v + "_ERA" for v in MET]
    pieces = []
    for chunk in pd.read_csv(entry["path"], usecols=columns, na_values=-9999, chunksize=100000):
        clock = utc_index(chunk, entry["utc_offset_hours"])
        keep = (clock >= target[0]) & (clock <= target[-1])
        if keep.any():
            part = chunk.loc[keep].copy()
            part.index = clock[keep]
            pieces.append(part)
    frame = pd.concat(pieces) if pieces else pd.DataFrame(columns=columns, index=target)
    require(frame.index.is_unique, "Duplicate auxiliary timestamps")
    frame = frame.reindex(target)
    interpolated = pd.DataFrame(False, index=target, columns=MET)
    limit = int(max_hours * 3600 // step)
    if limit:
        for v in MET:
            values = frame[v + "_ERA"]
            bad = ~valid_met(v, values)
            groups = bad.ne(bad.shift()).cumsum()
            length = bad.groupby(groups).transform("sum")
            repaired = values.where(~bad).interpolate(method="time", limit=limit, limit_area="inside")
            fill = bad & length.le(limit) & repaired.notna()
            frame.loc[fill, v + "_ERA"] = repaired.loc[fill]
            interpolated.loc[fill, v] = True
    return frame, interpolated


def _independent_rh(cfg, target, step):
    frame = pd.read_csv(cfg["independent_rh_csv"], parse_dates=["time_utc"])
    times = pd.DatetimeIndex(frame.pop("time_utc"))
    require(times.tz is None, "RH cache must use naive UTC timestamps")
    require(times.is_unique and times.is_monotonic_increasing, "RH cache clock must be unique and sorted")
    require((times == times.floor("h")).all(), "RH cache must use instantaneous UTC hours")
    require("relative_humidity" in frame, "RH cache needs relative_humidity in [0,1]")
    values = frame.relative_humidity.astype(float)
    values.index = times
    values = values.where(values.gt(0) & values.le(1))
    centers = target + pd.Timedelta(seconds=step / 2)
    return pd.Series(interpolate_hourly(values, centers), index=target)


def write_netcdf(path, frame, cfg, stop):
    year = int(frame.index[0].year)
    with nc.Dataset(path, "w", format="NETCDF3_64BIT_OFFSET") as ds:
        for name, size in [("time", len(frame)), ("lat", 1), ("lon", 1), ("nbnd", 2)]:
            ds.createDimension(name, size)
        time = ds.createVariable("time", "f8", ("time",))
        time.units = f"hours since {year:04d}-01-01 00:00:00"
        time.calendar = "noleap"
        time.bounds = "time_bounds"
        time.long_name = "UTC interval start; see DATM sampling contract"
        numeric = nc.date2num(frame.index.to_pydatetime(), time.units, calendar="noleap")
        time[:] = numeric
        bounds = ds.createVariable("time_bounds", "f8", ("time", "nbnd"))
        bounds.units, bounds.calendar = time.units, "noleap"
        bounds[:] = np.column_stack([numeric, numeric + 1])
        ds.createVariable("LATIXY", "f8", ("lat", "lon"))[:] = cfg.get("forcing_latitude", cfg["latitude"])
        ds.createVariable("LONGXY", "f8", ("lat", "lon"))[:] = cfg.get("forcing_longitude", cfg["longitude"])
        for name, unit in UNITS.items():
            variable = ds.createVariable(name, "f8", ("time", "lat", "lon"))
            variable.units, variable.cell_methods = unit, "time: mean"
            variable[:] = frame[name].to_numpy()[:, None, None]
        ds.site_id = cfg["site_id"]
        ds.station_latitude, ds.station_longitude = cfg["latitude"], cfg["longitude"]
        ds.source_utc_offset_hours = cfg["utc_offset_hours"]
        ds.source_file = Path(cfg["input_csv"]).name
        ds.software_version = __version__
        ds.terminal_guard_time_utc = str(stop)
        ds.terminal_guard_note = "If present, the record at simulation stop is lookahead only; never simulate this interval"


def stream_text(directory, years):
    directory = escape(str(directory))
    aliases = "\n".join(f" {name} {alias}" for name, alias in ALIASES.items())
    files = "\n".join(f" forcing.{year:04d}.nc" for year in years)
    return f'''<?xml version="1.0"?>
<file id="stream" version="1.0">
<dataSource>GENERIC</dataSource>
<domainInfo>
 <variableNames>
 time time
 xc lon
 yc lat
 area area
 mask mask
 </variableNames>
 <filePath>{directory}</filePath>
 <fileNames>domain.nc</fileNames>
</domainInfo>
<fieldInfo>
 <variableNames>
{aliases}
 </variableNames>
 <filePath>{directory}</filePath>
 <fileNames>
{files}
 </fileNames>
 <offset>0</offset>
</fieldInfo>
</file>
'''


def prepare(config_path):
    cfg = load_config(config_path)
    out = Path(cfg["output_dir"])
    require(not out.exists() or not any(out.iterdir()), "Output must be new or empty; existing inputs are never overwritten")
    header = pd.read_csv(cfg["input_csv"], nrows=0).columns
    obsvars = cfg.get("observation_columns", [])
    require(all(v.startswith(("TS_", "SWC_")) for v in obsvars), "Observations must be TS_* (C) or SWC_* (percent)")
    columns = ["TIMESTAMP_START", "TIMESTAMP_END"]
    columns += [v + suffix for v in MET for suffix in ["_F", "_F_QC"]]
    columns += [v + suffix for v in obsvars for suffix in ["", "_QC"]]
    require(set(columns).issubset(header), "Missing source columns: " + str(set(columns) - set(header)))
    if "RH" in header:
        columns.append("RH")
    raw = pd.read_csv(cfg["input_csv"], usecols=columns, na_values=-9999)
    raw.index = utc_index(raw, cfg["utc_offset_hours"])
    ends = pd.DatetimeIndex(pd.to_datetime(raw.TIMESTAMP_END.astype(str), format="%Y%m%d%H%M")
                           - pd.Timedelta(hours=float(cfg["utc_offset_hours"])))
    require(len(raw) > 1 and raw.index.is_unique and raw.index.is_monotonic_increasing,
            "Source times must be unique and sorted")
    durations = (ends - raw.index).total_seconds().unique()
    require(len(durations) == 1 and durations[0] in [1800, 3600], "Only regular 30-minute or hourly source intervals are supported")
    step = int(durations[0])
    require(np.all(np.diff(raw.index.asi8) == step * 10**9), "Source timestamp gap: resolve explicitly before preparation")
    require((raw.index.asi8 % (step * 10**9) == 0).all(), "Source intervals do not align with supported UTC-hour bins")
    start = pd.Timestamp(cfg.get("start_utc", f"{raw.index[0].year}-01-01"))
    stop = pd.Timestamp(cfg.get("stop_utc", ends[-1]))
    require(start.tz is None and stop.tz is None, "Specify naive UTC start/stop")
    require(start == start.floor("h") and stop == stop.floor("h") and stop > start, "UTC range must have complete hour boundaries")
    require(not any(t.month == 2 and t.day == 29 for t in [start, stop]),
            "NO_LEAP run bounds cannot be February 29; choose a retained calendar boundary")
    target = pd.date_range(start, stop, freq=f"{step}s", inclusive="left")
    data = raw.reindex(target).copy()
    original_qc = data[[v + "_F_QC" for v in MET]].copy()
    inserted = ~target.isin(raw.index)
    lineage = pd.DataFrame(0, index=target, columns=MET, dtype="int16")
    aux_interpolated = pd.DataFrame(False, index=target, columns=MET)
    auxiliary = []
    sources = [{"code": 0, "kind": "FULLSET consolidated meteorology", "file": Path(cfg["input_csv"]).name}]
    initial_missing = {v: int((~valid_met(v, data[v + "_F"])).sum()) for v in MET}
    for code, entry in enumerate(cfg["auxiliary_csvs"], 1):
        frame, flags = read_auxiliary(entry, target, step, cfg.get("auxiliary_short_gap_max_hours", 3))
        auxiliary.append(frame)
        sources.append({"code": code, "kind": entry.get("source", "station auxiliary ERA"), "file": Path(entry["path"]).name})
        for v in MET:
            fill = ~valid_met(v, data[v + "_F"]) & valid_met(v, frame[v + "_ERA"])
            data.loc[fill, v + "_F"] = frame.loc[fill, v + "_ERA"]
            data.loc[fill, v + "_F_QC"] = 2
            lineage.loc[fill, v] = code
            aux_interpolated.loc[fill, v] = flags.loc[fill, v]
    require(all(valid_met(v, data[v + "_F"]).all() for v in MET), "Unresolved/nonphysical forcing; supply explicit auxiliary inputs")
    require(data[[v + "_F_QC" for v in MET]].isin([0, 1, 2]).all().all(), "Missing/unrecognized consolidated meteorological QC (expected 0,1,2)")
    ta, pressure = data.TA_F, data.PA_F * 1000
    es = saturation_pa(ta)
    vapor_raw = es - data.VPD_F * 100
    vapor = vapor_raw.copy()
    repair = vapor.lt(-cfg.get("negative_vapor_tolerance_pa", 5)) | vapor.ge(pressure)
    rh_used = pd.Series(np.nan, index=target)
    humidity_source = pd.Series(0, index=target, dtype="int16")
    humidity_auxiliary_file = pd.Series(0, index=target, dtype="int16")
    for auxiliary_code, frame in enumerate(auxiliary, 1):
        esa = saturation_pa(frame.TA_ERA)
        rh = (esa - frame.VPD_ERA * 100) / esa
        valid = valid_met("TA", frame.TA_ERA) & valid_met("VPD", frame.VPD_ERA) & rh.gt(0) & rh.le(1.2)
        fill = repair & rh_used.isna() & valid
        rh_used.loc[fill] = rh.loc[fill].clip(upper=1)
        humidity_source.loc[fill] = 1
        humidity_auxiliary_file.loc[fill] = auxiliary_code
    if "RH" in data:
        fill = repair & rh_used.isna() & data.RH.gt(0) & data.RH.le(100)
        rh_used.loc[fill] = data.loc[fill, "RH"] / 100
        humidity_source.loc[fill] = 2
    if (repair & rh_used.isna()).any() and cfg.get("independent_rh_csv"):
        require(bool(cfg.get("independent_rh_source")), "Name/cite the independent RH dataset")
        rh = _independent_rh(cfg, target, step)
        fill = repair & rh_used.isna() & rh.gt(0) & rh.le(1)
        rh_used.loc[fill] = rh.loc[fill]
        humidity_source.loc[fill] = 3
    require(rh_used.loc[repair].notna().all(), "Inconsistent TA/VPD needs physically valid auxiliary/measured/independent RH; do not clip to dry air")
    vapor.loc[repair] = rh_used.loc[repair] * es.loc[repair]
    floored = vapor.lt(cfg.get("vapor_floor_pa", .01))
    vapor = vapor.clip(lower=cfg.get("vapor_floor_pa", .01))
    require((vapor > 0).all() and (vapor < pressure).all(), "Invalid final vapor pressure")
    clipping = []
    for v in ["P", "WS", "SW_IN", "LW_IN"]:
        negative = data[v + "_F"].lt(0)
        if negative.any():
            clipping.append({"variable": v, "n": int(negative.sum()), "minimum": float(data.loc[negative, v + "_F"].min())})
            data.loc[negative, v + "_F"] = 0
    fields = pd.DataFrame(dict(TBOT=ta + 273.15, PSRF=pressure,
        QBOT=.622 * vapor / (pressure - .378 * vapor), WIND=data.WS_F,
        FSDS=data.SW_IN_F, FLDS=data.LW_IN_F, PRECTmms=data.P_F / step), index=target)
    hour = fields.resample("1h").mean()
    hour["ZBOT"] = float(cfg["reference_height_m"])
    samples = 3600 // step
    require(data.TA_F.resample("1h").count().eq(samples).all(), "Incomplete hourly forcing bin")
    require(np.isfinite(hour.to_numpy()).all(), "Nonfinite hourly forcing")
    require(hour.QBOT.between(0, .1, inclusive="neither").all(), "Specific humidity outside declared bounds")
    source_precip = float(data.P_F.sum())
    aggregated_precip = float((hour.PRECTmms * 3600).sum())
    require(abs(source_precip - aggregated_precip) <= 1e-7, "Precipitation aggregation is not conservative")
    qc = pd.DataFrame(index=hour.index)
    for v in MET:
        qc[v + "_F_original_QC_max"] = original_qc[v + "_F_QC"].resample("1h").max()
        qc[v + "_F_QC_max"] = data[v + "_F_QC"].resample("1h").max()
        qc[v + "_additional_fill_samples"] = lineage[v].gt(0).resample("1h").sum()
        qc[v + "_auxiliary_interpolated_samples"] = aux_interpolated[v].resample("1h").sum()
    qc["QBOT_effective_QC_max"] = data[["TA_F_QC", "VPD_F_QC", "PA_F_QC"]].max(axis=1).where(~repair, 2).resample("1h").max()
    for code, label in [(1, "auxiliary_RH"), (2, "measured_RH"), (3, "independent_RH")]:
        qc["QBOT_from_" + label + "_samples"] = humidity_source.eq(code).resample("1h").sum()
    qc["QBOT_vapor_floor_samples"] = floored.resample("1h").sum()
    qc["boundary_inserted_samples"] = pd.Series(inserted, index=target).resample("1h").sum()
    qc["n_source_samples_per_hour"] = samples
    noleap = ~((hour.index.month == 2) & (hour.index.day == 29))
    obs = pd.DataFrame(index=hour.index)
    for v in obsvars:
        valid = data[v].notna() & np.isfinite(data[v]) & data[v + "_QC"].eq(0)
        if v.startswith("SWC"):
            valid &= data[v].between(0, 100)
        count = valid.resample("1h").sum()
        obs[v] = data[v].where(valid).resample("1h").mean().where(count.eq(samples))
        if v.startswith("SWC"):
            obs[v] /= 100
        obs[v + "_n_measured_samples"] = count
    obs["omitted_noleap_day"] = ~noleap
    source_audit = pd.DataFrame(index=target)
    source_audit["time_end_utc"] = target + pd.Timedelta(seconds=step)
    source_audit["boundary_inserted"] = inserted
    for v in MET:
        source_audit[v + "_additional_source_code"] = lineage[v]
        source_audit[v + "_auxiliary_interpolated"] = aux_interpolated[v]
        source_audit[v + "_original_QC"] = original_qc[v + "_F_QC"]
        source_audit[v + "_effective_QC"] = data[v + "_F_QC"]
    source_audit["humidity_source_code"] = humidity_source
    source_audit["humidity_auxiliary_file_code"] = humidity_auxiliary_file
    source_audit["vapor_pressure_original_Pa"] = vapor_raw
    source_audit["vapor_pressure_used_Pa"] = vapor
    source_audit["QBOT_kgkg"] = fields.QBOT
    source_audit["RH_used_for_repair"] = rh_used
    source_audit["vapor_floor_applied"] = floored
    omitted_precip = float((hour.loc[~noleap, "PRECTmms"] * 3600).sum())
    hour, qc = hour.loc[noleap], qc.loc[noleap]
    complete = [int(y) for y, g in hour.groupby(hour.index.year) if len(g) == 8760]
    require(bool(complete) or not cfg.get("require_complete_year", True), "No complete UTC noleap year for cyclic spinup")
    quality = {y: float(np.mean([qc.loc[qc.index.year == y, v + "_F_QC_max"].eq(0).mean() for v in MET])) for y in complete}
    pairs = [(y, y + 1) for y in complete if y + 1 in complete]
    cycle = list(max(pairs, key=lambda pair: sum(quality[y] for y in pair))) if pairs else ([max(complete, key=quality.get)] if complete else [])
    out.mkdir(parents=True, exist_ok=True)
    obs["time_end_utc"] = obs.index + pd.Timedelta(hours=1)
    obs.to_csv(out / "observations_hourly_qc0.csv.gz", index_label="time_start_utc", float_format="%.14g")
    raw[obsvars + [v + "_QC" for v in obsvars]].to_csv(out / "observations_source_with_qc.csv.gz", index_label="time_start_utc", float_format="%.14g")
    source_audit.to_csv(out / "source_interval_audit.csv.gz", index_label="time_start_utc", float_format="%.14g")
    exported = hour.join(qc)
    exported.insert(0, "time_end_utc", exported.index + pd.Timedelta(hours=1))
    exported.to_csv(out / "forcing_hourly_with_qc.csv.gz", index_label="time_start_utc", float_format="%.14g")
    output = hour
    if cfg.get("terminal_guard", True):
        guard = hour.iloc[-1:].copy()
        guard.index = pd.DatetimeIndex([stop])
        output = pd.concat([hour, guard])
    files = []
    for year, frame in output.groupby(output.index.year):
        path = out / f"forcing.{year:04d}.nc"
        write_netcdf(path, frame, cfg, stop)
        files.append(path.name)
    directory = cfg.get("datm_input_directory", out.as_posix())
    years = list(range(int(hour.index[0].year), int(hour.index[-1].year) + 1))
    (out / "datm.streams.txt.station.replay").write_text(stream_text(directory, years), encoding="utf-8")
    if cycle:
        (out / "datm.streams.txt.station.spinup").write_text(stream_text(directory, cycle), encoding="utf-8")
    inputs = [Path(cfg["config_file"]), Path(cfg["input_csv"])] + [Path(e["path"]) for e in cfg["auxiliary_csvs"]]
    if cfg.get("independent_rh_csv"):
        inputs.append(Path(cfg["independent_rh_csv"]))
    report = dict(status="PASSED", software_version=__version__, created_utc=datetime.now(timezone.utc).isoformat(),
        site_id=cfg["site_id"], start_utc=str(start), stop_utc=str(stop), calendar="noleap",
        timestamp_label="UTC interval start", source_interval_seconds=step, hourly_samples_expected=samples,
        noleap_hours=len(hour), complete_utc_years=complete, reference_cycle=cycle, cycle_quality=quality,
        latitude=cfg["latitude"], longitude=cfg["longitude"], utc_offset_hours=cfg["utc_offset_hours"],
        utc_offset_source=cfg["utc_offset_source"], reference_height_m=cfg["reference_height_m"],
        reference_height_source=cfg["reference_height_source"], height_caveat=cfg.get("height_caveat", ""),
        initial_missing_source_samples=initial_missing, physical_clipping=clipping,
        precipitation_gregorian_mm=source_precip, precipitation_noleap_mm=float((hour.PRECTmms * 3600).sum()),
        omitted_feb29_precipitation_mm=omitted_precip, precipitation_aggregation_error_mm=aggregated_precip-source_precip,
        humidity_repair_source_samples=int(repair.sum()), vapor_floored_source_samples=int(floored.sum()),
        humidity_source_codes={"0": "consolidated TA/VPD", "1": "valid station auxiliary RH", "2": "available measured RH", "3": cfg.get("independent_rh_source", "independent RH (not configured)")},
        meteorology_additional_source_codes=sources, forcing_files=files,
        terminal_guard=bool(cfg.get("terminal_guard", True)), model_run_verified=False,
        input_hashes=[dict(name=p.name, sha256=sha256(p)) for p in inputs],
        output_hashes={p.name: sha256(p) for p in sorted(out.iterdir()) if p.is_file()})
    write_json(out / "input_validation.json", report)
    return report


def validate(output_dir):
    out = Path(output_dir)
    report = json.loads((out / "input_validation.json").read_text(encoding="utf-8"))
    for name, expected in report["output_hashes"].items():
        require(sha256(out / name) == expected, "Output changed: " + name)
    for name in report["forcing_files"]:
        with nc.Dataset(out / name) as ds:
            require(ds["time"].calendar == "noleap", "Wrong calendar")
            times = ds["time"][:]
            require(np.all(np.diff(times) > 0), "Nonmonotonic NetCDF time")
            bounds = ds["time_bounds"][:]
            require(np.allclose(bounds[:, 1]-bounds[:, 0], 1), "Wrong interval bounds")
            for variable in UNITS:
                require(np.isfinite(ds[variable][:]).all(), "Nonfinite " + variable)
    return {"status": "PASSED", "site_id": report["site_id"],
            "verified_files": len(report["output_hashes"]), "model_run_verified": False}


def rh_cache(input_csv, output_csv, kind, source):
    frame = pd.read_csv(input_csv, parse_dates=["time_utc"])
    times = pd.DatetimeIndex(frame.time_utc)
    require(times.tz is None and times.is_unique and times.is_monotonic_increasing,
            "Point-data timestamps must be unique, sorted, naive UTC")
    require((times == times.floor("h")).all(), "Point data must represent instantaneous UTC hours")
    require(not Path(output_csv).exists() and not Path(str(output_csv)+".provenance.json").exists(),
            "Refuse to overwrite an independent RH cache")
    if kind == "era5":
        require(frame.temperature_2m.between(-90, 65).all() and frame.dew_point_2m.between(-100, 65).all(),
                "Invalid ERA5 temperature/dewpoint units or values")
        rh = saturation_pa(frame.dew_point_2m) / saturation_pa(frame.temperature_2m)
    else:
        q, pressure = frame.Qair, frame.PSurf
        require(q.between(0, .1, inclusive="neither").all(), "Invalid WFDE5 Qair")
        require(frame.Tair.between(180, 350).all() and pressure.between(30000, 120000).all(), "Invalid WFDE5 T/P")
        e = q * pressure / (.622 + .378 * q)
        rh = e / saturation_pa(frame.Tair - 273.15)
    require((rh.gt(0) & rh.le(1.2) & np.isfinite(rh)).all(), "Invalid independent RH; do not clip invalid values into dry air")
    result = pd.DataFrame(dict(time_utc=frame.time_utc, relative_humidity=rh.clip(upper=1)))
    result.to_csv(output_csv, index=False, float_format="%.14g")
    write_json(str(output_csv) + ".provenance.json", dict(source=source, kind=kind,
        input_sha256=sha256(input_csv), output_sha256=sha256(output_csv),
        time_convention="instantaneous UTC hours", capped_supersaturation_samples=int(rh.gt(1).sum())))


def subset_grid(source, destination, selections):
    """Retain every variable; select one original CLM cell without changing properties."""
    require(not Path(destination).exists(), "Refuse to overwrite a subset")
    with nc.Dataset(source) as a, nc.Dataset(destination, "w", format="NETCDF4_CLASSIC") as b:
        require(all(key in a.dimensions and 0 <= value < len(a.dimensions[key])
                    for key, value in selections.items()), "Invalid grid dimension or cell index")
        b.setncatts({key: a.getncattr(key) for key in a.ncattrs() if key != "_NCProperties"})
        b.source_file, b.cell_selection = Path(source).name, json.dumps(selections)
        for key, dim in a.dimensions.items():
            b.createDimension(key, 1 if key in selections else (None if dim.isunlimited() else len(dim)))
        for name, variable in a.variables.items():
            opts = {"fill_value": variable.getncattr("_FillValue")} if "_FillValue" in variable.ncattrs() else {}
            copy = b.createVariable(name, variable.dtype, variable.dimensions, **opts)
            copy.setncatts({key: variable.getncattr(key) for key in variable.ncattrs() if key != "_FillValue"})
            slices = tuple(slice(selections[d], selections[d]+1) if d in selections else slice(None) for d in variable.dimensions)
            copy[:] = variable[slices] if slices else variable[...]
