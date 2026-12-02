"""Build one hourly CLM5 DATM CO2 NetCDF per prepared FLUXNET site."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
import hashlib
import io
import json
import os
from pathlib import Path
import re
import sys
import tempfile
from urllib.request import urlopen
import zipfile

import numpy as np
import pandas as pd

try:
    from netCDF4 import Dataset
except ModuleNotFoundError as error:
    if error.name != "netCDF4":
        raise
    Dataset = None

NOAA_URL = "https://gml.noaa.gov/webdata/ccgg/trends/co2/co2_mm_gl.csv"
NOAA_DOI = "https://doi.org/10.15138/9N0H-ZH07"
START, END, CO2, QC = "TIMESTAMP_START", "TIMESTAMP_END", "CO2_F_MDS", "CO2_F_MDS_QC"
SOURCE_COLUMNS = (START, END, CO2, QC)
HOURLY_MEMBER = re.compile(r"_(?:FLUXMET|FULLSET|SUBSET)_(?:HH|HR)_.*\.csv$", re.I)
SHUTTLE_ZIP = re.compile(
    r"^[^_]+_([^_]+)_FLUXNET_(\d{4})-(\d{4})_v([0-9.]+)_r(\d+)\.zip$", re.I
)
SOURCE_LABELS = "station_measured fluxnet_mds noaa_background station_and_noaa"


@contextmanager
def netcdf(path, mode="r"):
    if Dataset is not None:
        kwargs = {"format": "NETCDF3_64BIT_OFFSET"} if mode == "w" else {}
        with Dataset(path, mode, **kwargs) as ds:
            ds.set_auto_mask(False)
            yield ds
    else:
        from scipy.io import netcdf_file

        with netcdf_file(path, mode, version=2, mmap=mode == "r") as ds:
            yield ds


def nc_text(value):
    return value.decode("utf-8") if isinstance(value, bytes) else value


def read_background(path):
    if path is None:
        with urlopen(NOAA_URL, timeout=45) as response:
            raw = response.read()
    else:
        raw = path.read_bytes()
    data = pd.read_csv(io.BytesIO(raw), comment="#", skipinitialspace=True)
    first = pd.to_datetime(dict(year=data.year, month=data.month, day=1))
    midpoint = first + (first + pd.offsets.MonthBegin(1) - first) / 2
    values = data.average.to_numpy(dtype="float64")
    if (len(values) < 2 or not first.diff().iloc[1:].dt.days.between(28, 31).all()
            or not np.isfinite(values).all() or np.any(values <= 0)):
        raise ValueError("NOAA data must contain continuous months with positive concentrations")
    minutes = midpoint.to_numpy(dtype="datetime64[m]").astype("int64")
    return minutes, values, hashlib.sha256(raw).hexdigest()


def discover_sites(root):
    directories = {path.parent for name in ("input_validation.json", "site.json")
                   for path in root.rglob(name)}
    sites = {}
    for directory in sorted(directories):
        report_path = directory / "input_validation.json"
        if report_path.is_file():
            report = json.loads(report_path.read_text(encoding="utf-8-sig"))
            if report.get("status") != "PASSED":
                raise ValueError(f"Station report did not pass: {report_path}")
            code = report["site_id"]
            station = dict(
                code=code, start=report["start_utc"], stop=report["stop_utc"],
                hours=report["noleap_hours"], guard=report["terminal_guard"],
                latitude=report["latitude"], longitude=report["longitude"],
                offset=report["utc_offset_hours"], directory=directory,
                files=tuple(directory / name for name in report["forcing_files"]),
            )
        else:
            report = json.loads((directory / "site.json").read_text(encoding="utf-8-sig"))
            # Shared output roots can contain other site metadata alongside forcing.
            if "real_year_stream_first" not in report or "forcing_hours" not in report:
                continue
            code = report["site"]
            files = tuple(sorted((directory / "forcing").glob("forcing.*.nc")))
            if len(files) != report["forcing_files"]:
                raise ValueError(f"{code}: forcing file count does not match site.json")
            stop, guard = report["stop_utc_exclusive"], report.get("terminal_guard_utc")
            if guard and pd.Timestamp(guard) != pd.Timestamp(stop):
                raise ValueError(f"{code}: terminal guard must match the exclusive stop")
            station = dict(
                code=code, start=report["start_utc"], stop=stop,
                hours=report["forcing_hours"], guard=bool(guard),
                latitude=report["tower_latitude"], longitude=report["tower_longitude"],
                offset=report["utc_offset_hours"], directory=directory, files=files,
            )
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", code):
            raise ValueError(f"Invalid site ID: {code}")
        if code in sites:
            raise ValueError(f"Duplicate station in meteorological outputs: {code}")
        sites[code] = station
    if not sites:
        raise ValueError(f"No prepared station manifests found in {root}")
    return sites


def match_sources(path, sites):
    if path.is_file():
        if len(sites) != 1:
            raise ValueError("A single source file requires exactly one selected station")
        return {next(iter(sites)): path}
    if not path.is_dir():
        raise ValueError(f"Source path does not exist: {path}")
    candidates = {site: [] for site in sites}
    for file in path.iterdir():
        match = SHUTTLE_ZIP.fullmatch(file.name)
        if match and match[1] in sites and file.is_file():
            code, first, last, version, revision = match.groups()
            start = pd.Timestamp(sites[code]["start"]).year
            stop = (pd.Timestamp(sites[code]["stop"]) - pd.Timedelta(hours=1)).year
            first, last = int(first), int(last)
            overlap = max(0, min(stop, last) - max(start, first) + 1)
            rank = (overlap, tuple(map(int, version.split("."))), int(revision),
                    last - first, file.name)
            candidates[code].append((rank, file))
    missing = [site for site, paths in candidates.items() if not paths]
    if missing:
        raise ValueError("No matching FLUXNET Shuttle ZIP for: " + ", ".join(missing))
    return {site: max(paths)[1] for site, paths in candidates.items()}


def read_intervals(source):
    dtype = {name: "float64" for name in SOURCE_COLUMNS}
    source_id = []
    if source.suffix.lower() == ".zip":
        frames = []
        with zipfile.ZipFile(source) as archive:
            for item in archive.infolist():
                if item.is_dir() or not HOURLY_MEMBER.search(item.filename):
                    continue
                source_id.append(f"{item.filename}:crc32={item.CRC:08x}")
                with archive.open(item) as csv:
                    frames.append(pd.read_csv(csv, usecols=list(SOURCE_COLUMNS), dtype=dtype))
        if not frames:
            raise ValueError("ZIP has no FLUXMET, FULLSET or SUBSET HH/HR CSV")
        return pd.concat(frames, ignore_index=True), ";".join(source_id)
    digest = hashlib.sha256()
    with source.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            digest.update(block)
    frame = pd.read_csv(source, usecols=list(SOURCE_COLUMNS), dtype=dtype)
    return frame, f"{source.name}:sha256={digest.hexdigest()}"


def hourly_station(frame, start, size, offset_hours):
    usable = frame[START].notna() & frame[END].notna() & np.isfinite(frame[CO2])
    usable &= frame[CO2].gt(0) & frame[QC].isin([0, 1, 2, 3])
    frame = frame.loc[usable]
    delta = round(offset_hours * 60)
    if not np.isclose(delta, offset_hours * 60):
        raise ValueError("Site UTC offset must be an integral number of minutes")
    origin = np.datetime64(start, "m").astype("int64")
    timestamps = []
    for name in (START, END):
        clock = pd.to_datetime(frame[name].astype("int64").astype(str),
                               format="%Y%m%d%H%M", errors="coerce")
        timestamps.append(clock.to_numpy(dtype="datetime64[m]"))
    dated = ~np.isnat(timestamps[0]) & ~np.isnat(timestamps[1])
    frame = frame.loc[dated]
    left, right = (clock[dated].astype("int64") - origin - delta for clock in timestamps)
    width = right - left
    inside = np.isin(width, [30, 60]) & (right > 0) & (left < size * 60)
    values = frame[CO2].to_numpy()[inside]
    qc = frame[QC].to_numpy(dtype="int8")[inside]
    left, right = left[inside], right[inside]
    order = np.lexsort((qc, right, left))
    left, right, values, qc = left[order], right[order], values[order], qc[order]
    if len(left):
        distinct = np.r_[True, (left[1:] != left[:-1]) | (right[1:] != right[:-1])]
        left, right, values, qc = left[distinct], right[distinct], values[distinct], qc[distinct]
    if np.any(left[1:] < right[:-1]):
        raise ValueError("Overlapping CO2 intervals in source data")
    first_hour = left // 60
    first_minutes = np.minimum(right - left, 60 - left % 60)
    station_minutes = np.zeros(size, dtype="int32")
    station_sum = np.zeros(size, dtype="float64")
    station_qc = np.full(size, -1, dtype="int8")
    for slots, overlap in ((first_hour, first_minutes),
                           (first_hour + 1, right - left - first_minutes)):
        use = (slots >= 0) & (slots < size) & (overlap > 0)
        indices, minutes = slots[use], overlap[use]
        station_minutes += np.bincount(indices, weights=minutes, minlength=size).astype("int32")
        station_sum += np.bincount(indices, weights=minutes * values[use], minlength=size)
        np.maximum.at(station_qc, indices, qc[use])
    if np.any(station_minutes > 60):
        raise ValueError("Source coverage exceeds one hour")
    return station_minutes, station_sum, station_qc


def domain_fields(path):
    fields = {"xc": "lonc", "yc": "latc", "area": "area", "mask": "mask"}
    if Dataset is None:
        import h5py

        if h5py.is_hdf5(path):
            with h5py.File(path, "r") as ds:
                return {name: float(np.asarray(ds[key]).item()) for key, name in fields.items()}
    with netcdf(path) as ds:
        return {name: float(np.asarray(ds.variables[key][:]).item()) for key, name in fields.items()}


def check_meteorology(site, dates):
    origin = dates[0].year
    days = (dates.year - origin) * 365 + dates.dayofyear - 1
    days -= dates.is_leap_year & (dates.month > 2)
    timeline = np.asarray(days * 24 + dates.hour, dtype="int32")
    expected_years = set(dates.year)
    files = site["files"]
    grid = {}
    for file in files:
        year = int(file.name.split(".")[1])
        if year not in expected_years:
            raise ValueError(f"Unexpected meteorological year: {file}")
        expected_years.remove(year)
        expected = timeline[dates.year == year] - (year - origin) * 8760
        with netcdf(file) as ds:
            time = ds.variables["time"]
            if (nc_text(time.calendar) != "noleap"
                    or nc_text(time.units) != f"hours since {year:04d}-01-01 00:00:00"
                    or not np.array_equal(time[:], expected)):
                raise ValueError(f"CO2 time axis differs from {file}")
            del time
            current = {key: float(np.asarray(ds.variables[var][:]).item())
                       for key, var in (("latc", "LATIXY"), ("lonc", "LONGXY"))}
        if grid and (not np.isclose(grid["latc"], current["latc"])
                     or not np.isclose(grid["lonc"] % 360, current["lonc"] % 360)):
            raise ValueError("Meteorology uses different model coordinates across years")
        grid = current
    if expected_years:
        raise ValueError(f"Missing meteorological years: {sorted(expected_years)}")
    domain = site["directory"] / "domain.nc"
    if domain.is_file():
        domain_grid = domain_fields(domain)
        if (not np.isclose(grid["latc"], domain_grid["latc"])
                or not np.isclose(grid["lonc"] % 360, domain_grid["lonc"] % 360)):
            raise ValueError("Meteorology and domain.nc grid coordinates differ")
        grid = domain_grid
    return timeline, f"hours since {origin:04d}-01-01 00:00:00", grid


def write_output(path, site, source, provenance, noaa_hash, time, units, grid,
                 concentration, origin, minutes, qc, counts):
    with tempfile.TemporaryDirectory(prefix=f".{path.stem}.", dir=path.parent) as scratch:
        tmp = Path(scratch) / path.name
        with netcdf(tmp, "w") as ds:
            ds.Conventions = "CF-1.8"
            ds.title = "FLUXNET hourly atmospheric CO2 forcing for CLM5 MCT DATM"
            ds.site_id = site["code"]
            ds.station_latitude, ds.station_longitude = float(site["latitude"]), float(site["longitude"])
            ds.station_utc_offset_hours = float(site["offset"])
            ds.start_utc, ds.stop_utc_exclusive = site["start"], site["stop"]
            ds.terminal_guard_utc = site["stop"] if site["guard"] else ""
            ds.fluxnet_archive = source.name
            ds.fluxnet_source_checksum = provenance
            ds.noaa_data_url, ds.noaa_data_sha256, ds.noaa_citation_doi = NOAA_URL, noaa_hash, NOAA_DOI
            ds.noaa_interpolation = "Linear between UTC month midpoints; evaluated at the midpoint of each hour."
            ds.processing = "Fixed local standard time to UTC; minute overlap averaging; omit February 29."
            ds.station_qc_policy = "Finite positive CO2_F_MDS with QC from 0 to 3; original QC preserved."
            ds.datm_field_mapping = "CO2 co2diag"
            ds.datm_time_sampling = "Start-labelled intervals; offset=0; nearest."
            for label, count in zip(("hours_measured", "hours_fluxnet_mds", "hours_noaa", "hours_mixed"), counts):
                setattr(ds, label, int(count))
            for name, size in (("time", len(time)), ("lat", 1), ("lon", 1), ("nbnd", 2)):
                ds.createDimension(name, size)
            clock = ds.createVariable("time", np.dtype("float64"), ("time",))
            clock.units, clock.calendar, clock.bounds = units, "noleap", "time_bounds"
            clock.long_name = "UTC interval start"
            clock[:] = time
            bounds = ds.createVariable("time_bounds", np.dtype("float64"), ("time", "nbnd"))
            bounds.units, bounds.calendar = units, "noleap"
            bounds[:] = np.column_stack((time, time + 1))
            grid_units = {"latc": "degrees_north", "lonc": "degrees_east", "area": "radians^2", "mask": "1"}
            for name, value in grid.items():
                field = ds.createVariable(name, np.dtype("float64"), ("lat", "lon"))
                field.units = grid_units[name]
                field[:] = [[value]]
            co2 = ds.createVariable("CO2", np.dtype("float32"), ("time", "lat", "lon"))
            co2.units, co2.long_name = "ppmv", "Atmospheric carbon dioxide mole fraction"
            co2.cell_methods, co2.coordinates = "time: mean", "latc lonc"
            co2[:, 0, 0] = concentration
            flags = ds.createVariable("co2_source", np.dtype("int8"), ("time",))
            flags.flag_values = np.arange(4, dtype="int8")
            flags.flag_meanings = SOURCE_LABELS
            flags[:] = origin
            coverage = ds.createVariable("co2_station_minutes", np.dtype("int8"), ("time",))
            coverage.units = "minutes"
            coverage.long_name = "Minutes covered by valid FLUXNET CO2 in the UTC hour"
            coverage[:] = minutes
            quality = ds.createVariable("co2_station_qc", np.dtype("int8"), ("time",))
            quality.flag_values = np.arange(-1, 4, dtype="int8")
            quality.flag_meanings = "no_station_value measured good_gapfill medium_gapfill poor_gapfill"
            quality[:] = qc

        with netcdf(tmp) as ds:
            expected = {"time": time, "CO2": concentration[:, None, None],
                        "co2_source": origin, "co2_station_minutes": minutes, "co2_station_qc": qc}
            if (nc_text(ds.variables["CO2"].units) != "ppmv"
                    or nc_text(ds.variables["time"].calendar) != "noleap"
                    or any(not np.array_equal(ds.variables[name][:], array) for name, array in expected.items())):
                raise ValueError("NetCDF read-back differs from prepared data")
        os.link(tmp, path)


def prepare(site, source, background, output):
    start, stop = pd.Timestamp(site["start"]), pd.Timestamp(site["stop"])
    if (start.tzinfo is not None or stop.tzinfo is not None or stop <= start
            or start != start.floor("h") or stop != stop.floor("h")):
        raise ValueError("Station range must use complete UTC hours")
    dates = pd.date_range(start, stop, freq="h", inclusive="left")
    keep = ~((dates.month == 2) & (dates.day == 29))
    retained = dates[keep]
    if not len(retained) or len(retained) != site["hours"]:
        raise ValueError("Station range does not match the noleap meteorological hour count")
    hourly_midpoint = retained.to_numpy(dtype="datetime64[m]").astype("int64") + 30
    noaa_time, noaa_co2, noaa_hash = background
    if hourly_midpoint[0] < noaa_time[0] or hourly_midpoint[-1] > noaa_time[-1]:
        raise ValueError("NOAA CO2 monthly data do not bracket this station's forcing hours")
    reference = np.interp(hourly_midpoint, noaa_time, noaa_co2)
    frame, provenance = read_intervals(source)
    minutes, total, qc = hourly_station(frame, start, len(dates), float(site["offset"]))
    minutes, total, qc = minutes[keep], total[keep], qc[keep]
    concentration = ((total + (60 - minutes) * reference) / 60).astype("float32")
    if not np.isfinite(concentration).all() or np.any(concentration <= 0):
        raise ValueError("Output CO2 contains an invalid concentration")
    origin = np.where(minutes == 0, 2, np.where(minutes < 60, 3, np.where(qc == 0, 0, 1))).astype("int8")
    counts = np.bincount(origin, minlength=4)
    if site["guard"]:
        retained = retained.append(pd.DatetimeIndex([stop]))
        concentration, origin, minutes, qc = (np.r_[a, a[-1]] for a in (concentration, origin, minutes, qc))
    time, units, grid = check_meteorology(site, retained)
    write_output(output, site, source, provenance, noaa_hash, time, units, grid,
                 concentration, origin, minutes, qc, counts)
    return counts


def add_arguments(parser):
    parser.add_argument("--met-root", type=Path, required=True,
                        help="Prepared station directory or root containing station outputs")
    parser.add_argument("--source", type=Path, required=True,
                        help="Shuttle ZIP directory, or a single station ZIP, CSV or CSV.GZ")
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="Write <site ID>.nc files here")
    parser.add_argument("--site", action="append", metavar="ID",
                        help="Process this station only; repeat to select multiple stations")
    parser.add_argument("--noaa-csv", type=Path,
                        help="Reuse a saved NOAA global monthly CSV instead of downloading it")
    parser.add_argument("--workers", type=int, default=1,
                        help="Concurrent station processes (default: 1)")


def run(args):
    if args.workers < 1:
        raise ValueError("--workers must be at least 1")
    sites = discover_sites(args.met_root)
    if args.site:
        missing = sorted(set(args.site) - sites.keys())
        if missing:
            raise ValueError("Unknown station: " + ", ".join(missing))
        sites = {label: sites[label] for label in dict.fromkeys(args.site)}
    sources = match_sources(args.source, sites)
    outputs = {label: args.output_dir / f"{label}.nc" for label in sites}
    existing = [path for path in outputs.values() if path.exists() or path.is_symlink()]
    if existing:
        raise FileExistsError(f"{len(existing)} output files already exist, including {existing[0]}")
    background = read_background(args.noaa_csv)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    jobs = [(site, sources[label], background, outputs[label]) for label, site in sites.items()]
    failures, total = {}, np.zeros(4, dtype="int64")
    with ProcessPoolExecutor(max_workers=min(args.workers, len(jobs))) as pool:
        tasks = {pool.submit(prepare, *job): job[0]["code"] for job in jobs}
        for task in as_completed(tasks):
            label = tasks[task]
            try:
                counts = task.result()
                total += counts
                print(f"{label}: saved {outputs[label]}", file=sys.stderr, flush=True)
            except Exception as error:
                failures[label] = str(error)
                print(f"{label}: {error}", file=sys.stderr, flush=True)
    return dict(
        status="FAILED" if failures else "PASSED",
        stations=len(jobs), passed=len(jobs) - len(failures), failed=len(failures),
        output_dir=str(args.output_dir), errors=failures,
        hours=dict(zip(SOURCE_LABELS.split(), map(int, total))),
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    try:
        result = run(parser.parse_args(argv))
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"{error}\n")
    print(json.dumps(result, indent=2))
    return 1 if result["failed"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
