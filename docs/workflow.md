# Processing methods and audit contract

## Input contract

Use the variable names, not the column order. Expected consolidated meteorology is `TA_F,VPD_F,PA_F,SW_IN_F,LW_IN_F,P_F,WS_F`, with corresponding `_F_QC` columns. Optional observations are configured explicitly, for example `TS_F_MDS_1,SWC_F_MDS_1` with their `_QC`. Read `-9999` as missing. Do not give the converter daily means or a precipitation rate mislabeled as interval amount.

Regular source intervals must be 1,800 or 3,600 seconds. Duplicates, unsorted times, timestamp gaps and intervals that do not align with the supported UTC-hour bins cause failure. Fill a missing **value** with a documented auxiliary source; a missing **timestamp** requires an explicit upstream decision. Arbitrary quarter-hour time offsets are not supported by this version's whole-bin aggregation.

Dataset conventions: [FLUXNET2015](https://fluxnet.org/data/fluxnet2015-dataset/), [FULLSET variable definitions](https://fluxnet.org/data/fluxnet2015-dataset/fullset-data-product/), [Pastorello et al. 2020](https://doi.org/10.1038/s41597-020-0534-3).

## Station metadata and time

Set `utc_offset_hours` from metadata for the supplied local-standard-time product. For UTC−7, subtracting −7 adds seven hours. Convert both interval bounds. Never apply a civil-time daylight-saving transition to fixed local-standard-time input.

The historical inventory cross-checked BIF offsets with the daily potential-shortwave weighted solar-noon time and longitude. For four stations without BIF offsets, it inferred an integer offset with that diagnostic and recorded the inferred status and residuals. This release deliberately requires an explicit offset/source instead of making that inference automatically. Civil time cannot be recovered reliably from longitude alone.

Explicit `start_utc` and `stop_utc` are recommended. Without them, start is January 1 of the first converted source UTC year, and stop is the final source-interval end. A positive-offset local January 1 can fall on December 31 UTC, which can cause an auxiliary initialization year before the first measured year. Report that initialization period separately from observed coverage. Negative offsets can retain a few final hours in the next UTC year. The historical first UTV pilot stopped at 2025-01-01 00:00 UTC; the later station campaign retained UTV's full source end at 07:00 UTC.

Actual tower position, forcing-grid position and soil/domain cell coordinates are different metadata. This release lets `forcing_latitude/forcing_longitude` explicitly match the selected CLM cell. Otherwise the station position is used. Do not assume that a one-cell NetCDF makes the retained land surface representative of a tower footprint.

## Additional meteorological filling

Preserve valid consolidated FULLSET values and their original QC. Auxiliary files use `TIMESTAMP_START` plus `TA_ERA,VPD_ERA,PA_ERA,SW_IN_ERA,LW_IN_ERA,P_ERA,WS_ERA`; offsets can be configured per file. Their order defines precedence.

The inherited numerical screening ranges are:

| Variable | Range | Native source unit |
|---|---:|---|
| TA | −80 to 60 | °C |
| VPD | 0 to 150 | hPa |
| PA | 60 to 115 | kPa |
| SW_IN | 0 to 1800 | W/m² |
| LW_IN | 10 to 800 | W/m² |
| P | −0.1 to 200 | mm per source interval |
| WS | −0.1 to 100 | m/s |

These bounds were chosen for the original station cohort. They are not universal physical limits: for example, 60 kPa can reject a legitimate high-elevation site. Inspect and adapt the policy explicitly for a new domain. Accepted small negative P/WS values are clipped to zero and counted. Other negative values cannot pass these bounds.

Auxiliary internal gaps of at most `auxiliary_short_gap_max_hours` (default 3) may be linearly interpolated only between valid endpoints. The entire missing run must fit the limit. Leading, trailing and longer gaps remain unresolved. Interpolation is recorded separately from source-file selection. This includes auxiliary precipitation: interpolated precipitation is a gap-fill assumption, even though later aggregation conserves the resulting amount. Set the limit to zero to disable auxiliary interpolation.

Consolidated meteorological QC is expected to be 0/1/2. Keep the original maximum QC within each hour. Added ERA values receive effective QC=2 and a separate source code; that code does not turn a fill into an observation. The source-interval audit records which auxiliary input was used, plus interpolation and boundary flags. A future data version with a different QC convention needs an explicit adapter.

## Specific humidity

At each original source interval, with air temperature T in °C, pressure p in Pa and VPD in Pa:

```text
p = PA_F × 1000
VPD = VPD_F × 100
es(T) = 611.2 × exp(17.67 × T / (T + 243.5))  [Pa]
e = es(T) − VPD                            [Pa]
q = 0.622 × e / (p − 0.378 × e)            [kg/kg]
```

Compute `q` **before** hourly averaging: the function is nonlinear. The expression above is the saturation-vapor-pressure convention retained from the original code, including at subzero T; it is not a new ice-saturation formulation.

Flag `e < −negative_vapor_tolerance_pa` (default 5 Pa), or `e >= p`. For these intervals, try positive physically consistent RH from one auxiliary ERA T/VPD pair, then available source `RH` in percent, then an independent RH cache. Recover `e = RH × es(retained station T)` and use retained station pressure for q. Invalid auxiliary RH is never converted to a dry-air replacement. RH up to 1.2 in an auxiliary/reanalysis pair is accepted and capped at 1 as an inherited processing choice; values outside that envelope are rejected.

The small-vapor floor `vapor_floor_pa=0.01` is explicit and counted. It is a numerical policy, not a statement that very dry or inconsistent records are measured correctly. Default `QBOT` must lie strictly between 0 and 0.1 kg/kg. Original driver QC and effective humidity QC are both exported.

### Independent humidity

The historical recovery used:

- **WFDE5 v2.1**, where available through 2019: extract Qair, Tair and PSurf together at a single fixed nearest valid land cell. The original extractor searched the nearest cell's 3×3 vicinity and saved the selected index, coordinates and distance. Compute `e=q*p/(0.622+0.378*q)`, then `RH=e/es(Tair−273.15)`. These fields are instantaneous UTC hours. [Cucchi et al. 2020](https://doi.org/10.5194/essd-12-2097-2020).
- **ERA5 temperature and dewpoint** where WFDE5 did not cover valid requested intervals: compute `RH=es(Tdew)/es(Tair)`. The historical access service was Open-Meteo, with `models=era5`, `timezone=UTC`, `cell_selection=nearest`, `elevation=nan`. The latter disables provider altitude adjustment; it does not make the selected grid cell a tower measurement. Cache request parameters, raw response, returned coordinates, units and SHA-256. [Provider specification](https://open-meteo.com/en/docs/historical-weather-api), [ERA5 DOI](https://doi.org/10.24381/cds.adbb2d47).

The standalone `rh-cache` command starts from an already extracted point CSV, not a gridded file or an API download. File `time_utc` values must represent instantaneous UTC hours; `relative_humidity` is a fraction, not percent. Keep dataset attribution in `independent_rh_source`, and retain the generated `.provenance.json`. An assembled cache may combine sources only with an explicit upstream per-time source record; the converter's input hash preserves that cache identity.

Map independent RH linearly to the **source interval midpoint**. For a 30-minute interval inside one linear hourly segment, this equals its interval mean under that piecewise-linear assumption. For hourly intervals, it is the endpoint average under the same assumption. Both adjacent hourly endpoints must exist: no gap bridging and no extrapolation. This is an interpolation assumption, not proof of subhourly atmospheric variability.

## Conservative hourly aggregation

For equal source duration Δt:

```text
source precipitation rate = interval amount / Δt
hourly driver              = mean of all source values inside [h,h+1h)
hourly precipitation       = mean(source rates)
Σ source interval amounts  = Σ hourly precipitation × 3600
```

Require exactly two source samples for half-hourly input, or one for hourly input. This is a time average of complete bins, not a sample count weighted approximation of arbitrary intervals. The precipitation equality is checked before removing leap days, with a 1e−7 mm tolerance. After Feb 29 removal, also report the omitted precipitation so that Gregorian/noleap totals reconcile.

## Observations are a separate product

Never gap-fill soil temperature or water observations for evaluation. `QC=0` is the measured-data screen; it is not a guarantee that a dielectric sensor perfectly measures liquid water in frozen soil. For SWC, screen [0,100]% and divide by 100 for m³/m³. Preserve individual source QC and the measured sample count. A half-filled hour is missing in the strict hourly export.

Keep original subhourly records for downstream pairing over exactly the observed intervals. A partial-hour OBS average must be compared to model output over those same measured intervals. Temperature and water can map to different model layer indices, and their paired sample counts can differ. Those mappings are not meteorological-forcing parameters.

## Noleap, NetCDF and cycle choice

Create a Gregorian UTC index for processing, then remove February 29 **by month/day**. Encode remaining date labels with `netCDF4.date2num(..., calendar='noleap')`. Never subtract a running one-day offset after leap day. CSV interval bounds stay Gregorian, so February 28 23:00–February 29 00:00 remains that real UTC interval; the next retained noleap hour can start March 1.

Yearly files use NetCDF3 64-bit-offset, dimensions `time,lat=1,lon=1,nbnd=2`, eight CLM fields, `LATIXY/LONGXY` and one-hour `time_bounds`. The time coordinate contains **interval starts**. A final-stop lookahead duplicate is tagged globally and omitted from all totals and cycle selection.

For cycling, identify actual years with 8,760 retained hours before adding the guard. Prefer adjacent complete years with the highest sum of mean QC0 fractions over the seven meteorological variables; otherwise choose the best single complete year. This ranking does not itself validate repaired humidity or scientific spinup. The one- or two-year choice is inherited from this campaign rather than a universal optimum.

## Verification layers

1. Source clocks, metadata, units and completeness.
2. Derived vapor pressure, q, driver ranges and conservative precipitation.
3. Exported NetCDF/time bounds, per-interval lineage, original/effective QC and SHA-256.
4. Generated CIME namelists and effective stream paths/years/calendar.
5. A short actual CLM run checking consumed `TBOT` over every native time interval and integrated `RAIN+SNOW`, plus finite land states and successful model completion.
6. Model spinup diagnostics and scientific evaluation, which remain separate from this converter.

The `validate` command covers exported integrity and structure, not layers 4–6. See [CLM integration](clm-integration.md).
