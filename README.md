# FLUXNET → CLM station forcing

[中文说明](README.zh-CN.md) · [Processing methods](docs/workflow.md) · [CLM integration](docs/clm-integration.md) · [Historical provenance](docs/provenance.md)

Prepare auditable, hourly, single-point meteorological inputs for the **CLM5 legacy DATM/CLM1PT workflow** from FLUXNET/ONEFlux FULLSET half-hourly or hourly files. This repository records and makes portable a workflow used for a 42-station CLM5 campaign. It contains **no station observations, CESM input datasets, credentials, or model-physics modifications**.

The reusable product is the conversion and audit trail: fixed-offset UTC intervals, unit conversion, source-resolution humidity calculation, conservative precipitation aggregation, explicit additional-fill lineage, noleap NetCDF, and separately screened observations. A successful preprocessing check is not a completed or validated CLM run.

## Quick start

```bash
python -m pip install .
python -m fluxnet_clm_forcing demo demo
python -m fluxnet_clm_forcing validate demo/output
python -m unittest discover -s tests -v
```

The demo generates **synthetic**, two-year 30-minute data, then exports 17,520 noleap forcing hours. Nothing is downloaded. For a real station, acquire the data under its original access terms, edit [the example configuration](examples/us-utv.example.json), and run:

```bash
python -m fluxnet_clm_forcing prepare examples/us-utv.example.json
python -m fluxnet_clm_forcing batch examples/campaign.example.json
```

Paths in JSON are relative to the JSON file. Each output directory must be new or empty. The batch command records failures in `batch_status.csv` and returns a failing exit code when any station fails. [Slurm array example](examples/prepare_array.slurm) supports independent station preparation; this tool does not submit CLM simulations.

## Prepare an hourly CO₂ stream

After preparing the meteorology, run the following command with the original hourly or half-hourly FLUXNET CSV containing `CO2_F_MDS` and `CO2_F_MDS_QC`.

```bash
python -m fluxnet_clm_forcing prepare-co2 \
  --met-root output/US-UTV \
  --source data/US-UTV_FULLSET_HH.csv \
  --output-dir output/Fluxnet_CO2
```

The output directory gets one `<site ID>.nc` per station. The command checks each UTC noleap hourly time axis against the meteorological NetCDF and fills uncovered minutes using the NOAA global monthly mean CO₂ series interpolated between month midpoints. `co2_source` identifies measured station data, FLUXNET gap-filled data, NOAA background, and hours that combine station and NOAA values. Use `--noaa-csv` to reuse a saved NOAA CSV and reproduce its input version. [NOAA Global Monitoring Laboratory](https://gml.noaa.gov/ccgg/trends/gl_data.html)

For a batch, set `--met-root` to the parent of the prepared station directories and `--source` to the directory of FLUXNET Shuttle ZIPs. Use `--site` to select specific stations and `--workers` for concurrent processing. For legacy DATM, configure a separate CO₂ stream with the field mapping `CO2 co2diag` and the matching site domain. Concentrations are in `ppmv`. [CTSM historical CO₂ stream example](https://escomp.github.io/CTSM/release-clm5.0/users_guide/running-special-cases/Running-stand-alone-CLM-with-transient-historical-CO2-concentration.html)

To consume this stream in CLM, set `CLM_CO2_TYPE=diagnostic` and use a compatible carbon-exchange configuration such as `CCSM_BGC=CO2A`. Replace the case's generated CO₂ stream with the site stream, keep the other required streams, and match the interpolation and mapping arrays to their order. The output records start-labelled hourly means with `offset=0` and `nearest` sampling. Preview the namelists and verify a short model run consumes the time-varying concentration.

## Data flow

```mermaid
flowchart LR
    A[FULLSET plus site metadata] --> B[Fixed local standard time to UTC]
    C[Explicit site auxiliary ERA] --> D[Repair missing or invalid drivers]
    B --> D
    D --> E[Check vapor pressure and derive specific humidity]
    F[Measured RH or independent RH cache] --> E
    E --> G[Conservative hourly aggregation]
    G --> H[Omit Feb 29 by date]
    H --> I[Yearly NetCDF and DATM stream templates]
    B --> J[QC0 observed intervals and complete hours]
    I --> K[Hashes, lineage and input checks]
    J --> K
```

One forcing dataset is prepared per **station**. Multiple observation depths share that forcing and the same soil-column simulation; depth-specific observation operators belong to the evaluation stage.

## Driver mapping

| FULLSET input | Input unit | CLM variable | Output unit / operation |
|---|---|---|---|
| `TA_F` | °C | `TBOT` | K; add 273.15 |
| `PA_F` | kPa | `PSRF` | Pa; multiply by 1,000 |
| `TA_F`, `VPD_F`, `PA_F` | °C, hPa, kPa | `QBOT` | kg/kg; derive at **source resolution**, then average |
| `WS_F` | m/s | `WIND` | m/s |
| `SW_IN_F` | W/m² | `FSDS` | W/m² |
| `LW_IN_F` | W/m² | `FLDS` | W/m² |
| `P_F` | mm per source interval | `PRECTmms` | mm/s; divide by source duration, then average |
| Documented reference height | m | `ZBOT` | m; explicit station configuration |

`*_F` means **consolidated meteorology**: it can already contain gap fills and ERA-derived values. It must not be described as uniformly measured meteorology. Preserve its original `*_F_QC` and the additional repairs separately. [FLUXNET data conventions](https://fluxnet.org/data/fluxnet2015-dataset/), [FULLSET definitions](https://fluxnet.org/data/fluxnet2015-dataset/fullset-data-product/).

## Outputs

```text
forcing.YYYY.nc                       hourly DATM fields and time bounds
forcing_hourly_with_qc.csv.gz          hourly fields, original/effective QC and repair counts
source_interval_audit.csv.gz           source-interval lineage and humidity audit
observations_source_with_qc.csv.gz     original soil OBS/QC in UTC, without gap filling
observations_hourly_qc0.csv.gz          complete measured hours; leap-day flag retained
datm.streams.txt.station.replay        legacy DATM replay template
datm.streams.txt.station.spinup        template for selected full-year cycle, when available
input_validation.json                 configuration metadata, checks and SHA-256 hashes
```

The NetCDF calendar is `noleap`; February 29 is removed **without moving March dates**. A terminal lookahead record, if enabled, duplicates the last value at the declared simulation stop. It is excluded from forcing totals, complete-year selection and simulation length. Never integrate over that guard interval.

## Humidity recovery

If valid-looking temperature and VPD imply substantially negative vapor pressure, fail rather than silently replacing it with dry air. The recovery order is valid site-auxiliary ERA RH, available measured RH, then a user-supplied independent hourly RH cache. Independent RH is mapped to each source interval midpoint and combined with retained station temperature/pressure.

The historical campaign used WFDE5 v2.1 Qair/Tair/PSurf where covered and explicit ERA5 temperature/dewpoint elsewhere. This portable package consumes already-extracted point data; it **does not download** them or assume that all stations need independent data. Build a cache with:

```bash
python -m fluxnet_clm_forcing rh-cache era5_point.csv rh.csv.gz \
  --kind era5 --source "ERA5, point extraction/version and DOI"
```

For ERA5, provide `time_utc,temperature_2m,dew_point_2m` in °C. For `--kind wfde5`, provide `time_utc,Qair,Tair,PSurf` in kg/kg, K and Pa. See [methods and attribution](docs/workflow.md#independent-humidity).

## Scope and verification

- Supported: regular 30-minute/hourly consolidated FULLSET input, documented fixed UTC offset, complete UTC-hour bins, explicit auxiliary files and common CLM reference height.
- Complete UTC noleap years are required by default. `require_complete_year=false` enables short input checks, not credible cyclic spinup.
- This release does not infer time zones from longitude, invent measurement heights, perform a height correction, fill soil observations, tune model parameters, or diagnose scientific convergence.
- The default physical ranges, 3-hour auxiliary-gap policy and small-vapor tolerance are inherited **campaign choices**, not official universal CTSM thresholds. Examine their suitability for high-elevation and other unusual sites.
- The start-labelled/nearest DATM sampling contract was checked in the historical CESM2.2.2 CLM5 configuration. **Recheck consumed TBOT and precipitation with a short model run** for a different driver/version/timestep. Official examples may use midpoint timestamps; changing only the label changes the forcing phase. [Official DATM configuration](https://escomp.github.io/CTSM/release-clm5.0/users_guide/setting-up-and-running-a-case/customizing-the-datm-namelist.html).
- The reusable release has its own [verification record](docs/verification.json); the original 42-station model campaign and this refactored software are distinct validation scopes.

## Attribution and licensing

Code: MIT. The license does not relicense FLUXNET/AmeriFlux, WFDE5, ERA5, CESM or CTSM datasets/code. Obtain station-specific datasets and retain the applicable site DOI and data-use terms. This is an independent workflow repository, not an official NCAR/ESCOMP or FLUXNET product.

Scientific sources: [Pastorello et al. (2020)](https://doi.org/10.1038/s41597-020-0534-3), [Cucchi et al. (2020)](https://doi.org/10.5194/essd-12-2097-2020), [ERA5 single levels](https://doi.org/10.24381/cds.adbb2d47), and [CTSM CLM5 documentation](https://escomp.github.io/CTSM/release-clm5.0/).

## Contributors

- [Zhaoyu Dong (@THUdzy51)](https://github.com/THUdzy51) — original FLUXNET-to-CLM workflow and project maintenance.
- [@wangtong5346](https://github.com/wangtong5346) — hourly CO₂ forcing workflow, station/NOAA gap filling, source and QC tracking, CLI integration, documentation, and regression test in [PR #1](https://github.com/THUdzy51/fluxnet-clm-forcing/pull/1).
