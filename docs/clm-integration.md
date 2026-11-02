# Connect the prepared inputs to CLM5

This describes the legacy CESM2.2.2 / CLM5 **MCT DATM CLM1PT** configuration used in the historical workflow. It is not a version-independent CDEPS recipe. Consult the official [single-point guide](https://escomp.github.io/CTSM/release-clm5.0/users_guide/running-single-points/single-point-and-regional-grid-configurations.html) and [DATM guide](https://escomp.github.io/CTSM/release-clm5.0/users_guide/setting-up-and-running-a-case/customizing-the-datm-namelist.html) for your checkout.

## 1. Keep the three input families distinct

- **Meteorological forcing**: prepared here, one dataset per station.
- **Land surface/domain/parameters**: supply files compatible with the CLM version and single-point grid.
- **Initial conditions**: supply a compatible global initial file with interpolation, or an already compatible single-point restart without interpolation.

This converter does not infer land cover from a tower's site type. The historical experiment extracted each station's nearest original CLM grid cell, retaining its vegetation fractions, soil texture and parameters. A single-point run can therefore retain a substantial tower/grid representativeness difference.

To subset an existing rectilinear dataset without altering its properties:

```bash
python -m fluxnet_clm_forcing subset-grid surface_global.nc surface.nc \
  --dimensions lsmlat=138,lsmlon=200
python -m fluxnet_clm_forcing subset-grid domain_global.nc domain.nc \
  --dimensions nj=138,ni=200
```

Indices above are historical UTV examples for one particular grid, **not coordinates applicable to another surface dataset**. Resolve indices from that file's coordinates and the verified site location. Keep hashes, indices, selected coordinates and all relevant land-cover fractions. Place the compatible `domain.nc` where the stream's `filePath` expects it, and set atmospheric/land domain paths consistently in CIME.

## 2. Stream and time-axis settings

Generated stream templates map:

```text
ZBOT z        TBOT tbot       QBOT shum     WIND wind
PRECTmms precn FSDS swdn      PSRF pbot     FLDS lwdn
```

Set `datm_input_directory` to the directory **on the model machine**. A Windows preprocessing path is not automatically a valid Linux model path. Stage all referenced yearly files and the compatible domain before previewing namelists. The generated templates intentionally do not include every model ancillary stream.

For a two-year 2023–2024 meteorological replay aligned to actual dates, the historical configuration used the following pattern in `user_nl_datm`:

```fortran
streams = 'datm.streams.txt.station.replay 2023 2023 2024',
          'datm.streams.txt.presaero.clim_2000 1 2000 2000',
          'datm.streams.txt.topo.observed 1 1 1'
tintalgo = 'nearest','linear','linear'
taxmode = 'cycle','cycle','cycle'
mapalgo = 'copy','nn','nn'
dtlimit = 1.5,1.e30,1.e30
```

The stream order and array lengths must match your case's actual aerosol/topography configuration. Keep the case's appropriate ancillary streams; do not replace them blindly with these filenames. `copy` was used for the already matched one-point forcing/domain layout.

For cyclic spinup, use the spinup stream's complete-year files and align model year 1 with its first forcing year; the stream triple becomes `1 FIRST_YEAR LAST_YEAR`. In legacy CIME configurations, the XML pattern is:

```bash
./xmlchange CALENDAR=NO_LEAP
./xmlchange DATM_CLMNCEP_YR_START=2023,DATM_CLMNCEP_YR_END=2024
./xmlchange DATM_CLMNCEP_YR_ALIGN=1
```

For replay, align to the actual first forcing year and set the correct real start date and stop duration from `input_validation.json`. A final partial year is allowed; include all real required year files. Do not include the guard record as an additional simulated hour. The number of noleap simulated hours differs from the Gregorian elapsed duration when leap days occur.

## 3. Verify the sampling contract

The historical implementation stored each hourly mean at its **start**, set stream offset to zero, used `nearest`, and ran a 30-minute land timestep. Its actual DATM behavior held that value over the two corresponding half-hour steps, including its exact-tie behavior. That behavior was checked against the model's native output.

Official CLM1PT examples can instead use **midpoint** timestamps. Time bounds in a file do not guarantee that a data driver samples those means as intended. Do not switch start/midpoint labels independently of the driver's interpolation and offset rules. On another version, timestep or coupling setup, treat the short replay check below as required evidence for the selected convention.

## 4. Preview and short replay

Configure through XML, `user_nl_clm`, `user_nl_datm` and user stream overrides. Run `preview_namelists`; inspect effective `CaseDocs/datm_in`, `lnd_in`, domain paths, year alignment, calendar and stream references. Do not use edits to generated `CaseDocs` as configuration source. In the historical environment, the custom stream was also copied into the case run directory before submission.

Run a two-day technical check with native timestep-mean outputs. Example diagnostic names are `TSOI,SOILLIQ,SOILICE,TBOT,QBOT,PBOT,RAIN,SNOW,FSDS,FLDS,WIND,ZBOT`; verify the exact names for your CLM version. At a 30-minute land timestep, the historical history settings used `hist_nhtfrq=1`, `hist_avgflag_pertape='A'` and native column output to preserve the half-hour interval means.

Check:

1. Decode native history **interval starts/ends**, accounting for their time bounds and the NO_LEAP calendar.
2. Compare every native `TBOT` interval to the hourly forcing that should be active over that interval. A daily mean alone cannot rule out a phase shift.
3. Compare `sum((RAIN+SNOW)*native_duration_seconds)` to input `sum(PRECTmms*3600)` over exactly the same intervals. Do not compare rain alone with total input precipitation.
4. Check finite soil states, model budget errors, and the model's actual completion log. Scheduler exit status by itself is insufficient.
5. Exercise the final partial UTC day/year and lookahead, especially for positive-offset sites.

Only then proceed with the scientific run.

## 5. Spinup and replay are separate decisions

The historical multi-station baseline used compatible I2000 initial data, interpolation to the single-point grid, 100 model years of cyclic station meteorology, then actual-year replay from the retained station restart. Accelerated carbon decomposition was off for that campaign. This repository neither requires that particular duration nor asserts that 100 years establishes water, heat, carbon and nitrogen equilibrium.

Select acceleration, duration and convergence checks for the target model state and scientific question. Keep seasonal restart phase aligned. When comparing physical schemes, record whether they share the same initial state or have separate equilibrations; that distinction changes the experiment being tested.

## 6. Subsequent OBS matching

Use the separate temperature and water layer mappings from the study table. The historical observation operator used:

```text
soil temperature = TSOI − 273.15                         [°C]
liquid content   = SOILLIQ / (1000 × actual_layer_dz)     [m³/m³]
ice content      = SOILICE / (917 × actual_layer_dz)      [m³/m³]
```

Aggregate original columns using the documented native soil/crop weights and retain the actual thickness and sensor-depth mismatch. Water density constants above are the historical conversion convention. Model `SOILLIQ` is a layer mass per area, not a volumetric percentage and not total liquid-plus-ice water. A tower sensor's interpretation under freezing still needs its own observational assessment.

Keep all model hours running through observation gaps; pair only over valid observed intervals. Define a model-independent common sample for configuration comparisons and retain exclusions. Bias, RMSE, ubRMSE, relative error reduction and the fraction of station-depth records improved are different statistics. Performance-based deletion or a time shift chosen to improve agreement is not part of this workflow.
