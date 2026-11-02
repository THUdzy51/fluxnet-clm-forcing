# Historical provenance and release boundary

This workflow was recovered on 2026-11-02 from the actual scripts and input reports used in a private CESM2.2.2/CLM5 station campaign. The machine-specific production scripts were read both locally and on the model host; their SHA-256 hashes agreed. Only the generic transformation has been packaged here. The repository does not distribute raw site products, model input datasets, unpublished model results or local authorization files.

## Evidence inventory

| Historical script | Role | SHA-256 |
|---|---|---|
| `inventory.py` | Station/profile deduplication, coordinates, fixed offsets, metadata heights | `27cdd09af8b5ccd28041e4b2fc1e9cb2a33f708153f0cb19491e222364f02e01` |
| `prepare.py` | Original source-to-hourly conversion, QC, observations, NetCDF, cycle selection | `cda858d8bbfd2efcd94897898242f25ebdaeee09114868ee1bfb0f782d2111ee` |
| `independent_humidity.py` | WFDE5 and explicit ERA5 point recovery and midpoint RH mapping | `dc67bc368503debf57f798d872788d223c87ada98c92eae263ab7d95b1bf3fb2` |
| `configure.py` | Effective legacy DATM stream mapping and case/namelist configuration | `55ab0892ef5b91ad96ddaa0360fdbba180dc93d509e881836a303331b4b65d12` |

These are fingerprints of the historical files, not hashes of the refactored package files. The historical main meteorology was the user's previously downloaded station FULLSET under a local `FLUX_AMF` data collection; paired site auxiliary ERA files came from that collection, with an additional official site ERA5 auxiliary product where necessary. Independent WFDE5/ERA5 humidity was separately authorized and labeled. A source directory name does not make the independently added data part of the original station product.

## Original pilot versus later campaign

The first UTV pilot explicitly used 2023–2024, filled its first seven UTC hours from same-station auxiliary ERA, and stopped at 2025-01-01 00:00 UTC. The generalized campaign retained all source UTC coverage, including UTV's last seven hours through 2025-01-01 07:00 UTC. Both conventions preserve the source time intervals; their differing simulation stops must not be conflated.

The generalized inventory had 42 unique stations and 63 selected station-depth rows; the originally requested scientific cohort had 62 rows. This is why the workflow deduplicates **stations** before generating meteorology and preserves **profiles** separately. Cohort counts and model-evaluation windows are not hard-coded into the reusable package.

Historical UTV reference metadata recorded wind height 3.66 m and T/VPD height 2.21 m. The retained original CLM cell's vegetation was approximately 92.1% natural vegetation and 7.9% crop, which did not match the tower's alfalfa land use. Neither a local forcing conversion nor a single-point domain removes those representativeness differences.

## Observed input-report examples

The following reports were checked on the original model host on 2026-11-02. They describe historical prepared inputs, not a new independent data-quality judgment.

| Station | Source interval | Actual UTC processing interval | Full-year cycle | Precipitation aggregation error |
|---|---:|---|---|---:|
| US-UTV | 1800 s | 2023-01-01 00:00 → 2025-01-01 07:00 | 2023–2024 | 0 mm |
| US-NGC | 1800 s | 2017-01-01 00:00 → 2024-01-01 09:00 | 2018–2019 | approximately 3.64e−12 mm |
| FI-Ken | 1800 s | 2017-01-01 00:00 → 2020-12-31 22:00 | 2018–2019 | 0 mm |

US-NGC's report recorded 33,017 humidity-consistency repairs at source resolution, including 10,088 WFDE5 intervals and 21,500 independent ERA5 intervals. Other repairs used the earlier fallback levels. Counts are on the Gregorian processing period and are not all necessarily used in a selected spinup cycle. This example explains why checking only whether the seven source columns contain missing values is insufficient.

## What changed in the reusable implementation

- JSON replaces absolute machine paths and study-table assumptions; metadata must be explicitly attributed.
- Preparation and validation are independent commands; no model is built or submitted.
- Independent humidity is supplied as an attributed point cache; gridded extraction, API access and network authorization remain upstream.
- The generalized auxiliary interface accepts an ordered list of local ERA files. For humidity it tries coherent T/VPD pairs within each auxiliary file, rather than silently splicing the pair across two auxiliary products. A real-data check must therefore identify which fallback branch is exercised.
- Source-interval audit and hourly source/effective QC are retained; existing nonempty output directories are protected.
- Synthetic invariant tests and a two-year synthetic CLI example exercise the portable release. Any real-data equivalence check is recorded separately in `verification.json`.

The original campaign's successful CLM runs do not automatically validate a refactor, every new site, newer CTSM drivers or all possible meteorological conditions. See [the release verification record](verification.json) for the actual checks completed for this version.
