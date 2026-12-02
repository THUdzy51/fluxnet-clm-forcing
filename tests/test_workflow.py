"""Analytical scientific invariants; no FLUXNET observations are distributed."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import netCDF4 as nc
import numpy as np
import pandas as pd

from fluxnet_clm_forcing.pipeline import interpolate_hourly, prepare, rh_cache, saturation_pa, subset_grid, validate


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def fixture(self, start="2023-01-01", stop="2023-01-03", offset=-7, step=1800):
        utc = pd.date_range(start, stop, freq=f"{step}s", inclusive="left")
        local = utc+pd.Timedelta(hours=offset)
        d = pd.DataFrame(dict(TIMESTAMP_START=local.strftime("%Y%m%d%H%M"),
            TIMESTAMP_END=(local+pd.Timedelta(seconds=step)).strftime("%Y%m%d%H%M"),
            TA_F=0., VPD_F=2., PA_F=85., SW_IN_F=50., LW_IN_F=300., P_F=1., WS_F=2.), index=range(len(utc)))
        for v in ["TA", "VPD", "PA", "SW_IN", "LW_IN", "P", "WS"]:
            d[v+"_F_QC"] = 0
        d["TS_F_MDS_1"], d["TS_F_MDS_1_QC"] = -2., 0
        d["SWC_F_MDS_1"], d["SWC_F_MDS_1_QC"] = 25., 0
        cfg = dict(site_id="SYNTHETIC", input_csv="raw.csv", output_dir="output", latitude=40., longitude=-110.,
            utc_offset_hours=offset, utc_offset_source="synthetic", reference_height_m=3., reference_height_source="synthetic",
            start_utc=start, stop_utc=stop, require_complete_year=False,
            observation_columns=["TS_F_MDS_1", "SWC_F_MDS_1"])
        return d, cfg

    def run_fixture(self, d, cfg):
        d.to_csv(self.root/"raw.csv", index=False)
        (self.root/"config.json").write_text(json.dumps(cfg), encoding="utf-8")
        return prepare(self.root/"config.json")

    def test_precipitation_conservation_and_source_resolution_humidity(self):
        d, cfg = self.fixture()
        d.loc[0:1, "P_F"] = [1., 3.]
        d.loc[0:1, "TA_F"] = [-10., 10.]
        d.loc[0:1, "VPD_F"] = 0.
        report = self.run_fixture(d, cfg)
        h = pd.read_csv(self.root/"output/forcing_hourly_with_qc.csv.gz")
        self.assertAlmostEqual(h.PRECTmms.iloc[0]*3600, 4.)
        self.assertAlmostEqual(report["precipitation_aggregation_error_mm"], 0.)
        vapor = saturation_pa(np.array([-10., 10.]))
        expected = np.mean(.622*vapor/(85000-.378*vapor))
        self.assertAlmostEqual(h.QBOT.iloc[0], expected, places=13)
        self.assertGreater(abs(expected-.622*611.2/(85000-.378*611.2)), 1e-5)
        self.assertEqual(validate(self.root/"output")["status"], "PASSED")

    def test_qc0_complete_hour_and_water_units(self):
        d, cfg = self.fixture()
        d.loc[0, "SWC_F_MDS_1_QC"] = 1
        self.run_fixture(d, cfg)
        o = pd.read_csv(self.root/"output/observations_hourly_qc0.csv.gz")
        self.assertTrue(np.isnan(o.SWC_F_MDS_1.iloc[0]))
        self.assertEqual(o.SWC_F_MDS_1_n_measured_samples.iloc[0], 1)
        self.assertAlmostEqual(o.SWC_F_MDS_1.iloc[1], .25)
        self.assertAlmostEqual(o.TS_F_MDS_1.iloc[0], -2.)

    def test_noleap_removes_feb29_without_shifting_march(self):
        d, cfg = self.fixture("2024-02-28", "2024-03-02", offset=2)
        report = self.run_fixture(d, cfg)
        self.assertEqual(report["noleap_hours"], 48)
        self.assertEqual(report["omitted_feb29_precipitation_mm"], 48)
        h = pd.read_csv(self.root/"output/forcing_hourly_with_qc.csv.gz", parse_dates=["time_start_utc"])
        self.assertEqual(h.time_start_utc.iloc[24], pd.Timestamp("2024-03-01"))
        with nc.Dataset(self.root/"output/forcing.2024.nc") as ds:
            self.assertTrue(np.all(np.diff(ds["time"][:]) == 1))
            self.assertEqual(len(ds["time"]), 49)  # 48 real hours plus one terminal guard

    def test_prepare_co2_uses_station_and_background_on_forcing_time_axis(self):
        data, cfg = self.fixture("2024-02-28 22:00", "2024-03-01 03:00", offset=9.5)
        data["CO2_F_MDS"], data["CO2_F_MDS_QC"] = -9999, -9999
        for row, ppm, flag in ((0, 400, 0), (1, 420, 0), (2, 460, 0), (24, 999, 0),
                               (54, 430, 2), (55, 450, 0), (56, 424, 0), (57, 424, 0)):
            data.loc[row, ["CO2_F_MDS", "CO2_F_MDS_QC"]] = (ppm, flag)
        report = self.run_fixture(data, cfg)
        self.assertEqual(report["noleap_hours"], 5)
        background = self.root / "background.csv"
        background.write_text("year,month,average\n2024,1,420\n2024,2,420\n2024,3,420\n2024,4,420\n",
                              encoding="utf-8")
        co2_dir = self.root / "co2"
        command = [
            sys.executable, "-m", "fluxnet_clm_forcing", "prepare-co2",
            "--met-root", str(self.root / "output"), "--source", str(self.root / "raw.csv"),
            "--output-dir", str(co2_dir), "--noaa-csv", str(background),
        ]
        result = subprocess.run(command, capture_output=True, text=True, check=True, timeout=60)
        self.assertEqual(json.loads(result.stdout)["hours"],
                         dict(station_measured=2, fluxnet_mds=1, noaa_background=1, station_and_noaa=1))
        with nc.Dataset(co2_dir / "SYNTHETIC.nc") as co2, nc.Dataset(self.root / "output/forcing.2024.nc") as met:
            self.assertEqual(co2["CO2"].units, "ppmv")
            np.testing.assert_array_equal(co2["time"][:], met["time"][:])
            np.testing.assert_array_equal(co2["CO2"][:, 0, 0], [410, 440, 420, 440, 424, 424])
            np.testing.assert_array_equal(co2["co2_source"][:], [0, 3, 2, 1, 0, 0])
            np.testing.assert_array_equal(co2["co2_station_qc"][:], [0, 0, -1, 2, 0, 0])
        self.assertEqual(validate(self.root / "output")["status"], "PASSED")

    def test_bad_humidity_fails_instead_of_becoming_dry_air(self):
        d, cfg = self.fixture()
        d["VPD_F"] = 30.
        with self.assertRaisesRegex(ValueError, "Inconsistent TA/VPD"):
            self.run_fixture(d, cfg)
        self.assertFalse((self.root/"output/input_validation.json").exists())

    def test_independent_rh_mapping_preserves_station_temperature_pressure(self):
        d, cfg = self.fixture()
        d["VPD_F"] = 30.
        pd.DataFrame(dict(time_utc=pd.date_range("2023-01-01", "2023-01-03", freq="1h"), relative_humidity=.6)).to_csv(self.root/"rh.csv", index=False)
        cfg.update(independent_rh_csv="rh.csv", independent_rh_source="Synthetic independent reanalysis")
        report = self.run_fixture(d, cfg)
        self.assertEqual(report["humidity_repair_source_samples"], len(d))
        h = pd.read_csv(self.root/"output/forcing_hourly_with_qc.csv.gz")
        self.assertTrue(h.TBOT.eq(273.15).all())
        self.assertTrue(h.PSRF.eq(85000).all())
        self.assertTrue(h.QBOT_from_independent_RH_samples.eq(2).all())

    def test_missing_independent_hour_is_not_bridged(self):
        s = pd.Series([.4, .8], index=pd.to_datetime(["2023-01-01 00:00", "2023-01-01 02:00"]))
        mapped = interpolate_hourly(s, pd.to_datetime(["2023-01-01 00:15", "2023-01-01 01:15"]))
        self.assertTrue(np.isnan(mapped).all())

    def test_hourly_input_and_positive_utc_offset(self):
        d, cfg = self.fixture(offset=2, step=3600)
        report = self.run_fixture(d, cfg)
        self.assertEqual(report["hourly_samples_expected"], 1)
        h = pd.read_csv(self.root/"output/forcing_hourly_with_qc.csv.gz")
        self.assertEqual(h.time_start_utc.iloc[0], "2023-01-01 00:00:00")
        self.assertAlmostEqual(h.PRECTmms.iloc[0], 1/3600)

    def test_auxiliary_boundary_is_labelled_and_observations_stay_missing(self):
        d, cfg = self.fixture()
        aux = d[["TIMESTAMP_START"]].copy()
        for v in ["TA", "VPD", "PA", "SW_IN", "LW_IN", "P", "WS"]:
            aux[v+"_ERA"] = d[v+"_F"]
        aux.to_csv(self.root/"aux.csv", index=False)
        d = d.iloc[2:].copy()
        cfg["auxiliary_csvs"] = [{"path": "aux.csv", "source": "Synthetic station ERA"}]
        self.run_fixture(d, cfg)
        h = pd.read_csv(self.root/"output/forcing_hourly_with_qc.csv.gz")
        o = pd.read_csv(self.root/"output/observations_hourly_qc0.csv.gz")
        self.assertEqual(h.boundary_inserted_samples.iloc[0], 2)
        self.assertEqual(h.TA_F_QC_max.iloc[0], 2)
        self.assertTrue(np.isnan(h.TA_F_original_QC_max.iloc[0]))
        self.assertTrue(np.isnan(o.TS_F_MDS_1.iloc[0]))

    def test_source_gaps_are_rejected_and_existing_outputs_are_protected(self):
        d, cfg = self.fixture()
        with self.assertRaisesRegex(ValueError, "timestamp gap"):
            self.run_fixture(d.drop(index=2), cfg)
        self.run_fixture(d, cfg)
        with self.assertRaisesRegex(ValueError, "never overwritten"):
            prepare(self.root/"config.json")

    def test_hash_check_detects_changed_export(self):
        d, cfg = self.fixture()
        self.run_fixture(d, cfg)
        with (self.root/"output/forcing_hourly_with_qc.csv.gz").open("ab") as stream:
            stream.write(b"altered")
        with self.assertRaisesRegex(ValueError, "Output changed"):
            validate(self.root/"output")

    def test_era5_and_wfde5_cache_conversions_agree(self):
        clock = pd.date_range("2023-01-01", periods=3, freq="1h")
        ta, td, pressure = 0., -5., 85000.
        vapor = saturation_pa(td)
        q = .622*vapor/(pressure-.378*vapor)
        pd.DataFrame(dict(time_utc=clock, temperature_2m=ta, dew_point_2m=td)).to_csv(self.root/"era.csv", index=False)
        pd.DataFrame(dict(time_utc=clock, Qair=q, Tair=ta+273.15, PSurf=pressure)).to_csv(self.root/"wfde.csv", index=False)
        rh_cache(self.root/"era.csv", self.root/"era_rh.csv.gz", "era5", "Synthetic ERA5")
        rh_cache(self.root/"wfde.csv", self.root/"wfde_rh.csv.gz", "wfde5", "Synthetic WFDE5")
        a = pd.read_csv(self.root/"era_rh.csv.gz")
        b = pd.read_csv(self.root/"wfde_rh.csv.gz")
        self.assertTrue(np.allclose(a.relative_humidity, b.relative_humidity, atol=1e-13, rtol=0))
        self.assertTrue((self.root/"era_rh.csv.gz.provenance.json").exists())
        with self.assertRaisesRegex(ValueError, "overwrite"):
            rh_cache(self.root/"era.csv", self.root/"era_rh.csv.gz", "era5", "Synthetic")

    def test_grid_subset_preserves_original_cell_and_parameters(self):
        source = self.root/"global.nc"
        with nc.Dataset(source, "w") as ds:
            ds.createDimension("lsmlat", 2)
            ds.createDimension("lsmlon", 3)
            ds.createDimension("soil", 2)
            v = ds.createVariable("soil_texture", "f8", ("soil", "lsmlat", "lsmlon"), fill_value=-9999)
            v.units = "percent"
            v[:] = np.arange(12).reshape(2, 2, 3)
            ds.createVariable("soil_depth", "f8", ("soil",))[:] = [.02, .06]
            ds.history = "Synthetic original properties"
        dest = self.root/"cell.nc"
        subset_grid(source, dest, {"lsmlat": 1, "lsmlon": 2})
        with nc.Dataset(dest) as ds:
            self.assertEqual(ds["soil_texture"].shape, (2, 1, 1))
            self.assertTrue(np.allclose(ds["soil_texture"][:, 0, 0], [5, 11]))
            self.assertTrue(np.allclose(ds["soil_depth"][:], [.02, .06]))
            self.assertEqual(ds["soil_texture"].units, "percent")
            self.assertEqual(ds["soil_texture"]._FillValue, -9999)
            self.assertEqual(ds.history, "Synthetic original properties")


if __name__ == "__main__":
    unittest.main()
