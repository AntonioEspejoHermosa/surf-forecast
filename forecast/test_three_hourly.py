import copy
import unittest

import copernicus_surf_forecast_with_partitions as forecast


def fixture():
    rows = []
    for hour, hs, direction in ((0, 1, 350), (6, 3, 10)):
        rows.append({
            "time_utc": f"2026-12-17T{hour:02d}:00:00Z", "lead_hours": hour,
            "hs_m": hs, "tp_s": 12 + hour, "wave_direction_from_deg": direction,
            "wind_speed_ms": 10, "wind_direction_from_deg": direction,
            "wave_components": {"primary_swell": {"hs_m": hs, "mean_period_s": 10 + hour,
                                                   "direction_from_deg": direction}},
            "spectral_band_hs_m": {"h1012": None}, "breaking_hs_m": 99,
            "air_temperature_c": 10 + hour, "cloud_cover_pct": 10 + hour,
        })
    return {"cycle_utc": rows[0]["time_utc"], "forecast": rows}


class ThreeHourlyTests(unittest.TestCase):
    def test_midpoint_and_native_values_are_preserved(self):
        data = fixture()
        native = copy.deepcopy(data["forecast"])
        forecast.interpolate_three_hourly(data)
        self.assertEqual(len(data["forecast"]), 3)
        self.assertEqual(data["forecast"][::2], native)
        mid = data["forecast"][1]
        self.assertEqual(mid["time_utc"], "2026-12-17T03:00:00Z")
        self.assertEqual(mid["hs_m"], 2)
        self.assertEqual(mid["tp_s"], 15)
        self.assertEqual(mid["wave_components"]["primary_swell"]["mean_period_s"], 13)
        self.assertTrue(mid["interpolated"])
        self.assertEqual(mid["interpolated_from_utc"], [r["time_utc"] for r in native])

    def test_directions_cross_north_and_wind_is_interpolated_as_vectors(self):
        data = forecast.interpolate_three_hourly(fixture())
        mid = data["forecast"][1]
        self.assertEqual(mid["wave_direction_from_deg"], 0)
        self.assertEqual(mid["wave_components"]["primary_swell"]["direction_from_deg"], 0)
        self.assertEqual(mid["wind_direction_from_deg"], 0)
        self.assertAlmostEqual(mid["wind_speed_ms"], 9.8481, places=4)

    def test_calm_to_present_partition_uses_available_period(self):
        data = fixture()
        data["forecast"][0]["wave_components"]["primary_swell"] = {
            "hs_m": 0, "mean_period_s": None, "direction_from_deg": None}
        mid = forecast.interpolate_three_hourly(data)["forecast"][1]
        self.assertEqual(mid["wave_components"]["primary_swell"], {
            "hs_m": 1.5, "mean_period_s": 16, "direction_from_deg": 10})

    def test_missing_partitions_and_bands_are_not_invented(self):
        mid = forecast.interpolate_three_hourly(fixture())["forecast"][1]
        self.assertTrue(all(v is None for v in mid["wave_components"]["wind_sea"].values()))
        self.assertIsNone(mid["spectral_band_hs_m"]["h1012"])

    def test_beach_hs_is_recalculated_from_primary_not_averaged(self):
        mid = forecast.interpolate_three_hourly(fixture())["forecast"][1]
        self.assertNotIn("breaking_hs_m", mid)
        result = forecast.add_surf_metrics(mid)
        self.assertEqual(result["breaking_hs_m"], round(forecast.breaking_height(2, 13, 0), 2))
        self.assertNotEqual(result["breaking_hs_m"], 99)

    def test_opposing_wind_cancels_to_calm(self):
        data = fixture()
        data["forecast"][0]["wind_direction_from_deg"] = 0
        data["forecast"][1]["wind_direction_from_deg"] = 180
        mid = forecast.interpolate_three_hourly(data)["forecast"][1]
        self.assertEqual(mid["wind_speed_ms"], 0)
        self.assertIsNone(mid["wind_direction_from_deg"])

    def test_repeat_processing_does_not_add_or_change_rows(self):
        data = forecast.interpolate_three_hourly(fixture())
        previous = copy.deepcopy(data)
        self.assertEqual(forecast.interpolate_three_hourly(data), previous)

    def test_outage_is_not_filled(self):
        data = fixture()
        data["forecast"][1]["time_utc"] = "2026-12-17T12:00:00Z"
        with self.assertRaises(ValueError):
            forecast.interpolate_three_hourly(data)


if __name__ == "__main__":
    unittest.main()
